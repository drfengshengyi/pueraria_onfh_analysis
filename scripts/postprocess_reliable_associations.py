#!/usr/bin/env python3
"""Apply the already prespecified LODO program-match gate without refitting.

Original NMF models, effects, and summaries remain unchanged. New outputs record
why each donor row is or is not eligible for the reliability-aware summary.
"""
from __future__ import annotations
import argparse
import json
import traceback
from pathlib import Path
import numpy as np
import pandas as pd
import run_state_feasibility as workflow

MATCH_COSINE_MIN = .5
NUISANCE_BASELINES = {"baseline_immediate_early_stress", "baseline_cell_cycle"}


def run(args):
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    main = Path(args.main_results)
    if out.resolve() == main.resolve():
        raise ValueError("Use a new output directory; original results must remain unchanged")
    started = workflow.utc()
    workflow.json_write({"status": "RUNNING", "started_utc": started}, out / "status.json")
    inputpath = main / "tables" / "target_state_association_by_donor.tsv"
    df = pd.read_csv(inputpath, sep="\t")
    required = {"evaluable", "state", "lodo_loading_cosine", "donor_id", "target", "scope", "adjusted_spearman"}
    if not required <= set(df):
        raise ValueError("Missing required input columns: " + str(required - set(df)))
    if not df.analysis.eq("LODO_main").all():
        raise ValueError("This correction applies only to the main LODO donor table")
    df["original_evaluable"] = workflow.bool_column(df, "evaluable")
    program = df.state.str.match(r"^P[0-9]+$")
    nuisance = df.state.isin(NUISANCE_BASELINES)
    df["comparison_role"] = np.where(program, "learned_program", np.where(nuisance, "nuisance_only", "predefined_function_comparator"))
    cosine = pd.to_numeric(df.lodo_loading_cosine, errors="coerce")
    df["program_matching_required"] = program
    df["program_matching_pass"] = ~program | (cosine >= MATCH_COSINE_MIN)
    df["finite_adjusted_effect"] = np.isfinite(pd.to_numeric(df.adjusted_spearman, errors="coerce"))
    df["evaluable"] = df.original_evaluable & df.program_matching_pass & ~nuisance & df.finite_adjusted_effect
    reasons = []
    for i, row in df.iterrows():
        why = []
        if not row.original_evaluable:
            why.append("original_cell_count_detection_or_source_gate_not_met")
        if row.program_matching_required and not row.program_matching_pass:
            why.append("lodo_loading_cosine_missing" if not np.isfinite(cosine.iloc[i]) else "lodo_loading_cosine_below_prespecified_0.5")
        if row.comparison_role == "nuisance_only":
            why.append("function_already_used_as_adjustment_covariate_not_an_outcome_comparator")
        if not row.finite_adjusted_effect:
            why.append("adjusted_effect_nonfinite_or_zero_residual_variance")
        reasons.append("eligible" if not why else "|".join(why))
    df["eligibility_reason"] = reasons
    # Effects are preserved verbatim; eligibility is the only inferential gate changed.
    workflow.tsv(df, out / "target_state_association_by_donor_reliable.tsv")
    summary = workflow.aggregate_associations(df.to_dict("records"), args.seed)
    summary["comparison_role"] = np.where(summary.state.str.match(r"^P[0-9]+$"), "learned_program",
                                           np.where(summary.state.isin(NUISANCE_BASELINES), "nuisance_only", "predefined_function_comparator"))
    summary["lodo_matching_gate"] = np.where(summary.comparison_role.eq("learned_program"), "loading_cosine>=0.5", "not_applicable")
    workflow.tsv(summary, out / "target_state_association_summary_reliable.tsv")
    gate_counts = (df.groupby(["state", "scope", "comparison_role", "eligibility_reason"], dropna=False)
                   .size().rename("candidate_donor_rows").reset_index())
    workflow.tsv(gate_counts, out / "eligibility_reason_counts.tsv")
    match_rows = df.loc[program & df.scope.eq("all"), ["donor_id", "state", "lodo_loading_cosine", "program_matching_pass"]].drop_duplicates()
    if match_rows.duplicated(["donor_id", "state"]).any():
        raise ValueError("Inconsistent matching quality across candidate rows")
    workflow.tsv(match_rows, out / "program_match_by_donor.tsv")
    old = pd.read_csv(main / "target_state_association_summary.tsv", sep="\t")
    audit_cols = ["analysis", "target", "state", "scope", "donors_evaluable", "median_adjusted_spearman", "coherent_association_flag"]
    comparison = old[audit_cols].merge(summary[audit_cols], on=["analysis", "target", "state", "scope"],
                                       suffixes=("_original", "_reliable"), how="outer", validate="one_to_one")
    workflow.tsv(comparison, out / "original_vs_reliable_summary.tsv")
    ps = pd.read_csv(main / "program_summary.tsv", sep="\t")
    stable = set(ps.loc[workflow.bool_column(ps, "stable_program_flag"), "program"])
    usable = ps.loc[workflow.bool_column(ps, "stable_program_flag") & workflow.bool_column(ps, "variation_beyond_measured_identity_technical_factors_flag"), "program"]
    candidate_rows = summary[(summary.comparison_role == "learned_program") & summary.coherent_association_flag].copy()
    candidate_rows["stable_program_flag"] = candidate_rows.state.isin(stable)
    candidate_rows["stable_plus_residual_variation_flag"] = candidate_rows.state.isin(set(usable))
    inputs = [inputpath, main / "target_state_association_summary.tsv", main / "program_summary.tsv"]
    if args.weighted_results:
        weighted = Path(args.weighted_results)
        direction = pd.read_csv(weighted / "target_direction_sensitivity.tsv", sep="\t")
        loading = pd.read_csv(weighted / "program_loading_sensitivity.tsv", sep="\t")
        direction = direction[["target", "state", "scope", "weighted_all_main_cells", "reference_full_fit_same_cells"]]
        corrected = direction.merge(summary[["target", "state", "scope", "donors_evaluable", "median_adjusted_spearman", "coherent_association_flag", "comparison_role"]],
                                    on=["target", "state", "scope"], how="left", validate="one_to_one")
        corrected = corrected.rename(columns={"median_adjusted_spearman": "reliable_lodo_median_adjusted_spearman",
                                               "donors_evaluable": "reliable_lodo_donors_evaluable",
                                               "coherent_association_flag": "reliable_lodo_coherent_association_flag"})
        corrected = corrected.merge(loading.rename(columns={"program": "state"}), on="state", how="left", validate="many_to_one")
        corrected["weighted_program_matching_pass"] = corrected.loading_cosine_with_main_reference >= MATCH_COSINE_MIN
        known = corrected[["weighted_all_main_cells", "reliable_lodo_median_adjusted_spearman"]].notna().all(axis=1)
        corrected["same_sign_as_reliable_lodo"] = np.where(known, np.sign(corrected.weighted_all_main_cells) == np.sign(corrected.reliable_lodo_median_adjusted_spearman), np.nan)
        corrected["weighted_direction_support_flag"] = (corrected.comparison_role.eq("learned_program") &
                                                          corrected.weighted_program_matching_pass &
                                                          corrected.reliable_lodo_coherent_association_flag.fillna(False).astype(bool) &
                                                          corrected.same_sign_as_reliable_lodo.eq(1))
        workflow.tsv(corrected, out / "weighted_direction_sensitivity_reliable.tsv")
        candidate_rows = candidate_rows.merge(corrected[["target", "state", "scope", "weighted_all_main_cells", "loading_cosine_with_main_reference", "weighted_seed_pairwise_cosine", "same_sign_as_reliable_lodo", "weighted_direction_support_flag"]],
                                             on=["target", "state", "scope"], how="left", validate="one_to_one")
        inputs += [weighted / "target_direction_sensitivity.tsv", weighted / "program_loading_sensitivity.tsv"]
    workflow.tsv(candidate_rows, out / "reliable_candidate_program_relations.tsv")
    function_roles = [{"function": name, "comparison_role": "nuisance_only" if "baseline_" + name in NUISANCE_BASELINES else "predefined_function_comparator",
                       "included_in_baseline_comparison": "baseline_" + name not in NUISANCE_BASELINES}
                      for name in workflow.FUNCTIONS]
    workflow.tsv(function_roles, out / "functional_baseline_comparison_roles.tsv")
    main_status = json.loads((main / "status.json").read_text(encoding="utf-8"))
    headline = {"status": "COMPLETED", "exit_code": 0, "started_utc": started, "completed_utc": workflow.utc(),
                "main_onfh_donors": main_status["main_onfh_donors"], "main_onfh_cells": main_status["main_onfh_cells"],
                "selected_k": main_status["selected_k"], "stable_programs": sorted(stable),
                "stable_programs_with_residual_variation": usable.tolist(),
                "all_original_donor_rows_retained": len(df), "original_evaluable_rows": int(df.original_evaluable.sum()),
                "rows_removed_by_program_match_gate": int((df.original_evaluable & program & ~df.program_matching_pass).sum()),
                "functional_comparison_baselines": 8, "nuisance_only_baselines": sorted(NUISANCE_BASELINES),
                "reliable_coherent_program_relations_all_EC": int(candidate_rows.scope.eq("all").sum()),
                "reliable_coherent_program_relations_within_subtype": int(candidate_rows.scope.ne("all").sum()),
                "reliable_coherent_stable_program_relations_all_EC": int((candidate_rows.scope.eq("all") & candidate_rows.stable_program_flag).sum()),
                "reliable_coherent_stable_program_relations_within_subtype": int((candidate_rows.scope.ne("all") & candidate_rows.stable_program_flag).sum()),
                "headline_targets_all_EC": sorted(set(candidate_rows.loc[candidate_rows.scope.eq("all") & candidate_rows.stable_program_flag, "target"])),
                "headline_targets_within_subtype": sorted(set(candidate_rows.loc[candidate_rows.scope.ne("all") & candidate_rows.stable_program_flag, "target"])),
                "original_results_modified": False, "NMF_refitted": False,
                "scope": "Prespecified program-match gate restored; donor-descriptive feasibility; not efficacy or independent predictive validation"}
    if "weighted_direction_support_flag" in candidate_rows:
        headline["weighted_direction_supported_reliable_stable_all_EC_relations"] = int((candidate_rows.scope.eq("all") & candidate_rows.stable_program_flag & candidate_rows.weighted_direction_support_flag.fillna(False)).sum())
        headline["weighted_direction_supported_reliable_stable_within_subtype_relations"] = int((candidate_rows.scope.ne("all") & candidate_rows.stable_program_flag & candidate_rows.weighted_direction_support_flag.fillna(False)).sum())
    workflow.json_write({"fixed_matching_threshold": MATCH_COSINE_MIN,
                         "reason": "LODO target associations must refer to a sufficiently matched reference program",
                         "method": "Preserve effects, change donor eligibility, rerun identical donor-equal aggregation and descriptive bootstrap",
                         "nuisance_baselines": sorted(NUISANCE_BASELINES),
                         "external_program_bridge": "Fixed-gene weighted response is not original NMF usage projection",
                         "original_main_script_sha256": workflow.digest(Path(workflow.__file__)),
                         "arguments": vars(args)}, out / "protocol.json")
    workflow.json_write([{"path": p, "sha256": workflow.digest(p), "bytes": p.stat().st_size} for p in inputs], out / "input_manifest.json")
    workflow.json_write(headline, out / "headline_summary.json")
    workflow.json_write(headline, out / "status.json")
    print(json.dumps(headline), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--main-results", required=True)
    parser.add_argument("--weighted-results")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--seed", type=int, default=20261028)
    args = parser.parse_args()
    try:
        run(args)
    except Exception as exc:
        output = Path(args.output_dir)
        output.mkdir(parents=True, exist_ok=True)
        workflow.json_write({"status": "FAILED", "exit_code": 1, "updated_utc": workflow.utc(), "error": str(exc), "traceback": traceback.format_exc()}, output / "status.json")
        raise
