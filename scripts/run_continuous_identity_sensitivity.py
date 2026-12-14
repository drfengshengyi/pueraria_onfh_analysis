#!/usr/bin/env python3
"""v8: continuous EC identity adjustment using frozen v7 held-out usage.

No feature selection, NMF fitting, state renaming, or choice of best adjustment.
The sole added analysis includes all four continuous subtype scores within each
fixed held-out subtype stratum. All candidates and null/unevaluable rows remain.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.util
import json
import os
import sys
import traceback
from pathlib import Path
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(key, "2")
import numpy as np
import pandas as pd
from scipy import io, sparse, stats
from threadpoolctl import threadpool_limits

EXPECTED_V7_SCRIPT_SHA256 = "6fa8ceb911dda0429c415d67ae22c08db0822936d701d6dbd1be34af2a44444f"
METHODS = ("v7_original_adjustment", "v8_continuous_identity")
NUISANCE = ("immediate_early_stress", "cell_cycle")
SCOPES = ("all", "arterial", "capillary", "venous", "lymphatic")
FOCUS = ("PPARG", "ALDH2", "HDAC6")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for part in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def load_frozen_workflow(path):
    if sha256(path) != EXPECTED_V7_SCRIPT_SHA256:
        raise ValueError("Frozen v7 helper script hash mismatch; no silent substitution")
    spec = importlib.util.spec_from_file_location("frozen_v7_state_helpers", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def covariate_rank_matrix(cov):
    return np.column_stack([stats.rankdata(cov[:, j]) for j in range(cov.shape[1])])


def covariate_diagnostics(cov):
    if not len(cov):
        return {"design_rank": 0, "residual_df": 0, "condition_number": np.nan}
    c = cov[:, np.std(cov, axis=0) > 1e-10]
    if c.shape[1]:
        c = (c - c.mean(axis=0)) / np.maximum(c.std(axis=0), 1e-8)
    design = np.column_stack([np.ones(len(cov)), c])
    singular = np.linalg.svd(design, compute_uv=False)
    rank = int(np.sum(singular > singular[0] * 1e-8))
    return {"design_rank": rank, "residual_df": int(len(cov) - rank),
            "condition_number": float(singular[0] / singular[-1]) if singular[-1] > 0 else np.inf}


def summarize_compare(summary, common_rows, wf):
    keys = ["target", "state", "scope"]
    wanted = ["donors_evaluable", "median_adjusted_spearman", "minimum_adjusted_spearman", "maximum_adjusted_spearman",
              "donors_positive", "donors_negative", "sign_consistency", "descriptive_donor_bootstrap_low",
              "descriptive_donor_bootstrap_high", "coherent_association_flag"]
    a = summary.loc[summary.analysis == METHODS[0], keys + wanted].rename(columns={c: "v7_" + c for c in wanted})
    b = summary.loc[summary.analysis == METHODS[1], keys + wanted].rename(columns={c: "v8_" + c for c in wanted})
    comparison = a.merge(b, on=keys, how="outer", validate="one_to_one")
    common_donors = (common_rows[common_rows.common_eligible].groupby(keys).donor_id
                     .agg(lambda x: "|".join(sorted(set(x)))).rename("common_donor_ids").reset_index())
    comparison = comparison.merge(common_donors, on=keys, how="left", validate="one_to_one")
    comparison["common_donor_ids"] = comparison.common_donor_ids.fillna("")
    comparison["median_rho_change_v8_minus_v7"] = comparison.v8_median_adjusted_spearman - comparison.v7_median_adjusted_spearman
    comparison["absolute_median_rho_change"] = comparison.v8_median_adjusted_spearman.abs() - comparison.v7_median_adjusted_spearman.abs()
    finite = comparison[["v7_median_adjusted_spearman", "v8_median_adjusted_spearman"]].notna().all(axis=1)
    comparison["same_median_direction"] = np.where(finite, np.sign(comparison.v7_median_adjusted_spearman) == np.sign(comparison.v8_median_adjusted_spearman), np.nan)
    comparison["v7_flag_retained_in_v8"] = comparison.v7_coherent_association_flag & comparison.v8_coherent_association_flag
    comparison["relation_role"] = np.where(comparison.state.str.startswith("P"), "learned_program", "fixed_function_baseline")
    return comparison


def run(args):
    out = Path(args.output_dir)
    v7 = Path(args.v7_results)
    reliable = Path(args.v7_reliable_results)
    inp = Path(args.input_dir)
    for original in (v7, reliable, inp):
        if out.resolve() == original.resolve() or original.resolve() in out.resolve().parents:
            raise ValueError("v8 output must be outside all frozen v7 input/result directories")
    wf = load_frozen_workflow(Path(args.v7_script))
    out.mkdir(parents=True, exist_ok=True)
    (out / "tables").mkdir(exist_ok=True)
    begun = wf.utc()
    def progress(stage, **detail):
        obj = {"status": "RUNNING", "started_utc": begun, "stage": stage, "updated_utc": wf.utc(), **detail}
        wf.json_write(obj, out / "status.json")
        print(json.dumps(obj), flush=True)
    progress("input_validation")
    source_status = json.loads((v7 / "status.json").read_text(encoding="utf-8"))
    reliable_status = json.loads((reliable / "status.json").read_text(encoding="utf-8"))
    if source_status.get("exit_code") != 0 or reliable_status.get("exit_code") != 0:
        raise ValueError("Both frozen v7 analyses must have completed successfully")
    paths = [inp / "counts.mtx", inp / "gene_metadata.tsv", inp / "cell_metadata.tsv",
             v7 / "tables/lodo_heldout_cell_usage.tsv", v7 / "tables/program_lodo_stability.tsv",
             v7 / "tables/target_state_association_by_donor.tsv", v7 / "frozen_candidate_genes.tsv",
             reliable / "target_state_association_summary_reliable.tsv", Path(args.v7_script)]
    manifest = [{"path": p, "bytes": p.stat().st_size, "sha256": sha256(p)} for p in paths]
    wf.json_write(manifest, out / "input_manifest.json")
    original_hash = {Path(item["path"]).name: item["sha256"] for item in json.loads((v7 / "input_manifest.json").read_text(encoding="utf-8"))}
    for entry in manifest[:3]:
        if entry["sha256"] != original_hash.get(Path(entry["path"]).name):
            raise ValueError("Input changed from v7: " + str(entry["path"]))
    frozen = pd.read_csv(v7 / "frozen_candidate_genes.tsv", sep="\t")
    targets = sorted(set(frozen.gene.astype(str)))
    if len(targets) != 32:
        raise ValueError("Expected the complete frozen 32-candidate set")
    excluded = set(targets)
    genes = pd.read_csv(inp / "gene_metadata.tsv", sep="\t").gene.astype(str).to_numpy()
    md = pd.read_csv(inp / "cell_metadata.tsv", sep="\t").reset_index(drop=True)
    md["donor_id"] = md.donor_id.astype(str).str.lower()
    donor = md.donor_id.to_numpy()
    train = np.flatnonzero(wf.bool_column(md, "analysis_keep") & md.donor_id.str.startswith("onfh").to_numpy())
    donors = sorted(set(donor[train]))
    if len(donors) != 6 or len(train) != source_status["main_onfh_cells"]:
        raise ValueError("Frozen six-donor main cohort changed")
    usage = pd.read_csv(v7 / "tables/lodo_heldout_cell_usage.tsv", sep="\t")
    programs = ["P" + str(i + 1) for i in range(source_status["selected_k"])]
    if len(programs) != 6 or usage.cell_id.duplicated().any() or set(usage.cell_id) != set(md.loc[train, "cell_id"]):
        raise ValueError("Frozen usage must contain all and only main ONFH cells and six programs")
    usage = usage.set_index("cell_id")
    if not np.isfinite(usage[programs].to_numpy()).all():
        raise ValueError("Nonfinite frozen held-out usage")
    for d in donors:
        ids = md.loc[train[donor[train] == d], "cell_id"]
        if not usage.loc[ids, "donor_id"].eq(d).all():
            raise ValueError("Cell/donor mismatch in frozen held-out usage")
    lodo = pd.read_csv(v7 / "tables/program_lodo_stability.tsv", sep="\t")
    cosine = lodo.set_index(["donor_id", "program"]).loading_cosine_original_expression_scale.to_dict()
    if len(cosine) != 36:
        raise ValueError("Expected six programs times six frozen donor matches")
    original = pd.read_csv(v7 / "tables/target_state_association_by_donor.tsv", sep="\t")
    original = original.set_index(["donor_id", "target", "state", "scope"])
    if not original.index.is_unique:
        raise ValueError("Repeated donor/target/state/scope in original results")
    raw = sparse.csr_matrix(io.mmread(inp / "counts.mtx").T, dtype=float)
    if raw.shape != (len(md), len(genes)) or np.any(raw.data < 0) or np.any(raw.data != np.round(raw.data)):
        raise ValueError("Invalid raw count interface")
    umi = np.asarray(raw.sum(axis=1)).ravel()
    md["log1p_umi"] = np.log1p(umi)
    md["log1p_genes"] = np.log1p(np.diff(raw.indptr))
    mitochondrial = np.array([g.startswith("MT-") for g in genes])
    md["percent_mt"] = np.asarray(raw[:, mitochondrial].sum(axis=1)).ravel() / umi * 100
    logx = (sparse.diags(10000 / umi) @ raw).tocsr()
    logx.data = np.log1p(logx.data)
    lookup = {g: j for j, g in enumerate(genes)}
    functions = [f for f in wf.FUNCTIONS if f not in NUISANCE]
    states = programs + ["baseline_" + f for f in functions]
    if len(functions) != 8:
        raise ValueError("Expected eight independent comparison baselines")
    protocol = {"version": "v8_continuous_identity_fixed_usage_v1", "created_utc": begun,
                "frozen_v7_script_sha256": EXPECTED_V7_SCRIPT_SHA256, "arguments": vars(args),
                "analysis_unit": "donor", "candidates": targets, "programs": programs, "functional_baselines": functions,
                "nuisance_only_panels": list(NUISANCE), "scope_order": list(SCOPES),
                "v7_original_adjustment": {"all_EC": "depth, detected genes, mitochondrial fraction, four continuous subtype scores, stress, cycle",
                                           "within_subtype": "depth, detected genes, mitochondrial fraction, stress, cycle"},
                "v8_continuous_identity": "same covariates as v7 all-EC adjustment in every fixed subtype stratum; all four identity scores always included",
                "arterial_capillary_gradient": "Both component scores are included; their difference is saved as a descriptive coordinate, not an extra collinear covariate",
                "covariate_transform": "Rank each variable within the same held-out donor and scope; OLS residualize ranks with intercept using frozen v7 helper; correlate residual ranks",
                "score_reconstruction": "Frozen gene panels excluding every candidate; mean/SD estimated only from the other five donors; held-out subtype labels recomputed exactly as v7",
                "no_refits": "No NMF, feature selection, gene weights, program matching, cell selection or candidate selection is changed",
                "donor_row_gate": "same >=20 cells, >=5 target-detected cells and >=10% target detection; program cosine>=0.5; finite adjusted effect",
                "descriptive_relation_flag": ">=4 evaluable donors, abs(median adjusted rho)>=0.15, >=75% same sign; not a significance or accuracy threshold",
                "fair_comparison": "Report both method-specific availability and the exact common donor set per target/state/scope; preserve every donor row including empty scopes",
                "selection_policy": "No search or selection of the best covariate model; v8 identity adjustment is the prespecified primary sensitivity",
                "inference_limit": "LODO is within-cohort stability at previously selected k; not independent prediction; no efficacy/accuracy/p-value claim"}
    wf.json_write(protocol, out / "protocol.json")
    wf.tsv(frozen, out / "frozen_candidate_genes.tsv")
    rows, coverage, reconstruction, diagnostics, state_variation, score_exports = [], [], [], [], [], []
    for d in donors:
        progress("donor_sensitivity", current_donor=d)
        training = train[donor[train] != d]
        held = train[donor[train] == d]
        panels, subtype, _ = wf.panel_scores(logx, raw, training, genes, excluded)
        held_ids = md.loc[held, "cell_id"]
        w = usage.loc[held_ids, programs].to_numpy()
        state_values = {label: w[:, p] for p, label in enumerate(programs)}
        state_values.update({"baseline_" + f: panels.loc[held, "function_" + f].to_numpy() for f in functions})
        exported = pd.concat([md.loc[held, ["cell_id", "donor_id", "log1p_umi", "log1p_genes", "percent_mt"]].reset_index(drop=True),
                              panels.loc[held].reset_index(drop=True)], axis=1)
        exported["heldout_heuristic_subtype"] = subtype[held]
        exported["arterial_minus_capillary_score"] = exported.subtype_arterial - exported.subtype_capillary
        score_exports.append(exported)
        technical = md.loc[held, ["log1p_umi", "log1p_genes", "percent_mt"]].to_numpy()
        identity = panels.loc[held, ["subtype_" + s for s in wf.SUBTYPES]].to_numpy()
        nuisance = panels.loc[held, ["function_" + s for s in NUISANCE]].to_numpy()
        for scope in SCOPES:
            mask = np.ones(len(held), bool) if scope == "all" else subtype[held] == scope
            n = int(mask.sum())
            old_cov = np.column_stack([technical, identity, nuisance])[mask] if scope == "all" else np.column_stack([technical, nuisance])[mask]
            new_cov = np.column_stack([technical, identity, nuisance])[mask]
            covs = {METHODS[0]: old_cov, METHODS[1]: new_cov}
            rankcov = {method: covariate_rank_matrix(c) if n else np.empty((0, c.shape[1])) for method, c in covs.items()}
            state_residuals = {}
            for method in METHODS:
                diagnostics.append({"donor_id": d, "scope": scope, "analysis": method, "cells": n,
                                    "requested_covariates": covs[method].shape[1], **covariate_diagnostics(rankcov[method])})
                for state in states:
                    state_rank = stats.rankdata(state_values[state][mask])
                    resid = wf.residual(state_rank, rankcov[method]) if n else np.empty(0)
                    state_residuals[method, state] = resid
                    variance = np.var(state_rank) if n else np.nan
                    state_variation.append({"donor_id": d, "scope": scope, "analysis": method, "state": state,
                                            "cells": n, "rank_residual_variance_fraction": float(np.var(resid) / variance) if variance > 1e-12 else np.nan})
            for target in targets:
                supplied = target in lookup
                y = logx[held, lookup[target]].toarray().ravel()[mask] if supplied else np.full(n, np.nan)
                detected = raw[held, lookup[target]].toarray().ravel()[mask] > 0 if supplied else np.zeros(n, bool)
                det = int(detected.sum()) if supplied else None
                fraction = det / n if supplied and n else np.nan
                original_gate = bool(supplied and n >= 20 and det >= 5 and fraction >= .1)
                coverage.append({"donor_id": d, "target": target, "scope": scope, "cells": n, "target_source_supplied": supplied,
                                 "target_detected_cells": det, "target_detection_fraction": fraction,
                                 "count_detection_gate_pass": original_gate,
                                 "mean_log_normalized_target_expression": float(np.mean(y)) if supplied and n else np.nan})
                yrank = stats.rankdata(y) if original_gate else None
                yres = {method: wf.residual(yrank, rankcov[method]) if original_gate else None for method in METHODS}
                for state in states:
                    is_program = state in programs
                    match = cosine[d, state] if is_program else np.nan
                    match_pass = bool(not is_program or match >= .5)
                    for method in METHODS:
                        rho = wf.corr(yres[method], state_residuals[method, state]) if original_gate else np.nan
                        evaluable = bool(original_gate and match_pass and np.isfinite(rho))
                        why = []
                        if not supplied: why.append("target_not_supplied")
                        if n < 20: why.append("fewer_than_20_scope_cells")
                        if supplied and (det is None or det < 5): why.append("fewer_than_5_target_detected_cells")
                        if supplied and (not np.isfinite(fraction) or fraction < .1): why.append("target_detection_fraction_below_0.10")
                        if not match_pass: why.append("program_lodo_cosine_below_0.5")
                        if original_gate and not np.isfinite(rho): why.append("nonfinite_adjusted_effect")
                        row = {"analysis": method, "donor_id": d, "target": target, "state": state, "scope": scope,
                               "cells": n, "target_source_supplied": supplied, "target_detected_cells": det,
                               "target_detection_fraction": fraction, "original_count_detection_gate": original_gate,
                               "lodo_loading_cosine": match, "program_matching_pass": match_pass,
                               "adjusted_spearman": rho, "evaluable": evaluable,
                               "eligibility_reason": "eligible" if not why else "|".join(why),
                               "candidate_excluded_from_state_features": True, "independent_sampling_unit": "donor"}
                        rows.append(row)
                        if method == METHODS[0]:
                            key = (d, target, state, scope)
                            if key in original.index:
                                old = original.loc[key]
                                oldrho = old.adjusted_spearman
                                effects_match = (not np.isfinite(oldrho) and not np.isfinite(rho)) or (np.isfinite(oldrho) and np.isfinite(rho) and abs(oldrho - rho) < 1e-8)
                                reconstruction.append({"donor_id": d, "target": target, "state": state, "scope": scope,
                                                       "original_cells": int(old.cells), "reproduced_cells": n,
                                                       "original_rho": oldrho, "reproduced_rho": rho,
                                                       "absolute_rho_difference": abs(oldrho - rho) if np.isfinite(oldrho) and np.isfinite(rho) else np.nan,
                                                       "cells_match": int(old.cells) == n, "effects_match": effects_match})
                            elif n:
                                raise ValueError("Unexpected nonempty donor scope absent from frozen v7: " + str(key))
    wf.tsv(pd.concat(score_exports, ignore_index=True), out / "tables/heldout_cell_continuous_identity_scores.tsv")
    wf.tsv(coverage, out / "tables/target_coverage_by_donor_scope.tsv")
    wf.tsv(diagnostics, out / "tables/covariate_design_diagnostics.tsv")
    wf.tsv(state_variation, out / "tables/state_rank_variation_after_adjustment.tsv")
    audit = pd.DataFrame(reconstruction)
    wf.tsv(audit, out / "tables/v7_effect_reproduction_audit.tsv")
    if not audit.cells_match.all() or not audit.effects_match.all():
        raise ValueError("v7 row reproduction failed; do not interpret v8 comparisons")
    df = pd.DataFrame(rows)
    expected_rows = 2 * len(donors) * len(targets) * len(states) * len(SCOPES)
    if len(df) != expected_rows:
        raise ValueError("Complete candidate/donor/state/scope grid missing rows")
    wf.tsv(df, out / "tables/all_candidate_donor_relations.tsv")
    keys = ["donor_id", "target", "state", "scope"]
    a = df[df.analysis == METHODS[0]][keys + ["evaluable", "adjusted_spearman", "eligibility_reason"]]
    b = df[df.analysis == METHODS[1]][keys + ["evaluable", "adjusted_spearman", "eligibility_reason"]]
    paired = a.merge(b, on=keys, suffixes=("_v7", "_v8"), how="outer", validate="one_to_one")
    paired["common_eligible"] = paired.evaluable_v7 & paired.evaluable_v8
    paired["rho_change_v8_minus_v7"] = paired.adjusted_spearman_v8 - paired.adjusted_spearman_v7
    wf.tsv(paired, out / "tables/common_donor_paired_relations.tsv")
    method_summary = wf.aggregate_associations(df.to_dict("records"), args.seed)
    wf.tsv(method_summary, out / "method_specific_summary.tsv")
    # Fair summaries use exactly the same donor set for both compared methods.
    common_lookup = paired.set_index(keys).common_eligible
    common = df.copy()
    common["evaluable"] = [bool(common_lookup.loc[tuple(row)]) for row in common[keys].itertuples(index=False, name=None)]
    common_summary = wf.aggregate_associations(common.to_dict("records"), args.seed)
    wf.tsv(common_summary, out / "common_donor_summary.tsv")
    comparison = summarize_compare(common_summary, paired, wf)
    comparison = comparison.merge(frozen, left_on="target", right_on="gene", how="left", validate="many_to_one")
    wf.tsv(comparison, out / "complete_candidate_comparison.tsv")
    wf.tsv(comparison[comparison.target.isin(FOCUS)], out / "PPARG_ALDH2_HDAC6_complete_comparison.tsv")
    wf.tsv(paired[paired.target.isin(FOCUS)], out / "tables/PPARG_ALDH2_HDAC6_by_donor.tsv")
    # Original reliable summary must also reproduce on method-specific donors.
    oldsummary = pd.read_csv(reliable / "target_state_association_summary_reliable.tsv", sep="\t")
    oldsummary = oldsummary[oldsummary.state.isin(states)]
    reproduced = method_summary[method_summary.analysis == METHODS[0]]
    check = oldsummary.merge(reproduced, on=["target", "state", "scope"], suffixes=("_saved", "_reproduced"), how="outer", validate="one_to_one")
    for field in ("donors_evaluable", "median_adjusted_spearman", "coherent_association_flag"):
        oldvalues, newvalues = check[field + "_saved"], check[field + "_reproduced"]
        if field == "median_adjusted_spearman":
            same = (oldvalues.isna() & newvalues.isna()) | np.isclose(oldvalues.astype(float), newvalues.astype(float), atol=1e-8, rtol=0, equal_nan=True)
        else:
            same = oldvalues.eq(newvalues)
        check[field + "_matches"] = same
    wf.tsv(check, out / "tables/v7_reliable_summary_reproduction.tsv")
    if not check[[c for c in check if c.endswith("_matches")]].all().all():
        raise ValueError("Saved v7 reliable summary did not reproduce")
    all_ec = paired[paired.scope == "all"]
    all_ec_equal = np.allclose(all_ec.adjusted_spearman_v7, all_ec.adjusted_spearman_v8, atol=1e-10, rtol=0, equal_nan=True)
    if not all_ec_equal:
        raise ValueError("All-EC equivalence control failed despite identical covariates")
    learned = comparison[comparison.relation_role == "learned_program"]
    count_summary = []
    for scope in SCOPES:
        sub = learned[learned.scope == scope]
        count_summary.append({"scope": scope, "candidate_program_pairs": len(sub),
                              "v7_common_donor_coherent_relations": int(sub.v7_coherent_association_flag.sum()),
                              "v8_common_donor_coherent_relations": int(sub.v8_coherent_association_flag.sum()),
                              "v7_relations_retained_under_continuous_adjustment": int(sub.v7_flag_retained_in_v8.sum())})
    wf.tsv(count_summary, out / "scope_relation_counts.tsv")
    validation = {"v7_source_effects_reproduced": bool(audit.effects_match.all()), "v7_source_cell_counts_reproduced": bool(audit.cells_match.all()),
                  "max_absolute_reproduction_difference": audit.absolute_rho_difference.max(),
                  "v7_reliable_summary_reproduced": True, "all_EC_identical_covariate_control_passed": bool(all_ec_equal),
                  "all_32_candidates_retained": len(targets) == 32, "all_6_programs_8_baselines_retained": len(states) == 14,
                  "complete_donor_candidate_grid": len(df) == expected_rows, "heldout_usage_cells": len(usage),
                  "input_hashes_match_v7": True, "NMF_refitted": False, "candidate_state_selection_changed": False}
    wf.json_write(validation, out / "validation.json")
    final = {"status": "COMPLETED", "exit_code": 0, "started_utc": begun, "completed_utc": wf.utc(),
             "main_onfh_donors": len(donors), "main_onfh_cells": len(train), "targets": len(targets), "programs": len(programs),
             "functional_comparison_baselines": len(functions), "scope_count": len(SCOPES), "donor_effect_rows": len(df),
             "paired_common_donor_rows": len(paired), "complete_comparison_rows": len(comparison),
             "learned_program_relation_counts_by_scope": count_summary,
             "focus_arterial_P3_P5": comparison[(comparison.target.isin(FOCUS)) & (comparison.scope == "arterial") & (comparison.state.isin(["P3", "P5"]))]
                [["target", "state", "common_donor_ids", "v7_donors_evaluable", "v7_median_adjusted_spearman", "v8_median_adjusted_spearman", "v7_coherent_association_flag", "v8_coherent_association_flag"]].to_dict("records"),
             "NMF_refitted": False, "cell_level_inference": False, "independent_predictive_validation": False,
             "conclusion_scope": "Fixed-model continuous identity sensitivity; no true target-ranking accuracy claim"}
    wf.json_write(final, out / "headline_summary.json")
    wf.json_write(final, out / "status.json")
    print(json.dumps(wf.utc()) + " COMPLETED", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--v7-results", required=True)
    parser.add_argument("--v7-reliable-results", required=True)
    parser.add_argument("--v7-script", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--seed", type=int, default=20261028)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    try:
        with threadpool_limits(limits=args.threads):
            run(args)
    except Exception as exc:
        output = Path(args.output_dir)
        output.mkdir(parents=True, exist_ok=True)
        (output / "status.json").write_text(json.dumps({"status": "FAILED", "exit_code": 1,
            "error": str(exc), "traceback": traceback.format_exc()}, ensure_ascii=False, indent=2), encoding="utf-8")
        raise
