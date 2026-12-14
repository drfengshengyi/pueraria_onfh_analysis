#!/usr/bin/env python3
"""Frozen 14-representation external comparison using the unchanged v8 core."""
from __future__ import annotations

import argparse
import json
import platform
from pathlib import Path
import sys
import traceback

import numpy as np
import pandas as pd
import specificity_core_v8 as core

BASELINES = (
    "inflammatory_adhesion", "barrier_junction", "angiogenic_response",
    "flow_homeostasis", "oxidative_response", "hypoxia_glycolysis",
    "unfolded_protein_response", "mitochondrial_respiration",
)
EXPECTED_INPUT_HASHES = {
    "panels": "6e5f1bf7a6098133d7dded9dff376c0ea6d3d1c0019b5770fb3ac5f2915e015f",
    "weights": "f96bdd394c61f46992a0c03664473fd9bc7734a3fce44645df74a670e7d125dd",
    "bone": "0eae60d8b98dbf4de9b33a19d7146544769e4a5863c959ca9d32386a6446937d",
    "pparg": "89fef4cdd172b5c7c322eb6a7e1457e33c44b33148e04baf0aa199b220fbade6",
}
EXPECTED_CORE_HASH = "2e216331c1db93e5b351f3c6c6a9090b8cd9602f3582bbefdca4dd5c09237f05"
ADJUSTMENTS = ("raw", "union1535_centered")
CONTRASTS = ("GSE60332_hydrocortisone_minus_control",
             "GSE206927_PPARG_KD_minus_NC_NT", "GSE206927_PPARG_KD_minus_NC_oxLDL")


def tsv(rows, path):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False, na_rep="NA")


def resolve_paths(root):
    if (root / "results/state_01").exists():
        result = root / "results"
        inputs = root / "inputs"
        source = inputs
        processed = inputs
        candidates = inputs / "frozen_candidate_genes.tsv"
    else:
        result = root / "cloud_snapshot_01/results"
        inputs = root / "cloud_snapshot_01/inputs"
        source = root / "identity"
        processed = root / "evidence/processed"
        candidates = root / "evidence/frozen_candidate_genes.tsv"
    return dict(weights=result / "state_01/program_gene_weights.tsv",
                panels=result / "state_01/predefined_gene_sets.json",
                bone=processed / "GSE60332_gene_log2ratio.tsv.gz",
                pparg=processed / "GSE206927_gene_tpm.tsv.gz",
                candidates=candidates, counts=source / "counts.mtx",
                genes=source / "gene_metadata.tsv", cells=source / "cell_metadata.tsv",
                previous_scores=result / "external_bridge_01/program_scores_by_sample.tsv")


def build_definitions(weights_path, panels_path, candidates):
    nmf_universe, nmf_defs = core.load_definitions(weights_path, candidates)
    panels = json.loads(panels_path.read_text(encoding="utf-8"))
    if set(panels["excluded_candidate_genes"]) != candidates:
        raise AssertionError("Candidate exclusion lists disagree")
    if set(panels["functional"]) - {"immediate_early_stress", "cell_cycle"} != set(BASELINES):
        raise AssertionError("Expected exactly eight functional baseline panels")
    baselines = {}
    for name in BASELINES:
        supplied = panels["functional"][name]
        if len(supplied) != len(set(supplied)):
            raise AssertionError("Duplicate genes in baseline " + name)
        members = sorted(set(supplied) - candidates)
        baselines[name] = pd.Series(1.0, index=members)
    universe = sorted(set(nmf_universe).union(*(set(x.index) for x in baselines.values())))
    if len(nmf_universe) != 1500 or len(universe) != 1535 or set(universe) & candidates:
        raise AssertionError("Frozen comparison universe/exclusions changed")
    definitions = []
    for definition in core.DEFINITIONS:
        definitions += [(d, p, w, "NMF") for d, p, w in nmf_defs if d == definition]
        definitions += [(definition, b, baselines[b], "fixed_panel") for b in BASELINES]
    return nmf_universe, universe, definitions, baselines


def correct_reference(rows):
    df = pd.DataFrame(rows)
    raw = df.loc[df.adjustment.eq("raw")].copy()
    for definition, ix in raw.groupby("definition").groups.items():
        selected = raw.loc[ix]
        if len(ix) != 42 or selected.duplicated(["representation", "contrast"]).any():
            raise AssertionError("Expected 42 distinct conditional hypotheses")
        if set(selected.contrast) != set(CONTRASTS):
            raise AssertionError("External contrasts incomplete")
        raw.loc[ix, "q_BH_42"] = core.p_adjust(selected.p_conditional_weight_reference)
        raw.loc[ix, "q_BY_42"] = core.p_adjust(selected.p_conditional_weight_reference, by=True)
    return df.merge(raw[["definition", "representation", "contrast", "q_BH_42", "q_BY_42"]],
                    on=["definition", "representation", "contrast"], validate="many_to_one")


def correct_donor(rows):
    df = pd.DataFrame(rows)
    for definition, ix in df.groupby("definition").groups.items():
        if len(ix) != 28 or df.loc[ix].duplicated(["representation", "adjustment"]).any():
            raise AssertionError("Expected 28 distinct paired-donor hypotheses")
        df.loc[ix, "q_BH_28"] = core.p_adjust(df.loc[ix, "p_exact_sign_flip"])
        df.loc[ix, "q_BY_28"] = core.p_adjust(df.loc[ix, "p_exact_sign_flip"], by=True)
    return df


def main(args):
    root, out = Path(args.v7_root).resolve(), Path(args.out).resolve()
    if out == root or root in out.parents:
        raise ValueError("Output must be outside old v7 root")
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("Use a fresh output directory")
    out.mkdir(parents=True, exist_ok=True)
    own = Path(__file__).resolve().parent
    paths = resolve_paths(root)
    input_manifest = {k: dict(path=str(p), bytes=p.stat().st_size, sha256=core.sha(p)) for k, p in paths.items()}
    for name, expected in EXPECTED_INPUT_HASHES.items():
        if input_manifest[name]["sha256"] != expected:
            raise AssertionError("v11 frozen input hash mismatch: " + name)
    if core.sha(own / "specificity_core_v8.py") != EXPECTED_CORE_HASH:
        raise AssertionError("v8 scientific core changed")
    protocol = dict(status="FROZEN_BEFORE_V16_COMPARISON", started_utc=core.utc(),
                    followup_after_existing_NMF_external_results=True, arguments=vars(args),
                    protocol=(own / "protocol_frozen.md").read_text(encoding="utf-8"),
                    protocol_sha256=core.sha(own / "protocol_frozen.md"), script_sha256=core.sha(__file__),
                    core_sha256=core.sha(own / "specificity_core_v8.py"), inputs=input_manifest,
                    permutations=2000, seed=20261201, min_coverage=.60,
                    software=dict(python=sys.version, numpy=np.__version__, pandas=pd.__version__,
                                  platform=platform.platform()))
    core.write_json(protocol, out / "protocol.json")
    candidates = set(pd.read_csv(paths["candidates"], sep="\t").gene)
    if len(candidates) != 32:
        raise AssertionError("Expected 32 frozen candidates")
    nmf_universe, universe, definitions, baselines = build_definitions(paths["weights"], paths["panels"], candidates)
    tsv([dict(gene=g, in_NMF_universe=g in nmf_universe,
              baseline_membership="|".join(b for b in BASELINES if g in baselines[b].index)) for g in universe],
        out / "frozen_union1535_gene_universe.tsv")
    overlaps = []
    for definition, name, w, kind in definitions:
        if kind == "NMF":
            for baseline, bw in baselines.items():
                common = sorted(set(w.index) & set(bw.index))
                overlaps.append(dict(definition=definition, program=name, baseline=baseline,
                                     program_positive_genes=len(w), baseline_genes=len(bw),
                                     overlap_genes=len(common), overlap_symbols="|".join(common),
                                     jaccard=len(common) / len(set(w.index) | set(bw.index))))
    tsv(overlaps, out / "program_baseline_gene_overlap.tsv")
    bone, tpm = core.read_matrix(paths["bone"]), core.read_matrix(paths["pparg"])
    if bone.shape[1] != 8 or tpm.shape[1] != 12 or (tpm < 0).any().any():
        raise AssertionError("External sample counts or TPM scale invalid")
    print("Compute discovery matching for 1535-gene union", flush=True)
    bone_features, source_donors = core.bone_matching_features(paths["counts"], paths["genes"], paths["cells"], universe)
    tsv(source_donors, out / "discovery_donor_matching_audit.tsv")
    groups = {"NT_NC": [c for c in tpm if c.startswith("NT-NC_")],
              "NT_KD": [c for c in tpm if c.startswith("NT-PPARG KD_")],
              "OX_NC": [c for c in tpm if c.startswith("OxLDL-NC_")],
              "OX_KD": [c for c in tpm if c.startswith("OxLDL-PPARG KD_")]}
    if any(len(v) != 3 for v in groups.values()):
        raise AssertionError("PPARG sample group labels unresolved")
    logtpm = np.log2(tpm + 1)
    controls = groups["NT_NC"] + groups["OX_NC"]
    pp_features = pd.DataFrame(dict(gene=tpm.index, match_mean=logtpm[controls].mean(axis=1).to_numpy(),
                                    match_detection=(tpm[controls] > 0).mean(axis=1).to_numpy()))
    allrows, signrows, patternrows, samplerows, coverrows, weightrows = [], [], [], [], [], []
    invariants, balance_rows, translate_rows, backgrounds, old_scores = [], [], [], [], []
    strata_info, baseline_equality = {}, []
    seeds = np.random.SeedSequence(20261201).spawn(2)
    for dataset, matrix, features, seed in [("GSE60332", bone, bone_features, seeds[0]),
                                           ("GSE206927", logtpm, pp_features, seeds[1])]:
        observed_genes = sorted(set(universe) & set(matrix.index))
        old_genes = sorted(set(nmf_universe) & set(matrix.index))
        x = matrix.loc[observed_genes].to_numpy(float)
        feat = features.set_index("gene").loc[observed_genes].reset_index()
        strata, strata_info[dataset] = core.make_strata(feat)
        tsv(strata, out / f"{dataset}_matching_strata.tsv")
        strata_info[dataset]["source"] = "six discovery donors equally weighted" if dataset == "GSE60332" else "six NC samples"
        vectors, covered = [], []
        for definition, name, full, kind in definitions:
            w0 = full.reindex(observed_genes, fill_value=0).to_numpy(float)
            if w0.sum() <= 0:
                raise AssertionError("No measured weight for " + name)
            coverage = float(w0.sum() / full.sum())
            w = w0 / w0.sum()
            vectors.append(w); covered.append(coverage)
            coverrows.append(dict(dataset=dataset, definition=definition, representation=name, kind=kind,
                                  union_genes=len(universe), observed_union_genes=len(observed_genes),
                                  frozen_positive_genes=len(full), observed_positive_genes=int((w > 0).sum()),
                                  weight_coverage=coverage, adequate_coverage=coverage >= .60,
                                  effective_weight_gene_number=1.0 / float(np.sum(w*w))))
            for code in sorted(strata.stratum.unique()):
                mask = strata.stratum.to_numpy() == code
                weightrows.append(dict(dataset=dataset, definition=definition, representation=name,
                                       stratum=int(code), genes=int(mask.sum()), nonzero_weights=int((w[mask] > 0).sum()),
                                       normalized_weight_sum=float(w[mask].sum())))
        w = np.stack(vectors)
        samples, bg, oldbg = w @ x, x.mean(axis=0), matrix.loc[old_genes].to_numpy(float).mean(axis=0)
        for i, sample in enumerate(matrix.columns):
            backgrounds.append(dict(dataset=dataset, sample=sample, observed_union_genes=len(observed_genes),
                                    observed_NMF_genes=len(old_genes), union1535_background=float(bg[i]),
                                    old_NMF_background=float(oldbg[i]), background_change=float(bg[i]-oldbg[i])))
        if dataset == "GSE60332":
            effects, bgeffects, contrasts = x.mean(axis=1, keepdims=True), np.array([bg.mean()]), [CONTRASTS[0]]
        else:
            pos = {c: i for i, c in enumerate(matrix.columns)}
            effects, bgeffects = [], []
            for normal, kd in [("NT_NC", "NT_KD"), ("OX_NC", "OX_KD")]:
                ni, ki = [pos[c] for c in groups[normal]], [pos[c] for c in groups[kd]]
                effects.append(x[:, ki].mean(axis=1)-x[:, ni].mean(axis=1))
                bgeffects.append(bg[ki].mean()-bg[ni].mean())
            effects, bgeffects, contrasts = np.column_stack(effects), np.array(bgeffects), list(CONTRASTS[1:])
        observed = w @ effects
        matching = strata[["match_mean", "match_detection"]].to_numpy()
        print(f"{dataset}: {len(observed_genes)} observed union genes; {strata.stratum.nunique()} strata; 2000 shared permutations", flush=True)
        null, balance, checks = core.permute_weight_statistics(w, strata.stratum, effects, matching, 2000, seed)
        np.savez_compressed(out / f"{dataset}_conditional_null.npz", null_raw=null, observed_raw=observed,
                            background_effect=bgeffects, matching_null=balance, genes=np.array(observed_genes),
                            definitions=np.array([d for d, p, f, k in definitions]),
                            representations=np.array([p for d, p, f, k in definitions]), contrasts=np.array(contrasts))
        for baseline in BASELINES:
            ids = [i for i, (d, p, f, k) in enumerate(definitions) if p == baseline]
            equal = np.array_equal(null[:, ids[0]], null[:, ids[1]]) and np.array_equal(samples[ids[0]], samples[ids[1]])
            if not equal:
                raise AssertionError("Duplicated baseline changed across weight definitions")
            baseline_equality.append(dict(dataset=dataset, baseline=baseline, scores_and_null_identical=True))
        for j, (definition, name, full, kind) in enumerate(definitions):
            invariants.append(dict(dataset=dataset, definition=definition, representation=name,
                                   normalized_weight_sum=float(w[j].sum()),
                                   max_total_weight_error=float(checks["max_total_weight_error"][j]),
                                   nonzero_count_preserved=True, stratum_membership_preserved=True))
            for ci, covariate in enumerate(["match_mean", "match_detection"]):
                bn = balance[:, j, ci]
                balance_rows.append(dict(dataset=dataset, definition=definition, representation=name,
                                          covariate=covariate, observed_weighted_mean=float(w[j] @ matching[:, ci]),
                                          null_q025=float(np.quantile(bn, .025)), null_median=float(np.median(bn)),
                                          null_q975=float(np.quantile(bn, .975))))
            for ci, contrast in enumerate(contrasts):
                calculated = {}
                for adjustment in ADJUSTMENTS:
                    shift = 0.0 if adjustment == "raw" else bgeffects[ci]
                    stats = core.empirical_reference(observed[j, ci]-shift, null[:, j, ci]-shift)
                    calculated[adjustment] = stats
                    allrows.append(dict(dataset=dataset, definition=definition, representation=name, kind=kind,
                                        contrast=contrast, adjustment=adjustment, observed_response=float(observed[j, ci]-shift),
                                        background_response=float(bgeffects[ci]), weight_coverage=covered[j],
                                        adequate_coverage=covered[j] >= .6, permutations=2000,
                                        inference="conditional_weight_reference", **stats))
                p_equal = calculated["raw"]["p_conditional_weight_reference"] == calculated["union1535_centered"]["p_conditional_weight_reference"]
                percentile_equal = calculated["raw"]["empirical_percentile"] == calculated["union1535_centered"]["empirical_percentile"]
                if not (p_equal and percentile_equal):
                    raise AssertionError("Reference translation invariance failed")
                translate_rows.append(dict(dataset=dataset, definition=definition, representation=name, contrast=contrast,
                                           p_equal=p_equal, percentile_equal=percentile_equal))
            for adjustment in ADJUSTMENTS:
                values = samples[j] - (bg if adjustment == "union1535_centered" else 0)
                for sample, value in zip(matrix.columns, values):
                    samplerows.append(dict(dataset=dataset, definition=definition, representation=name, kind=kind,
                                           adjustment=adjustment, sample=sample, score=float(value)))
                if dataset == "GSE60332":
                    mean, p, flipnull = core.exact_sign_flip(values)
                    signrows.append(dict(dataset=dataset, definition=definition, representation=name, kind=kind,
                                         adjustment=adjustment, donors=8, observed_mean=mean,
                                         observed_median=float(np.median(values)), positive_donors=int((values > 0).sum()),
                                         negative_donors=int((values < 0).sum()), enumerated_patterns=len(flipnull),
                                         p_exact_sign_flip=p, inference="paired_donor_sign_flip_reference"))
                    patternrows += [dict(definition=definition, representation=name, adjustment=adjustment,
                                         pattern=i, permuted_mean=float(value)) for i, value in enumerate(flipnull)]
            if kind == "NMF":
                for adjustment in ("raw", "background_centered"):
                    values = samples[j] - (oldbg if adjustment == "background_centered" else 0)
                    for sample, value in zip(matrix.columns, values):
                        old_scores.append(dict(dataset=dataset, definition=definition, program=name,
                                               adjustment=adjustment, sample=sample, score=float(value)))
    reference, donor = correct_reference(allrows), correct_donor(signrows)
    samples = pd.DataFrame(samplerows)
    previous = pd.read_csv(paths["previous_scores"], sep="\t")
    previous = previous.loc[previous.program.isin(core.PROGRAMS) & previous.definition.isin(core.DEFINITIONS)]
    keys = ["dataset", "definition", "program", "adjustment", "sample"]
    reproduction = pd.DataFrame(old_scores).merge(previous[keys+["score"]], on=keys, how="outer",
                                                 suffixes=("_v16", "_v7"), validate="one_to_one")
    reproduction["absolute_difference"] = abs(reproduction.score_v16 - reproduction.score_v7)
    reproduction["reproduced"] = np.isclose(reproduction.score_v16, reproduction.score_v7, atol=1e-10, rtol=1e-8)
    tsv(reproduction, out / "NMF_original_score_reproduction.tsv")
    if len(reproduction) != 480 or not reproduction.reproduced.all():
        raise AssertionError("Original NMF raw/old-centered scores did not reproduce")
    if len(reference) != 168 or len(donor) != 56 or len(samples) != 1120 or len(translate_rows) != 84:
        raise AssertionError("Comparison result row count incomplete")
    for name, frame in [("conditional_reference_all", reference), ("bone_donor_sign_flip_all", donor),
                        ("scores_by_sample_all", samples), ("coverage_all", coverrows),
                        ("bone_all_sign_flip_patterns", patternrows), ("stratum_weight_profiles", weightrows),
                        ("weight_invariance_audit", invariants), ("matching_balance", balance_rows),
                        ("raw_centered_translation_audit", translate_rows), ("background_definition_audit", backgrounds),
                        ("baseline_definition_equality_audit", baseline_equality)]:
        tsv(frame, out / (name + ".tsv"))
    core.write_json(strata_info, out / "matching_strata_protocol_details.json")
    family = [dict(test="conditional_reference", definition=d, hypotheses=42, correction="BH/BY", raw_centered_counted_once=True) for d in core.DEFINITIONS]
    family += [dict(test="paired_donor_sign_flip", definition=d, hypotheses=28, correction="BH/BY", raw_centered_counted_once=False) for d in core.DEFINITIONS]
    tsv(family, out / "multiplicity_family_audit.tsv")
    coverage = pd.DataFrame(coverrows)
    result = dict(status="COMPLETED", completed_utc=core.utc(), nmf_universe=1500, common_union=1535,
                  representations=14, baseline_count=8, definitions=list(core.DEFINITIONS),
                  conditional_hypotheses_per_definition=42, conditional_rows=len(reference),
                  donor_hypotheses_per_definition=28, donor_rows=len(donor), sample_rows=len(samples),
                  NMF_score_reproduction_rows=len(reproduction), NMF_maximum_absolute_difference=float(reproduction.absolute_difference.max()),
                  all_NMF_scores_reproduced=True, all_translation_checks_passed=True,
                  baseline_scores_and_null_shared_across_definitions=True,
                  minimum_weight_coverage=float(coverage.weight_coverage.min()),
                  coverage_below_060_rows=int((~coverage.adequate_coverage).sum()),
                  permutations=2000, seed=20261201, original_inputs_read_only=True,
                  no_NMF_refit=True, no_PPARG_donor_inference=True, protocol_unchanged_for_results=True)
    core.write_json(result, out / "numerical_audit.json")
    files = sorted(p for p in out.iterdir() if p.is_file() and p.name != "output_manifest.tsv")
    tsv([dict(file=p.name, bytes=p.stat().st_size, sha256=core.sha(p)) for p in files], out / "output_manifest.tsv")
    print(json.dumps(result, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v7-root", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    try:
        main(args)
    except Exception as exc:
        failure = dict(status="FAILED", error_type=type(exc).__name__, error=str(exc), timestamp=core.utc())
        output = Path(args.out)
        if output.exists():
            # A pre-existing completed run is never overwritten with a new attempt.
            if not (output / "numerical_audit.json").exists():
                core.write_json(failure, output / "failure.json")
        traceback.print_exc()
        sys.exit(1)
