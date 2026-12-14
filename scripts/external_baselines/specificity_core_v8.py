#!/usr/bin/env python3
"""Conditional external gene-weight specificity without refitting v7 programs."""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import platform
from pathlib import Path
import time

import numpy as np
import pandas as pd

PROGRAMS = tuple(f"P{i}" for i in range(1, 7))
DEFINITIONS = ("top100", "all_weights")
MIN_STRATUM = 20
TOL = 1e-12


def utc():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def write_json(obj, path):
    def conv(x):
        if isinstance(x, dict): return {str(k): conv(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)): return [conv(v) for v in x]
        if isinstance(x, np.ndarray): return conv(x.tolist())
        if isinstance(x, np.generic): return conv(x.item())
        if isinstance(x, Path): return str(x)
        if isinstance(x, float) and not np.isfinite(x): return None
        return x
    Path(path).write_text(json.dumps(conv(obj), indent=2, ensure_ascii=False), encoding="utf-8")


def bools(s):
    values = s.fillna(False).astype(str).str.lower()
    if not values.isin(["true", "false", "0", "1"]).all():
        raise ValueError("Invalid boolean column: " + str(s.name))
    return values.isin(["true", "1"]).to_numpy()


def p_adjust(values, by=False):
    p = np.asarray(values, dtype=float)
    if np.any(~np.isfinite(p)) or np.any((p < 0) | (p > 1)):
        raise ValueError("Invalid p values")
    m = len(p)
    if not m: return p.copy()
    order = np.argsort(p, kind="stable")
    multiplier = np.sum(1 / np.arange(1, m + 1)) if by else 1.0
    adjusted = np.minimum.accumulate((p[order] * m * multiplier / np.arange(1, m+1))[::-1])[::-1]
    result = np.empty(m)
    result[order] = np.minimum(adjusted, 1)
    return result


def empirical_reference(observed, null):
    null = np.asarray(null, dtype=float)
    if len(null) < 1 or not np.isfinite(null).all() or not np.isfinite(observed):
        raise ValueError("Invalid empirical reference")
    # The absolute tolerance is fixed for translation-invariant comparisons.
    less = int(np.sum(null < observed-TOL))
    greater = int(np.sum(null > observed+TOL))
    ties = len(null)-less-greater
    lower = (1+less+ties)/(len(null)+1)
    upper = (1+greater+ties)/(len(null)+1)
    return dict(empirical_percentile=100*(less+.5*ties)/len(null),
                p_conditional_weight_reference=min(1.0, 2*min(lower, upper)),
                null_mean=float(null.mean()), null_median=float(np.median(null)),
                null_sd=float(null.std(ddof=1)) if len(null)>1 else 0.0,
                null_q025=float(np.quantile(null, .025)), null_q975=float(np.quantile(null, .975)),
                null_less=less, null_equal=ties, null_greater=greater)


def exact_sign_flip(values):
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or not np.isfinite(values).all():
        raise ValueError("Invalid paired donor vector")
    patterns = np.array(list(itertools.product((-1., 1.), repeat=len(values))))
    null = patterns @ values / len(values)
    observed = float(values.mean())
    p = float(np.mean(np.abs(null) >= abs(observed)-TOL))
    return observed, p, null


def quantile_bins(values, n):
    values = np.asarray(values, dtype=float)
    if not np.isfinite(values).all(): raise ValueError("Nonfinite matching covariate")
    edges = np.unique(np.quantile(values, np.linspace(0, 1, n+1)))
    if len(edges) == 1: return np.zeros(len(values), dtype=int), edges
    # Duplicate values are never split according to gene names or input order.
    return np.searchsorted(edges[1:-1], values, side="right"), edges


def make_strata(features, min_size=MIN_STRATUM):
    table = features.copy()
    bmean, emean = quantile_bins(table.match_mean, 5)
    bdetect, edetect = quantile_bins(table.match_detection, 3)
    initial = bmean*3+bdetect
    xy = np.column_stack([bmean/4., bdetect/2.])
    groups = {int(k): np.flatnonzero(initial == k) for k in sorted(set(initial))}
    merges = []
    while len(groups)>1:
        small = [k for k, ix in groups.items() if len(ix)<min_size]
        if not small: break
        source = min(small, key=lambda k: (len(groups[k]), k))
        centroid = xy[groups[source]].mean(axis=0)
        target = min((k for k in groups if k != source),
                     key=lambda k: (float(np.sum((centroid-xy[groups[k]].mean(axis=0))**2)), k))
        distance = float(np.linalg.norm(centroid-xy[groups[target]].mean(axis=0)))
        newkey = min(source, target)
        merged = np.sort(np.concatenate([groups[source], groups[target]]))
        merges.append(dict(step=len(merges)+1, source=source, target=target,
                           source_size=len(groups[source]), target_size=len(groups[target]),
                           new_key=newkey, new_size=len(merged), centroid_distance=distance))
        del groups[source]; del groups[target]; groups[newkey] = merged
    final = np.empty(len(table), dtype=int)
    for code, key in enumerate(sorted(groups)):
        final[groups[key]] = code
    table["mean_bin"] = bmean
    table["detection_bin"] = bdetect
    table["initial_stratum"] = initial
    table["stratum"] = final
    table["stratum_size"] = pd.Series(final).map(pd.Series(final).value_counts()).to_numpy()
    info = dict(mean_edges=emean, detection_edges=edetect, original_strata=len(set(initial)),
                final_strata=len(set(final)), minimum_requested_size=min_size, merges=merges)
    return table, info


def permute_weight_statistics(weights, strata, effects, matching, n, seed):
    """Joint within-stratum weight permutations; weights are rows, genes columns."""
    weights = np.asarray(weights, float)
    effects = np.asarray(effects, float)
    matching = np.asarray(matching, float)
    strata = np.asarray(strata, int)
    if weights.shape[1] != len(strata) or effects.shape[0] != len(strata):
        raise ValueError("Weight/universe shape mismatch")
    groups = [np.flatnonzero(strata == k) for k in sorted(set(strata))]
    rng = np.random.default_rng(seed)
    null = np.empty((n, weights.shape[0], effects.shape[1]))
    balance = np.empty((n, weights.shape[0], matching.shape[1]))
    totals, nonzeros = weights.sum(axis=1), np.count_nonzero(weights, axis=1)
    maximum_sum_error = np.zeros(len(weights))
    for it in range(n):
        order = np.arange(len(strata))
        for ix in groups: order[ix] = rng.permutation(ix)
        if not np.array_equal(strata[order], strata): raise AssertionError("Stratum membership changed")
        wp = weights[:, order]
        error = np.abs(wp.sum(axis=1)-totals)
        maximum_sum_error = np.maximum(maximum_sum_error, error)
        if error.max()>1e-10 or not np.array_equal(np.count_nonzero(wp, axis=1), nonzeros):
            raise AssertionError("Permutation changed weight sums/nonzero counts")
        null[it] = wp @ effects
        balance[it] = wp @ matching
    checks = dict(all_stratum_membership_preserved=True, all_nonzero_counts_preserved=True,
                  max_total_weight_error=maximum_sum_error, permutations=n)
    return null, balance, checks


def read_matrix(path):
    x = pd.read_csv(path, sep="\t", index_col=0)
    if x.index.has_duplicates or x.columns.has_duplicates:
        raise ValueError("Duplicate matrix identifiers: " + str(path))
    x = x.apply(pd.to_numeric, errors="raise")
    if not np.isfinite(x.to_numpy()).all(): raise ValueError("Nonfinite input matrix")
    return x


def bone_matching_features(count_path, gene_path, cell_path, frozen_genes):
    # scipy is only needed for the real source MTX; synthetic tests do not import it.
    from scipy import io, sparse
    counts = sparse.csc_matrix(io.mmread(count_path))
    gm = pd.read_csv(gene_path, sep="\t")
    cm = pd.read_csv(cell_path, sep="\t")
    if counts.shape != (len(gm), len(cm)) or gm.gene.duplicated().any() or cm.cell_id.duplicated().any():
        raise ValueError("Source count/metadata mismatch")
    if np.any(~np.isfinite(counts.data)) or np.any(counts.data<0) or np.any(counts.data != np.round(counts.data)):
        raise ValueError("Expected original nonnegative integer counts")
    lookup = pd.Series(np.arange(len(gm)), index=gm.gene)
    if not set(frozen_genes).issubset(lookup.index): raise ValueError("Frozen feature missing from counts")
    ids = lookup.loc[frozen_genes].to_numpy()
    libraries = np.asarray(counts.sum(axis=0)).ravel()
    if "n_count" not in cm or not np.allclose(libraries, cm.n_count.to_numpy(), atol=1e-8, rtol=0):
        raise ValueError("Count libraries do not reproduce supplied cell metadata")
    keep = bools(cm.analysis_keep) & cm.donor_id.str.match(r"^onfh[1-6]$").to_numpy()
    donors = sorted(cm.loc[keep, "donor_id"].unique())
    if donors != [f"onfh{i}" for i in range(1, 7)]: raise ValueError("Require six ONFH discovery donors")
    selected = counts[ids, :]
    means, detects, audit = [], [], []
    for donor in donors:
        ix = np.flatnonzero(keep & cm.donor_id.eq(donor).to_numpy())
        if np.any(libraries[ix] <= 0): raise ValueError("Zero source library")
        x = selected[:, ix].toarray()
        means.append(np.log1p(x*10000/libraries[ix]).mean(axis=1))
        detects.append((x>0).mean(axis=1))
        audit.append(dict(donor_id=donor, cells=len(ix), donor_weight=1/6))
    return pd.DataFrame(dict(gene=frozen_genes, match_mean=np.mean(means, axis=0),
                             match_detection=np.mean(detects, axis=0))), audit


def load_definitions(path, candidates):
    table = pd.read_csv(path, sep="\t")
    if set(table.program) != set(PROGRAMS) or table.duplicated(["program", "gene"]).any():
        raise ValueError("Require exactly six programs with unique program/gene rows")
    if not np.isfinite(table.weight).all() or (table.weight<0).any(): raise ValueError("Invalid weights")
    universes = [set(table.loc[table.program==p, "gene"]) for p in PROGRAMS]
    if any(s != universes[0] for s in universes): raise ValueError("Program feature universes differ")
    if universes[0] & candidates: raise ValueError("Frozen candidates unexpectedly present in fitted features")
    universe = sorted(universes[0])
    definitions = []
    for definition in DEFINITIONS:
        for program in PROGRAMS:
            w = table.loc[table.program==program].set_index("gene").weight.sort_values(ascending=False)
            w = w.loc[w>0]
            if definition == "top100": w = w.head(100)
            if len(w)<3 or w.sum()<=0: raise ValueError("Insufficient positive program weight")
            definitions.append((definition, program, w))
    return universe, definitions


def add_reference_corrections(rows):
    df = pd.DataFrame(rows)
    raw = df[df.adjustment == "raw"].copy()
    for keys, ix in raw.groupby(["definition", "contrast"], sort=True).groups.items():
        if len(ix) != 6: raise AssertionError("Expected six-program multiplicity family")
        raw.loc[ix, "p_BH_six_programs"] = p_adjust(raw.loc[ix, "p_conditional_weight_reference"])
    for definition, ix in raw.groupby("definition", sort=True).groups.items():
        if len(ix) != 18: raise AssertionError("Expected 18 program-contrast hypotheses per definition")
        raw.loc[ix, "p_BH_18_program_contrasts"] = p_adjust(raw.loc[ix, "p_conditional_weight_reference"])
        raw.loc[ix, "p_BY_18_program_contrasts"] = p_adjust(raw.loc[ix, "p_conditional_weight_reference"], by=True)
    columns = ["p_BH_six_programs", "p_BH_18_program_contrasts", "p_BY_18_program_contrasts"]
    return df.merge(raw[["definition", "program", "contrast", *columns]],
                    on=["definition", "program", "contrast"], how="left", validate="many_to_one")


def main(args):
    root, out = Path(args.v7_root).resolve(), Path(args.out).resolve()
    if out == root or root in out.parents:
        raise ValueError("Output must be outside the read-only v7 root")
    if args.permutations<1000: raise ValueError("At least 1000 permutations required")
    if out.exists() and any(out.iterdir()): raise FileExistsError("Preserve existing output; choose a fresh directory")
    out.mkdir(parents=True, exist_ok=True)
    paths = dict(weights=root/"results/state_01/program_gene_weights.tsv",
                 bone=root/"inputs/GSE60332_gene_log2ratio.tsv.gz",
                 pparg=root/"inputs/GSE206927_gene_tpm.tsv.gz",
                 candidates=root/"inputs/frozen_candidate_genes.tsv",
                 counts=root/"inputs/counts.mtx", genes=root/"inputs/gene_metadata.tsv",
                 cells=root/"inputs/cell_metadata.tsv",
                 previous_scores=root/"results/external_bridge_01/program_scores_by_sample.tsv")
    protocol_text = Path(__file__).with_name("protocol_v1.md")
    if not protocol_text.exists(): raise FileNotFoundError("Upload protocol_v1.md beside the script")
    protocol = dict(status="FROZEN_BEFORE_V8_DATA_ANALYSIS", started_utc=utc(), arguments=vars(args),
                    followup_defined_after_v7_descriptive_results=True,
                    protocol=protocol_text.read_text(encoding="utf-8"), protocol_sha256=sha(protocol_text),
                    script_sha256=sha(__file__), inputs={k:dict(path=p, bytes=p.stat().st_size, sha256=sha(p)) for k,p in paths.items()},
                    software=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__))
    write_json(protocol, out/"protocol.json")
    candidates = set(pd.read_csv(paths["candidates"], sep="\t").gene)
    universe, definitions = load_definitions(paths["weights"], candidates)
    bone = read_matrix(paths["bone"])
    tpm = read_matrix(paths["pparg"])
    if bone.shape[1]!=8 or tpm.shape[1]!=12 or (tpm<0).any().any(): raise ValueError("External sample count/unit mismatch")
    print("Computing donor-equal discovery matching covariates", flush=True)
    bone_features, donor_audit = bone_matching_features(paths["counts"], paths["genes"], paths["cells"], universe)
    pd.DataFrame(donor_audit).to_csv(out/"bone_matching_source_donors.tsv", sep="\t", index=False)
    groups = {"NT_NC":[x for x in tpm if x.startswith("NT-NC_")],
              "NT_KD":[x for x in tpm if x.startswith("NT-PPARG KD_")],
              "OX_NC":[x for x in tpm if x.startswith("OxLDL-NC_")],
              "OX_KD":[x for x in tpm if x.startswith("OxLDL-PPARG KD_")]}
    if any(len(v)!=3 for v in groups.values()): raise ValueError("Unresolved PPARG sample labels")
    logtpm = np.log2(tpm+1)
    nc = groups["NT_NC"]+groups["OX_NC"]
    pp_features = pd.DataFrame(dict(gene=tpm.index, match_mean=logtpm[nc].mean(axis=1).to_numpy(),
                                    match_detection=(tpm[nc]>0).mean(axis=1).to_numpy()))
    allrows, signrows, donorrows, sample_rows, coverage_rows, weight_rows = [], [], [], [], [], []
    invariants, balance_rows, translation_rows, strata_info = [], [], [], {}
    seed_sequences = np.random.SeedSequence(args.seed).spawn(2)
    for dataset, matrix, features, seed in [("GSE60332", bone, bone_features, seed_sequences[0]),
                                           ("GSE206927", logtpm, pp_features, seed_sequences[1])]:
        observed_genes = sorted(set(universe) & set(matrix.index))
        if len(observed_genes)<MIN_STRATUM: raise ValueError("Insufficient observed frozen features")
        x = matrix.loc[observed_genes].to_numpy(dtype=float)
        feat = features.set_index("gene").loc[observed_genes].reset_index()
        strata, strata_info[dataset] = make_strata(feat)
        strata.to_csv(out/f"{dataset}_matching_strata.tsv", sep="\t", index=False)
        strata_info[dataset]["source"] = "six ONFH donor-equal means/detection; not external untreated expression" if dataset=="GSE60332" else "six NC source samples; no KD information"
        vectors, observed_scores, covered = [], [], []
        for definition, program, full in definitions:
            w = full.reindex(observed_genes, fill_value=0).to_numpy(dtype=float)
            coverage = float(w.sum()/full.sum())
            if w.sum()<=0: raise ValueError("No observed program weight")
            normalized = w/w.sum()
            vectors.append(normalized)
            covered.append(coverage)
            coverage_rows.append(dict(dataset=dataset, definition=definition, program=program,
                                      frozen_feature_universe=len(universe), observed_feature_universe=len(observed_genes),
                                      requested_positive_genes=len(full), observed_positive_genes=int((w>0).sum()),
                                      weight_coverage=coverage, adequate_coverage=coverage>=.6,
                                      matched_nonzero_weight_count=int((w>0).sum())))
            for code in sorted(strata.stratum.unique()):
                mask = strata.stratum.to_numpy()==code
                weight_rows.append(dict(dataset=dataset, definition=definition, program=program, stratum=int(code),
                                        stratum_genes=int(mask.sum()), nonzero_weights=int(np.count_nonzero(normalized[mask])),
                                        normalized_weight_sum=float(normalized[mask].sum())))
        w = np.stack(vectors)
        samples = w @ x
        background = x.mean(axis=0)
        if dataset == "GSE60332":
            effects = x.mean(axis=1, keepdims=True)
            bg_effects = np.array([background.mean()])
            contrasts = ["GSE60332_hydrocortisone_minus_control"]
        else:
            positions = {c:i for i,c in enumerate(matrix.columns)}
            eff, bgeff = [], []
            for normal, kd in [("NT_NC", "NT_KD"), ("OX_NC", "OX_KD")]:
                inorm, ikd = [positions[c] for c in groups[normal]], [positions[c] for c in groups[kd]]
                eff.append(x[:, ikd].mean(axis=1)-x[:, inorm].mean(axis=1))
                bgeff.append(background[ikd].mean()-background[inorm].mean())
            effects, bg_effects = np.column_stack(eff), np.asarray(bgeff)
            contrasts = ["GSE206927_PPARG_KD_minus_NC_NT", "GSE206927_PPARG_KD_minus_NC_oxLDL"]
        observed = w @ effects
        matching = strata[["match_mean", "match_detection"]].to_numpy()
        print(f"{dataset}: {len(observed_genes)} frozen observable features; {strata.stratum.nunique()} strata; {args.permutations} joint permutations", flush=True)
        null, balance, checks = permute_weight_statistics(w, strata.stratum, effects, matching, args.permutations, seed)
        np.savez_compressed(out/f"{dataset}_conditional_null.npz", null_raw=null, background_effect=bg_effects,
                            observed_raw=observed, matching_null=balance,
                            definition=np.array([d for d,p,f in definitions]), program=np.array([p for d,p,f in definitions]),
                            contrast=np.array(contrasts), feature_genes=np.array(observed_genes))
        for j, (definition, program, _) in enumerate(definitions):
            invariants.append(dict(dataset=dataset, definition=definition, program=program,
                                   permutations=args.permutations, normalized_weight_sum=float(w[j].sum()),
                                   nonzero_weights=int(np.count_nonzero(w[j])),
                                   max_total_weight_error=float(checks["max_total_weight_error"][j]),
                                   all_nonzero_counts_preserved=True, all_stratum_membership_preserved=True))
            for ci, covariate in enumerate(["match_mean", "match_detection"]):
                real = float(w[j] @ matching[:, ci]); bn = balance[:, j, ci]
                balance_rows.append(dict(dataset=dataset, definition=definition, program=program, covariate=covariate,
                                          observed_weighted_mean=real, null_median=float(np.median(bn)),
                                          null_q025=float(np.quantile(bn,.025)), null_q975=float(np.quantile(bn,.975)),
                                          null_sd=float(bn.std(ddof=1))))
            for ci, contrast in enumerate(contrasts):
                calculated = {}
                for adjustment in ["raw", "background_centered"]:
                    shift = 0.0 if adjustment=="raw" else bg_effects[ci]
                    stats = empirical_reference(observed[j,ci]-shift, null[:,j,ci]-shift)
                    calculated[adjustment] = stats
                    allrows.append(dict(dataset=dataset, definition=definition, program=program, contrast=contrast,
                                        adjustment=adjustment, observed_response=float(observed[j,ci]-shift),
                                        background_response=float(bg_effects[ci]), weight_coverage=covered[j],
                                        adequate_coverage=covered[j]>=.6, permutations=args.permutations,
                                        inference="conditional_gene_weight_reference_not_biological_replicate_p", **stats))
                p_equal = calculated["raw"]["p_conditional_weight_reference"] == calculated["background_centered"]["p_conditional_weight_reference"]
                rank_equal = calculated["raw"]["empirical_percentile"] == calculated["background_centered"]["empirical_percentile"]
                if not p_equal or not rank_equal: raise AssertionError("Raw/centered reference translation invariance failed")
                translation_rows.append(dict(dataset=dataset, definition=definition, program=program, contrast=contrast,
                                             p_equal=p_equal, percentile_equal=rank_equal))
            for adjustment in ["raw", "background_centered"]:
                values = samples[j] - (background if adjustment=="background_centered" else 0)
                for sample, value in zip(matrix.columns, values):
                    sample_rows.append(dict(dataset=dataset, definition=definition, program=program, adjustment=adjustment,
                                             sample=sample, score=float(value), background_score=float(background[list(matrix.columns).index(sample)])))
                if dataset == "GSE60332":
                    effect, p, flipnull = exact_sign_flip(values)
                    signrows.append(dict(dataset=dataset, definition=definition, program=program, adjustment=adjustment,
                                         donors=8, observed_mean=effect, observed_median=float(np.median(values)),
                                         positive_donors=int((values>0).sum()), negative_donors=int((values<0).sum()),
                                         enumerated_patterns=len(flipnull), p_exact_sign_flip=p,
                                         inference="paired_donor_sign_flip_reference_requires_sign_exchangeability"))
                    for pattern, value in enumerate(flipnull):
                        donorrows.append(dict(definition=definition, program=program, adjustment=adjustment,
                                               pattern=pattern, permuted_mean=float(value)))
    reference = add_reference_corrections(allrows)
    reference.to_csv(out/"conditional_gene_weight_specificity.tsv", sep="\t", index=False)
    donor = pd.DataFrame(signrows)
    for key, ix in donor.groupby(["definition", "adjustment"]).groups.items():
        if len(ix)!=6: raise AssertionError("Expected six programs in donor family")
        donor.loc[ix,"p_BH_six_programs"] = p_adjust(donor.loc[ix,"p_exact_sign_flip"])
    donor["p_BH_all_24_donor_tests"] = p_adjust(donor.p_exact_sign_flip)
    donor.to_csv(out/"bone_donor_sign_flip_tests.tsv", sep="\t", index=False)
    previous = pd.read_csv(paths["previous_scores"], sep="\t")
    previous = previous.loc[previous.program.isin(PROGRAMS) & previous.definition.isin(DEFINITIONS)]
    keys = ["dataset", "definition", "program", "adjustment", "sample"]
    reproduction = pd.DataFrame(sample_rows).merge(previous[keys+["score"]], on=keys,
                                                  suffixes=("_v8", "_v7"), how="outer", validate="one_to_one")
    reproduction["absolute_difference"] = np.abs(reproduction.score_v8-reproduction.score_v7)
    reproduction["reproduced"] = np.isclose(reproduction.score_v8, reproduction.score_v7, atol=1e-10, rtol=1e-8)
    reproduction.to_csv(out/"v7_response_reproduction.tsv", sep="\t", index=False)
    if not reproduction.reproduced.all():
        raise AssertionError("Frozen v7 weighted responses did not reproduce")
    for name, rows in [("bone_all_sign_flip_patterns", donorrows), ("program_scores_by_sample", sample_rows),
                       ("program_coverage", coverage_rows), ("program_stratum_weight_profiles", weight_rows),
                       ("weight_invariance_checks", invariants), ("matching_balance", balance_rows),
                       ("raw_centered_translation_checks", translation_rows)]:
        pd.DataFrame(rows).to_csv(out/f"{name}.tsv", sep="\t", index=False)
    write_json(strata_info, out/"matching_strata_protocol_details.json")
    if len(reference)!=72 or len(donor)!=24 or len(translation_rows)!=36:
        raise AssertionError("Incomplete six-program external comparison")
    # Results use all programs irrespective of observed direction or reference p.
    result = dict(status="COMPLETED", exit_code=0, completed_utc=utc(), programs=PROGRAMS,
                  conditional_reference_rows=len(reference), distinct_reference_hypotheses_per_definition=18,
                  donor_sign_flip_rows=len(donor), translation_checks=len(translation_rows),
                  all_translation_checks_passed=True, permutations=args.permutations,
                  v7_sample_responses_reproduced=len(reproduction),
                  maximum_v7_response_absolute_difference=float(reproduction.absolute_difference.max()),
                  no_pparg_donor_inference=True, no_state_refit=True, sources_read_only=True,
                  scope="conditional gene-weight specificity and separate paired bone-donor responses; not therapeutic efficacy or new independent disease validation")
    write_json(result, out/"result_summary.json")
    files = [p for p in out.iterdir() if p.is_file() and p.name!="output_manifest.tsv"]
    pd.DataFrame([dict(file=p.name, bytes=p.stat().st_size, sha256=sha(p)) for p in sorted(files)]).to_csv(out/"output_manifest.tsv", sep="\t", index=False)
    print(json.dumps(result), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v7-root", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--permutations", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=20261028)
    main(parser.parse_args())
