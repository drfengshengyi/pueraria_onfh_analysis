#!/usr/bin/env python3
"""Donor-aware repeated aligned NMF feasibility study; not the cNMF package.

Counts remain immutable. State learning excludes the complete frozen candidate
gene list. All reported associations are donor-level descriptive evidence.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
import platform
import sys
import time
import traceback
import warnings
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(name, "2")
import numpy as np
import pandas as pd
import scipy
from scipy import sparse, io, stats
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import NMF
import sklearn
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits

SUBTYPES = {
    "arterial": ["EFNB2", "SOX17", "GJA4", "GJA5", "BMX", "HEY1", "SEMA3G"],
    "capillary": ["CA4", "RGCC", "EMCN", "KDR", "PLVAP", "GPIHBP1", "RAMP2"],
    "venous": ["ACKR1", "NR2F2", "EPHB4", "SELP", "VWF"],
    "lymphatic": ["PROX1", "PDPN", "LYVE1", "CCL21", "FLT4"],
}
FUNCTIONS = {
    "inflammatory_adhesion": ["SELE", "SELP", "ICAM1", "VCAM1", "NFKBIA", "TNFAIP3", "CCL2", "CXCL8"],
    "barrier_junction": ["CDH5", "CLDN5", "ESAM", "TJP1", "OCLN", "ROBO4", "TEK"],
    "angiogenic_response": ["KDR", "FLT1", "ANGPT2", "DLL4", "ESM1", "PGF", "APLNR"],
    "flow_homeostasis": ["KLF2", "KLF4", "NOS3", "THBD", "ASS1", "PLPP3"],
    "oxidative_response": ["HMOX1", "NQO1", "GCLM", "GCLC", "SOD2", "TXNRD1", "PRDX1"],
    "hypoxia_glycolysis": ["VEGFA", "ADM", "EGLN3", "BNIP3", "NDRG1", "SLC2A1", "LDHA", "PDK1"],
    "unfolded_protein_response": ["XBP1", "HSPA5", "ATF4", "DDIT3", "HERPUD1", "DNAJB9", "HSP90B1", "PDIA4"],
    "mitochondrial_respiration": ["NDUFA1", "NDUFB8", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B"],
    "immediate_early_stress": ["FOS", "JUN", "JUNB", "DUSP1", "IER2", "ATF3", "HSPA1A", "HSPA1B"],
    "cell_cycle": ["MKI67", "TOP2A", "STMN1", "UBE2C", "TYMS", "PCNA", "CENPF"],
}


def utc():
    return time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())


def json_write(value, path):
    def clean(x):
        if isinstance(x, dict):
            return {str(k): clean(v) for k, v in x.items()}
        if isinstance(x, (tuple, list)):
            return [clean(v) for v in x]
        if isinstance(x, np.ndarray):
            return clean(x.tolist())
        if isinstance(x, np.generic):
            return clean(x.item())
        if isinstance(x, float) and not np.isfinite(x):
            return None
        if isinstance(x, Path):
            return str(x)
        return x
    Path(path).write_text(json.dumps(clean(value), ensure_ascii=False, indent=2), encoding="utf-8")


def tsv(rows, path):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False, na_rep="NA")


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def bool_column(md, name, default=True):
    if name not in md:
        return np.full(len(md), default, dtype=bool)
    s = md[name].fillna(False).astype(str).str.lower()
    if not s.isin(["true", "false", "1", "0"]).all():
        raise ValueError("Nonboolean metadata: " + name)
    return s.isin(["true", "1"]).to_numpy()


def corr(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 5 or np.std(a[ok]) < 1e-10 or np.std(b[ok]) < 1e-10:
        return np.nan
    return float(np.corrcoef(a[ok], b[ok])[0, 1])


def residual(y, cov):
    y = np.asarray(y, float)
    cov = np.asarray(cov, float)
    if cov.ndim == 1:
        cov = cov[:, None]
    cov = np.nan_to_num(cov, nan=0.0)
    cov = cov[:, np.std(cov, axis=0) > 1e-10]
    if cov.shape[1]:
        cov = (cov - np.mean(cov, axis=0)) / np.maximum(np.std(cov, axis=0), 1e-8)
    design = np.column_stack([np.ones(len(y)), cov])
    return y - design @ np.linalg.lstsq(design, y, rcond=1e-8)[0]


def partial_spearman(a, b, cov):
    if len(a) < 15:
        return np.nan
    c = np.asarray(cov, float)
    rc = np.column_stack([stats.rankdata(c[:, j]) for j in range(c.shape[1])])
    return corr(residual(stats.rankdata(a), rc), residual(stats.rankdata(b), rc))


def r_squared(y, cov):
    v = np.var(y)
    return max(0.0, float(1 - np.var(residual(y, cov)) / v)) if v > 1e-12 else np.nan


def equal_donor_sample(indices, donor, seed, cap):
    groups = sorted(set(donor[indices]))
    n = min(min(np.sum(donor[indices] == d) for d in groups), cap)
    if n < 10:
        raise ValueError("A training donor has fewer than 10 retained ECs")
    rng = np.random.default_rng(seed)
    return np.concatenate([rng.choice(indices[donor[indices] == d], n, replace=False) for d in groups])


def select_features(logx, indices, donor, genes, excluded, n_features):
    # Each donor contributes equally to the mean within-donor variance rank.
    usable = np.array([g not in excluded and not g.startswith(("MT-", "RPL", "RPS", "IGK", "IGH", "IGL"))
                       and g not in {"HBB", "HBA1", "HBA2", "HBD"} for g in genes])
    detect = np.asarray((logx[indices] > 0).sum(axis=0)).ravel()
    usable &= detect >= max(5, int(len(indices) * .01))
    ids = np.flatnonzero(usable)
    ranks = []
    for d in sorted(set(donor[indices])):
        x = logx[indices[donor[indices] == d]][:, ids]
        mean = np.asarray(x.mean(axis=0)).ravel()
        var = np.maximum(0, np.asarray(x.power(2).mean(axis=0)).ravel() - mean ** 2)
        # Variance/mean residual-like ranking avoids simply choosing high means.
        dispersion = var / (mean + .1)
        ranks.append(stats.rankdata(dispersion, method="average") / len(ids))
    avg = np.mean(ranks, axis=0)
    ordered = np.lexsort((np.asarray(genes)[ids], -avg))
    return ids[ordered[:min(n_features, len(ids))]]


def normalize_rows(h):
    return h / np.maximum(np.linalg.norm(h, axis=1, keepdims=True), 1e-12)


def projection(x, h, iterations=600):
    # Fixed nonnegative H; projected gradient solves convex NNLS in all cells.
    hh = h @ h.T
    xh = x @ h.T
    lip = max(np.linalg.eigvalsh(hh)[-1], 1e-10)
    w = np.maximum(xh / np.maximum(np.diag(hh), 1e-12), 0)
    rel = np.inf
    for it in range(iterations):
        new = np.maximum(w - (w @ hh - xh) / lip, 0)
        if it % 20 == 0:
            rel = np.linalg.norm(new - w) / max(np.linalg.norm(w), 1e-10)
            if rel < 1e-6:
                w = new
                break
        w = new
    return w, {"iterations": it + 1, "relative_step": float(rel), "converged": bool(rel < 1e-6)}


def fit_consensus(logx, train, donor, genes, excluded, k, seeds, args, tag, out):
    feature_ids = select_features(logx, train, donor, genes, excluded, args.features)
    balanced = equal_donor_sample(train, donor, args.balance_seed, args.donor_cap)
    x = logx[balanced][:, feature_ids].toarray().astype(float)
    scale = np.maximum(np.std(x, axis=0), .25)
    x /= scale
    fits, fitrows = [], []
    for seed in seeds:
        model = NMF(n_components=k, init="random", random_state=seed, solver="cd", max_iter=args.max_iter,
                    tol=args.tol, shuffle=True)
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always", ConvergenceWarning)
            model.fit_transform(x)
        h = normalize_rows(model.components_)
        fits.append(h)
        fitrows.append({"tag": tag, "k": k, "seed": seed, "iterations": model.n_iter_,
                        "max_iteration_warning": any(issubclass(w.category, ConvergenceWarning) for w in captured),
                        "relative_reconstruction_error": model.reconstruction_err_ / np.linalg.norm(x),
                        "balanced_cells": len(balanced), "features": len(feature_ids)})
    pair = np.eye(len(fits))
    for i in range(len(fits)):
        for j in range(i):
            a, b = linear_sum_assignment(-(fits[i] @ fits[j].T))
            pair[i, j] = pair[j, i] = np.mean((fits[i] @ fits[j].T)[a, b])
    medoid = int(np.argmax(np.mean(pair, axis=1)))
    aligned, stability = [], []
    for run, h in enumerate(fits):
        a, b = linear_sum_assignment(-(fits[medoid] @ h.T))
        order = b[np.argsort(a)]
        aligned.append(h[order])
        stability.append(np.sum(fits[medoid] * h[order], axis=1))
    h = normalize_rows(np.mean(aligned, axis=0))
    # Report distinct-run agreement, excluding the trivially perfect self-match.
    distinct_pair_cosines = [np.sum(aligned[i] * aligned[j], axis=1)
                            for i in range(len(aligned)) for j in range(i)]
    seed_stability = np.mean(distinct_pair_cosines, axis=0) if distinct_pair_cosines else np.ones(k)
    w, diag = projection(x, h)
    result = {"features": feature_ids, "scale": scale, "h": h, "balanced": balanced,
              "k": k, "seed_stability": seed_stability,
              "relative_error": float(np.linalg.norm(x - w @ h) / np.linalg.norm(x)),
              "tag": tag, "fit_rows": fitrows, "projection_diagnostics": diag}
    np.savez_compressed(out / "models" / (tag + ".npz"), feature_indices=feature_ids, scale=scale, h=h,
                        balanced_indices=balanced, seed_stability=result["seed_stability"])
    tsv(fitrows, out / "tables" / (tag + "_fit_diagnostics.tsv"))
    return result


def compare_models(reference, other):
    # Compare coefficients in the same original log-normalized expression scale.
    a = reference["h"] * reference["scale"]
    b = other["h"] * other["scale"]
    common, ia, ib = np.intersect1d(reference["features"], other["features"], return_indices=True)
    dot = a[:, ia] @ b[:, ib].T
    cos = dot / np.maximum(np.linalg.norm(a, axis=1)[:, None] * np.linalg.norm(b, axis=1)[None, :], 1e-10)
    ra, cb = linear_sum_assignment(-cos)
    return cb[np.argsort(ra)], cos[ra, cb][np.argsort(ra)], len(common)


def project_model(logx, indices, model):
    x = logx[indices][:, model["features"]].toarray() / model["scale"]
    return projection(x, model["h"])


def panel_scores(logx, raw, train, genes, excluded):
    gene_idx = {g: i for i, g in enumerate(genes)}
    allpanels = {**{"subtype_" + k: v for k, v in SUBTYPES.items()}, **{"function_" + k: v for k, v in FUNCTIONS.items()}}
    scores, detects, details = {}, {}, []
    for name, members in allpanels.items():
        present = [g for g in members if g in gene_idx and g not in excluded]
        if len(present) < 2:
            scores[name] = np.zeros(logx.shape[0])
            detects[name] = np.zeros(logx.shape[0])
        else:
            ids = [gene_idx[g] for g in present]
            data = logx[:, ids].toarray()
            mu, sd = data[train].mean(axis=0), np.maximum(data[train].std(axis=0), .25)
            scores[name] = np.clip((data - mu) / sd, -5, 5).mean(axis=1)
            detects[name] = np.asarray((raw[:, ids] > 0).sum(axis=1)).ravel()
        for g in members:
            details.append({"panel": name, "gene": g, "source_supplied": g in gene_idx,
                            "candidate_excluded": g in excluded, "used": g in present})
    sc = pd.DataFrame(scores)
    subtype_cols = ["subtype_" + k for k in SUBTYPES]
    values = sc[subtype_cols].to_numpy()
    max_index = np.argmax(values, axis=1)
    labels = np.array(list(SUBTYPES))[max_index].astype(object)
    for i, sub in enumerate(SUBTYPES):
        bad = (max_index == i) & ((values[:, i] <= 0) | (detects["subtype_" + sub] < 2))
        labels[bad] = "unresolved"
    return sc, labels, details


def association_rows(raw, logx, indices, md, usage, panels, subtype, targets, genes, tag, lodo_cosine=None):
    lookup = {g: j for j, g in enumerate(genes)}
    rows = []
    technical_cols = ["log1p_umi", "log1p_genes", "percent_mt"]
    technical = md.loc[indices, technical_cols].to_numpy()
    # State vs target is adjusted for technical and continuous identity scores.
    identity = panels.loc[indices, ["subtype_" + s for s in SUBTYPES]].to_numpy()
    nuisance = panels.loc[indices, ["function_immediate_early_stress", "function_cell_cycle"]].to_numpy()
    cov_full = np.column_stack([technical, identity, nuisance])
    cov_within = np.column_stack([technical, nuisance])
    state = {"P" + str(i + 1): usage[:, i] for i in range(usage.shape[1])}
    state.update({"baseline_" + key: panels.loc[indices, "function_" + key].to_numpy() for key in FUNCTIONS})
    donor = str(md.loc[indices[0], "donor_id"])
    for target in targets:
        present = target in lookup
        y = logx[indices, lookup[target]].toarray().ravel() if present else np.zeros(len(indices))
        detected = raw[indices, lookup[target]].toarray().ravel() > 0 if present else np.zeros(len(indices), bool)
        groups = [("all", np.ones(len(indices), bool))] + [(s, subtype[indices] == s) for s in SUBTYPES]
        for scope, keep in groups:
            n = int(keep.sum())
            det = int(detected[keep].sum())
            evaluable = present and n >= 20 and det >= 5 and det / max(n, 1) >= .10
            cov = cov_full[keep] if scope == "all" else cov_within[keep]
            for name, values in state.items():
                if n < 1:
                    continue
                is_program = name.startswith("P")
                pidx = int(name[1:]) - 1 if is_program else None
                rows.append({"analysis": tag, "donor_id": donor, "target": target, "state": name,
                             "scope": scope, "cells": n, "target_source_supplied": present,
                             "target_detected_cells": det, "target_detection_fraction": det / n,
                             "evaluable": evaluable, "raw_spearman": corr(stats.rankdata(y[keep]), stats.rankdata(values[keep])) if evaluable else np.nan,
                             "adjusted_spearman": partial_spearman(y[keep], values[keep], cov) if evaluable else np.nan,
                             "lodo_loading_cosine": lodo_cosine[pidx] if is_program and lodo_cosine is not None else np.nan,
                             "candidate_excluded_from_state_features": True,
                             "independent_sampling_unit": "donor"})
    return rows


def aggregate_associations(rows, seed):
    df = pd.DataFrame(rows)
    summaries = []
    rng = np.random.default_rng(seed)
    for key, block in df.groupby(["analysis", "target", "state", "scope"], sort=True):
        x = block.loc[block.evaluable, "adjusted_spearman"].dropna().to_numpy()
        med = np.median(x) if len(x) else np.nan
        if len(x) >= 4:
            boot = np.median(rng.choice(x, (2000, len(x)), replace=True), axis=1)
            lo, hi = np.quantile(boot, [.025, .975])
        else:
            lo, hi = np.nan, np.nan
        summaries.append(dict(zip(["analysis", "target", "state", "scope"], key),
                              donors_evaluable=len(x), median_adjusted_spearman=med,
                              minimum_adjusted_spearman=np.min(x) if len(x) else np.nan,
                              maximum_adjusted_spearman=np.max(x) if len(x) else np.nan,
                              donors_positive=int((x > 0).sum()), donors_negative=int((x < 0).sum()),
                              sign_consistency=float(max((x > 0).sum(), (x < 0).sum()) / len(x)) if len(x) else np.nan,
                              descriptive_donor_bootstrap_low=lo, descriptive_donor_bootstrap_high=hi,
                              coherent_association_flag=bool(len(x) >= 4 and abs(med) >= .15 and
                                                             max((x > 0).sum(), (x < 0).sum()) / len(x) >= .75),
                              no_cell_level_pvalue=True))
    return pd.DataFrame(summaries)


def main(args):
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    for sub in ("tables", "models"):
        (out / sub).mkdir(exist_ok=True)
    status = {"status": "RUNNING", "started_utc": utc(), "stage": "input_validation"}
    def progress(stage, **extra):
        status.update(stage=stage, updated_utc=utc(), **extra)
        json_write(status, out / "status.json")
        print(json.dumps(status), flush=True)
    progress("input_validation")
    inputdir = Path(args.input_dir)
    paths = [inputdir / "counts.mtx", inputdir / "gene_metadata.tsv", inputdir / "cell_metadata.tsv", Path(args.targets)]
    json_write([{ "path": p, "bytes": p.stat().st_size, "sha256": digest(p)} for p in paths], out / "input_manifest.json")
    raw = sparse.csr_matrix(io.mmread(paths[0]).T, dtype=np.float64)
    gm = pd.read_csv(paths[1], sep="\t")
    md = pd.read_csv(paths[2], sep="\t").reset_index(drop=True)
    candidate = pd.read_csv(paths[3], sep="\t")
    genes = gm.gene.astype(str).to_numpy()
    targets = sorted(set(candidate.gene.astype(str)))
    excluded = set(targets)
    if raw.shape != (len(md), len(genes)) or len(set(genes)) != len(genes) or md.cell_id.duplicated().any():
        raise ValueError("Input shape or unique identifier mismatch")
    if np.any(~np.isfinite(raw.data)) or np.any(raw.data < 0) or np.any(raw.data != np.round(raw.data)):
        raise ValueError("Requires original finite nonnegative integer counts")
    md["donor_id"] = md.donor_id.astype(str).str.lower()
    donor = md.donor_id.to_numpy()
    is_onfh = np.array([d.startswith("onfh") for d in donor])
    if not is_onfh.any() and "disease" in md:
        is_onfh = md.disease.astype(str).str.upper().eq("ONFH").to_numpy()
    main_keep = bool_column(md, "analysis_keep")
    train = np.flatnonzero(main_keep & is_onfh)
    training_donors = sorted(set(donor[train]))
    if len(training_donors) < 4:
        raise ValueError("At least four distinct ONFH donors required")
    umi = np.asarray(raw.sum(axis=1)).ravel()
    if np.any(umi <= 0):
        raise ValueError("Zero-library cell")
    md["log1p_umi"] = np.log1p(umi)
    md["log1p_genes"] = np.log1p(np.diff(raw.indptr))
    mt = np.array([g.startswith("MT-") for g in genes])
    md["percent_mt"] = np.asarray(raw[:, mt].sum(axis=1)).ravel() / umi * 100
    logx = sparse.diags(10000 / umi) @ raw
    logx = logx.tocsr()
    logx.data = np.log1p(logx.data)
    protocol = {"name": "donor_balanced_repeated_aligned_NMF_feasibility_v1", "created_utc": utc(),
                "not_original_cNMF_implementation": True, "arguments": vars(args),
                "candidate_genes_excluded_from_all_state_fits_and_panels": targets,
                "feature_selection": "Mean within-training-donor variance/mean rank; no held-out cells; exclude candidate, MT, ribosomal, immunoglobulin and haemoglobin genes",
                "normalization": "log1p(10000*count/library_size); training SD floor .25; nonnegative uncentered matrix",
                "consensus": "Equal donor subsample; multiple random-init sklearn CD NMF fits; Hungarian alignment to average-cosine medoid; mean aligned L2-normalized components; fixed-H NNLS projection; seed stability is mean aligned distinct-run pairwise cosine excluding self-matches",
                "k_selection": "Among mean seed cosine >=0.85, choose largest k with error <= minimum_error*1.05; if no eligible k choose maximum seed stability; no target association or disease contrast involved",
                "target_relation": "All candidate genes excluded before fitting, LODO refit with within-fold selection/scaling; donor-internal partial rank correlation adjusted for depth, complexity, mitochondrial percentage, continuous EC subtype, stress and cycle",
                "subtype_relation": "Heuristic marker labels require >=2 detected markers and score>0; continuous identity covariates also retained; labels are not validated cell types",
                "association_reporting": "Per-donor effects and donor-equal median; descriptive donor bootstrap only; no cell-level inferential pvalues",
                "stability_flag": "seed cosine>=.85 and LODO cosine>=.5 in >=4 donors; this is descriptive feasibility, not discovery significance",
                "state_beyond_identity_flag": "At least4 donors have residual fraction>=.2 after technical+subtype+stress+cycle OLS; descriptive threshold, no causal assertion",
                "scope": "Late-stage ONFH EC expression programs; FNF exploratory reference; not disease-specific or therapeutic efficacy validation",
                "software": {"python": sys.version, "numpy": np.__version__, "scipy": scipy.__version__, "pandas": pd.__version__, "sklearn": sklearn.__version__, "platform": platform.platform()}}
    json_write(protocol, out / "protocol.json")
    json_write({"subtype": SUBTYPES, "functional": FUNCTIONS, "excluded_candidate_genes": targets,
                "status": "predefined heuristic interpretation panels, not validated functional activity assays"}, out / "predefined_gene_sets.json")
    tsv(candidate, out / "frozen_candidate_genes.tsv")
    countrows = []
    for d in sorted(set(donor)):
        idx = donor == d
        countrows.append({"donor_id": d, "exported_union_cells": int(idx.sum()), "main_identity_cells": int((idx & main_keep).sum()),
                          "old_identity_cells": int((idx & bool_column(md, "old_identity_keep", False)).sum()),
                          "broad_identity_cells": int((idx & bool_column(md, "broad_identity_keep", False)).sum()),
                          "median_umi_main": float(np.median(umi[idx & main_keep])) if (idx & main_keep).any() else None,
                          "used_for_state_training": d in training_donors})
    tsv(countrows, out / "tables" / "donor_cell_counts.tsv")
    panels, subtype, availability = panel_scores(logx, raw, train, genes, excluded)
    tsv(availability, out / "tables" / "predefined_panel_availability.tsv")
    md["heuristic_subtype"] = subtype
    tsv(pd.concat([md, panels], axis=1), out / "tables" / "cell_metadata_and_panel_scores.tsv")
    tsv(md.loc[main_keep].groupby(["donor_id", "heuristic_subtype"]).size().rename("cells").reset_index(), out / "tables" / "donor_subtype_counts.tsv")
    models = {}
    gridrows = []
    seeds = list(range(args.seed, args.seed + args.seeds))
    for k in args.k:
        progress("grid_fitting", current_k=k)
        fit = fit_consensus(logx, train, donor, genes, excluded, k, seeds, args, f"grid_k{k}", out)
        models[k] = fit
        gridrows.append({"k": k, "mean_seed_cosine": np.mean(fit["seed_stability"]),
                         "minimum_seed_cosine": np.min(fit["seed_stability"]), "relative_error": fit["relative_error"],
                         "features": len(fit["features"]), "balanced_cells": len(fit["balanced"])})
    grid = pd.DataFrame(gridrows)
    eligible = grid[grid.mean_seed_cosine >= .85]
    if len(eligible):
        nearbest = eligible[eligible.relative_error <= eligible.relative_error.min() * 1.05]
        selected_k = int(nearbest.k.max())
    else:
        selected_k = int(grid.sort_values(["mean_seed_cosine", "k"], ascending=[False, True]).iloc[0].k)
    grid["selected"] = grid.k == selected_k
    tsv(grid, out / "tables" / "k_selection.tsv")
    reference = models[selected_k]
    fullusage, projection_diag = project_model(logx, np.arange(len(md)), reference)
    progcols = ["P" + str(i + 1) for i in range(selected_k)]
    usage_df = pd.concat([md[["cell_id", "donor_id", "heuristic_subtype"]], pd.DataFrame(fullusage, columns=progcols)], axis=1)
    usage_df["analysis_keep"] = main_keep
    tsv(usage_df, out / "tables" / "program_usage_all_exported_cells.tsv")
    weights = []
    for p in range(selected_k):
        rawcoef = reference["h"][p] * reference["scale"]
        ranks = stats.rankdata(-rawcoef, method="ordinal")
        for j, fid in enumerate(reference["features"]):
            weights.append({"gene": genes[fid], "program": progcols[p], "weight": rawcoef[j],
                            "scaled_NMF_weight": reference["h"][p, j], "training_gene_scale": reference["scale"][j],
                            "rank": ranks[j], "candidate_excluded": True})
    tsv(weights, out / "program_gene_weights.tsv")
    topweights = pd.DataFrame(weights)
    tsv(topweights[topweights["rank"] <= 40].sort_values(["program", "rank"]), out / "tables" / "program_top40_genes.tsv")
    donorusage = []
    techrows = []
    functionrows = []
    for d in sorted(set(donor)):
        idx = np.flatnonzero(main_keep & (donor == d))
        if not len(idx):
            continue
        tech = md.loc[idx, ["log1p_umi", "log1p_genes", "percent_mt"]].to_numpy()
        identities = panels.loc[idx, ["subtype_" + s for s in SUBTYPES]].to_numpy()
        nuisance = panels.loc[idx, ["function_immediate_early_stress", "function_cell_cycle"]].to_numpy()
        for p in range(selected_k):
            u = fullusage[idx, p]
            cov = np.column_stack([tech, identities, nuisance])
            techrows.append({"donor_id": d, "program": progcols[p], "cells": len(idx),
                             "technical_r2": r_squared(u, tech), "technical_plus_subtype_r2": r_squared(u, np.column_stack([tech, identities])),
                             "technical_subtype_stress_cycle_r2": r_squared(u, cov),
                             "residual_fraction": 1 - r_squared(u, cov),
                             "residual_sd": float(np.std(residual(u, cov))), "program_sd": float(np.std(u))})
            donorusage.append({"donor_id": d, "program": progcols[p], "cells": len(idx), "median_usage": float(np.median(u)),
                               "q25": float(np.quantile(u, .25)), "q75": float(np.quantile(u, .75)), "mean_usage": float(np.mean(u))})
            for fn in FUNCTIONS:
                functionrows.append({"donor_id": d, "program": progcols[p], "function": fn,
                                     "spearman": corr(stats.rankdata(u), stats.rankdata(panels.loc[idx, "function_" + fn])),
                                     "technical_subtype_adjusted_spearman": partial_spearman(u, panels.loc[idx, "function_" + fn], np.column_stack([tech, identities]))})
    tsv(donorusage, out / "program_usage_by_donor.tsv")
    tsv(techrows, out / "tables" / "program_technical_subtype_adjustment.tsv")
    tsv(functionrows, out / "tables" / "program_function_relationship_by_donor.tsv")
    lodo_rows, assoc, refit_usage = [], [], []
    for d in training_donors:
        progress("leave_one_donor_out", current_donor=d, selected_k=selected_k)
        training = train[donor[train] != d]
        test = train[donor[train] == d]
        fit = fit_consensus(logx, training, donor, genes, excluded, selected_k, seeds[:args.lodo_seeds], args, "lodo_" + d, out)
        ordering, cosines, common = compare_models(reference, fit)
        u, diag = project_model(logx, test, fit)
        u = u[:, ordering]
        # Panel centering/scaling is also re-estimated without this donor.
        heldpanels, heldsubtype, _ = panel_scores(logx, raw, training, genes, excluded)
        for p in range(selected_k):
            lodo_rows.append({"donor_id": d, "program": progcols[p], "matched_refit_program": int(ordering[p] + 1),
                              "loading_cosine_original_expression_scale": cosines[p], "shared_features": common,
                              "reference_features": len(reference["features"]), "refit_features": len(fit["features"]),
                              "heldout_cells": len(test), "refit_seed_cosine": fit["seed_stability"][ordering[p]],
                              "heldout_usage_spearman_with_full_fit": corr(stats.rankdata(u[:, p]), stats.rankdata(fullusage[test, p]))})
        refit_usage.append(pd.concat([md.loc[test, ["cell_id", "donor_id"]].reset_index(drop=True), pd.DataFrame(u, columns=progcols)], axis=1))
        assoc.extend(association_rows(raw, logx, test, md, u, heldpanels, heldsubtype, targets, genes, "LODO_main", cosines))
    tsv(lodo_rows, out / "tables" / "program_lodo_stability.tsv")
    tsv(pd.concat(refit_usage, ignore_index=True), out / "tables" / "lodo_heldout_cell_usage.tsv")
    tsv(assoc, out / "tables" / "target_state_association_by_donor.tsv")
    summary = aggregate_associations(assoc, args.seed)
    tsv(summary, out / "target_state_association_summary.tsv")
    # Different equal-donor draws assess sensitivity beyond initialization alone.
    sensitivity = []
    orig_balance = args.balance_seed
    for offset in (137, 271):
        args.balance_seed = orig_balance + offset
        progress("balanced_draw_sensitivity", balance_seed=args.balance_seed)
        fit = fit_consensus(logx, train, donor, genes, excluded, selected_k, seeds[:args.lodo_seeds], args, f"balanced_draw_{offset}", out)
        order, cosines, common = compare_models(reference, fit)
        for p in range(selected_k):
            sensitivity.append({"analysis": "different_balanced_draw", "draw": offset, "program": progcols[p], "loading_cosine": cosines[p], "shared_features": common})
    args.balance_seed = orig_balance
    old_train = np.flatnonzero(is_onfh & bool_column(md, "old_identity_keep", False))
    if len(set(donor[old_train])) == len(training_donors) and len(old_train) >= 50:
        progress("old_identity_sensitivity")
        oldfit = fit_consensus(logx, old_train, donor, genes, excluded, selected_k, seeds[:args.lodo_seeds], args, "old_identity_refit", out)
        order, cosines, common = compare_models(reference, oldfit)
        for p in range(selected_k):
            sensitivity.append({"analysis": "old_identity_refit", "draw": 0, "program": progcols[p], "loading_cosine": cosines[p], "shared_features": common})
    tsv(sensitivity, out / "tables" / "program_sampling_identity_sensitivity.tsv")
    # Broad-identity projections are a sensitivity check, not additional training donors.
    broad_assoc = []
    for d in training_donors:
        idx = np.flatnonzero((donor == d) & bool_column(md, "broad_identity_keep", False))
        if len(idx):
            broad_assoc.extend(association_rows(raw, logx, idx, md, fullusage[idx], panels, subtype, targets, genes, "broad_fixed_reference"))
    if broad_assoc:
        tsv(broad_assoc, out / "tables" / "broad_target_state_association_by_donor.tsv")
        tsv(aggregate_associations(broad_assoc, args.seed), out / "tables" / "broad_target_state_association_summary.tsv")
    stab = pd.DataFrame(lodo_rows)
    adjust = pd.DataFrame(techrows)
    program_rows = []
    for p in range(selected_k):
        label = progcols[p]
        ss = stab[stab.program == label]
        tt = adjust[(adjust.program == label) & adjust.donor_id.isin(training_donors)]
        n_lodo = int((ss.loading_cosine_original_expression_scale >= .5).sum())
        n_resid = int((tt.residual_fraction >= .2).sum())
        coherent = summary[(summary.state == label) & (summary.scope == "all") & summary.coherent_association_flag]
        within = summary[(summary.state == label) & (summary.scope != "all") & summary.coherent_association_flag]
        program_rows.append({"program": label, "seed_mean_cosine": reference["seed_stability"][p],
                             "lodo_median_loading_cosine": ss.loading_cosine_original_expression_scale.median(),
                             "lodo_donors_cosine_ge_0_5": n_lodo,
                             "donors_residual_fraction_ge_0_2": n_resid,
                             "median_residual_fraction": tt.residual_fraction.median(),
                             "stable_program_flag": bool(reference["seed_stability"][p] >= .85 and n_lodo >= 4),
                             "variation_beyond_measured_identity_technical_factors_flag": bool(n_resid >= 4),
                             "coherent_targets_all_EC": "|".join(coherent.target.astype(str)),
                             "coherent_target_within_subtype_pairs": "|".join(within.target.astype(str) + ":" + within.scope.astype(str)),
                             "top10_genes": "|".join(topweights[(topweights.program == label) & (topweights["rank"] <= 10)].sort_values("rank").gene)})
    tsv(program_rows, out / "program_summary.tsv")
    passing = [r for r in program_rows if r["stable_program_flag"] and r["variation_beyond_measured_identity_technical_factors_flag"]]
    final = {"status": "COMPLETED", "exit_code": 0, "started_utc": status["started_utc"], "completed_utc": utc(),
             "selected_k": selected_k, "main_onfh_donors": len(training_donors), "main_onfh_cells": len(train),
             "input_genes": len(genes), "frozen_candidate_genes": len(targets), "full_projection": projection_diag,
             "stable_programs": sum(r["stable_program_flag"] for r in program_rows),
             "programs_with_residual_variation_beyond_measured_factors": len(passing),
             "coherent_lodo_target_program_relations": int(((summary.scope == "all") & summary.state.str.startswith("P") & summary.coherent_association_flag).sum()),
             "coherent_lodo_target_within_subtype_program_relations": int(((summary.scope != "all") & summary.state.str.startswith("P") & summary.coherent_association_flag).sum()),
             "candidate_expression_used_to_fit_states": False, "disease_effect_tests": False,
             "cell_level_inferential_pvalues": False, "external_validation_performed": False,
             "conclusion_scope": "Feasibility and donor reproducibility; descriptors do not establish pathology, intervention direction, or predictive utility"}
    json_write(final, out / "status.json")
    json_write(final, out / "result_summary.json")
    print(json.dumps(final), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--targets", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--k", type=int, nargs="+", default=[3, 4, 5, 6])
    parser.add_argument("--seeds", type=int, default=5)
    parser.add_argument("--lodo-seeds", type=int, default=3)
    parser.add_argument("--features", type=int, default=1500)
    parser.add_argument("--donor-cap", type=int, default=300)
    parser.add_argument("--seed", type=int, default=20261028)
    parser.add_argument("--balance-seed", type=int, default=271828)
    parser.add_argument("--max-iter", type=int, default=600)
    parser.add_argument("--tol", type=float, default=1e-4)
    parser.add_argument("--threads", type=int, default=2)
    parsed = parser.parse_args()
    try:
        with threadpool_limits(limits=parsed.threads):
            main(parsed)
    except Exception as exc:
        output = Path(parsed.output_dir)
        output.mkdir(parents=True, exist_ok=True)
        json_write({"status": "FAILED", "exit_code": 1, "updated_utc": utc(), "error": str(exc), "traceback": traceback.format_exc()}, output / "status.json")
        raise
