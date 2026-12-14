#!/usr/bin/env python3
"""Prespecified extra sensitivity: all cells, equal donor squared-error weight.

Imports the frozen main workflow without editing it. Same selected k, features,
gene scales and excluded candidates; only the NMF training-cell weighting differs.
This is in-cohort sensitivity, not another independent or held-out evaluation.
"""
from __future__ import annotations
import argparse
import json
import sys
import traceback
import warnings
from pathlib import Path
import run_state_feasibility as mainflow
import numpy as np
import pandas as pd
from scipy import sparse, io
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import NMF
from sklearn.exceptions import ConvergenceWarning
from threadpoolctl import threadpool_limits


def run(args):
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    for name in ("tables", "models"):
        (out / name).mkdir(exist_ok=True)
    started = mainflow.utc()
    def status(stage, **extra):
        result = {"status": "RUNNING", "stage": stage, "started_utc": started,
                  "updated_utc": mainflow.utc(), **extra}
        mainflow.json_write(result, out / "status.json")
        print(json.dumps(result), flush=True)
    status("input_verification")
    mainroot = Path(args.main_results)
    inp = Path(args.input_dir)
    completed = json.loads((mainroot / "status.json").read_text(encoding="utf-8"))
    if completed["status"] != "COMPLETED" or completed.get("exit_code") != 0:
        raise ValueError("Main run must have completed successfully")
    k = int(completed["selected_k"])
    archive = np.load(mainroot / "models" / f"grid_k{k}.npz")
    reference = {"features": archive["feature_indices"], "scale": archive["scale"], "h": archive["h"], "k": k}
    gm = pd.read_csv(inp / "gene_metadata.tsv", sep="\t")
    md = pd.read_csv(inp / "cell_metadata.tsv", sep="\t").reset_index(drop=True)
    md["donor_id"] = md.donor_id.astype(str).str.lower()
    genes = gm.gene.astype(str).to_numpy()
    donor = md.donor_id.to_numpy()
    is_onfh = np.array([d.startswith("onfh") for d in donor])
    if not is_onfh.any() and "disease" in md:
        is_onfh = md.disease.astype(str).str.upper().eq("ONFH").to_numpy()
    train = np.flatnonzero(is_onfh & mainflow.bool_column(md, "analysis_keep"))
    frozen = pd.read_csv(mainroot / "frozen_candidate_genes.tsv", sep="\t")
    targets = sorted(set(frozen.gene.astype(str)))
    excluded = set(targets)
    if excluded & set(genes[reference["features"]]):
        raise ValueError("Candidate leakage into fixed feature list")
    paths = [inp / "counts.mtx", inp / "gene_metadata.tsv", inp / "cell_metadata.tsv",
             mainroot / "models" / f"grid_k{k}.npz", mainroot / "frozen_candidate_genes.tsv"]
    original_inputs = json.loads((mainroot / "input_manifest.json").read_text(encoding="utf-8"))
    original_hash = {Path(item["path"]).name: item["sha256"] for item in original_inputs}
    for path in paths[:3]:
        if mainflow.digest(path) != original_hash.get(path.name):
            raise ValueError("Input changed from frozen main analysis: " + path.name)
    mainflow.json_write([{"path": p, "sha256": mainflow.digest(p), "bytes": p.stat().st_size} for p in paths], out / "input_manifest.json")
    raw = sparse.csr_matrix(io.mmread(inp / "counts.mtx").T, dtype=float)
    if raw.shape != (len(md), len(genes)) or np.any(raw.data < 0) or np.any(raw.data != np.round(raw.data)):
        raise ValueError("Invalid raw count interface")
    umi = np.asarray(raw.sum(axis=1)).ravel()
    md["log1p_umi"] = np.log1p(umi)
    md["log1p_genes"] = np.log1p(np.diff(raw.indptr))
    mt = np.array([g.startswith("MT-") for g in genes])
    md["percent_mt"] = np.asarray(raw[:, mt].sum(axis=1)).ravel() / umi * 100
    logx = (sparse.diags(10000 / umi) @ raw).tocsr()
    logx.data = np.log1p(logx.data)
    counts = {d: int(np.sum(donor[train] == d)) for d in sorted(set(donor[train]))}
    weight = np.array([1.0 / counts[d] for d in donor[train]])
    row_scale = np.sqrt(weight)
    x = logx[train][:, reference["features"]].toarray() / reference["scale"]
    weighted_x = x * row_scale[:, None]
    mainflow.tsv(pd.DataFrame({"cell_id": md.loc[train, "cell_id"].to_numpy(), "donor_id": donor[train],
                               "donor_cells": [counts[d] for d in donor[train]],
                               "squared_error_weight": weight, "input_row_multiplier": row_scale}), out / "cell_training_weights.tsv")
    mainflow.tsv([{"donor_id": d, "cells": n, "total_squared_error_weight": float(weight[donor[train] == d].sum())}
                  for d, n in counts.items()], out / "donor_training_weight_summary.tsv")
    protocol = {"created_utc": started, "purpose": "additional prespecified all-cell equal-donor sensitivity",
                "main_script_sha256": mainflow.digest(Path(mainflow.__file__)),
                "selected_k_reused": k, "feature_list_reused": True, "gene_scales_reused": True,
                "candidate_genes_excluded": targets, "all_main_onfh_cells": len(train), "training_donors": counts,
                "objective": "sum_d (1/n_d) sum_i_in_d ||X_i-W_iH||^2, implemented as X_i/sqrt(n_d); nonnegative W is free per cell",
                "usage_projection": "project original unweighted normalized expression onto fitted fixed H",
                "consensus": "random-init NMF; Hungarian-aligned L2 components to medoid; arithmetic mean then L2 renormalization",
                "comparison": "same-cell full-reference vs weighted-model donor-internal target associations; separately show agreement with main LODO effects",
                "no_new_LODO_evaluation": True, "not_independent_validation": True, "arguments": vars(args)}
    mainflow.json_write(protocol, out / "protocol.json")
    fits, rows = [], []
    for offset in range(args.seeds):
        seed = args.seed + offset
        status("fitting_all_cells", seed=seed, cells=len(train), k=k)
        model = NMF(n_components=k, init="random", random_state=seed, max_iter=args.max_iter,
                    tol=args.tol, solver="cd", shuffle=True)
        with warnings.catch_warnings(record=True) as captured:
            warnings.simplefilter("always", ConvergenceWarning)
            model.fit_transform(weighted_x)
        fits.append(mainflow.normalize_rows(model.components_))
        rows.append({"seed": seed, "iterations": model.n_iter_,
                     "max_iteration_warning": any(issubclass(w.category, ConvergenceWarning) for w in captured),
                     "relative_weighted_reconstruction_error": model.reconstruction_err_ / np.linalg.norm(weighted_x)})
    pair = np.eye(len(fits))
    for i in range(len(fits)):
        for j in range(i):
            rr, cc = linear_sum_assignment(-(fits[i] @ fits[j].T))
            pair[i, j] = pair[j, i] = np.mean((fits[i] @ fits[j].T)[rr, cc])
    medoid = int(np.argmax(pair.mean(axis=1)))
    aligned = []
    for h in fits:
        rr, cc = linear_sum_assignment(-(fits[medoid] @ h.T))
        aligned.append(h[cc[np.argsort(rr)]])
    h = mainflow.normalize_rows(np.mean(aligned, axis=0))
    distinct = [np.sum(aligned[i] * aligned[j], axis=1) for i in range(len(aligned)) for j in range(i)]
    stability = np.mean(distinct, axis=0) if distinct else np.ones(k)
    weighted = {"features": reference["features"], "scale": reference["scale"], "h": h, "k": k}
    order, cosine, common = mainflow.compare_models(reference, weighted)
    weighted["h"] = weighted["h"][order]
    stability = stability[order]
    np.savez_compressed(out / "models" / "weighted_all_main_cells.npz", feature_indices=weighted["features"],
                        scale=weighted["scale"], h=weighted["h"], train_indices=train,
                        row_squared_error_weights=weight, seed_stability=stability)
    mainflow.tsv(rows, out / "tables" / "weighted_fit_diagnostics.tsv")
    usage, diag = mainflow.project_model(logx, np.arange(len(md)), weighted)
    refusage, refdiag = mainflow.project_model(logx, np.arange(len(md)), reference)
    labels = ["P" + str(i + 1) for i in range(k)]
    mainflow.tsv(pd.concat([md[["cell_id", "donor_id"]], pd.DataFrame(usage, columns=labels)], axis=1), out / "weighted_program_usage.tsv")
    weights = []
    for p, label in enumerate(labels):
        coeff = weighted["h"][p] * weighted["scale"]
        rank = np.argsort(np.argsort(-coeff)) + 1
        for j, fid in enumerate(weighted["features"]):
            weights.append({"gene": genes[fid], "program": label, "weight": coeff[j], "rank": rank[j]})
    mainflow.tsv(weights, out / "weighted_program_gene_weights.tsv")
    relations = []
    panels, subtype, _ = mainflow.panel_scores(logx, raw, train, genes, excluded)
    for d in sorted(counts):
        idx = train[donor[train] == d]
        relations.extend(mainflow.association_rows(raw, logx, idx, md, usage[idx], panels, subtype, targets, genes, "weighted_all_main_cells"))
        relations.extend(mainflow.association_rows(raw, logx, idx, md, refusage[idx], panels, subtype, targets, genes, "reference_full_fit_same_cells"))
    mainflow.tsv(relations, out / "tables" / "target_state_association_by_donor.tsv")
    summaries = mainflow.aggregate_associations(relations, args.seed)
    mainflow.tsv(summaries, out / "target_state_association_summary.tsv")
    compare = summaries.pivot(index=["target", "state", "scope"], columns="analysis", values="median_adjusted_spearman").reset_index()
    lodo = pd.read_csv(mainroot / "target_state_association_summary.tsv", sep="\t")
    lodo = lodo[lodo.analysis == "LODO_main"][["target", "state", "scope", "median_adjusted_spearman", "donors_evaluable", "coherent_association_flag"]]
    lodo = lodo.rename(columns={"median_adjusted_spearman": "main_lodo_median_adjusted_spearman", "donors_evaluable": "main_lodo_donors_evaluable", "coherent_association_flag": "main_lodo_coherent_association_flag"})
    compare = compare.merge(lodo, on=["target", "state", "scope"], how="left", validate="one_to_one")
    compare["weighted_minus_reference_full"] = compare.weighted_all_main_cells - compare.reference_full_fit_same_cells
    compare["same_sign_as_reference_full"] = np.where(compare[["weighted_all_main_cells", "reference_full_fit_same_cells"]].notna().all(axis=1), np.sign(compare.weighted_all_main_cells) == np.sign(compare.reference_full_fit_same_cells), np.nan)
    compare["same_sign_as_main_lodo"] = np.where(compare[["weighted_all_main_cells", "main_lodo_median_adjusted_spearman"]].notna().all(axis=1), np.sign(compare.weighted_all_main_cells) == np.sign(compare.main_lodo_median_adjusted_spearman), np.nan)
    mainflow.tsv(compare, out / "target_direction_sensitivity.tsv")
    loading = [{"program": label, "loading_cosine_with_main_reference": cosine[p], "weighted_seed_pairwise_cosine": stability[p],
                "shared_features": common, "median_usage_spearman_across_donors": float(np.nanmedian([
                    mainflow.corr(mainflow.stats.rankdata(usage[train[donor[train] == d], p]),
                                  mainflow.stats.rankdata(refusage[train[donor[train] == d], p])) for d in counts]))}
               for p, label in enumerate(labels)]
    mainflow.tsv(loading, out / "program_loading_sensitivity.tsv")
    final = {"status": "COMPLETED", "exit_code": 0, "started_utc": started, "completed_utc": mainflow.utc(),
             "main_onfh_cells": len(train), "donors": len(counts), "selected_k": k,
             "all_donors_equal_total_loss_weight": all(abs(weight[donor[train] == d].sum() - 1) < 1e-10 for d in counts),
             "programs_cosine_ge_0_5": int((cosine >= .5).sum()), "projection": diag,
             "not_independent_validation": True, "new_LODO_performed": False}
    mainflow.json_write(final, out / "status.json")
    print(json.dumps(final), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--main-results", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--seeds", type=int, default=3)
    parser.add_argument("--seed", type=int, default=20261028)
    parser.add_argument("--max-iter", type=int, default=600)
    parser.add_argument("--tol", type=float, default=1e-4)
    parser.add_argument("--threads", type=int, default=2)
    args = parser.parse_args()
    try:
        with threadpool_limits(limits=args.threads):
            run(args)
    except Exception as exc:
        output = Path(args.output_dir)
        output.mkdir(parents=True, exist_ok=True)
        mainflow.json_write({"status": "FAILED", "exit_code": 1, "updated_utc": mainflow.utc(), "error": str(exc), "traceback": traceback.format_exc()}, output / "status.json")
        raise
