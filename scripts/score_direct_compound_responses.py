"""Score published aggregate compound responses using every frozen EC program.

This deliberately produces no replicate-level error bars or hypothesis tests.
The input must contain explicitly labelled, gene-level log2 response columns;
missing program genes are excluded with coverage reported, never filled as zero.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--v7-root", required=True)
    p.add_argument("--matrix", required=True)
    p.add_argument("--metadata", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise FileExistsError("Use an empty output directory")
    v7 = Path(a.v7_root)
    weights_path = v7 / "results/state_01/program_gene_weights.tsv"
    targets_path = v7 / "inputs/frozen_candidate_genes.tsv"
    matrix = pd.read_csv(a.matrix, sep="\t", index_col=0)
    if matrix.index.has_duplicates or matrix.columns.has_duplicates:
        raise ValueError("Duplicate gene or compound identifiers")
    matrix = matrix.apply(pd.to_numeric, errors="raise")
    if np.isinf(matrix.to_numpy()).any():
        raise ValueError("Infinite log response")
    weights = pd.read_csv(weights_path, sep="\t")
    targets = set(pd.read_csv(targets_path, sep="\t").gene)
    if set(weights.gene) & targets:
        raise ValueError("Candidate leakage into programs")
    if weights.duplicated(["gene", "program"]).any() or (weights.weight < 0).any():
        raise ValueError("Invalid frozen weights")
    background_genes = sorted(set(weights.gene) & set(matrix.index))
    rows, details = [], []
    for compound in matrix:
        observed = matrix[compound].dropna()
        bg = observed.reindex(background_genes).dropna()
        background = float(bg.mean())
        for program, table in weights.groupby("program"):
            w = table.set_index("gene").weight.sort_values(ascending=False)
            w = w.loc[w > 0]
            for definition, selected in [("top100", w.head(100)), ("all_weights", w)]:
                common = selected.index.intersection(observed.index)
                if len(common) < 3:
                    raise ValueError("Insufficient observed genes")
                normalized = selected.loc[common] / selected.loc[common].sum()
                response = float(normalized @ observed.loc[common])
                coverage = float(selected.loc[common].sum() / selected.sum())
                rows.append({"compound": compound, "program": program, "definition": definition,
                             "requested_genes": len(selected), "observed_genes": len(common),
                             "weight_coverage": coverage, "adequate_coverage": coverage >= .6,
                             "raw_weighted_log2_response": response,
                             "background_mean_log2_response": background,
                             "background_genes": len(bg),
                             "background_centered_response": response - background,
                             "positive_genes": int((observed.loc[common] > 0).sum()),
                             "negative_genes": int((observed.loc[common] < 0).sum()),
                             "inference": "published_aggregate_response_descriptive_only"})
                for gene in common:
                    details.append({"compound": compound, "program": program, "definition": definition,
                                    "gene": gene, "normalized_weight": float(normalized.loc[gene]),
                                    "log2_response": float(observed.loc[gene]),
                                    "weighted_contribution": float(normalized.loc[gene] * observed.loc[gene])})
    results = pd.DataFrame(rows)
    results.to_csv(out / "compound_program_responses.tsv", sep="\t", index=False)
    pd.DataFrame(details).to_csv(out / "gene_contributions.tsv.gz", sep="\t", index=False)
    manifest = {str(path): {"sha256": sha(path), "bytes": Path(path).stat().st_size}
                for path in [a.matrix, a.metadata, weights_path, targets_path]}
    protocol = {"inputs": manifest, "unit": "published aggregate log2 response, not biological replicates",
                "programs": sorted(weights.program.unique()), "definitions": ["top100", "all_weights"],
                "missing": "NaN and absent genes excluded with exact weight coverage; no zero filling",
                "background": "Per-compound mean over observed frozen program-feature genes",
                "statistics": "No p-values or replicate-level uncertainty",
                "metadata": str(a.metadata), "cell_context": "See mandatory source metadata; not presumed bone endothelium",
                "interpretation": "Cross-context compound transcriptional response, not target mediation or ONFH prevention"}
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2), encoding="utf-8")
    summary = {"status": "COMPLETED", "exit_code": 0, "n_compounds": len(matrix.columns),
               "n_programs": weights.program.nunique(), "response_rows": len(results),
               "all_coverage_above_60_percent": bool(results.adequate_coverage.all()),
               "min_weight_coverage": float(results.weight_coverage.min()),
               "headline": results[results.program.isin(["P3", "P5"])].to_dict("records")}
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
