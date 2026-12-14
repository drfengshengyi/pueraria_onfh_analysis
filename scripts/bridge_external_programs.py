"""Project frozen ONFH program genes into independent public EC perturbations.

This evaluates cross-context transcriptional responsiveness, not therapeutic
efficacy, activation/knockdown symmetry, or candidate-ranking accuracy.
"""
import argparse
import datetime as dt
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load_matrix(p):
    x = pd.read_csv(p, sep="\t", index_col=0)
    if x.index.has_duplicates:
        raise ValueError(f"Duplicate gene identifiers in {p}")
    x = x.apply(pd.to_numeric, errors="raise")
    if not np.isfinite(x.to_numpy()).all():
        raise ValueError(f"Nonfinite matrix values in {p}")
    return x


def load_weights(p):
    x = pd.read_csv(p, sep="\t")
    if not {"gene", "program", "weight"}.issubset(x.columns):
        raise ValueError("Weight table must have gene/program/weight columns")
    if x.duplicated(["gene", "program"]).any():
        raise ValueError("Duplicate program/gene rows")
    if (x.weight < 0).any() or not np.isfinite(x.weight).all():
        raise ValueError("Weights must be finite and nonnegative")
    return {str(k): g.set_index("gene").weight.sort_values(ascending=False)
            for k, g in x.groupby("program")}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--weights", required=True)
    p.add_argument("--baselines", required=True)
    p.add_argument("--bone", required=True)
    p.add_argument("--pparg", required=True)
    p.add_argument("--candidates", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if (out / "summary.json").exists():
        raise FileExistsError("Existing results preserved")
    protocol = dict(
        started_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        primary_program_genes="top 100 positive frozen weights, normalized on observed genes",
        sensitivity="all positive frozen weights; fixed functional baselines",
        coverage="report number and weight coverage; <60% weight coverage flagged",
        bone="8 provided donor-specific paired hydrocortisone/control log2 ratios; mean/median/donor sign/leave-one-donor sign, no cell pseudoreplication",
        pparg="log2(TPM+1); KD-control in NT and oxLDL separately; descriptive four-group interaction; no assumed donor pairing or donor-level p-values",
        background="also subtract sample mean over observed program-weight gene universe",
        interpretation="independent perturbation responsiveness only; no reversal-efficacy equivalence, no activation/knockdown symmetry, no ranking superiority",
        inputs={k: {"path": getattr(a, k), "sha256": sha(getattr(a, k))}
                for k in ["weights", "baselines", "bone", "pparg", "candidates"]})
    (out / "protocol.json").write_text(json.dumps(protocol, indent=2), encoding="utf-8")
    bone = load_matrix(a.bone)
    tpm = load_matrix(a.pparg)
    if bone.shape[1] != 8 or tpm.shape[1] != 12 or (tpm < 0).any().any():
        raise ValueError("Unexpected independent dataset dimensions or TPM")
    groups = {
        "NT_NC": [c for c in tpm if c.startswith("NT-NC_")],
        "NT_KD": [c for c in tpm if c.startswith("NT-PPARG KD_")],
        "OX_NC": [c for c in tpm if c.startswith("OxLDL-NC_")],
        "OX_KD": [c for c in tpm if c.startswith("OxLDL-PPARG KD_")],
    }
    if any(len(v) != 3 for v in groups.values()):
        raise ValueError(f"Sample groups not resolved: {groups}")
    logtpm = np.log2(tpm + 1)
    weights = load_weights(a.weights)
    universe = set().union(*(set(w.index) for w in weights.values()))
    baselines = json.loads(Path(a.baselines).read_text(encoding="utf-8"))
    if "functional" in baselines:
        baselines = baselines["functional"]
    candidates = set(pd.read_csv(a.candidates, sep="\t").gene)
    definitions = {}
    for name, w in weights.items():
        w = w.loc[(w > 0) & ~w.index.isin(candidates)]
        definitions[(name, "top100")] = w.head(100)
        definitions[(name, "all_weights")] = w
    for name, genes in baselines.items():
        if isinstance(genes, dict):
            genes = genes.get("genes", [])
        genes = sorted(set(genes) - candidates)
        if genes:
            definitions[("baseline_" + str(name), "fixed_genes")] = pd.Series(1.0, index=genes)
    details, bone_rows, pp_rows, coverage = [], [], [], []
    for dataset, mat in [("GSE60332", bone), ("GSE206927", logtpm)]:
        background_genes = sorted(universe & set(mat.index))
        background = mat.loc[background_genes].mean(axis=0)
        for (name, definition), w in definitions.items():
            observed = w.index.intersection(mat.index)
            cover = float(w.loc[observed].sum() / w.sum()) if w.sum() else 0.0
            coverage.append(dict(dataset=dataset, program=name, definition=definition,
                                 requested_genes=len(w), observed_genes=len(observed),
                                 weight_coverage=cover, adequate_coverage=cover >= 0.6))
            if len(observed) < 3:
                continue
            score = mat.loc[observed].T @ (w.loc[observed] / w.loc[observed].sum())
            for adjustment, values in [("raw", score), ("background_centered", score-background)]:
                common = dict(dataset=dataset, program=name, definition=definition,
                              adjustment=adjustment, weight_coverage=cover)
                details.extend([{**common, "sample": s, "score": float(v)} for s, v in values.items()])
                if dataset == "GSE60332":
                    arr = values.to_numpy()
                    m = float(arr.mean())
                    lodo = (arr.sum() - arr) / (len(arr) - 1)
                    bone_rows.append({**common, "n_donors": 8, "mean_paired_score": m,
                                      "median_paired_score": float(np.median(arr)),
                                      "sd": float(arr.std(ddof=1)),
                                      "positive_donors": int((arr > 0).sum()),
                                      "negative_donors": int((arr < 0).sum()),
                                      "lodo_mean_sign_retention": int((np.sign(lodo)==np.sign(m)).sum()),
                                      "lodo_mean_min": float(lodo.min()), "lodo_mean_max": float(lodo.max())})
                else:
                    means = {g: float(values.loc[cols].mean()) for g, cols in groups.items()}
                    nt = means["NT_KD"] - means["NT_NC"]
                    ox = means["OX_KD"] - means["OX_NC"]
                    pp_rows.append({**common, **means, "KD_effect_NT": nt, "KD_effect_OX": ox,
                                    "KD_by_OX_interaction": ox-nt,
                                    "OX_effect_NC": means["OX_NC"]-means["NT_NC"],
                                    "biological_donor_independence": "unresolved_no_donor_inference"})
    pd.DataFrame(coverage).to_csv(out/"program_coverage.tsv", sep="\t", index=False)
    pd.DataFrame(details).to_csv(out/"program_scores_by_sample.tsv", sep="\t", index=False)
    pd.DataFrame(bone_rows).to_csv(out/"bone_paired_program_response.tsv", sep="\t", index=False)
    pd.DataFrame(pp_rows).to_csv(out/"pparg_program_response.tsv", sep="\t", index=False)
    target_rows = []
    for gene in sorted(candidates):
        row = dict(gene=gene, bone_measured=gene in bone.index, pparg_measured=gene in tpm.index)
        if gene in bone.index:
            v = bone.loc[gene]
            row.update(bone_mean_log2ratio=float(v.mean()), bone_positive_donors=int((v>0).sum()))
        if gene in tpm.index:
            for group, cols in groups.items():
                row[group+"_mean_TPM"] = float(tpm.loc[gene, cols].mean())
            row["KD_effect_NT_log2TPM1"] = float(logtpm.loc[gene, groups["NT_KD"]].mean()-logtpm.loc[gene, groups["NT_NC"]].mean())
            row["KD_effect_OX_log2TPM1"] = float(logtpm.loc[gene, groups["OX_KD"]].mean()-logtpm.loc[gene, groups["OX_NC"]].mean())
        target_rows.append(row)
    pd.DataFrame(target_rows).to_csv(out/"candidate_external_response.tsv", sep="\t", index=False)
    kd = next((r for r in target_rows if r["gene"]=="PPARG"), {})
    summary = dict(state="COMPLETED_DESCRIPTIVE_EXTERNAL_BRIDGE", bone_genes=len(bone), pparg_genes=len(tpm),
                   n_programs=len(weights), n_definitions=len(definitions), bone_donors=8, pparg_samples=12,
                   pparg_donor_independence="unresolved", PPARG_transcript_check=kd,
                   pparg_knockdown_check_pass=all(kd.get(k, 1)<0 for k in ["KD_effect_NT_log2TPM1","KD_effect_OX_log2TPM1"]),
                   completed_utc=dt.datetime.now(dt.timezone.utc).isoformat())
    (out/"summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2), flush=True)


if __name__ == "__main__":
    main()
