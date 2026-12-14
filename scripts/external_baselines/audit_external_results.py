#!/usr/bin/env python3
"""Independent table-level audit of archived outputs; no new scientific analysis."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
import run_external_baselines as flow


def independent_adjust(p, by=False):
    values = list(map(float, p))
    order = sorted(range(len(values)), key=lambda i: values[i])
    factor = sum(1/k for k in range(1, len(values)+1)) if by else 1
    result = [None]*len(values)
    running = 1.0
    for rank in range(len(order), 0, -1):
        i = order[rank-1]
        running = min(running, values[i]*len(values)*factor/rank)
        result[i] = running
    return np.array(result)


def main(args):
    root, output = Path(args.results), Path(args.out)
    paths = flow.resolve_paths(Path(args.v7_root))
    manifest = pd.read_csv(root/"output_manifest.tsv", sep="\t")
    hash_rows = []
    for item in manifest.itertuples():
        path = root/item.file
        ok = path.stat().st_size == item.bytes and flow.core.sha(path) == item.sha256
        hash_rows.append(dict(file=item.file, hash_and_bytes_match=bool(ok)))
    if not all(r["hash_and_bytes_match"] for r in hash_rows):
        raise AssertionError("Remote output manifest mismatch")
    candidates = set(pd.read_csv(paths["candidates"], sep="\t").gene)
    panels = json.loads(paths["panels"].read_text(encoding="utf-8"))["functional"]
    weights = pd.read_csv(paths["weights"], sep="\t")
    universe = sorted(set(weights.gene).union(*(set(panels[p])-candidates for p in flow.BASELINES)))
    samples = pd.read_csv(root/"scores_by_sample_all.tsv", sep="\t")
    direct_rows = []
    for dataset, inputkey in [("GSE60332", "bone"), ("GSE206927", "pparg")]:
        matrix = pd.read_csv(paths[inputkey], sep="\t", index_col=0)
        if dataset == "GSE206927":
            matrix = np.log2(matrix+1)
        background = matrix.loc[sorted(set(universe)&set(matrix.index))].mean(axis=0)
        for row in samples.loc[samples.dataset.eq(dataset)].itertuples():
            if row.kind == "fixed_panel":
                genes = sorted((set(panels[row.representation])-candidates)&set(matrix.index))
                value = float(matrix.loc[genes, row.sample].mean())
            else:
                table = weights.loc[weights.program.eq(row.representation)].set_index("gene").weight.sort_values(ascending=False)
                table = table.loc[table > 0]
                if row.definition == "top100":
                    table = table.head(100)
                table = table.loc[table.index.isin(matrix.index)]
                value = float((matrix.loc[table.index, row.sample]*table).sum()/table.sum())
            if row.adjustment == "union1535_centered":
                value -= float(background[row.sample])
            error = abs(value-row.score)
            direct_rows.append(dict(dataset=dataset, representation=row.representation, definition=row.definition,
                                    adjustment=row.adjustment, sample=row.sample, direct_score=value,
                                    archived_score=row.score, absolute_difference=error,
                                    reproduced=bool(np.isclose(value,row.score,atol=1e-10,rtol=1e-8))))
    if len(direct_rows) != 1120 or not all(r["reproduced"] for r in direct_rows):
        raise AssertionError("Direct source-to-score audit failed")
    reference = pd.read_csv(root/"conditional_reference_all.tsv", sep="\t")
    donor = pd.read_csv(root/"bone_donor_sign_flip_all.tsv", sep="\t")
    correction_rows = []
    for kind, frame, pcol, bhcol, bycol, n in [
        ("conditional", reference.loc[reference.adjustment.eq("raw")], "p_conditional_weight_reference", "q_BH_42", "q_BY_42", 42),
        ("donor", donor, "p_exact_sign_flip", "q_BH_28", "q_BY_28", 28)]:
        for definition, group in frame.groupby("definition"):
            if len(group) != n:
                raise AssertionError("Wrong adjustment family")
            bh_error = float(np.max(abs(independent_adjust(group[pcol])-group[bhcol])))
            by_error = float(np.max(abs(independent_adjust(group[pcol],True)-group[bycol])))
            correction_rows.append(dict(test=kind, definition=definition, hypotheses=n,
                                        BH_max_error=bh_error, BY_max_error=by_error,
                                        pass_corrections=bh_error<1e-12 and by_error<1e-12))
    if not all(r["pass_corrections"] for r in correction_rows):
        raise AssertionError("Independent multiplicity audit failed")
    output.mkdir(parents=True, exist_ok=True)
    flow.tsv(hash_rows, output/"remote_manifest_verification.tsv")
    flow.tsv(direct_rows, output/"direct_input_score_audit.tsv")
    flow.tsv(correction_rows, output/"independent_multiplicity_audit.tsv")
    audit = dict(status="PASSED", remote_files_verified=len(hash_rows), direct_scores_verified=len(direct_rows),
                 maximum_direct_score_difference=max(r["absolute_difference"] for r in direct_rows),
                 correction_families_verified=len(correction_rows), method="direct original-matrix weighted or panel mean; independent reverse-rank q calculation",
                 additional_scientific_analysis=False)
    flow.core.write_json(audit, output/"independent_audit.json")
    print(json.dumps(audit))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v7-root", required=True)
    parser.add_argument("--results", required=True)
    parser.add_argument("--out", required=True)
    main(parser.parse_args())
