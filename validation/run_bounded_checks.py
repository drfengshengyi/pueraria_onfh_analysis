"""Run engineering tests and bounded numerical recalculation using packaged inputs.

This does not refit the NMF models, rerun the identity audit, or process donor RDS files.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
CURRENT = ROOT / "validation/current_run"
WORK = ROOT / "validation/_work"


def run(command: list[str], cwd: Path, log_path: Path) -> str:
    completed = subprocess.run(
        [sys.executable, "-X", "utf8", "-B", *command], cwd=cwd, text=True, encoding="utf-8",
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False,
    )
    output = completed.stdout.replace(str(ROOT), "<REPO>")
    log_path.write_text(output, encoding="utf-8")
    if completed.returncode:
        raise RuntimeError(f"Command failed ({completed.returncode}): {' '.join(command)}; see {log_path.name}")
    return output


def compare_tables(expected_path: Path, actual_path: Path, keys: list[str], expected_rows: int) -> dict[str, object]:
    expected = pd.read_csv(expected_path, sep="\t")
    actual = pd.read_csv(actual_path, sep="\t")
    if len(expected) != expected_rows or len(actual) != expected_rows:
        raise AssertionError(f"Unexpected row count for {expected_path.name}: {len(expected)}, {len(actual)}")
    if expected.duplicated(keys).any() or actual.duplicated(keys).any():
        raise AssertionError(f"Duplicate comparison keys for {expected_path.name}")
    expected = expected.set_index(keys).sort_index()
    actual = actual.set_index(keys).sort_index()
    if not expected.index.equals(actual.index) or set(expected.columns) != set(actual.columns):
        raise AssertionError(f"Keys or columns differ for {expected_path.name}")
    actual = actual[expected.columns]
    maximum = 0.0
    compared_numeric = 0
    for column in expected.columns:
        if pd.api.types.is_numeric_dtype(expected[column]):
            left = expected[column].to_numpy(dtype=float)
            right = actual[column].to_numpy(dtype=float)
            if not np.allclose(left, right, atol=1e-12, rtol=1e-10, equal_nan=True):
                raise AssertionError(f"Numeric mismatch in {expected_path.name}: {column}")
            difference = np.abs(left - right)
            if np.isfinite(difference).any():
                maximum = max(maximum, float(np.nanmax(difference)))
            compared_numeric += int(np.isfinite(left).sum())
        else:
            if not expected[column].fillna("<NA>").astype(str).equals(actual[column].fillna("<NA>").astype(str)):
                raise AssertionError(f"Non-numeric mismatch in {expected_path.name}: {column}")
    return {
        "rows": expected_rows,
        "keys": keys,
        "numeric_values_compared": compared_numeric,
        "maximum_absolute_difference": maximum,
        "numeric_tolerance": {"atol": 1e-12, "rtol": 1e-10},
        "nonnumeric_columns_exact": True,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun", action="store_true", help="Replace only this script's previously generated validation reports")
    args = parser.parse_args()
    if args.rerun:
        shutil.rmtree(CURRENT, ignore_errors=True)
        shutil.rmtree(WORK, ignore_errors=True)
        for generated in [ROOT / "validation/repository_validation.json", ROOT / "validation/static_check.json"]:
            generated.unlink(missing_ok=True)
    if CURRENT.exists() or WORK.exists():
        raise FileExistsError("Use --rerun to replace this script's generated reports, or run in a fresh checkout")
    CURRENT.mkdir(parents=True)
    WORK.mkdir(parents=True)
    result: dict[str, object] = {
        "status": "RUNNING",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "Current engineering tests and bounded numerical recalculation from packaged frozen inputs; not a full NMF/identity/RDS reproduction.",
        "software_current": {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__},
    }
    try:
        run(["validation/validate_repository.py", "--output", "validation/current_run/static_initial.json"], ROOT, CURRENT / "static_initial.log")

        test_output = run(["test_external_baselines.py"], ROOT / "scripts/external_baselines", CURRENT / "synthetic_tests.log")
        if "Ran 5 tests" not in test_output or "OK" not in test_output:
            raise AssertionError("The five synthetic tests did not report success")
        result["synthetic_tests"] = {"status": "PASS", "tests": 5, "scope": "Synthetic mathematical/engineering checks only"}

        compound_out = WORK / "compound"
        run([
            "scripts/score_direct_compound_responses.py",
            "--v7-root", "frozen_inputs/feasibility_v7",
            "--matrix", "frozen_inputs/application_v8/inputs/GSE226627_gene_log2response.tsv.gz",
            "--metadata", "frozen_inputs/application_v8/inputs/GSE226627_response_metadata.tsv",
            "--out", str(compound_out),
        ], ROOT, CURRENT / "compound_run.log")
        response_check = compare_tables(
            ROOT / "results/tables/S6e_direct_compound_program_responses.tsv",
            compound_out / "compound_program_responses.tsv",
            ["compound", "program", "definition"], 24,
        )
        contribution_check = compare_tables(
            ROOT / "results/tables/S6f_direct_compound_gene_contributions.tsv.gz",
            compound_out / "gene_contributions.tsv.gz",
            ["compound", "program", "definition", "gene"], 14768,
        )
        compound_report = {
            "status": "PASS",
            "responses": response_check,
            "gene_contributions": contribution_check,
            "comparison": "Numeric values and keys, not gzip bytes or floating-point text formatting",
            "metadata_version_note": "The historical protocol records a 1441-byte metadata file (ea6e4ec...); the frozen scoring input is 1553 bytes (732b3bca...). The v24 S6g annotation is documented separately. The matrix and scientific weights have matching hashes. Metadata is hashed but not read for numeric scoring.",
        }
        (CURRENT / "compound_comparison.json").write_text(json.dumps(compound_report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        result["compound_response_recalculation"] = compound_report

        external_out = WORK / "external_audit"
        run([
            "scripts/external_baselines/audit_external_results.py",
            "--v7-root", "frozen_inputs/feasibility_v7",
            "--results", "results/external_baselines",
            "--out", str(external_out),
        ], ROOT, CURRENT / "external_audit.log")
        external_audit = json.loads((external_out / "independent_audit.json").read_text(encoding="utf-8"))
        if external_audit.get("status") != "PASSED" or external_audit.get("direct_scores_verified") != 1120:
            raise AssertionError("External independent audit did not pass all 1,120 scores")
        shutil.copy2(external_out / "independent_audit.json", CURRENT / "external_independent_audit.json")
        shutil.copy2(external_out / "independent_multiplicity_audit.tsv", CURRENT / "external_multiplicity_audit.tsv")
        result["external_score_audit"] = {
            "status": "PASS",
            "direct_scores_verified": external_audit["direct_scores_verified"],
            "maximum_direct_score_difference": external_audit["maximum_direct_score_difference"],
            "correction_families_verified": external_audit["correction_families_verified"],
            "scope": "Independent source-matrix scoring and BH/BY recalculation; no new permutation run and no NMF refit",
        }

        result["not_rerun"] = [
            "Donor RDS export and uniform identity generation",
            "NMF training, LODO refitting, and weighted all-cell sensitivity",
            "External 2,000-permutation execution",
            "Identity-marker and stricter-gate analysis requiring the large count matrix",
        ]
        result["historical_records_location"] = "results/audits and protocols; these are archived records, not current-run claims"
        result["status"] = "PASS"
        (ROOT / "validation/repository_validation.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        shutil.rmtree(WORK)
        run(["validation/validate_repository.py", "--output", "validation/static_check.json"], ROOT, CURRENT / "static_final.log")
        print(json.dumps(result, ensure_ascii=False, indent=2))
    except Exception as exc:
        result["status"] = "FAIL"
        result["error"] = str(exc).replace(str(ROOT), "<REPO>")
        (ROOT / "validation/repository_validation.json").write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        raise


if __name__ == "__main__":
    main()
