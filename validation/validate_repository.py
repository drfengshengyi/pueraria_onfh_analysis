"""Validate the public repository copy without downloading data or refitting models."""
from __future__ import annotations

import argparse
import ast
import csv
import gzip
import hashlib
import json
import os
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEXT_SUFFIXES = {".py", ".r", ".md", ".json", ".tsv", ".txt", ".gitignore"}
MAX_FILE_BYTES = 25 * 1024 * 1024
MAX_REPOSITORY_BYTES = 100 * 1024 * 1024


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def table_rows(path: Path) -> int:
    context = gzip.open(path, "rt", encoding="utf-8-sig", newline="") if path.suffix == ".gz" else path.open("rt", encoding="utf-8-sig", newline="")
    with context as handle:
        return max(0, sum(1 for _ in csv.reader(handle, delimiter="\t")) - 1)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", help="Optional relative JSON report path")
    args = parser.parse_args()
    failures: list[str] = []
    checks: dict[str, object] = {}

    script_manifest = ROOT / "provenance/scientific_scripts.tsv"
    script_rows = read_tsv(script_manifest)
    for row in script_rows:
        path = ROOT / row["packaged_path"]
        if not path.is_file():
            failures.append(f"Missing scientific script: {row['packaged_path']}")
        elif path.stat().st_size != int(row["bytes"]) or sha256(path) != row["sha256"]:
            failures.append(f"Scientific script hash/bytes mismatch: {row['packaged_path']}")
    checks["scientific_scripts_verified"] = len(script_rows)

    input_rows = read_tsv(ROOT / "provenance/inputs.tsv")
    included = [row for row in input_rows if row["included"] == "True"]
    for row in included:
        path = ROOT / row["packaged_path"]
        if not path.is_file():
            failures.append(f"Missing frozen input: {row['packaged_path']}")
        elif path.stat().st_size != int(row["bytes"]) or sha256(path) != row["sha256"]:
            failures.append(f"Frozen input hash/bytes mismatch: {row['packaged_path']}")
    checks["included_inputs_verified"] = len(included)
    checks["excluded_large_inputs"] = [row["reproduction_path"] for row in input_rows if row["included"] == "False"]

    table_manifest = read_tsv(ROOT / "provenance/result_tables.tsv")
    for row in table_manifest:
        path = ROOT / row["packaged_path"]
        if not path.is_file():
            failures.append(f"Missing result table: {row['packaged_path']}")
            continue
        if path.stat().st_size != int(row["bytes"]) or sha256(path) != row["sha256"]:
            failures.append(f"Result table hash/bytes mismatch: {row['packaged_path']}")
        actual_rows = table_rows(path)
        if actual_rows != int(row["rows"]):
            failures.append(f"Result table row mismatch: {row['packaged_path']} ({actual_rows} != {row['rows']})")
    checks["result_tables_verified"] = len(table_manifest)
    index = read_tsv(ROOT / "results/table_index.tsv")
    indexed = {(r["id"], r["file"], r["rows"]) for r in index}
    recorded = {(r["id"], r["packaged_path"], r["rows"]) for r in table_manifest}
    checks["result_table_rows"] = sum(int(row["rows"]) for row in table_manifest)
    observed = {p.relative_to(ROOT).as_posix() for p in (ROOT / "results/tables").glob("*.tsv*")}
    if observed != {r["file"] for r in index}:
        failures.append("Unindexed or missing result tables")
    if (len(table_manifest) != 76 or len(index) != 76 or len({r["id"] for r in index}) != 76
            or indexed != recorded or checks["result_table_rows"] != 126882):
        failures.append("Expected 76 matching v27 tables and 126,882 data rows")
    required = {"docs/supplement_v27.txt", "results/table_index.tsv",
                "results/Table_S9_exploratory.xlsx", "results/Table_S10_GO_BP.xlsx",
                "reproduce/GO_BP/QA_statistics.txt"}
    required.update(r["file"] for r in index)
    required.update(r["packaged_path"] for r in script_rows + included
                    if r["packaged_path"].startswith("reproduce/"))
    entries = (ROOT / "provenance/v27_SHA256.txt").read_text(encoding="utf-8-sig").splitlines()
    hashes = [line.split("  ", 1) for line in entries]
    if len(hashes) != 107 or {name for _, name in hashes} != required:
        failures.append("Supplement inventory differs from the 107 expected v27 files")
    for expected_hash, name in hashes:
        path = ROOT / name
        if not path.is_file() or sha256(path) != expected_hash:
            failures.append(f"Supplement SHA-256 mismatch: {name}")
    checks["supplement_files_verified"] = len(hashes)

    python_files = sorted((ROOT / "scripts").rglob("*.py"))
    for directory in ("validation", "reproduce"):
        python_files.extend(sorted((ROOT / directory).glob("*.py")))
    python_files.extend(sorted((ROOT / "reproduce/GO_BP/src").glob("*.py")))
    for path in python_files:
        try:
            ast.parse(path.read_text(encoding="utf-8-sig"), filename=str(path.relative_to(ROOT)))
        except (SyntaxError, UnicodeError) as exc:
            failures.append(f"Python parse failure: {path.relative_to(ROOT)}: {exc}")
    checks["python_files_parsed"] = len(python_files)

    files = []
    excluded = {".git", ".venv", "rerun", "validation/_work", "reproduce/recalculated",
                "reproduce/GO_BP/recalculated", "reproduce/GO_BP/raw"}
    for base, dirs, names in os.walk(ROOT):
        folder = Path(base)
        dirs[:] = [d for d in dirs if d != "__pycache__"
                   and (folder / d).relative_to(ROOT).as_posix() not in excluded]
        if any((folder / name).is_symlink() for name in dirs + names):
            failures.append("Symbolic links are not permitted in the public copy")
        files.extend(folder / name for name in names)

    checks["file_count"] = len(files)
    checks["total_bytes"] = sum(path.stat().st_size for path in files)
    oversized = [str(path.relative_to(ROOT)) for path in files if path.stat().st_size > MAX_FILE_BYTES]
    if oversized:
        failures.append(f"Files over 25 MiB: {oversized}")
    if checks["total_bytes"] > MAX_REPOSITORY_BYTES:
        failures.append("Repository exceeds 100 MiB")
    if (ROOT / "frozen_inputs/feasibility_v7/inputs/counts.mtx").exists():
        failures.append("The large discovery count matrix must not be committed")

    forbidden_path = re.compile(r"(?i)(/root/|\b[A-Z]:[\\/](?:Users|人工智能\+医学))")
    credential_patterns = {
        "github_token": re.compile(r"\b(?:ghp_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{30,})\b"),
        "aws_access_key": re.compile(r"\bAKIA[0-9A-Z]{16}\b"),
        "private_key": re.compile(r"-----BEGIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----"),
    }
    flagged_paths: list[str] = []
    flagged_credentials: list[str] = []
    self_path = Path(__file__).resolve()
    for path in files:
        readable = (path.suffix.lower() in TEXT_SUFFIXES or path.name.endswith(".tsv.gz")
                    or path.name in {".gitignore", ".gitattributes"} or path.suffix == ".log")
        if not readable or path.resolve() == self_path:
            continue
        try:
            if path.name.endswith(".tsv.gz"):
                with gzip.open(path, "rt", encoding="utf-8-sig") as handle:
                    text = handle.read()
            else:
                text = path.read_text(encoding="utf-8-sig")
        except UnicodeError:
            failures.append(f"Could not scan UTF-8 file: {path.relative_to(ROOT)}")
            continue
        relative = str(path.relative_to(ROOT))
        if forbidden_path.search(text):
            flagged_paths.append(relative)
        for name, pattern in credential_patterns.items():
            if pattern.search(text):
                flagged_credentials.append(f"{relative}: {name}")
    if flagged_paths:
        failures.append(f"Local/cloud absolute paths remain: {sorted(set(flagged_paths))}")
    if flagged_credentials:
        failures.append(f"Credential-like strings remain: {sorted(set(flagged_credentials))}")
    checks["path_and_credential_scan"] = "PASS" if not flagged_paths and not flagged_credentials else "FAIL"

    report = {
        "status": "PASS" if not failures else "FAIL",
        "scope": "Static public-copy integrity, table rows, hashes, Python syntax, paths, credentials, and file sizes; not a full scientific reanalysis.",
        "checks": checks,
        "failures": failures,
    }
    if args.output:
        output = ROOT / args.output
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    raise SystemExit(0 if not failures else 1)


if __name__ == "__main__":
    main()
