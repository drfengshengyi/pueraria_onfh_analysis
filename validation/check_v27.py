"""Recompute and compare the v27 tables in an isolated temporary directory."""
from __future__ import annotations

import argparse
import csv
import math
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from itertools import zip_longest
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
INDEX = Path("results/table_index.tsv")
S8 = [f"S8{x}" for x in "abcdef"]
S9 = [f"S9{x}" for x in "abcde"]
EXTRA = ["S9g", "S9h", "S9i"]
GO = [f"S10{x}" for x in "abcdefghijkl"]
PERM = ["S3a", "S3i", "S6a"]


def same_field(expected: str, actual: str) -> bool:
    if expected == actual:
        return True
    # Only tolerate round-off in decimal fields. Keep counts and labels exact.
    if not any(x in expected for x in ".eE"):
        return False
    try:
        a, b = float(expected), float(actual)
    except ValueError:
        return False
    return math.isfinite(a) and math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12)


def compare(reference: Path, generated: Path) -> str:
    if reference.read_bytes() == generated.read_bytes():
        return "byte-identical"
    with reference.open(encoding="utf-8-sig", newline="") as left, \
            generated.open(encoding="utf-8-sig", newline="") as right:
        pairs = zip_longest(csv.reader(left, delimiter="\t"), csv.reader(right, delimiter="\t"))
        for line, (a, b) in enumerate(pairs, 1):
            if a is None or b is None or len(a) != len(b):
                raise ValueError(f"{generated.name}, row {line}: shape mismatch")
            for col, (x, y) in enumerate(zip(a, b), 1):
                if (line == 1 and x != y) or not same_field(x, y):
                    raise ValueError(f"{generated.name}, row {line}, field {col}: {x!r} != {y!r}")
    return "matched within tolerance"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true",
                        help="Also recompute both 200,000-draw backgrounds and the independent seed")
    args = parser.parse_args()
    with (ROOT / INDEX).open(encoding="utf-8-sig", newline="") as stream:
        paths = {r["id"]: Path(r["file"]) for r in csv.DictReader(stream, delimiter="\t")}
    expected = S8 + S9 + EXTRA + GO + (PERM + ["S9f"] if args.full else [])
    env = {**os.environ, "PYTHONUTF8": "1", "OPENBLAS_NUM_THREADS": "1",
           "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    env.pop("PYTHONOPTIMIZE", None)
    with TemporaryDirectory(prefix="onfh-v27-") as tmp:
        work = Path(tmp)
        scripts = work / "reproduce"
        shutil.copytree(ROOT / "reproduce/inputs", scripts / "inputs")
        for folder in ("src", "inputs"):
            shutil.copytree(ROOT / "reproduce/GO_BP" / folder, scripts / "GO_BP" / folder)
        for script in (ROOT / "reproduce").glob("*.py"):
            shutil.copyfile(script, scripts / script.name)
        (work / "results/tables").mkdir(parents=True)
        shutil.copyfile(ROOT / INDEX, work / INDEX)
        # Withhold reference answers. Only checked products feed the next stage.
        for key, path in paths.items():
            if path.is_absolute() or path.parent != Path("results/tables"):
                raise ValueError(f"Unexpected index path for {key}")
            if key not in expected:
                shutil.copyfile(ROOT / path, work / path)

        def run(name: str, *options: str) -> None:
            subprocess.run([sys.executable, "-B", str(scripts / name), *options],
                           cwd=work, env=env, check=True)

        def verify(keys: list[str]) -> None:
            for key in keys:
                output = scripts / "recalculated" / f"{key}.tsv"
                result = compare(ROOT / paths[key], output)
                print(f"{key}: {result}", flush=True)
                shutil.copyfile(output, work / paths[key])

        if args.full:
            jobs = [("--background", "1500"), ("--background", "1535"), ("--check-seed",)]
            with ThreadPoolExecutor(max_workers=3) as pool:
                futures = [pool.submit(run, "recalculate_permutations.py", *job) for job in jobs]
                for future in futures:
                    future.result()
            verify(PERM)
            run("summarize_precision.py")
            verify(["S9f"])
        run("recalculate.py")
        verify(S8)
        run("recalculate_S9.py")
        verify(S9)
        for step in ("analyze", "contrast", "fig1e"):
            run(f"GO_BP/src/{step}.py")
        for key in GO:
            output = scripts / "GO_BP/recalculated" / paths[key].name
            result = compare(ROOT / paths[key], output)
            print(f"{key}: {result}", flush=True)
            shutil.copyfile(output, work / paths[key])
        # The post hoc comparison uses S9d, S9f, S10k and S10b.
        run("recalculate_S9_extra.py")
        verify(EXTRA)
    print(f"PASS: {len(expected)} tables checked against the v27 supplement.")


if __name__ == "__main__":
    main()
