#!/usr/bin/env python3
"""Reconstruct the April–September 2026 report cohorts using four local FDA ZIP files."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import os
from pathlib import Path
import platform
import shutil
import sqlite3
import subprocess
import sys
import time

BASE = Path(__file__).resolve().parent
TEMPLATE = BASE / "project_template"
STAGE1 = Path("STAGE1_ANALYSIS")
STAGE4 = Path("STAGE4_TARGETED_REVISION")
STAGE5 = Path("stage5_targeted_supplement/run_20261120_132031")


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def records(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def prepare(raw, output):
    if output.exists() or not output.parent.is_dir():
        raise ValueError("Choose a fresh output directory under an existing parent.")
    if output.is_relative_to(raw) or output.is_relative_to(BASE):
        raise ValueError("Choose a separate output directory outside the source and code trees.")
    for item in records(BASE / "source_modules.tsv"):
        if sha(TEMPLATE / item["file"]) != item["candidate_sha256"]:
            raise ValueError("Source checksum mismatch: " + item["file"])
    manifest = records(BASE / "fda_archives.tsv")
    if len(manifest) != 4:
        raise ValueError("A complete four-file archive manifest is required.")
    for item in manifest:
        rel = Path(item["relative_path"]).relative_to("data/raw")
        src = raw / rel
        if not src.is_file() or src.stat().st_size != int(item["bytes"]):
            raise ValueError("Missing or wrong-sized archive: " + str(rel))
    output.mkdir(mode=0o700)
    shutil.copytree(TEMPLATE, output, dirs_exist_ok=True)
    for item in manifest:
        rel = Path(item["relative_path"])
        src = raw / rel.relative_to("data/raw")
        dest = output / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dest)
        if sha(dest) != item["sha256"]:
            raise ValueError("Archive checksum mismatch: " + str(rel))
    for rel in (STAGE1 / "work", STAGE1 / "tables", STAGE4 / "local_only",
                STAGE5 / "local_only", "STAGE2_SIGNAL_EVALUATION/tables",
                "STAGE2_SIGNAL_EVALUATION/provenance", "STAGE3_CASE_BAYES/tables",
                "STAGE3_CASE_BAYES/provenance", "STAGE3_CASE_BAYES/reports", "rebuild_qa"):
        (output / rel).mkdir(exist_ok=True, parents=True)


def run(output, script, *args):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
               MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
               MPLBACKEND="Agg", MPLCONFIGDIR=str(output / "rebuild_qa" / "mpl"),
               PYTHONNOUSERSITE="1", PYTHONHASHSEED="0")
    env.pop("PYTHONPATH", None)
    cmd = [sys.executable, "-B", str(script), *args]
    when = datetime.now(timezone.utc).isoformat()
    start = time.perf_counter()
    print("START", when, script, *args, flush=True)
    result = subprocess.run(cmd, cwd=output, env=env, check=False)
    with (output / "rebuild_qa" / "steps.tsv").open("a", encoding="utf-8") as f:
        f.write("\t".join((when, str(script), " ".join(args), str(result.returncode),
                           f"{time.perf_counter()-start:.3f}"))+"\n")
    result.check_returncode()
    print("PASS", script, *args, flush=True)


def check_reference(output, rel):
    src = TEMPLATE / rel
    dest = output / rel
    if src.read_bytes() != dest.read_bytes():
        raise ValueError("Rebuilt aggregate differs: " + str(rel))
    print("MATCH", rel, len(records(dest)), "rows", flush=True)


def main():
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw-root", type=Path, required=True, help="Directory containing ascii/ and xml/")
    ap.add_argument("--out", type=Path, required=True, help="New private working directory")
    options = ap.parse_args()
    output = options.out.resolve()
    prepare(options.raw_root.resolve(), output)
    (output / "rebuild_qa/steps.tsv").write_text("started_utc\tscript\targuments\texit_code\tseconds\n")
    print("Python", platform.python_version(), platform.machine(), "SQLite", sqlite3.sqlite_version)
    for item in (BASE / "requirements.lock").read_text().splitlines():
        name, expected = item.split("==")
        installed = importlib.metadata.version(name)
        if installed != expected:
            raise ValueError(f"Version mismatch for {name}: {installed}, expected {expected}")
    run(output, STAGE1 / "scripts/01_parse_and_clean.py")
    run(output, STAGE1 / "scripts/02_link_reporttype.py", "ingest")
    run(output, STAGE1 / "scripts/02_link_reporttype.py", "join")
    print("Database SHA-256", sha(output / STAGE1 / "work/analysis.sqlite"), flush=True)
    run(output, STAGE4 / "code/fields_xml.py")
    check_reference(output, STAGE4 / "fields/HP_XML_COVERAGE.tsv")
    run(output, STAGE4 / "code/fields_ascii.py")
    for table in ("SEMAGLUTIDE_ROUTE_EVIDENCE_CROSSTAB.tsv", "SEMAGLUTIDE_ROUTE_FEASIBILITY.tsv"):
        check_reference(output, STAGE4 / "fields" / table)
    run(output, STAGE5 / "analysis_code/formulation_composition.py")
    print("Formulation cache SHA-256", sha(output / STAGE5 / "local_only/formulation_membership.tsv"), flush=True)
    run(output, BASE / "verify_cohorts.py", "--project-root", str(output))
    print("Reconstruction complete. All generated data and caches belong in the private output tree.")


if __name__ == "__main__":
    main()
