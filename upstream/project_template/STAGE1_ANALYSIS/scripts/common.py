"""Local paths and aggregate I/O for the FDA quarterly analysis."""
import csv
import hashlib
from pathlib import Path

STAGE = Path(__file__).resolve().parents[1]
PROJECT = STAGE.parent
WORK = STAGE / "work"
DB = WORK / "analysis.sqlite"
TABLES = STAGE / "tables"
CONFIG = STAGE / "config"
QUARTERS = (2, 3)
MOLECULES = ("orforglipron", "semaglutide", "tirzepatide")


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(path, header, records):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def archive(kind, quarter):
    return PROJECT / f"data/raw/{kind}/faers_{kind}_2026q{quarter}.zip"
