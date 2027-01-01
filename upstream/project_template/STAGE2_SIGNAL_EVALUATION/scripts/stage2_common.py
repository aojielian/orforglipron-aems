"""File and read-only database helpers for the follow-up analysis."""
import csv
from pathlib import Path
import sqlite3

STAGE = Path(__file__).resolve().parents[1]
ROOT = STAGE.parent
STAGE1 = ROOT / "STAGE1_ANALYSIS"
TABLES = STAGE / "tables"
DB = STAGE1 / "work/analysis.sqlite"


def read_tsv(path):
    with path.open(newline="", encoding="utf-8") as s:
        return list(csv.DictReader(s, delimiter="\t"))


def write_tsv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".building")
    with temporary.open("w", newline="", encoding="utf-8") as s:
        writer = csv.writer(s, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    temporary.replace(path)


def connect():
    return sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
