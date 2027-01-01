"""Resolve current quarterly inputs from an append-only download ledger."""
from collections import defaultdict
import json
import re

from common import PROJECT, QUARTERS, read_tsv, sha256


SUCCESS = {"DOWNLOADED_VALIDATED", "VALIDATED_EXISTING"}
REQUIRED = frozenset({
    *(f"data/raw/{kind}/faers_{kind}_2026q{q}.zip" for kind in ("ascii", "xml") for q in QUARTERS),
})


def fingerprint(row):
    size = int(row["bytes"])
    digest = row["sha256"].lower()
    if size <= 0 or not re.fullmatch(r"[a-f0-9]{64}", digest):
        raise ValueError(f"Invalid fingerprint for {row['relative_path']}")
    return size, digest


def current_assets(project=PROJECT, required=REQUIRED):
    rows = read_tsv(project / "DOWNLOAD_MANIFEST.tsv")
    marker = json.loads((project / "DOWNLOAD_COMPLETE.json").read_text())
    if (marker.get("status") != "complete" or marker.get("validated_assets") != len(required)
            or marker.get("data_quarters") != [f"2026Q{q}" for q in QUARTERS]):
        raise ValueError("Completion marker does not certify the required asset set.")
    history = defaultdict(list)
    for row in rows:
        if row["relative_path"] in required:
            history[row["relative_path"]].append(row)
    result = {}
    for name in sorted(required):
        entries = history[name]
        if not entries:
            raise ValueError(f"Required asset missing from download ledger: {name}")
        last = entries[-1]
        if last["status"] not in SUCCESS:
            raise ValueError(f"Latest download status is {last['status']} for {name}")
        fingerprints = {fingerprint(r) for r in entries if r["status"] in SUCCESS}
        if len(fingerprints) != 1:
            raise ValueError(f"Conflicting validated fingerprints for {name}")
        path = project / name
        if not path.is_file():
            raise FileNotFoundError(path)
        if (path.stat().st_size, sha256(path)) != fingerprint(last):
            raise ValueError(f"Actual file differs from validated fingerprint: {name}")
        result[name] = last
    return result
