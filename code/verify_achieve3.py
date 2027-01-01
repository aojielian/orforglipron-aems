"""Recompute twelve risk ratios and differences for the Figure 4 comparisons.

Requires only Python 3.11+ and the supplied aggregate figure data. Use
python3 -B code/verify_achieve3.py > path/to/new_results.tsv
Pass the legacy CSV as the first argument to replay historical registry estimates.
No study materials are downloaded. The check is numerical, not a source audit.
"""
import csv
from math import exp, hypot, isclose, log, sqrt
from pathlib import Path
from statistics import NormalDist
import sys

Z = NormalDist().inv_cdf(0.975)
ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/"plots/data/Fig4_data.tsv"
METRICS = ("rr", "rr_ci_low", "rr_ci_high", "risk_difference", "rd_ci_low", "rd_ci_high")


def wilson(x, n):
    p = x/n
    mid = (2*x+Z*Z)/(2*(n+Z*Z))
    half = Z*sqrt(Z*Z+4*x*(1-p))/(2*(n+Z*Z))
    return mid-half, mid+half


def estimate(a, n1, c, n0):
    if not (0 < a < n1 and 0 < c < n0):
        raise ValueError("Figure 4 comparisons must have strictly positive cells.")
    p, q = a/n1, c/n0
    low1, high1 = wilson(a, n1)
    low0, high0 = wilson(c, n0)
    delta = p-q
    half = Z*sqrt(1/a-1/n1+1/c-1/n0)
    rr = p/q
    return (rr, exp(log(rr)-half), exp(log(rr)+half),
            delta, delta-hypot(p-low1, high0-q), delta+hypot(high1-p, q-low0))


def source_counts(legacy):
    """Key the two dose pairs by study arm and outcome, independent of row order."""
    groups = [
        ("achieve3_counts.tsv", "registry_nonserious" if legacy else "table2_teae",
         "otherEvents" if legacy else "TEAE",
         "registry_nonserious_symptoms" if legacy else "lancet_teae_symptoms"),
        ("achieve3_discontinuations.tsv", "table2_discontinuation",
         "AE_leading_to_treatment_stop", "treatment_discontinuation"),
    ]
    comparison = {}
    for filename, variable, event_class, panel in groups:
        with (ROOT/"study_tables"/filename).open(encoding="utf-8", newline="") as table:
            counts = {}
            for r in csv.DictReader(table, delimiter="\t"):
                key = (r["term"], r["arm"])
                if key in counts:
                    raise ValueError(f"Duplicate participant count in {filename}")
                counts[key] = (int(r[variable]), int(r["N"]))
        for term in {x[0] for x in counts}:
            for ofg, sema in (("12 mg Orforglipron", "7 mg Semaglutide"),
                              ("36 mg Orforglipron", "14 mg Semaglutide")):
                key = ("NCT06045221", event_class, term, ofg, sema)
                comparison[key] = (panel, counts[term, ofg] + counts[term, sema])
    if len(comparison) != 12:
        raise ValueError("Expected eight symptom and four discontinuation comparisons")
    return comparison


def main():
    if len(sys.argv) > 2:
        raise SystemExit("Usage: verify_achieve3.py [Fig4_data.tsv | legacy_source.csv]")
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else SOURCE
    legacy = path.suffix.lower() == ".csv"
    expected = source_counts(legacy)
    output = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    output.writerow(("nct", "event_class", "endpoint", "treatment", "comparator", "a",
                     "n1", "c", "n0", *METRICS))
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = csv.DictReader(f, delimiter="," if legacy else "\t")
        for line, row in enumerate(rows, 2):
            key = (row["nct"], row["event_class"], row["pt"] or row["endpoint"],
                   row["treatment_group"] or row["treatment"],
                   row["comparator_group"] or row["comparator"])
            if key not in expected:
                raise ValueError(f"Unexpected or duplicate contrast on row {line}")
            panel, counts = expected.pop(key)
            observed = tuple(float(row[x] or row[y]) for x, y in (
                ("a_treatment", "affected_treatment"), ("n_treatment", "at_risk_treatment"),
                ("a_comparator", "affected_comparator"), ("n_comparator", "at_risk_comparator")))
            if row["plot_panel"] != panel or counts != observed:
                raise ValueError(f"Endpoint or participant counts differ on row {line}")
            values = estimate(*counts)
            for metric, actual in zip(METRICS, values, strict=True):
                if not isclose(float(row[metric]), actual, rel_tol=5.01e-8, abs_tol=1e-12):
                    raise ValueError(f"Mismatch on row {line} for {metric}")
            output.writerow((*key, *counts, *values))
    if expected:
        raise ValueError("Missing trial contrasts")
    definition = "registry nonserious" if legacy else "published TEAE"
    print(f"PASS: 12 contrasts ({definition} and discontinuation), 72 estimates and limits.",
          file=sys.stderr)


if __name__ == "__main__":
    main()
