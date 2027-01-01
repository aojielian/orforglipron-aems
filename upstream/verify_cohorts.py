#!/usr/bin/env python3
"""Recalculate 96 archived first-receipt estimates and all cells from rebuilt raw records."""
import argparse
from collections import defaultdict
import csv
from datetime import date
import importlib.util
import math
from pathlib import Path
import sys

RUN = Path("stage5_targeted_supplement/run_20261120_132031")
S4 = Path("STAGE4_TARGETED_REVISION")
NUMERIC = ("ror_mh", "ci_low", "ci_high")
CELL_COUNTS = ("a","b","c","d","n_stratum","n_target_stratum",
               "n_comparator_stratum","usable","event_informative")


def load_core(project):
    spec = importlib.util.spec_from_file_location("stage5_core", project / RUN / "analysis_code/stage5_core.py")
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    if project != model.ROOT:
        raise ValueError("Project root mismatch.")
    return model


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def key(row):
    return (row.get("analysis_id",row.get("cutoff_date",row["population"])),
            row.get("comparator",row.get("comparison")), row.get("event",row.get("pt")))


def cell_key(row):
    return (row["reporter_category"],row["first_receipt_quarter"])


def check_strata(cells, expected):
    by_key = {cell_key(r):r for r in expected}
    if len(by_key) != 8 or set(by_key) != {cell_key(r) for r in cells}:
        raise ValueError("Unequal strata or duplicate reference keys.")
    for cell in cells:
        ref = by_key[cell_key(cell)]
        for col in CELL_COUNTS:
            if cell[col] != int(ref[col]):
                raise ValueError(f"Stratum count differs in {col} at {key(ref)} {cell_key(ref)}")
        if cell["support_status"] != ref["support_status"]:
            raise ValueError(f"Support category differs at {key(ref)} {cell_key(ref)}")


def analysis_sets(model, cases, groups, cohort, forms):
    all_us = {pid for pid, row in cases.items() if row[4]=="US"}
    pairs = {}
    for (pop, drug), arms in cohort.items():
        pairs[pop,drug] = arms
        code = "ALL" if pop==model.BASE[0] else "WM"
        short = "SEMA" if drug==model.PAIR[0] else "TIRZ"
        pairs["US_"+code+"_"+short,drug] = tuple(a & all_us for a in arms)
        if drug==model.PAIR[0]:
            for label, exposure in (("ORAL",model.FORM[0]),("INJECTABLE",model.FORM[1])):
                pairs["ROUTE_"+code+"_"+label,drug] = (arms[0], {p for p in arms[1] if forms[p]==exposure})
    for cutoff in ("2026-04-30","2026-05-31","2026-06-30","2026-07-31","2026-08-31","2026-09-30"):
        allowed = {p for p,r in cases.items() if r[2]<=cutoff.replace("-","")}
        for drug in model.PAIR:
            pairs[cutoff,drug] = tuple(a & allowed for a in cohort[model.BASE[0],drug])
    return pairs


def verify(project):
    model = load_core(project)
    cases, groups, cohort, events, target = model.load_cohorts()
    model.baseline(cohort, events, groups, target)
    forms = model.read_route(cohort)
    assert model.CHECKS and all(x["status"]=="PASS" for x in model.CHECKS)
    pairs = analysis_sets(model, cases, groups, cohort, forms)
    refs = [*read(project / S4 / "03B_HP_CORRECTED_REPORTER_QUARTER_EFFECTS.tsv"),
            *read(project / RUN / "TABLE_S5_02_TARGETED_SENSITIVITY.tsv"),
            *read(project / RUN / "CUMULATIVE_CORE_ROR.tsv")]
    strata = [r for r in read(project / S4 / "17A_BASELINE_REPORTER_MH_STRATUM_COUNTS.tsv")
              if r["estimation_plan"]=="HP_corrected_reporter_quarter"]
    strata += read(project / RUN / "STRATA_COUNTS_STAGE5.tsv")
    strata += read(project / RUN / "CUMULATIVE_STRATA_COUNTS.tsv")
    by_analysis = defaultdict(list)
    for row in strata:
        by_analysis[key(row)].append(row)
    assert len(refs)==len(by_analysis)==len({key(r) for r in refs})==96
    assert len(strata)==768
    result = []
    flags = []
    families = defaultdict(list)
    audit = []
    for ref in refs:
        label, drug, event = key(ref)
        est, cells = model.fit(label,ref["population"],drug,event,pairs[label,drug],events,groups)
        check_strata(cells, by_analysis[label,drug,event])
        support = [f"{scope}_{arm}_{measure}" for scope in model.SCOPES
                   for arm in ("target","comparator") for measure in ("events","n")]
        support += [scope + "_strata" for scope in model.SCOPES]
        for col in support:
            if int(ref[col]) != est[col]:
                raise ValueError(f"Discrepant {col} in {key(ref)}")
        assert ref["status"]==est["status"]=="ESTIMABLE"
        if "log_p" in ref:
            assert math.isclose(float(ref["log_p"]),est["log_p"],abs_tol=1e-10,rel_tol=1e-12)
            family = ref.get("family_id",ref["population"])
            families[family].append((est,ref))
        errors = [abs(est[k] - float(ref[k])) for k in NUMERIC]
        assert max(errors)<1e-9
        audit.append(dict(analysis=label,comparator=drug,event=event,cell_rows=len(cells),
                          support_fields=len(support),max_abs_error=max(errors),check="PASS"))
        result.append(dict(analysis=label, comparator=drug, event=event,
                           **{col:est[col] for col in support + list(NUMERIC)},
                           status=est["status"]))
        flags.extend(dict(analysis=label,comparator=drug,event=event,reporter_category=r["reporter_category"],
                          first_receipt_quarter=r["first_receipt_quarter"],
                          **{col:r[col] for col in CELL_COUNTS}, support_status=r["support_status"]) for r in cells)
    assert len(families)==6
    for name, pairs in families.items():
        assert len(pairs)==12
        qlog = model.S4CORE.MH.bh_log([item[0]["log_p"] for item in pairs], family_size=12)
        for val, (_,ref) in zip(qlog,pairs,strict=True):
            expected = ref.get("q_bh",ref.get("q_bh_12"))
            assert model.S4CORE.MH.fmt_p(None,val)==expected, (name, key(ref),"BH")
    out = project / "rebuild_qa"
    write(out / "estimates.tsv", result)
    write(out / "strata.tsv", flags)
    write(out / "reconciliation.tsv", audit)
    print("Compared",len(result),"MH/RBG estimates,",len(flags),"cells and 72 adjusted p-values.")
    print("Maximum absolute error",max(row["max_abs_error"] for row in audit))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, required=True)
    args = parser.parse_args()
    verify(args.project_root.resolve())
