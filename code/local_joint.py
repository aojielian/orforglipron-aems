#!/usr/bin/env python3
"""Local, read-only extension to the frozen Stage 5 semaglutide comparison."""
import argparse
import csv
import hashlib
import importlib.util
import math
from pathlib import Path
import sys

RUN = Path("stage5_targeted_supplement/run_20261120_132031")
S5 = RUN / "analysis_code/stage5_core.py"
REF = RUN / "TABLE_S5_02_TARGETED_SENSITIVITY.tsv"
CELLS = RUN / "STRATA_COUNTS_STAGE5.tsv"
# Frozen INPUT_DISCOVERY.tsv and PACKAGE_CONTENTS.tsv, including the private cache.
HASHES = {
    S5: "96909299286d5cd12cea0d2a8bcfccd355d219b6a89d92e61c21d6cb25227faf",
    REF: "44fa05743bb1ac93a23055ba61878221d100817891ab948c62ec943a7576aa91",
    CELLS: "2d274cc62e329b935d871372a0552ca72308e89a76f49fef612725364bc9f6b4",
    RUN / "local_only/formulation_membership.tsv": "a2e4e8b6e52493122867c0ca5f13ba8c65e3ebc0b9d5434ce6db27493ff0ced8",
    Path("STAGE1_ANALYSIS/work/analysis.sqlite"): "cfaeffa988e8f9c3c0c2d3fc92075f756b94ae5990561f6b56adbeb9585d3237",
    Path("STAGE1_ANALYSIS/config/indication_dictionary.tsv"): "1cc32e911c8df00fce4b41f86a7080c2204e6a904294adae5511af58ecdb358c",
    Path("STAGE2_SIGNAL_EVALUATION/scripts/03_reporter_analysis.py"): "47f4f0f89d76486f0cbf671d8ec720071b46fa11cc1f2b9ddfb28c9f3cf0cae0",
    Path("STAGE4_TARGETED_REVISION/code/run_core.py"): "bccb56a5cb64c23f0edf57d665674d482806f6d08ecff50ab2f9fc2c0399f71f",
    Path("STAGE4_TARGETED_REVISION/03B_HP_CORRECTED_REPORTER_QUARTER_EFFECTS.tsv"): "8b2f2cf93685f1f8026a577e2d3daa797103943336ef0e57d492198448302593",
}
ORIGINAL = ("US_WM_SEMA", "ROUTE_WM_ORAL", "ROUTE_WM_INJECTABLE")
JOINT = ("US_WM_ORAL", "US_WM_INJECTABLE")
SUPPORT = [f"{s}_{a}_{v}" for s in ("selected", "both_arm", "event_informative")
           for a in ("target", "comparator") for v in ("n", "events")]
EFFECT = ["ror_mh", "ci_low", "ci_high"]


def require(ok, reason):
    if not ok:
        raise SystemExit("Stopped before export. " + reason)


def load_original(root):
    require(__debug__, "Run without -O to enable original checks.")
    for name, expected in HASHES.items():
        src = root / name
        require(src.is_file(), f"Missing frozen file {name}")
        with src.open("rb") as f:
            require(hashlib.file_digest(f, "sha256").hexdigest() == expected,
                    f"Input differs from the frozen version of {name}")
    sys.dont_write_bytecode = True
    spec = importlib.util.spec_from_file_location("locked_s5", root / S5)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    require(m.ROOT == root and len(m.PT) == 6, "Project root or endpoint mismatch.")
    return m


def branches(all_pair, wm, cases, groups, forms):
    """Stage 5 has already excluded pair co-mentions and linked indications."""
    t, c = wm
    require(t <= all_pair[0] and c <= all_pair[1] and all_pair[0].isdisjoint(all_pair[1]),
            "Inconsistent weight-management sets or pair overlap.")
    us = {p for p in t | c if cases[p][4] == "US"}
    q3 = {p for p in t | c if groups[p][1] == "Q3"}
    oral = {p for p in c if forms[p] == "oral_evidence"}
    inj = {p for p in c if forms[p] == "injectable_evidence"}
    return {
        "ALL_SEMA": all_pair, "WM_SEMA": wm,
        "US_WM_SEMA": (t & us, c & us),
        "ROUTE_WM_ORAL": (t, oral), "ROUTE_WM_INJECTABLE": (t, inj),
        "US_WM_ORAL": (t & us, oral & us), "US_WM_INJECTABLE": (t & us, inj & us),
        "Q3_US_WM_ORAL": (t & us & q3, oral & us & q3),
    }


def keyed_cells(rows):
    return sorted((r["reporter_category"], r["first_receipt_quarter"],
                   *(int(r[k]) for k in "abcd")) for r in rows)


def verify_original(name, pt, estimate, cells, references, strata):
    ref = references[name, pt]
    old = [r for r in strata if (r["analysis_id"], r["event"]) == (name, pt)]
    require(keyed_cells(cells) == keyed_cells(old) and len(old) == 8 and
            all(estimate[k] == int(ref[k]) for k in SUPPORT) and
            all(math.isclose(float(estimate[k]), float(ref[k]), rel_tol=1e-9, abs_tol=1e-9)
                for k in EFFECT), f"Stage 5 result mismatch for {name}, {pt}.")


def compute(m, root):
    cases, groups, cohorts, events, target = m.load_cohorts()
    m.baseline(cohorts, events, groups, target)
    forms = m.read_route(cohorts)
    failed = [r["check"] for r in m.CHECKS if r["status"] != "PASS"]
    require(bool(m.CHECKS) and not failed, "Stage 4/5 checks failed. " + ", ".join(failed))
    arms = branches(*(cohorts[pop, "semaglutide"] for pop in m.BASE), cases, groups, forms)
    refs = {(r["analysis_id"], r["event"]): r for r in m.S4CORE.read(root / REF)}
    old_cells = m.S4CORE.read(root / CELLS)
    results, strata, family = [], [], []
    for name, pair in arms.items():
        pop = m.BASE[0] if name == "ALL_SEMA" else m.BASE[1]
        for pt in m.PT:
            r, cells = m.fit(name, pop, "semaglutide", pt, pair, events, groups)
            if name in ORIGINAL:
                verify_original(name, pt, r, cells, refs, old_cells)
            fields = SUPPORT + ["selected_strata", "both_arm_strata", "event_informative_strata",
                                *EFFECT, "p_cmh", "log_p", "status", "estimation_limitation"]
            row = dict(analysis_id=name, event=pt, **{k:r[k] for k in fields},
                       sparse=int(min(r["both_arm_target_events"],r["both_arm_comparator_events"]) < 5),
                       q_joint_bh12=None)
            results.append(row)
            if name in JOINT:
                family.append(row)
            for s in cells:
                fields = ("reporter_category","first_receipt_quarter","a","b","c","d",
                          "usable","event_informative","support_status")
                strata.append(dict(analysis_id=name, event=pt, **{k:s[k] for k in fields}))
    require(len(family) == 12 and len(results) == 48, "Incomplete analysis.")
    logs = m.S4CORE.MH.bh_log([r["log_p"] for r in family], family_size=12)
    for row, q in zip(family, logs, strict=True):
        if q is not None:
            row["q_joint_bh12"] = math.exp(q)
    return results, strata


def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows({k: "NA" if v is None else v for k,v in r.items()} for r in rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--project-root", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    root, out = args.project_root.resolve(), args.out.resolve()
    require(not out.exists() and out.parent.is_dir(), "Use a fresh directory under an existing parent.")
    require(not any(out.is_relative_to(root / name.parts[0]) for name in HASHES),
            "Choose output outside frozen stages.")
    m = load_original(root)
    results, strata = compute(m, root)
    out.mkdir(mode=0o700)
    write(out / "joint_estimates.tsv", results)
    write(out / "joint_strata.tsv", strata)
    write(out / "frozen_checks.tsv", [
        {"check":r["check"], "status":r["status"]} for r in m.CHECKS] +
        [{"check":"Frozen input hashes (9) and Stage 5 WM checks (18 estimates + cells)", "status":"PASS"}])
    print("Export complete. Review support, sparsity and non-estimable rows before interpretation.")


if __name__ == "__main__":
    main()
