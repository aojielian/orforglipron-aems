"""Stage 5 locked MH sensitivity and cumulative source-data production."""
from __future__ import annotations

import argparse
import csv
import importlib.util
import io
import json
import math
import sqlite3
from collections import Counter
from datetime import date
from pathlib import Path
from zipfile import ZipFile

RUN = Path(__file__).resolve().parents[1]
ROOT = RUN.parents[1]
S4 = ROOT / "STAGE4_TARGETED_REVISION"
DB = ROOT / "STAGE1_ANALYSIS/work/analysis.sqlite"
R3 = ROOT / "CDI_Submission_Package/Online_Resource_2_Tables_and_Source_Records.zip"
SOURCE_S3 = "Tables/Supplementary_Table_S3_Complete_sensitivity_analyses.csv"
SOURCE_S30 = "Tables/Supplementary_Table_S30_Monthly_first_receipt_counts.csv"
spec = importlib.util.spec_from_file_location("stage4_core", S4 / "code/run_core.py")
S4CORE = importlib.util.module_from_spec(spec)
spec.loader.exec_module(S4CORE)
PT = tuple(S4CORE.MH.ENDPOINTS)
CORE = ("NAUSEA", "CONSTIPATION")
PAIR = ("semaglutide", "tirzepatide")
TARGET = "orforglipron"
CATS = tuple(c for c in S4CORE.CATEGORIES if c != "hp_unconfirmed")
FORM = ("oral_evidence","injectable_evidence","uncertain_or_other","conflicting_evidence")
BASE = ("original_spontaneous_ps","weight_management")
DATA_VERSION = "frozen FDA AEMS 2026Q2+Q3"
SCOPES = ("selected", "both_arm", "event_informative")
FOUR = "abcd"
CHECKS = []


def write(name, rows):
    path = RUN / name
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows({k: "NA" if v is None else v for k, v in r.items()} for r in rows)


def r3_rows(member):
    with ZipFile(R3) as z, z.open(member) as f:
        return list(csv.DictReader(io.TextIOWrapper(f, encoding="utf-8-sig", newline="")))


def check(item, expected, observed, source, kind="INTEGER_AGREEMENT", tol=0):
    if tol:
        ok = all(math.isclose(float(a),float(b),rel_tol=tol,abs_tol=tol)
                 for a,b in zip(expected,observed,strict=True))
    else:
        ok = expected == observed
    CHECKS.append(dict(check=item,expected=str(expected),observed=str(observed),
                       classification=kind if ok else "GENUINE_MISMATCH",status="PASS" if ok else "FAIL",
                       source=source))
    return ok


def gate():
    write("BASELINE_RECONCILIATION.tsv", CHECKS)
    if any(r["status"] == "FAIL" for r in CHECKS):
        raise SystemExit("BLOCKED_INPUTS: see BASELINE_RECONCILIATION.tsv")


def open_db():
    return sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True)


def load_cohorts():
    """Exact frozen version, own-PS WM links, full-molecule pair exclusions."""
    own_wm = sorted(r["pt"] for r in S4CORE.read(ROOT / "STAGE1_ANALYSIS/config/indication_dictionary.tsv")
                    if r["category"]=="weight_management")
    mention = {d:set() for d in (TARGET,*PAIR)}
    ps = {d:set() for d in mention}
    wm = {d:set() for d in mention}
    cases, events = {}, {pt:set() for pt in PT}
    with open_db() as con:
        params = ",".join("?" for _ in own_wm)
        for pid,mol,role,is_wm,cid,archive,received,occp,country in con.execute(f"""
            SELECT d.pid,d.molecule,d.role, d.role='PS' AND d.seq<>'' AND EXISTS(
                SELECT 1 FROM indi i WHERE i.pid=d.pid AND i.seq=d.seq AND i.pt IN ({params})
            ),c.caseid,c.quarter,c.init_fda_dt,c.occp_cod,c.occr_country
            FROM drug d JOIN source s USING(pid) JOIN cases c USING(pid)
            WHERE d.molecule IN ('orforglipron','semaglutide','tirzepatide')
              AND s.reporttype='1' AND c.init_fda_dt BETWEEN '20260401' AND '20260930'
        """, own_wm):
            mention[mol].add(pid)
            cases[pid] = (cid, archive, received, occp, (country or "").strip().upper())
            if role=="PS":
                ps[mol].add(pid)
                if is_wm:
                    wm[mol].add(pid)
        for pt in PT:
            events[pt] = {pid for pid, in con.execute("SELECT pid FROM reac WHERE pt=?", (pt,))
                          if pid in cases}
    groups, cohort = {}, {}
    for pid,(_,_,initial,occp,_) in cases.items():
        parsed = date.fromisoformat(initial)
        category = S4CORE.MH.category(occp)
        groups[pid] = ("known_hcp" if category=="hp_unconfirmed" else category,
                       "Q2" if parsed.month<=6 else "Q3")
    for comp in PAIR:
        t, c = ps[TARGET]-mention[comp], ps[comp]-mention[TARGET]
        assert not t & c
        cohort[BASE[0],comp] = (t,c)
        cohort[BASE[1],comp] = (t & wm[TARGET],c & wm[comp])
    return cases, groups, cohort, events, ps[TARGET]


def fit(identifier,pop,comp,pt,arms,events,groups):
    strata = S4CORE.make_strata(pop,identifier,comp,pt,arms,events[pt],groups.__getitem__,CATS)
    result = S4CORE.estimate(strata)
    for arm, members in zip(("target","comparator"),arms,strict=True):
        assert result[f"selected_{arm}_n"]==len(members)
        assert result[f"selected_{arm}_events"]==len(members & events[pt])
        assert result[f"event_informative_{arm}_n"] <= result[f"both_arm_{arm}_n"] <= len(members)
    return result, strata


def baseline(cohort,events,groups,target):
    ref = {(r["population"],r["comparison"],r["pt"]):r for r in
           S4CORE.read(S4/"03B_HP_CORRECTED_REPORTER_QUARTER_EFFECTS.tsv")}
    check("target spontaneous PS N/nausea/constipation/both",(3047,714,331,81),
          (len(target),len(target & events[CORE[0]]),len(target & events[CORE[1]]),
           len(target & events[CORE[0]] & events[CORE[1]])),"Stage 4 baseline")
    for key, ns in zip(((BASE[0],PAIR[0]),(BASE[0],PAIR[1]),(BASE[1],PAIR[0]),(BASE[1],PAIR[1])),
                       ((3046,23257),(3041,36798),(2322,7680),(2320,19458)),strict=True):
        check("/".join(key)+"/selected",ns,tuple(map(len,cohort[key])),"Stage 4 report cohort")
        for pt in CORE:
            pop, comp = key
            r, _ = fit("REFERENCE",pop,comp,pt,cohort[key],events,groups)
            old = ref[pop,comp,pt]
            size_fields = [f"{s}_{a}_{v}" for s in SCOPES for a in ("target","comparator") for v in ("n","events")]
            check(f"{pop}/{comp}/{pt}/support",tuple(int(old[k]) for k in size_fields),
                  tuple(r[k] for k in size_fields),"Stage 4 03B")
            effect_fields = ("ror_mh","ci_low","ci_high")
            check(f"{pop}/{comp}/{pt}/MH",tuple(float(old[k]) for k in effect_fields),
                  tuple(r[k] for k in effect_fields),"Stage 4 03B","NUMERIC_AGREEMENT",1e-9)
            if pop==BASE[0]:
                anchors={("NAUSEA","semaglutide"):2.53,("NAUSEA","tirzepatide"):2.02,
                         ("CONSTIPATION","semaglutide"):2.40,("CONSTIPATION","tirzepatide"):2.09}
                check(f"{comp}/{pt}/R3 printed",anchors[pt,comp],round(r["ror_mh"],2),
                      "Task anchors/CDI R3","DISPLAY_ROUNDING_CONFIRMED")
    return ref


def read_route(cohort):
    rows = S4CORE.read(RUN/"local_only/formulation_membership.tsv")
    form = {int(r["pid"]):r["formulation"] for r in rows}
    allowed = set(FORM)
    universe = cohort[BASE[0],PAIR[0]][1]
    check("formulation one row per report",len(universe),len(rows),"qualified Stage 5 local cache")
    check("formulation membership matches complete semaglutide comparator arm",0,
          len(form.keys() ^ universe),"qualified Stage 5 local cache")
    check("invalid formulation levels",0,len(set(form.values())-allowed),"qualified Stage 5 local cache")
    for pop, expect in zip(BASE,((3465,17978,1713,101),(1419,5885,326,50)),strict=True):
        counts=Counter(form.get(p) for p in cohort[pop,PAIR[0]][1])
        check(pop+"/four formulation categories",expect,tuple(counts[k] for k in FORM),
              "Stage 4 SEMAGLUTIDE_ROUTE_FEASIBILITY / R3 S47")
    return form


def summarize_support(rows):
    checks=("total_candidate_strata","single_arm_nonempty_strata","empty_strata")
    return dict(zip(checks,(len(rows),sum(bool(r["n_stratum"]) and not r["usable"] for r in rows),
                            sum(not r["n_stratum"] for r in rows)),strict=True))


def targeted(context, only_us):
    cases,groups,cohort,events,target=context
    refs=baseline(cohort,events,groups,target)
    old_us={(r["comparison"],r["pt"]):r for r in r3_rows(SOURCE_S3)
            if r["analysis_set"]=="us_occurrence" and r["comparison"] in PAIR}
    assert len(old_us)==12
    form = None if only_us else read_route(cohort)
    gate()
    us = {p for p,record in cases.items() if record[4]=="US"}
    result, strata, comparison_arms = [], [], []
    scope_fields = [f"{s}_{a}_{v}" for s in SCOPES for a in ("target","comparator") for v in ("n","events")]
    for label,pop in zip(("ALL","WM"),BASE,strict=True):
        us_branches=[(f"US_{label}_{short}",comp,"US occurrence, both arms",tuple(x & us for x in cohort[pop,comp]),
                      f"US_{label}_12")
                     for short,comp in zip(("SEMA","TIRZ"),PAIR,strict=True)]
        route_branches=[]
        if form is not None:
            full_t,full_c=cohort[pop,PAIR[0]]
            route_branches=[(f"ROUTE_{label}_{tag}",PAIR[0],route,(full_t,{p for p in full_c if form[p]==route}),
                             f"ROUTE_{label}_12")
                            for tag,route in zip(("ORAL","INJECTABLE"),FORM[:2],strict=True)]
        for identifier,comp,restriction,arms,family in us_branches+route_branches:
            ref_arms=cohort[pop,comp]
            kind="US" if identifier.startswith("US") else "ROUTE"
            for idx,arm in enumerate(("target","comparator")):
                full,sub=ref_arms[idx],arms[idx]
                if kind=="US":
                    assert all(cases[p][4]=="US" for p in sub)
                    excluded_empty=sum(not cases[p][4] for p in full)
                    excluded_other=len(full)-len(sub)-excluded_empty
                else:
                    assert arms[0]==ref_arms[0] and not arms[0]&arms[1]
                    excluded_empty,excluded_other=0,len(full)-len(sub)
                comparison_arms.append(dict(analysis_id=identifier,population=pop,comparator=comp,arm=arm,
                              reference_selected=len(full),new_selected=len(sub),excluded_unknown_country=excluded_empty,
                              excluded_other_country_or_formulation=excluded_other,
                              restriction=restriction))
            for pt in PT:
                r,cells=fit(identifier,pop,comp,pt,arms,events,groups)
                ref=refs[pop,comp,pt]
                stratified_change=("selected cohort and stratification support changed"
                                   if (r["both_arm_target_n"],r["both_arm_comparator_n"])!=
                                   (int(ref["both_arm_target_n"]),int(ref["both_arm_comparator_n"]))
                                   else "same both-arm totals")
                old = old_us[comp,pt] if kind=="US" and pop==BASE[0] else {}
                if old:
                    selected_cells=S4CORE.cells(arms,events[pt])
                    check(f"{identifier}/{pt}/EXISTING US crude counts",tuple(int(old[k]) for k in FOUR),
                          selected_cells,"R3 "+SOURCE_S3)
                result.append(dict(analysis_id=identifier,population=pop,comparator=comp,restriction=restriction,
                   event=pt,data_version=DATA_VERSION,estimate_role="NEW",family_id=family,family_size_planned=12,
                   **{k:r[k] for k in scope_fields},selected_strata=r["selected_strata"],
                   both_arm_strata=r["both_arm_strata"],event_informative_strata=r["event_informative_strata"],
                   **summarize_support(cells),ror_mh=r["ror_mh"],ci_low=r["ci_low"],ci_high=r["ci_high"],
                   p_cmh=r["p_cmh"],log_p=r["log_p"],status=r["status"],
                   sparse=int(min(r["both_arm_target_events"],r["both_arm_comparator_events"])<5),
                   not_estimable_reason=r["estimation_limitation"],reference_role="REFERENCE",
                   reference_ror_mh=ref["ror_mh"],reference_ci_low=ref["ci_low"],reference_ci_high=ref["ci_high"],
                   reference_q_bh_12=ref["q_bh_12"],
                   **{f"reference_{k}":ref[k] for k in scope_fields},
                   ror_ratio_to_reference=(r["ror_mh"]/float(ref["ror_mh"]) if r["ror_mh"] is not None else None),
                   change_note=stratified_change,existing_role="EXISTING" if old else "NA",
                   **{f"existing_crude_{k}":old.get(k,"NA") for k in (*FOUR,"ror","ci_low","ci_high","p","q_family")},
                   existing_source=("R3 "+SOURCE_S3 if old else "NA")))
                strata.extend(dict(analysis_id=identifier,event=pt,family_id=family,**s) for s in cells)
    gate()
    for family in sorted({r["family_id"] for r in result}):
        rows=[r for r in result if r["family_id"]==family]
        assert len(rows)==12
        S4CORE.q_values(rows,"q_bh")
    # Four branch-specific cell check comparisons use aligned selected and MH support.
    assert len(result)==(24 if only_us else 48)
    prefix="local_only/" if only_us else ""
    write(prefix+"TABLE_S5_02_TARGETED_SENSITIVITY.tsv",result)
    write(prefix+"STRATA_COUNTS_STAGE5.tsv",strata)
    write(prefix+"RESTRICTION_FLOW_STAGE5.tsv",comparison_arms)
    print(len(result),"prespecified targeted results; estimable:",sum(r["status"]=="ESTIMABLE" for r in result))


def cumulative(context):
    cases,groups,cohort,events,target=context
    refs=baseline(cohort,events,groups,target)
    bymonth=Counter(cases[p][2][:6] for p in target)
    source={r["month"]:int(r["n"]) for r in r3_rows(SOURCE_S30)
            if r["analysis_set"]=="target_spontaneous_ps"}
    check("first receipt month counts for full target",source,dict(bymonth),"R3 S30")
    rows,raw=[],[]
    for cutoff in ("2026-04-30","2026-05-31","2026-06-30","2026-07-31","2026-08-31","2026-09-30"):
        day=cutoff.replace("-","")
        eligible={p for p,r in cases.items() if r[2]<=day}
        for comp in PAIR:
            arms=tuple(a & eligible for a in cohort[BASE[0],comp])
            for pt in CORE:
                est,cells=fit("CUMULATIVE",BASE[0],comp,pt,arms,events,groups)
                if cutoff=="2026-09-30":
                    ref=refs[BASE[0],comp,pt]
                    check(f"September endpoint/{comp}/{pt}",(ref["ror_mh"],ref["ci_low"],ref["ci_high"]),
                          (est["ror_mh"],est["ci_low"],est["ci_high"]),"Stage 4 03B","NUMERIC_AGREEMENT",1e-9)
                for k in ("p_cmh","log_p","pt","comparison","estimation_plan"):
                    est.pop(k)
                rows.append(dict(cutoff_date=cutoff,comparator=comp,event=pt,data_version=DATA_VERSION,
                                 **est,sparse=int(min(est["both_arm_target_events"],
                                                      est["both_arm_comparator_events"])<5),
                                 time_axis="retrospective cumulative first FDA receipt of frozen latest version"))
                raw.extend(dict(cutoff_date=cutoff,event=pt,**r) for r in cells)
    gate()
    assert len(rows)==24
    write("CUMULATIVE_CORE_ROR.tsv",rows)
    write("CUMULATIVE_STRATA_COUNTS.tsv",raw)
    print("Cumulative endpoints:",len(rows),"estimable:",sum(r["status"]=="ESTIMABLE" for r in rows))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("step",choices=("us","targeted","cumulative"))
    step=ap.parse_args().step
    context=load_cohorts()
    if step=="cumulative":
        previous=S4CORE.read(RUN/"BASELINE_RECONCILIATION.tsv")
        cumulative(context)
        unique={r["check"]:r for r in previous+CHECKS}
        write("BASELINE_RECONCILIATION.tsv",list(unique.values()))
    else:
        targeted(context,step=="us")


if __name__=="__main__":
    main()
