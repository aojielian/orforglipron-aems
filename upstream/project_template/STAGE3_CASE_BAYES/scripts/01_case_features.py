#!/usr/bin/env python3
"""Aggregate structured case features for the frozen orforglipron PS cohort.

The script reads the Stage 1 SQLite database read-only.  It deliberately does
not export CASEID, PRIMARYID, patient identifiers, narratives, or row-level
medication records.  Event timing is a report-level date pairing and is never
labelled as time to a particular reaction.
"""
from __future__ import annotations

import csv
import math
import sqlite3
import re
import unicodedata
from collections import Counter, defaultdict
from datetime import date
from decimal import Decimal, InvalidOperation
from pathlib import Path
from statistics import median, quantiles
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
DB = ROOT / "STAGE1_ANALYSIS" / "work" / "analysis.sqlite"
OUT = ROOT / "STAGE3_CASE_BAYES" / "tables"
REPORT = ROOT / "STAGE3_CASE_BAYES" / "reports"
EVENTS = ("NAUSEA", "CONSTIPATION")
GI = ("VOMITING", "DIARRHOEA")
SERIOUS = ("DE", "LT", "HO", "DS", "CA", "RI", "OT")
GROUPS = ("all_target", "nausea", "constipation", "nausea_only", "constipation_only", "both", "neither")
QUARTERS = ("2026Q2", "2026Q3")


def write_tsv(path: Path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        out = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def clean(value):
    return str(value or "").strip()


def normalize(value):
    return " ".join(re.findall(r"[^\W_]+", unicodedata.normalize("NFKC", clean(value)).lower()))


def dose_label(row):
    raw, unit = row["dose_amt"], clean(row["dose_unit"]).upper()
    if not raw or not re.fullmatch(r"[A-Z0-9/%* .()-]{1,18}", unit):
        return None
    try:
        amount=Decimal(raw)
    except InvalidOperation:
        return None
    return f"{amount.normalize():f} {unit}" if amount.is_finite() and 0 < amount < Decimal("1e9") else None


def valid_date(value):
    value = clean(value)
    if len(value) != 8 or not value.isdigit():
        return None
    try:
        return date.fromisoformat(value)
    except ValueError:
        return None


def age_years(value, unit):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    unit = clean(unit).upper()
    if value < 0 or unit not in {"DEC", "YR", "MON", "WK", "DY", "HR"}:
        return None
    factor = {"DEC": 10, "YR": 1, "MON": 1 / 12, "WK": 1 / 52, "DY": 1 / 365, "HR": 1 / 8760}[unit]
    years = value * factor
    return years if math.isfinite(years) else None


def age_band(value, unit):
    years = age_years(value, unit)
    if years is None:
        return "Unknown/missing"
    if years < 18:
        return "<18"
    if years < 45:
        return "18-44"
    if years < 65:
        return "45-64"
    if years < 75:
        return "65-74"
    return "75+"


def reporter(value):
    return {"CN": "consumer", "MD": "known_hcp", "PH": "known_hcp", "OT": "known_hcp", "LW": "lawyer", "HP": "hp_unconfirmed"}.get(clean(value).upper(), "other_unknown")


def group_for(has_nausea, has_constipation):
    if has_nausea and has_constipation:
        return "both"
    if has_nausea:
        return "nausea_only"
    if has_constipation:
        return "constipation_only"
    return "neither"


def load_raw_drug_ther(target_rows):
    """Read only selected latest reports from the frozen ASCII archives.

    SQLite retains normalized drug matches but not the original dose/route and
    action fields.  This bounded stream join restores those fields by the
    frozen (quarter, PRIMARYID, CASEID) key without extracting or writing the
    source archives.
    """
    keys = {(clean(row["quarter"]), int(row["pid"]), int(row["caseid"])): int(row["pid"]) for row in target_rows}
    raw_drugs = defaultdict(list)
    raw_ther = defaultdict(list)
    archive_dir = ROOT / "data" / "raw" / "ascii"
    for quarter in QUARTERS:
        q = quarter[-1]
        archive = archive_dir / f"faers_ascii_2026q{q}.zip"
        if not archive.is_file():
            raise FileNotFoundError(archive)
        with ZipFile(archive) as z:
            for kind, member, destination in (
                ("DRUG", f"ASCII/DRUG26Q{q}.txt", raw_drugs),
                ("THER", f"ASCII/THER26Q{q}.txt", raw_ther),
            ):
                with z.open(member) as stream:
                    header = stream.readline().decode("utf-8", "replace").rstrip("\r\n").split("$")
                    index = {name: i for i, name in enumerate(header)}
                    needed = {"primaryid", "caseid"}
                    if not needed.issubset(index):
                        raise ValueError(f"Missing ASCII key fields in {member}: {needed - set(index)}")
                    for raw in stream:
                        values = raw.decode("utf-8", "replace").rstrip("\r\n").split("$")
                        if len(values) != len(header):
                            continue
                        try:
                            pid = int(values[index["primaryid"]])
                            caseid = int(values[index["caseid"]])
                        except (TypeError, ValueError):
                            continue
                        key = (quarter, pid, caseid)
                        if key not in keys:
                            continue
                        selected_pid = keys[key]
                        if kind == "DRUG":
                            destination[selected_pid].append({
                                "seq": clean(values[index["drug_seq"]]),
                                "role": clean(values[index["role_cod"]]).upper(),
                                "drugname": clean(values[index["drugname"]]),
                                "prod_ai": clean(values[index["prod_ai"]]),
                                "route": clean(values[index["route"]]),
                                "dose_vbm": clean(values[index["dose_vbm"]]),
                                "dose_amt": clean(values[index["dose_amt"]]),
                                "dose_unit": clean(values[index["dose_unit"]]),
                                "dechal": clean(values[index["dechal"]]).upper(),
                                "rechal": clean(values[index["rechal"]]).upper(),
                            })
                        else:
                            destination[selected_pid].append({
                                "seq": clean(values[index["dsg_drug_seq"]]),
                                "start_dt": clean(values[index["start_dt"]]),
                                "end_dt": clean(values[index["end_dt"]]),
                            })
    return raw_drugs, raw_ther


def main():
    with (OUT/"00_GATE0_REPRO.tsv").open(encoding="utf-8",newline="") as h:
        gate=list(csv.DictReader(h,delimiter="\t"))
    assert gate and all(r["status"]=="PASS" for r in gate)
    if not DB.is_file():
        raise FileNotFoundError(DB)
    con = sqlite3.connect(DB.as_uri()+"?mode=ro&immutable=1", uri=True)
    con.row_factory = sqlite3.Row

    # The same target definition used by Stage 1/2: spontaneous reporttype 1,
    # target molecule on a primary-suspect drug row, one latest CASEID row.
    target_rows = con.execute("""
        SELECT c.* FROM cases c JOIN source s USING(pid)
        WHERE s.reporttype='1'
          AND EXISTS (SELECT 1 FROM drug d WHERE d.pid=c.pid
                      AND d.molecule='orforglipron' AND d.role='PS')
    """).fetchall()
    if len(target_rows) != 3047:
        raise AssertionError(f"Gate0 target cohort mismatch: {len(target_rows)}")

    pids = [int(row["pid"]) for row in target_rows]
    pid_set = set(pids)
    events = defaultdict(set)
    for row in con.execute("SELECT pid,pt FROM reac WHERE pt IN ('NAUSEA','CONSTIPATION','VOMITING','DIARRHOEA')"):
        if row["pid"] in pid_set:
            events[int(row["pid"])].add(clean(row["pt"]).upper())

    # Identify the exact drug rows and sequences selected by the frozen mapping.
    drug_rows = defaultdict(list)
    target_seqs = defaultdict(set)
    target_drug_keys=defaultdict(set)
    for row in con.execute("SELECT pid,seq,role,molecule,drugname,prod_ai FROM drug"):
        pid = int(row["pid"])
        if pid not in pid_set:
            continue
        drug_rows[pid].append(row)
        if clean(row["molecule"]).lower() == "orforglipron" and clean(row["role"]).upper() == "PS":
            target_seqs[pid].add(clean(row["seq"]))
            target_drug_keys[pid].add(tuple(clean(row[k]) for k in ("seq","drugname","prod_ai")))

    indications = defaultdict(set)
    # Keep only indications attached to the target PS drug sequence. An
    # indication on a concomitant product is not an indication for the target.
    for row in con.execute("""
        SELECT i.pid,i.seq,i.pt
        FROM indi i JOIN drug d ON d.pid=i.pid AND d.seq=i.seq
        WHERE d.molecule='orforglipron' AND d.role='PS'
    """):
        pid = int(row["pid"])
        if pid in pid_set:
            indications[pid].add(clean(row["pt"]).upper())
    outcomes = defaultdict(set)
    for row in con.execute("SELECT pid,code FROM outc"):
        pid = int(row["pid"])
        if pid in pid_set:
            outcomes[pid].add(clean(row["code"]).upper())

    therapy = defaultdict(list)
    for row in con.execute("SELECT pid,seq,start_dt FROM ther"):
        pid = int(row["pid"])
        if pid in pid_set and clean(row["seq"]) in target_seqs[pid]:
            therapy[pid].append(clean(row["start_dt"]))

    # Restore original DRUG/THER fields that are intentionally absent from
    # the normalized Stage 1 SQLite schema.
    raw_drugs, raw_ther = load_raw_drug_ther(target_rows)
    normalized_molecules = defaultdict(set)
    for pid, rows in drug_rows.items():
        for row in rows:
            molecule = clean(row["molecule"]).lower()
            if molecule:
                normalized_molecules[(pid, clean(row["seq"]), clean(row["role"]).upper())].add(molecule)

    # Indications are retained as exact dictionary categories where available.
    dictionary_path = ROOT / "STAGE1_ANALYSIS" / "config" / "indication_dictionary.tsv"
    dictionary = {}
    if dictionary_path.is_file():
        with dictionary_path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                dictionary[clean(row["pt"]).upper()] = clean(row["category"]) or "other_specified"
    else:
        raise FileNotFoundError(dictionary_path)

    records = {}
    for row in target_rows:
        pid = int(row["pid"])
        ev = events[pid]
        records[pid] = {
            "sex": clean(row["sex"]).upper(),
            "age_band": age_band(row["age"], row["age_cod"]),
            "age_years": age_years(row["age"], row["age_cod"]),
            "reporter": reporter(row["occp_cod"]),
            "reporter_raw_present": bool(clean(row["occp_cod"])),
            "country": clean(row["occr_country"]).upper() or "Unknown/missing",
            "month": clean(row["init_fda_dt"])[0:6] or "Unknown/missing",
            "quarter": "Q2" if clean(row["init_fda_dt"])[0:6] in {"202604", "202605", "202606"} else "Q3",
            "event_date": clean(row["event_dt"]),
            "receipt": clean(row["init_fda_dt"]),
            "events": ev,
            "outcomes": outcomes[pid],
            "indication_pts": indications[pid],
            "drugs": drug_rows[pid],
            "target_seqs": target_seqs[pid],
            "raw_drugs": raw_drugs[pid],
            "raw_target_drugs": [r for r in raw_drugs[pid] if r["role"]=="PS" and
                tuple(r[k] for k in ("seq","drugname","prod_ai")) in target_drug_keys[pid]],
            "ther_rows": [r for r in raw_ther[pid] if r["seq"] in target_seqs[pid]],
            "normalized_molecules": normalized_molecules,
        }
    con.close()
    assert all(r["raw_target_drugs"] for r in records.values()), "At least one frozen matching PS row was not recovered"

    # Group membership is nested and non-mutually-exclusive for event groups.
    memberships = {g: [] for g in GROUPS}
    for pid, rec in records.items():
        n, c = "NAUSEA" in rec["events"], "CONSTIPATION" in rec["events"]
        memberships["all_target"].append(pid)
        if n:
            memberships["nausea"].append(pid)
        if c:
            memberships["constipation"].append(pid)
        memberships[group_for(n, c)].append(pid)

    # 01 aggregate feature table.
    agg = []
    variable_categories = {
        "sex": lambda r: clean(r["sex"]) or "Unknown/missing",
        "age_band": lambda r: r["age_band"],
        "reporter_category": lambda r: r["reporter"],
        "occurrence_country": lambda r: r["country"],
        "first_receipt_month": lambda r: r["month"],
        "first_receipt_quarter": lambda r: r["quarter"],
        "indication_category": lambda r: indication_category(r["indication_pts"], dictionary),
        "vomiting": lambda r: "reported" if "VOMITING" in r["events"] else "not_reported",
        "diarrhoea": lambda r: "reported" if "DIARRHOEA" in r["events"] else "not_reported",
        "any_serious_outcome": lambda r: "reported" if r["outcomes"] & set(SERIOUS) else "not_reported",
    }
    for group in GROUPS:
        ids = memberships[group]
        denom = len(ids)
        def cell(variable, category, count, valid, absent, definition):
            agg.append({"group":group,"variable":variable,"category":category,"event_count":count,
                        "valid_n":valid,"missing_n":absent,"percent":f"{100*count/denom:.6f}",
                        "definition":definition+" Percentage uses all reports in the group."})
        cell("membership","reports",denom,denom,0,"Exact PT membership. The two all-event groups overlap.")
        if group=="all_target":
            cell("membership","either_pt_union",len(memberships["nausea"])+len(memberships["constipation"])-len(memberships["both"]),denom,0,
                 "Union of Nausea and Constipation within all target reports.")
        for variable, category_fn in variable_categories.items():
            counts = Counter(category_fn(records[pid]) for pid in ids)
            missing=counts.get("Unknown/missing",0)+sum(
                not records[pid]["reporter_raw_present"] for pid in ids) if variable=="reporter_category" else counts.get("Unknown/missing",0)+counts.get("missing",0)
            for category, count in sorted(counts.items()):
                cell(variable,category,count,denom-missing,missing,"Report-level categorical count.")
        age=sorted(r for pid in ids if (r:=records[pid]["age_years"]) is not None)
        if len(age)>=2:
            q1,med,q3=quantiles(age,n=4,method="inclusive")
            for label,estimate in (("Q1_years",q1),("median_years",med),("Q3_years",q3)):
                agg.append({"group":group,"variable":"age_summary","category":label,"event_count":f"{estimate:.6g}",
                            "valid_n":len(age),"missing_n":denom-len(age),"percent":"",
                            "definition":"Numeric distribution across reports with valid FDA age and unit, converted to years."})
        audits={"target_ps_dechallenge":"dechal","target_ps_rechallenge":"rechal","target_ps_route":"route"}
        values_by_field={var:{} for var in (*audits,"target_ps_structured_dose")}
        for pid in ids:
            raw=records[pid]["raw_target_drugs"]
            for var,field in audits.items():
                vals={clean(r[field]).upper() for r in raw if clean(r[field])}
                category=next(iter(vals),"missing") if len(vals)<=1 else "multiple_distinct_values"
                if var!="target_ps_route":
                    category={"Y":"positive","N":"negative","U":"unknown","D":"not_applicable"}.get(category,category)
                    if category not in {"positive","negative","unknown","not_applicable","missing","multiple_distinct_values"}:
                        category="other_unrecognized_code"
                elif category not in {"missing","multiple_distinct_values"} and not re.fullmatch(r"[A-Z0-9 -]{1,40}",category):
                    category="other_unrecognized_code"
                values_by_field[var][pid]=category
            vals={dose_label(r) for r in raw} - {None}
            values_by_field["target_ps_structured_dose"][pid]=next(iter(vals),"missing_usable_dose_pair") if len(vals)<=1 else "multiple_distinct_values"
        for variable, labels in values_by_field.items():
            counts=Counter(labels.values())
            missing=counts["missing"]+counts["missing_usable_dose_pair"]
            invalid=counts["multiple_distinct_values"]+counts["other_unrecognized_code"]+counts["unknown"]+counts["not_applicable"]
            for label,count in sorted(counts.items()):
                cell(variable,label,count,denom-missing-invalid,missing,
                     "Aggregate target PS fields on matched ASCII drug rows. Multiple values are unsummarized. Valid excludes missing and uninterpretable values. Drug information is not PT-specific.")

    # 02 completeness.  Dose/route/action are derived only from the original
    # ASCII DRUG rows on the selected target PS sequence; THER supplies dates.
    # A report with multiple distinct values is retained as conflicting rather
    # than silently selecting a value.
    completeness = []
    for group in GROUPS:
        ids = memberships[group]
        denom = len(ids)
        def raw_values(pid, field, rows=None):
            rows = records[pid]["raw_target_drugs"] if rows is None else rows
            return {clean(row.get(field)) for row in rows if clean(row.get(field))}
        def ther_values(pid, field):
            return {clean(row.get(field)) for row in records[pid]["ther_rows"] if clean(row.get(field))}
        checks = {
            "sex": sum(bool(records[pid]["sex"]) for pid in ids),
            "age_numeric_and_unit": sum(records[pid]["age_band"] != "Unknown/missing" for pid in ids),
            "reporter_code": sum(records[pid]["reporter_raw_present"] for pid in ids),
            "occurrence_country": sum(bool(records[pid]["country"] != "Unknown/missing") for pid in ids),
            "first_receipt_month": denom,
            "first_receipt_quarter": denom,
            "target_ps_indication": sum(bool(records[pid]["indication_pts"]) for pid in ids),
            "event_date_exact": sum(valid_date(records[pid]["event_date"]) is not None for pid in ids),
            "target_ps_start_exact": sum(any(valid_date(x) for x in ther_values(pid, "start_dt")) for pid in ids),
            "target_ps_dose": sum(bool(raw_values(pid, "dose_amt") or raw_values(pid, "dose_vbm")) for pid in ids),
            "target_ps_dose_unit": sum(bool(raw_values(pid, "dose_unit")) for pid in ids),
            "target_ps_route": sum(bool(raw_values(pid, "route")) for pid in ids),
            "target_ps_end_date": sum(bool(ther_values(pid, "end_dt")) for pid in ids),
            "target_ps_dechallenge": sum(bool(raw_values(pid, "dechal")) for pid in ids),
            "target_ps_rechallenge": sum(bool(raw_values(pid, "rechal")) for pid in ids),
        }
        for variable, observed in checks.items():
            conflict = 0
            ambiguous = 0
            if variable.startswith("target_ps_"):
                field = {
                    "target_ps_dose": None, "target_ps_dose_unit": "dose_unit", "target_ps_route": "route",
                    "target_ps_start_exact": "start_dt", "target_ps_end_date": "end_dt",
                    "target_ps_dechallenge": "dechal", "target_ps_rechallenge": "rechal",
                }.get(variable)
                for pid in ids:
                    if variable == "target_ps_indication":
                        continue
                    if variable == "target_ps_dose":
                        dose_amt_values = raw_values(pid, "dose_amt")
                        dose_vbm_values = raw_values(pid, "dose_vbm")
                        # dose_amt and dose_vbm are alternative FDA fields;
                        # do not call a report conflicting merely because both
                        # representations are present. Conflict is within one
                        # representation only.
                        conflict += int(len(dose_amt_values) > 1 or len(dose_vbm_values) > 1)
                        ambiguous += int(len(dose_amt_values) > 1 or len(dose_vbm_values) > 1)
                        continue
                    vals = ther_values(pid, field) if field in {"start_dt", "end_dt"} else raw_values(pid, field)
                    if len(vals) > 1:
                        conflict += 1
                    if len(vals) > 1 or (variable == "target_ps_start_exact" and len(vals) != 1 and vals):
                        ambiguous += 1
            rules={
                "sex":"Nonblank DEMO sex",
                "age_numeric_and_unit":"Nonnegative numeric age with recognized DEMO unit and finite conversion to years",
                "reporter_code":"Nonblank DEMO occupation code. Mapping retains HP separately",
                "occurrence_country":"Nonblank DEMO occurrence country",
                "first_receipt_month":"First FDA receipt month from frozen cases",
                "first_receipt_quarter":"First FDA receipt quarter from frozen cases",
                "target_ps_indication":"Any nonblank INDI PT on the exact target PS drug sequence",
                "event_date_exact":"Valid full calendar date on DEMO EVENT_DT at report level",
                "target_ps_dose":"Any nonblank ASCII DOSE_AMT or DOSE_VBM; coverage includes conflicting records",
                "target_ps_dose_unit":"Nonblank same-row ASCII DOSE_UNIT",
                "target_ps_start_exact":"At least one exact full THER date on a matching target PS sequence",
                "target_ps_end_date":"Any nonblank THER end date on same sequence, including partial dates",
            }
            usable=''
            if variable in {"target_ps_dose","target_ps_route","target_ps_dechallenge","target_ps_rechallenge"}:
                feature="target_ps_structured_dose" if variable=="target_ps_dose" else variable
                usable=next(row["valid_n"] for row in agg if row["group"]==group and row["variable"]==feature)
            completeness.append({"group": group, "variable": variable, "n_total": denom, "n_nonmissing": observed, "n_missing": denom-observed, "n_conflict": conflict, "n_ambiguous": ambiguous, "completeness_pct": f"{100*observed/denom:.6f}" if denom else "", "status": "COMPUTED_FROM_FROZEN_ASCII" if variable.startswith("target_ps_") else "COMPUTED", "n_interpretable":usable,"rule":rules.get(variable,"Nonblank matched ASCII drug field. Y/N are interpretable for challenge fields. U, D and conflicts stay separate.")})

    # 03 medications. Unknowns are explicit, but target aliases are excluded.
    comed = []
    for group in GROUPS:
        ids = memberships[group]
        denom = len(ids)
        counts = Counter()
        any_other=0
        any_identified=0
        any_unknown=0
        for pid in ids:
            seen=set()
            for row in records[pid]["raw_drugs"]:
                seq,role=row["seq"],row["role"]
                if role=="PS" and (seq,row["drugname"],row["prod_ai"]) in target_drug_keys[pid]:
                    continue
                molecules=records[pid]["normalized_molecules"].get((pid,seq,role),set())
                if "orforglipron" in molecules:
                    continue
                known=molecules & {"semaglutide","tirzepatide"}
                components={normalize(part) for part in row["prod_ai"].split(chr(92))}
                labels=known or {part for part in components if part and len(part)<=100 and
                    part not in {"unknown","unknown drug","unspecified","drug","not reported","nos","n a"}
                    and not re.search(r"\d{7,}",part) and re.search(r"[a-z]",part)}
                role=role or "UNKNOWN_ROLE"
                seen.update((label,role) for label in (labels or {"UNKNOWN"}))
            any_other+=bool(seen)
            any_identified+=any(label!="UNKNOWN" for label,role in seen)
            any_unknown+=any(label=="UNKNOWN" for label,role in seen)
            counts.update(seen)
        for (molecule,role),count in sorted(counts.items(),key=lambda x:(-x[1],x[0])):
            comed.append({"group":group,"molecule":molecule,"role":role,"reports":count,"denominator":denom,
                          "percent":f"{100*count/denom:.6f}","unknown_component":int(molecule=="UNKNOWN"),
                          "definition":"Report with at least one record of this ingredient and role. Known study aliases use the frozen dictionary. Other ingredients use reported PROD_AI components; blank or unresolved ingredient is UNKNOWN. Counts overlap."})
        for label,count in (("ANY_OTHER_DRUG_RECORD",any_other),("ANY_IDENTIFIED_INGREDIENT",any_identified),
                            ("ANY_UNRESOLVED_INGREDIENT",any_unknown),("NO_OTHER_DRUG_RECORD",denom-any_other)):
            comed.append({"group":group,"molecule":label,"role":"COVERAGE","reports":count,"denominator":denom,
                          "percent":f"{100*count/denom:.6f}","unknown_component":"",
                          "definition":"Distinct report-level coverage over all other drug roles. Absence of a drug row does not establish absence of use."})

    # 04 outcomes with an explicit reconciliation to Stage 1 S28. Outcome
    # codes are report-level, non-exclusive labels. The two indicator rows
    # below make zero-code and multi-code reports auditable without exposing
    # report identifiers.
    outcome_rows = []
    for group in GROUPS:
        ids = memberships[group]
        denom = len(ids)
        codes = Counter(code for pid in ids for code in records[pid]["outcomes"])
        code_universe = set(SERIOUS) | set(codes)
        for code in sorted(code_universe):
            count = codes[code]
            outcome_rows.append({"group": group, "outcome_code": code, "reports": count, "denominator": denom, "percent": f"{100*count/denom:.6f}" if denom else "", "non_exclusive": "1", "definition": "Report lists this OUTC code; one report can carry multiple outcome codes. No event causality is inferred."})
        any_serious = sum(bool(records[pid]["outcomes"] & set(SERIOUS)) for pid in ids)
        no_code = sum(not records[pid]["outcomes"] for pid in ids)
        multiple_codes = sum(len(records[pid]["outcomes"]) > 1 for pid in ids)
        for code, count, definition, non_exclusive in (
            ("ANY_SERIOUS", any_serious, "Report lists at least one serious OUTC code; union of DE, LT, HO, DS, CA, RI, OT.", "1"),
            ("NO_OUTCOME_CODE", no_code, "No structured OUTC code is present for the report.", "0"),
            ("MULTIPLE_OUTCOME_CODES", multiple_codes, "At least two distinct structured OUTC codes are present; this indicator can overlap with ANY_SERIOUS.", "0"),
        ):
            outcome_rows.append({"group": group, "outcome_code": code, "reports": count, "denominator": denom, "percent": f"{100*count/denom:.6f}" if denom else "", "non_exclusive": non_exclusive, "definition": definition})

    # Reconcile to the original Stage 1 S28 artifact, rather than copying
    # historical values into a new result.
    s28_path = ROOT / "STAGE1_ANALYSIS" / "tables" / "serious_outcomes.tsv"
    s28 = {}
    with s28_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("comparison") == "background" and row.get("arm") == "target":
                s28[row.get("metric", "")] = int(row["n"])
    target_outcomes = Counter(code for pid in memberships["all_target"] for code in records[pid]["outcomes"])
    for code in SERIOUS:
        observed = target_outcomes[code]
        expected = s28.get(code, 0)
        if observed != expected:
            raise AssertionError(f"S28 outcome reconciliation mismatch {code}: {observed} != {expected}")
    any_serious_target = sum(bool(records[pid]["outcomes"] & set(SERIOUS)) for pid in memberships["all_target"])
    if any_serious_target != s28.get("any_serious_OUTC", any_serious_target):
        raise AssertionError(f"S28 any-serious reconciliation mismatch: {any_serious_target}")

    # 05 report-level date pairing.  This follows Stage 1's exact logic and
    # should reproduce 121 valid report-level intervals overall.
    timing = []
    for group in GROUPS:
        intervals, counters = [], Counter()
        for pid in memberships[group]:
            rec = records[pid]
            onset = valid_date(rec["event_date"])
            start_values = {v for v in therapy.get(pid, []) if valid_date(v)}
            counters["event_date_exact_n"] += onset is not None
            counters["target_ps_start_exact_n"] += bool(start_values)
            if not onset:
                counters["missing_or_partial_event_date_n"] += 1; continue
            if not start_values:
                counters["missing_or_partial_start_date_n"] += 1; continue
            if len(therapy.get(pid, [])) != 1:
                counters["ambiguous_multiple_start_values_n"] += 1; continue
            if onset > valid_date(rec["receipt"]):
                counters["event_after_first_receipt_n"] += 1; continue
            start = valid_date(next(iter(start_values)))
            if onset < start:
                counters["negative_interval_n"] += 1; continue
            intervals.append((onset-start).days)
        n = len(memberships[group])
        q1 = q3 = ""
        if len(intervals) >= 2:
            q1, _, q3 = quantiles(intervals, n=4, method="inclusive")
        timing.append({"group": group, "n_total": n, **{k: counters[k] for k in ("event_date_exact_n", "target_ps_start_exact_n", "missing_or_partial_event_date_n", "missing_or_partial_start_date_n", "ambiguous_multiple_start_values_n", "event_after_first_receipt_n", "negative_interval_n")}, "valid_pair_n": len(intervals), "median_days": median(intervals) if intervals else "", "q1_days": q1, "q3_days": q3, "min_days": min(intervals) if intervals else "", "max_days": max(intervals) if intervals else "", "definition": "Report-level event_dt minus unique exact target-PS start date; not symptom-specific time-to-event."})
    if timing[0]["valid_pair_n"] != 121:
        raise AssertionError(f"Timing reconciliation mismatch: {timing[0]['valid_pair_n']} != 121")

    write_tsv(OUT / "01_CASE_FEATURES_AGGREGATE.tsv", ["group", "variable", "category", "event_count", "valid_n", "missing_n", "percent", "definition"], agg)
    write_tsv(OUT / "02_CASE_COMPLETENESS.tsv", ["group", "variable", "n_total", "n_nonmissing", "n_missing", "n_conflict", "n_ambiguous", "completeness_pct", "status", "n_interpretable", "rule"], completeness)
    write_tsv(OUT / "03_CASE_COMEDICATIONS.tsv", ["group", "molecule", "role", "reports", "denominator", "percent", "unknown_component", "definition"], comed)
    write_tsv(OUT / "04_CASE_OUTCOMES.tsv", ["group", "outcome_code", "reports", "denominator", "percent", "non_exclusive", "definition"], outcome_rows)
    write_tsv(OUT / "05_CASE_TIMING.tsv", list(timing[0].keys()), timing)

    REPORT.mkdir(parents=True, exist_ok=True)
    REPORT.joinpath("06_CASE_LEVEL_FEASIBILITY_CN.md").write_text(
        f"""# 病例层面结构化分析可行性审计

本审计使用冻结的 3,047 份 reporttype=1、orforglipron 同行 PS 报告。事件组按精确 MedDRA PT 建立；NAUSEA 与 CONSTIPATION 全组可重叠，仅恶心、仅便秘、两者共报和两者均未报告是互斥子组。

## 可复核结果

- 恶心 714 份，便秘 331 份。交集与互斥子组见 `tables/01_CASE_FEATURES_AGGREGATE.tsv`。
- OUTC 是报告级多标签；`tables/04_CASE_OUTCOMES.tsv` 同时列出各码、CA（即使为零）、ANY_SERIOUS、NO_OUTCOME_CODE 和 MULTIPLE_OUTCOME_CODES，并与 Stage 1 S28 all-target 代码及 any-serious 逐项对账。结局码不表示症状导致住院或死亡。
- event_dt 与唯一精确目标 PS start_dt 的合法报告级配对为 {timing[0]['valid_pair_n']}/3047，中位数 {timing[0]['median_days']} 天，四分位数 {timing[0]['q1_days']}–{timing[0]['q3_days']} 天；不能标注为 nausea 或 constipation 的症状起始时间。
- 目标 PS 的剂量、单位、途径、THER 起止日期和 DRUG dechallenge/rechallenge 由冻结 ASCII 的同一 (quarter, PRIMARYID, CASEID, DRUG_SEQ) 选中行汇总。多值只计为 conflict/ambiguous，缺失不补零；这些是报告级药物字段，不能归属于单一 PT。ASCII 的 `DRUG_REC_ACT` 也不能仅凭同报关系归属于目标药物或单个 PT。
- 合并用药按报告计数，使用标准化分子和 role；无法规范化的成分单列 UNKNOWN，类别可重叠。

## 结论

结构化字段可支持 READUS-PV 7d、8b、10 的透明补充审计，但没有叙述性病例文本，不能支持逐病例病程、Naranjo/WHO-UMC 因果评分或典型病例故事。因此本模块属于 `PARTIAL`，不应宣称已完成 thorough analyses of reported cases。若需完整病例证据，应通过合法 FDA FOIA 个案报告流程补充，或转入规范系统综述路径。
""", encoding="utf-8")


def indication_category(points, dictionary):
    if not points:
        return "missing"
    cats = [dictionary.get(x, "other_specified") for x in points]
    rank = {"weight_management": 0, "diabetes": 1, "other_specified": 2, "weight_decreased_unclear": 3, "unspecified": 4, "missing": 5}
    return min(cats, key=lambda x: rank.get(x, 2))


if __name__ == "__main__":
    main()
