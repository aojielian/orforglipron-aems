#!/usr/bin/env python3
"""Re-read quarterly drug rows for route/dose and run the explicit-salt audit."""
import json
import re
import sqlite3
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from zipfile import ZipFile

from fields_xml import (DB, LOCAL, MISSING, OUT, QUARTERS, ROOT, archive, frozen_groups, write_tsv)

import importlib
import sys

NORMALIZE = importlib.import_module("01_parse_and_clean").normalize
sys.path.insert(0, str(ROOT / "STAGE3_CASE_BAYES/scripts"))
CASE_FEATURES = importlib.import_module("01_case_features")

LABEL_AMOUNTS = ("0.8 MG", "2.5 MG", "5.5 MG", "9 MG", "14.5 MG", "17.2 MG")
EXPLICIT_SALT = re.compile(r"\b(?:SEMAGLUTIDE (SODIUM|ACETATE)|(SODIUM|ACETATE) SEMAGLUTIDE)\b")
EXPECTED_ROUTE = {"Oral": 15, "Topical": 961, MISSING: 2071}
XML_ROUTE = {"002": "BUCCAL", "003": "CUTANEOUS", "030": "INTRAMUSCULAR", "040": "INTRAVENOUS BOLUS",
             "041": "INTRAVENOUS DRIP", "042": "INTRAVENOUS", "048": "ORAL",
             "050": "OTHER", "051": "PARENTERAL", "058": "SUBCUTANEOUS", "059": "SUBDERMAL",
             "060": "SUBLINGUAL", "061": "TOPICAL", "062": "TRANSDERMAL", "064": "TRANSPLACENTAL", "065": "UNKNOWN"}
TABLET = re.compile(r"\b(?:TABLETS?|ORAL)\b")
INJECTION = re.compile(r"\b(?:INJECTIONS?|INJECTABLE|INJECTORS?|INJ|PREFILLED PEN|PREFILLED SYRINGE|SUBCUTANEOUS)\b")
NONORAL_TABLET = re.compile(r"\b(?:BUCCAL|SUBLINGUAL|VAGINAL)\b")
SEMA_ROUTE_OTHER_MISSING = {"", "UNKNOWN", "UNSPECIFIED", "NOT REPORTED", "OTHER", "NOT SPECIFIED",
                            "NOT APPLICABLE", "N A", "PARENTERAL"}
DRUG_ID_FIELDS = ("drug_seq", "role_cod", "drugname", "prod_ai")
ASCII_DOSING_FIELDS = ("route", "dose_amt", "dose_unit", "dose_vbm", "dose_form", "dose_freq", "nda_num")
XML_DOSE_TAGS = ("drugstructuredosagenumb", "drugstructuredosageunit", "drugdosagetext", "drugdosageform",
                 "drugseparatedosagenumb", "drugintervaldosageunitnumb", "drugintervaldosagedefinition")
ALL_COMPARISON_GROUPS = ("target_ps_spontaneous", "pairwise_all_semaglutide_comparator")


def census_ascii_rows(kind, q, z, audit):
    """Read width and field order directly from the supplied UTF-8 ASCII member."""
    member = f"ASCII/{kind}26Q{q}.txt"
    with z.open(member) as stream:
        header = next(stream).decode("utf-8-sig").rstrip("\r\n").lower().split("$")
        assert len(header) == len(set(header)), member
        for line_number, raw in enumerate(stream, start=2):
            raw_line = raw.decode("utf-8").rstrip("\r\n")
            values = raw_line.split("$")
            if len(values) != len(header):
                raise ValueError(f"{member}: invalid width at member line {line_number}")
            yield line_number, dict(zip(header, values)), raw_line
        audit.append((f"2026Q{q}", member, len(header), line_number - 1, 0, "$".join(header)))


def raw_id(row):
    return int(row["primaryid"]), int(row["caseid"])


def ascii_drug_key(row):
    return tuple(row[k].strip().upper() if k == "role_cod" else row[k].strip()
                 for k in DRUG_ID_FIELDS)


def read_ascii(cases, groups, con):
    known_keys = {}
    selected_route = {}
    core_events = defaultdict(set)
    for (quarter, caseid, version), (pid, init_date, latest_date, occp, _, _, _) in cases.items():
        known_keys[(quarter, pid)] = (caseid, version, init_date, latest_date, occp)
        if groups[pid] & set(ALL_COMPARISON_GROUPS):
            selected_route[pid] = (quarter, caseid, version)
    for pid, pt in con.execute("SELECT pid,pt FROM reac WHERE pt IN ('NAUSEA','CONSTIPATION')"):
        if pid in selected_route:
            core_events[pid].add(pt)
    expected = defaultdict(Counter)
    for pid, seq, role, name, active, molecule in con.execute("""
        SELECT pid,seq,role,drugname,prod_ai,molecule FROM drug
        WHERE molecule IN ('orforglipron','semaglutide') AND role='PS'
    """):
        if pid in selected_route and ((molecule == "orforglipron" and "target_ps_spontaneous" in groups[pid])
                                      or (molecule == "semaglutide" and
                                          "pairwise_all_semaglutide_comparator" in groups[pid])):
            expected[pid][seq, role, name, active] += 1
    assert set(expected) == set(selected_route)
    seen = defaultdict(Counter)
    raw = defaultdict(list)
    salts = []
    candidates = []
    demo = Counter()
    all_demo = Counter()
    demo_seen = set()
    audit = []
    for q in QUARTERS:
        quarter = f"2026Q{q}"
        with ZipFile(archive("ascii", q)) as z:
            for _, row, _ in census_ascii_rows("DEMO", q, z, audit):
                pid, caseid = raw_id(row)
                code = row["occp_cod"].strip().upper() or MISSING
                all_demo[quarter, code] += 1
                if (quarter, pid) not in known_keys:
                    continue
                identity = (caseid, int(row["caseversion"]), row["init_fda_dt"].strip(),
                            row["fda_dt"].strip(), row["occp_cod"].strip())
                assert identity == known_keys[quarter, pid], (quarter, "raw DEMO identity mismatch")
                assert pid not in demo_seen
                demo_seen.add(pid)
                demo[quarter, code] += 1
            for line_nr, row, raw_line in census_ascii_rows("DRUG", q, z, audit):
                pid, caseid = raw_id(row)
                if pid in selected_route and quarter == selected_route[pid][0]:
                    assert caseid == selected_route[pid][1], (quarter, "raw DRUG CASEID mismatch")
                    key = ascii_drug_key(row)
                    if key in expected[pid]:
                        seen[pid][key] += 1
                        raw[pid].append({**{k: row[k].strip() for k in ASCII_DOSING_FIELDS},
                                         "seq": key[0], "role": key[1], "drugname": key[2], "prod_ai": key[3],
                                         "member_line_number": line_nr, "original_ascii_route": row["route"],
                                         "source_line": raw_line if "target_ps_spontaneous" in groups[pid] else ""})
                # Check both molecular fields independently using the frozen NFKC token normalization.
                salt_fields = []
                for field in ("drugname", "prod_ai"):
                    tokens = NORMALIZE(row[field]).split()
                    if "SEMAGLUTIDE" in tokens and ({"SODIUM", "ACETATE"} & set(tokens)):
                        salt_fields.append((field, " ".join(tokens)))
                hits = [(field, EXPLICIT_SALT.search(value)) for field, value in salt_fields]
                named = [(field, (match[1] or match[2])) for field, match in hits if match]
                if salt_fields:
                    candidates.append((quarter, pid, caseid, bool(named)))
                if named:
                    seq, role, _, _ = ascii_drug_key(row)
                    salts.append((quarter, pid, caseid, seq, role, tuple(sorted(named))))
    assert set(demo_seen) == {pid for _, pid in known_keys}
    assert dict(seen) == dict(expected), "Expected joined PS drug-row multisets differ from strict source rescan"
    write_tsv(OUT / "ASCII_SOURCE_LAYOUT_QA.tsv",
              ("archive_quarter", "member", "n_header_fields", "n_data_lines", "malformed_width_rows", "header"),
              audit)
    write_tsv(OUT / "HP_ASCII_DEMO_IDENTITY_QA.tsv",
              ("archive_quarter", "occp_cod", "all_raw_archive_demo_rows", "exact_audit_population_demo_rows"),
              ((*k, n, demo[k]) for k, n in sorted(all_demo.items())))
    flags = Counter()
    for pid, rows in raw.items():
        study = "target_ps_spontaneous" if "target_ps_spontaneous" in groups[pid] else "semaglutide_pairwise_arm"
        n = len(rows)
        flags[(selected_route[pid][0], study, n)] += 1
        flags[("All", study, n)] += 1
    write_tsv(OUT / "ASCII_DRUG_MATCH_MULTIPLICITY.tsv",
              ("archive_quarter", "population", "n_frozen_ps_rows_matched_per_report", "reports"),
              ((*k, n) for k, n in sorted(flags.items())))
    return selected_route, core_events, raw, salts, candidates


def salt_audit(salts, candidates, con):
    """Document salt rows and whether their inclusion changes either pairwise arm."""
    same_role_salts = defaultdict(list)
    for row in salts:
        same_role_salts[row[:3]].append(row)
    selected_meta = {}
    for key in same_role_salts:
        quarter, pid, caseid = key
        selected_meta[key] = con.execute("""
            SELECT l.pid NOT NULL, NOT EXISTS(SELECT 1 FROM deleted x WHERE x.caseid=l.caseid),
                   c.pid NOT NULL, s.reporttype,
                   EXISTS(SELECT 1 FROM drug d WHERE d.pid=c.pid AND d.molecule='orforglipron'),
                   EXISTS(SELECT 1 FROM drug d WHERE d.pid=c.pid AND d.molecule='orforglipron' AND d.role='PS'),
                   EXISTS(SELECT 1 FROM drug d WHERE d.pid=c.pid AND d.molecule='semaglutide'),
                   EXISTS(SELECT 1 FROM drug d WHERE d.pid=c.pid AND d.molecule='semaglutide' AND d.role='PS'),
                   EXISTS(SELECT 1 FROM reac r WHERE r.pid=c.pid AND r.pt='NAUSEA'),
                   EXISTS(SELECT 1 FROM reac r WHERE r.pid=c.pid AND r.pt='CONSTIPATION')
            FROM (SELECT ? AS quarter,? AS pid,? AS caseid) k
            LEFT JOIN latest l USING(quarter,pid,caseid)
            LEFT JOIN cases c ON c.pid=k.pid AND c.quarter=k.quarter AND c.caseid=k.caseid
            LEFT JOIN source s ON s.pid=c.pid
        """, (quarter, pid, caseid)).fetchone()
    qualified = [key for key, m in selected_meta.items() if m[2] and m[3] == "1"]
    qualifies_from_ps = {key for key, group in same_role_salts.items() if any(r[4] == "PS" for r in group)}
    comp_added = [key for key in qualified if key in qualifies_from_ps and not selected_meta[key][4]
                  and not selected_meta[key][7]]
    target_removed = [key for key in qualified if selected_meta[key][5] and not selected_meta[key][6]]
    salt_ps_wm = {key for key in qualified if any(r[4] == "PS" and con.execute("""
            SELECT 1 FROM indi WHERE pid=? AND seq=? AND pt IN
              ('OBESITY','OVERWEIGHT','WEIGHT CONTROL','WEIGHT MANAGEMENT','MORBID OBESITY')
        """, (r[1], r[3])).fetchone() for r in same_role_salts[key])}
    comp_wm_added = [key for key in salt_ps_wm if not selected_meta[key][4] and not con.execute("""
        SELECT 1 FROM drug d JOIN indi i ON i.pid=d.pid AND i.seq=d.seq
        WHERE d.pid=? AND d.molecule='semaglutide' AND d.role='PS' AND i.pt IN
              ('OBESITY','OVERWEIGHT','WEIGHT CONTROL','WEIGHT MANAGEMENT','MORBID OBESITY')
    """, (key[1],)).fetchone()]
    target_wm_removed = [key for key in target_removed if con.execute("""
        SELECT 1 FROM drug d JOIN indi i ON i.pid=d.pid AND i.seq=d.seq
        WHERE d.pid=? AND d.molecule='orforglipron' AND d.role='PS' AND i.pt IN
              ('OBESITY','OVERWEIGHT','WEIGHT CONTROL','WEIGHT MANAGEMENT','MORBID OBESITY')
    """, (key[1],)).fetchone()]
    stages = {
        "raw_broad_sema_sodium_or_acetate_tokens": [r[:3] for r in candidates],
        "raw_explicit_salt": [r[:3] for r in salts],
        "raw_explicit_salt_ps": [r[:3] for r in salts if r[4] == "PS"],
        "latest_selected_before_delete_any_role": [key for key, m in selected_meta.items() if m[0]],
        "latest_after_delete_any_role": [key for key, m in selected_meta.items() if m[0] and m[1]],
        "window_eligible_any_role": [key for key, m in selected_meta.items() if m[2]],
        "window_eligible_ps": [key for key, m in selected_meta.items() if m[2] and key in qualifies_from_ps],
        "window_and_exact_spontaneous_any_role": qualified,
        "window_and_exact_spontaneous_ps": [key for key in qualified if key in qualifies_from_ps],
        "overall_comparator_added": comp_added,
        "overall_target_removed_any_role_overlap": target_removed,
        "overall_either_arm_changes": sorted(set(comp_added + target_removed)),
        "wm_comparator_added_own_ps_seq": comp_wm_added,
        "wm_target_removed_any_role_overlap": target_wm_removed,
        "wm_either_arm_changes": sorted(set(comp_wm_added + target_wm_removed)),
    }
    rows = []
    for stage, keys in stages.items():
        for q in ("2026Q2", "2026Q3", "All"):
            relevant = [k for k in keys if q == "All" or k[0] == q]
            unique = set(relevant)
            symptom_status = "exact_selected_report_pt" if stage not in {
                "raw_broad_sema_sodium_or_acetate_tokens", "raw_explicit_salt", "raw_explicit_salt_ps",
                "latest_selected_before_delete_any_role", "latest_after_delete_any_role",
            } else "no_candidates" if not unique else "pre_window_PT_not_used"
            nausea = sum(selected_meta[k][8] for k in unique) if symptom_status == "exact_selected_report_pt" else (0 if not unique else "")
            constipation = sum(selected_meta[k][9] for k in unique) if symptom_status == "exact_selected_report_pt" else (0 if not unique else "")
            rows.append((stage, q, len(relevant) if stage.startswith("raw_") else "",
                         len(unique), len({k[2] for k in unique}), nausea, constipation, symptom_status))
    write_tsv(OUT / "04_SEMAGLUTIDE_SALT_AUDIT.tsv",
              ("audit_stage", "archive_quarter", "raw_hit_rows", "distinct_snapshot_report_versions",
               "distinct_caseids", "n_nausea", "n_constipation", "pt_count_scope"),
              rows)
    if comp_added or target_removed or comp_wm_added or target_wm_removed:
        records = sorted({(r[1], r[3], r[4]) for key in qualified for r in same_role_salts[key]})
        write_tsv(LOCAL / "salt_selected_rows.tsv", ("pid", "seq", "role"), records)
    return {"broad_candidate_rows": len(candidates), "explicit_salt_rows": len(salts),
            "window_spontaneous_salt_ps_reports": sum(key in qualifies_from_ps for key in qualified),
            "overall_pairwise_target_removed": len(target_removed), "overall_pairwise_comparator_added": len(comp_added),
            "wm_pairwise_target_removed": len(target_wm_removed), "wm_pairwise_comparator_added": len(comp_wm_added)}


def nonblank(values):
    return {x for x in values if x}


def joined(values):
    return " | ".join(sorted(nonblank(values))) or MISSING


def xml_route(row):
    return nonblank(row["fields"].get("drugadministrationroute", ()))


def route_comparison(ascii_values, codes, xml_link):
    meanings = {XML_ROUTE.get(x, f"unmapped:{x}") for x in codes}
    if xml_link != "unique_suspect_no_ascii_ss":
        return "unresolved_xml_drug_node", meanings
    if len(ascii_values) > 1:
        return "unresolved_ascii_conflict", meanings
    if len(codes) > 1 or any(x.startswith("unmapped:") for x in meanings):
        return "unresolved_xml_code_or_values", meanings
    if not ascii_values and not codes:
        return "both_missing", meanings
    if not ascii_values:
        return "ascii_missing", meanings
    if not codes:
        return "xml_missing", meanings
    if {x.strip().upper() for x in ascii_values} == meanings:
        return "agree_nonmissing", meanings
    return "disagree_nonmissing", meanings


def select_target_groups(pts):
    nausea = "NAUSEA" in pts
    constipation = "CONSTIPATION" in pts
    subgroup = CASE_FEATURES.group_for(nausea, constipation)
    return tuple(g for flag, g in ((True, "all_target"), (nausea, "nausea"), (constipation, "constipation"),
                                   (True, subgroup)) if flag)


def summarize_target(cases, events, raw, groups, xml):
    comparison = Counter()
    group_n = Counter()
    route_totals = Counter()
    dose_labels = Counter()
    dose_checks = Counter()
    route_spots = defaultdict(list)
    sample_dose = defaultdict(list)
    snippets = {}
    route_denominators = defaultdict(Counter)
    for pid in sorted(raw):
        if "target_ps_spontaneous" not in groups[pid]:
            continue
        quarter, _, _ = cases[pid]
        rows = raw[pid]
        from_xml = xml[str(pid)]
        ascii_values = nonblank(r["original_ascii_route"] for r in rows)
        ascii_label = joined(ascii_values)
        codes = xml_route(from_xml)
        drug_link = from_xml["drug_link_status"]
        agreement, decoded = route_comparison(ascii_values, codes, drug_link)
        route_totals[ascii_label] += 1
        for population in groups[pid] & {"target_ps_spontaneous", "pairwise_all_semaglutide_target",
                                         "pairwise_wm_semaglutide_target"}:
            count = route_denominators[population]
            count["selected"] += 1
            count["ascii_oral"] += ascii_label == "Oral"
            count["ascii_oral_xml_048_agree"] += ascii_label == "Oral" and agreement == "agree_nonmissing"
            count["ascii_topical"] += ascii_label == "Topical"
            count["ascii_missing"] += ascii_label == MISSING
            count["xml_unique_suspect_no_ss"] += drug_link == "unique_suspect_no_ascii_ss"
        for q in (quarter, "All"):
            for group in select_target_groups(events[pid]):
                group_n[(q, group)] += 1
                comparison[(q, group, ascii_label, from_xml["xml_status"], drug_link,
                            from_xml["drug_node_count"], joined(codes), joined(decoded), agreement)] += 1
        if len(route_spots[quarter, ascii_label]) < 2:
            route_spots[quarter, ascii_label].append(pid)
            snippets.setdefault(pid, set()).add("route_spotcheck")

        labels = {CASE_FEATURES.dose_label(row) for row in rows} - {None}
        if not labels:
            dose_label = "missing_usable_amount_unit"
        elif len(labels) > 1:
            dose_label = "multiple_distinct_amount_unit"
        else:
            dose_label = next(iter(labels))
            check_status = "label_strength_spotcheck" if dose_label in LABEL_AMOUNTS else "outside_label_strength_all"
            if (check_status == "outside_label_strength_all" or len(sample_dose[dose_label]) < 2):
                sample_dose[dose_label].append(pid)
                snippets.setdefault(pid, set()).add(check_status)
                as_fields = [r for r in rows if CASE_FEATURES.dose_label(r) == dose_label]
                x_amount = joined(from_xml["fields"].get("drugstructuredosagenumb", ()))
                x_unit = joined(from_xml["fields"].get("drugstructuredosageunit", ()))
                if x_amount == MISSING or x_unit == MISSING:
                    corroboration = "xml_unavailable_lacks_amount_unit"
                else:
                    try:
                        as_amount, as_unit = dose_label.split(maxsplit=1)
                        same = x_unit == "003" and as_unit == "MG" and Decimal(as_amount) == Decimal(x_amount)
                    except InvalidOperation:
                        same = False
                    corroboration = "xml_structured_amount_unit_agrees" if same else "xml_structured_values_differ"
                for q in (quarter, "All"):
                    dose_checks[(q, dose_label, check_status, bool(nonblank(r["dose_vbm"] for r in as_fields)),
                                 bool(nonblank(r["dose_form"] for r in as_fields)),
                                 bool(nonblank(r["dose_freq"] for r in as_fields)), drug_link,
                                 x_amount, x_unit, corroboration)] += 1
        dose_labels[dose_label] += 1
    assert route_totals == Counter(EXPECTED_ROUTE), dict(route_totals)
    assert sum(n for k, n in dose_labels.items() if k not in
               {"missing_usable_amount_unit", "multiple_distinct_amount_unit"}) == 2210
    assert sum(dose_labels[a] for a in LABEL_AMOUNTS) == 2195
    assert sum(len(v) for label, v in sample_dose.items() if label not in LABEL_AMOUNTS) == 15
    assert sum(len(sample_dose[x]) for x in LABEL_AMOUNTS) == 12
    assert group_n["All", "all_target"] == 3047
    assert group_n["All", "nausea"] == 714 and group_n["All", "constipation"] == 331
    assert group_n["All", "both"] == 81
    write_tsv(OUT / "01_ROUTE_SOURCE_CONCORDANCE.tsv",
              ("archive_quarter", "group", "ascii_route_raw", "xml_report_linkage", "xml_drug_linkage",
               "xml_suspect_count", "xml_route_raw_code", "xml_route_decoded", "concordance",
               "reports", "group_denominator"),
              ((*k, n, group_n[k[:2]]) for k, n in sorted(comparison.items())))
    write_tsv(OUT / "02_DOSE_SOURCE_CHECK_SUMMARY.tsv",
              ("archive_quarter", "ascii_amount_and_unit", "sample_rule",
               "ascii_dose_vbm_present", "ascii_dose_form_present", "ascii_dose_freq_present",
               "xml_drug_linkage", "xml_amount_raw", "xml_unit_raw", "xml_vs_ascii_structured_dose",
               "reports_checked"),
              ((*k, n) for k, n in sorted(dose_checks.items())))
    write_tsv(OUT / "DOSE_REPORT_VALUES.tsv", ("ascii_amount_and_unit", "reports", "label_strength"),
              ((k, n, k in LABEL_AMOUNTS) for k, n in sorted(dose_labels.items())))
    write_tsv(OUT / "ROUTE_SPOTCHECK_COUNTS.tsv",
              ("archive_quarter", "ascii_report_route", "n_reviewed", "available_reports"),
              ((q, label, len(ids),
                sum(n for k, n in comparison.items() if k[:3] == (q, "all_target", label)))
               for (q, label), ids in sorted(route_spots.items())))
    metrics = ("selected", "ascii_oral", "ascii_oral_xml_048_agree", "ascii_topical", "ascii_missing",
               "xml_unique_suspect_no_ss")
    write_tsv(OUT / "TARGET_ROUTE_FEASIBILITY.tsv",
              ("population", *metrics),
              ((population, *(counts[metric] for metric in metrics))
               for population, counts in sorted(route_denominators.items())))
    write_tsv(LOCAL / "fields_target_source_snippets.tsv",
              ("audit_purposes", "archive_quarter", "caseid", "caseversion", "primaryid",
               "drug_seq", "raw_member_line_number", "original_ascii_drug_line", "xml_raw_drug_fields_on_unique_suspect"),
              ((",".join(sorted(purposes)), *cases[pid], pid, row["seq"], row["member_line_number"],
                row["source_line"], json.dumps({k: v for k, v in xml[str(pid)]["fields"].items()
                                                if k in (*XML_DOSE_TAGS, "drugadministrationroute")},
                                               ensure_ascii=False))
               for pid, purposes in sorted(snippets.items()) for row in raw[pid]))
    return dict(route_totals), dict(dose_labels)


def sema_route_code(text):
    norm = NORMALIZE(text)
    if norm in {"ORAL", "ORAL USE", "BY MOUTH", "PER OS"}:
        return "oral"
    if norm in {"SUBCUTANEOUS", "SUBCUTANEOUS USE", "SUBCUTANEOUS INJECTION", "SC", "SQ"}:
        return "injection"
    return "" if norm in SEMA_ROUTE_OTHER_MISSING else "other_route"


def sema_form(text):
    norm = NORMALIZE(text)
    if NONORAL_TABLET.search(norm):
        return {"other_route"}
    return {answer for pattern, answer in ((TABLET, "oral"), (INJECTION, "injection")) if pattern.search(norm)}


def sema_evidence(rows, from_xml):
    """Combine traceable same-row evidence; retain incompatible explicit routes as conflicts."""
    evidence = defaultdict(set)
    for row in rows:
        evidence["ascii_route"].add(sema_route_code(row["route"]))
        evidence["ascii_form"].update(sema_form(row["dose_form"]))
        evidence["ascii_explicit_product_form"].update(sema_form(row["drugname"]))
        if re.search(r"\bRYBELSUS\b", NORMALIZE(row["drugname"])):
            evidence["FDA_rybelsus_label"].add("oral")
        if row["nda_num"] in {"213051", "0213051"}:
            evidence["FDA_nda_213051_tablets"].add("oral")
        if row["nda_num"] in {"218316", "0218316"}:
            evidence["FDA_nda_218316_tablets"].add("oral")
        if row["nda_num"] in {"209637", "0209637", "215256", "0215256"}:
            evidence["FDA_nda_injection"].add("injection")
    if from_xml["drug_link_status"] == "unique_suspect_no_ascii_ss":
        evidence["xml_unique_suspect_route"].update(sema_route_code(XML_ROUTE.get(code, f"unmapped:{code}"))
                                                   for code in xml_route(from_xml))
        for value in from_xml["fields"].get("drugdosageform", ()):
            evidence["xml_unique_suspect_form"].update(sema_form(value))
    return {src: values - {""} for src, values in evidence.items() if values - {""}}


def summarize_sema(cases, raw, groups, xml):
    strata = Counter()
    category_totals = Counter()
    denoms = Counter()
    for pid, rows in raw.items():
        if "pairwise_all_semaglutide_comparator" not in groups[pid]:
            continue
        quarter, _, _ = cases[pid]
        x = xml[str(pid)]
        evidence = sema_evidence(rows, x)
        kinds = {item for indicators in evidence.values() for item in indicators}
        if kinds == {"oral"}:
            status = "confirmed_oral_from_fields"
        elif kinds == {"injection"}:
            status = "confirmed_injection_from_fields"
        elif len(kinds) > 1:
            status = "conflicting_route_form_evidence"
        else:
            status = "unspecified_or_other_unconfirmed"
        ent = " | ".join(f"{src}={','.join(sorted(v))}" for src, v in sorted(evidence.items())) or MISSING
        populations = ["pairwise_all_sema"]
        if "pairwise_wm_semaglutide_comparator" in groups[pid]:
            populations.append("pairwise_wm_sema")
        for population in populations:
            for q in (quarter, "All"):
                strata[(population, q, status, ent, x["drug_link_status"])] += 1
                category_totals[(population, q, status)] += 1
                denoms[(population, q)] += 1
    assert denoms["pairwise_all_sema", "All"] == 23257
    assert denoms["pairwise_wm_sema", "All"] == 7680
    write_tsv(OUT / "SEMAGLUTIDE_ROUTE_FEASIBILITY.tsv",
              ("population", "archive_quarter", "report_class", "reports", "denominator"),
              ((*k, n, denoms[k[:2]]) for k, n in sorted(category_totals.items())))
    write_tsv(OUT / "SEMAGLUTIDE_ROUTE_EVIDENCE_CROSSTAB.tsv",
              ("population", "archive_quarter", "report_class", "source_evidence_signature",
               "xml_drug_linkage", "reports", "denominator"),
              ((*k, n, denoms[k[:2]]) for k, n in sorted(strata.items())))
    return {f"{p}/{status}": n for (p, q, status), n in sorted(category_totals.items()) if q == "All"}


def main():
    input_cache = LOCAL / "fields_xml_selected_for_route.json"
    xml = json.loads(input_cache.read_text(encoding="utf-8"))
    frozen, groups, _ = frozen_groups()
    with sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True) as con:
        cases, events, raw, salts, candidates = read_ascii(frozen, groups, con)
        salt = salt_audit(salts, candidates, con)
    route, dose = summarize_target(cases, events, raw, groups, xml)
    sema = summarize_sema(cases, raw, groups, xml)
    result = {"target_route": route, "target_structured_dose": dose, "salt": salt, "sema_route": sema}
    (OUT / "FIELDS_NUMERIC_QA.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2), flush=True)


if __name__ == "__main__":
    main()
