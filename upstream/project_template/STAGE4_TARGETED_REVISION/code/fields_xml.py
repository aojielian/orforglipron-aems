#!/usr/bin/env python3
"""Audit primary-source qualifications and recover uniquely linked drug-node fields."""
import importlib
import json
import sqlite3
import sys
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

from lxml import etree

ROOT = Path(__file__).resolve().parents[2]
STAGE = ROOT / "STAGE4_TARGETED_REVISION"
OUT = STAGE / "fields"
LOCAL = STAGE / "local_only"
S1 = ROOT / "STAGE1_ANALYSIS"
sys.path.insert(0, str(S1 / "scripts"))
from common import DB, QUARTERS, archive, read_tsv, write_tsv

MATCHER = importlib.import_module("01_parse_and_clean").DrugMatcher()
MOLECULES = ("orforglipron", "semaglutide", "tirzepatide")
ANCHORS = {"CN": "5", "MD": "1", "PH": "2", "OT": "3", "LW": "4"}
ROUTE_FIELDS = ("drugadministrationroute", "drugdosageform", "drugstructuredosagenumb",
                "drugstructuredosageunit", "drugdosagetext", "drugseparatedosagenumb",
                "drugintervaldosageunitnumb", "drugintervaldosagedefinition")
MISSING = "(missing)"


def frozen_groups():
    """Build the same drug-row PS, any-role exclusion and own-sequence WM sets."""
    with sqlite3.connect(DB.as_uri() + "?mode=ro&immutable=1", uri=True) as con:
        roles = defaultdict(lambda: defaultdict(set))
        wm = defaultdict(set)
        for pid, molecule, role, has_wm in con.execute("""
            SELECT d.pid,d.molecule,d.role,
                EXISTS(SELECT 1 FROM indi i WHERE i.pid=d.pid AND i.seq=d.seq
                       AND i.pt IN ('OBESITY','OVERWEIGHT','WEIGHT CONTROL','WEIGHT MANAGEMENT','MORBID OBESITY'))
            FROM drug d JOIN source s ON s.pid=d.pid
            WHERE s.reporttype='1' AND d.molecule IN ('orforglipron','semaglutide','tirzepatide')
        """):
            roles[pid][molecule].add(role)
            if role == "PS" and has_wm:
                wm[pid].add(molecule)
        groups = defaultdict(set)
        for pid, drugs in roles.items():
            if "PS" in drugs["orforglipron"]:
                groups[pid].add("target_ps_spontaneous")
            for comparator in MOLECULES[1:]:
                for arm, own, other in (("target", "orforglipron", comparator),
                                         ("comparator", comparator, "orforglipron")):
                    if "PS" in drugs[own] and not drugs[other]:
                        groups[pid].add(f"pairwise_all_{comparator}_{arm}")
                        if own in wm[pid]:
                            groups[pid].add(f"pairwise_wm_{comparator}_{arm}")
        cases = {}
        for row in con.execute("""
            SELECT c.pid,c.quarter,c.caseid,c.version,c.init_fda_dt,c.fda_dt,
                   c.occp_cod,s.status,s.reporttype,
                   EXISTS(SELECT 1 FROM rpsr r WHERE r.pid=c.pid AND r.code='HP')
            FROM cases c JOIN source s USING(pid)
        """):
            pid, quarter, caseid, version, init_date, latest_date, occp, status, source, rpsr_hp = row
            if occp.strip().upper() == "HP":
                groups[pid].add("all_selected_Occp_HP")
                if source == "1":
                    groups[pid].add("all_selected_spontaneous_Occp_HP")
            if pid in groups:
                cases[(quarter, caseid, version)] = (pid, init_date, latest_date, occp, status, source, rpsr_hp)
    assert len([g for g in groups.values() if "target_ps_spontaneous" in g]) == 3047
    for group, expected in {
        "pairwise_all_semaglutide_target": 3046, "pairwise_all_semaglutide_comparator": 23257,
        "pairwise_all_tirzepatide_target": 3041, "pairwise_all_tirzepatide_comparator": 36798,
        "pairwise_wm_semaglutide_target": 2322, "pairwise_wm_semaglutide_comparator": 7680,
        "pairwise_wm_tirzepatide_target": 2320, "pairwise_wm_tirzepatide_comparator": 19458,
    }.items():
        assert len([g for g in groups.values() if group in g]) == expected, group
    return cases, groups, roles


def leaf(node, tag):
    return (node.findtext(tag) or "").strip()


def node_values(node):
    return {tag: sorted({(x.text or "").strip() for x in node.findall(tag)})
            for tag in ROUTE_FIELDS}


def molecule_node(node, molecule, has_ss):
    """Reuse the Stage 3 XML suspect matching rule. ASCII PS/SS comes from same drug rows."""
    matched = []
    for drug in node.findall("./patient/drug"):
        if leaf(drug, "drugcharacterization") != "1":
            continue
        identities, _, _ = MATCHER.identify(leaf(drug, "medicinalproduct"),
                                             leaf(drug, "activesubstance/activesubstancename"))
        if any(mol == molecule for mol, _, _ in identities):
            matched.append(drug)
    reason = []
    if len(matched) != 1:
        reason.append("no_matched_suspect_node" if not matched else "multiple_matched_suspect_nodes")
    if has_ss:
        reason.append("ascii_same_molecule_ss")
    if reason:
        return len(matched), ";".join(reason), {}
    return 1, "unique_suspect_no_ascii_ss", node_values(matched[0])


def scan_xml(cases, groups, roles):
    by_pid = defaultdict(list)
    counts = []
    for q in QUARTERS:
        quarter = f"2026Q{q}"
        with ZipFile(archive("xml", q)) as z:
            for member in sorted(n for n in z.namelist() if n.lower().endswith(".xml")):
                audit = Counter()
                with z.open(member) as stream:
                    parser = etree.iterparse(stream, events=("end",), tag="{*}safetyreport",
                                              load_dtd=False, no_network=True,
                                              resolve_entities=False, recover=False)
                    for _, node in parser:
                        audit["all"] += 1
                        cid, version = leaf(node, "safetyreportid"), leaf(node, "safetyreportversion")
                        if cid.isascii() and cid.isdecimal() and version.isascii() and version.isdecimal():
                            case = cases.get((quarter, int(cid), int(version)))
                            if case is not None:
                                audit["key_match"] += 1
                                pid, init_date, latest_date, _, status, source, _ = case
                                same_dates = leaf(node, "receivedate") == init_date and leaf(node, "receiptdate") == latest_date
                                same_source = (leaf(node, "reporttype") or None) == source
                                if status == "linked_exact" and same_dates and same_source:
                                    audit["dates_and_source_match"] += 1
                                    quals = tuple(sorted({leaf(n, "qualification") or MISSING
                                                          for n in node.findall("primarysource")})) or (MISSING,)
                                    matched_drug = None
                                    if "target_ps_spontaneous" in groups[pid]:
                                        matched_drug = molecule_node(node, "orforglipron",
                                                                     "SS" in roles[pid]["orforglipron"])
                                        audit["target"] += 1
                                    elif "pairwise_all_semaglutide_comparator" in groups[pid]:
                                        matched_drug = molecule_node(node, "semaglutide",
                                                                     "SS" in roles[pid]["semaglutide"])
                                        audit["sema_pair_arm"] += 1
                                    by_pid[pid].append((quals, matched_drug))
                        node.clear()
                        par = node.getparent()
                        while node.getprevious() is not None:
                            del par[0]
                    assert etree.QName(parser.root).localname == "ichicsr"
                counts.append((quarter, member, *(audit[k] for k in (
                    "all", "key_match", "dates_and_source_match", "target", "sema_pair_arm"))))
                print(member, dict(audit), flush=True)
    write_tsv(OUT / "XML_FIELD_MEMBER_JOIN_QA.tsv",
              ("archive_quarter", "member", "xml_safetyreports", "audit_exact_key_nodes",
               "audit_key_date_source_agree_nodes", "target_exact_nodes", "sema_comparator_exact_nodes"),
              counts)
    return by_pid


def classify_quals(quals):
    values = set(quals)
    if values == {MISSING}:
        return "missing"
    if values <= {"1", "2", "3"}:
        return "healthcare_professional"
    if values == {"4"}:
        return "lawyer"
    if values == {"5"}:
        return "consumer_or_non_health_professional"
    return "mixed_invalid_or_partial"


def summarize(cases, groups, by_pid):
    cross = Counter()
    occp_n = Counter()
    route_link = defaultdict(dict)
    for (quarter, _, _), (pid, _, _, occp, status, _, rpsr_hp) in cases.items():
        occp = occp.strip().upper() or MISSING
        nodes = by_pid.get(pid, ())
        if len(nodes) == 1:
            xml_status = "exact_single_safetyreport"
            quals, drug_fields = nodes[0]
        else:
            xml_status = f"{status}/" + ("multiple_candidate_xml_reports" if nodes else "none_qualified")
            quals, drug_fields = (), None
        for g in groups[pid]:
            for snapshot in (quarter, "All"):
                key = (g, snapshot, occp)
                cross[(*key, xml_status, "/".join(quals), classify_quals(quals) if quals else "unavailable",
                       "yes" if rpsr_hp else "no")] += 1
                occp_n[key] += 1
        if "target_ps_spontaneous" in groups[pid] or "pairwise_all_semaglutide_comparator" in groups[pid]:
            route_link[str(pid)] = {
                "xml_status": xml_status, "drug_node_count": drug_fields[0] if drug_fields else 0,
                "drug_link_status": drug_fields[1] if drug_fields else "xml_report_unavailable_or_ambiguous",
                "fields": drug_fields[2] if drug_fields else {},
            }
    write_tsv(OUT / "HP_XML_QUALIFICATION_CROSSTAB.tsv",
              ("population", "archive_quarter", "ascii_demographic_occp_cod", "xml_report_linkage",
               "xml_primarysource_qualifications", "xml_qualification_class", "ascii_rpsr_has_hp",
               "reports", "selected_occupation_denominator"),
              ((*k, v, occp_n[k[:3]]) for k, v in sorted(cross.items())))
    hp = Counter()
    for k, v in cross.items():
        group, snapshot, occupation, link_status, values, new_class, _ = k
        if occupation != "HP":
            continue
        hp[(group, snapshot, "selected")] += v
        if link_status == "exact_single_safetyreport":
            hp[(group, snapshot, "exact_single_xml")] += v
        hp[(group, snapshot, f"XML_{new_class}")] += v
        hp[(group, snapshot, f"XML_raw_{values or '(unavailable)'}")] += v
    write_tsv(OUT / "HP_XML_COVERAGE.tsv", ("population", "archive_quarter", "coverage_metric", "reports",
                                           "selected_hp_denominator"),
              ((*k, v, hp[k[:2] + ("selected",)]) for k, v in sorted(hp.items())))
    expected_route = 3047 + 23257
    assert len(route_link) == expected_route
    assert sum(v["xml_status"] == "exact_single_safetyreport" for v in route_link.values()) == expected_route
    file = LOCAL / "fields_xml_selected_for_route.json"
    file.write_text(json.dumps(route_link, ensure_ascii=False, separators=(",", ":")), encoding="utf-8")
    target_counts = Counter(v["drug_link_status"] for p, v in route_link.items()
                            if "target_ps_spontaneous" in groups[int(p)])
    assert target_counts["unique_suspect_no_ascii_ss"] == 2334
    print("Target drug linkage", dict(target_counts), flush=True)
    for key in ("target_ps_spontaneous", "all_selected_Occp_HP", "all_selected_spontaneous_Occp_HP"):
        print("HP qualification", key, {k[2]: v for k, v in hp.items() if k[:2] == (key, "All")}, flush=True)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    LOCAL.mkdir(exist_ok=True)
    cases, groups, roles = frozen_groups()
    summarize(cases, groups, scan_xml(cases, groups, roles))
