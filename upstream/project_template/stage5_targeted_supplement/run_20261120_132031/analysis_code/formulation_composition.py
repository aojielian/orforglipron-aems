#!/usr/bin/env python3
"""Replay the Stage 4 semaglutide formulation classification on selected PS rows."""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib
import json
import re
import sqlite3
import sys
from collections import Counter, defaultdict
from contextlib import closing
from io import TextIOWrapper
from pathlib import Path
from zipfile import ZipFile

POPULATIONS = (("all", "all_indications"), ("wm", "explicit_weight_management"))
PAIRS = ("semaglutide", "tirzepatide")
MOLECULES = ("orforglipron", *PAIRS)
CLASS_FROM_STAGE4 = {
    "confirmed_oral_from_fields": "oral_evidence",
    "confirmed_injection_from_fields": "injectable_evidence",
    "unspecified_or_other_unconfirmed": "uncertain_or_other",
    "conflicting_route_form_evidence": "conflicting_evidence",
}
STAGE4_FROM_CLASS = {v: k for k, v in CLASS_FROM_STAGE4.items()}
CATEGORIES = tuple(STAGE4_FROM_CLASS)
XML_READY = "unique_suspect_no_ascii_ss"
R3_TABLE_S47 = "Tables/Supplementary_Table_S47_Source_field_verification.csv"
R3_TABLE_S27 = "Tables/Supplementary_Table_S27_Pairwise_indication_coverage.csv"
INDICATION_ORDER = ("weight_management", "diabetes", "other_specified",
                    "weight_decreased_unclear", "unspecified", "missing")
UNKNOWN_BRAND = ("missing_product_name", "molecule_name_without_verified_brand",
                 "other_unverified_product_name", "multiple_verified_brands")
RELEASABLE_ROUTE_TERMS = {
    "ORAL", "ORAL USE", "BY MOUTH", "TOPICAL", "SUBCUTANEOUS", "SUBCUTANEOUS USE",
    "SUBCUTANEOUS INJECTION", "INJECTION", "INTRAMUSCULAR", "INTRAMUSCULAR USE",
    "PARENTERAL", "TRANSDERMAL", "TRANSDERMAL USE", "CUTANEOUS USE", "SUBLINGUAL",
    "SUBLINGUAL USE", "BUCCAL", "TRANSPLACENTAL", "INTRAVENOUS USE", "OTHER",
    "UNKNOWN", "UNSPECIFIED", "NOT REPORTED", "NOT SPECIFIED", "NOT APPLICABLE", "N/A",
}
DIMENSION_LABELS = {
    "reported_product_designation": lambda mol: "Frozen Stage 1 DRUGNAME and drug_dictionary.tsv verified aliases",
    "formulation_evidence": lambda mol: (
        "R3 S47 / Stage 4 same-PS ASCII, uniquely linked XML and period labels"
        if mol == "semaglutide" else
        "Stage 5 descriptive ASCII same-PS route, explicit form and product wording only"
    ),
    "recorded_ascii_route": lambda mol: "Same-PS raw ROUTE, with residual atypical text pooled for release",
    "linked_indication_category": lambda mol: "Stage 4 own-PS indication precedence and R3 S27",
    "linked_indication_context": lambda mol: "Stage 4 nonblank indication types on same qualifying PS sequence",
    "explicit_weight_management_flag": lambda mol: "Stage 4 five frozen WM PTs on same qualifying PS sequence",
}
DIMENSION_ISSUES = {
    "reported_product_designation": set(UNKNOWN_BRAND),
    "formulation_evidence": {"uncertain_or_other", "conflicting_evidence"},
    "recorded_ascii_route": {"(blank)", "multiple_recorded_route_values", "UNKNOWN", "UNSPECIFIED",
                             "NOT REPORTED", "NOT SPECIFIED", "NOT APPLICABLE", "N/A", "other_recorded_route_text"},
    "linked_indication_category": {"missing", "unspecified", "weight_decreased_unclear"},
    "linked_indication_context": {"no_nonblank_own_indication"},
    "explicit_weight_management_flag": set(),
}


def tsv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


def rows_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def read_cdi(project, member):
    """Retrieve the corresponding aggregate columns independently extracted from JEI R5."""
    key = {R3_TABLE_S47: "S47_route_counts.tsv", R3_TABLE_S27: "S27_indication_counts.tsv"}[member]
    return rows_tsv(project / "reference" / key)


def audit_counts(audit, name, expected, observed, source):
    audit.append((name, expected, observed, "PASS" if expected == observed else "FAIL", source))
    if expected != observed:
        raise ValueError(f"Frozen reconciliation failed: {name}. See source: {source}")


def sqlite_connection(path):
    return sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)


def matched_ps_rows(con, selected_order):
    expected = defaultdict(Counter)
    for pid, mol, seq, role, drugname, prod_ai in con.execute("""
        SELECT pid,molecule,seq,role,drugname,prod_ai
        FROM drug WHERE molecule IN ('orforglipron','semaglutide','tirzepatide') AND role='PS'
    """):
        if mol in selected_order.get(pid, ()):
            expected[pid][(mol, seq, role, drugname, prod_ai)] += 1
    if set(expected) != set(selected_order):
        raise ValueError("Selected pairwise report missing its qualifying drug rows")
    return expected


def reread_drug_members(project, keys, expected):
    """Read only qualifying PS records after the selected archive/report match."""
    selected = defaultdict(lambda: defaultdict(list))
    census = []
    by_snapshot = defaultdict(set)
    for pid in expected:
        by_snapshot[keys[pid][0]].add(pid)
    for snapshot, pids in sorted(by_snapshot.items()):
        quarter = int(snapshot[-1])
        archive = project / f"data/raw/ascii/faers_ascii_2026q{quarter}.zip"
        member = f"ASCII/DRUG26Q{quarter}.txt"
        matched = Counter()
        seen = defaultdict(Counter)
        with ZipFile(archive) as z, z.open(member) as stream:
            header = next(stream).decode("utf-8-sig").rstrip("\r\n").lower().split("$")
            index = {col: i for i, col in enumerate(header)}
            required = ("primaryid", "caseid", "drug_seq", "role_cod", "drugname", "prod_ai",
                        "route", "dose_form", "nda_num")
            if header[0] != "primaryid" or len(index) != len(header) or not set(required) <= index.keys():
                raise ValueError(f"Unexpected frozen DRUG header for {member}")
            for raw_line in stream:
                raw_pid = raw_line.split(b"$", 1)[0]
                pid = int(raw_pid)
                if pid not in pids:
                    continue
                values = raw_line.decode("utf-8").rstrip("\r\n").split("$")
                if len(values) != len(header) or int(values[index["caseid"]]) != keys[pid][1]:
                    raise ValueError(f"Wrong CASEID or malformed selected DRUG line in {member}")
                role = values[index["role_cod"]].strip().upper()
                if role != "PS":
                    continue
                identity = [values[index[c]].strip() for c in ("drug_seq", "drugname", "prod_ai")]
                seq, drugname, prod_ai = identity
                for mol in MOLECULES:
                    key = (mol, seq, role, drugname, prod_ai)
                    if key not in expected[pid]:
                        continue
                    seen[pid][key] += 1
                    matched[mol] += 1
                    selected[mol][pid].append({
                        "seq": seq, "drugname": drugname, "prod_ai": prod_ai,
                        **{key: values[index[key]].strip() for key in ("route", "dose_form", "nda_num")},
                    })
            if dict(seen) != {pid: expected[pid] for pid in pids}:
                raise ValueError(f"Matched qualifying PS row multiset differs from frozen SQLite in {member}")
            for mol in MOLECULES:
                census.append((snapshot, str(archive.relative_to(project)), member, f"{z.getinfo(member).CRC:08x}",
                               mol, len(header), matched[mol], sum(pid in selected[mol] for pid in pids)))
    return selected, census


def classification(kinds):
    if kinds == {"oral"}:
        return "oral_evidence"
    if kinds == {"injection"}:
        return "injectable_evidence"
    if len(kinds) > 1:
        return "conflicting_evidence"
    return "uncertain_or_other"


def signature(evidence):
    return " | ".join(f"{src}={','.join(sorted(v))}" for src, v in sorted(evidence.items())) or "(missing)"


def semaglutide_membership(project, keys, groups, roles, matched, stage4_fields, audit):
    stage4 = project / "STAGE4_TARGETED_REVISION"
    cache_path = stage4 / "local_only/fields_xml_selected_for_route.json"
    cache = json.loads(cache_path.read_text(encoding="utf-8"))
    full = {pid for pid in groups if "pairwise_all_semaglutide_comparator" in groups[pid]}
    target = {pid for pid in groups if "target_ps_spontaneous" in groups[pid]}
    audit_counts(audit, "selected report IDs cover exactly Stage 4 local XML cache",
                 0, len(set(map(int, cache)) ^ (full | target)), str(cache_path.relative_to(project)))
    audit_counts(audit, "Stage 4 exact single XML reports in semaglutide comparator",
                 len(full), sum(cache[str(pid)]["xml_status"] == "exact_single_safetyreport" for pid in full),
                 str(cache_path.relative_to(project)))
    audit_counts(audit, "Eligible semaglutide PS reports with matched raw row",
                 len(full), len(matched["semaglutide"]), "Stage 1 SQLite vs exact raw DRUG keys")
    audit_counts(audit, "Unique semaglutide suspect cache reports with a semaglutide ASCII SS row",
                 0, sum(cache[str(pid)]["drug_link_status"] == XML_READY
                        and "SS" in roles[pid]["semaglutide"] for pid in full),
                 str(cache_path.relative_to(project)))

    memberships = {}
    source_fields = {}
    observed_census = Counter()
    observed_totals = Counter()
    for pid in sorted(full):
        snapshot, _, _ = keys[pid]
        source = cache[str(pid)]
        evidence = stage4_fields.sema_evidence(matched["semaglutide"][pid], source)
        cls = classification({item for values in evidence.values() for item in values})
        memberships[pid] = cls
        source_fields[pid] = (source["drug_link_status"], evidence)
        for pop, _ in POPULATIONS:
            if f"pairwise_{pop}_semaglutide_comparator" not in groups[pid]:
                continue
            idx = (f"pairwise_{pop}_sema", STAGE4_FROM_CLASS[cls])
            for quarter in (snapshot, "All"):
                observed_census[idx[0], quarter, idx[1], signature(evidence), source["drug_link_status"]] += 1
                observed_totals[idx[0], quarter, idx[1]] += 1

    signature_path = stage4 / "fields/SEMAGLUTIDE_ROUTE_EVIDENCE_CROSSTAB.tsv"
    signature_cols = ("population", "archive_quarter", "report_class", "source_evidence_signature", "xml_drug_linkage")
    historical_signature = {tuple(r[c] for c in signature_cols): int(r["reports"]) for r in rows_tsv(signature_path)}
    all_signature_keys = set(observed_census) | set(historical_signature)
    audit_counts(audit, "Stage 4 formulation evidence signatures with disagreeing counts",
                 0, sum(observed_census.get(k, 0) != historical_signature.get(k, 0) for k in all_signature_keys),
                 str(signature_path.relative_to(project)))

    prevalence = []
    prev_path = stage4 / "fields/SEMAGLUTIDE_ROUTE_FEASIBILITY.tsv"
    prev_rows = rows_tsv(prev_path)
    if set(observed_totals) != {(r["population"], r["archive_quarter"], r["report_class"]) for r in prev_rows}:
        raise ValueError("Stage 4 formulation count strata differ from replay")
    s47 = {(r["domain"], r["metric"]): (int(r["n"]), int(r["denominator"]))
           for r in read_cdi(project, R3_TABLE_S47)}
    for row in prev_rows:
        pop, archive, old_cls = (row[c] for c in ("population", "archive_quarter", "report_class"))
        observed = observed_totals[pop, archive, old_cls]
        observed_n = sum(observed_totals[pop, archive, c] for c in CLASS_FROM_STAGE4)
        audit_counts(audit, f"{pop}/{archive}/{old_cls} Stage 4 count and denominator",
                     (int(row["reports"]), int(row["denominator"])), (observed, observed_n),
                     str(prev_path.relative_to(project)))
        linked_s47 = ""
        if archive == "All":
            domain = ("Semaglutide route all indications" if pop == "pairwise_all_sema"
                      else "Semaglutide route weight management")
            audit_counts(audit, f"{pop}/{old_cls} R3 S47 count and denominator",
                         s47[domain, old_cls], (observed, observed_n),
                         f"JEI R5 S47 route counts")
            linked_s47 = s47[domain, old_cls][0]
        prevalence.append((pop, archive, old_cls, CLASS_FROM_STAGE4[old_cls],
                           observed, observed_n, int(row["reports"]), linked_s47))
    return memberships, source_fields, prevalence, cache_path


def product_dictionary(project):
    result = defaultdict(list)
    for row in rows_tsv(project / "STAGE1_ANALYSIS/config/drug_dictionary.tsv"):
        alias = row["alias"]
        result[row["molecule"]].append((re.compile(r"(?<!\w)" + re.escape(alias) + r"(?!\w)"),
                                        row["id_type"], alias))
    return result


def product_designation(rows, mol, products, normalize):
    names = {normalize(r["drugname"]) for r in rows} - {""}
    if not names:
        return "missing_product_name"
    matched = {name: [(type_, alias) for pattern, type_, alias in products[mol] if pattern.search(name)]
               for name in names}
    found = {hit for hits in matched.values() for hit in hits}
    brands = {alias for type_, alias in found if type_.startswith("brand")}
    if len(brands) > 1:
        return "multiple_verified_brands"
    if brands:
        return next(iter(brands)).title()
    if any(type_.startswith("research_code") for type_, alias in found):
        return "LY3502970_research_designation"
    if all(matched.values()):
        return "molecule_name_without_verified_brand"
    return "other_unverified_product_name"


def explicit_ascii_evidence(rows, fields):
    """Use the vetted text parser without semaglutide-specific product or XML inputs."""
    indicators = defaultdict(set)
    for row in rows:
        indicators["ascii_route"].add(fields.sema_route_code(row["route"]))
        indicators["ascii_form"].update(fields.sema_form(row["dose_form"]))
        indicators["ascii_explicit_product_form"].update(fields.sema_form(row["drugname"]))
    return {src: values - {""} for src, values in indicators.items() if values - {""}}


def observed_route(rows):
    codes = {r["route"].upper() for r in rows} - {""}
    if len(codes) > 1:
        return "multiple_recorded_route_values"
    if not codes:
        return "(blank)"
    term = next(iter(codes))
    return term if term in RELEASABLE_ROUTE_TERMS else "other_recorded_route_text"


def own_indications(con, qualifying):
    out = defaultdict(set)
    for pid, seq, pt in con.execute("SELECT pid,seq,pt FROM indi WHERE seq!=''"):
        for molecule, ownseq in qualifying.get(pid, {}).items():
            if seq in ownseq:
                out[(molecule, pid)].add(pt)
    return out


def indication_context(categories):
    if "weight_management" in categories:
        return "weight_management_with_other_linked_category" if len(categories) > 1 else "weight_management_only"
    return "other_nonblank_own_indication" if categories else "no_nonblank_own_indication"


def summarize_exclusion_features(con, members, keys, groups, details, evidence, stage4_fields):
    excluded = {pid for pid, c in members.items() if c in DIMENSION_ISSUES["formulation_evidence"]}
    marginal = Counter()
    denoms = Counter()
    endpts = [r["pt"].upper() for r in rows_tsv(stage4_fields.ROOT / "STAGE1_ANALYSIS/config/endpoint_dictionary.tsv")]
    exact_pt = defaultdict(set)
    for pt in endpts:
        for (pid,) in con.execute("SELECT pid FROM reac WHERE pt=?", (pt,)):
            if pid in excluded:
                exact_pt[pid].add(pt)
    for pid, sex, occ, initial_date, occupation in con.execute("""
            SELECT pid,sex,occr_country,init_fda_dt,occp_cod FROM cases
        """):
        if pid not in excluded:
            continue
        xml_link_status, route_sources = evidence[pid]
        description = details["semaglutide", pid]
        reporter = ("known_hcp" if (occupation or "").strip().upper() == "HP"
                    else stage4_fields.CASE_FEATURES.reporter(occupation))
        first_receipt = "Q2" if initial_date[:6] <= "202606" else "Q3"
        attributes = {
            "sex": sex if sex in {"F", "M"} else "unknown_other",
            "occurrence_geography": "US" if occ == "US" else ("missing" if not occ else "non_US_reported"),
            "reporter_class_stage4": reporter,
            "first_receipt_quarter": first_receipt,
            "archive_quarter": keys[pid][0],
            "linked_indication_category": description["linked_indication_category"],
            "reported_product_designation": description["reported_product_designation"],
            "recorded_ascii_route": description["recorded_ascii_route"],
            "xml_suspect_link_status": xml_link_status,
            "evidence_signature": signature(route_sources),
        }
        for prefix, population in POPULATIONS:
            if f"pairwise_{prefix}_semaglutide_comparator" not in groups[pid]:
                continue
            group = (population, members[pid])
            denoms[group] += 1
            for dimension, value in attributes.items():
                marginal[(*group, dimension, value)] += 1
            for pt in exact_pt[pid]:
                marginal[(*group, "event_PT_marginal_presence", pt)] += 1
    for group, denom in denoms.items():
        for pt in endpts:
            marginal[(*group, "event_PT_marginal_presence", pt)] += 0
        dimensions = {k[2] for k in marginal if k[:2] == group and k[2] != "event_PT_marginal_presence"}
        for dim in dimensions:
            if sum(n for k, n in marginal.items() if k[:3] == (*group, dim)) != denom:
                raise ValueError("Formulation-exclusion characteristic counts do not sum to selected reports")
    return [(*k, n, denoms[k[:2]], f"{100*n/denoms[k[:2]]:.6f}") for k, n in sorted(marginal.items())]


def composition(project, out, keys, groups, fields, members, sema_sources, stage4_fields, audit):
    products = product_dictionary(project)
    dictionary = {r["pt"]: r["category"] for r in rows_tsv(project / "STAGE1_ANALYSIS/config/indication_dictionary.tsv")}
    qualifying = defaultdict(dict)
    for molecule, records in fields.items():
        for pid, rows in records.items():
            qualifying[pid][molecule] = {r["seq"] for r in rows if r["seq"]}

    with closing(sqlite_connection(project / "STAGE1_ANALYSIS/work/analysis.sqlite")) as con:
        own = own_indications(con, qualifying)
        detail = {}
        nonsema_evidence = {}
        for molecule, records in fields.items():
            for pid, rows in records.items():
                indic_groups = {dictionary.get(term, "other_specified") for term in own[molecule, pid] if term}
                canonical = next((x for x in INDICATION_ORDER if x in indic_groups), "missing")
                if molecule == "semaglutide":
                    form = members[pid]
                else:
                    evidence = explicit_ascii_evidence(rows, stage4_fields)
                    form = classification({item for values in evidence.values() for item in values})
                    nonsema_evidence[molecule, pid] = signature(evidence)
                detail[molecule, pid] = {
                    "reported_product_designation": product_designation(rows, molecule, products, stage4_fields.NORMALIZE),
                    "formulation_evidence": form,
                    "recorded_ascii_route": observed_route(rows),
                    "linked_indication_category": canonical,
                    "linked_indication_context": indication_context(indic_groups),
                    "explicit_weight_management_flag": "yes" if canonical == "weight_management" else "no",
                }
        exclude_rows = summarize_exclusion_features(con, members, keys, groups, detail, sema_sources, stage4_fields)

    orfo_route = Counter(r["recorded_ascii_route"] for (mol, _), r in detail.items() if mol == "orforglipron")
    audit_counts(audit, "orforglipron raw target route Stage 4 / R3 S47",
                 {"ORAL": 15, "TOPICAL": 961, "(blank)": 2071}, dict(orfo_route),
                 f"JEI R5 S47 route counts")
    s27 = {(r["comparison"], r["arm"], r["category"]): (int(r["n"]), int(r["denominator"]))
           for r in read_cdi(project, R3_TABLE_S27) if r["comparison"] in PAIRS}
    out_rows = []
    c_evidence_rows = []
    for pfx, population in POPULATIONS:
        for pair in PAIRS:
            for arm, mol in (("target", "orforglipron"), ("comparator", pair)):
                ids = {pid for pid in groups if f"pairwise_{pfx}_{pair}_{arm}" in groups[pid]}
                counts = defaultdict(Counter)
                for pid in ids:
                    for dimension, value in detail[mol, pid].items():
                        counts[dimension][value] += 1
                if mol != "semaglutide":
                    evidence_counts = Counter(
                        (detail[mol, pid]["formulation_evidence"], detail[mol, pid]["recorded_ascii_route"],
                         nonsema_evidence[mol, pid]) for pid in ids
                    )
                    c_evidence_rows.extend((population, pair, arm, mol, *key, n, len(ids))
                                           for key, n in sorted(evidence_counts.items()))
                full_wm = {pid for pid in groups if f"pairwise_wm_{pair}_{arm}" in groups[pid]}
                audit_counts(audit, f"{population}/{pair}/{arm} linked WM membership disagreement",
                             0, len({pid for pid in ids if detail[mol, pid]["explicit_weight_management_flag"] == "yes"} ^ full_wm),
                             "Stage 4 frozen qualifying PS sequences and explicit WM IDs")
                if pfx == "all":
                    for category in INDICATION_ORDER:
                        audit_counts(audit, f"{pair}/{arm}/{category} indication count against R3 S27",
                                     s27[pair, arm, category], (counts["linked_indication_category"][category], len(ids)),
                                     f"JEI R5 S27 indication counts")
                for dim, source in DIMENSION_LABELS.items():
                    values = counts[dim]
                    audit_counts(audit, f"{population}/{pair}/{arm}/{dim} exclusive category sum", len(ids),
                                 values.total(), "report dim aggregation")
                    issue_n = sum(values[k] for k in DIMENSION_ISSUES[dim])
                    # Keep the named mutual-exclusion categories visible when they are empty.
                    if dim == "reported_product_designation":
                        defined = (*UNKNOWN_BRAND, *(alias.title() for _, kind, alias in products[mol]
                                                     if kind.startswith("brand")))
                        if mol == "orforglipron":
                            defined = (*defined, "LY3502970_research_designation")
                    else:
                        defined = {"formulation_evidence": CATEGORIES, "linked_indication_category": INDICATION_ORDER,
                                   "explicit_weight_management_flag": ("yes", "no")}.get(dim, ())
                    for category in defined:
                        values[category] += 0
                    for category, n in sorted(values.items()):
                        out_rows.append((population, pair, arm, mol, dim, category, n, len(ids),
                                         f"{100*n/len(ids):.6f}", issue_n, source(mol)))
    tsv(out / "FORMULATION_EXCLUDED_FEATURES.tsv", ("population", "excluded_formulation_category",
          "dimension", "category", "n", "denominator", "percent"), exclude_rows)
    tsv(out / "FORMULATION_NONSEMAGLUTIDE_SOURCE_EVIDENCE.tsv",
        ("population", "pair", "arm", "drug", "formulation_evidence_category", "ascii_route_recorded_category",
         "evidence_signature", "n", "denominator"), c_evidence_rows)
    tsv(out / "TABLE_S5_01_COMPARATOR_COMPOSITION.tsv",
        ("population", "pair", "arm", "drug", "classification_dimension", "category",
         "n", "denominator", "percent", "missing_or_conflicting_n", "rule_source"), out_rows)
    write_readable_composition(out, out_rows)


def write_readable_composition(out, out_rows):
    tables = defaultdict(dict)
    denominators = {}
    for population, pair, arm, drug, dim, category, n, total, *_ in out_rows:
        key = (population, pair, arm, drug)
        tables[key].setdefault(dim, {})[category] = n
        denominators[key] = total
    labels = {"all_indications": "全适应证", "explicit_weight_management": "明确减重",
              "target": "目标臂", "comparator": "比较臂"}
    product_labels = {
        "multiple_verified_brands": "多个已验证品牌",
        "missing_product_name": "药品名称缺失",
        "molecule_name_without_verified_brand": "仅分子名或盐形式",
        "other_unverified_product_name": "其他未核实产品名",
        "LY3502970_research_designation": "LY3502970 研发代号",
    }
    indication_labels = dict(zip(INDICATION_ORDER, ("明确减重", "糖尿病", "其他明确", "仅不明确的体重下降",
                                                   "未明确", "缺失"), strict=True))
    lines = [
        "# 活性比较队列的报告构成", "",
        "分母为各配对及各臂的 selected reports。同一报告在每一维度归入一个类别。"
        "两对比较的目标臂报告可能重叠。品牌来自 qualifying PS 行记录的商品名或产品称谓。",
        "", "## 商品名或产品称谓", "",
        "| 人群 | 比较对照 | 臂 | 药物 | 分母 | 报告中的产品称谓 n |",
        "| --- | --- | --- | --- | ---: | --- |",
    ]
    for key, data in tables.items():
        pop, pair, arm, drug = key
        categories = data["reported_product_designation"]
        values = "、".join(f"{product_labels.get(cat, cat)} {n:,}" for cat, n in
                          sorted(categories.items(), key=lambda v: (-v[1], v[0])) if n)
        lines.append(f"| {labels[pop]} | {pair} | {labels[arm]} | {drug} | {denominators[key]:,} | {values} |")
    lines.extend(["", "## 剂型证据", "",
                  "Semaglutide 沿用 S47 的同药物行、可消歧 XML 和同期标签证据。"
                  "Orforglipron 与 tirzepatide 仅描述同一 ASCII PS 行中的明确途径、剂型或产品剂型文字。"
                  "各药物的证据覆盖不同。目标药原始 TOPICAL 和空白值已保留于 TSV。"
                  "这些分组概括报告字段。Tirzepatide 全适应证中的一份口服指向记录仅表示该报告的源字段证据。"
                  "非 semaglutide 类别的证据来源另见 FORMULATION_NONSEMAGLUTIDE_SOURCE_EVIDENCE.tsv。",
                  "",
                  "| 人群 | 比较对照 | 臂 | 药物 | 分母 | 口服证据 | 注射证据 | 不确定或其他 | 冲突 |",
                  "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: |"])
    for key, data in tables.items():
        pop, pair, arm, drug = key
        n = " | ".join(f"{data['formulation_evidence'][cat]:,}" for cat in CATEGORIES)
        lines.append(f"| {labels[pop]} | {pair} | {labels[arm]} | {drug} | {denominators[key]:,} | {n} |")
    lines.extend(["", "## 同一 qualifying PS 药物序号的适应证", "",
                  "按 Stage 4 的互斥顺序统计。明确减重报告可同时记录其他适应证。"
                  "其他共存适应证与明确减重标志见 TSV 对应维度。",
                  "",
                  "| 人群 | 比较对照 | 臂 | 药物 | 分母 | 互斥适应证类别 n |",
                  "| --- | --- | --- | --- | ---: | --- |"])
    for key, data in tables.items():
        pop, pair, arm, drug = key
        indications = "、".join(f"{indication_labels[cat]} {data['linked_indication_category'][cat]:,}" for cat in
                               INDICATION_ORDER if data["linked_indication_category"][cat])
        lines.append(f"| {labels[pop]} | {pair} | {labels[arm]} | {drug} | {denominators[key]:,} | {indications} |")
    lines.extend(["", "商品名、剂型证据与适应证分别计数。明确减重分组仅使用事先冻结的同药行适应证。"
                  "报告中的产品名本身不能确认临床诊断、用药途径或用药是否符合批准适应证。",
                  "",
                  "机器可读表记录每类 n、分母和比例。`missing_or_conflicting_n` 重复显示该维度的未确认或冲突合计，"
                  "包括没有可验证品牌的通用药物称谓、说明不清的适应证、或不确定的剂型证据等分维度范围。",
                  "不确定与冲突的 semaglutide 报告特征另见 FORMULATION_EXCLUDED_FEATURES.tsv。",
                  "其中事件 PT 为可重叠的边际计数。原始途径字段的非标准文字合并呈现，分类仍保留其证据方向。", ""])
    (out / "TABLE_S5_01_COMPARATOR_COMPOSITION.md").write_text("\n".join(lines), encoding="utf-8")


def run(project, out, membership_only):
    if not (out / "FORMULATION_COMPOSITION_RULES.json").is_file():
        raise FileNotFoundError("Missing pre-computation formulation and composition rules")
    sys.path.insert(0, str(project / "STAGE4_TARGETED_REVISION/code"))
    stage4_fields = importlib.import_module("fields_ascii")
    stage4_xml = importlib.import_module("fields_xml")
    if stage4_xml.ROOT != project:
        raise ValueError("Stage 4 frozen project root does not match Stage 5 inputs")
    cases, groups, roles = stage4_xml.frozen_groups()
    keys = {vals[0]: (snapshot, caseid, version) for (snapshot, caseid, version), vals in cases.items()}
    selected_order = {}
    for pid, memberships in groups.items():
        if "target_ps_spontaneous" in memberships:
            selected_order.setdefault(pid, set()).add("orforglipron")
        for cmp in PAIRS:
            if f"pairwise_all_{cmp}_comparator" in memberships:
                selected_order.setdefault(pid, set()).add(cmp)

    audit = []
    with closing(sqlite_connection(project / "STAGE1_ANALYSIS/work/analysis.sqlite")) as con:
        expected = matched_ps_rows(con, selected_order)
        exact_version_and_dates = sum(
            pid in selected_order and snaps == 1 and initial == 1 and latest == 1 and reporttype == "1"
            for pid, snaps, initial, latest, reporttype in con.execute("""
                SELECT pid,same_snapshot_key_count,initial_match,latest_match,reporttype
                FROM xml_audit JOIN source USING(pid)
            """)
        )
    audit_counts(audit, "Selected target/comparator reports with same-version source and both dates",
                 len(selected_order), exact_version_and_dates, "Stage 1 SQLite source, xml_audit")
    fields, census = reread_drug_members(project, keys, expected)
    membership, sema_sources, prevalence, cache = semaglutide_membership(
        project, keys, groups, roles, fields, stage4_fields, audit
    )
    out.joinpath("local_only").mkdir(exist_ok=True)
    temp = out / "local_only/formulation_membership.tsv.tmp"
    tsv(temp, ("pid", "formulation"), sorted(membership.items()))
    temp.replace(out / "local_only/formulation_membership.tsv")
    tsv(out / "FORMULATION_STAGE4_RECONCILIATION.tsv",
        ("population_stage4", "archive_quarter", "stage4_category", "stage5_category", "replayed_reports",
         "denominator", "stage4_saved_reports", "r3_s47_saved_reports"), prevalence)
    tsv(out / "FORMULATION_SOURCE_DRUG_LINK_QA.tsv",
        ("archive_quarter", "archive", "member", "member_crc32", "molecule", "header_field_count",
         "matched_ps_rows", "matched_ps_reports"), census)
    with cache.open("rb") as stream:
        cached_xml_sha = hashlib.file_digest(stream, "sha256").hexdigest()
    audit.append(("Stage 4 reused XML cache SHA256", "identity only", cached_xml_sha, "RECORDED",
                  str(cache.relative_to(project))))
    print("Verified formulation membership for", len(membership), "semaglutide comparator reports", flush=True)
    if not membership_only:
        composition(project, out, keys, groups, fields, membership, sema_sources, stage4_fields, audit)
    audit_name = "FORMULATION_MEMBERSHIP_QA.tsv" if membership_only else "FORMULATION_NUMERIC_QA.tsv"
    tsv(out / audit_name, ("check", "expected", "observed", "status", "reference"), audit)


def main():
    script = Path(__file__).resolve()
    parser = argparse.ArgumentParser()
    parser.add_argument("--project-root", type=Path, default=script.parents[3])
    parser.add_argument("--run-dir", type=Path, default=script.parents[1])
    parser.add_argument("--membership-only", action="store_true")
    args = parser.parse_args()
    run(args.project_root.resolve(), args.run_dir.resolve(), args.membership_only)


if __name__ == "__main__":
    main()
