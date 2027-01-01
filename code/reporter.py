#!/usr/bin/env python3
"""Audit reporting occupations against the frozen ASCII and XML archives.

Only aggregates leave memory. Historical QA uses JEI R5 ESM_2 and Stage 4.
The archive reader accepts the Stage 5 cohort loader or an equivalent adapter.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import math
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import NormalDist
from zipfile import ZipFile

from lxml import etree

RUN = Path(__file__).resolve().parents[1]
LOADER = "stage5_targeted_supplement/run_20261120_132031/analysis_code/stage5_core.py"
MISSING = "missing"
OCCUPATION = {"CN": "5", "MD": "1", "PH": "2", "OT": "3", "HP": "3", "LW": "4"}
QUAL_GROUP = {"1": "known_hcp", "2": "known_hcp", "3": "known_hcp",
              "4": "lawyer", "5": "consumer"}
PRIORITY = {"EXP": "1", "PER": "2", "DIR": "3", "5DAY": "4", "30DAY": "5"}
RPSR = {"FGN", "SDY", "LIT", "CSM", "HP", "UF", "CR", "DT", "OTH"}
EFFECTS = ("ror_mh", "ci_low", "ci_high")
QA = []


def check(name, expected, observed):
    ok = observed == expected
    QA.append(dict(check=name, expected=expected, observed=observed,
                   status="PASS" if ok else "FAIL"))
    if not ok:
        raise ValueError(f"{name} failed")


def save(path, rows):
    if not rows:
        raise ValueError(f"No rows to write for {path.name}")
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows({k: "NA" if v is None else v for k, v in row.items()}
                         for row in rows)


def archive(root, kind, quarter):
    return root / f"data/raw/{kind}/faers_{kind}_2026q{quarter}.zip"


def loader(path):
    spec = importlib.util.spec_from_file_location("stage5_reporter", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def country(value):
    value = (value or "").strip().upper()
    if not value:
        return MISSING
    return value if re.fullmatch("[A-Z]{2}", value) else "other_code"


def sender_group(value):
    # MFR_SNDR can contain free text. Never export it or the report number.
    value = value.strip().upper()
    if not value:
        return MISSING
    if value in {"FDA-CTU", "PUBLIC"}:
        return "public_or_FDA"
    if re.search(r"\bLILLY\b", value):
        return "Lilly"
    if re.search(r"\bNOVO\s+NORDISK\b", value):
        return "Novo_Nordisk"
    return "other_sender"


@dataclass(slots=True)
class Report:
    pid: int
    cid: int
    version: int
    archive: str
    first: str
    last: str
    occp: str
    reporter: str
    occurrence: str
    priority: str
    source: str
    status: str
    exact_hits: int
    rpsr: set
    ascii: dict | None = None
    xml: dict | None = None
    raw_group: str = ""
    filled_group: str = ""
    concordance: str = ""
    action: str = ""

    @property
    def quarter(self):
        return "Q2" if self.first[:6] <= "202606" else "Q3"


def records(mod, selected):
    """Keep the two study pairs, target PS and the full Stage 4 HP audit."""
    reports, keys, raw = {}, {}, Counter()
    with mod.open_db() as db:
        for q, code, source, n in db.execute("""
            SELECT c.quarter,c.occp_cod,s.reporttype,count(*)
              FROM cases c JOIN source s USING(pid) GROUP BY 1,2,3
        """):
            raw[q, "selected_all_types", code or MISSING] += n
            if source == "1":
                raw[q, "selected_spontaneous", code or MISSING] += n
        for row in db.execute("""
            SELECT c.pid,c.caseid,c.version,c.quarter,c.init_fda_dt,c.fda_dt,
                   c.occp_cod,c.reporter_country,c.occr_country,c.rept_cod,
                   s.reporttype,s.status,a.same_snapshot_key_count
              FROM cases c JOIN source s USING(pid) JOIN xml_audit a USING(pid)
             WHERE c.occp_cod='HP' OR EXISTS(
                SELECT 1 FROM drug d WHERE d.pid=c.pid AND d.role='PS'
                 AND d.molecule IN ('orforglipron','semaglutide','tirzepatide'))
        """):
            if row[0] not in selected and row[6] != "HP":
                continue
            rep = Report(*row, set())
            if rep.pid in reports or (rep.archive, rep.cid, rep.version) in keys:
                raise ValueError("Non-unique selected version")
            reports[rep.pid] = rep
            keys[rep.archive, rep.cid, rep.version] = rep
        for pid, code in db.execute("SELECT pid,code FROM rpsr"):
            if pid in reports:
                reports[pid].rpsr.add(code)
    check("study reports present", len(selected), len(selected.intersection(reports)))
    check("selected HP reports", 84392, sum(r.occp == "HP" for r in reports.values()))
    check("selected spontaneous HP", 70945, sum(r.occp == "HP" and r.source == "1"
                                                  for r in reports.values()))
    check("only exact linked source versions", 0,
          sum(r.status != "linked_exact" or r.exact_hits != 1 for r in reports.values()))
    return reports, keys, raw


def read_ascii(root, reports, raw):
    """Read each source row once. Compare the selected version and all source codes."""
    source_codes = defaultdict(set)
    for q in (2, 3):
        snap = f"2026Q{q}"
        with ZipFile(archive(root, "ascii", q)) as z:
            with z.open(f"ASCII/DEMO26Q{q}.txt") as stream:
                header = next(stream).decode("utf-8-sig").strip().lower().split("$")
                cols = {name: i for i, name in enumerate(header)}
                if len(cols) != len(header):
                    raise ValueError("Repeated DEMO column")
                for line in stream:
                    fields = line.decode("utf-8").rstrip("\r\n").split("$")
                    if len(fields) != len(header):
                        raise ValueError("Unexpected DEMO width")
                    raw[snap, "raw_DEMO_rows", fields[cols["occp_cod"]].strip() or MISSING] += 1
                    rep = reports.get(int(fields[cols["primaryid"]]))
                    if rep is None or rep.archive != snap:
                        continue
                    def value(field):
                        return fields[cols[field]].strip()
                    keyed = (int(value("caseid")), int(value("caseversion")),
                             value("init_fda_dt"), value("fda_dt"), value("occp_cod"),
                             value("reporter_country"), value("occr_country"), value("rept_cod"))
                    frozen = (rep.cid, rep.version, rep.first, rep.last, rep.occp,
                              rep.reporter, rep.occurrence, rep.priority)
                    if rep.ascii is not None or keyed != frozen:
                        raise ValueError("Repeated or discordant DEMO version")
                    rep.ascii = dict(i_f_code=value("i_f_code") or MISSING,
                                     e_sub=value("e_sub") or MISSING,
                                     to_mfr=value("to_mfr") or MISSING,
                                     mfr_sndr_group=sender_group(value("mfr_sndr")))
            with z.open(f"ASCII/RPSR26Q{q}.txt") as stream:
                header = next(stream).decode("utf-8-sig").strip().lower().split("$")
                if header != ["primaryid", "caseid", "rpsr_cod"]:
                    raise ValueError("Unexpected RPSR columns")
                for line in stream:
                    pid, cid, code = line.decode("utf-8").rstrip("\r\n").split("$")
                    rep = reports.get(int(pid))
                    if rep is not None and rep.archive == snap:
                        if int(cid) != rep.cid:
                            raise ValueError("RPSR case mismatch")
                        source_codes[rep.pid].add(code.strip().upper())
    check("DEMO versions and field values", len(reports),
          sum(rep.ascii is not None for rep in reports.values()))
    check("distinct RPSR code sets", len(reports),
          sum(rep.rpsr == source_codes.get(rep.pid, set()) for rep in reports.values()))
    check("HP plus RPSR HP", 2389,
          sum(rep.occp == "HP" and "HP" in rep.rpsr for rep in reports.values()))
    return raw


def xml_text(element, tag):
    return (element.findtext(tag) or "").strip()


def xml_qualification(node):
    """Require a single primary source and a single unambiguous qualification."""
    sources = node.findall("primarysource")
    values = [xml_text(src, "qualification") or MISSING for src in sources]
    if not sources:
        return "no_source", 0
    if len(sources) > 1:
        if len(set(values)) > 1:
            return "mixed_sources", len(sources)
        return "multiple_sources", len(sources)
    qualifications = sources[0].findall("qualification")
    if len(qualifications) > 1:
        return "multiple_qualifications", 1
    if values[0] not in QUAL_GROUP and values[0] != MISSING:
        return "invalid_code", 1
    return values[0], 1


def match_kind(a, b):
    if not a and not b:
        return "both_missing"
    if not a or not b:
        return "one_missing"
    return "agree" if a == b else "conflict"


def xml_fields(rep, node, code, n_source):
    if (xml_text(node, "receivedate"), xml_text(node, "receiptdate"),
            xml_text(node, "reporttype") or None) != (rep.first, rep.last, rep.source):
        raise ValueError("XML receipt date or source mismatch")
    primary_country = xml_text(node, "primarysourcecountry")
    source_country = xml_text(node, "primarysource/reportercountry") if n_source == 1 else ""
    occurrence = xml_text(node, "occurcountry")
    priority = xml_text(node, "fulfillexpeditecriteria")
    return dict(qualification=code, primarysource_n=n_source,
                reporttype=xml_text(node, "reporttype") or MISSING,
                primarysourcecountry=country(primary_country),
                xml_reportercountry=country(source_country), xml_occurcountry=country(occurrence),
                reporter_country_match=match_kind(rep.reporter, source_country),
                primary_country_match=match_kind(rep.reporter, primary_country),
                occurrence_country_match=match_kind(rep.occurrence, occurrence),
                fulfillexpeditecriteria=priority or MISSING,
                priority_match=match_kind(PRIORITY.get(rep.priority, ""), priority),
                sendertype=xml_text(node, "sender/sendertype") or MISSING,
                senderorganization_group=sender_group(xml_text(node, "sender/senderorganization")))


def read_xml(root, keys):
    """Check each archive key before selecting, including duplicate keys with discordant dates."""
    raw = Counter()
    for q in (2, 3):
        snap = f"2026Q{q}"
        with ZipFile(archive(root, "xml", q)) as z:
            members = sorted(n for n in z.namelist() if n.lower().endswith(".xml"))
            check(f"XML member count {snap}", 3, len(members))
            for member in members:
                n, matched = 0, 0
                with z.open(member) as stream:
                    parser = etree.iterparse(stream, events=("end",), tag="{*}safetyreport",
                                             load_dtd=False, no_network=True, resolve_entities=False)
                    for _, node in parser:
                        n += 1
                        code, n_source = xml_qualification(node)
                        raw[snap, code, n_source] += 1
                        cid = xml_text(node, "safetyreportid")
                        ver = xml_text(node, "safetyreportversion")
                        if not (cid.isascii() and cid.isdecimal() and ver.isascii() and ver.isdecimal()):
                            raise ValueError("Invalid XML report key")
                        rep = keys.get((snap, int(cid), int(ver)))
                        if rep is not None:
                            if rep.xml is not None:
                                raise ValueError("Multiple same-version XML safetyreports")
                            rep.xml = xml_fields(rep, node, code, n_source)
                            matched += 1
                        node.clear()
                        parent = node.getparent()
                        while node.getprevious() is not None:
                            del parent[0]
                    if etree.QName(parser.root).localname != "ichicsr":
                        raise ValueError("Unexpected XML root")
                print(f"{member} total={n} selected={matched}", flush=True)
    check("unique XML report and matching receipts and type", len(keys),
          sum(rep.xml is not None for rep in keys.values()))
    check("all HP code 3, one XML primary source", 84392,
          sum(rep.occp == "HP" and rep.xml["qualification"] == "3" for rep in keys.values()))
    return raw


def classify(rep, group):
    """Use explicit code agreement for validation and never override a coded occupation."""
    rep.raw_group = rep.filled_group = group
    code = rep.xml["qualification"]
    if rep.occp:
        rep.action = "keep_occp"
        if rep.occp not in OCCUPATION or code not in QUAL_GROUP:
            rep.concordance = "not_comparable"
        else:
            rep.concordance = "exact" if OCCUPATION[rep.occp] == code else "conflict"
        return
    rep.concordance = "occp_blank"
    if code not in QUAL_GROUP:
        rep.action = "unresolved_qualification"
        return
    if any(rep.xml[field] == "conflict" for field in (
            "reporter_country_match", "primary_country_match", "occurrence_country_match",
            "priority_match")):
        rep.action = "unresolved_metadata_conflict"
        return
    rep.filled_group = QUAL_GROUP[code]
    rep.action = f"fill_{code}"


def clinical_arms(mod, cohorts, target):
    yield ("TARGET", "none", "target", mod.TARGET), target
    for pop, label in zip(mod.BASE, ("ALL", "WM"), strict=True):
        for comp in mod.PAIR:
            for arm, drug, ids in zip(("target", "comparator"), (mod.TARGET, comp),
                                      cohorts[pop, comp], strict=True):
                yield (label, comp, arm, drug), ids


def totals(records):
    n = len(records)
    occp = Counter(rep.occp or MISSING for rep in records)
    qual = Counter(rep.xml["qualification"] for rep in records)
    reported = Counter(rep.raw_group for rep in records)
    filled = Counter(rep.filled_group for rep in records)
    actions = Counter(rep.action for rep in records)
    if sum(occp.values()) != n or sum(qual.values()) != n or sum(reported.values()) != n:
        raise ValueError("Inconsistent source totals")
    row = dict(N=n, consumer=reported["consumer"], known_hcp=reported["known_hcp"],
               lawyer=reported["lawyer"], other_unknown=reported["other_unknown"],
               occp_blank=occp[MISSING], occp_blank_pct=100 * occp[MISSING] / n,
               occp_other=sum(v for k, v in occp.items() if k not in OCCUPATION and k != MISSING))
    row.update({f"occp_{code}": occp[code] for code in OCCUPATION})
    row.update({f"xml_{code}": qual[code] for code in QUAL_GROUP})
    row.update(xml_missing=qual[MISSING],
               xml_other=sum(v for k, v in qual.items() if k not in QUAL_GROUP and k != MISSING),
               xml_multiple_primarysource=sum(rep.xml["primarysource_n"] > 1 for rep in records),
               coded_discordant=sum(rep.concordance == "conflict" for rep in records),
               coded_not_comparable=sum(rep.concordance == "not_comparable" for rep in records),
               fill_qual_5=actions["fill_5"],
               fill_qual_1_2_3=sum(actions[f"fill_{code}"] for code in "123"),
               fill_qual_4=actions["fill_4"],
               unresolved_qualification=actions["unresolved_qualification"],
               unresolved_metadata_conflict=actions["unresolved_metadata_conflict"],
               filled_consumer=filled["consumer"], filled_known_hcp=filled["known_hcp"],
               filled_lawyer=filled["lawyer"], filled_other_unknown=filled["other_unknown"])
    if (sum(reported[k] for k in ("consumer", "known_hcp", "lawyer", "other_unknown")) != n
            or row["occp_blank"] != sum(row[k] for k in (
                "fill_qual_5", "fill_qual_1_2_3", "fill_qual_4",
                "unresolved_qualification", "unresolved_metadata_conflict"))):
        raise ValueError("Unbalanced classification")
    return row


def tabulate_channels(keys, records):
    fields = defaultdict(list)
    for rep in records:
        source_set = "|".join(sorted(rep.rpsr)) or MISSING
        if not rep.rpsr.issubset(RPSR):
            source_set = "other_code"
        levels = dict(version=str(rep.version) if rep.version < 10 else "10+",
                      version_group="version_1" if rep.version == 1 else "version_2plus",
                      rept_cod=rep.priority or MISSING, rpsr_set=source_set,
                      rpsr_hp="yes" if "HP" in rep.rpsr else "no",
                      reporter_country=country(rep.reporter), occr_country=country(rep.occurrence))
        levels.update(rep.ascii)
        levels.update({field: value for field, value in rep.xml.items()
                       if field not in {"qualification", "primarysource_n"}})
        for field, value in levels.items():
            fields[field, value].append(rep)
    for (field, value), subset in sorted(fields.items()):
        n = len(subset)
        blank = sum(not r.occp for r in subset)
        yield dict(**keys, field=field, level=value, N=len(records), n=n,
                   pct=100 * n / len(records), occp_blank=blank, blank_pct=100 * blank / n,
                   xml_qual_5=sum(r.xml["qualification"] == "5" for r in subset),
                   xml_qual_3=sum(r.xml["qualification"] == "3" for r in subset),
                   xml_missing=sum(r.xml["qualification"] == MISSING for r in subset),
                   blank_occp_xml_5=sum(not r.occp and r.xml["qualification"] == "5" for r in subset),
                   blank_occp_xml_3=sum(not r.occp and r.xml["qualification"] == "3" for r in subset))


def audit_groups(out, arms, reports):
    by_month, by_period, channels, cross = [], [], [], []
    for (label, comp, arm, drug), ids in arms:
        label_keys = dict(analysis_set=label, comparison=comp, arm=arm, drug=drug)
        months, quarters = defaultdict(list), defaultdict(list)
        for pid in ids:
            rep = reports[pid]
            months[rep.archive, rep.first[:6], rep.quarter].append(rep)
            for snap, quarter in ((rep.archive, rep.quarter), ("All", rep.quarter),
                                  (rep.archive, "All"), ("All", "All")):
                quarters[snap, quarter].append(rep)
        if sum(map(len, months.values())) != len(ids):
            raise ValueError("Inconsistent month totals")
        for (snap, month, quarter), row_set in sorted(months.items()):
            key = dict(**label_keys, archive_quarter=snap, first_receipt_month=month,
                       first_receipt_quarter=quarter)
            by_month.append(dict(**key, **totals(row_set)))
            channels.extend(tabulate_channels(key, row_set))
            by_code = Counter(r.occp or MISSING for r in row_set)
            crossed = Counter((r.occp or MISSING, r.xml["qualification"],
                               r.xml["primarysource_n"], r.concordance, r.action,
                               r.raw_group, r.filled_group) for r in row_set)
            for (code, qual, nodes, agreement, action, group, alternative), n in sorted(crossed.items()):
                cross.append(dict(**key, occp_cod=code, xml_qualification=qual,
                                  primarysource_n=nodes, agreement=agreement, action=action,
                                  r5_group=group, alternative_group=alternative,
                                  n=n, N_occp=by_code[code], N=len(row_set)))
        for (snap, quarter), row_set in sorted(quarters.items()):
            key = dict(**label_keys, archive_quarter=snap, first_receipt_quarter=quarter)
            by_period.append(dict(**key, **totals(row_set)))
            channels.extend(tabulate_channels(dict(**key, first_receipt_month="All"), row_set))
    checks = Counter()
    for row in channels:
        values = tuple(row[k] for k in ("analysis_set", "comparison", "arm", "archive_quarter",
                                       "first_receipt_month", "first_receipt_quarter", "field", "N"))
        checks[values] += row["n"]
    check("channel count partitions", 0, sum(key[-1] != n for key, n in checks.items()))
    check("all study arm/month cells", sum(len(ids) for _, ids in arms),
          sum(row["N"] for row in by_month))
    for row in by_period:
        if (row["analysis_set"] == "ALL" and row["comparison"] == "semaglutide"
                and row["archive_quarter"] == "All" and row["first_receipt_quarter"] != "All"):
            quarter = row["first_receipt_quarter"]
            arm = row["arm"]
            want = {("Q2", "target"): (644, 744), ("Q3", "target"): (4, 2302),
                    ("Q2", "comparator"): (12563, 14954), ("Q3", "comparator"): (46, 8303)}
            check(f"semaglutide pair {quarter} {arm} unknown and N",
                  want[quarter, arm], (row["other_unknown"], row["N"]))
    for arm, expected in (("target", 34), ("comparator", 10514)):
        check(f"April semaglutide pair {arm}", expected, sum(
            r["N"] for r in by_month if r["analysis_set"] == "ALL" and r["comparison"] == "semaglutide"
            and r["arm"] == arm and r["first_receipt_month"] == "202604"))
    save(out / "source_by_month.tsv", by_month)
    save(out / "reporter_mix.tsv", by_period)
    save(out / "channel_mix.tsv", channels)
    save(out / "occupation_links.tsv", cross)


def archive_summary(out, demo, xml):
    rows = []
    for quarter, scope in sorted({k[:2] for k in demo}):
        codes = {k[2]: n for k, n in demo.items() if k[:2] == (quarter, scope)}
        total = sum(codes.values())
        for code, n in sorted(codes.items()):
            rows.append(dict(archive_quarter=quarter, scope=scope, occp_code=code,
                             n=n, N=total, pct=100 * n / total))
    save(out / "archive_occupations.tsv", rows)
    xrows = []
    for (quarter, code, nodes), n in sorted(xml.items()):
        total = sum(v for k, v in xml.items() if k[0] == quarter)
        xrows.append(dict(archive_quarter=quarter, xml_qualification=code,
                          primarysource_n=nodes, n=n, N=total, pct=100 * n / total))
    save(out / "archive_qualifications.tsv", xrows)
    for q, count, blank in (("2026Q2", 422459, 304677), ("2026Q3", 421404, 4971)):
        check(f"{q} raw DEMO and XML totals", (count, count),
              (sum(v for k, v in demo.items() if k[:2] == (q, "raw_DEMO_rows")),
               sum(v for k, v in xml.items() if k[0] == q)))
        check(f"{q} raw OCCP_COD blank", blank, demo[q, "raw_DEMO_rows", MISSING])


def effects(mod, out, reports, groups, cohorts, events):
    base_cells, consumer, estimates, strata = [], [], [], []
    alternative = {pid: (reports[pid].filled_group, groups[pid][1])
                   for pair in cohorts.values() for ids in pair for pid in ids}
    for (pop, comp), pair in cohorts.items():
        for pt in mod.PT:
            _, ref = mod.fit("reporter_quarter", pop, comp, pt, pair, events, groups)
            base_cells.extend(ref)
            only_consumer = tuple({pid for pid in ids if groups[pid][0] == "consumer"} for ids in pair)
            est, cells = mod.fit("consumer_quarter", pop, comp, pt, only_consumer, events, groups)
            consumer.append(dict(**est, **{k: sum(cell[k] for cell in cells) for k in "abcd"}))
            for plan in ("xml_blank_strict", "xml_blank_strict_known_only"):
                arms = pair if plan == "xml_blank_strict" else tuple(
                    {pid for pid in ids if alternative[pid][0] in ("consumer", "known_hcp")}
                    for ids in pair)
                result, cells = mod.fit(plan, pop, comp, pt, arms, events, alternative)
                for cell in cells:
                    if (cell["a"] + cell["b"] != cell["n_target_stratum"]
                            or cell["c"] + cell["d"] != cell["n_comparator_stratum"]
                            or sum(cell[k] for k in "abcd") != cell["n_stratum"]):
                        raise ValueError("Unequal fourfold margins")
                result["sparse"] = int(min(result["both_arm_target_events"],
                                           result["both_arm_comparator_events"]) < 5)
                result["q_family"] = "exploratory_no_new_family"
                estimates.append(result)
                strata.extend(cells)
    for pop in mod.BASE:
        family = [r for r in consumer if r["population"] == pop]
        check(f"consumer family size {pop}", 12, len(family))
        adjusted = mod.S4CORE.MH.bh_log([r["log_p"] for r in family], family_size=12)
        for r, q in zip(family, adjusted, strict=True):
            r["q_bh_12"] = math.exp(q) if q is not None else None
    check("original report cells", 192, len(base_cells))
    check("consumer-only original estimates", 24, len(consumer))
    check("XML sensitivity estimates", 48, len(estimates))
    check("XML sensitivity cells", 384, len(strata))
    save(out / "consumer_replay.tsv", consumer)
    save(out / "xml_sensitivity.tsv", estimates)
    save(out / "xml_strata.tsv", strata)
    return base_cells, consumer


def source_check(root, arms, reports, demo):
    audit = root / "STAGE4_TARGETED_REVISION/fields"
    by_occ = Counter()
    for (label, comp, arm, drug), ids in arms:
        population = "target_ps_spontaneous" if label == "TARGET" else (
            f"pairwise_{label.lower()}_{comp}_{arm}")
        for pid in ids:
            rep = reports[pid]
            qual = rep.xml["qualification"]
            key = (population, rep.archive, rep.occp or "(missing)",
                   "(missing)" if qual == MISSING else qual,
                   "yes" if "HP" in rep.rpsr else "no")
            by_occ[key] += 1
    for rep in reports.values():
        if rep.occp != "HP":
            continue
        for population in ("all_selected_Occp_HP", "all_selected_spontaneous_Occp_HP"):
            if population == "all_selected_spontaneous_Occp_HP" and rep.source != "1":
                continue
            by_occ[population, rep.archive, "HP", rep.xml["qualification"],
                   "yes" if "HP" in rep.rpsr else "no"] += 1
    with (audit / "HP_XML_QUALIFICATION_CROSSTAB.tsv").open(encoding="utf-8") as stream:
        reference = {(r["population"], r["archive_quarter"], r["ascii_demographic_occp_cod"],
                      r["xml_primarysource_qualifications"], r["ascii_rpsr_has_hp"]): int(r["reports"])
                     for r in csv.DictReader(stream, delimiter="\t") if r["archive_quarter"] != "All"}
    check("Stage 4 qualification cross-tab key count", len(reference), len(by_occ))
    check("Stage 4 qualification cross-tab counts", 0,
          sum(by_occ.get(k) != v for k, v in reference.items()))
    with (audit / "HP_ASCII_DEMO_IDENTITY_QA.tsv").open(encoding="utf-8") as stream:
        reference = {(r["archive_quarter"], "raw_DEMO_rows",
                      r["occp_cod"].replace("(missing)", MISSING)): int(r["all_raw_archive_demo_rows"])
                     for r in csv.DictReader(stream, delimiter="\t")}
    check("Stage 4 archive occupation counts", 0, sum(demo.get(k) != v for k, v in reference.items()))


def historical_replay(root, base_cells, consumer):
    from openpyxl import load_workbook
    workbook = load_workbook(root / "JEI_Submission/Supplementary/ESM_2.xlsx",
                             read_only=True, data_only=True)
    def table(sheet):
        rows = workbook[sheet].values
        header = next(rows)
        return [dict(zip(header, row)) for row in rows]

    def key(row):
        return row["population"], row["comparison"], row["pt"].upper()

    reference = {(*key(r), r["reporter_category"], r["quarter"]): r for r in table("S6")}
    check("JEI R5 S6 cells", 192, len(reference))
    fields = (*"abcd", "n_stratum", "n_target_stratum", "n_comparator_stratum",
              "usable", "event_informative")
    check("S6 cell integers and support", 0, sum(
        reference[(*key(r), r["reporter_category"], r["first_receipt_quarter"])][k] != r[k]
        for r in base_cells for k in fields))
    ref_s4 = {key(r): r for r in table("S4") if r["estimation_plan"] == "consumer_quarter"}
    check("S4 consumer-quarter estimates", 24, len(ref_s4))
    errors = []
    for r in consumer:
        old = ref_s4[key(r)]
        if any(old[k] != r[k] for k in "abcd"):
            raise ValueError("Consumer-only aggregate integer mismatch")
        for name in ("selected", "both_arm"):
            for arm in ("target", "comparator"):
                if int(old[f"{name}_{arm}_n"]) != r[f"{name}_{arm}_n"]:
                    raise ValueError("Consumer-only support mismatch")
        for k in (*EFFECTS, "p_cmh", "q_bh_12"):
            value = r[k]
            if value is None or value == "NA":
                if old[k] not in (None, "NA"):
                    raise ValueError("S4 missingness mismatch")
            else:
                errors.append(abs(float(value) / float(old[k]) - 1))
    check("S4 consumer-only estimates, intervals, p and q at display precision", True,
          max(errors) < 1e-7)
    print(f"S4 maximum relative discrepancy={max(errors):.9g}")
    ref_s26 = {(*key(r), r["first_receipt_quarter"]): r for r in table("S26")}
    check("S26 consumer quarter comparisons", 48, len(ref_s26))
    max_diff = 0
    for cell in base_cells:
        if cell["reporter_category"] != "consumer":
            continue
        old = ref_s26[(*key(cell), cell["first_receipt_quarter"])]
        if any(old[k] != cell[k] for k in "abcd"):
            raise ValueError("Consumer quarter cell discrepancy")
        # S26 uses a log-Wald crude interval and its own zero-cell rule.
        correction = int(min(cell[k] for k in "abcd") == 0)
        if correction != old["zero_correction"]:
            raise ValueError("Consumer quarter zero-cell rule discrepancy")
        a, b, c, d = [cell[k] + 0.5 * correction for k in "abcd"]
        theta = a * d / (b * c)
        factor = math.exp(NormalDist().inv_cdf(.975) * math.sqrt(1/a + 1/b + 1/c + 1/d))
        for k, value in zip(("ror", "ci_low", "ci_high"),
                            (theta, theta / factor, theta * factor), strict=True):
            max_diff = max(max_diff, abs(float(old[k]) - value))
    check("S26 quarter-specific crude ROR and CIs", True, max_diff < 1e-9)
    print(f"S26 maximum absolute discrepancy={max_diff:.9g}")
    workbook.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=RUN.parents[1])
    parser.add_argument("--loader", type=Path, help="optional alternative loader module")
    parser.add_argument("--out", type=Path, default=RUN / "results/reporter")
    parser.add_argument("--qa", type=Path, default=RUN / "qa/reporter_checks.tsv")
    parser.add_argument("--skip-history", action="store_true",
                        help="omit comparison with Stage 4 and R5 source tables")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use Python without -O")
    root = args.project_root.resolve()
    if args.out.exists() or args.qa.exists():
        raise SystemExit("Use fresh output and QA paths")
    mod = loader(args.loader or root / LOADER)
    cases, groups, cohorts, events, target = mod.load_cohorts()
    arms = list(clinical_arms(mod, cohorts, target))
    selected = set().union(*(ids for _, ids in arms))
    check("target PS count", 3047, len(target))
    check("target PS and both pairs distinct union", len(selected), len(selected.intersection(cases)))
    reports, keys, raw = records(mod, selected)
    demo = read_ascii(root, reports, raw)
    print("ASCII source checks complete", flush=True)
    xml = read_xml(root, keys)
    for pid in selected:
        rep = reports[pid]
        classify(rep, groups[pid][0])
        if groups[pid][1] != rep.quarter or rep.raw_group != QUAL_GROUP.get(
                OCCUPATION.get(rep.occp), "other_unknown"):
            raise ValueError("Original occupation or receipt quarter mismatch")
    check("study records all report type 1", len(selected),
          sum(reports[pid].source == "1" for pid in selected))
    check("unmodified nonblank occupations", 0, sum(
        reports[pid].occp != "" and reports[pid].raw_group != reports[pid].filled_group
        for pid in selected))
    if not args.skip_history:
        source_check(root, arms, reports, demo)
    args.out.mkdir(parents=True, exist_ok=False)
    archive_summary(args.out, demo, xml)
    audit_groups(args.out, arms, reports)
    base_cells, consumer = effects(mod, args.out, reports, groups, cohorts, events)
    if not args.skip_history:
        historical_replay(root, base_cells, consumer)
    args.qa.parent.mkdir(parents=True, exist_ok=True)
    save(args.qa, QA)
    print(f"PASS {len(QA)} aggregate checks, {len(selected)} unique study records")


if __name__ == "__main__":
    main()
