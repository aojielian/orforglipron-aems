#!/usr/bin/env python3
"""Report-level medication and timing audits for the frozen R6 cohorts.

Inputs are read-only. Only aggregates are written. Run without -O.
The original Stage 1 matcher and Stage 5 cohort loader are reusable dependencies.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import math
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from datetime import date, datetime, timezone
from decimal import Decimal, InvalidOperation
from functools import lru_cache
from pathlib import Path
from statistics import NormalDist, median, quantiles
from zipfile import ZipFile

from lxml import etree


ROOT = Path(__file__).resolve().parents[1]
STAGE5 = Path("stage5_targeted_supplement/run_20261120_132031/analysis_code/stage5_core.py")
DICT_SHA = "296fec161d2bf0dc230f17098996705c3541f3c47f529574ece031d814d2a281"
ROLES = ("PS", "SS", "C", "I")
DRUG_ACTION = {
    "1": "withdrawn", "2": "dose_reduced", "3": "dose_increased",
    "4": "unchanged", "5": "unknown", "6": "not_applicable",
}
ACTION_UNLINKED = "ambiguous_or_unavailable_target_xml_node"
DURATION_CODE = ("YR", "MON", "WK", "DAY", "HR", "MIN", "SEC")
FREQUENCY_CODE = (
    "1X", "BID", "BIW", "HS", "PRN", "Q12H", "Q2H", "Q3H", "Q3W",
    "Q4H", "Q5H", "Q6H", "Q8H", "QD", "QH", "QID", "QM", "QOD", "QOW",
    "QW", "TID", "TIW",
)
GI = ("NAUSEA", "CONSTIPATION", "VOMITING", "DIARRHOEA")
INCRETIN_CLASSES = ("incretin_agonist", "dpp4_inhibitor")
TREATMENT_CLASSES = ("antiemetic", "prokinetic", "antidiarrhoeal", "bowel_agent")
MISSING_INGREDIENT = {
    "", "UNKNOWN", "UNKNOWN DRUG", "UNSPECIFIED", "DRUG", "NOT REPORTED",
    "NOS", "N A", "PRODUCT UNKNOWN", "MULTIPLE DRUGS", "UNIDENTIFIED DRUG",
}
HISTORY_TAGS = (
    "patientmedicalhistory", "patientmedicalhistoryepisode", "patientpastdrugtherapy",
    "patientdrughistory", "pastdrugtherapy", "drughistory", "medicationhistory",
    "patientdrugname", "drugtherapyswitch", "drugswitch", "drugactiondate",
)


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write_tsv(out, name, rows):
    rows = list(rows)
    assert rows, name
    with (out / (name + ".tsv")).open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: "NA" if v is None else v for key, v in row.items()})


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def percent(n, total):
    return round(100 * n / total, 6) if total else None


def metric(key, n, total):
    assert 0 <= n <= total, key
    return {**key, "n": n, "N": total, "pct": percent(n, total)}


def summarize(values):
    q1, q3 = None, None
    if len(values) >= 2:
        q1, _, q3 = quantiles(values, n=4, method="inclusive")
    return dict(median=median(values) if values else None, q1=q1, q3=q3,
                minimum=min(values, default=None), maximum=max(values, default=None))


@lru_cache(maxsize=100000)
def exact_date(raw):
    if len(raw) != 8 or not raw.isascii() or not raw.isdecimal():
        return None
    try:
        return date.fromisoformat(raw)
    except ValueError:
        return None


def date_quality(raw):
    if not raw:
        return "missing"
    if exact_date(raw):
        return "exact"
    if len(raw) in (4, 6) and raw.isascii() and raw.isdecimal():
        if exact_date(raw + ("0101" if len(raw) == 4 else "01")):
            return "year_only" if len(raw) == 4 else "year_month"
    return "invalid"


def positive_amount(value):
    try:
        number = Decimal(value)
    except InvalidOperation:
        return None
    if number.is_finite() and 0 < number < Decimal("1e9"):
        return number.normalize()
    return None


def dose_pair(row):
    # Stage 3 keeps any parseable unit string. A parsed pair is a recorded amount.
    value = positive_amount(row.amount)
    if value is None or not re.fullmatch(r"[A-Z0-9/%* .()-]{1,18}", row.unit):
        return None
    return value, row.unit


def duration_pair(course):
    amount = positive_amount(course.duration)
    if amount is None or course.unit not in DURATION_CODE:
        return None
    return amount, course.unit


@dataclass(frozen=True, slots=True)
class Drug:
    seq: str
    role: str
    name: str
    ingredient: str
    molecules: frozenset
    amount: str
    unit: str
    verbatim: bool
    frequency: str
    form: str
    route: str
    cumulative: str
    cumulative_unit: str


@dataclass(frozen=True, slots=True)
class Course:
    seq: str
    start: str
    end: str
    duration: str
    unit: str


@dataclass(slots=True)
class Report:
    archive: str
    case: int
    version: int
    received: str
    updated: str
    event: str
    index: str
    drugs: list = field(default_factory=list)
    therapy: list = field(default_factory=list)
    indications: dict = field(default_factory=lambda: defaultdict(set))
    xml_action: str = ACTION_UNLINKED
    xml_link: str = "unavailable"
    xml_suspects: int = 0
    xml_history: set = field(default_factory=set)
    reaction_dates: set = field(default_factory=set)
    xml_ambiguous_action: bool = False
    alternative: Report | None = None

    def by_arm(self):
        yield self
        if self.alternative is not None:
            yield self.alternative


class MedicationList:
    """Controlled terms only. Never emit source product names or free text."""
    def __init__(self, path, normalize):
        assert sha(path) == DICT_SHA, "Supplemental medication dictionary differs from the dated plan"
        self.normalize = normalize
        self.classes = {}
        self.alias = defaultdict(set)
        for row in read_tsv(path):
            ingredient = row["ingredient"]
            assert ingredient not in self.classes
            self.classes[ingredient] = row["class"]
            for alias in row["aliases"].split("|"):
                self.alias[normalize(alias)].add(ingredient)
        words = sorted(self.alias, key=lambda x: (-len(x), x))
        self.pattern = re.compile(r"(?<!\w)(?:" + "|".join(map(re.escape, words)) + r")(?!\w)")

    @lru_cache(maxsize=100000)
    def lookup(self, raw):
        return frozenset(ingredient for alias in self.pattern.findall(self.normalize(raw))
                         for ingredient in self.alias[alias])

    def identify(self, drug, study_molecules):
        active = self.lookup(drug.ingredient)
        name = self.lookup(drug.name)
        # The three study molecules are accepted only under the frozen matcher.
        study = set(study_molecules) & drug.molecules
        labels = (set(active | name) - set(study_molecules)) | study
        # A brand-only combination can contribute multiple ingredients.
        return labels, active, name


def cohort_sets(m, cases, groups, cohorts, target, forms):
    sema, tirz = m.PAIR
    us = {pid for pid, row in cases.items() if row[4] == "US"}
    q3 = {pid for pid, key in groups.items() if key[1] == "Q3"}
    populations = {}
    for short, drug in (("SEMA", sema), ("TIRZ", tirz)):
        for label, population in zip(("ALL", "WM"), m.BASE, strict=True):
            pair = cohorts[population, drug]
            populations[f"{label}_{short}"] = (drug, pair)
            populations[f"US_{label}_{short}"] = (drug, tuple(arm & us for arm in pair))
    for label, population in zip(("ALL", "WM"), m.BASE, strict=True):
        t, c = cohorts[population, sema]
        for route, form in zip(("ORAL", "INJECTABLE"), m.FORM[:2], strict=True):
            comparator = {pid for pid in c if forms[pid] == form}
            populations[f"ROUTE_{label}_{route}"] = (sema, (t, comparator))
            if label == "WM":
                populations[f"US_WM_{route}"] = (sema, (t & us, comparator & us))
                if route == "ORAL":
                    populations["Q3_US_WM_ORAL"] = (sema, (t & us & q3, comparator & us & q3))
    assert len(populations) == 15
    assert tuple(map(len, populations["US_WM_SEMA"][1])) == (2311, 6733)
    assert tuple(map(len, populations["ROUTE_WM_ORAL"][1])) == (2322, 1419)
    assert len(populations["US_WM_ORAL"][1][0]) == 2311
    assert len(populations["US_WM_ORAL"][1][1]) <= 1419
    index = {pid: {m.TARGET} for pid in target}
    for drug in m.PAIR:
        for pid in cohorts[m.BASE[0], drug][1]:
            index.setdefault(pid, set()).add(drug)
    for drug, (t, c) in populations.values():
        assert not t & c and t <= target and c <= cohorts[m.BASE[0], drug][1]
    return populations, index


def prepare(m, index):
    reports = {}
    drug_rows = defaultdict(Counter)
    therapy_rows = defaultdict(set)
    with m.open_db() as db:
        db.execute("PRAGMA temp_store=MEMORY")
        db.execute("CREATE TEMP TABLE selected(pid INTEGER PRIMARY KEY)")
        db.executemany("INSERT INTO selected VALUES (?)", ((pid,) for pid in index))
        for pid, q, cid, v, init, fda, event, source, link in db.execute("""
          SELECT c.pid,c.quarter,c.caseid,c.version,c.init_fda_dt,c.fda_dt,c.event_dt,
                 s.reporttype,s.status
          FROM selected JOIN cases c USING(pid) JOIN source s USING(pid)
        """):
            assert source == "1" and link == "linked_exact" and exact_date(init)
            assert pid not in reports
            study_drugs = sorted(index[pid])
            assert len(study_drugs) in (1, 2)
            rep = Report(q, cid, v, init, fda, event, study_drugs[0])
            if len(study_drugs) == 2:
                # The two independently defined comparator arms can share a report.
                # Retain both index drugs and reuse the same source rows.
                rep.alternative = replace(rep, index=study_drugs[1])
            reports[pid] = rep
        for pid, seq, role, name, active, mol in db.execute("""
          SELECT pid,seq,role,drugname,prod_ai,molecule FROM selected JOIN drug USING(pid)
        """):
            drug_rows[pid][seq, role, name, active, mol] += 1
        for pid, seq, start in db.execute("""
          SELECT pid,seq,start_dt FROM selected JOIN ther USING(pid)
        """):
            therapy_rows[pid].add((seq, start))
        for pid, seq, pt in db.execute("""
          SELECT pid,seq,pt FROM selected JOIN indi USING(pid)
        """):
            reports[pid].indications[seq].add(pt)
    assert set(reports) == set(index)
    return reports, drug_rows, therapy_rows


def read_ascii(raw, reports, expected_drugs, expected_therapy, matcher):
    rows = []
    demo_seen = set()
    for q in (2, 3):
        quarter = f"2026Q{q}"
        with ZipFile(raw / "ascii" / f"faers_ascii_2026q{q}.zip") as archive:
            for kind in ("DEMO", "DRUG", "THER"):
                member = f"ASCII/{kind}26Q{q}.txt"
                with archive.open(member) as stream:
                    header = next(stream).decode("utf-8-sig").strip().lower().split("$")
                    assert len(header) == len(set(header))
                    pid_field, case_field = header.index("primaryid"), header.index("caseid")
                    selected_rows = 0
                    for total, line in enumerate(stream, 1):
                        fields = line.decode("utf-8").rstrip("\r\n").split("$")
                        assert len(fields) == len(header), (member, total, "width mismatch")
                        pid = int(fields[pid_field])
                        rep = reports.get(pid)
                        if rep is None or rep.archive != quarter:
                            continue
                        assert int(fields[case_field]) == rep.case, "ASCII report identity mismatch"
                        selected_rows += 1
                        record = {k: v.strip() for k, v in zip(header, fields, strict=True)}
                        if kind == "DEMO":
                            assert pid not in demo_seen
                            demo_seen.add(pid)
                            assert (int(record["caseversion"]), record["init_fda_dt"],
                                    record["fda_dt"], record["event_dt"]) == (
                                    rep.version, rep.received, rep.updated, rep.event)
                        elif kind == "DRUG":
                            seq, role = record["drug_seq"], record["role_cod"].upper()
                            name, active = record["drugname"], record["prod_ai"]
                            identified, _, _ = matcher.identify(name, active)
                            molecules = frozenset(mol for mol, _, _ in identified)
                            for mol in molecules:
                                expected_drugs[pid][seq, role, name, active, mol] -= 1
                            rep.drugs.append(Drug(
                                seq, role, name, active, molecules, record["dose_amt"],
                                record["dose_unit"].upper(), bool(record["dose_vbm"]),
                                record["dose_freq"].upper(), record["dose_form"].upper(),
                                record["route"].upper(), record["cum_dose_chr"],
                                record["cum_dose_unit"].upper(),
                            ))
                        else:
                            rep.therapy.append(Course(
                                record["dsg_drug_seq"].upper(), record["start_dt"].upper(),
                                record["end_dt"].upper(), record["dur"], record["dur_cod"].upper(),
                            ))
                    rows.append(dict(archive=quarter, member=member, total_rows=total,
                                     selected_rows=selected_rows, status="PASS"))
    assert demo_seen == set(reports)
    assert all(not any(counts.values()) for counts in expected_drugs.values()), "DRUG differs from frozen mapping"
    for pid, rep in reports.items():
        assert { (c.seq, c.start) for c in rep.therapy } == expected_therapy[pid], "THER differs from frozen rows"
        for arm in rep.by_arm():
            assert any(arm.index in d.molecules and d.role == "PS" for d in rep.drugs)
    return rows


def leaf(node, tag):
    return (node.findtext(tag) or "").strip()


def xml_values(node, tag):
    return {value for child in node.findall(tag) if (value := (child.text or "").strip())}


def link_action(node, rep, matcher):
    found = []
    for drug in node.findall("./patient/drug"):
        if leaf(drug, "drugcharacterization") != "1":
            continue
        name = leaf(drug, "medicinalproduct")
        active = leaf(drug, "activesubstance/activesubstancename")
        identities, _, _ = matcher.identify(name, active)
        if any(mol == rep.index for mol, _, _ in identities):
            found.append(drug)
    rep.xml_suspects = len(found)
    has_ss = any(d.role == "SS" and rep.index in d.molecules for d in rep.drugs)
    if len(found) == 1 and not has_ss:
        rep.xml_link = "unique_suspect_no_ascii_ss"
        values = xml_values(found[0], "actiondrug")
        if len(values) == 1:
            rep.xml_action = DRUG_ACTION.get(next(iter(values)), "other_invalid")
        else:
            rep.xml_action = "conflicting_values" if values else "missing"
    else:
        rep.xml_link = "no_matched_suspect" if not found else (
            "multiple_suspects" if len(found) > 1 else "ascii_same_molecule_ss")
        rep.xml_ambiguous_action = any(xml_values(d, "actiondrug") for d in found)
    for rx in node.findall("./patient/reaction"):
        if xml_values(rx, "reactionstartdate") or xml_values(rx, "reactionenddate"):
            rep.reaction_dates.add(leaf(rx, "reactionmeddrapt").upper())
    tags = {x.tag for x in node.iter() if isinstance(x.tag, str)}
    rep.xml_history = tags & set(HISTORY_TAGS)


def read_xml(raw, reports, matcher):
    keys = {(rep.archive, rep.case, rep.version): rep for rep in reports.values()}
    assert len(keys) == len(reports)
    selected = set()
    audit = []
    for q in (2, 3):
        quarter = f"2026Q{q}"
        with ZipFile(raw / "xml" / f"faers_xml_2026q{q}.zip") as archive:
            for member in sorted(p for p in archive.namelist() if p.lower().endswith(".xml")):
                n = hits = 0
                with archive.open(member) as stream:
                    parser = etree.iterparse(
                        stream, events=("end",), tag="{*}safetyreport",
                        load_dtd=False, no_network=True, resolve_entities=False, recover=False,
                    )
                    for _, node in parser:
                        n += 1
                        case, version = leaf(node, "safetyreportid"), leaf(node, "safetyreportversion")
                        if case.isascii() and case.isdecimal() and version.isascii() and version.isdecimal():
                            key = (quarter, int(case), int(version))
                            rep = keys.get(key)
                            if rep is not None:
                                assert key not in selected, "Multiple matching XML reports"
                                assert (leaf(node, "reporttype"), leaf(node, "receivedate"),
                                        leaf(node, "receiptdate")) == ("1", rep.received, rep.updated)
                                selected.add(key)
                                hits += 1
                                for arm in rep.by_arm():
                                    link_action(node, arm, matcher)
                        node.clear()
                        parent = node.getparent()
                        while node.getprevious() is not None:
                            del parent[0]
                audit.append(dict(archive=quarter, member=member, total_rows=n,
                                  selected_rows=hits, status="PASS"))
                print("XML", quarter, member, "matched reports", hits, flush=True)
    assert selected == set(keys), "Incomplete XML linkage"
    return audit


@dataclass(slots=True)
class Features:
    fields: dict = field(default_factory=dict)
    flags: set = field(default_factory=set)
    counts: dict = field(default_factory=dict)
    labels: set = field(default_factory=set)
    classes: set = field(default_factory=set)
    chronology: set = field(default_factory=set)
    prior: dict = field(default_factory=dict)
    lag: int | None = None
    lag_status: str = "missing"
    completed_days: int | None = None
    duration: tuple | None = None
    dose: tuple | None = None
    dose_change: str = "no_evaluable_ordered_doses"
    action: str = "missing"
    xml_link: str = "unavailable"
    frequency: str = "missing"

    def mark(self, flag, check):
        if check:
            self.flags.add(flag)


def field_status(values, validator, ambiguous=False):
    nonblank = {v for v in values if v}
    if not nonblank:
        return "missing"
    if len(nonblank) > 1 or ambiguous:
        return "conflict"
    return "valid" if validator(next(iter(nonblank))) else "indeterminate"


def collect_timing(rep, f, own, courses, by_sequence):
    starts = {(c.seq, c.start) for c in courses}
    distinct_courses = set(courses)
    exact_starts = {exact_date(v) for _, v in starts if exact_date(v)}
    event = exact_date(rep.event)
    receipt = exact_date(rep.received)
    linked = {d.seq for d in rep.drugs if d.seq}
    own_seq = {d.seq for d in own if d.seq}
    invalid_seq = any(not d.seq for d in own) or any(
        len({(d.name, d.ingredient) for d in by_sequence[seq]}) > 1 for seq in own_seq)
    f.counts.update(index_PS_rows=len(own), index_PS_sequences=len(own_seq),
                    index_THER_rows=len(courses), index_distinct_courses=len(distinct_courses))
    f.mark("multiple_index_PS_rows", len(own) > 1)
    f.mark("multiple_index_PS_sequences", len(own_seq) > 1)
    f.mark("index_missing_or_ambiguous_sequence", invalid_seq)
    f.mark("any_index_THER", courses)
    f.mark("multiple_index_THER_rows", len(courses) > 1)
    f.mark("multiple_distinct_index_courses", len(distinct_courses) > 1)
    f.mark("multiple_index_sequence_start_records", len(starts) > 1)
    f.mark("multiple_exact_index_starts", len(exact_starts) > 1)
    f.mark("index_course_duplicate_rows", len(courses) > len(distinct_courses))
    f.mark("unlinked_THER_sequence", any(c.seq not in linked for c in rep.therapy))
    for kind, raw in (("event_date", [rep.event]), ("index_start", [c.start for c in courses]),
                      ("index_end", [c.end for c in courses])):
        qualities = {date_quality(v) for v in raw} or {"missing"}
        for quality in qualities:
            f.flags.add(f"{kind}_{quality}")
        f.fields[kind] = field_status(
            raw, exact_date, ambiguous=kind.startswith("index") and (
                invalid_seq or (kind == "index_start" and len(starts) > 1)))
    other = [c for c in rep.therapy if c.seq not in own_seq and c.seq in linked]
    other_exact = [exact_date(c.start) for c in other if exact_date(c.start)]
    f.mark("other_drug_start_exact", other_exact)
    f.mark("other_drug_start_exact_without_index_start", other_exact and not exact_starts)
    f.mark("other_drug_start_only_no_index_THER", other_exact and not courses)
    f.mark("event_after_receipt_any", event and event > receipt)
    f.mark("any_negative_index_lag", event and any(s > event for s in exact_starts))
    f.mark("any_index_start_after_receipt", any(s > receipt for s in exact_starts))
    f.mark("index_end_before_start", any(exact_date(c.start) and exact_date(c.end)
                                         and exact_date(c.end) < exact_date(c.start) for c in courses))
    f.mark("index_end_after_receipt", any(exact_date(c.end) and exact_date(c.end) > receipt for c in courses))
    # The order of these exclusions mirrors the historical Stage 3 algorithm.
    if not event:
        reason = "missing_or_partial_event_date"
    elif not exact_starts:
        reason = "missing_or_partial_start_date"
    elif len(starts) != 1:
        reason = "ambiguous_multiple_start_values"
    elif event > receipt:
        reason = "event_after_first_receipt"
    elif next(iter(exact_starts)) > event:
        reason = "negative_interval"
    else:
        reason = "valid_pair"
        f.lag = (event - next(iter(exact_starts))).days
        f.mark("zero_day_lag", f.lag == 0)
    f.lag_status = reason
    f.mark("ambiguous_multiple_start_values_with_two_distinct_exact_dates",
           reason == "ambiguous_multiple_start_values" and len(starts) == len(exact_starts) == 2)
    if reason == "valid_pair":
        f.fields["start_to_event"] = "valid"
    elif reason == "ambiguous_multiple_start_values":
        f.fields["start_to_event"] = "conflict"
    elif not rep.event or not any(c.start for c in courses):
        f.fields["start_to_event"] = "missing"
    else:
        f.fields["start_to_event"] = "indeterminate"
    f.mark("valid_pair_multiple_exact_course_records", f.lag is not None and len(distinct_courses) > 1)
    if len(distinct_courses) == 1 and not invalid_seq:
        course = next(iter(distinct_courses))
        started, ended = exact_date(course.start), exact_date(course.end)
        if started and ended and started <= ended <= receipt:
            f.completed_days = (ended - started).days
    if f.completed_days is not None:
        f.fields["start_to_stop"] = "valid"
    elif len(distinct_courses) > 1 or invalid_seq:
        f.fields["start_to_stop"] = "conflict"
    elif not any(c.start and c.end for c in courses):
        f.fields["start_to_stop"] = "missing"
    else:
        f.fields["start_to_stop"] = "indeterminate"
    durations = {duration_pair(c) for c in courses} - {None}
    f.mark("duration_value_present", any(c.duration for c in courses))
    f.mark("duration_unit_present", any(c.unit for c in courses))
    f.mark("duration_any_parsed", durations)
    if len(durations) > 1 or (durations and (len(distinct_courses) > 1 or invalid_seq)):
        f.fields["reported_duration"] = "conflict"
    elif durations:
        f.fields["reported_duration"] = "valid"
        f.duration = next(iter(durations))
    elif any(c.duration or c.unit for c in courses):
        f.fields["reported_duration"] = "indeterminate"
    else:
        f.fields["reported_duration"] = "missing"
    if f.duration and f.duration[1] == "DAY" and f.completed_days is not None:
        f.flags.add("duration_in_days_and_valid_dates")
        f.mark("duration_day_matches_elapsed_days", f.duration[0] == f.completed_days)
    if not invalid_seq and own_seq and {seq for seq, _ in starts} == own_seq:
        if all(exact_date(v) and exact_date(v) <= receipt for _, v in starts):
            return min(exact_starts)
    return None


def ordered_doses(rep, own, courses, normalize):
    """A dated higher amount is identifiable only with linked non-overlapping courses."""
    sequences = {d.seq for d in own}
    if len(sequences) < 2:
        return "single_PS_sequence"
    event, receipt = exact_date(rep.event), exact_date(rep.received)
    if not event or event > receipt:
        return "event_date_unusable"
    episodes = []
    for seq in sequences:
        drugs = [d for d in own if d.seq == seq]
        linked = {c for c in courses if c.seq == seq}
        if not seq or len(linked) != 1:
            return "ambiguous_course"
        settings = {(normalize(d.name), normalize(d.form), normalize(d.route), d.frequency, dose_pair(d))
                    for d in drugs}
        if len(settings) != 1:
            return "multiple_dose_settings"
        name, form, route, frequency, amount = next(iter(settings))
        if not name or not form or not route or frequency not in FREQUENCY_CODE or not amount or amount[1] != "MG":
            return "dose_or_frequency_not_comparable"
        course = next(iter(linked))
        start, end = exact_date(course.start), exact_date(course.end)
        if not start or not end or not start <= end < event:
            return "dates_not_eligible"
        episodes.append((start, end, amount[0], (name, form, route, frequency)))
    episodes.sort()
    if len({e[3] for e in episodes}) != 1:
        return "dose_or_frequency_not_comparable"
    if any(left[1] >= right[0] for left, right in zip(episodes, episodes[1:])):
        return "overlap_or_tie"
    if any(left[2] < right[2] for left, right in zip(episodes, episodes[1:])):
        return "higher_amount_before_event"
    return "assessable_no_higher_amount"


def collect_dose(rep, f, own, courses, normalize):
    amounts = {dose_pair(d) for d in own} - {None}
    raw = {d.amount for d in own if d.amount}
    units = {d.unit for d in own if d.unit}
    freq = {d.frequency for d in own if d.frequency}
    f.mark("index_dose_amt_nonblank", raw)
    f.mark("index_dose_unit_nonblank", units)
    f.mark("index_dose_amount_multiple_values", len(raw) > 1)
    f.mark("index_dose_unit_multiple_values", len(units) > 1)
    f.mark("index_verbatim_dose_nonblank", any(d.verbatim for d in own))
    f.mark("index_dose_any_nonblank", raw or any(d.verbatim for d in own))
    f.mark("index_dose_parsed_any", amounts)
    f.mark("index_dose_parsed_multiple_values", len(amounts) > 1)
    f.mark("index_cumulative_dose_nonblank", any(d.cumulative for d in own))
    f.mark("index_cumulative_dose_pair", any(positive_amount(d.cumulative) and d.cumulative_unit for d in own))
    f.mark("index_dose_frequency_nonblank", freq)
    f.mark("index_dose_form_nonblank", any(d.form for d in own))
    f.mark("index_route_nonblank", any(d.route for d in own))
    f.fields["dose_frequency"] = field_status(freq, lambda x: x in FREQUENCY_CODE)
    if len(freq) == 1 and next(iter(freq)) in FREQUENCY_CODE:
        f.frequency = next(iter(freq))
    else:
        f.frequency = f.fields["dose_frequency"]
    if len(amounts) > 1:
        f.fields["dose_amount_unit"] = "conflict"
    elif amounts:
        f.fields["dose_amount_unit"] = "valid"
        f.dose = next(iter(amounts))
    elif raw or units or any(d.verbatim for d in own):
        f.fields["dose_amount_unit"] = "indeterminate"
    else:
        f.fields["dose_amount_unit"] = "missing"
    f.action = rep.xml_action
    f.xml_link = rep.xml_link
    f.mark("XML_unique_suspect_no_ASCII_SS", rep.xml_link == "unique_suspect_no_ascii_ss")
    f.mark("XML_action_on_ambiguous_suspect", rep.xml_ambiguous_action)
    f.mark("XML_multiple_index_suspect_nodes", rep.xml_suspects > 1)
    f.mark("XML_any_reaction_date", rep.reaction_dates)
    f.mark("XML_any_history_tag", rep.xml_history)
    for tag in rep.xml_history:
        f.flags.add("XML_" + tag)
    for pt in GI:
        f.mark("XML_reaction_date_" + pt, pt in rep.reaction_dates)
    if f.action in ("withdrawn", "dose_reduced", "dose_increased", "unchanged"):
        f.fields["drug_action"] = "valid"
    elif f.action == "missing":
        f.fields["drug_action"] = "missing"
    elif f.action == "conflicting_values" or rep.xml_link == "multiple_suspects":
        f.fields["drug_action"] = "conflict"
    else:
        f.fields["drug_action"] = "indeterminate"
    f.mark("reported_dose_increase_action", f.action == "dose_increased")
    f.mark("dose_increase_action_without_date", f.action == "dose_increased" and "drugactiondate" not in rep.xml_history)
    f.dose_change = ordered_doses(rep, own, courses, normalize)
    if f.dose_change in ("higher_amount_before_event", "assessable_no_higher_amount"):
        f.fields["pre_event_dose_change"] = "valid"
    elif "index_dose_any_nonblank" not in f.flags and f.action == "missing":
        f.fields["pre_event_dose_change"] = "missing"
    elif f.dose_change == "multiple_dose_settings" or len(amounts) > 1:
        f.fields["pre_event_dose_change"] = "conflict"
    else:
        f.fields["pre_event_dose_change"] = "indeterminate"


def ordering(courses, event, received, index_date, ambiguous):
    if ambiguous:
        return "ambiguous_drug_sequence", "ambiguous_drug_sequence"
    if not courses:
        return "no_THER_record", "no_THER_record"
    starts = [exact_date(c.start) for c in courses]
    if any(not start for start in starts):
        return "start_missing_partial_or_invalid", "start_missing_partial_or_invalid"
    if any(s > received for s in starts):
        return "start_after_receipt", "start_after_receipt"
    if any(exact_date(c.end) and exact_date(c.end) < exact_date(c.start) for c in courses):
        return "end_before_start", "end_before_start"
    before = "event_date_unusable"
    if event and event <= received:
        relations = {"before_event" if start < event else "same_day_as_event" if start == event
                     else "after_event" for start in starts}
        before = next(iter(relations)) if len(relations) == 1 else "mixed_dates"
    if not index_date:
        return before, "index_start_unavailable"
    if any(exact_date(c.end) and exact_date(c.end) < index_date for c in courses):
        if any(exact_date(c.end) and exact_date(c.start) <= exact_date(c.end) < index_date
               for c in courses):
            return before, "completed_before_index"
    if any(start < index_date for start in starts):
        if any(exact_date(c.start) < index_date and exact_date(c.end)
               and exact_date(c.end) >= index_date for c in courses):
            return before, "overlapping_course"
        return before, "earlier_start_end_unresolved"
    if any(start == index_date for start in starts):
        return before, "same_day_as_index"
    return before, "after_index_start"


def prior_status(observations):
    if not observations:
        return "no_relevant_record"
    if "completed_before_index" in observations:
        return "completed_before_index"
    if "overlapping_course" in observations:
        return "earlier_start_overlapping_course"
    if "earlier_start_end_unresolved" in observations:
        return "earlier_start_end_unresolved"
    if observations <= {"same_day_as_index", "after_index_start"}:
        return "same_day_or_later_only"
    if observations == {"nonadministration_or_unknown_role"}:
        return "nonadministration_or_unknown_role"
    if observations & {"ambiguous_drug_sequence", "end_before_start", "start_after_receipt"}:
        return "conflicting_or_invalid_dates"
    return "co_mention_order_unknown"


def collect_other(rep, f, dictionary, study_molecules, index_start, by_sequence):
    other = [d for d in rep.drugs if rep.index not in d.molecules]
    record_counts = Counter(d.role for d in other)
    f.counts.update(other_DRUG_rows=len(other),
                    other_distinct_sequences=len({d.seq for d in other if d.seq}),
                    other_C_distinct_sequences=len({d.seq for d in other if d.seq and d.role == "C"}))
    f.mark("other_any_role", other)
    f.mark("other_any_PS_SS_C_I", any(d.role in ROLES for d in other))
    for role in (*ROLES, "DN"):
        f.mark("other_" + role, record_counts[role] > 0)
    f.mark("other_unknown_role", any(d.role not in (*ROLES, "DN") for d in other))
    f.mark("other_missing_sequence", any(not d.seq for d in other))
    f.mark("other_ingredient_present", any(d.ingredient for d in other))
    f.mark("other_ingredient_blank", any(not d.ingredient for d in other))
    f.mark("other_C_ingredient_present", any(d.role == "C" and d.ingredient for d in other))
    f.mark("other_C_ingredient_blank", any(d.role == "C" and not d.ingredient for d in other))
    f.mark("other_C_unresolved", any(d.role == "C" and dictionary.normalize(d.ingredient)
                                    in MISSING_INGREDIENT for d in other))
    admin = [d for d in other if d.role in ROLES]
    for scope, records in (("other_drug", admin), ("concomitant_C", [d for d in admin if d.role == "C"])):
        if not records and not other:
            f.fields[scope] = "missing"
        elif not records:
            f.fields[scope] = "indeterminate"
        elif any(not d.seq or len({(x.name, x.ingredient) for x in by_sequence[d.seq]}) > 1
                 for d in records):
            f.fields[scope] = "conflict"
        else:
            f.fields[scope] = "valid"
    course_map = defaultdict(list)
    for course in rep.therapy:
        course_map[course.seq].append(course)
    observations = defaultdict(set)
    for d in other:
        labels, active, product = dictionary.identify(d, study_molecules)
        role = d.role if d.role in (*ROLES, "DN") else "UNKNOWN"
        # Stage 3's original ingredient-presence check includes source components.
        # Its free text is used only for the presence flag.
        normalized = {dictionary.normalize(part) for part in d.ingredient.split(chr(92))}
        reported = {part for part in normalized if part and len(part) <= 100 and
                    part not in {"UNKNOWN", "UNKNOWN DRUG", "UNSPECIFIED", "DRUG",
                                 "NOT REPORTED", "NOS", "N A"} and
                    not re.search(r"\d{7,}", part) and re.search(r"[A-Z]", part)}
        identified = bool(set(study_molecules) & d.molecules or reported)
        f.mark("other_ingredient_Stage3_identified", identified)
        f.mark("other_ingredient_Stage3_unresolved", not identified)
        f.mark("other_C_ingredient_Stage3_identified", role == "C" and identified)
        f.mark("other_C_ingredient_Stage3_unresolved", role == "C" and not identified)
        if not labels:
            f.mark("other_unmapped_dictionary", True)
            f.mark("other_C_unmapped_dictionary", role == "C")
        f.mark("other_product_name_only_match", labels and not active and product)
        f.mark("other_C_name_only_match", role == "C" and labels and not active and product)
        f.mark("other_ingredient_dictionary_match", active)
        f.mark("other_C_ingredient_dictionary_match", role == "C" and active)
        if labels and d.role in ROLES:
            f.flags.add("other_controlled_ingredient")
            f.mark("other_C_controlled_ingredient", role == "C")
        ambiguous = not d.seq or len({(x.name, x.ingredient) for x in by_sequence[d.seq]}) != 1
        event_order, prior_order = ordering(
            course_map[d.seq], exact_date(rep.event), exact_date(rep.received), index_start, ambiguous)
        if role not in ROLES:
            event_order = prior_order = "nonadministration_or_unknown_role"
        classes = {dictionary.classes[v] for v in labels}
        if role in ROLES:
            f.chronology.add(("all_other_products", role, event_order))
            f.mark("other_C_start_before_event", role == "C" and event_order == "before_event")
            f.mark("other_C_start_after_event", role == "C" and event_order == "after_event")
            f.mark("other_C_start_on_event", role == "C" and event_order == "same_day_as_event")
        for label in labels:
            f.labels.add((label, role))
        for category in classes:
            f.classes.add((category, role))
            f.chronology.add((category, role, event_order))
            if category in INCRETIN_CLASSES:
                observations[category].add(prior_order)
                observations["any_incretin"].add(prior_order)
            if category in TREATMENT_CLASSES and role in ROLES:
                f.flags.add("GI_treatment_class_recorded")
                f.mark("GI_treatment_class_after_event", event_order == "after_event")
                f.mark("GI_treatment_class_before_event", event_order == "before_event")
                f.mark("GI_treatment_class_order_unknown",
                       event_order not in ("after_event", "before_event", "same_day_as_event"))
                linked_symptom = bool(rep.indications.get(d.seq, set()) & set(GI)) and not ambiguous
                f.mark("GI_treatment_class_own_symptom_indication", linked_symptom)
                f.mark("GI_treatment_class_own_symptom_indication_after_event",
                       linked_symptom and event_order == "after_event")
            if category not in (*INCRETIN_CLASSES, "other") and role in ROLES:
                f.flags.add("selected_GI_class_recorded")
                f.mark("selected_GI_class_C_recorded", role == "C")
                f.mark("selected_GI_class_after_event", event_order == "after_event")
                f.mark("selected_GI_class_before_event", event_order == "before_event")
        if not labels and role in ROLES:
            f.chronology.add(("unmapped", role, event_order))
    for category in (*INCRETIN_CLASSES, "any_incretin"):
        status = prior_status(observations[category])
        f.prior[category] = status
        if status == "completed_before_index":
            f.fields[category + "_prior"] = "valid"
        elif status == "no_relevant_record":
            f.fields[category + "_prior"] = "missing"
        elif status == "conflicting_or_invalid_dates":
            f.fields[category + "_prior"] = "conflict"
        else:
            f.fields[category + "_prior"] = "indeterminate"
    f.mark("any_incretin_comention", observations["any_incretin"])
    f.mark("any_incretin_completed_course_before_index", f.prior["any_incretin"] == "completed_before_index")
    f.mark("any_incretin_start_before_index", f.prior["any_incretin"] in (
        "completed_before_index", "earlier_start_overlapping_course", "earlier_start_end_unresolved"))
    f.mark("any_incretin_switch_tag", bool(rep.xml_history & {"drugtherapyswitch", "drugswitch"}))
    f.fields["switch"] = "indeterminate" if observations["any_incretin"] else "missing"
    f.counts.update(other_controlled_ingredients=len({label for label, role in f.labels if role in ROLES}),
                    other_C_controlled_ingredients=len({label for label, role in f.labels if role == "C"}))
    assert f.counts["other_C_distinct_sequences"] <= f.counts["other_distinct_sequences"]
    assert "selected_GI_class_C_recorded" not in f.flags or "other_C_controlled_ingredient" in f.flags
    assert "other_C_controlled_ingredient" not in f.flags or "other_C" in f.flags


def features(rep, dictionary, study_molecules):
    f = Features()
    by_sequence = defaultdict(list)
    for d in rep.drugs:
        by_sequence[d.seq].append(d)
    own = [d for d in rep.drugs if d.role == "PS" and rep.index in d.molecules]
    seq = {d.seq for d in own if d.seq}
    courses = [c for c in rep.therapy if c.seq in seq]
    index_start = collect_timing(rep, f, own, courses, by_sequence)
    collect_dose(rep, f, own, courses, dictionary.normalize)
    collect_other(rep, f, dictionary, study_molecules, index_start, by_sequence)
    f.mark("index_start_date_evaluable_for_chronology", index_start is not None)
    f.mark("index_WM_link_available", any(rep.indications.get(s, set()) &
                                          {"OBESITY", "OVERWEIGHT", "WEIGHT CONTROL",
                                           "WEIGHT MANAGEMENT", "MORBID OBESITY"} for s in seq))
    assert f.counts["index_PS_sequences"] == 1 and "index_missing_or_ambiguous_sequence" not in f.flags
    assert f.counts["index_PS_rows"] >= 1
    assert f.fields["start_to_event"] == "valid" or f.lag is None
    return f


def split_groups(m, populations, target):
    yield "TARGET_PS", "target", m.TARGET, target
    for analysis, (drug, pair) in populations.items():
        for arm, molecule, ids in zip(("target", "comparator"), (m.TARGET, drug), pair, strict=True):
            yield analysis, arm, molecule, ids


def coverage_tables(base, records, dictionary, result):
    total = len(records)
    field_counts = {name: Counter(f.fields[name] for f in records) for name in records[0].fields}
    for name, count in sorted(field_counts.items()):
        assert sum(count.values()) == total
        assert set(count) <= {"valid", "missing", "conflict", "indeterminate"}
        result["coverage"].append(dict(
            **base, field=name, N=total, valid_n=count["valid"], missing_n=count["missing"],
            conflict_n=count["conflict"], indeterminate_n=count["indeterminate"],
            valid_pct=percent(count["valid"], total),
        ))
    flags = Counter(flag for f in records for flag in f.flags)
    for flag in sorted(result["flag_names"]):
        result["record_flags"].append(metric({**base, "metric": flag}, flags[flag], total))
    for name in sorted(records[0].counts):
        values = [f.counts[name] for f in records]
        result["record_counts"].append(dict(
            **base, metric=name, N=total, total_count=sum(values), reports_with_any=sum(bool(v) for v in values),
            mean=round(sum(values) / total, 6), **summarize(values),
        ))
        dist = Counter(values)
        for value in sorted(dist):
            result["count_distribution"].append(metric({**base, "metric": name, "count": value},
                                                         dist[value], total))
    for field_name, category_counts in (
            ("XML_action", Counter(f.action for f in records)),
            ("XML_link", Counter(f.xml_link for f in records)),
            ("dose_change", Counter(f.dose_change for f in records)),
            ("frequency", Counter(f.frequency for f in records)),
            ("interval_exclusion", Counter(f.lag_status for f in records))):
        assert sum(category_counts.values()) == total
        for category in sorted(result["levels"][field_name]):
            result["categories"].append(metric(
                {**base, "field": field_name, "category": category}, category_counts[category], total))
    for category in (*INCRETIN_CLASSES, "any_incretin"):
        observed = Counter(f.prior[category] for f in records)
        assert sum(observed.values()) == total
        for status in result["levels"]["prior"]:
            result["prior_treatment"].append(metric(
                {**base, "class": category, "chronology": status}, observed[status], total))
    # An explicit switch needs a dedicated, time-linked field. Record its availability.
    result["prior_treatment"].append(metric(
        {**base, "class": "any_incretin", "chronology": "explicit_switch_record_available"},
        flags["any_incretin_switch_tag"], total))
    for name in ("label", "class"):
        counts = Counter()
        for f in records:
            labels = f.labels if name == "label" else f.classes
            counts.update(labels)
            counts.update({(v, "PS_SS_C_I") for v, role in labels if role in ROLES})
            counts.update({(v, "ANY") for v, role in labels})
        if name == "class":
            for category in sorted(set(dictionary.classes.values())):
                for role in ("PS_SS_C_I", "C", "PS", "SS", "I", "DN", "UNKNOWN", "ANY"):
                    result["drug_classes"].append(metric(
                        {**base, "class": category, "role": role}, counts[category, role], total))
        else:
            for role in ("PS_SS_C_I", "C", "PS", "SS", "I", "DN", "UNKNOWN", "ANY"):
                sorted_labels = sorted(((v, n) for (v, r), n in counts.items() if r == role),
                                       key=lambda item: (-item[1], item[0]))
                for rank, (label, n) in enumerate(sorted_labels, 1):
                    result["ingredients"].append(metric(
                        {**base, "role": role, "rank": rank, "ingredient": label,
                         "class": dictionary.classes[label]}, n, total))
    chronology = Counter()
    for f in records:
        chronology.update(f.chronology)
        chronology.update({(category, "PS_SS_C_I", status) for category, role, status in f.chronology
                           if role in ROLES})
    for (category, role, status), n in sorted(chronology.items()):
        result["other_drug_timing"].append(metric(
            {**base, "class": category, "role": role, "timing": status}, n, total))
    units = Counter(f.dose[1] if f.dose else f.fields["dose_amount_unit"] for f in records)
    for unit, n in sorted(units.items()):
        result["dose_units"].append(metric({**base, "unit_or_status": unit}, n, total))
    for unit in DURATION_CODE:
        values = [float(f.duration[0]) for f in records if f.duration and f.duration[1] == unit]
        result["duration_units"].append(dict(
            **metric({**base, "unit": unit}, len(values), total), **summarize(values)))
    for unit in ("MG", "UG", "GM", "ML"):
        values = [float(f.dose[0]) for f in records if f.dose and f.dose[1] == unit]
        result["dose_amounts"].append(dict(
            **metric({**base, "unit": unit}, len(values), total), **summarize(values)))


def timing_table(base, records, result):
    total = len(records)
    flags = Counter(flag for f in records for flag in f.flags)
    reasons = Counter(f.lag_status for f in records)
    valid = [f.lag for f in records if f.lag is not None]
    completed = [f.completed_days for f in records if f.completed_days is not None]
    assert len(valid) == reasons["valid_pair"]
    assert sum(reasons.values()) == total
    result["timing"].append(dict(
        **base, N=total, event_date_exact_n=flags["event_date_exact"],
        index_start_exact_n=flags["index_start_exact"], index_end_exact_n=flags["index_end_exact"],
        event_date_partial_n=flags["event_date_year_only"] + flags["event_date_year_month"],
        index_start_partial_n=sum(bool({"index_start_year_only", "index_start_year_month"} & f.flags)
                                  for f in records),
        any_negative_lag_n=flags["any_negative_index_lag"],
        multiple_course_n=flags["multiple_distinct_index_courses"],
        nonindex_start_without_index_n=flags["other_drug_start_exact_without_index_start"],
        **{key + "_n": reasons[key] for key in result["levels"]["interval_exclusion"]},
        valid_pair_pct=percent(len(valid), total), zero_day_n=flags["zero_day_lag"],
        **{k + "_days": v for k, v in summarize(valid).items()},
        completed_interval_n=len(completed), completed_interval_pct=percent(len(completed), total),
        **{"course_" + k + "_days": v for k, v in summarize(completed).items()},
    ))


def duration_consistency(m, populations, target, reports):
    """Compare original DAY values with elapsed dates, preserving both conventions."""
    by_arm = {(arm.index, pid): arm for pid, rep in reports.items() for arm in rep.by_arm()}
    rows = []
    for analysis, arm, molecule, ids in split_groups(m, populations, target):
        differences = Counter()
        for pid in ids:
            rep = by_arm[molecule, pid]
            own = {d.seq for d in rep.drugs if d.role == "PS" and molecule in d.molecules}
            courses = {c for c in rep.therapy if c.seq in own}
            if len(courses) != 1:
                continue
            course = next(iter(courses))
            duration = duration_pair(course)
            start, end = exact_date(course.start), exact_date(course.end)
            if not duration or duration[1] != "DAY" or not start or not end:
                continue
            if not start <= end <= exact_date(rep.received):
                continue
            difference = duration[0] - (end - start).days
            differences[difference if difference in (-1, 0, 1) else "other"] += 1
        both = sum(differences.values())
        assert both <= len(ids)
        rows.append(dict(analysis=analysis, arm=arm, drug=molecule, N=len(ids),
                         comparable_n=both, comparable_pct=percent(both, len(ids)),
                         reported_equals_elapsed_n=differences[0],
                         reported_equals_elapsed_plus_one_n=differences[1],
                         reported_equals_elapsed_minus_one_n=differences[-1],
                         other_difference_n=differences["other"]))
    return rows


def describe(m, populations, target, events, extracted, dictionary):
    result = defaultdict(list)
    result["flag_names"] = set().union(*(f.flags for f in extracted.values()))
    result["flag_names"].update({
        "multiple_index_PS_sequences", "index_missing_or_ambiguous_sequence",
        "XML_any_history_tag", "XML_any_reaction_date", "any_incretin_switch_tag",
        "any_incretin_completed_course_before_index", "any_incretin_start_before_index",
        "GI_treatment_class_own_symptom_indication_after_event", "GI_treatment_class_after_event",
        "GI_treatment_class_before_event", "GI_treatment_class_order_unknown",
        "GI_treatment_class_own_symptom_indication", "dose_increase_action_without_date",
        "other_drug_start_exact_without_index_start", "other_drug_start_only_no_index_THER",
        "index_end_before_start", "index_end_after_receipt", "any_index_start_after_receipt",
        "unlinked_THER_sequence", "multiple_exact_index_starts", "index_course_duplicate_rows",
        "multiple_distinct_index_courses", "multiple_index_THER_rows",
        "multiple_index_sequence_start_records", "other_missing_sequence", "other_unknown_role",
        "other_PS", "other_SS", "other_I", "other_C", "other_DN",
    })
    result["flag_names"].update("XML_" + tag for tag in HISTORY_TAGS)
    result["flag_names"].update("XML_reaction_date_" + pt for pt in GI)
    result["flag_names"].update(f"{kind}_{quality}" for kind in ("event_date", "index_start", "index_end")
                                 for quality in ("missing", "exact", "year_only", "year_month", "invalid"))
    result["levels"] = {
        "XML_action": (*DRUG_ACTION.values(), "missing", "other_invalid", "conflicting_values", ACTION_UNLINKED),
        "XML_link": ("unique_suspect_no_ascii_ss", "no_matched_suspect", "multiple_suspects",
                     "ascii_same_molecule_ss"),
        "dose_change": ("single_PS_sequence", "event_date_unusable", "ambiguous_course",
                        "multiple_dose_settings", "dose_or_frequency_not_comparable",
                        "dates_not_eligible", "overlap_or_tie", "higher_amount_before_event",
                        "assessable_no_higher_amount"),
        "frequency": (*FREQUENCY_CODE, "missing", "indeterminate", "conflict"),
        "interval_exclusion": ("missing_or_partial_event_date", "missing_or_partial_start_date",
                               "ambiguous_multiple_start_values", "event_after_first_receipt",
                               "negative_interval", "valid_pair"),
        "prior": ("completed_before_index", "earlier_start_overlapping_course", "earlier_start_end_unresolved",
                  "same_day_or_later_only", "nonadministration_or_unknown_role",
                  "conflicting_or_invalid_dates", "co_mention_order_unknown", "no_relevant_record"),
    }
    for analysis, arm, molecule, ids in split_groups(m, populations, target):
        base = dict(analysis=analysis, arm=arm, drug=molecule)
        records = [extracted[molecule, pid] for pid in ids]
        if "WM" in analysis:
            assert all("index_WM_link_available" in f.flags for f in records)
        coverage_tables(base, records, dictionary, result)
        timing_table({**base, "event": "ALL_REPORTS"}, records, result)
        for event in m.PT:
            selected = [extracted[molecule, pid] for pid in ids & events[event]]
            timing_table({**base, "event": event}, selected, result)
    del result["flag_names"], result["levels"]
    return result


def verify_estimate(cells, estimate):
    """Independent direct MH and RBG calculations for every diagnostic row."""
    for row in cells:
        a, b, c, d = (row[k] for k in "abcd")
        assert min(a, b, c, d) >= 0
        assert a + b + c + d == row["n_stratum"]
        assert a + b == row["n_target_stratum"] and c + d == row["n_comparator_stratum"]
        assert row["usable"] == int(bool((a + b) and (c + d)))
        assert row["event_informative"] == int(bool(row["usable"] and (a + c) and (b + d)))
    for scope, keep in (("selected", lambda row: True),
                        ("both_arm", lambda row: row["usable"]),
                        ("event_informative", lambda row: row["event_informative"])):
        selected = [r for r in cells if keep(r)]
        a, b, c, d = (sum(row[k] for row in selected) for k in "abcd")
        for key, value in (("target_n", a + b), ("comparator_n", c + d),
                           ("target_events", a), ("comparator_events", c),
                           ("strata", sum(bool(r["n_stratum"]) for r in selected))):
            assert estimate[f"{scope}_{key}"] == value
    pieces = []
    for row in cells:
        if row["event_informative"]:
            a, b, c, d = (row[k] for k in "abcd")
            n = a + b + c + d
            pieces.append((a * d / n, b * c / n, (a + d) / n, (b + c) / n))
    x = math.fsum(a for a, b, p, q in pieces)
    y = math.fsum(b for a, b, p, q in pieces)
    if not x or not y:
        assert estimate["status"] == "NOT_ESTIMABLE"
        assert all(estimate[key] is None for key in ("ror_mh", "ci_low", "ci_high"))
        return None
    assert estimate["status"] == "ESTIMABLE"
    point = x / y
    variance = .5 * math.fsum((p / x + q / y) * (a / x + b / y) for a, b, p, q in pieces)
    width = NormalDist().inv_cdf(.975) * math.sqrt(variance)
    values = (point, point * math.exp(-width), point * math.exp(width))
    assert values[1] <= values[0] <= values[2]
    observed = [estimate[k] for k in ("ror_mh", "ci_low", "ci_high")]
    assert all(math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-10)
               for a, b in zip(values, observed, strict=True))
    return max(abs(a - b) for a, b in zip(values, observed, strict=True))


def sensitivity(m, populations, extracted, groups, events, result):
    for analysis, (comparator, pair) in populations.items():
        def restrict(base, required, excluded=None):
            return tuple({pid for pid in ids if required in extracted[mol, pid].flags and
                          excluded not in extracted[mol, pid].flags}
                         for mol, ids in zip((m.TARGET, comparator), base, strict=True))

        identified = restrict(pair, "other_C_controlled_ingredient")
        other_gi = restrict(identified, "selected_GI_class_C_recorded")
        no_gi = restrict(identified, "other_C_controlled_ingredient", "selected_GI_class_C_recorded")
        supported = [set(), set()]
        for subset in (no_gi, other_gi):
            common = {groups[pid] for pid in subset[0]} & {groups[pid] for pid in subset[1]}
            for arm, ids in zip(supported, subset, strict=True):
                arm.update(pid for pid in ids if groups[pid] in common)
        for original, yes, no, common in zip(identified, other_gi, no_gi, supported, strict=True):
            assert yes.isdisjoint(no) and yes | no == original and common <= original
        selections = [
            ("BASE", pair),
            ("OTHER_PS_SS_C_I", restrict(pair, "other_any_PS_SS_C_I")),
            ("C_RECORDED", restrict(pair, "other_C")),
            ("C_CONTROLLED_INGREDIENT", identified),
            ("C_CONTROLLED_NO_SELECTED_GI", no_gi),
            ("C_CONTROLLED_SELECTED_GI", other_gi),
            ("C_CONTROLLED_GI_STRATIFIED", identified),
            ("C_CONTROLLED_GI_SHARED_SUPPORT_COLLAPSED", tuple(supported)),
        ]
        population = m.BASE[1] if "WM" in analysis else m.BASE[0]
        for event in m.PT:
            checks = {}
            for name, selected in selections:
                if name == "C_CONTROLLED_GI_STRATIFIED":
                    cells = []
                    for flag, sub in (("selected_GI", other_gi), ("no_selected_GI", no_gi)):
                        subcells = m.S4CORE.make_strata(
                            population, name, comparator, event, sub, events[event], groups.__getitem__, m.CATS)
                        cells.extend(dict(r, medication_group=flag) for r in subcells)
                    estimate = m.S4CORE.estimate(cells)
                else:
                    estimate, cells = m.fit(name, population, comparator, event, selected, events, groups)
                    cells = [dict(r, medication_group="all") for r in cells]
                assert tuple(estimate[f"selected_{arm}_n"] for arm in ("target", "comparator")) == tuple(map(len, selected))
                for arm, members in zip(("target", "comparator"), selected, strict=True):
                    assert estimate[f"selected_{arm}_events"] == len(members & events[event])
                delta = verify_estimate(cells, estimate)
                checks[name] = estimate
                sparse = int(min(estimate["both_arm_target_events"], estimate["both_arm_comparator_events"]) < 5)
                result["diagnostic_estimates"].append(dict(analysis=analysis, **estimate, sparse=sparse))
                result["diagnostic_strata"].extend(dict(analysis=analysis, **r) for r in cells)
                result["diagnostic_qa"].append(dict(
                    analysis=analysis, model=name, event=event, cells=len(cells),
                    independent_MH_RBG_abs_delta=delta, status="PASS"))
            for arm in ("target", "comparator"):
                for dimension in ("n", "events"):
                    assert checks["C_CONTROLLED_GI_STRATIFIED"][f"both_arm_{arm}_{dimension}"] == (
                        checks["C_CONTROLLED_GI_SHARED_SUPPORT_COLLAPSED"][f"selected_{arm}_{dimension}"])
                    assert checks["C_CONTROLLED_GI_STRATIFIED"][f"selected_{arm}_{dimension}"] == (
                        checks["C_CONTROLLED_INGREDIENT"][f"selected_{arm}_{dimension}"])


def history_validation(project, result, extracted, target, events, meta):
    old = project / "STAGE3_CASE_BAYES/tables"
    old_timing = read_tsv(old / "05_CASE_TIMING.tsv")
    old_complete = read_tsv(old / "02_CASE_COMPLETENESS.tsv")
    old_medication = read_tsv(old / "03_CASE_COMEDICATIONS.tsv")
    old_actions = read_tsv(old / "05A_EVENT_LINKAGE_AUDIT.tsv")
    def verify(name, expected, actual):
        same = math.isclose(float(expected), float(actual), rel_tol=1e-10, abs_tol=1e-10)
        meta.append(dict(check=name, expected=expected, observed=actual, status="PASS" if same else "FAIL"))
        assert same, name

    nausea, constipation = target & events["NAUSEA"], target & events["CONSTIPATION"]
    groups = {
        "all_target": target, "nausea": nausea, "constipation": constipation,
        "nausea_only": nausea - constipation, "constipation_only": constipation - nausea,
        "both": nausea & constipation, "neither": target - (nausea | constipation),
    }
    for row in old_timing:
        group = row["group"]
        records = [extracted["orforglipron", pid] for pid in groups[group]]
        n = len(records)
        flags = Counter(flag for f in records for flag in f.flags)
        intervals = [f.lag for f in records if f.lag is not None]
        reasons = Counter(f.lag_status for f in records)
        values = summarize(intervals)
        data = dict(n_total=n, event_date_exact_n=flags["event_date_exact"],
                    target_ps_start_exact_n=flags["index_start_exact"],
                    **{key + "_n": reasons[key] for key in result["interval_columns"]},
                    median_days=values["median"], q1_days=values["q1"], q3_days=values["q3"],
                    min_days=values["minimum"], max_days=values["maximum"])
        for name, value in data.items():
            verify(f"Stage3/timing/{group}/{name}", row[name], value)
    mapping = {
        "target_ps_start_exact": "index_start_exact",
        "event_date_exact": "event_date_exact",
        "target_ps_dose": "index_dose_any_nonblank",
        "target_ps_dose_unit": "index_dose_unit_nonblank",
        "target_ps_route": "index_route_nonblank",
    }
    flags = Counter(flag for pid in target for flag in extracted["orforglipron", pid].flags)
    for row in old_complete:
        name = row["variable"]
        if row["group"] == "all_target" and name in mapping:
            verify("Stage3/completeness/" + name, row["n_nonmissing"], flags[mapping[name]])
        if row["group"] == "all_target" and name == "target_ps_dose":
            verify("Stage3/unique_structured_dose", row["n_interpretable"],
                   sum(extracted["orforglipron", pid].dose is not None for pid in target))
    verify("Stage3/ambiguous_timing_two_distinct_exact_dates", 10,
           flags["ambiguous_multiple_start_values_with_two_distinct_exact_dates"])
    verify("Stage4/multiple_structured_dose_values", 517, flags["index_dose_parsed_multiple_values"])
    lookup = {"ANY_OTHER_DRUG_RECORD": "other_any_role",
              "ANY_IDENTIFIED_INGREDIENT": "other_ingredient_Stage3_identified",
              "ANY_UNRESOLVED_INGREDIENT": "other_ingredient_Stage3_unresolved"}
    for row in old_medication:
        if row["group"] == "all_target" and row["role"] == "COVERAGE" and row["molecule"] in lookup:
            verify("Stage3/medication/" + row["molecule"], row["reports"], flags[lookup[row["molecule"]]])
    for row in old_actions:
        if row["field"] != "XML.actiondrug":
            continue
        group = row["group"].replace("_all", "") if row["group"] != "all_target" else "all_target"
        selected = [extracted["orforglipron", pid] for pid in groups[group]]
        action = row["category"]
        if action == "unique_target_suspect_node":
            observed = sum(f.xml_link == "unique_suspect_no_ascii_ss" for f in selected)
        else:
            observed = sum(f.action == action for f in selected)
        verify(f"Stage3/action/{group}/{action}", row["reports"], observed)
    verify("Stage3/all_target_valid_interval", 121, sum(extracted["orforglipron", pid].lag is not None for pid in target))
    verify("Stage3/all_target_n", 3047, len(target))


def main():
    if not __debug__:
        raise SystemExit("Run without -O to retain source and numerical checks.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=ROOT.parents[1])
    parser.add_argument("--out", type=Path, default=ROOT / "results/therapy")
    parser.add_argument("--stage5", type=Path, help="Override the Stage 5 cohort entry point")
    parser.add_argument("--raw-dir", type=Path, help="Directory containing ascii and xml subdirectories")
    parser.add_argument("--dictionary", type=Path, default=ROOT / "plan/therapy_dictionary.tsv")
    parser.add_argument("--no-history-check", action="store_true",
                        help="Run without historical Stage 3 target tables if these are unavailable")
    parser.add_argument("--duration-only", action="store_true",
                        help="Recheck the reported DAY value versus elapsed dates from ASCII only")
    args = parser.parse_args()
    project = args.project_root.resolve()
    output = args.out.resolve()
    assert not output.exists() and output.parent.is_dir(), "Choose a fresh output under an existing directory"
    stage5 = (args.stage5 or project / STAGE5).resolve()
    raw = (args.raw_dir or project / "data/raw").resolve()
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(project / "STAGE1_ANALYSIS/scripts"))
    source = load_module("stage1_drug_matcher", project / "STAGE1_ANALYSIS/scripts/01_parse_and_clean.py")
    m = load_module("stage5_cohort", stage5)
    dictionary = MedicationList(args.dictionary.resolve(), source.normalize)
    cases, groups, cohorts, events, target = m.load_cohorts()
    m.baseline(cohorts, events, groups, target)
    forms = m.read_route(cohorts)
    assert m.CHECKS and all(row["status"] == "PASS" for row in m.CHECKS)
    populations, index = cohort_sets(m, cases, groups, cohorts, target, forms)
    reports, drug_rows, therapy_rows = prepare(m, index)
    matcher = source.DrugMatcher()
    print("Source audit started", datetime.now(timezone.utc).isoformat(), flush=True)
    audit = read_ascii(raw, reports, drug_rows, therapy_rows, matcher)
    del drug_rows, therapy_rows
    duration = duration_consistency(m, populations, target, reports)
    if args.duration_only:
        output.mkdir(mode=0o700)
        write_tsv(output, "duration_consistency", duration)
        print("Compared reported days and elapsed dates", len(duration), "arm rows", flush=True)
        return
    audit += read_xml(raw, reports, matcher)
    print("Source audit matched", len(reports), "distinct reports", flush=True)
    extracted = {(arm.index, pid): features(arm, dictionary, (m.TARGET, *m.PAIR))
                 for pid, rep in reports.items() for arm in rep.by_arm()}
    assert len(extracted) == sum(len(v) for v in index.values())
    assert all(not rep.xml_history for rep in reports.values()), "Unreviewed XML history fields"
    del reports
    result = describe(m, populations, target, events, extracted, dictionary)
    result["interval_columns"] = ("missing_or_partial_event_date", "missing_or_partial_start_date",
                                   "ambiguous_multiple_start_values", "event_after_first_receipt",
                                   "negative_interval", "valid_pair")
    meta = []
    if not args.no_history_check:
        history_validation(project, result, extracted, target, events, meta)
    else:
        meta.append(dict(check="Stage3 historical tables", expected="not supplied",
                         observed="not supplied", status="NOT_RUN"))
    del result["interval_columns"]
    sensitivity(m, populations, extracted, groups, events, result)
    result["source_qa"] = audit
    result["historical_qa"] = meta
    result["duration_consistency"] = duration
    for row in duration:
        key = (row["analysis"], row["arm"])
        flags = {r["metric"]: r["n"] for r in result["record_flags"]
                 if (r["analysis"], r["arm"]) == key}
        assert row["comparable_n"] == flags.get("duration_in_days_and_valid_dates", 0)
        assert row["reported_equals_elapsed_n"] == flags.get("duration_day_matches_elapsed_days", 0)
    assert len(result["diagnostic_estimates"]) == len(populations) * 6 * 8
    output.mkdir(mode=0o700)
    for name, rows in sorted(result.items()):
        write_tsv(output, name, rows)
    print("Completed", len(populations), "paired cohorts,", len(meta), "historical checks,",
          len(result["diagnostic_qa"]), "independent MH/RBG checks", flush=True)


if __name__ == "__main__":
    main()
