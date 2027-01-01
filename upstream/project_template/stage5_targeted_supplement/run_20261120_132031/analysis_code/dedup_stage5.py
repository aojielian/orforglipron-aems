"""Stage 5 conditional cross-CASEID exact-fingerprint sensitivity."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import unicodedata
from collections import Counter, defaultdict
from contextlib import closing
from datetime import date, datetime
from decimal import Decimal, InvalidOperation
from zipfile import ZipFile
from zoneinfo import ZoneInfo

import stage5_core as core

RUN = core.RUN
ROOT = core.ROOT
RULE = RUN / "DEDUP_RULES.json"
SCOPE = core.BASE[0]
ARMS = ("target", "comparator")
UNITS = frozenset(("DEC", "YR", "MON", "WK", "DY", "HR"))
ROLES = frozenset(("PS", "SS", "C", "I", "DN"))
NOT_DRUG_NAMES = frozenset((
    "", "UNKNOWN", "UNKNOWN DRUG", "UNSPECIFIED", "DRUG", "PRODUCT UNKNOWN",
    "NOS", "UNIDENTIFIED DRUG", "MULTIPLE DRUGS", "NOT SPECIFIED",
    "NOT AVAILABLE", "NOT REPORTED", "NONE", "NA", "N A", "UNK",
))
AUTHORITY_SOURCE = "FDA quarterly archives, ASCII/ASC_NTS.pdf pp. 4–5 and XML/XML_NTS.pdf pp. 3–4"
VERSION_SOURCE = "STAGE4_TARGETED_REVISION/provenance/source_metadata.json and DATABASE SHA-256"
KNOWN_COUNTRY = re.compile(r"[A-Z]{2}")
UNKNOWN_COUNTRY = frozenset(("UN", "XX", "ZZ"))
FIELD_SPECS = {
    "valid_age_and_original_unit": "SQLite cases.age and cases.age_cod",
    "known_F_or_M_sex": "SQLite cases.sex",
    "known_occurrence_country": "SQLite cases.occr_country",
    "complete_valid_event_date": "SQLite cases.event_dt",
    "complete_normalized_drug_set": "SQLite drug, all linked roles and identifiable drug rows",
    "complete_exact_PT_set": "Both archive REAC members, same selected report, matched to SQLite reac",
    "nonblank_AUTH_NUM": "Both archive DEMO members, same selected report. " + AUTHORITY_SOURCE,
    "nonblank_MFR_NUM": "Both archive DEMO members, same selected report. " + AUTHORITY_SOURCE,
    "nonblank_MFR_SNDR": "Both archive DEMO members, same selected report. " + AUTHORITY_SOURCE,
    "nonblank_sender_scoped_MFR_NUM": "Both archive DEMO members, exact sender and manufacturer control number",
    "verified_cross_CASEID_link_id": "None adopted. See DEDUP_LINK_ID_AUDIT.tsv and DEDUP_RULES.json",
    "strict_joint_fingerprint": "All six fingerprint fields required in the same selected report",
}


def exact_date(text):
    if len(text) != 8 or not text.isascii() or not text.isdecimal():
        return None
    try:
        return date.fromisoformat(text)
    except ValueError:
        return None


def clean(value):
    return (value or "").strip().upper()


def parse_age(age, unit):
    try:
        value = Decimal(age or "")
    except InvalidOperation:
        return None
    unit = clean(unit)
    return (value, unit) if unit in UNITS and value.is_finite() and value >= 0 else None


def normalize_name(value):
    return " ".join(re.findall(r"[^\W_]+", unicodedata.normalize("NFKC", value or "").upper()))


def signatures_from_demos(db, active):
    db.execute("CREATE TEMP TABLE dedup_selected (pid INTEGER PRIMARY KEY)")
    db.executemany("INSERT INTO dedup_selected VALUES (?)", ((pid,) for pid in active))
    demos = {}
    demographics = {}
    sql = """SELECT c.pid,c.caseid,c.version,c.quarter,c.event_dt,c.age,c.age_cod,
                    c.sex,c.occr_country,c.fda_dt
             FROM cases c JOIN dedup_selected s USING(pid)"""
    for pid, cid, version, archive, event, age, unit, sex, country, updated in db.execute(sql):
        demos[pid] = (cid, version, archive, updated or "")
        country = clean(country)
        demographics[pid] = (
            parse_age(age, unit),
            clean(sex) if clean(sex) in ("F", "M") else None,
            country if KNOWN_COUNTRY.fullmatch(country) and country not in UNKNOWN_COUNTRY else None,
            exact_date(event or ""),
        )
    assert active == demos.keys() == demographics.keys()
    assert len({demo[0] for demo in demos.values()}) == len(active)
    return demos, demographics


def signatures_from_drugs(db, active):
    meds = defaultdict(set)
    unidentified = set()
    for pid, role, raw_name, raw_ingredient in db.execute(
        """SELECT d.pid,d.role,d.drugname,d.prod_ai
           FROM drug d JOIN dedup_selected s USING(pid)"""
    ):
        evidence = tuple(
            (kind, name) for kind, field in (("product", raw_name), ("ingredient", raw_ingredient))
            if (name := normalize_name(field)) not in NOT_DRUG_NAMES
        )
        if not evidence or clean(role) not in ROLES:
            unidentified.add(pid)
        else:
            meds[pid].add((clean(role), evidence))
    return {pid: frozenset(meds[pid]) for pid in active if meds.get(pid) and pid not in unidentified}


def raw_rows(zf, member, demos, quarter, fields):
    with zf.open(member) as stream:
        header = next(stream).decode("utf-8-sig").rstrip("\r\n").lower().split("$")
        assert header[:2] == ["primaryid", "caseid"] and len(header) == len(set(header))
        indices = [header.index(field) for field in fields]
        for raw in stream:
            pid = int(raw.partition(b"$")[0])
            if pid in demos and demos[pid][2] == quarter:
                row = raw.decode("utf-8").rstrip("\r\n").split("$")
                assert len(row) == len(header)
                assert int(row[1]) == demos[pid][0]
                yield pid, tuple(row[i].strip() for i in indices)


def raw_members(demos, with_ids):
    identifiers, pts = {}, defaultdict(set)
    blank_pt = set()
    for q in (2, 3):
        quarter = f"2026Q{q}"
        path = ROOT / f"data/raw/ascii/faers_ascii_2026q{q}.zip"
        with ZipFile(path) as archive:
            if with_ids:
                for pid, (ver, auth, control, sender) in raw_rows(
                    archive, f"ASCII/DEMO26Q{q}.txt", demos, quarter,
                    ("caseversion", "auth_num", "mfr_num", "mfr_sndr"),
                ):
                    assert int(ver) == demos[pid][1] and pid not in identifiers
                    identifiers[pid] = auth, control, sender
            for pid, (raw_pt,) in raw_rows(
                archive, f"ASCII/REAC26Q{q}.txt", demos, quarter, ("pt",),
            ):
                if raw_pt:
                    pts[pid].add(clean(raw_pt))
                else:
                    blank_pt.add(pid)
    if with_ids:
        assert identifiers.keys() == demos.keys()
    return identifiers, pts, blank_pt


def evidence(context, with_ids):
    _, _, cohorts, events, _ = context
    arms = {
        (comp, arm): pids
        for comp in core.PAIR
        for arm, pids in zip(ARMS, cohorts[SCOPE, comp], strict=True)
    }
    active = set().union(*arms.values())
    with closing(core.open_db()) as db:
        demos, demographics = signatures_from_demos(db, active)
        medications = signatures_from_drugs(db, active)
        frozen_pts = defaultdict(set)
        for pid, pt in db.execute(
            """SELECT r.pid,r.pt FROM reac r JOIN dedup_selected s USING(pid)"""
        ):
            frozen_pts[pid].add(pt)
    identifiers, raw_pts, blank_pt = raw_members(demos, with_ids)
    assert raw_pts == frozen_pts
    for pt in core.CORE:
        assert {p for p, pts in frozen_pts.items() if pt in pts} == active & events[pt]
    valid_pts = {pid: frozenset(values) for pid, values in frozen_pts.items() if pid not in blank_pt}
    fingerprints = {}
    for pid in active:
        age, sex, country, event_date = demographics[pid]
        meds, reactions = medications.get(pid), valid_pts.get(pid)
        if all(v is not None for v in (age, sex, country, event_date, meds, reactions)):
            fingerprints[pid] = (age, sex, country, event_date, meds, reactions)
    return arms, active, demos, demographics, medications, valid_pts, identifiers, fingerprints


def extract_groups(members, keys):
    by_key = defaultdict(set)
    for pid in members:
        if pid in keys:
            by_key[keys[pid]].add(pid)
    return [grp for grp in by_key.values() if len(grp) > 1]


def identity_audit(arms, active, identifiers, demographics, medications, pts):
    rows = []
    keys = {
        "AUTH_NUM": {pid: r[0] for pid, r in identifiers.items() if r[0]},
        "MFR_NUM": {pid: r[1] for pid, r in identifiers.items() if r[1]},
        "exact_sender_and_MFR_NUM": {pid: (r[2], r[1]) for pid, r in identifiers.items() if r[1] and r[2]},
    }
    for (comp, arm), members in {("both_pairs_union", "all"): active, **arms}.items():
        for name, mapping in keys.items():
            groups = extract_groups(members, mapping)
            rows.append(dict(
                comparison=comp, arm=arm, key_checked=name, selected_reports=len(members),
                key_available=len(mapping.keys() & members), repeated_key_clusters=len(groups),
                repeated_key_reports=sum(map(len, groups)),
                different_pairwise_membership_clusters=sum(
                    len({tuple(p in a for a in arms.values()) for p in g}) > 1 for g in groups
                ),
                discordant_nonmissing_demographics_clusters=sum(
                    any(len({demographics[p][i] for p in g if demographics[p][i] is not None}) > 1
                        for i in range(4)) for g in groups
                ),
                clusters_sharing_complete_drug_set=sum(
                    g <= medications.keys() and len({medications[p] for p in g}) == 1 for g in groups
                ),
                clusters_sharing_complete_exact_PT_set=sum(
                    g <= pts.keys() and len({pts[p] for p in g}) == 1 for g in groups
                ),
                clusters_sharing_both_complete_sets=sum(
                    g <= medications.keys() and g <= pts.keys()
                    and len({(medications[p], pts[p]) for p in g}) == 1 for g in groups
                ),
                adopted_as_verified_case_link="NO", source=AUTHORITY_SOURCE,
            ))
    return rows


def file_sha(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def frozen_database_sha():
    expected = (ROOT / "STAGE2_SIGNAL_EVALUATION/provenance/reporter_db_sha256.txt").read_text().split()[0]
    observed = file_sha(core.DB)
    assert observed == expected
    return observed


def rules_definition(db_sha):
    sources = ROOT / "DOWNLOAD_MANIFEST.tsv"
    with sources.open(encoding="utf-8", newline="") as file:
        archives = {
            r["relative_path"]: r["sha256"]
            for r in csv.DictReader(file, delimiter="\t")
            if r["relative_path"].startswith("data/raw/ascii/")
        }
    assert len(archives) == 2
    return dict(
        authority="Stage 5 task §10 and ANALYSIS_SPEC_STAGE5.yaml",
        scope="Union of the two frozen full-indication spontaneous PS pairwise comparison arms. "
              "Maintain the original any-role co-mention exclusions and verify constant pairwise arm "
              "membership within every strict cluster.",
        reason_for_rule="Same-case FDA keys and source submission metadata do not establish a "
                        "verified cross-case link. Repeated exact AUTH_NUM values in these archives "
                        "include differing medication sets and arm memberships. Only strict "
                        "content fingerprints govern possible duplicate groups.",
        fingerprint=[
            "Exact finite nonnegative numeric case AGE and the same documented original AGE_COD.",
            "Known F or M SEX.",
            "Known two-letter OCCR_COUNTRY. Blank and UN, XX, ZZ are unavailable.",
            "Same complete valid eight-digit EVENT_DT. FDA receipt date is never substituted.",
            "Nonempty set of all reported drug rows, with role and normalized nonplaceholder "
            "product and/or ingredient identity. All rows need a documented role and a usable identity. "
            "Normalization is Unicode NFKC, uppercase and alphanumeric tokens. "
            "Names and ingredients remain separate fields when present. "
            "Multiple identical normalized entries collapse only within the set.",
            "Nonempty full same-version REAC exact PT set. Use uppercase, trimmed strings and exclude "
            "reports with a blank PT record. One entry per exact PT, no synonyms.",
        ],
        clustering="One exact equality class of the full fingerprint, with different CASEIDs. "
                   "Groups are not linked via partial matches or transitivity across unequal fingerprints.",
        representative="Keep the one report with latest valid FDA_DT. Sort invalid/missing FDA_DT last. "
                       "Break ties by largest numeric PRIMARYID. PT values, event counts and estimates "
                       "are never used in representative ranking. Use the retained record unchanged.",
        incomplete_reports="Keep all non-evaluable reports in the sensitivity cohorts.",
        effect="Full indication Nausea and Constipation per two comparators. Stage 4 corrected HP "
               "reporter × first-receipt quarter. MH common ROR, nominal 95% RBG, two-sided "
               "no-continuity CMH and fixed BH across 4 post-dedup estimates.",
        tested_family="DEDUP_CORE_4",
        random_seed="none (deterministic)",
        limitations="Limited strictly evaluable population and residual missed or coincidental matches. "
                    "The fingerprints flag possible duplicate reports, not confirmed patient identities.",
        database=str(core.DB.relative_to(ROOT)), database_sha256=db_sha,
        archive_sha256_from_download_manifest=archives,
        spec_source=VERSION_SOURCE,
    )


def assess(context, db_sha):
    arms, active, _, demos, medications, pts, ids, fingerprints = evidence(context, with_ids=True)
    id_rows = identity_audit(arms, active, ids, demos, medications, pts)
    core.write("DEDUP_LINK_ID_AUDIT.tsv", id_rows)
    rows = []
    subsets = {
        "valid_age_and_original_unit": {p for p, d in demos.items() if d[0] is not None},
        "known_F_or_M_sex": {p for p, d in demos.items() if d[1] is not None},
        "known_occurrence_country": {p for p, d in demos.items() if d[2] is not None},
        "complete_valid_event_date": {p for p, d in demos.items() if d[3] is not None},
        "complete_normalized_drug_set": medications.keys(),
        "complete_exact_PT_set": pts.keys(),
        "nonblank_AUTH_NUM": {p for p, v in ids.items() if v[0]},
        "nonblank_MFR_NUM": {p for p, v in ids.items() if v[1]},
        "nonblank_MFR_SNDR": {p for p, v in ids.items() if v[2]},
        "nonblank_sender_scoped_MFR_NUM": {p for p, v in ids.items() if v[1] and v[2]},
        "verified_cross_CASEID_link_id": set(),
        "strict_joint_fingerprint": fingerprints.keys(),
    }
    assert len(fingerprints) == len(set.intersection(
        *[set(subsets[k]) for k in tuple(FIELD_SPECS)[:6]]
    ))
    for (comp, arm), members in {("both_pairs_union", "all"): active, **arms}.items():
        for key, available in subsets.items():
            n = len(members & available)
            rows.append(dict(comparison=comp, arm=arm, field=key, selected_reports=len(members),
                             available_or_evaluable_reports=n, uncovered_reports=len(members)-n,
                             available_or_evaluable_pct=100*n/len(members), source=FIELD_SPECS[key]))
    core.write("DEDUP_FEASIBILITY.tsv", rows)
    definition = rules_definition(db_sha)
    if RULE.exists():
        assert json.loads(RULE.read_text(encoding="utf-8"))["rule"] == definition
    else:
        payload = dict(
            frozen_at=datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(),
            status="FEASIBLE_STRICT_FINGERPRINT" if fingerprints else "NOT_RUN_DATA_LIMITED",
            rule=definition,
            strict_joint_coverage_union=len(fingerprints), distinct_selected_reports_union=len(active),
        )
        RULE.write_text(json.dumps(payload, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")
    print(f"Strict evaluability: {len(fingerprints)}/{len(active)} unique selected reports")


def pick_representative(cluster, demos):
    return max(cluster, key=lambda pid: ((exact_date(demos[pid][3]) or date.min), pid))


def compute_audit(arms, active, demos, fingerprints, groups):
    clusters = extract_groups(active, fingerprints)
    exclusions = set()
    signatures = {pid: tuple(pid in members for members in arms.values()) for cluster in clusters for pid in cluster}
    for cluster in clusters:
        assert len({demos[pid][0] for pid in cluster}) == len(cluster)
        assert len({signatures[pid] for pid in cluster}) == 1
        representative = pick_representative(cluster, demos)
        assert pick_representative(sorted(cluster, reverse=True), demos) == representative
        exclusions.update(cluster - {representative})
    assert len(exclusions) == sum(len(cluster) - 1 for cluster in clusters)
    rows = []
    evaluated = fingerprints.keys()
    for (comp, arm), members in {("both_pairs_union", "all"): active, **arms}.items():
        included = [c for c in clusters if c < members or c == members]
        n = len(members)
        num_evaluated = len(members & evaluated)
        n_multi = sum(map(len, included))
        removed = len(members & exclusions)
        assert removed == n_multi - len(included)
        assert n_multi <= num_evaluated <= n
        assert members - evaluated <= members - exclusions
        rows.append(dict(
            comparison=comp, arm=arm, selected_before=n, evaluable=num_evaluated,
            evaluable_pct=100*num_evaluated/n, not_covered=n-num_evaluated,
            evaluated_zero_other_strict_matches=num_evaluated-n_multi,
            possible_duplicate_clusters=len(included), reports_in_clusters=n_multi,
            reports_removed=removed, removed_pct_of_selected=100*removed/n,
            removed_pct_of_evaluable=100*removed/num_evaluated if num_evaluated else None,
            selected_after=n-removed,
            clusters_crossing_reporter_stratum=sum(len({groups[p][0] for p in c}) > 1 for c in included),
            clusters_crossing_receipt_quarter=sum(len({groups[p][1] for p in c}) > 1 for c in included),
        ))
    return rows, exclusions


def compare(context, exclusions):
    _, groups, cohorts, events, _ = context
    observed, cells = [], []
    reference_path = core.S4 / "03B_HP_CORRECTED_REPORTER_QUARTER_EFFECTS.tsv"
    refs = {(r["comparison"], r["pt"]): r for r in core.S4CORE.read(reference_path)
            if r["population"] == SCOPE}
    counts = [f"{s}_{arm}_{v}" for s in core.SCOPES for arm in ARMS for v in ("n", "events")]
    scope_fields = [*counts, "selected_strata", "both_arm_strata", "event_informative_strata"]
    for comp in core.PAIR:
        before = cohorts[SCOPE, comp]
        after = tuple(members - exclusions for members in before)
        for event in core.CORE:
            original, old_rows = core.fit("before_dedup", SCOPE, comp, event, before, events, groups)
            estimate, new_rows = core.fit("after_dedup", SCOPE, comp, event, after, events, groups)
            source = refs[comp, event]
            assert all(original[k] == int(source[k]) for k in scope_fields)
            assert all(math.isclose(original[k], float(source[k]), rel_tol=1e-9)
                       for k in ("ror_mh", "ci_low", "ci_high", "log_p"))
            for arm, selected_old, selected_new in zip(ARMS, before, after, strict=True):
                removed = selected_old - selected_new
                assert original[f"selected_{arm}_events"] - estimate[f"selected_{arm}_events"] == len(
                    removed & events[event]
                )
            result_fields = scope_fields + ["ror_mh", "ci_low", "ci_high", "p_cmh", "status",
                                            "estimation_limitation"]
            original_ror, dedup_ror = original["ror_mh"], estimate["ror_mh"]
            observed.append(dict(
                comparison=comp, pt=event, population=SCOPE, family_id="DEDUP_CORE_4", family_size=4,
                **{f"before_{k}": original[k] for k in result_fields},
                original_q_bh_12=source["q_bh_12"],
                **{f"after_{k}": estimate[k] for k in result_fields},
                **{f"before_{k}": v for k, v in core.summarize_support(old_rows).items()},
                **{f"after_{k}": v for k, v in core.summarize_support(new_rows).items()},
                either_after_both_arm_event_cell_lt_5=int(min(
                    estimate["both_arm_target_events"], estimate["both_arm_comparator_events"]
                ) < 5),
                log_p=estimate["log_p"],
                post_minus_pre_ror=dedup_ror-original_ror if dedup_ror is not None else None,
                ror_ratio_post_to_pre=dedup_ror/original_ror if dedup_ror is not None else None,
                original_source=str(reference_path.relative_to(ROOT)),
            ))
            cells.extend(old_rows + new_rows)
    assert len(observed) == 4 and len(cells) == 4 * 2 * 2 * len(core.CATS)
    core.S4CORE.q_values(observed, "after_q_bh")
    return observed, cells


def estimate(context, db_sha):
    frozen = json.loads(RULE.read_text(encoding="utf-8"))
    assert frozen["rule"] == rules_definition(db_sha)
    if frozen["status"] == "NOT_RUN_DATA_LIMITED":
        print("NOT_RUN_DATA_LIMITED: no reports meet all high-specificity fingerprint conditions")
        return
    arms, active, demos, _, _, _, _, fingerprints = evidence(context, with_ids=False)
    assert len(fingerprints) == frozen["strict_joint_coverage_union"]
    assert len(active) == frozen["distinct_selected_reports_union"]
    audit, exclusions = compute_audit(arms, active, demos, fingerprints, context[1])
    results, strata = compare(context, exclusions)
    core.write("DEDUP_AUDIT_SUMMARY.tsv", audit)
    core.write("DEDUP_CORE_ROR.tsv", results)
    core.write("DEDUP_STRATUM_COUNTS.tsv", strata)
    assert frozen_database_sha() == db_sha
    payload = dict(
        finished_at=datetime.now(ZoneInfo("Asia/Shanghai")).isoformat(),
        status="PASS", estimable=sum(row["after_status"] == "ESTIMABLE" for row in results),
        prespecified_estimates=4, database_sha256_before_and_after=db_sha,
        exact_reac_sets_match_sqlite=True, strict_fingerprint_evaluability_matches_frozen_plan=True,
        within_cluster_pairwise_membership_conserved=True, deterministic_recipient_check=True,
        selected_and_core_event_counts_reconciled=True, baseline_effects_and_support_match_stage4=True,
        input_rule_sha256=file_sha(RULE),
    )
    (RUN / "DEDUP_QA.json").write_text(json.dumps(payload, indent=2)+"\n", encoding="utf-8")
    print(f"Four fixed core effects. Suspected-cluster deletions: {len(exclusions)}/{len(active)}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("assess", "estimate"))
    phase = parser.parse_args().phase
    db_sha = frozen_database_sha()
    context = core.load_cohorts()
    (assess if phase == "assess" else estimate)(context, db_sha)


if __name__ == "__main__":
    main()
