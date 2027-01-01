"""Complete case-level PT families and a separate, shared-background report profile."""
import argparse
from collections import Counter
from functools import lru_cache
import math
import sys

import numpy as np
from scipy.special import gammaln, logsumexp
from statsmodels.stats.contingency_tables import Table2x2

from stage2_common import STAGE, STAGE1, TABLES, connect, read_tsv, write_tsv
sys.path.insert(0, str(STAGE1 / "scripts"))
from analysis_utils import bh_logp, fmt_prob_log, ror_ci, fisher_logp

FIXED = {r["pt"].upper():r["pt"] for r in read_tsv(STAGE1 / "config/endpoint_dictionary.tsv")}
NAMES = ("orforglipron", "semaglutide", "tirzepatide")
ALPHA_95 = 1.959963984540054
# Only explicitly listed terms are labeled as reporting/product-use topics.
PRODUCT = {"DRUG INEFFECTIVE", "PRODUCT USE IN UNAPPROVED INDICATION", "PRODUCT USE ISSUE",
           "INAPPROPRIATE SCHEDULE OF PRODUCT ADMINISTRATION", "OFF LABEL USE",
           "PRODUCT DOSE OMISSION ISSUE", "INCORRECT DOSE ADMINISTERED", "MEDICATION ERROR",
           "WRONG TECHNIQUE IN PRODUCT USAGE PROCESS", "PRODUCT ADMINISTRATION ERROR",
           "ACCIDENTAL UNDERDOSE", "ACCIDENTAL OVERDOSE", "WRONG DOSE ADMINISTERED"}
ARMS = {
    "target_background": "op=1",
    "background": "o=0",
    "target_semaglutide": "op=1 AND s=0",
    "semaglutide": "sp=1 AND o=0",
    "target_tirzepatide": "op=1 AND t=0",
    "tirzepatide": "tp=1 AND o=0",
    "common_background": "o+s+t=0",
    "common_orforglipron": "op=1 AND o+s+t=1",
    "common_semaglutide": "sp=1 AND o+s+t=1",
    "common_tirzepatide": "tp=1 AND o+s+t=1",
}
FIELDS = ("comparison","pt","term_context","a","b","c","d","n_target","n_comparator",
          "ror","ci_low","ci_high","prr","prr_ci_low","prr_ci_high","p_fisher","log10_p",
          "bh_full","bonferroni_full","zero_correction","sparse","no_variation","upward_priority")


def universe(con):
    return [pt for pt, in con.execute("""
        SELECT DISTINCT r.pt FROM source s JOIN reac r USING(pid)
        WHERE s.reporttype='1' ORDER BY r.pt
    """)]


def freeze():
    with connect() as con:
        pts = universe(con)
    f = TABLES / "pt_universe.tsv"
    rows = [(i, pt) for i, pt in enumerate(pts, 1)]
    if f.exists():
        assert [r["pt"] for r in read_tsv(f)] == pts, "Previously frozen PT universe differs."
    else:
        write_tsv(f, ("index", "pt"), rows)
    print(f"Frozen PT family: {len(pts)} distinct terms.")


def materialize(con):
    con.executescript("""
        CREATE TEMP TABLE flags AS
        SELECT s.pid,
          coalesce(max(d.molecule='orforglipron'),0) o,
          coalesce(max(d.molecule='semaglutide'),0) s,
          coalesce(max(d.molecule='tirzepatide'),0) t,
          coalesce(max(d.molecule='orforglipron' AND d.role='PS'),0) op,
          coalesce(max(d.molecule='semaglutide' AND d.role='PS'),0) sp,
          coalesce(max(d.molecule='tirzepatide' AND d.role='PS'),0) tp
        FROM source s LEFT JOIN drug d USING(pid) WHERE s.reporttype='1' GROUP BY s.pid;
        CREATE UNIQUE INDEX flags_pid ON flags(pid);
        CREATE TEMP TABLE groups(arm TEXT, pid INTEGER, PRIMARY KEY(arm,pid)) WITHOUT ROWID;
    """)
    for arm, criterion in ARMS.items():
        con.execute(f"INSERT INTO groups SELECT ?,pid FROM flags WHERE {criterion}", (arm,))
    count = dict(con.execute("SELECT arm,count(*) FROM groups GROUP BY 1"))
    ptfreq = {arm: {} for arm in ARMS}
    for arm, pt, n in con.execute("""
        SELECT g.arm,r.pt,count(*) FROM groups g JOIN reac r USING(pid) GROUP BY 1,2
    """):
        ptfreq[arm][pt] = n
    aliases = dict(con.execute("SELECT arm, count(*) FROM groups WHERE arm LIKE 'common_%' GROUP BY 1"))
    assert sum(aliases.values()) == con.execute(
        "SELECT count(*) FROM groups WHERE arm LIKE 'common_%'").fetchone()[0]
    assert not con.execute("""SELECT pid FROM groups WHERE arm LIKE 'common_%'
        GROUP BY pid HAVING count(*)>1 LIMIT 1""").fetchone()
    mention_ht = con.execute("SELECT count(*) FROM flags WHERE o+s+t>1").fetchone()[0]
    return count, ptfreq, mention_ht


def cells(arm, comp, pt, count, ptfreq):
    a = ptfreq[arm].get(pt, 0)
    c = ptfreq[comp].get(pt, 0)
    return (a, count[arm]-a, c, count[comp]-c)


@lru_cache(maxsize=40000)
def exact(a, nt, nc, events):
    """Compute probability-ordered Fisher using a vector of feasible cells."""
    low, high = max(0, events-nc), min(nt, events)
    x = np.arange(low, high+1, dtype=np.int64)
    complement = events-x
    log_mass = -gammaln(x+1)-gammaln(nt-x+1)-gammaln(complement+1)-gammaln(nc-complement+1)
    best = log_mass[a-low]
    return min(0.0, float(logsumexp(log_mass[log_mass<=best+1e-8])-logsumexp(log_mass)))


def prr_ci(a, b, c, d):
    if min(a,b,c,d)==0:
        a,b,c,d = (v+0.5 for v in (a,b,c,d))
    prr = (a/(a+b))/(c/(c+d))
    half_width = ALPHA_95 * math.sqrt(1/a-1/(a+b)+1/c-1/(c+d))
    return prr, prr*math.exp(-half_width), prr*math.exp(half_width)


def term_context(pt):
    return ("prespecified" if pt in FIXED else "selected_product_use_or_performance"
            if pt in PRODUCT else "unclassified_PT")


def infer(raw):
    a,b,c,d = raw
    if a+c == 0 or b+d == 0:
        return (("",)*6, 0.0, 0, 1)
    ror,lo,hi,corrected = ror_ci(a,b,c,d)
    return ((ror,lo,hi,*prr_ci(*raw)), exact(a,a+b,c+d,a+c), int(corrected), 0)


def validate_fixed(prespecified):
    old = read_tsv(STAGE1/"tables/primary_six_pt.tsv") + read_tsv(STAGE1/"tables/active_comparators.tsv")
    expected = {(r["comparison"],r["pt"].upper()): r for r in old}
    evidence = []
    for (comparison,pt), row in prespecified.items():
        a,b,c,d,estimate,lp = row
        ref = expected[(comparison,pt)]
        assert tuple(map(int,[ref[k] for k in "abcd"])) == (a,b,c,d)
        assert math.isclose(float(ref["ror"]), estimate[0], rel_tol=1e-5)
        assert abs(fisher_logp(a,b,c,d)-lp) < 1e-6
        t = Table2x2([[a,b],[c,d]], shift_zeros=False)
        contrast = (t.riskratio, *t.riskratio_confint())
        assert np.allclose(contrast, estimate[3:], rtol=1e-8)
        evidence.append((comparison,pt,a,b,c,d,ref["ror"],*contrast,"PASS"))
    write_tsv(TABLES/"prr_independent_qa.tsv", ("comparison","pt","a","b","c","d","stage1_ror",
              "statsmodels_prr","statsmodels_ci_low","statsmodels_ci_high","status"), evidence)


def heatmap(count, ptfreq):
    old = read_tsv(STAGE1/"tables/all_pt_frequency.tsv")
    top15 = [r["pt"].upper() for r in old if r["analysis_set"]=="target_spontaneous_ps" and r["top15"]=="1"]
    assert len(top15)==15
    rows = []
    for order,pt in enumerate(dict.fromkeys([*FIXED,*top15]),1):
        for drug in NAMES:
            arm, comp = f"common_{drug}", "common_background"
            a,b,c,d = cells(arm,comp,pt,count,ptfreq)
            no_information = int(a+c==0 or b+d==0)
            ror,lo,hi,correction = ("","","",0) if no_information else ror_ci(a,b,c,d)
            rows.append((FIXED.get(pt,pt.capitalize()),drug,a+b,c+d,a,b,c,d,ror,lo,hi,
                         math.log2(ror) if ror!="" else "",order,int(correction),no_information,term_context(pt)))
    write_tsv(TABLES/"pt_heatmap.tsv", ("pt","drug","n_drug","n_background","a","b","c","d",
              "ror","ci_low","ci_high","log2_ror","sort_order","zero_correction","no_variation","term_context"),rows)


def analyze():
    pts = [r["pt"] for r in read_tsv(TABLES/"pt_universe.tsv")]
    with connect() as con:
        assert pts == universe(con), "Frozen PT universe differs."
        count, ptfreq, excluded = materialize(con)
    write_tsv(TABLES/"pt_arm_counts.tsv", ("arm","reports"),sorted(count.items()))
    write_tsv(TABLES/"pt_common_background_flow.tsv", ("metric","reports"),
              [("eligible_spontaneous_multi_drug_mentions_excluded",excluded),
               *((k,count[k]) for k in count if k.startswith("common_"))])
    write_tsv(TABLES/"pt_frequency_by_arm.tsv", ("arm","pt","reports_with_pt","denominator"),
              ((arm,pt,n,count[arm]) for arm in ARMS for pt,n in sorted(ptfreq[arm].items())))
    all_rows, fixed_rows, check, summaries = [], [], {}, []
    for comp in ("background","semaglutide","tirzepatide"):
        arm = f"target_{comp}"
        tables = [cells(arm,comp,pt,count,ptfreq) for pt in pts]
        results = [infer(table) for table in tables]
        adj = bh_logp([r[1] for r in results])
        counts = Counter()
        for pt, raw, result, q in zip(pts,tables,results,adj):
            a,b,c,d = raw
            estimate, lp, correction, invariant = result
            positive = bool(a>=3 and not invariant and estimate[1]>1 and q<math.log(0.05))
            counts["upward_priority"] += positive
            counts["no_variation"] += invariant
            counts["sparse"] += min(a,c)<5
            row = (comp,pt,term_context(pt),*raw,a+b,c+d,*estimate,fmt_prob_log(lp),lp/math.log(10),
                   fmt_prob_log(q),fmt_prob_log(min(0.0,lp+math.log(len(pts)))),
                   correction,int(min(a,c)<5),invariant,int(positive))
            all_rows.append(row)
            if pt in FIXED:
                check[comp,pt] = (*raw,estimate,lp)
                fixed_rows.append(row[:15]+row[19:22])
        summaries.append((comp,len(pts),count[arm],count[comp],counts["upward_priority"],
                          counts["no_variation"],counts["sparse"]))
    validate_fixed(check)
    write_tsv(TABLES/"pt_exploration_all.tsv",FIELDS,all_rows)
    write_tsv(TABLES/"prr_primary_18.tsv",FIELDS[:15]+FIELDS[19:22],fixed_rows)
    write_tsv(TABLES/"pt_exploration_summary.tsv",
              ("comparison","family_n","n_target","n_comparator","upward_priority","no_variation","sparse"),summaries)
    heatmap(count,ptfreq)
    print(f"{len(all_rows)} complete exploration results; 18 primary ROR/Fisher/PRR rows independently matched.")


def display_only():
    with connect() as con:
        count, ptfreq, _ = materialize(con)
    heatmap(count, ptfreq)
    print("Prepared the fixed three-drug display without running full-PT inference.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("freeze","display","analyze"))
    args = parser.parse_args()
    {"freeze":freeze,"display":display_only,"analyze":analyze}[args.mode]()
