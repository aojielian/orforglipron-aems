#!/usr/bin/env python3
"""Fixed six-PT ROR analyses, active comparators, and BH-adjusted evidence."""
from __future__ import annotations
import argparse, csv, math, sqlite3
from pathlib import Path
from analysis_utils import ENDPOINTS, fisher_logp, ror_ci, bh_logp, fmt_num, fmt_prob_log
from importlib import import_module

ROOT=Path(__file__).resolve().parents[1]; OUT=ROOT/"tables"
desc = import_module("03_describe")

def add_where(sql, where): return sql + " AND " + where

def no_overlap(sql, mol):
    return sql + f" AND NOT EXISTS (SELECT 1 FROM drug z WHERE z.pid=c.pid AND z.molecule='{mol}')"

def unique_bg_sql(spont=True):
    base=desc.cohort_sql("background",spont)
    # Same molecular suspect rule as the target unique-molecule sensitivity.
    return base + " AND EXISTS (SELECT 1 FROM drug s WHERE s.pid=c.pid AND COALESCE(s.molecule,'')<>'' AND upper(s.role)='PS') AND NOT EXISTS (SELECT 1 FROM drug s WHERE s.pid=c.pid AND COALESCE(s.molecule,'')='' AND upper(s.role) IN ('PS','SS')) AND NOT EXISTS (SELECT 1 FROM drug s WHERE s.pid=c.pid AND COALESCE(s.compound,0)=1 AND upper(s.role) IN ('PS','SS')) AND (SELECT count(DISTINCT lower(s.molecule)) FROM drug s WHERE s.pid=c.pid AND COALESCE(s.molecule,'')<>'' AND upper(s.role) IN ('PS','SS'))=1"

def event_n_temp(con, member_table, pt):
    return con.execute(f"SELECT count(*) FROM reac r JOIN {member_table} m USING(pid) WHERE r.pt=?",
                       (pt,)).fetchone()[0]


def get_pair(con, target_sql, comp_sql, name, scenario):
    # Materialize each arm once.  This keeps the repeated six-PT queries bounded
    # on the 580k-report background and uses the indexed reac.pt/pid table.
    con.execute("DROP TABLE IF EXISTS temp._stage_target")
    con.execute("DROP TABLE IF EXISTS temp._stage_comp")
    con.execute(f"CREATE TEMP TABLE _stage_target AS SELECT pid FROM ({target_sql})")
    con.execute(f"CREATE TEMP TABLE _stage_comp AS SELECT pid FROM ({comp_sql})")
    con.execute("CREATE INDEX temp._stage_target_pid ON _stage_target(pid)")
    con.execute("CREATE INDEX temp._stage_comp_pid ON _stage_comp(pid)")
    assert not con.execute("SELECT 1 FROM _stage_target JOIN _stage_comp USING(pid) LIMIT 1").fetchone()
    nt=int(con.execute("SELECT count(*) FROM _stage_target").fetchone()[0]); nc=int(con.execute("SELECT count(*) FROM _stage_comp").fetchone()[0])
    rows=[]
    for pt in ENDPOINTS:
        a=event_n_temp(con,"_stage_target",pt); c=event_n_temp(con,"_stage_comp",pt); b=nt-a; d=nc-c
        if nt==0 or nc==0:
            est=lo=hi=None; lp=None; zero=False
        else:
            est,lo,hi,zero=ror_ci(a,b,c,d); lp=fisher_logp(a,b,c,d)
        rows.append({"analysis_set":scenario,"comparison":name,"pt":pt,"a":a,"b":b,"c":c,"d":d,"n_target":nt,"n_background":nc,"n_comparator":nc,"ror":fmt_num(est),"ci_low":fmt_num(lo),"ci_high":fmt_num(hi),"p":fmt_prob_log(lp),"p_log10":fmt_num(lp/math.log(10)) if lp is not None else "","_logp":lp,"q_family":"","q_18":"","signal":"NOT_ESTIMABLE" if nt==0 or nc==0 else "","zero_cell":"1" if zero else "0","sparse":"1" if min(a,c)<5 else "0"})
    return rows

def fmt_q(lp): return fmt_prob_log(lp) if lp is not None else ""
def apply_q(rows, q18=False):
    by={}
    for i,r in enumerate(rows): by.setdefault((r["analysis_set"],r["comparison"]),[]).append(i)
    for key,ix in by.items():
        q=bh_logp([rows[i]["_logp"] for i in ix])
        for j,lq in zip(ix,q):
            rows[j]["q_family"]=fmt_q(lq)
            # signal is deliberately a fixed threshold rule, not a conclusion.
            if rows[j]["signal"] != "NOT_ESTIMABLE":
                rows[j]["signal"]="PASS" if rows[j]["a"]>=3 and float(rows[j]["ci_low"])>1 and lq is not None and lq<math.log(.05) else "NO"
    if q18:
        ix=[i for i,r in enumerate(rows) if r["comparison"] in {"background","semaglutide","tirzepatide"} and r["analysis_set"]=="primary_spontaneous_ps"]
        q=bh_logp([rows[i]["_logp"] for i in ix])
        for j,lq in zip(ix,q): rows[j]["q_18"]=fmt_q(lq)

def clean(rows):
    fields=["analysis_set","comparison","pt","a","b","c","d","n_target","n_background","n_comparator","overlap_excluded","ror","ci_low","ci_high","p","p_log10","q_family","q_18","signal","zero_cell","sparse"]
    return [{k:r.get(k,"") for k in fields} for r in rows]

def write(path, rows):
    path.parent.mkdir(parents=True,exist_ok=True)
    fields=list(rows[0].keys()) if rows else []
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n"); w.writeheader(); w.writerows(rows)

def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--db",default=str(ROOT/"work"/"analysis.sqlite")); args=ap.parse_args()
    con=sqlite3.connect(args.db); con.row_factory=sqlite3.Row
    rows=[]; active=[]; sens=[]
    t=desc.cohort_sql("orforglipron_ps",True); bg=desc.cohort_sql("background",True)
    for comp,cs in [("background",bg),("semaglutide",desc.cohort_sql("semaglutide_ps",True)),("tirzepatide",desc.cohort_sql("tirzepatide_ps",True))]:
        if comp!="background":
            # Pairwise groups are disjoint by any mention of either active molecule.
            tpair=no_overlap(t,comp)
            cpair=no_overlap(cs,"orforglipron")
            rr=get_pair(con,tpair,cpair,comp,"primary_spontaneous_ps")
            rows.extend(rr); active.extend(rr)
        else:
            rows.extend(get_pair(con,t,bg,comp,"primary_spontaneous_ps"))
    apply_q(rows,True)
    # Compulsory sensitivity branches.  Each branch retains the same endpoint and
    # inferential definition; only membership changes.
    t_all=desc.cohort_sql("orforglipron_ps",False); b_all=desc.cohort_sql("background",False)
    t_psss=desc.cohort_sql("orforglipron_psss",True); b_psss=bg
    t_unique=desc.cohort_sql("orforglipron_unique",True); b_unique=unique_bg_sql(True)
    sens_pairs=[("all_type_ps",t_all,b_all),("spontaneous_psss",t_psss,b_psss),("spontaneous_unique_molecule",t_unique,b_unique)]
    for scen,ts,bs in sens_pairs: sens.extend(get_pair(con,ts,bs,"background",scen))
    # US occurrence, and quarterly first-receipt strata.
    for scen,ts,bs in [("us_occurrence",add_where(t,"upper(COALESCE(c.occr_country,''))='US'"),add_where(bg,"upper(COALESCE(c.occr_country,''))='US'")),
                       ("q2",add_where(t,"substr(c.init_fda_dt,1,6) IN ('202604','202605','202606')"),add_where(bg,"substr(c.init_fda_dt,1,6) IN ('202604','202605','202606')")),
                       ("q3",add_where(t,"substr(c.init_fda_dt,1,6) IN ('202607','202608','202609')"),add_where(bg,"substr(c.init_fda_dt,1,6) IN ('202607','202608','202609')"))]:
        sens.extend(get_pair(con,ts,bs,"background",scen))
    # Prespecified source-unknown sensitivity.  Unknown/missing XML source is
    # retained only here and is never silently recoded as spontaneous.
    tun=t.replace("s.reporttype='1'", "(s.reporttype='1' OR s.reporttype IS NULL OR trim(s.reporttype)='' OR upper(trim(s.reporttype)) IN ('4','UNKNOWN'))")
    bun=bg.replace("s.reporttype='1'", "(s.reporttype='1' OR s.reporttype IS NULL OR trim(s.reporttype)='' OR upper(trim(s.reporttype)) IN ('4','UNKNOWN'))")
    sens.extend(get_pair(con,tun,bun,"background","spontaneous_plus_unknown"))
    # Apply the same fixed sensitivity definitions to each active comparator.
    for comp in ("semaglutide","tirzepatide"):
        cmp_ps = desc.cohort_sql(comp+"_ps",True)
        for scen, ts0, cs0 in [
            ("spontaneous_psss", desc.cohort_sql("orforglipron_psss",True), desc.cohort_sql(comp+"_psss",True)),
            ("spontaneous_unique_molecule", desc.cohort_sql("orforglipron_unique",True), desc.cohort_sql(comp+"_unique",True)),
            ("us_occurrence", add_where(t,"upper(COALESCE(c.occr_country,''))='US'"), add_where(cmp_ps,"upper(COALESCE(c.occr_country,''))='US'")),
            ("q2", add_where(t,"substr(c.init_fda_dt,1,6) IN ('202604','202605','202606')"), add_where(cmp_ps,"substr(c.init_fda_dt,1,6) IN ('202604','202605','202606')")),
            ("q3", add_where(t,"substr(c.init_fda_dt,1,6) IN ('202607','202608','202609')"), add_where(cmp_ps,"substr(c.init_fda_dt,1,6) IN ('202607','202608','202609')")),
        ]:
            sens.extend(get_pair(con,no_overlap(ts0,comp),no_overlap(cs0,"orforglipron"),comp,scen))
    # Weight-management restriction for target and active drugs. Background is
    # restricted independently to the comparator's own explicit indication rows.
    for comp in ("semaglutide","tirzepatide"):
        ts=desc.cohort_sql("orforglipron_ps",True,True); cs=desc.cohort_sql(comp+"_ps",True,True)
        ts=no_overlap(ts,comp); cs=no_overlap(cs,"orforglipron")
        sens.extend(get_pair(con,ts,cs,comp,"weight_management"))
    apply_q(sens,False)
    primary=clean([r for r in rows if r["comparison"]=="background"]); active_out=clean(active); sens_out=clean(sens)
    write(OUT/"primary_six_pt.tsv",primary)
    write(OUT/"active_comparators.tsv",active_out)
    write(OUT/"sensitivity_all.tsv",sens_out)
    # Internal compact row margins used by QA, no pids.
    qa=[]
    for r in primary+active_out+sens_out:
        qa.append({"analysis_set":r["analysis_set"],"comparison":r["comparison"],"pt":r["pt"],"target_margin":int(r["a"])+int(r["b"]),"background_margin":int(r["c"])+int(r["d"]),"n_target":r["n_target"],"n_background":r["n_background"],"margin_pass":"1" if int(r["a"])+int(r["b"])==int(r["n_target"]) and int(r["c"])+int(r["d"])==int(r["n_background"]) else "0"})
    write(OUT/"statistical_margins.tsv",qa)
    con.close()

if __name__=="__main__": main()
