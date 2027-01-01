#!/usr/bin/env python3
"""Stage 3 Bayesian signal analysis from the frozen Stage 1 SQLite database.

The analysis unit is one latest-version spontaneous report (CASEID represented
by one ``pid`` in the frozen ``cases`` table).  Study-drug groups are mutually
exclusive: a report containing two or more of the three study molecules is
excluded from the Bayesian matrix.  IC025 is a BCPNN/Dirichlet posterior
quantile and EBGM05 is a two-component Gamma--Poisson shrinker fitted once to
the complete PT matrix.  The flexible ``pvEBayes`` posterior is explicitly
reported as unavailable because its package and CVXR dependency are absent.
"""
from __future__ import annotations

import csv
import hashlib
import json
import math
import sqlite3
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import digamma, expit, gammaln, gammainc, logsumexp

ROOT = Path(__file__).resolve().parents[2]
STAGE2 = ROOT / "STAGE2_SIGNAL_EVALUATION"
OUT = ROOT / "STAGE3_CASE_BAYES"
DB = ROOT / "STAGE1_ANALYSIS/work/analysis.sqlite"
CORE6 = ["NAUSEA", "VOMITING", "DIARRHOEA", "CONSTIPATION", "DEHYDRATION", "ACUTE KIDNEY INJURY"]
GROUPS = ["orforglipron_ps", "semaglutide_ps", "tirzepatide_ps", "background"]
MOLECULES = {"orforglipron", "semaglutide", "tirzepatide"}
GROUP_LABEL = {
    "orforglipron_ps": "orforglipron PS",
    "semaglutide_ps": "semaglutide PS",
    "tirzepatide_ps": "tirzepatide PS",
    "background": "no study-molecule mention",
}
# A fixed, explicitly reported posterior draw count.  This is a Monte Carlo
# posterior quantile (not an MCMC fit); 1,000 draws keeps the full 38,661-cell
# matrix practical on the verified environment while retaining deterministic
# reproducibility via SEED.
DRAW_N = 1000
SEED = 20261118


def write_tsv(path: Path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        out = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def read_tsv(path: Path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def classify_reports(conn):
    cases = conn.execute(
        """SELECT c.pid,c.caseid,c.sex,c.age,c.age_cod,c.occp_cod,c.occr_country,
                  c.init_fda_dt,c.event_dt,c.rept_cod,s.reporttype
           FROM cases c JOIN source s ON s.pid=c.pid
           WHERE s.reporttype='1'"""
    ).fetchall()
    drugs = defaultdict(list)
    for row in conn.execute("SELECT pid,molecule,role,seq FROM drug"):
        drugs[row[0]].append(tuple(row[1:]))
    reactions = defaultdict(set)
    for pid, pt in conn.execute("SELECT pid,pt FROM reac"):
        reactions[pid].add(pt.upper())
    grouped = []
    excluded = 0
    multi_molecule_excluded = 0
    non_ps_study_excluded = 0
    for row in cases:
        molecules = {m for m, _, _ in drugs[row[0]] if m in MOLECULES}
        if len(molecules) > 1:
            excluded += 1
            multi_molecule_excluded += 1
            continue
        if not molecules:
            group = "background"
        else:
            molecule = next(iter(molecules))
            if not any(m == molecule and role == "PS" for m, role, _ in drugs[row[0]]):
                excluded += 1
                non_ps_study_excluded += 1
                continue
            group = molecule + "_ps"
        grouped.append({
            "pid": row[0], "caseid": row[1], "group": group,
            "events": reactions[row[0]], "sex": row[2] or "", "age": row[3] or "",
            "age_cod": row[4] or "", "occp_cod": row[5] or "",
            "occr_country": row[6] or "", "init_fda_dt": row[7] or "",
            "event_dt": row[8] or "", "rept_cod": row[9] or "",
        })
    return grouped, excluded, multi_molecule_excluded, non_ps_study_excluded


def pt_universe(conn):
    rows = conn.execute(
        """SELECT DISTINCT r.pt FROM reac r JOIN cases c ON c.pid=r.pid
           JOIN source s ON s.pid=c.pid WHERE s.reporttype='1' ORDER BY r.pt"""
    ).fetchall()
    return [r[0].upper() for r in rows]


def fit_gps(counts, expected):
    """Fit a two-component Gamma prior by marginal maximum likelihood.

    The exposure is the independence expected count E.  The likelihood is the
    exact Poisson-Gamma mixture marginal likelihood, optimized directly with
    bounded multi-start L-BFGS-B.  This avoids calling a method-of-moments
    approximation an MGPS fit.
    """
    x = np.asarray(counts, dtype=float)
    e = np.asarray(expected, dtype=float)
    ratio = max(float(x.sum() / e.sum()), 1e-8)
    starts = [
        np.log([0.1, 0.1 / ratio, 5.0, 5.0 / ratio, 1.0]),
        np.log([0.5, 0.5 / ratio, 10.0, 10.0 / ratio, 1.0]),
        np.log([0.05, 0.05 / ratio, 2.0, 2.0 / ratio, 1.0]),
    ]
    # Last parameter is an unconstrained mixing logit, so its start is not a
    # log weight even though using one keeps the parameter vector readable.
    starts = [s.astype(float) for s in starts]
    for s in starts:
        s[4] = 0.0
    def unpack(theta):
        return np.exp(theta[0]), np.exp(theta[1]), np.exp(theta[2]), np.exp(theta[3]), expit(theta[4])
    def objective(theta):
        a1, b1, a2, b2, w = unpack(theta)
        ll1 = (gammaln(x + a1) - gammaln(a1) - gammaln(x + 1)
               + a1 * math.log(b1) + x * np.log(e) - (x + a1) * np.log(b1 + e))
        ll2 = (gammaln(x + a2) - gammaln(a2) - gammaln(x + 1)
               + a2 * math.log(b2) + x * np.log(e) - (x + a2) * np.log(b2 + e))
        return float(-np.mean(logsumexp(np.vstack((ll1 + math.log(w), ll2 + math.log1p(-w))), axis=0)))
    best = None
    bounds = [(-6, 8), (-18, 8), (-6, 8), (-18, 8), (-8, 8)]
    for start in starts:
        result = minimize(objective, start, method="L-BFGS-B", bounds=bounds,
                          options={"maxiter": 300, "ftol": 1e-12, "gtol": 1e-7})
        if best is None or result.fun < best.fun:
            best = result
    if best is None or not best.success or not np.isfinite(best.fun):
        raise RuntimeError(f"Gamma-Poisson prior optimization failed: {best.message if best else 'no result'}")
    a1, b1, a2, b2, w = unpack(best.x)
    if a1 > a2:
        a1, a2, b1, b2, w = a2, a1, b2, b1, 1 - w
    return {"alpha": np.array([a1, a2]), "beta": np.array([b1, b2]),
            "weight": np.array([w, 1 - w]), "model": "two_gamma_poisson_marginal_mle",
            "converged": bool(best.success), "mean_ratio": ratio,
            "objective": float(best.fun), "iterations": int(best.nit)}


def ebgm_quantile(x, e, fit, q=0.05):
    alpha, beta, prior_w = fit["alpha"], fit["beta"], fit["weight"]
    logm = []
    for a, b in zip(alpha, beta):
        logm.append(gammaln(x + a) - gammaln(a) - gammaln(x + 1)
                    + a * math.log(b) + x * math.log(e) - (x + a) * math.log(b + e))
    post_w = np.exp(np.asarray(logm) + np.log(prior_w) - logsumexp(np.asarray(logm) + np.log(prior_w)))
    shapes = alpha + x
    rates = beta + e
    # EBGM is the geometric posterior mean, exp(E[log lambda]), as used by
    # Gamma--Poisson shrinkage.  The arithmetic posterior mean is not EBGM.
    ebgm = float(np.exp(np.sum(post_w * (digamma(shapes) - np.log(rates)))))
    lo, hi = 0.0, max(1.0, ebgm * 20)
    for _ in range(80):
        mid = (lo + hi) / 2
        cdf = float(np.sum(post_w * gammainc(shapes, rates * mid)))
        if cdf < q:
            lo = mid
        else:
            hi = mid
    return ebgm, (lo + hi) / 2


def ic_stats(a, b, c, d, rng):
    alpha = np.full(4, 0.5)
    posterior = alpha + np.array([a, b, c, d], dtype=float)
    draws = rng.dirichlet(posterior, size=DRAW_N)
    p11, p10, p01, p00 = draws.T
    denom = (p11 + p10) * (p11 + p01)
    samples = np.log2(np.maximum(p11 / denom, np.finfo(float).tiny))
    # With zero observed reports the raw point IC is undefined on the log
    # scale.  Keep the posterior IC025 (which remains estimable under the
    # Dirichlet prior), but serialize the point estimate as missing.
    ic = math.log2(a / ((a + b) * (a + c) / (a + b + c + d))) if a else ""
    return ic, float(np.quantile(samples, 0.025)), "Dirichlet(0.5) posterior Monte Carlo"


def main():
    conn = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    grouped, excluded, multi_molecule_excluded, non_ps_study_excluded = classify_reports(conn)
    pts = pt_universe(conn)
    assert len(grouped) > 0 and len(pts) > 10000
    counts = Counter(r["group"] for r in grouped)
    target = [r for r in grouped if r["group"] == "orforglipron_ps"]
    primary_ps = conn.execute("""SELECT count(DISTINCT c.pid) FROM cases c JOIN source s ON s.pid=c.pid
        JOIN drug d ON d.pid=c.pid WHERE s.reporttype='1' AND d.molecule='orforglipron' AND d.role='PS'""").fetchone()[0]
    primary_nausea = conn.execute("""SELECT count(DISTINCT c.pid) FROM cases c JOIN source s ON s.pid=c.pid
        JOIN drug d ON d.pid=c.pid JOIN reac r ON r.pid=c.pid WHERE s.reporttype='1' AND d.molecule='orforglipron' AND d.role='PS' AND r.pt='NAUSEA'""").fetchone()[0]
    primary_constipation = conn.execute("""SELECT count(DISTINCT c.pid) FROM cases c JOIN source s ON s.pid=c.pid
        JOIN drug d ON d.pid=c.pid JOIN reac r ON r.pid=c.pid WHERE s.reporttype='1' AND d.molecule='orforglipron' AND d.role='PS' AND r.pt='CONSTIPATION'""").fetchone()[0]
    assert primary_ps == 3047 and primary_nausea == 714 and primary_constipation == 331
    audit_fields = ["group", "label", "report_n", "pt_universe_n", "multi_molecule_excluded_n", "non_ps_study_excluded_n", "excluded_total_n", "primary_ps_n", "primary_nausea_n", "primary_constipation_n", "definition", "status"]
    audit = []
    definitions = {
        "orforglipron_ps": "spontaneous reporttype=1, exactly one study molecule present, that molecule has PS role",
        "semaglutide_ps": "spontaneous reporttype=1, exactly one study molecule present, that molecule has PS role",
        "tirzepatide_ps": "spontaneous reporttype=1, exactly one study molecule present, that molecule has PS role",
        "background": "spontaneous reporttype=1 with no orforglipron, semaglutide or tirzepatide mention",
    }
    for group in GROUPS:
        audit.append({"group": group, "label": GROUP_LABEL[group], "report_n": counts[group],
                      "pt_universe_n": len(pts), "multi_molecule_excluded_n": multi_molecule_excluded,
                      "non_ps_study_excluded_n": non_ps_study_excluded, "excluded_total_n": excluded,
                      "primary_ps_n": primary_ps, "primary_nausea_n": primary_nausea,
                      "primary_constipation_n": primary_constipation,
                      "definition": definitions[group], "status": "PASS"})
    write_tsv(OUT / "tables/07_BAYES_INPUT_AUDIT.tsv", audit_fields, audit)

    total_n = len(grouped)
    pt_counts = Counter(pt for row in grouped for pt in row["events"])
    group_pt_counts = {group: Counter(pt for row in grouped if row["group"] == group for pt in row["events"])
                       for group in GROUPS}
    row_map = defaultdict(list)
    for row in grouped:
        row_map[row["group"]].append(row)
    all_rows = []
    rng = np.random.default_rng(SEED)
    for pt in pts:
        total_pt = pt_counts[pt]
        for group in GROUPS:
            n_group = counts[group]
            a = group_pt_counts[group][pt]
            e = n_group * total_pt / total_n
            other = total_pt - a
            b, c, d = n_group - a, other, total_n - n_group - other
            if e <= 0:
                all_rows.append({"comparison_group": group, "group_label": GROUP_LABEL[group], "pt": pt,
                    "a": a, "b": b, "c": c, "d": d, "group_n": n_group, "total_n": total_n,
                    "pt_total_n": total_pt, "expected_e": e, "ic": "", "ic025": "",
                    "ebgm": "", "ebgm05": "", "flexible_eb_q05": "", "eb_method": "",
                    "ic_method": "", "parameterization": "", "software": "Python 3.13; NumPy/SciPy",
                    "status": "NOT_CALCULATED_ZERO_EXPECTED" if group != "background" else "NOT_CALCULATED_BACKGROUND"})
                continue
            ic, ic025, ic_method = ic_stats(a, b, c, d, rng)
            all_rows.append({"comparison_group": group, "group_label": GROUP_LABEL[group], "pt": pt,
                "a": a, "b": b, "c": c, "d": d, "group_n": n_group, "total_n": total_n,
                "pt_total_n": total_pt, "expected_e": e, "ic": ic, "ic025": ic025,
                "ebgm": "", "ebgm05": "", "flexible_eb_q05": "", "eb_method": "",
                "ic_method": ic_method, "parameterization": f"Dirichlet alpha=0.5; {DRAW_N} draws; seed={SEED}",
                    "software": "Python 3.13; NumPy/SciPy",
                    "status": "IC_COMPLETED_EB_PENDING" if group != "background" else "BACKGROUND_REFERENCE_ONLY"})
    fit_rows = [r for r in all_rows if r["expected_e"] > 0 and r["comparison_group"] in GROUPS[:3]]
    fit = fit_gps([r["a"] for r in fit_rows], [r["expected_e"] for r in fit_rows])
    for row in all_rows:
        if row["expected_e"] <= 0:
            continue
        mean, q05 = ebgm_quantile(row["a"], row["expected_e"], fit)
        row["ebgm"] = f"{mean:.8g}"
        row["ebgm05"] = f"{q05:.8g}"
        row["eb_method"] = fit["model"]
        row["flexible_eb_q05"] = "NOT_CALCULATED"
        row["status"] = ("COMPLETED_IC025_EBGM05"
                          if row["comparison_group"] in GROUPS[:3]
                          else "COMPLETED_IC025_EBGM05_BACKGROUND_REFERENCE")
    # Matrix-level invariants are deliberately checked after all four groups
    # are materialized, while the shrinker fit remains restricted to the three
    # named active-drug groups.
    assert sum(counts.values()) == total_n
    assert len(all_rows) == len(pts) * len(GROUPS)
    assert all(int(r["a"]) + int(r["b"]) + int(r["c"]) + int(r["d"]) == total_n for r in all_rows)
    assert all(int(r["a"]) <= int(r["group_n"]) and int(r["a"]) <= int(r["pt_total_n"]) for r in all_rows)
    full_fields = list(all_rows[0])
    write_tsv(OUT / "tables/08_BAYES_FULL_PT.tsv", full_fields, all_rows)
    core = [r for r in all_rows if r["pt"] in CORE6 and r["comparison_group"] in GROUPS[:3]]
    core_fields = full_fields + ["sparse_flag", "ror_direction", "stage2_ror_shared_background", "stage2_ror_orforglipron_vs_active_comparator"]
    stage2_comparator = {}
    for row in read_tsv(STAGE2 / "tables/pt_exploration_all.tsv"):
        if row["pt"].upper() in CORE6 and row["comparison"] in ("semaglutide", "tirzepatide", "background"):
            stage2_comparator[row["comparison"], row["pt"].upper()] = row.get("ror", "")
    stage2_background = {}
    for row in read_tsv(STAGE2 / "tables/pt_heatmap.tsv"):
        if row["pt"].upper() in CORE6 and row["drug"] in ("orforglipron", "semaglutide", "tirzepatide"):
            stage2_background[row["drug"], row["pt"].upper()] = row.get("ror", "")
    for row in core:
        row["sparse_flag"] = "1" if row["a"] < 3 else "0"
        row["ror_direction"] = "NA" if row["ic"] == "" else ("up" if float(row["ic"]) > 0 else "down")
        comp = row["comparison_group"].replace("_ps", "")
        row["stage2_ror_shared_background"] = stage2_background.get((comp, row["pt"]), "")
        row["stage2_ror_orforglipron_vs_active_comparator"] = (
            stage2_comparator.get((comp, row["pt"]), "") if comp in ("semaglutide", "tirzepatide") else "")
    write_tsv(OUT / "tables/09_BAYES_CORE6.tsv", core_fields, core)
    # Independent arithmetic fixture: Gamma(1, rate=1) prior, x=0 and E=1
    # gives Gamma(1, rate=2) posterior.  The geometric mean is exp(psi(1))/2
    # and the 5% quantile is -log(0.95)/2.  This catches accidental use of an
    # arithmetic posterior mean or an incorrect quantile parameterization.
    fixture_fit = {"alpha": np.array([1.0]), "beta": np.array([1.0]), "weight": np.array([1.0])}
    fixture_ebgm, fixture_ebgm05 = ebgm_quantile(0, 1.0, fixture_fit)
    expected_fixture_ebgm = math.exp(float(digamma(1.0))) / 2.0
    expected_fixture_ebgm05 = -math.log(0.95) / 2.0
    fixture_ok = (math.isclose(fixture_ebgm, expected_fixture_ebgm, rel_tol=1e-8)
                  and math.isclose(fixture_ebgm05, expected_fixture_ebgm05, rel_tol=1e-8))
    if not fixture_ok:
        raise AssertionError("Gamma posterior fixture failed")
    write_tsv(OUT / "provenance/07_BAYES_FIXTURE_QA.tsv",
              ["fixture", "expected_ebgm", "observed_ebgm", "expected_ebgm05", "observed_ebgm05", "status"],
              [{"fixture": "Gamma(1,1)+Poisson(x=0,E=1)",
                "expected_ebgm": expected_fixture_ebgm, "observed_ebgm": fixture_ebgm,
                "expected_ebgm05": expected_fixture_ebgm05, "observed_ebgm05": fixture_ebgm05,
                "status": "PASS"}])
    qa = {
        "status": "PASS",
        "matrix_rows": len(all_rows), "core6_rows": len(core), "pt_universe_n": len(pts),
        "groups": {g: counts[g] for g in GROUPS},
        "matrix_groups": GROUPS,
        "fit_groups": GROUPS[:3],
        "fit_cells": len(fit_rows),
        "background_reference_rows": len(pts),
        "multi_molecule_excluded_n": multi_molecule_excluded,
        "non_ps_study_excluded_n": non_ps_study_excluded,
        "excluded_total_n": excluded,
        "ic_method": "Dirichlet(0.5) BCPNN posterior Monte Carlo, IC025 2.5th percentile",
        "eb_method": fit["model"], "eb_prior_alpha": fit["alpha"].tolist(),
        "eb_prior_beta": fit["beta"].tolist(), "eb_prior_weight": fit["weight"].tolist(),
        "eb_optimizer": {"converged": fit["converged"], "iterations": fit["iterations"],
                          "objective_mean_nll": fit["objective"]},
        "ebgm_definition": "geometric posterior mean exp(E[log lambda|x,E]) under the fitted Gamma-mixture posterior",
        "ebgm05_definition": "5th percentile of posterior mixture Gamma rates using E as Poisson exposure",
        "independent_fixture": "PASS: Gamma(1,1)+Poisson(x=0,E=1), geometric mean and 5% quantile",
        "flexible_eb": "NOT_CALCULATED: pvEBayes/CVXR unavailable in frozen environment",
        "seed": SEED, "draws": DRAW_N,
    }
    (OUT / "provenance/07_BAYES_QA.json").write_text(json.dumps(qa, indent=2) + "\n", encoding="utf-8")
    report = f"""# 贝叶斯信号分析 QA

本轮使用冻结 SQLite 的最新 CASEID 报告。三种研究药物组要求恰有一种研究药物被提及且该药物行角色为 PS。含两种或更多研究药物的报告排除 {multi_molecule_excluded} 份；仅提及一种研究药物但该药物没有 PS 行的报告排除 {non_ps_study_excluded} 份，排除合计 {excluded} 份。未提及三药的自发报告组成背景组。完整矩阵包含 {len(all_rows)} 个 PT×药物组行，PT 全集 {len(pts)}，四组报告数为 {dict(counts)}。

IC025 使用四格 Dirichlet(0.5) 后验，对每格按 BCPNN 信息成分计算，采用固定种子 {SEED} 的 {DRAW_N} 次后验抽样并取 2.5% 分位数。a=0 时原始点 IC 不可定义，但保留有先验支持的 IC025；它不是 ROR、PRR 或加 0.5 点估计的替代物。

EBGM05 使用三种研究药物互斥组和全部 PT 的期望计数 E 拟合一个两成分 Gamma–Poisson 先验；拟合为精确 Poisson–Gamma 混合边际似然的有界多起点 L-BFGS-B 优化，背景组在完整矩阵中作为参考行输出但不参与先验拟合。EBGM 点值严格定义为后验混合分布的几何后验均值 exp(E[log lambda|x,E])，EBGM05 为该后验的 5% 分位数。模型参数见 `provenance/07_BAYES_QA.json`。该列是本项目明确实现的 Gamma–Poisson 收缩量，不能等同于未运行的 `pvEBayes` flexible EB。

`flexible_eb_q05` 标记为 NOT_CALCULATED，因为冻结环境没有经验证的 pvEBayes/CVXR。AKI 的两份目标报告保留 sparse 标记。完整矩阵的期望计数 E 使用四组互斥报告的 pooled PT margin；`09_BAYES_CORE6.tsv` 另列 Stage 2 共享背景 ROR 与原始 orforglipron-vs-active comparator ROR，二者定义不同，仅用于方向核对，不与 IC025 或 EBGM05 合并。
"""
    (OUT / "reports/10_BAYES_QA_CN.md").write_text(report, encoding="utf-8")
    print(json.dumps(qa, ensure_ascii=False))


if __name__ == "__main__":
    main()
