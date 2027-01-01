"""Exact-table inference for the frozen six endpoints."""
import math
from scipy.special import gammaln, logsumexp
from common import CONFIG, read_tsv

ENDPOINTS = [r["pt"].upper() for r in read_tsv(CONFIG / "endpoint_dictionary.tsv")]

def fmt_num(x, digits=6):
    if x is None or not math.isfinite(float(x)):
        return ""
    return f"{float(x):.{digits}g}"

def fmt_prob_log(logp):
    """Render a probability without ever writing an artificial exact zero."""
    if logp is None or not math.isfinite(logp):
        return ""
    if logp > -700:
        return f"{math.exp(logp):.6g}"
    e = math.floor(logp / math.log(10))
    mant = math.exp(logp - e * math.log(10))
    return f"{mant:.6g}e{e}"

def _logchoose(n, k):
    if k < 0 or k > n:
        return -math.inf
    return float(gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1))

def fisher_logp(a, b, c, d):
    """Two-sided Fisher p in log space, avoiding float underflow."""
    a, b, c, d = [int(x) for x in (a, b, c, d)]
    n1 = a + b
    n2 = c + d
    col1 = a + c
    n = n1 + n2
    lo, hi = max(0, n1 + col1 - n), min(n1, col1)
    obs = _logchoose(n1, a) + _logchoose(n2, col1 - a) - _logchoose(n, col1)
    logs = []
    for x in range(lo, hi + 1):
        lp = _logchoose(n1, x) + _logchoose(n2, col1 - x) - _logchoose(n, col1)
        if lp <= obs + 1e-8:
            logs.append(lp)
    return min(0.0, float(logsumexp(logs)))

def ror_ci(a, b, c, d):
    zero = min(a, b, c, d) == 0
    aa, bb, cc, dd = [x + 0.5 for x in (a, b, c, d)] if zero else [a, b, c, d]
    est = (aa * dd) / (bb * cc)
    se = math.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
    lo, hi = math.exp(math.log(est) - 1.959963984540054 * se), math.exp(math.log(est) + 1.959963984540054 * se)
    return est, lo, hi, zero

def bh_logp(logps):
    """BH q-values represented as log probabilities, preserving tiny values."""
    valid = [(i, x) for i, x in enumerate(logps) if x is not None and math.isfinite(x)]
    if not valid:
        return [None] * len(logps)
    ordered = sorted(valid, key=lambda z: z[1])
    out = [None] * len(logps)
    running = math.inf
    m = len(logps)
    for rank in range(len(ordered) - 1, -1, -1):
        i, lp = ordered[rank]
        # min(1, p*m/rank) in log space
        running = min(running, lp + math.log(m / (rank + 1)))
        out[i] = min(0.0, running)
    return out

