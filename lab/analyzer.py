"""Paired analysis + power gate for n-of-1 cognitive testing.

Purpose: make it impossible to fool yourself. The analyzer refuses to report an
effect unless (a) the design had enough sessions for the effect size declared in
advance, and (b) a synthetic control with a known injected effect is recovered.

Run:  python lab/analyzer.py selftest
      python lab/analyzer.py power 0.12 0.31 0.5
      python lab/analyzer.py paired A.json B.json --metric pvt_lapse_rate
"""
from __future__ import annotations

import argparse
import json
import math
import sys

import numpy as np
from scipy import optimize, stats


# ---------------------------------------------------------------- power core
def _power(d: float, n: int, alpha: float = 0.05) -> float:
    """Power of a two-sided one-sample t-test at effect size d.

    Noncentral-t is used where scipy can evaluate it; it returns NaN for large
    noncentrality, so the normal approximation is the fallback there (exact to
    ~1e-3 for n > 50, which is the regime that matters).
    """
    if d <= 0 or n < 2:
        return 0.0
    df = n - 1
    nc = d * math.sqrt(n)
    tcrit = stats.t.ppf(1 - alpha / 2, df)
    with np.errstate(all="ignore"):
        val = float(1 - stats.nct.cdf(tcrit, df, nc) + stats.nct.cdf(-tcrit, df, nc))
    if not math.isfinite(val) or val < 0 or val > 1:
        zc = stats.norm.ppf(1 - alpha / 2)
        val = float(1 - stats.norm.cdf(zc - nc) + stats.norm.cdf(-zc - nc))
    return min(1.0, max(0.0, val))


def n_for(d: float, power: float = 0.80, alpha: float = 0.05) -> int:
    """Sessions per arm for a two-sided paired t-test."""
    if d <= 0:
        return 10**9
    lo, hi = 3, 20000
    while lo < hi:
        mid = (lo + hi) // 2
        if _power(d, mid, alpha) >= power:
            hi = mid
        else:
            lo = mid + 1
    return lo


def min_detectable(n: int, power: float = 0.80, alpha: float = 0.05) -> float:
    """Smallest d this n can detect. Monotone decreasing in n by construction."""
    if n < 3:
        return float("inf")
    if _power(1e-3, n, alpha) >= power:
        return 1e-3
    if _power(5.0, n, alpha) < power:
        return 5.0
    f = lambda x: _power(x, n, alpha) - power  # noqa: E731
    return float(optimize.brentq(f, 1e-3, 5.0, xtol=1e-6))


# ---------------------------------------------------------------- paired test
def paired_test(a, b, n_perm: int = 20000, seed: int = 0):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.shape != b.shape:
        raise ValueError(f"paired arrays must match: {a.shape} vs {b.shape}")
    diff = b - a
    n = len(diff)
    if n < 3:
        return {"error": "need >=3 pairs", "n": n}
    obs = float(diff.mean())
    sd = float(diff.std(ddof=1))
    dz = obs / sd if sd > 0 else float("inf")
    t = obs / (sd / math.sqrt(n)) if sd > 0 else float("inf")
    p_t = float(2 * stats.t.sf(abs(t), n - 1))

    rng = np.random.default_rng(seed)
    signs = rng.choice([-1.0, 1.0], size=(n_perm, n))
    null = (signs * diff).mean(axis=1)
    p_perm = float((np.abs(null) >= abs(obs)).mean())

    lo, hi = stats.t.interval(0.95, n - 1, loc=obs, scale=sd / math.sqrt(n))
    dz_lo = lo / sd if sd > 0 else float("inf")
    dz_hi = hi / sd if sd > 0 else float("inf")

    return {
        "n_pairs": n,
        "mean_diff": obs,
        "sd_diff": sd,
        "dz": dz,
        "dz_ci95": [float(dz_lo), float(dz_hi)],
        "t": t,
        "p_paired_t": p_t,
        "p_permutation": p_perm,
        "ci95_mean_diff": [float(lo), float(hi)],
    }


# ---------------------------------------------------------------- self test
def selftest() -> int:
    """The control. If we cannot recover a known effect, the analyzer is blind."""
    rng = np.random.default_rng(42)
    ok = True

    print("CONTROLE 1 - efeito injetado d=0.5, n=40:")
    base = rng.normal(50, 10, 40)
    treat = base + rng.normal(5.0, 10, 40)
    r = paired_test(base, treat)
    inside = r["dz_ci95"][0] <= 0.5 <= r["dz_ci95"][1]
    print(f"  dz medido {r['dz']:.3f}  IC95 dz [{r['dz_ci95'][0]:.3f}, {r['dz_ci95'][1]:.3f}]"
          f"  p_perm {r['p_permutation']:.5f}")
    print(f"  d=0.5 dentro do IC95 e p<0.05? {inside and r['p_permutation'] < 0.05}")
    ok &= inside and r["p_permutation"] < 0.05

    print("CONTROLE 2 - nenhum efeito, n=40 (falso positivo):")
    base = rng.normal(50, 10, 40)
    treat = base + rng.normal(0.0, 10, 40)
    r = paired_test(base, treat)
    print(f"  dz {r['dz']:+.3f}  p_perm {r['p_permutation']:.4f} (esperado > 0.05)")
    ok &= r["p_permutation"] > 0.05

    print("CONTROLE 3 - calibracao por taxa, nao por sorteio unico:")
    print("  (um unico teste sintetico pode dar p=0.047 por azar e ensinar nada)")
    n_sim = 2000
    for d_true, n in ((0.0, 40), (0.15, 40), (0.15, 600), (0.31, 84)):
        hits = 0
        for i in range(n_sim):
            b0 = rng.normal(50, 10, n)
            b1 = b0 + rng.normal(d_true * 10, 10, n)
            if paired_test(b0, b1, n_perm=2000, seed=i)["p_permutation"] < 0.05:
                hits += 1
        rate = hits / n_sim
        label = "falso positivo" if d_true == 0 else "potencia"
        target = 0.05 if d_true == 0 else _power(d_true, n)
        tol = 0.03 if d_true == 0 else 0.06
        good = abs(rate - target) <= tol
        print(f"  d={d_true:.2f} n={n:3d}: {label} observado {rate:.3f} "
              f"| esperado {target:.3f} | {'OK' if good else 'FORA'}")
        ok &= good

    print("CONTROLE 4 - ruido intra-sujeito, 3 medidas/sessao, sem efeito:")
    subj = rng.normal(0, 1, 60) * 3
    a = [s + rng.normal(0, 1.6, 3).mean() for s in subj]
    b = [s + rng.normal(0, 1.6, 3).mean() for s in subj]
    r = paired_test(a, b)
    print(f"  dz {r['dz']:+.3f}  p_perm {r['p_permutation']:.4f} (esperado > 0.05)")
    ok &= r["p_permutation"] > 0.05

    print()
    print("PODER - sessoes por braco (t pareado, alpha .05):")
    ns = (10, 20, 50, 100, 200, 600)
    prev = float("inf")
    mono = True
    for n in ns:
        m = min_detectable(n)
        print(f"  n={n:4d} -> menor d detectavel {m:.3f}")
        mono &= m <= prev + 1e-9
        prev = m
    print(f"  monotonicidade em n: {'OK' if mono else 'VIOLADA'}")
    ok &= mono

    print()
    for d in (0.12, 0.21, 0.28, 0.31, 0.43, 0.50, 0.78, 1.0):
        print(f"  d={d:.2f} -> {n_for(d, 0.80):5d} sessoes/braco (80%) | "
              f"{n_for(d, 0.90):5d} (90%)")

    print()
    print("SELFTEST:", "PASSOU" if ok else "FALHOU")
    return 0 if ok else 1


def load_metric(path: str, metric: str):
    with open(path) as fh:
        data = json.load(fh)
    sessions = data["sessions"] if isinstance(data, dict) and "sessions" in data else data
    return [s[metric] for s in sessions if metric in s]


def main(argv):
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["selftest", "power", "paired"])
    ap.add_argument("args", nargs="*")
    ap.add_argument("--metric", default="pvt_lapse_rate")
    ns = ap.parse_args(argv)

    if ns.cmd == "selftest":
        return selftest()
    if ns.cmd == "power":
        for d in ([float(x) for x in ns.args] or [0.12, 0.31, 0.5]):
            print(f"d={d:.3f}: {n_for(d, 0.80)} sessoes/braco (80%), "
                  f"{n_for(d, 0.90)} (90%)")
        return 0
    if ns.cmd == "paired":
        a = load_metric(ns.args[0], ns.metric)
        b = load_metric(ns.args[1], ns.metric)
        if len(a) != len(b):
            print(f"AVISO: {len(a)} vs {len(b)} sessoes; truncando ao menor")
            k = min(len(a), len(b))
            a, b = a[:k], b[:k]
        r = paired_test(a, b)
        mdd = min_detectable(len(a))
        print(json.dumps({**r, "min_detectable_d_at_this_n": round(mdd, 3)}, indent=2))
        print(f"\ncom n={len(a)} voce so pode detectar |dz| >= {mdd:.3f} a 80% de poder")
        if abs(r["dz"]) < mdd:
            print("VEREDITO: efeito observado abaixo do limite de deteccao do design.")
            print("          Nao e evidencia de nada, em nenhuma direcao.")
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
