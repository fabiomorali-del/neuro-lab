"""DECISIVE CONTROL: is the left-tail variation real, or an artifact of set size?

maxTanimoto is a MAXIMUM over n-1 comparisons, so a larger set mechanically raises
it: more chances to find a close neighbour. The first multi-family pass compared
targets with n from 114 to 1180, so 'fraction of actives below 0.35' could just be
an n effect.

Two tests:
  A. MATCHED-n. Subsample every target to the smallest common n, many replicates,
     recompute the left tail. If the ordering survives at equal n, size is not the
     cause.
  B. SAME-n PAIR. A1 (n=519, 0.39%) vs VEGFR2 (n=519, 5.01%) differ 13x at
     identical n. Subsample both to n=100 and n=200 and compare directly.

This decides whether 'chemical space density differs by target' is a measurement or
a bookkeeping artifact. Nothing is claimed until it passes.
"""
import json
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator

sys.path.insert(0, "lab")
from chembl_cache import fetch_cached  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
CACHE_TARGETS = ["CHEMBL251", "CHEMBL209", "CHEMBL273", "CHEMBL1867", "CHEMBL233",
                 "CHEMBL204", "CHEMBL279", "CHEMBL203", "CHEMBL220", "CHEMBL205",
                 "CHEMBL1914"]
THR = 0.35


def fps_of(smis):
    return [GEN.GetFingerprint(m) for m in (Chem.MolFromSmiles(s) for s in smis) if m]


def loo(fps):
    n = len(fps)
    out = np.zeros(n)
    for i in range(n):
        s = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        s[i] = -1.0
        out[i] = max(s)
    return out


def main():
    data = {}
    for tid in CACHE_TARGETS:
        smis = fetch_cached(tid, cut=100)
        if len(smis) >= 100:
            f = fps_of(smis)
            if len(f) >= 100:
                data[tid] = f
    if len(data) < len(CACHE_TARGETS):
        raise SystemExit(
            f"ABORTADO: {len(data)}/{len(CACHE_TARGETS)} alvos utilizaveis. "
            "O teste de n casado depende do conjunto completo; subset muda a comparacao.")
    ns = {k: len(v) for k, v in data.items()}
    print("alvos utilizaveis e tamanhos:")
    for k, v in sorted(ns.items(), key=lambda x: x[1]):
        print(f"  {k:12s} n={v}")

    nmin = min(ns.values())
    print(f"\n=== TESTE A: n casado em {nmin} (o menor), 30 replicas ===")
    rng = np.random.default_rng(2026)
    R = 30
    res = {}
    for tid, f in data.items():
        fracs, meds = [], []
        for _ in range(R):
            idx = rng.choice(len(f), size=nmin, replace=False)
            sub = [f[i] for i in idx]
            l = loo(sub)
            fracs.append((l < THR).mean())
            meds.append(np.median(l))
        res[tid] = dict(frac=float(np.mean(fracs)), frac_sd=float(np.std(fracs)),
                        med=float(np.mean(meds)), med_sd=float(np.std(meds)))
        print(f"  {tid:12s} frac<0,35 = {np.mean(fracs)*100:6.2f}% "
              f"(sd {np.std(fracs)*100:4.2f})   mediana {np.mean(meds):.3f}")

    fr = {k: v["frac"] for k, v in res.items()}
    order = sorted(fr, key=fr.get, reverse=True)
    print("\n  ranking por cauda (n casado):")
    for i, k in enumerate(order, 1):
        print(f"   {i:2d}. {k:12s} {fr[k]*100:6.2f}%")

    spread = max(fr.values()) - min(fr.values())
    # pooled sd of the replicate estimates
    pooled = float(np.sqrt(np.mean([v["frac_sd"] ** 2 for v in res.values()])))
    print(f"\n  amplitude entre alvos: {spread*100:.2f} pontos percentuais")
    print(f"  desvio-padrao combinado das replicas: {pooled*100:.2f} pp")
    if pooled > 0:
        print(f"  amplitude / ruido = {spread/pooled:.1f}x")
    verdict = "CAUDA E SINAL REAL" if spread > 3 * pooled else "ARTEFATO DE TAMANHO"
    print(f"  VEREDITO TESTE A: {verdict}")

    print("\n=== TESTE B: par de mesmo n original (A1 519 vs VEGFR2 519) ===")
    a, b = "CHEMBL209", "CHEMBL279"
    if a in data and b in data:
        for nn in (100, 200, 300):
            if nn > min(len(data[a]), len(data[b])):
                continue
            fa, fb = [], []
            for _ in range(20):
                for tid, acc in ((a, fa), (b, fb)):
                    f = data[tid]
                    idx = rng.choice(len(f), size=nn, replace=False)
                    acc.append((loo([f[i] for i in idx]) < THR).mean())
            pa, pb = np.mean(fa) * 100, np.mean(fb) * 100
            print(f"  n={nn:3d}: A1 {pa:6.2f}%  VEGFR2 {pb:6.2f}%  "
                  f"razao {pb/pa if pa else float('inf'):.1f}x")
    else:
        print("  par indisponivel no cache")

    json.dump(dict(res=res, nmin=nmin, spread=float(spread), pooled=float(pooled),
                   verdict=verdict), open("results/matched_n.json", "w"), indent=2)
    print("\n-> results/matched_n.json")


if __name__ == "__main__":
    main()
