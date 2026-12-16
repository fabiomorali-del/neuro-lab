"""Does the tail measure chemical diversity, or measurement noise in Ki?

A target with sloppy assays has many weak/mis-measured 'actives' (Ki 50-100 nM),
and sloppy compounds are structurally varied. The left tail could then be an
ARTIFACT OF ASSAY QUALITY, not chemistry. This must be killed before any claim.

Test: recompute the tail using ONLY potent actives (Ki <= 10 nM, a 1-log tighter
cut, far less sensitive to assay noise) and compare the ranking. If the ordering
holds, the tail is about chemistry. If it collapses, the tail is about noise.
"""
import json

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
BASE = "https://www.ebi.ac.uk/chembl/api/data"
THR = 0.35

TARGETS = [("CHEMBL251", "Adenosina A2A"), ("CHEMBL209", "Adenosina A1"),
           ("CHEMBL273", "Dopamina D2"), ("CHEMBL1867", "Dopamina D3"),
           ("CHEMBL233", "Mu opioide"), ("CHEMBL204", "Trombina"),
           ("CHEMBL279", "VEGFR2"), ("CHEMBL203", "EGFR"),
           ("CHEMBL220", "AChE"), ("CHEMBL205", "Anidrase carbonica II"),
           ("CHEMBL1914", "Nav1.7")]


def fetch(target, cut):
    """Cached: refetching per cut doubled the downloads and blew the timeout."""
    import os
    cpath = f"results/kicache_{target}_{cut}.json"
    if os.path.exists(cpath):
        return json.load(open(cpath))
    out, off = [], 0
    while off < 4000:
        q = (f"{BASE}/activity.json?target_chembl_id={target}"
             f"&standard_type=Ki&limit=1000&offset={off}")
        try:
            import urllib.request
            with urllib.request.urlopen(q, timeout=60) as r:
                d = json.load(r)
        except Exception:
            break
        a = d.get("activities", [])
        if not a:
            break
        for x in a:
            v, s = x.get("standard_value"), x.get("canonical_smiles")
            if v is None or not s:
                continue
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            if v <= cut:
                out.append(s)
        if not d.get("page_meta", {}).get("next"):
            break
        off += 1000
    out = sorted(set(out))
    json.dump(out, open(cpath, "w"))
    return out


def tail(smis, nsub=None, reps=15, seed=3):
    fps = [GEN.GetFingerprint(m) for m in (Chem.MolFromSmiles(s) for s in smis) if m]
    if len(fps) < 30:
        return None, len(fps)
    rng = np.random.default_rng(seed)
    n = nsub or len(fps)
    vals = []
    for _ in range(reps if nsub else 1):
        idx = rng.choice(len(fps), size=n, replace=False) if nsub else np.arange(len(fps))
        sub = [fps[i] for i in idx]
        arr = np.zeros(len(sub))
        for i in range(len(sub)):
            s = DataStructs.BulkTanimotoSimilarity(sub[i], sub)
            s[i] = -1.0
            arr[i] = max(s)
        vals.append((arr < THR).mean())
    return float(np.mean(vals)), len(fps)


print("lib 100 nM  vs  Ki<=10 nM (controle de ruido de ensaio)\n")
print(f"{'alvo':24s} {'n100':>6s} {'cauda100':>9s} {'n10':>6s} {'cauda10':>9s}")
rows = []
for tid, lab in TARGETS:
    s100 = fetch(tid, 100)
    s10 = fetch(tid, 10)
    f100, n100 = tail(s100)
    f10, n10 = tail(s10, nsub=None)
    if f100 is None or f10 is None:
        print(f"{lab:24s} {n100:6d} {'--':>9s} {n10:6d} {'--':>9s}  (amostra pequena)")
        continue
    rows.append(dict(target=tid, label=lab, n100=n100, f100=f100, n10=n10, f10=f10))
    print(f"{lab:24s} {n100:6d} {f100*100:8.2f}% {n10:6d} {f10*100:8.2f}%")

if len(rows) >= 4:
    from scipy import stats
    a = np.array([r["f100"] for r in rows])
    b = np.array([r["f10"] for r in rows])
    rho, p = stats.spearmanr(a, b)
    print(f"\ncorrelacao do ranking entre os dois cortes: rho = {rho:+.3f} p = {p:.4f} (n={len(rows)})")
    # matched-n comparison
    nmin = min(min(r["n100"], r["n10"]) for r in rows)
    if nmin >= 40:
        print(f"\ncom n casado em {nmin}, recalculando (15 replicas)...")
        for r in rows:
            a2, _ = tail(fetch(r["target"], 100), nsub=nmin, reps=15)
            b2, _ = tail(fetch(r["target"], 10), nsub=nmin, reps=15)
            r["f100_m"], r["f10_m"] = a2, b2
        am = np.array([r["f100_m"] for r in rows])
        bm = np.array([r["f10_m"] for r in rows])
        rho2, p2 = stats.spearmanr(am, bm)
        print(f"  rho com n casado: {rho2:+.3f} p = {p2:.4f}")
        print(f"  amplitude no corte 100 nM: {(am.max()-am.min())*100:.1f} pp")
        print(f"  amplitude no corte  10 nM: {(bm.max()-bm.min())*100:.1f} pp")
        if rho2 > 0.5 and p2 < 0.15:
            print("\n  VEREDITO: o ranking SOBREVIVE ao corte apertado -> a cauda e'")
            print("  sobre QUIMICA, nao sobre ruido de ensaio.")
            verdict = "QUIMICA"
        elif rho2 < 0.2:
            print("\n  VEREDITO: o ranking NAO sobrevive -> a cauda de 100 nM estava")
            print("  contaminada por ativos fracos/mal medidos. A leitura anterior")
            print("  ('diversidade por alvo') nao se sustenta neste corte.")
            verdict = "RUIDO"
        else:
            verdict = "INCONCLUSIVO"
    else:
        verdict = "AMOSTRA PEQUENA"

json.dump(dict(rows=rows, verdict=locals().get("verdict", "NA")),
          open("results/noise_control.json", "w"), indent=2)
print("\n-> results/noise_control.json")
