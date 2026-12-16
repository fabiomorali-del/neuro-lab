"""Does ANY target have a sparse chemical space, or is 'novel by Tanimoto' a
criterion that is unattainable everywhere?

First pass over 5 targets gave medians 0.843-0.983 -- all dense. If no target ever
approaches the 0.35 threshold used to claim 'novelty', then the criterion itself
is wrong, not the target. That is a much stronger and more useful conclusion, but
it must be tested on many families, not asserted from five.

This samples targets across unrelated protein families and reports, per target:
  - median leave-one-out maxTanimoto of its real actives
  - fraction of real actives below 0.35 (the threshold our candidates occupied)
If that fraction is ~0 across all families, the finding generalises: at
Tanimoto/Morgan r=2 an affinity-validated molecule is never 'dissimilar' to the
known set, so 'low similarity' cannot be used as a novelty criterion at all.
"""
import json
import os
import urllib.request

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
CACHE = "results/actives_cache.json"
BASE = "https://www.ebi.ac.uk/chembl/api/data"

TARGETS = [
    ("CHEMBL251", "Adenosina A2A", "GPCR"),
    ("CHEMBL209", "Adenosina A1", "GPCR"),
    ("CHEMBL273", "Dopamina D2", "GPCR"),
    ("CHEMBL1867", "Dopamina D3", "GPCR"),
    ("CHEMBL233", "Mu opioide", "GPCR"),
    ("CHEMBL204", "Trombina", "protease"),
    ("CHEMBL279", "VEGFR2", "quinase"),
    ("CHEMBL203", "EGFR", "quinase"),
    ("CHEMBL230", "COX-2", "enzima"),
    ("CHEMBL220", "AChE", "enzima"),
    ("CHEMBL205", "Anidrase carbonica II", "metalbenzima"),
    ("CHEMBL1914", "Canal de sodio Nav1.7", "canal ionico"),
]


def fetch_actives(target, limit=4000):
    """Cached, and scans the FULL activity set.

    BUG CORRIGIDO: the first version used limit=1200, which stops after two pages
    of 1000 activity records. That truncates the largest sets (CA II: 1180 actives
    found vs 1646 in a full scan; D2: 1019 vs 1887) and, because maxTanimoto is a
    maximum over n-1 comparisons, truncation biases maxT DOWN and the left tail UP.
    Reuses results/kicache_<tid>_100.json written by lab/noise_control.py when present.
    """
    import os
    cpath = f"results/kicache_{target}_100.json"
    if os.path.exists(cpath):
        return json.load(open(cpath))
    out, offset = [], 0
    while offset < limit:
        q = (f"{BASE}/activity.json?target_chembl_id={target}"
             f"&standard_type=Ki&limit=1000&offset={offset}")
        try:
            with urllib.request.urlopen(q, timeout=60) as r:
                d = json.load(r)
        except Exception as e:
            print(f"    [fetch erro {e}]")
            break
        acts = d.get("activities", [])
        if not acts:
            break
        for a in acts:
            v, smi = a.get("standard_value"), a.get("canonical_smiles")
            if v is None or not smi:
                continue
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            if v <= 100.0:
                out.append(smi)
        if not d.get("page_meta", {}).get("next"):
            break
        offset += 1000
    out = sorted(set(out))
    json.dump(out, open(cpath, "w"))
    return out


def loo_max(smiles):
    fps = [GEN.GetFingerprint(m) for m in (Chem.MolFromSmiles(s) for s in smiles) if m]
    n = len(fps)
    res = np.zeros(n)
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        sims[i] = -1.0
        res[i] = max(sims)
    return res


def main():
    cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
    rows = []
    for tid, label, fam in TARGETS:
        if tid in cache:
            smis = cache[tid]
        else:
            smis = fetch_actives(tid)
            cache[tid] = smis
            json.dump(cache, open(CACHE, "w"))
        if len(smis) < 40:
            print(f"{label:26s} {fam:14s} n={len(smis):5d}  PULADO")
            continue
        loo = loo_max(smis)
        frac = float((loo < 0.35).mean())
        rows.append(dict(target=tid, label=label, family=fam, n=len(smis),
                         median=float(np.median(loo)), p10=float(np.percentile(loo, 10)),
                         frac_below_035=frac))
        print(f"{label:26s} {fam:14s} n={len(smis):5d}  mediana {np.median(loo):.3f}  "
              f"p10 {np.percentile(loo,10):.3f}  frac<0,35 = {frac*100:5.2f}%")

    if not rows:
        return
    meds = np.array([r["median"] for r in rows])
    fracs = np.array([r["frac_below_035"] for r in rows])
    print(f"\n{len(rows)} alvos, {len(set(r['family'] for r in rows))} familias")
    print(f"mediana maxT entre alvos: {meds.min():.3f} - {meds.max():.3f}")
    print(f"fracao de ativos reais abaixo de 0,35: "
          f"min {fracs.min()*100:.2f}%  max {fracs.max()*100:.2f}%  media {fracs.mean()*100:.2f}%")
    print(f"alvos com mais de 5% dos ativos abaixo de 0,35: "
          f"{(fracs > 0.05).sum()} de {len(fracs)}")
    print(f"alvos com mais de 10%: {(fracs > 0.10).sum()} de {len(fracs)}")

    worst = max(rows, key=lambda r: r["frac_below_035"])
    print(f"\nmaior fracao: {worst['label']} ({worst['family']}) "
          f"{worst['frac_below_035']*100:.2f}%")
    json.dump(rows, open("results/viability_multifamily.json", "w"), indent=2)


if __name__ == "__main__":
    main()
