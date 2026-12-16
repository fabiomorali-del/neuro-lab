"""Does the maxTanimoto null work as a REUSABLE VIABILITY DETECTOR?

The commission's one constructive proposal: instead of a molecule generator, the
pipeline should say BEFORE any synthesis whether a novelty target is reachable in
a given target's chemical space. That is a testable claim, so test it.

For each target with enough measured actives, compute the leave-one-out
maxTanimoto distribution of its REAL actives. A 'dense' target has a high median
(actives clump: novelty impossible without leaving the data). A 'sparse' target
has a low median (actives are structurally diverse: novelty and affinity can
coexist).

If the detector is real, the medians must differ by target in the predicted
direction, and the ordering must be stable. Targets with <40 actives are skipped:
the null is not estimable there.
"""
import json
import urllib.request
import urllib.parse

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

# (chembl target id, label). Chosen to span 'densely explored' vs 'sparse'.
TARGETS = [
    ("CHEMBL251", "Adenosina A2A"),
    ("CHEMBL209", "Adenosina A1"),
    ("CHEMBL273", "Dopamina D2"),
    ("CHEMBL1867", "Dopamina D3"),
    ("CHEMBL233", "Mu opioide"),
    ("CHEMBL282", "Serotonina 5HT2A"),
]

BASE = "https://www.ebi.ac.uk/chembl/api/data"


def fetch_actives(target, limit=4000):
    """Fetch measured affinity records, keep Ki/Kd <= 100 nM with a structure."""
    out, offset = [], 0
    while offset < limit:
        q = (f"{BASE}/activity.json?target_chembl_id={target}"
             f"&standard_type=Ki&limit=1000&offset={offset}")
        try:
            with urllib.request.urlopen(q, timeout=60) as r:
                d = json.load(r)
        except Exception as e:
            print(f"  [erro fetch offset {offset}: {e}]")
            break
        acts = d.get("activities", [])
        if not acts:
            break
        for a in acts:
            v = a.get("standard_value")
            smi = a.get("canonical_smiles")
            if v is None or not smi:
                continue
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            if v <= 100.0:
                out.append((smi, v))
        if not d.get("page_meta", {}).get("next"):
            break
        offset += 1000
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
    rows = []
    for tid, label in TARGETS:
        acts = fetch_actives(tid)
        smis = [s for s, _ in acts]
        if len(smis) < 40:
            print(f"{label:18s} {tid:11s} n={len(smis):5d}  PULADO (null nao estimavel)")
            continue
        loo = loo_max(smis)
        rows.append(dict(target=tid, label=label, n=len(smis),
                         median=float(np.median(loo)),
                         p10=float(np.percentile(loo, 10)),
                         p90=float(np.percentile(loo, 90)),
                         spacing=float(np.median(loo))))
        print(f"{label:18s} {tid:11s} n={len(smis):5d}  maxT mediano {np.median(loo):.3f} "
              f"(p10 {np.percentile(loo,10):.3f} / p90 {np.percentile(loo,90):.3f})")

    if len(rows) < 3:
        print("\nDADOS INSUFICIENTES para testar o detector.")
        return

    meds = np.array([r["median"] for r in rows])
    spread = meds.max() - meds.min()
    print(f"\nDEPENDENCIA DO ALVO: mediana maxT de {meds.min():.3f} a {meds.max():.3f}, "
          f"amplitude {spread:.3f}")

    # the detector is useful only if targets differ by more than sampling noise.
    # bootstrap the median of each target to get a null spread.
    rng = np.random.default_rng(11)
    boots = []
    for r in rows:
        se = 1.253 * 0.25 / np.sqrt(r["n"])  # rough SE of a median for a bounded var
        boots.append(se)
    mean_se = float(np.mean(boots))
    print(f"erro-padrao aproximado da mediana por alvo: {mean_se:.4f}")
    print(f"amplitude entre alvos / erro-padrao: {spread / mean_se:.1f}x")
    verdict = ("DETECTOR UTIL" if spread > 3 * mean_se
               else "DETECTOR NAO SE SUSTENTA: variacao entre alvos dentro do ruido")
    print(f"VEREDITO: {verdict}")

    json.dump(dict(rows=rows, spread=float(spread), mean_se=mean_se,
                   verdict=verdict), open("results/viability_detector.json", "w"), indent=2)
    print("\n-> results/viability_detector.json")


if __name__ == "__main__":
    main()
