"""Re-ranking: selecionar na faixa DENSA, nao na esparsa.

O teste de atividade (docs/08) mediu P(ativo | maxT) monotonico. Logo o criterio
correto nao e' minimizar maxT, e' maximizar (maxT, novidade de substituicao).

Definimos aqui:
  densidade   = maxT aos ativos reais (prediz atividade, AUC 0,915)
  novidade    = distancia do scaffold aos scaffolds conhecidos (novo nucleo)
  score       = densidade, com penalidade se o scaffold ja existe

O ponto e' que "novo" sozinho nao ajuda; "novo E denso" e' o que tem chance.
"""
import json
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0, "lab")
from chembl_cache import fetch_band  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

act = fetch_band("CHEMBL251", hi=100, cap=1500, cut_name="act")
mols = [m for s in act if (m := Chem.MolFromSmiles(s)) is not None]
act_fps = [GEN.GetFingerprint(m) for m in mols]
act_scafs = []
for m in mols:
    sc = MurckoScaffold.GetScaffoldForMol(m)
    if sc.GetNumAtoms():
        act_scafs.append(GEN.GetFingerprint(sc))

series = json.load(open("results/validated_series.json"))
rows = []
for c in series:
    m = Chem.MolFromSmiles(c["smi"])
    if m is None:
        continue
    fp = GEN.GetFingerprint(m)
    dens = float(max(DataStructs.BulkTanimotoSimilarity(fp, act_fps)))
    sc = MurckoScaffold.GetScaffoldForMol(m)
    if sc.GetNumAtoms():
        snew = 1.0 - float(max(DataStructs.BulkTanimotoSimilarity(GEN.GetFingerprint(sc), act_scafs)))
    else:
        snew = 1.0
    rows.append({"c2": c["c2"], "amine": c["amine"], "smi": c["smi"],
                 "mw": c["mw"], "clogp": c["clogp"], "tpsa": c["tpsa"],
                 "densidade": dens, "scaffold_novo": snew,
                 "flags": c["flags"], "gate": c["gate"]})

print(f"{len(rows)} compostos da serie, referencia {len(act_fps)} ativos A2A\n")
print("=== distribuicao de densidade na serie ===")
d = np.array([r["densidade"] for r in rows])
for q in (10, 25, 50, 75, 90, 100):
    print(f"  p{q:3d}  {np.percentile(d, q):.3f}")

print("\n=== curva medida (docs/08): P(ativo) por faixa ===")
print("  <.20 -> 0.045 | .20-.30 -> 0.067 | .30-.40 -> 0.118")
print("  .40-.50 -> 0.287 | .50-.60 -> 0.620 | .60-.70 -> 0.836 | >=.70 -> 0.963")

# score: densidade domina; scaffold novo so desempata dentro da mesma faixa
def faixa(x):
    for lo, hi in [(0,.20),(.20,.30),(.30,.40),(.40,.50),(.50,.60),(.60,.70),(.70,1.01)]:
        if lo <= x < hi:
            return f"{lo:.2f}-{hi:.2f}"
    return ">=.70"

rows.sort(key=lambda r: (-r["densidade"], -r["scaffold_novo"]))
print("\n=== top 10 por densidade (faixa densa = chance medida de atividade) ===")
print(f"  {'C2':16s} {'amina':18s} {'dens':>5s} {'scaf_novo':>9s} {'MW':>6s} {'faixa':>10s} {'P(ativo)':>9s}")
P = {"0.00-0.20":0.045,"0.20-0.30":0.067,"0.30-0.40":0.118,"0.40-0.50":0.287,
     "0.50-0.60":0.620,"0.60-0.70":0.836,"0.70-1.01":0.963}
for r in rows[:10]:
    f = faixa(r["densidade"])
    print(f"  {r['c2']:16s} {r['amine']:18s} {r['densidade']:5.3f} {r['scaffold_novo']:9.3f} "
          f"{r['mw']:6.1f} {f:>10s} {P[f]:9.3f}")

print(f"\n=== quantos da serie caem em densidade >= 0.50 (P(ativo) >= 0.62)? ===")
hi = [r for r in rows if r["densidade"] >= 0.50]
print(f"  {len(hi)} de {len(rows)}")
if hi:
    print(f"  {'C2':16s} {'amina':18s} {'dens':>5s} {'MW':>6s} {'clogP':>6s} {'TPSA':>6s} flags")
    for r in sorted(hi, key=lambda x: -x["densidade"]):
        fl = "; ".join(r["flags"]) if r["flags"] else "-"
        print(f"  {r['c2']:16s} {r['amine']:18s} {r['densidade']:5.3f} {r['mw']:6.1f} "
              f"{r['clogp']:6.2f} {r['tpsa']:6.1f} {fl}")

json.dump(rows, open("results/ranked_by_density.json", "w"), indent=1)
print("\n-> results/ranked_by_density.json")
