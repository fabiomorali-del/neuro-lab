"""A regiao esparsa e' uniformemente inativa, ou contem ILHAS de ativos?

docs/08 mediu P(ativo | maxT baixo) ~ 0.045-0.067: a faixa e' enriquecida em
inativos. Mas media nao e' estrutura. Se os 4,5% de ativos na cauda formam
aglomerados de scaffold coerentes (>=3 membros), entao existem QUIMIOTIPOS
DISTINTOS que o descritor 2D nao ve — e a cauda nao e' deserto, e' arquipelago.

Teste: para os ativos A2A reais (Ki<=100), calcular maxT leave-one-out; tomar a
cauda (maxT < 0.30); agrupar por scaffold de Murcko; comparar com o mesmo numero
de ativos sorteados da regiao densa (controle).

Se a cauda tem clusters de scaffold >=3 que a amostra densa nao tem em proporcao
igual, ha ilhas. Se nao, a cauda e' dispersao sem estrutura.
"""
import json
import sys
from collections import Counter

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0, "lab")
from chembl_cache import fetch_band  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

act = fetch_band("CHEMBL251", hi=100, cap=1500, cut_name="act")
mols, smis = [], []
for s in act:
    m = Chem.MolFromSmiles(s)
    if m is not None:
        mols.append(m); smis.append(s)
fps = [GEN.GetFingerprint(m) for m in mols]
print(f"A2A ativos reais: {len(mols)}")

# LOO maxT
n = len(fps)
maxT = np.zeros(n)
for i, f in enumerate(fps):
    v = DataStructs.BulkTanimotoSimilarity(f, fps)
    v[i] = -1.0
    maxT[i] = max(v)

scaf = []
for m in mols:
    sc = MurckoScaffold.GetScaffoldForMol(m)
    scaf.append(Chem.MolToSmiles(sc) if sc.GetNumAtoms() else "")

print(f"\nmaxT LOO: p10 {np.percentile(maxT,10):.3f}  p50 {np.median(maxT):.3f}  p90 {np.percentile(maxT,90):.3f}")

tail_idx = [i for i in range(n) if maxT[i] < 0.30]
dense_idx = [i for i in range(n) if maxT[i] >= 0.60]
print(f"cauda (maxT<0.30): {len(tail_idx)}   densa (maxT>=0.60): {len(dense_idx)}")

def cluster_report(idx, label, rng=None):
    if rng is not None:
        idx = list(rng.choice(idx, size=min(len(idx), rng_len), replace=False))
    c = Counter(scaf[i] for i in idx if scaf[i])
    sizes = sorted(c.values(), reverse=True)
    multi = {k: v for k, v in c.items() if v >= 3}
    print(f"\n{label}: {len(idx)} moleculas, {len(c)} scaffolds distintos")
    print(f"  tamanhos top: {sizes[:8]}")
    print(f"  clusters com >=3 membros: {len(multi)}")
    print(f"  fracao em clusters >=3: {sum(multi.values())/max(len(idx),1):.3f}")
    for k, v in sorted(multi.items(), key=lambda x: -x[1])[:5]:
        print(f"    x{v}  {k}")
    return {"n": len(idx), "n_scaf": len(c), "top": sizes[:8],
            "n_multi": len(multi), "frac_multi": sum(multi.values())/max(len(idx),1),
            "multi": {k: v for k, v in multi.items()}}

rng = np.random.default_rng(11)
rng_len = len(tail_idx)
res_tail = cluster_report(tail_idx, "CAUDA (maxT<0.30)")
res_dense = cluster_report(dense_idx, f"DENSa (amostra de {rng_len})", rng)

print("\n=== comparacao ===")
print(f"  fracao da cauda em clusters>=3 : {res_tail['frac_multi']:.3f}")
print(f"  fracao da densa em clusters>=3 : {res_dense['frac_multi']:.3f}")
print(f"  razao: {res_tail['frac_multi']/max(res_dense['frac_multi'],1e-9):.2f}x")

# controle mais duro: a cauda e' apenas "scaffolds unicos"? comparar com o esperado
# se os scaffolds da cauda fossem sorteados de toda a base
all_scaf = Counter(scaf[i] for i in range(n) if scaf[i])
print(f"\nbase inteira: {len(all_scaf)} scaffolds em {n} moleculas")
print(f"  singleton global: {sum(1 for v in all_scaf.values() if v==1)/len(all_scaf):.3f} dos scaffolds")
tail_scaf = Counter(scaf[i] for i in tail_idx if scaf[i])
print(f"  cauda: {len(tail_scaf)} scaffolds; singleton {sum(1 for v in tail_scaf.values() if v==1)/max(len(tail_scaf),1):.3f}")

verdict = ("ILHAS: a cauda contem quimiotipos coerentes que o descritor 2D nao ve"
           if res_tail["frac_multi"] > 2 * max(res_dense["frac_multi"], 1e-9)
           else "CAUDA DISPERSA: sem estrutura de cluster; a cauda e' ruido de amostragem")
print(f"\n  VEREDITO: {verdict}")

json.dump({"tail": res_tail, "dense": res_dense, "verdict": verdict,
           "n_tail": len(tail_idx), "n_dense": len(dense_idx),
           "maxT_p10": float(np.percentile(maxT,10))},
          open("results/sparse_islands.json", "w"), indent=1)
print("\n-> results/sparse_islands.json")
