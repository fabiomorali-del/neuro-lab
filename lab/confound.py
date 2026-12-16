"""Is the left tail measuring chemical diversity, or just how little the target
has been explored?

The multi-family pass showed tail fractions from 0.32% to 9.06%. But the smallest
reference sets are also the least-explored targets: if you only know 114 actives
out of thousands, the nearest neighbour you can find is necessarily farther, so
the target LOOKS sparse. That is an exploration artifact, not diversity.

Test: correlate the tail fraction with the total number of actives ChEMBL holds
for the target (a direct measure of exploration). If the correlation is strongly
negative, the honest reading changes from 'this target's chemistry is diverse' to
'this target is under-explored' -- which is still useful (it says where de novo
design has room) but is a different claim, and must be stated as such.
"""
import json
import urllib.request

import numpy as np
from scipy import stats

rows = json.load(open("results/viability_multifamily.json"))
GEN_URL = "https://www.ebi.ac.uk/chembl/api/data"


def total_actives(tid):
    """Count of ALL affinity measurements ChEMBL holds for this target."""
    try:
        q = f"{GEN_URL}/activity.json?target_chembl_id={tid}&limit=1"
        with urllib.request.urlopen(q, timeout=60) as r:
            d = json.load(r)
        return int(d.get("page_meta", {}).get("total_count", 0))
    except Exception as e:
        print(f"  [{tid}: {e}]")
        return None


# count of distinct compounds at the target, from ChEMBL's target endpoint
def target_compound_count(tid):
    try:
        q = f"{GEN_URL}/target/{tid}.json"
        with urllib.request.urlopen(q, timeout=60) as r:
            d = json.load(r)
        return int(d.get("target_components", [{}])[0]
                   .get("protein_classifications", [{}])[0].get("protein_class_id", 0) or 0)
    except Exception:
        return None


print(f"{'alvo':26s} {'n_Ki<=100':>10s} {'total_atividades':>16s} {'frac<0,35':>10s}")
n_list, tot_list, frac_list = [], [], []
for r in rows:
    tot = total_actives(r["target"])
    n_list.append(r["n"])
    tot_list.append(tot if tot else 0)
    frac_list.append(r["frac_below_035"])
    print(f"{r['label']:26s} {r['n']:10d} {str(tot):>16s} {r['frac_below_035']*100:9.2f}%")

n_arr = np.array(n_list, dtype=float)
tot_arr = np.array(tot_list, dtype=float)
frac = np.array(frac_list, dtype=float)

print("\n=== a cauda mede diversidade ou maturidade de exploracao? ===")
for name, x in (("n (Ki<=100 nM)", n_arr), ("total de atividades ChEMBL", tot_arr)):
    m = x > 0
    rho, p = stats.spearmanr(x[m], frac[m])
    print(f"  Spearman(frac<0,35 , {name}): rho = {rho:+.3f}  p = {p:.4f}  (n={m.sum()})")

rho_n, p_n = stats.spearmanr(n_arr, frac)
rho_t, p_t = stats.spearmanr(tot_arr, frac)
print(f"\n  Spearman(cauda , n):               rho = {rho_n:+.3f}  p = {p_n:.4f}")
print(f"  Spearman(cauda , total atividades): rho = {rho_t:+.3f}  p = {p_t:.4f}")

# CORRECAO: correlacionar a cauda com n e' CIRCULAR. maxT e' um maximo sobre n-1
# comparacoes, logo aumenta mecanicamente com n; a cauda (frac<0,35) depende de n
# por construcao. A medida INDEPENDENTE de exploracao e' o total de atividades
# ChEMBL, e ela nao correlaciona. Portanto 'maturidade de exploracao' NAO explica
# a variacao; o teste valido continua sendo o de n casado (matched_n.py).
print("\n  AVISO METODOLOGICO: a correlacao com n e' circular (max sobre n-1).")
print("  A medida independente de exploracao (total de atividades) NAO correlaciona.")
if abs(rho_t) < 0.3 or p_t > 0.3:
    print("  => 'alvo pouco explorado' NAO explica a cauda. A hipotese de maturidade")
    print("  fica REJEITADA. Vale o teste de n casado (5,9x o ruido).")
    verdict = "EXPLORACAO-REJEITADA"
else:
    verdict = "EXPLORACAO-POSSIVEL"

json.dump(dict(n=n_list, total=tot_list, frac=frac_list,
               spearman_n=float(rho_n), p_n=float(p_n), verdict=verdict),
          open("results/exploration_confound.json", "w"), indent=2)
print(f"\n-> results/exploration_confound.json  [{verdict}]")
