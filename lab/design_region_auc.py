"""T6b. A medicao que T6 prometeu no docstring e nao fez: AUC DENTRO da faixa baixa.

T6 so' contou quantos ativos reais vivem abaixo de maxT 0,55 (1.113 de 14.057 =
7,92%). Faltou a pergunta decisiva: restrito aos pares onde ATIVO E INATIVO caem
abaixo de 0,55, a densidade ainda ordena ativo acima de inativo?

Se a AUC dentro da faixa for ~0,5: maxT so' separa onde ha' ativos densos; na faixa
dos 78 (dens p50 0,283) o criterio nao ordena -> priorizar por densidade la' e' ruido.
Se a AUC dentro da faixa for alta: ha' gradiente local, a ferramenta ordena mesmo la',
so' que com poucos positivos (base baixa) -> priorizacao fraca mas informada.

Desenho: maxT_Loo dos ativos (contra os outros ativos) e maxT dos inativos (contra
todos os ativos), por alvo. Depois restringe-se aos pares com sc<0,55 nas DUAS
classes e calcula-se AUC. Cota inferior de n por classe para reportar: 15.
"""
import json
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator

sys.path.insert(0, "lab")
from chembl_cache import fetch_band  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
TARGETS = [("CHEMBL251", "A2A"), ("CHEMBL209", "A1"), ("CHEMBL273", "D2"),
           ("CHEMBL1867", "D3"), ("CHEMBL233", "Mu"), ("CHEMBL204", "Trombina"),
           ("CHEMBL279", "VEGFR2"), ("CHEMBL203", "EGFR"), ("CHEMBL220", "AChE"),
           ("CHEMBL205", "CA II"), ("CHEMBL1914", "Nav1.7"), ("CHEMBL224", "5-HT2A"),
           ("CHEMBL214", "5-HT1A"), ("CHEMBL231", "H1"), ("CHEMBL210", "Beta-2"),
           ("CHEMBL216", "M1")]


def auc(sc, lb):
    sc = np.asarray(sc, float); lb = np.asarray(lb)
    n1, n0 = lb.sum(), (1 - lb).sum()
    if n1 == 0 or n0 == 0:
        return float("nan")
    o = np.argsort(sc, kind="mergesort"); s = sc[o]; rk = np.empty(len(sc)); i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        rk[i:j + 1] = (i + j) / 2.0 + 1; i = j + 1
    rr = np.empty(len(sc)); rr[o] = rk
    return (rr[lb == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def load(smis):
    out = []
    for s in smis:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            out.append(GEN.GetFingerprint(m))
    return out


rows = []
for tid, name in TARGETS:
    act = load(fetch_band(tid, hi=100, cap=1200, cut_name="act"))
    ina = load(fetch_band(tid, lo=10000, cap=1200, cut_name="ina"))
    if len(act) < 80 or len(ina) < 80:
        continue
    mt_a = []
    for k, f in enumerate(act):
        v = DataStructs.BulkTanimotoSimilarity(f, act); v[k] = -1.0
        mt_a.append(float(max(v)))
    mt_i = [float(max(DataStructs.BulkTanimotoSimilarity(f, act))) for f in ina]
    mt_a = np.array(mt_a); mt_i = np.array(mt_i)
    # toda a curva (referencia: os ativos)
    lb_all = np.r_[np.ones(len(mt_a), int), np.zeros(len(mt_i), int)]
    a_all = auc(np.r_[mt_a, mt_i], lb_all)
    # restrito a faixa <0,55 nas duas classes
    sa = mt_a[mt_a < 0.55]; si = mt_i[mt_i < 0.55]
    if len(sa) < 15 or len(si) < 15:
        print(f"  {name:9s} n_low_a={len(sa):3d} n_low_i={len(si):4d}  PULADO (<15)")
        rows.append({"name": name, "n_low_a": int(len(sa)), "n_low_i": int(len(si)),
                     "auc_low": None, "auc_all": float(a_all)})
        continue
    a_low = auc(np.r_[sa, si], np.r_[np.ones(len(sa), int), np.zeros(len(si), int)])
    base_low = len(sa) / (len(sa) + len(si))
    rows.append({"name": name, "n_low_a": int(len(sa)), "n_low_i": int(len(si)),
                 "auc_low": float(a_low), "auc_all": float(a_all),
                 "base_low": float(base_low)})
    print(f"  {name:9s} n_a={len(sa):3d} n_i={len(si):4d} base_low={base_low:.3f}  "
          f"AUC_faixa(<0,55)={a_low:.3f}   AUC_global={a_all:.3f}")

ok = [r for r in rows if r["auc_low"] is not None]
if ok:
    med_low = float(np.median([r["auc_low"] for r in ok]))
    med_all = float(np.median([r["auc_all"] for r in ok]))
    n_hi = sum(1 for r in ok if r["auc_low"] > 0.60)
    print(f"\n  alvos com n>=15 nas duas classes: {len(ok)}/{len(rows)}")
    print(f"  mediana AUC DENTRO da faixa (<0,55): {med_low:.3f}")
    print(f"  mediana AUC global dos mesmos alvos: {med_all:.3f}")
    print(f"  alvos com AUC_low>0,60: {n_hi}/{len(ok)}")
    if med_low >= 0.70:
        v = ("ORDENA DENTRO DA FAIXA: mesmo restrito a maxT<0,55, densidade separa "
             "ativo de inativo. Priorizar os 78 por densidade tem gradiente local, "
             "ainda que com base baixa (~8% de ativos).")
    elif med_low >= 0.58:
        v = ("GRADIENTE FRACO NA FAIXA: AUC_low cai (0,58-0,70) mas nao colapsa; "
             "ha' sinal local, util so' com muitas consultas.")
    else:
        v = ("SEM GRADIENTE NA FAIXA: AUC_low ~0,5. A densidade so' separa onde ha' "
             "ativos densos; na faixa dos 78 o criterio nao ordena. Priorizar por "
             "densidade la' e' ruido ordenado.")
    print(f"  VEREDITO T6b: {v}")
else:
    med_low = med_all = float("nan"); v = "SEM DADOS"
    print("  VEREDITO T6b: SEM DADOS")
out = {"rows": rows, "median_auc_low": med_low, "median_auc_all": med_all,
       "verdict": v}
json.dump(out, open("results/design_region_auc.json", "w"), indent=1)
print("\n-> results/design_region_auc.json")
