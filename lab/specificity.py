"""Controle de especificidade: o maxT discrimina o ALVO ou so' "e' farmacoforo"?

O teste principal mede maxT contra ativos do MESMO alvo. Um descritor que apenas
detecta "parece um ligante de qualquer proteina" teria o mesmo AUC. Aqui a
referencia e' trocada por ativos de um alvo DIFERENTE:

  AUC_self   : maxT aos ativos do proprio alvo      (esperado alto, ~0,9)
  AUC_cross  : maxT aos ativos de um alvo alheio    (se ~0,5, o descritor e'
                                                     especifico do alvo)
  AUC_rand   : controle de amostragem               (esperado ~0,5)

Pareamento de alvos por familia, para nao comparar quinase com GPCR e atribuir a
diferenca a especificidade quando e' classe:
  A2A<->A1 (GPCR), D2<->D3 (GPCR), VEGFR2<->EGFR (quinase)

Um AUC_cross alto NAO invalida o resultado principal; significaria que o sinal e'
generico de ligante. Um AUC_cross ~0,5 confirma que a metrica carrega informacao
do alvo.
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

PAIRS = [
    ("CHEMBL251", "A2A", "CHEMBL209", "A1", "GPCR"),
    ("CHEMBL273", "D2", "CHEMBL1867", "D3", "GPCR"),
    ("CHEMBL279", "VEGFR2", "CHEMBL203", "EGFR", "quinase"),
]


def fps_of(smis):
    out = []
    for s in smis:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            out.append(GEN.GetFingerprint(m))
    return out


def auc(sc, lb):
    sc = np.asarray(sc, float)
    lb = np.asarray(lb)
    n1, n0 = lb.sum(), (1 - lb).sum()
    if n1 == 0 or n0 == 0:
        return float("nan")
    o = np.argsort(sc, kind="mergesort")
    ss = sc[o]
    rk = np.empty(len(sc))
    i = 0
    while i < len(ss):
        j = i
        while j + 1 < len(ss) and ss[j + 1] == ss[i]:
            j += 1
        rk[i:j + 1] = (i + j) / 2.0 + 1
        i = j + 1
    rr = np.empty(len(sc))
    rr[o] = rk
    return (rr[lb == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def maxT(f, ref):
    return float(max(DataStructs.BulkTanimotoSimilarity(f, ref))) if ref else -1.0


def main():
    rng = np.random.default_rng(20261216)
    rows = []
    print(f"{'par':22s} {'familia':8s} {'AUC_self':>8s} {'AUC_cross':>9s} {'AUC_rand':>8s}")
    for tid_a, name_a, tid_b, name_b, fam in PAIRS:
        act_a = fetch_band(tid_a, hi=100, cap=1500, cut_name="act")
        ina_a = fetch_band(tid_a, lo=10000, cap=1500, cut_name="ina")
        act_b = fetch_band(tid_b, hi=100, cap=1500, cut_name="act")
        if len(act_a) < 60 or len(ina_a) < 60 or len(act_b) < 60:
            print(f"{name_a+'/'+name_b:22s} PULADO")
            continue

        n = min(len(act_a), len(ina_a), 300)
        ai = rng.choice(len(act_a), n, replace=False)
        bi = rng.choice(len(ina_a), n, replace=False)
        fa = fps_of([act_a[i] for i in ai])
        fi = fps_of([ina_a[i] for i in bi])
        fb = fps_of(act_b)
        if len(fa) < 40 or len(fi) < 40 or len(fb) < 40:
            print(f"{name_a+'/'+name_b:22s} PULADO (SMILES)")
            continue

        # self: actives vs their own set (self excluded), inactives vs the set
        s_self_a = np.array([max(np.delete(np.array(DataStructs.BulkTanimotoSimilarity(f, fa),
                                                      dtype=float), k)) for k, f in enumerate(fa)])
        s_self_i = np.array([maxT(f, fa) for f in fi])
        # cross: same molecules scored against the OTHER target's actives
        s_x_a = np.array([maxT(f, fb) for f in fa])
        s_x_i = np.array([maxT(f, fb) for f in fi])

        lb = np.r_[np.ones(len(fa), int), np.zeros(len(fi), int)]
        a_self = auc(np.r_[s_self_a, s_self_i], lb)
        a_cross = auc(np.r_[s_x_a, s_x_i], lb)
        a_rand = auc(rng.random(len(lb)), lb)

        rows.append({"pair": f"{name_a}/{name_b}", "family": fam,
                     "auc_self": float(a_self), "auc_cross": float(a_cross),
                     "auc_rand": float(a_rand), "n": int(n)})
        print(f"{name_a+'/'+name_b:22s} {fam:8s} {a_self:8.3f} {a_cross:9.3f} {a_rand:8.3f}")

    if not rows:
        raise SystemExit("ABORTADO: nenhum par utilizavel")
    se = np.median([r["auc_self"] for r in rows])
    cr = np.median([r["auc_cross"] for r in rows])
    print(f"\nmediana AUC_self  {se:.3f}")
    print(f"mediana AUC_cross {cr:.3f}")
    if cr < 0.60:
        v = ("ESPECIFICO: com ativos de outro alvo o AUC cai para ~0,5-0,6 -> o "
             "descritor carrega informacao DO ALVO, nao 'parece farmaco'.")
    else:
        v = ("GENERICO: AUC_cross alto -> maxT detecta 'e' ligante de alguma coisa', "
             "nao especificidade. Reinterpretar docs/08.")
    print(f"\n  VEREDITO: {v}")
    json.dump({"rows": rows, "auc_self_median": float(se),
               "auc_cross_median": float(cr), "verdict": v},
              open("results/specificity.json", "w"), indent=1)
    print("\n-> results/specificity.json")


if __name__ == "__main__":
    main()
