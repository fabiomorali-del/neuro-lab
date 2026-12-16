"""Teste A com tamanho controlado: SAR residual ou so' MW de novo?

O teste pooled dentro-da-serie deu 0,828 concordante vs nulo 0,500 (z=+11). Mas
dentro do mesmo scaffold os ATIVOS sao +20 Da maiores que os INATIVOS (mediana em
85 scaffolds; 55/85 = 65% dos scaffolds). Molecula maior -> mais bits -> maior
Tanimoto; logo o 0,828 pode ser o confundidor de tamanho outra vez.

Controle: para cada scaffold, parear cada ativo com o inativo de MW mais proximo
(+-15 Da), sem reuso, e recalcular a fracao concordante. A similaridade de cada
molecula e' medida contra os ativos do alvo FORA do proprio scaffold (mesma
regra nas duas classes) — igual ao teste pooled, que e' o que esta' sob suspeita.
Nulo: trocar os rotulos dentro de cada par (300 permutacoes).

Se cai a ~0,5, era tamanho. Se segue >0,5 com p<0,05, ha' SAR residual acima do
tamanho.
"""
import sys
from collections import defaultdict

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0, "lab")
from chembl_cache import fetch_band  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
T = [("CHEMBL251", "A2A"), ("CHEMBL209", "A1"), ("CHEMBL273", "D2"),
     ("CHEMBL1867", "D3"), ("CHEMBL233", "Mu"), ("CHEMBL204", "Trombina"),
     ("CHEMBL279", "VEGFR2"), ("CHEMBL203", "EGFR"), ("CHEMBL220", "AChE"),
     ("CHEMBL205", "CA II"), ("CHEMBL1914", "Nav1.7")]
TOL = 15.0
N_PERM = 300


def load(smis):
    out = []
    for s in smis:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        sc = MurckoScaffold.GetScaffoldForMol(m)
        out.append((Chem.MolToSmiles(sc) if sc.GetNumAtoms() else "",
                    GEN.GetFingerprint(m), Descriptors.MolWt(m)))
    return out


def main():
    rng = np.random.default_rng(20261216)
    pairs = []
    n_scaff = 0
    for tid, name in T:
        act = fetch_band(tid, hi=100, cap=1500, cut_name="act")
        ina = fetch_band(tid, lo=10000, cap=1500, cut_name="ina")
        if len(act) < 60 or len(ina) < 60:
            continue
        A = load(act)
        I = load(ina)
        if len(A) < 40 or len(I) < 40:
            continue

        act_by_scaf = defaultdict(list)
        for s, fp, mw in A:
            act_by_scaf[s].append(fp)

        def score(fp, own_s):
            ref = [g for s, lst in act_by_scaf.items() if s != own_s for g in lst]
            if not ref:
                return None
            return float(max(DataStructs.BulkTanimotoSimilarity(fp, ref)))

        sa = [score(fp, s) for s, fp, mw in A]
        si = [score(fp, s) for s, fp, mw in I]

        by_a = defaultdict(list)
        by_i = defaultdict(list)
        for k, (s, fp, mw) in enumerate(A):
            if sa[k] is not None and s:
                by_a[s].append((sa[k], mw))
        for k, (s, fp, mw) in enumerate(I):
            if si[k] is not None and s:
                by_i[s].append((si[k], mw))

        for s, la in by_a.items():
            li = by_i.get(s, [])
            if len(la) < 2 or len(li) < 2:
                continue
            n_scaff += 1
            used = set()
            for va, ma in la:
                best, bd = None, 1e9
                for k, (_, mi) in enumerate(li):
                    if k in used:
                        continue
                    d = abs(ma - mi)
                    if d < bd:
                        bd, best = d, k
                if best is None or bd > TOL:
                    continue
                used.add(best)
                pairs.append((va, li[best][0]))

    if not pairs:
        raise SystemExit("ABORTADO: nenhum par MW-casado")

    x = np.array([p[0] for p in pairs])
    y = np.array([p[1] for p in pairs])

    def frac(swap):
        xa = np.where(swap, y, x)
        yi = np.where(swap, x, y)
        return float(np.mean(np.where(xa > yi, 1.0, np.where(xa == yi, 0.5, 0.0))))

    obs = frac(np.zeros(len(pairs), dtype=bool))
    null = np.empty(N_PERM)
    for r in range(N_PERM):
        null[r] = frac(rng.random(len(pairs)) < 0.5)

    z = (obs - null.mean()) / null.std() if null.std() else float("nan")
    p = float((null >= obs).mean())
    print(f"pares ativo-inativo casados por MW +-{TOL:.0f} Da dentro do scaffold: {len(pairs)}")
    print(f"scaffolds com >=2+2: {n_scaff}")
    print(f"fracao concordante observada : {obs:.4f}")
    print(f"nulo (troca dentro do par, {N_PERM}x): {null.mean():.4f} +- {null.std():.4f}")
    print(f"z = {z:+.2f}   p = {p:.4f}")
    print("comparacao: versao SEM casar MW (pooled) = 0.8284")
    if obs < 0.55:
        print("\nVEREDITO: o 0,828 era TAMANHO. Com MW casado a concordancia cai")
        print("para o acaso -> dentro da serie o maxT nao ordena alem do tamanho.")
    else:
        print("\nVEREDITO: com MW casado ainda ha' ordenacao (p<0.05). SAR residual")
        print("existe ACIMA do tamanho — o teste pooled nao era so' MW.")


if __name__ == "__main__":
    main()
