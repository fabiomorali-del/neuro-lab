"""Robustez do teste A pooled: CA II domina? (scaffold ponderado vs par ponderado)

O pooled de docs/08 da' 0,8284 concordante em 84 scaffolds/20.026 pares. Mas
CA II contribui 38 dos 84 scaffolds (45%) e scaffolds com muitos ativos/inativos
contribuem com n_a*n_i pares, entao um punhado de scaffolds grandes pode carregar
o numero.

Duas reformulacoes que tiram a ponderacao por pares:

1. concordancia POR SCAFFOLD (media das fracoes por scaffold; cada scaffold vale 1)
2. leave-one-target-out: refazer a media por scaffold tirando o alvo inteiro

Se o pooled for so' efeito de CA II ou de scaffolds gigantes, estas duas caem.
"""
import sys
from collections import defaultdict

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0, "lab")
from chembl_cache import fetch_band  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
T = [("CHEMBL251", "A2A"), ("CHEMBL209", "A1"), ("CHEMBL273", "D2"),
     ("CHEMBL1867", "D3"), ("CHEMBL233", "Mu"), ("CHEMBL204", "Trombina"),
     ("CHEMBL279", "VEGFR2"), ("CHEMBL203", "EGFR"), ("CHEMBL220", "AChE"),
     ("CHEMBL205", "CA II"), ("CHEMBL1914", "Nav1.7")]


def load(smis):
    out = []
    for s in smis:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        sc = MurckoScaffold.GetScaffoldForMol(m)
        out.append((Chem.MolToSmiles(sc) if sc.GetNumAtoms() else "",
                    GEN.GetFingerprint(m)))
    return out


def main():
    rng = np.random.default_rng(20261216)
    per_scaff = []  # (target, n_a, n_i, frac)
    for tid, name in T:
        act = fetch_band(tid, hi=100, cap=1500, cut_name="act")
        ina = fetch_band(tid, lo=10000, cap=1500, cut_name="ina")
        if len(act) < 60 or len(ina) < 60:
            continue
        A = load(act); I = load(ina)
        if len(A) < 40 or len(I) < 40:
            continue

        act_by_s = defaultdict(list)
        for s, fp in A:
            if s:
                act_by_s[s].append(fp)

        def score(fp, own_s):
            ref = [g for s, lst in act_by_s.items() if s != own_s for g in lst]
            return float(max(DataStructs.BulkTanimotoSimilarity(fp, ref))) if ref else None

        sa = [score(fp, s) for s, fp in A]
        si = [score(fp, s) for s, fp in I]

        by_a = defaultdict(list)
        by_i = defaultdict(list)
        for k, (s, fp) in enumerate(A):
            if sa[k] is not None and s:
                by_a[s].append(sa[k])
        for k, (s, fp) in enumerate(I):
            if si[k] is not None and s:
                by_i[s].append(si[k])

        for s, la in by_a.items():
            li = by_i.get(s, [])
            if len(la) < 2 or len(li) < 2:
                continue
            conc = 0.0
            tot = 0
            for x in la:
                for y in li:
                    if x > y:
                        conc += 1
                    elif x == y:
                        conc += 0.5
                    tot += 1
            per_scaff.append((name, len(la), len(li), conc / tot, tot))

    if not per_scaff:
        raise SystemExit("ABORTADO")

    fr = np.array([p[3] for p in per_scaff])
    print(f"scaffolds: {len(per_scaff)}")
    print(f"concordancia media por scaffold (cada scaffold = 1): {fr.mean():.4f} +- {fr.std()/np.sqrt(len(fr)):.4f}")
    print(f"  mediana {np.median(fr):.4f}  min {fr.min():.3f}  max {fr.max():.3f}")
    big = sorted(per_scaff, key=lambda p: -p[4])[:5]
    print("\n5 scaffolds com mais pares:")
    for name, na, ni, f, tot in big:
        print(f"  {name:9s} na={na:3d} ni={ni:3d} pares={tot:6d} frac={f:.3f}")
    small = sorted(per_scaff, key=lambda p: p[4])[:3]
    print("3 scaffolds com menos pares (piso):")
    for name, na, ni, f, tot in small:
        print(f"  {name:9s} na={na:3d} ni={ni:3d} pares={tot:6d} frac={f:.3f}")

    # leave-one-target-out (media por scaffold, sem ponderar pares)
    print("\nleave-one-target-out (media por scaffold):")
    by_t = defaultdict(list)
    for name, na, ni, f, tot in per_scaff:
        by_t[name].append(f)
    for name in sorted(by_t):
        others = [f for n, _, _, f, _ in per_scaff if n != name]
        if not others:
            continue
        print(f"  sem {name:9s}: {np.mean(others):.4f}  (alvo tinha {len(by_t[name]):2d} scaffolds, "
              f"contribuicao {100*len(by_t[name])/len(per_scaff):4.1f}%)")

    # bootstrap CI do pooled ponderado-por-pares e do nao-ponderado
    print("\nbootstrap 2000x, 95% CI:")
    for label, weighted in (("por pares (pooled)", True), ("por scaffold", False)):
        vals = []
        idx = np.arange(len(per_scaff))
        for _ in range(2000):
            s = rng.choice(idx, size=len(idx), replace=True)
            if weighted:
                w = np.array([per_scaff[i][4] for i in s], float)
                v = np.array([per_scaff[i][3] for i in s], float)
                vals.append((v * w).sum() / w.sum())
            else:
                vals.append(np.mean([per_scaff[i][3] for i in s]))
        vals = np.array(vals)
        print(f"  {label:20s}: {vals.mean():.4f}  [{np.percentile(vals,2.5):.4f}, {np.percentile(vals,97.5):.4f}]")


if __name__ == "__main__":
    main()
