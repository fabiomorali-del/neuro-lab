"""Falsification: does the calibrated property gate accept REAL A2A antagonists?

The gate was calibrated on 15 approved CNS drugs (p90 envelope). If it rejects
the actual measured chemistry of the target, the gate is the thing that is
wrong, and every candidate it approved is worthless.
"""
import json

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

GATE = dict(mw=436.0, clogp=4.41, tpsa=94.0, hbd=2.0, rot=6.0)


def desc(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    return dict(mw=Descriptors.MolWt(m), clogp=Crippen.MolLogP(m),
                tpsa=rdMolDescriptors.CalcTPSA(m), hbd=Lipinski.NumHDonors(m),
                rot=rdMolDescriptors.CalcNumRotatableBonds(m),
                heavy=m.GetNumHeavyAtoms(),
                rings=rdMolDescriptors.CalcNumRings(m),
                arom=rdMolDescriptors.CalcNumAromaticRings(m))


def passes(d):
    return all(d[k] <= v for k, v in GATE.items())


def main():
    data = json.load(open("results/chembl_a2a.json"))
    rows = []
    for r in data:
        if not r.get("smiles"):
            continue
        d = desc(r["smiles"])
        if d is None:
            continue
        d.update(chembl_id=r["chembl_id"], ki=r["ki_nM"], pref=r.get("pref_name"))
        d["pass"] = passes(d)
        rows.append(d)
    n = len(rows)
    print(f"antagonistas A2A reais analisados: {n}")
    if n == 0:
        return

    k = sum(r["pass"] for r in rows)
    print(f"aprovados pelo gate calibrado (p90 de 15 fármacos CNS): {k}/{n} ({100*k/n:.1f}%)")
    print()

    ptr = 100 * k / n
    if ptr < 10:
        print(f"VEREDITO: gate REPROVA {100-ptr:.0f}% da química ativa real do alvo.")
        print("         O gate está errado, não a química. Descartar a biblioteca aprovada.")
    elif ptr < 40:
        print("VEREDITO: gate restritivo mas funcional; aceita uma minoria da química real.")
    else:
        print("VEREDITO: gate compatível com a química real do alvo. Biblioteca tem valor.")
    print()

    labels = ["mw", "clogp", "tpsa", "hbd", "rot", "heavy", "rings", "arom"]
    print("distribuição real dos antagonistas A2A (mediana / p90 / max):")
    for lab in labels:
        v = np.array([r[lab] for r in rows])
        print(f"  {lab:6s} {np.median(v):8.1f} {np.percentile(v,90):8.1f} {v.max():8.1f}"
              f"   | gate {GATE.get(lab, '-')}")

    print()
    for lab, lim in GATE.items():
        v = np.array([r[lab] for r in rows])
        print(f"  viola {lab:6s} em {int((v > lim).sum()):4d}/{n} ({100*(v>lim).mean():5.1f}%)")

    print()
    pot = sorted([r for r in rows if r["ki"] <= 20], key=lambda r: r["ki"])[:10]
    print("mais potentes (Ki <= 20 nM) e se passam no gate:")
    for r in pot:
        print(f"  {r['chembl_id']:16s} Ki {r['ki']:7.2f} nM  MW {r['mw']:6.1f} "
              f"logP {r['clogp']:5.2f} TPSA {r['tpsa']:5.1f}  {'PASSA' if r['pass'] else 'reprovado'}")

    # meu candidato contra a distribuição real
    cands = json.load(open("results/final_candidates.json"))
    print()
    print("meus candidatos vs distribuição real (percentil de MW e TPSA):")
    mws = np.array([r["mw"] for r in rows])
    tpsas = np.array([r["tpsa"] for r in rows])
    for name, c in cands.items():
        if not c:
            continue
        pmw = 100 * (mws <= c["mw"]).mean()
        ptp = 100 * (tpsas <= c["tpsa"]).mean()
        print(f"  {name:46s} MW {c['mw']:6.1f} (p{pmw:4.1f})  TPSA {c['tpsa']:5.1f} (p{ptp:4.1f})")

    json.dump(rows, open("results/gate_vs_chembl.json", "w"), indent=2)
    print("\n-> results/gate_vs_chembl.json")


if __name__ == "__main__":
    main()
