"""Where does the real A2A antagonist chemistry live, and where do my
candidates sit relative to it?

This resolves the contradiction: 83.6% of measured A2A antagonists in ChEMBL
carry a purine/xanthine-like core, but my library optimised away from the
real property envelope. Leaving it there without knowing WHICH is the better
starting point would be sloppy.
"""
import json
from collections import Counter

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, DataStructs, Lipinski, rdFingerprintGenerator
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

PURINE = Chem.MolFromSmarts("[#6;R]1~[#6;R]~[#7;R]~[#6;R]~[#7;R]~[#6;R]1")


def describe(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    return dict(
        mw=Descriptors.MolWt(m), clogp=Crippen.MolLogP(m),
        tpsa=rdMolDescriptors.CalcTPSA(m), hbd=Lipinski.NumHDonors(m),
        rot=rdMolDescriptors.CalcNumRotatableBonds(m),
        scaffold=Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)),
        purine=m.HasSubstructMatch(PURINE),
    )


def main():
    raw = [r for r in json.load(open("results/chembl_a2a.json")) if r.get("smiles")]
    rows = []
    for r in raw:
        d = describe(r["smiles"])
        if d is None:
            continue
        d.update(chembl_id=r["chembl_id"], ki=float(r["ki_nM"]), smiles=r["smiles"])
        rows.append(d)
    print(f"antagonistas A2A com estrutura valida: {len(rows)}")

    pur = [r for r in rows if r["purine"]]
    oth = [r for r in rows if not r["purine"]]
    print(f"com nucleo purinico (anel 6 com 2 N): {len(pur)} ({100*len(pur)/len(rows):.1f}%)")
    for name, grp in (("purinicas", pur), ("nao-purinicas", oth)):
        if not grp:
            continue
        k = np.array([r["ki"] for r in grp])
        print(f"  {name:14s} Ki med {np.median(k):7.2f} nM | Ki<=10nM {100*(k<=10).mean():5.1f}%"
              f" | MW med {np.median([r['mw'] for r in grp]):6.1f}"
              f" | TPSA med {np.median([r['tpsa'] for r in grp]):6.1f}")

    print("\nscaffolds mais frequentes na quimica real:")
    for sc, n in Counter(r["scaffold"] for r in rows).most_common(6):
        kis = [r["ki"] for r in rows if r["scaffold"] == sc]
        print(f"  n={n:4d} Ki med {np.median(kis):7.1f} nM  {sc[:56]}")

    print("\nmeu nucleo vs o padrao purinico:")
    for k, v in {"C0": "O=c1[nH]c2sccc2c(=O)[nH]1",
                 "C2": "Cn1c(=O)c2sccc2c(=O)n1CCN1CCOCC1"}.items():
        m = Chem.MolFromSmiles(v)
        print(f"  {k}: purine={m.HasSubstructMatch(PURINE)} "
              f"scaffold={Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))}")

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [(r, gen.GetFingerprint(Chem.MolFromSmiles(r["smiles"]))) for r in rows]
    cands = json.load(open("results/final_candidates.json"))
    print("\nTanimoto dos meus candidatos contra a quimica real do alvo:")
    for name, c in cands.items():
        if not c:
            continue
        fp = gen.GetFingerprint(Chem.MolFromSmiles(c["smi"]))
        sims = np.array(DataStructs.BulkTanimotoSimilarity(fp, [f for _, f in fps]))
        i = int(sims.argmax())
        c["max_tanimoto"] = round(float(sims.max()), 3)
        c["nearest_chembl"] = fps[i][0]["chembl_id"]
        c["nearest_ki_nM"] = fps[i][0]["ki"]
        print(f"  {name:46s} maxT {sims.max():.3f} vs {fps[i][0]['chembl_id']} "
              f"(Ki {fps[i][0]['ki']:.2f} nM)")

    json.dump({"rows": rows, "candidates": cands},
              open("results/chemistry_landscape.json", "w"), indent=2)
    print("\n-> results/chemistry_landscape.json")


if __name__ == "__main__":
    main()
