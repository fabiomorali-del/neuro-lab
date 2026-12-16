"""Is there ACTUAL room for a new molecule in this target?

Method: generate decorated analogs on the scaffold families that really carry
potency (measured Ki), then measure how much of the resulting space is already
occupied by the 1218 known actives (Tanimoto against the whole real set).

This is the honest novelty test. Low Tanimoto does not mean patentable, it means
"not the same molecule". Anything else would be an overclaim.
"""
import itertools
import json

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, DataStructs, Lipinski, rdFingerprintGenerator
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def props(m):
    return dict(mw=Descriptors.MolWt(m), clogp=Crippen.MolLogP(m),
                tpsa=rdMolDescriptors.CalcTPSA(m), hbd=Lipinski.NumHDonors(m),
                rot=rdMolDescriptors.CalcNumRotatableBonds(m))


# Decoration vectors, applied to the two best-performing real scaffolds.
# {X} is the attachment point (an aromatic H position, simplified as substituent).
SCAFFOLDS = {
    # best measured family: triazolo-pyrimidine with furan, Ki median 2.3 nM
    "triazolopirimidina": "c1ccc(Cn2nnc3c(-c4ccco4)ncnc32)cc1{X}",
    # second: pyrazolo-pyrimidine, Ki median 4.6 nM
    "pirazolopirimidina": "c1ccc(CCCn2ncc3c2ncn2nc(-c4ccco4)nc32)cc1{X}",
    # third: purine-xanthine-like (83.6% of the base)
    "purina-diona": "O=c1[nH]c2c(ncn2Cc2ccccc2)c(=O)[nH]1{X}",
}

# Decorations that change polarity/basicity without exploding mass
DECOR = {
    "H": "",
    "F": "F",
    "OH": "O",
    "OMe": "OC",
    "NH2": "N",
    "NMe2": "N(C)C",
    "CN": "C#N",
    "CONH2": "C(=O)N",
    "SO2Me": "S(=O)(=O)C",
    "morfolinometil": "CN1CCOCC1",
    "piperazinometil": "CN1CCNCC1",
    "aminometil": "CN",
    "carboxi": "C(=O)O",
    "hidroxietil": "CCO",
    "imidazolil": "c1cnc[nH]1",
    "tiazolil": "c1cscn1",
}


def main():
    real = [r for r in json.load(open("results/chembl_a2a.json")) if r.get("smiles")]
    real_fps = [(r, GEN.GetFingerprint(Chem.MolFromSmiles(r["smiles"])))
                for r in real if Chem.MolFromSmiles(r["smiles"]) is not None]
    print(f"referência: {len(real_fps)} antagonistas A2A reais medidos")

    POT = dict(mw=(300, 460), tpsa=(70, 135), clogp=(-1.0, 4.5), rot=(0, 9))

    rows = []
    for sname, tmpl in SCAFFOLDS.items():
        for dname, deco in DECOR.items():
            smi = tmpl.format(X=deco)
            m = Chem.MolFromSmiles(smi)
            if m is None:
                continue
            p = props(m)
            fp = GEN.GetFingerprint(m)
            sims = np.array(DataStructs.BulkTanimotoSimilarity(fp, [f for _, f in real_fps]))
            i = int(sims.argmax())
            rows.append(dict(
                scaffold=sname, decor=dname, smi=Chem.MolToSmiles(m), **p,
                in_potency_box=(POT["mw"][0] <= p["mw"] <= POT["mw"][1]
                                and POT["tpsa"][0] <= p["tpsa"] <= POT["tpsa"][1]
                                and POT["clogp"][0] <= p["clogp"] <= POT["clogp"][1]
                                and p["rot"] <= POT["rot"][1]),
                max_tanimoto=round(float(sims.max()), 3),
                nearest=real_fps[i][0]["chembl_id"],
                nearest_ki=float(real_fps[i][0]["ki_nM"]),
            ))

    n = len(rows)
    box = [r for r in rows if r["in_potency_box"]]
    novel = [r for r in box if r["max_tanimoto"] < 0.40]
    print(f"análogos gerados: {n}")
    print(f"na caixa de potência real (MW 300-460, TPSA 70-135): {len(box)} ({100*len(box)/n:.0f}%)")
    print(f"desses, Tanimoto < 0.40 vs TODA a base real: {len(novel)} ({100*len(novel)/max(1,len(box)):.0f}%)")
    print()
    print("Tanimoto máximo por scaffold (quão perto o melhor análogo chega do real):")
    for s in SCAFFOLDS:
        rs = [r for r in rows if r["scaffold"] == s]
        if rs:
            print(f"  {s:22s} maxT mediano {np.median([r['max_tanimoto'] for r in rs]):.3f}"
                  f"  menor {min(r['max_tanimoto'] for r in rs):.3f}")

    print()
    print("candidatos com menor similaridade à química conhecida (mais 'novos'):")
    for r in sorted(novel, key=lambda x: x["max_tanimoto"])[:10]:
        print(f"  {r['scaffold']:20s} {r['decor']:16s} MW {r['mw']:6.1f} TPSA {r['tpsa']:5.1f} "
              f"logP {r['clogp']:5.2f}  maxT {r['max_tanimoto']:.3f}  (vizinho Ki {r['nearest_ki']:.1f})")

    json.dump(rows, open("results/novelty_scan.json", "w"), indent=2, ensure_ascii=False)
    print("\n-> results/novelty_scan.json")


if __name__ == "__main__":
    main()
