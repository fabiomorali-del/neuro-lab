"""Design of a synthesizable candidate on the validated A2A series.

Direction was corrected mid-project:
  - thieno[3,2-d]pyrimidine-2,4-dione is a synthetic INTERMEDIATE (made in one
    step from methyl 3-aminothiophene-2-carboxylate + urea), NOT the A2A active;
  - the validated actives are 2-aryl-4-aminothieno[3,2-d]pyrimidines.

Design constraints taken from the literature review (Shook & Jackson,
ACS Chem Neurosci 2011, PMC3369712):
  1. bare furan at C2 gives metabolic liability;
  2. basic tertiary amines raise hERG inhibition.

The template uses ring-closure digit 4 for the substituents, because digits
1,2,3 are held open by the aryl and core fragments. Reusing a digit while its
ring is open is what silently produced invalid SMILES in three earlier rounds.
The builder is asserted against a verified reference before any output.
"""
import json

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, DataStructs, Descriptors, Lipinski, rdFingerprintGenerator
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

# Verified reference: 2-(furan-2-yl)-4-morpholino-thieno[3,2-d]pyrimidine
# C14H13N3O2S, MW 287.3
REFERENCE = "c1cc(-c2nc(N3CCOCC3)c3ccsc3n2)co1"

ARYL = {
    "furan-2-il":      "c1cc({A})co1",
    "tiazol-2-il":     "c1ncc({A})s1",
    "tiazol-5-il":     "c1c({A})csc1",
    "oxazol-2-il":     "c1ncc({A})o1",
    "isoxazol-5-il":   "c1cc({A})on1",
    "1,2,4-oxadiazol": "c1nc({A})no1",
    "tiofen-2-il":     "c1cc({A})cs1",
    "fenil":           "c1ccc({A})cc1",
    "2-piridil":       "c1ccc({A})nc1",
    "3-piridil":       "c1cc({A})cnc1",
    "4-F-fenil":       "c1ccc({A})cc1F",
    "4-CN-fenil":      "c1ccc({A})cc1C#N",
    "4-SO2Me-fenil":   "c1ccc({A})cc1S(=O)(=O)C",
}

AMINE = {
    "morfolina":       "N4CCOCC4",
    "3-oxa-8-azabici": "C4COCCN4",
    "3-Me-morfolina":  "CC4COCCN4",
    "N-acetilpiperaz": "N4CCN(C(C)=O)CC4",
    "azetidina":       "N4CCC4",
    "N-Me-piperazina": "N4CCN(C)CC4",
}


def build(aryl_tmpl, amine_smi):
    return aryl_tmpl.replace("{A}", f"c2nc({amine_smi})c3ccsc3n2")


def flags(c2, amine):
    f = []
    if c2.startswith("furan"):
        f.append("furan: labilidade metabolica (ref.1)")
    elif c2.startswith("tiofen"):
        f.append("tiofeno: oxidacao possivel")
    if amine in ("N-Me-piperazina", "azetidina"):
        f.append("amina basica terciaria: risco hERG (ref.2)")
    if "SO2Me" in c2:
        f.append("sulfona: logP baixo")
    return f


def main():
    ref = Chem.MolFromSmiles(REFERENCE)
    assert ref is not None
    got = Chem.MolFromSmiles(build(ARYL["furan-2-il"], "N4CCOCC4"))
    assert got is not None, "builder produced invalid SMILES for the reference"
    a, b = Chem.MolToSmiles(got), Chem.MolToSmiles(ref)
    assert a == b, f"builder mismatch:\n  ref   {b}\n  built {a}"
    print(f"CONTROLE do construtor: OK -> {a}")
    print(f"CONTROLE formula: {rdMolDescriptors.CalcMolFormula(ref)} "
          f"MW {Descriptors.MolWt(ref):.1f}")
    print()

    real = [r for r in json.load(open("results/chembl_a2a.json")) if r.get("smiles")]
    fps = []
    for r in real:
        m = Chem.MolFromSmiles(r["smiles"])
        if m:
            fps.append((r, GEN.GetFingerprint(m)))

    G = dict(mw=436, clogp=4.41, tpsa=94, hbd=2, rot=6)
    rows, failed = [], []
    for c2, tmpl in ARYL.items():
        for am, ams in AMINE.items():
            m = Chem.MolFromSmiles(build(tmpl, ams))
            if m is None:
                failed.append((c2, am))
                continue
            p = dict(mw=Descriptors.MolWt(m), clogp=Crippen.MolLogP(m),
                     tpsa=rdMolDescriptors.CalcTPSA(m),
                     hbd=Lipinski.NumHDonors(m),
                     rot=rdMolDescriptors.CalcNumRotatableBonds(m))
            fp = GEN.GetFingerprint(m)
            sims = np.array(DataStructs.BulkTanimotoSimilarity(fp, [f for _, f in fps]))
            i = int(sims.argmax())
            rows.append(dict(c2=c2, amine=am, smi=Chem.MolToSmiles(m), **p,
                             formula=rdMolDescriptors.CalcMolFormula(m),
                             max_tanimoto=round(float(sims.max()), 3),
                             nearest=fps[i][0]["chembl_id"],
                             nearest_ki=float(fps[i][0]["ki_nM"]),
                             flags=flags(c2, am),
                             gate=all(p[k] <= v for k, v in G.items())))

    print(f"gerados: {len(rows)}   falhas de montagem: {len(failed)}")
    if failed:
        print(f"  falhas: {failed[:6]}")
    print(f"passam o gate calibrado: {sum(r['gate'] for r in rows)}")
    clean = [r for r in rows if r["gate"] and not r["flags"]]
    print(f"gate + sem flag de seguranca: {len(clean)}")
    print()

    print("eixo C2 (C4=morfolina); referencia da literatura = furan")
    print(f"  {'C2':17s} {'MW':>6s} {'logP':>6s} {'TPSA':>6s} {'maxT':>6s} {'Ki viz':>7s}  flags")
    for r in rows:
        if r["amine"] == "morfolina":
            print(f"  {r['c2']:17s} {r['mw']:6.1f} {r['clogp']:6.2f} {r['tpsa']:6.1f} "
                  f"{r['max_tanimoto']:6.3f} {r['nearest_ki']:7.1f}  {'; '.join(r['flags']) or '-'}")

    print()
    print("FINALISTAS (gate + sem flag), por menor similaridade:")
    for r in sorted(clean, key=lambda x: x["max_tanimoto"])[:6]:
        print(f"  C2={r['c2']:15s} C4={r['amine']:17s} {r['formula']:14s} MW {r['mw']:6.1f} "
              f"logP {r['clogp']:5.2f} TPSA {r['tpsa']:5.1f} maxT {r['max_tanimoto']:.3f}")
        print(f"     {r['smi']}")

    json.dump(rows, open("results/validated_series.json", "w"), indent=2, ensure_ascii=False)
    print("\n-> results/validated_series.json")


if __name__ == "__main__":
    main()
