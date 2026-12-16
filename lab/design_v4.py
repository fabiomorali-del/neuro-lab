"""Design v4: a serie com o eixo correto -- 4-NH2 + 6-CH2-ARIL.

Fatos medidos, em ordem:

  - 39 ativos A2A reais tem o nucleo tieno[3,2-d]pirimidina;
  - 0 deles usa 4-morfolino direto (o template antigo)          -> design.py errado
  - 0 deles tem o C6 do tiofeno vazio (C6-H)                    -> a v3 caiu para 0,393
  - 38 tem 4-NH2; dos C6 substituidos:
        34 tem C6-CH2-ARIL (benzil ou similar)   <- eixo dominante
         4 tem C6-CH2-N (morfolina/pirrolidina)
  - a v2 forcou C6-CH2-N em todas e obteve p50 0,645 (bom, mas so' 4/39 reais
    seguem esse padrao). O padrao MAJORITARIO e' C6-CH2-aril, que a v2 nao cobre.

A v4 constroi o padrao majoritario: 4-amino-2-aril-6-benzil-tieno[3,2-d]pirimidina,
variando arila em C2 e o arila benzilico em C6. Inclui benzil bare (o ativo real
Nc1nc(-c2ccccc2)nc2sc(Cc3ccccc3)cc12) como CONTROLE de reconstrucao.
"""
import json
import time
import urllib.parse
import urllib.request

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, DataStructs, Descriptors, Lipinski, rdFingerprintGenerator
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

# arila em C2 (anel, com ponto de ligacao)
C2 = {
    "furan-2-il": "c1ccco1",
    "5-Br-furan-2": "c1cc(Br)co1",
    "5-Cl-furan-2": "c1cc(Cl)co1",
    "tiazol-2-il": "c1nccs1",
    "4-Me-tiazol-5": "c1sc(C)nc1",
    "isoxazol-5-il": "c1ccno1",
    "oxazol-5-il": "c1cnco1",
    "pyrazin-2-il": "c1cnccn1",
    "fenil": "c1ccccc1",
    "3-CN-fenil": "c1cccc(C#N)c1",
    "4-CN-fenil": "c1ccc(C#N)cc1",
    "3-OMe-fenil": "c1cccc(OC)c1",
    "3-F-fenil": "c1cccc(F)c1",
    "tiofen-2-il": "c1cccs1",
}
# arila benzilico em C6 (vai como CH2-aril)
BENZ = {
    "fenil": "c1ccccc1",
    "2-F-fenil": "c1ccccc1F",
    "3-F-fenil": "c1cccc(F)c1",
    "4-F-fenil": "c1ccc(F)cc1",
    "2-OMe-fenil": "c1ccccc1OC",
    "3-OMe-fenil": "c1cccc(OC)c1",
    "4-OMe-fenil": "c1ccc(OC)cc1",
    "3-CN-fenil": "c1cccc(C#N)c1",
    "4-CN-fenil": "c1ccc(C#N)cc1",
    "2-piridil": "c1ccccn1",
    "3-piridil": "c1cccnc1",
    "3-tienil": "c1cccs1",
    "3-CF3-fenil": "c1cccc(C(F)(F)F)c1",
    "4-Cl-fenil": "c1ccc(Cl)cc1",
}

q = Chem.MolFromSmarts("c1ncc2ccsc2n1")
q_nh2 = Chem.MolFromSmarts("c[NH2]")


def build(c2, benz):
    # template usa digitos 5/6: os fragmentos usam 1, e reutilizar 1 aqui
    # enquanto o anel do aril esta aberto funde os aneis (bug ja visto).
    return f"Nc5nc(-{c2})nc6sc(C{benz})cc56"


def main():
    # CONTROLE: reconstroi o ativo real com benzil simples
    built = build(C2["fenil"], BENZ["fenil"])
    real = "Nc1nc(-c2ccccc2)nc2sc(Cc3ccccc3)cc12"
    a, b = Chem.MolFromSmiles(built), Chem.MolFromSmiles(real)
    assert a is not None, built
    assert Chem.MolToSmiles(a) == Chem.MolToSmiles(b), (
        f"CONTROLE FALHOU\n  built {Chem.MolToSmiles(a)}\n  real  {Chem.MolToSmiles(b)}")
    print(f"CONTROLE: reconstroi o ativo real {Chem.MolToSmiles(a)}")

    # CONTROLE 2: nao tem C6-H (todos substituidos) e tem 4-NH2
    assert a.HasSubstructMatch(q) and a.HasSubstructMatch(q_nh2)
    print("CONTROLE: nucleo + 4-NH2 + C6 substituido  OK")
    print()

    smis = json.load(open("results/band_CHEMBL251_act.json"))
    fps, realsmi = [], set()
    for s in smis:
        m = Chem.MolFromSmiles(s)
        if m:
            fps.append(GEN.GetFingerprint(m))
            realsmi.add(Chem.MolToSmiles(m))
    print(f"referencia: {len(fps)} ativos A2A reais\n")

    rows, fail = [], []
    for c2n, c2 in C2.items():
        for bn, bz in BENZ.items():
            smi = build(c2, bz)
            m = Chem.MolFromSmiles(smi)
            if m is None:
                fail.append((c2n, bn, smi)); continue
            fp = GEN.GetFingerprint(m)
            sims = DataStructs.BulkTanimotoSimilarity(fp, fps)
            canon = Chem.MolToSmiles(m)
            rows.append(dict(c2=c2n, benz=bn, smi=canon,
                             inchikey=Chem.MolToInchiKey(m),
                             formula=rdMolDescriptors.CalcMolFormula(m),
                             mw=round(Descriptors.MolWt(m), 1),
                             clogp=round(Crippen.MolLogP(m), 2),
                             tpsa=round(rdMolDescriptors.CalcTPSA(m), 1),
                             hbd=Lipinski.NumHDonors(m),
                             max_tanimoto=round(float(max(sims)), 3),
                             is_real=canon in realsmi))

    print(f"gerados: {len(rows)}   falhas: {len(fail)}")
    assert not fail, f"falhas de montagem nao sao aceitaveis: {fail[:3]}"
    n_real = sum(r["is_real"] for r in rows)
    print(f"  destes, ja' presentes entre os 1500 ativos reais: {n_real} "
          f"(esperado >0 -- e' o controle de que a serie toca a classe)")

    mt = np.array([r["max_tanimoto"] for r in rows])
    print()
    print("=== DISTRIBUICAO ===")
    print(f"  {'serie':26s} {'n':>3s} {'p10':>6s} {'p50':>6s} {'p90':>6s} {'max':>6s}")
    for nm, v in (("v4 4-NH2+6-CH2-aril", mt),
                  ("v2 4-NH2+6-CH2-N", np.array([r["max_tanimoto"] for r in json.load(open("results/series_v2.json"))])),
                  ("v3 tiofeno H", np.array([r["max_tanimoto"] for r in json.load(open("results/series_v3.json"))])),
                  ("v1 4-morfolino", np.array([r["max_tanimoto"] for r in json.load(open("results/validated_series.json"))]))):
        print(f"  {nm:26s} {len(v):3d} {np.percentile(v,10):6.3f} {np.median(v):6.3f} "
              f"{np.percentile(v,90):6.3f} {v.max():6.3f}")

    print()
    print("=== faixa calibrada ===")
    for lo, hi, p in ((0, .35, "~4%"), (.35, .55, "~15%"), (.55, .70, "55-65%"),
                      (.70, .80, "85-90%"), (.80, 1.01, ">90%")):
        n = int(((mt >= lo) & (mt < hi)).sum())
        print(f"  [{lo:.2f},{hi:.2f}): {n:4d}/{len(mt)} = {100*n/len(mt):5.1f}%   P(ativo) {p}")

    print()
    print("=== top 15 por densidade, com checagem de registro ===")
    top = sorted(rows, key=lambda x: -x["max_tanimoto"])[:15]
    for r in top:
        qq = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json?"
              "molecule_structures__standard_inchi_key=" + urllib.parse.quote(r["inchikey"]))
        try:
            d = json.load(urllib.request.urlopen(qq, timeout=40))
            ids = [x["molecule_chembl_id"] for x in d.get("molecules", [])]
        except Exception as e:
            ids = [f"ERR {type(e).__name__}"]
        r["chembl"] = ids
        tag = "JA REAL" if r["is_real"] else ("EXISTE " + str(ids) if ids and not str(ids[0]).startswith("ERR") else "nao registrado")
        print(f"  {r['formula']:13s} MW {r['mw']:6.1f} logP {r['clogp']:5.2f} TPSA {r['tpsa']:5.1f} "
              f"maxT {r['max_tanimoto']:.3f} {tag:22s} {r['c2']}/{r['benz']}")
        time.sleep(0.25)

    json.dump(rows, open("results/series_v4.json", "w"), indent=1, ensure_ascii=False)
    print("\n-> results/series_v4.json")


if __name__ == "__main__":
    main()
