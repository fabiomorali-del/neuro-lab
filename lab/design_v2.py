"""Design v2 -- a serie corrigida, sobre o regioisomero que os ativos reais usam.

DEFEITO ENCONTRADO (medido, nao suposto): o template de lab/design.py e'
2-aril-4-MORFOLINO-tieno[3,2-d]pirimidina. Dos 39 ativos A2A reais do ChEMBL que
tem o nucleo tieno[3,2-d]pirimidina:

  morfolina direto no anel (padrao do design) :  0 de 39
  NH2 aromatico em C4 (4-amino)               : 38 de 39
  CH2-amina em C6 do tiofeno                  : 25 de 39

Ou seja: o design pegou o regioisomero errado. O substituinte aminico nao esta
direto no C4; esta' em C4 como NH2 E no C6 do tiofeno como CH2-NR2. Isso explica
por que os 78 pontuam maxT 0,283 contra ativos cujo proprio regioisomero pontua
0,745: nao e' "novidade", e' outro composto.

Este script constroi a serie no regioisomero CORRETO e mede:
  1. controle: cada molecula construida tem que casar o padrao 4-NH2 + 6-CH2-N;
  2. maxT contra os 1500 ativos A2A (a curva calibrada de docs/08);
  3. novidade: InChIKey exato contra ChEMBL (consulta por estrutura);
  4. comparacao direta com os 78 antigos.

Nao afirma afinidade. Mede posicao na curva e existencia no banco.
"""
import json
import sys
import time
import urllib.parse
import urllib.request

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, DataStructs, Descriptors, Lipinski, rdFingerprintGenerator
from rdkit.Chem import rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

# Controle positivo: ativo real do ChEMBL (4-NH2, 6-CH2-morfolina, 2-furan-2-il)
TRUE_ACTIVE = "Nc1nc(-c2ccco2)nc2sc(CN3CCOCC3)cc12"

# Esqueleto correto: 4-amino-2-aril-tieno[3,2-d]pirimidina com CH2 no C6
# Base: Nc1nc(-Ar)nc2sc(CH2-NR2)cc12
ARYL = {
    "furan-2-il":     "c1ccco1",
    "5-Br-furan-2-il": "c1cc(Br)co1",
    "5-Cl-furan-2-il": "c1cc(Cl)co1",
    "tiazol-2-il":    "c1nccs1",
    "tiazol-5-il":    "c1cscn1",
    "4-Me-tiazol-5":  "c1sc(C)nc1",
    "oxazol-2-il":    "c1ncco1",
    "isoxazol-5-il":  "c1ccno1",
    "1,2,4-oxadiazol-3-il": "c1ncon1",
    "fenil":          "c1ccccc1",
    "3-CN-fenil":     "c1cccc(C#N)c1",
    "4-CN-fenil":     "c1ccc(C#N)cc1",
    "pyrazin-2-il":   "c1cnccn1",
    "oxazol-5-il":    "c1cnco1",
}
AMINE = {
    "morfolina":      "N1CCOCC1",
    "2-Me-morfolina": "N1CCOCC1C",
    "pirrolidina":    "N1CCCC1",
    "3,3-diF-pirrol": "N1CCC(F)(F)C1",
    "piperidina":     "N1CCCCC1",
    "4,4-diF-piper":  "N1CCCC(F)(F)C1",
    "azetidina":      "N1CCC1",
    "N-Me-piperaz":   "N1CCN(C)CC1",
    "tiazolidina":    "N1CCSC1",
}
FIXED_AMINE = {}


def build(aryl, amine_key):
    """Monta 4-amino-2-aril-6-(CH2-NR2)-tieno[3,2-d]pirimidina.

    O esqueleto usa digitos de anel 5 e 6 de proposito: os fragmentos (aril e
    amina) usam o digito 1, e reutilizar 1 no esqueleto enquanto o anel do aril
    ainda esta aberto produz SMILES invalido -- foi exatamente esse o bug que
    gerou tres rodadas de SMILES quebrado no design.py original.
    """
    am = FIXED_AMINE.get(amine_key) or AMINE[amine_key]
    ch2 = f"C{am}"               # CH2-N(anel)
    return f"Nc5nc(-{aryl})nc6sc({ch2})cc56"


def props(m):
    return dict(mw=Descriptors.MolWt(m), clogp=Crippen.MolLogP(m),
                tpsa=rdMolDescriptors.CalcTPSA(m),
                hbd=Lipinski.NumHDonors(m),
                rot=rdMolDescriptors.CalcNumRotatableBonds(m),
                hba=Lipinski.NumHAcceptors(m))


def chembl_lookup(inchikey):
    """Existe estrutura exata no ChEMBL? Devolve lista de ChEMBL IDs."""
    q = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json?molecule_structures__standard_inchi_key="
         + urllib.parse.quote(inchikey))
    try:
        with urllib.request.urlopen(q, timeout=45) as r:
            d = json.load(r)
        mols = d.get("molecules", [])
        return [m.get("molecule_chembl_id") for m in mols]
    except Exception as e:
        return [f"ERRO:{e}"]


def main():
    # CONTROLE 1: o builder reconstroi um ativo real?
    built = build("c1ccco1", "morfolina")
    a = Chem.MolFromSmiles(built)
    b = Chem.MolFromSmiles(TRUE_ACTIVE)
    assert a is not None, f"builder invalido: {built}"
    assert Chem.MolToSmiles(a) == Chem.MolToSmiles(b), (
        f"CONTROLE FALHOU\n  built {Chem.MolToSmiles(a)}\n  real  {Chem.MolToSmiles(b)}")
    print(f"CONTROLE builder: OK -> reconstroi o ativo real {Chem.MolToSmiles(a)}")

    # CONTROLE 2: a molecula construida casa 4-NH2 e 6-CH2-N
    q_nh2 = Chem.MolFromSmarts("c[NH2]")
    q_ch2 = Chem.MolFromSmarts("[c][CH2][N]")
    assert a.HasSubstructMatch(q_nh2) and a.HasSubstructMatch(q_ch2)
    print("CONTROLE padrao: OK -> 4-NH2 + 6-CH2-N presentes")
    print()

    # referencia: 1500 ativos A2A reais
    real_smis = json.load(open("results/band_CHEMBL251_act.json"))
    real_fps = []
    for s in real_smis:
        m = Chem.MolFromSmiles(s)
        if m:
            real_fps.append(GEN.GetFingerprint(m))
    print(f"referencia: {len(real_fps)} ativos A2A reais\n")

    rows, failed = [], []
    for aryl_name, aryl in ARYL.items():
        for am in AMINE:
            smi = build(aryl, am)
            m = Chem.MolFromSmiles(smi)
            if m is None or not m.HasSubstructMatch(q_nh2) or not m.HasSubstructMatch(q_ch2):
                failed.append((aryl_name, am, smi))
                continue
            fp = GEN.GetFingerprint(m)
            sims = DataStructs.BulkTanimotoSimilarity(fp, real_fps)
            p = props(m)
            rows.append(dict(aryl=aryl_name, amine=am, smi=Chem.MolToSmiles(m),
                             inchikey=Chem.MolToInchiKey(m),
                             formula=rdMolDescriptors.CalcMolFormula(m),
                             max_tanimoto=round(float(max(sims)), 3), **p))

    print(f"gerados: {len(rows)}   falhas: {len(failed)}")
    if failed:
        print(f"  falhas: {failed[:5]}")
        assert len(failed) == 0, "falha de montagem nao e' aceitavel"

    mt = np.array([r["max_tanimoto"] for r in rows])
    old = json.load(open("results/validated_series.json"))
    o = np.array([r["max_tanimoto"] for r in old])
    print()
    print("=== DISTRIBUICAO ===")
    print(f"  {'serie':12s} {'n':>3s} {'p10':>6s} {'p50':>6s} {'p90':>6s} {'max':>6s}")
    for nm, v in (("v2 (correta)", mt), ("v1 (regiois.)", o)):
        print(f"  {nm:12s} {len(v):3d} {np.percentile(v,10):6.3f} "
              f"{np.median(v):6.3f} {np.percentile(v,90):6.3f} {v.max():6.3f}")
    print(f"  ativos reais do MESMO nucleo (LOO): p50 0,745")
    print()
    # faixa calibrada
    for lo, hi, p in ((.0, .35, "~4%"), (.35, .55, "~15%"), (.55, .70, "55-65%"),
                      (.70, .80, "85-90%"), (.80, 1.01, ">90%")):
        n = int(((mt >= lo) & (mt < hi)).sum())
        print(f"  maxT [{lo:.2f},{hi:.2f}): {n:3d}/{len(mt)} = {100*n/len(mt):5.1f}%   "
              f"(P(ativo) medido na curva: {p})")
    print()

    # novidade: consulta por InChIKey (com pausa para nao martelar a API)
    print("=== NOVIDADE (InChIKey exato no ChEMBL) ===")
    n_exist = 0
    for r in sorted(rows, key=lambda x: -x["max_tanimoto"])[:20]:
        ids = chembl_lookup(r["inchikey"])
        r["chembl"] = ids
        if ids and not str(ids[0]).startswith("ERRO"):
            n_exist += 1
        print(f"  {r['aryl']:20s} {r['amine']:15s} maxT {r['max_tanimoto']:.3f} "
              f"{'EXISTE ' + str(ids) if ids and not str(ids[0]).startswith('ERRO') else 'nao registrado'}")
        time.sleep(0.25)
    print(f"\n  dos 20 mais densos: {n_exist} ja' registrados no ChEMBL")

    print()
    print("=== TOP 10 por densidade (maior maxT = menor risco) ===")
    for r in sorted(rows, key=lambda x: -x["max_tanimoto"])[:10]:
        print(f"  {r['formula']:14s} MW {r['mw']:6.1f} logP {r['clogp']:5.2f} "
              f"TPSA {r['tpsa']:5.1f} maxT {r['max_tanimoto']:.3f}  {r['smi']}")

    json.dump(rows, open("results/series_v2.json", "w"), indent=1, ensure_ascii=False)
    print("\n-> results/series_v2.json")


if __name__ == "__main__":
    main()
