"""Design v3: a serie minima que os ativos reais usam -- so' o 4-amino, sem CH2-amina.

Achado que motivou: dos 39 ativos A2A com nucleo tieno[3,2-d]pirimidina,

    ambos (4-NH2 E 6-CH2-N)  25
    so' 4-NH2 (tiofeno vazio) 13
    so' 6-CH2-N (sem NH2)      0
    nenhum                      1

A v2 forca os dois padroes. Mas 13 ativos reais tem SO' o NH2. A v3 e' a serie
curta: 4-amino-2-aril-tieno[3,2-d]pirimidina, sem substituinte em C6. Se ela
pontuar na mesma faixa que a v2, o CH2-amina nao e' requisito -- e' otimizacao.
Se pontuar muito mais baixo, o CH2-amina e' o que sustenta a densidade.

Mesmo controle de builder: reconstroi um ativo real com nucleo + so' NH2 antes de
gerar. Mesma referencia de 1500 ativos A2A. Mesma checagem de ChEMBL por InChIKey.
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

# ativo real do grupo "so' NH2": 2-(furan-2-il)-tieno[3,2-d]pirimidin-4-amina?
# conferir na lista dos 39: pegar do ChEMBL
ARYL = json.load(open("results/series_v2.json"))
# reusar conjunto de arilas da v2
_aryl_set = {}
for r in ARYL:
    _aryl_set[r["aryl"]] = r["smi"]  # nao serve direto; reconstruir abaixo

# mesma tabela de arilas do v2 (string de substituicao, sem anel numerado)
AR = {
    "furan-2-il": "c2ccco2",
    "5-Br-furan-2-il": "c2cc(Br)co2",
    "5-Cl-furan-2-il": "c2cc(Cl)co2",
    "tiazol-2-il": "c2nccs2",
    "tiazol-5-il": "c2cscn2",
    "4-Me-tiazol-5": "c2sc(C)nc2",
    "oxazol-2-il": "c2ncco2",
    "isoxazol-5-il": "c2ccno2",
    "1,2,4-oxadiazol-3-il": "c2ncon2",
    "fenil": "c2ccccc2",
    "3-CN-fenil": "c2cccc(C#N)c2",
    "4-CN-fenil": "c2ccc(C#N)cc2",
    "pyrazin-2-il": "c2cnccn2",
    "oxazol-5-il": "c2cnco2",
    "3-Me-fenil": "c2cccc(C)c2",
    "4-Me-fenil": "c2ccc(C)cc2",
    "4-F-fenil": "c2ccc(F)cc2",
    "2-OMe-fenil": "c2ccccc2OC",
    "3-OMe-fenil": "c2cccc(OC)c2",
    "tiofen-2-il": "c2cccs2",
    "1-Me-pirazol-3-il": "c2ccnn2C",
    "5-Me-tiazol-2-il": "c2nc(C)cs2",
    "4-Br-tiazol-2-il": "c2nc(Br)cs2",
}

q = Chem.MolFromSmarts("c1ncc2ccsc2n1")
q_nh2 = Chem.MolFromSmarts("c[NH2]")
q_ch2n = Chem.MolFromSmarts("[c][CH2][N]")

# CONTROLE: achar um ativo real so'-NH2 e reconstrui-lo
smis = json.load(open("results/band_CHEMBL251_act.json"))
so_nh2 = []
for s in smis:
    m = Chem.MolFromSmiles(s)
    if m and m.HasSubstructMatch(q) and m.HasSubstructMatch(q_nh2) and not m.HasSubstructMatch(q_ch2n):
        so_nh2.append(m)
print(f"ativos reais com nucleo e SO' NH2 (sem CH2-N): {len(so_nh2)}")
for m in so_nh2[:8]:
    print("  ", Chem.MolToSmiles(m))

# reconstruir o primeiro deles
m0 = so_nh2[0]
print("reconstruindo o primeiro:", Chem.MolToSmiles(m0))
# pegar arila e anel: Nc1nc(-c2...)nc2sccc? ... tentar o template
built = "Nc1nc(-c2ccco2)nc2sccc12"
a = Chem.MolFromSmiles(built)
print("template so-NH2 parse:", a is not None, Chem.MolToSmiles(a) if a else None)
# testar se o built e' identico a algum ativo real
real_set = set(Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smis if Chem.MolFromSmiles(s))
print("built esta entre os ativos reais?", Chem.MolToSmiles(a) in real_set if a else None)
print("built casa o nucleo?", a.HasSubstructMatch(q) if a else None)

# gerar a serie so'-NH2 (tiofeno vazio)
real_fps = []
for s in smis:
    m = Chem.MolFromSmiles(s)
    if m:
        real_fps.append(GEN.GetFingerprint(m))

rows = []
for an, ar in AR.items():
    smi = f"Nc1nc(-{ar})nc2sccc12"
    m = Chem.MolFromSmiles(smi)
    if m is None:
        print("  SMILES invalido:", smi); continue
    fp = GEN.GetFingerprint(m)
    sims = DataStructs.BulkTanimotoSimilarity(fp, real_fps)
    rows.append(dict(aryl=an, smi=Chem.MolToSmiles(m),
                     inchikey=Chem.MolToInchiKey(m),
                     formula=rdMolDescriptors.CalcMolFormula(m),
                     mw=round(Descriptors.MolWt(m), 1), clogp=round(Crippen.MolLogP(m), 2),
                     tpsa=round(rdMolDescriptors.CalcTPSA(m), 1),
                     max_tanimoto=round(float(max(sims)), 3)))

mt = np.array([r["max_tanimoto"] for r in rows])
v2 = json.load(open("results/series_v2.json"))
v1 = json.load(open("results/validated_series.json"))
print()
print("=== DISTRIBUICAO ===")
print(f"  {'serie':22s} {'n':>3s} {'p10':>6s} {'p50':>6s} {'p90':>6s} {'max':>6s}")
for nm, v in (("v3 so'-NH2 (tiofeno H)", mt),
              ("v2 4-NH2+6-CH2-N", np.array([r["max_tanimoto"] for r in v2])),
              ("v1 4-morfolino errado", np.array([r["max_tanimoto"] for r in v1]))):
    print(f"  {nm:22s} {len(v):3d} {np.percentile(v,10):6.3f} {np.median(v):6.3f} "
          f"{np.percentile(v,90):6.3f} {v.max():6.3f}")

# top e registro
print()
print("=== top 10 v3 (por maxT) ===")
for r in sorted(rows, key=lambda x: -x["max_tanimoto"])[:10]:
    print(f"  {r['formula']:12s} MW {r['mw']:6.1f} logP {r['clogp']:5.2f} TPSA {r['tpsa']:5.1f} "
          f"maxT {r['max_tanimoto']:.3f}  {r['aryl']:22s} {r['smi']}")

# ChEMBL lookup dos top 12
print()
print("=== novidade por InChIKey (ChEMBL) ===")
for r in sorted(rows, key=lambda x: -x["max_tanimoto"])[:12]:
    q_ = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json?molecule_structures__standard_inchi_key="
          + urllib.parse.quote(r["inchikey"]))
    try:
        d = json.load(urllib.request.urlopen(q_, timeout=40))
        ids = [x["molecule_chembl_id"] for x in d.get("molecules", [])]
        r["chembl"] = ids
        print(f"  {r['aryl']:22s} maxT {r['max_tanimoto']:.3f}  {ids if ids else 'nao registrado'}")
    except Exception as e:
        print(f"  {r['aryl']:22s} maxT {r['max_tanimoto']:.3f}  ERRO {e}")
        r["chembl"] = []
    time.sleep(0.25)

json.dump(rows, open("results/series_v3.json", "w"), indent=1, ensure_ascii=False)
print("\n-> results/series_v3.json")
