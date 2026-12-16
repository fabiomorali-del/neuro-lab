"""Novidade dos candidatos v4: InChIKey exato em ChEMBL e PubChem.

Filtro declarado antes de consultar: maxT >= 0,75, nao e' ativo real (maxT<0,999),
logP <= 4,5. Consulta os DOIS bancos porque ausencia em um so' nao significa
ausencia: 1 dos 25 v4 so' aparece no PubChem.

Saida: results/candidates_v4.json (so' os sem registro nos dois bancos).
"""
import json
import time
import urllib.parse
import urllib.request

CHEMBL = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json?"
          "molecule_structures__standard_inchi_key=")
PUBCHEM = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/"
           "{ik}/cids/JSON")


def chembl(ik):
    try:
        d = json.load(urllib.request.urlopen(CHEMBL + urllib.parse.quote(ik), timeout=30))
        return [x["molecule_chembl_id"] for x in d.get("molecules", [])]
    except Exception:
        return []


def pubchem(ik):
    try:
        d = json.load(urllib.request.urlopen(PUBCHEM.format(ik=ik), timeout=25))
        return d["IdentifierList"]["CID"]
    except Exception:
        return None


rows = json.load(open("results/series_v4.json"))
cand = [r for r in rows
        if r["max_tanimoto"] >= 0.75 and not r["is_real"] and r["clogp"] <= 4.5]
print(f"candidatos (maxT>=0,75, nao-real, logP<=4,5): {len(cand)}")

nohit = []
for r in cand:
    ck = chembl(r["inchikey"])
    time.sleep(0.2)
    pc = pubchem(r["inchikey"])
    time.sleep(0.2)
    r["chembl"] = ck
    r["pubchem"] = pc
    if not ck and not pc:
        nohit.append(r)
    print(f"  maxT {r['max_tanimoto']:.3f} {r['formula']:13s} "
          f"{r['c2']:14s}/{r['benz']:14s} logP {r['clogp']:.2f}  "
          f"ChEMBL {ck or '-'}  PubChem {pc or '-'}")

print(f"\n  sem registro em NENHUM dos dois bancos: {len(nohit)} de {len(cand)}")
json.dump(nohit, open("results/candidates_v4.json", "w"), indent=1, ensure_ascii=False)
print("-> results/candidates_v4.json")
