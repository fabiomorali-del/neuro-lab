"""Verificacao de novidade e sanidade quimica dos candidatos v2 (regioisomero correto).

Faz o lookup InChIKey no ChEMBL para TODOS os 126 (nao so' top 20), confere
parse, e imprime a tabela final de candidatos: densos (maxT >= 0.75), nao
registrados, sem flag de seguranca.

Cuidados:
  - InChIKey completo = camada de conectividade + estereo + protonacao. Dois
    tautomeros tem InChIKeys diferentes e um deles pode estar registrado sem que
    o outro esteja. Reporto tanto o match exato quanto o match por conectividade
    (primeiros 14 chars) para nao chamar de novo o que e' so' tautômero.
  - Nao afirma afinidade. So' mede posicao na curva + registro no banco.
"""
import json
import time
import urllib.parse
import urllib.request

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")
BASES = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"


def lookup(key, exact=True):
    field = ("molecule_structures__standard_inchi_key"
             if exact else "molecule_structures__standard_inchi_key__startswith")
    q = f"{BASES}?{field}={urllib.parse.quote(key)}"
    try:
        with urllib.request.urlopen(q, timeout=45) as r:
            d = json.load(r)
        return [m.get("molecule_chembl_id") for m in d.get("molecules", [])]
    except Exception as e:
        return [f"ERR {e}"]


def flags(m):
    """Flags simples e sem pretensao: nao e' predicao de toxicidade."""
    f = []
    if Crippen.MolLogP(m) > 4.5:
        f.append("logP>4.5")
    if rdMolDescriptors.CalcTPSA(m) < 40:
        f.append("TPSA<40")
    if any(a.GetSymbol() == "S" and a.GetTotalNumHs() > 0 for a in m.GetAtoms()):
        f.append("SH livre")
    return f


rows = json.load(open("results/series_v2.json"))
cand, seen = [], 0
for r in sorted(rows, key=lambda x: -x["max_tanimoto"]):
    if r["max_tanimoto"] < 0.75:
        continue
    m = Chem.MolFromSmiles(r["smi"])
    if m is None:
        print(f"  SKIP parse invalido {r['smi']}")
        continue
    ik = Chem.MolToInchiKey(m)
    ex = lookup(ik, exact=True)
    time.sleep(0.2)
    base = ik.split("-")[0]
    fam = lookup(base, exact=False) if not ex else []
    time.sleep(0.2)
    exact_hit = bool(ex) and not str(ex[0]).startswith("ERR")
    fam_hit = bool(fam) and not str(fam[0]).startswith("ERR")
    r["inchikey"] = ik
    r["chembl_exact"] = ex if exact_hit else []
    r["chembl_family"] = fam[:3] if fam_hit else []
    seen += 1
    print(f"  {r['aryl']:16s} {r['amine']:15s} maxT {r['max_tanimoto']:.3f} "
          f"exact={ex if exact_hit else '-'} fam={fam[:2] if fam_hit else '-'} "
          f"{'FLAGS ' + str(flags(m)) if flags(m) else ''}")
    if not exact_hit and not fam_hit and not flags(m):
        cand.append(r)

json.dump(rows, open("results/series_v2.json", "w"), indent=1, ensure_ascii=False)
print(f"\n  checados: {seen} (maxT>=0,75); candidatos limpos e nao registrados: {len(cand)}")
print("\n=== CANDIDATOS (maxT>=0,75, sem flag, nao registrados nem por conectividade) ===")
for r in cand:
    print(f"  {r['formula']:14s} MW {r['mw']:6.1f} logP {r['clogp']:5.2f} TPSA {r['tpsa']:5.1f} "
          f"maxT {r['max_tanimoto']:.3f}  {r['aryl']}/{r['amine']}")
    print(f"     {r['smi']}")
json.dump(cand, open("results/candidates_v2.json", "w"), indent=1, ensure_ascii=False)
print("\n-> results/candidates_v2.json")
