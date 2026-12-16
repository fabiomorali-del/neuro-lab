"""Test of test: does the calibrated gate accept REAL A2A antagonists?

This is the falsification step. If a property gate rejects the actual active
chemistry of the target, the gate is wrong and the library it approved is
worthless. Fetching real measured Ki data from ChEMBL, not from memory.
"""
import json
import time
import urllib.parse
import urllib.request

BASE = "https://www.ebi.ac.uk/chembl/api/data"
TARGET = "CHEMBL251"  # Adenosine receptor A2a, Homo sapiens


def get(url):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as fh:
                return json.load(fh)
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 * (attempt + 1))


def fetch_activities(limit=4000):
    out, offset = [], 0
    while offset < limit:
        q = urllib.parse.urlencode({
            "target_chembl_id": TARGET, "standard_type": "Ki",
            "limit": 1000, "offset": offset, "format": "json"})
        d = get(f"{BASE}/activity.json?{q}")
        page = d.get("activities", [])
        out.extend(page)
        if not d["page_meta"]["next"] or not page:
            break
        offset += len(page)
    return out


def fetch_molecules(ids):
    mols = {}
    ids = list(ids)
    for i in range(0, len(ids), 50):
        chunk = ids[i:i + 50]
        q = urllib.parse.urlencode({
            "molecule_chembl_id__in": ",".join(chunk),
            "limit": 1000, "format": "json"})
        d = get(f"{BASE}/molecule.json?{q}")
        for m in d.get("molecules", []):
            smi = (m.get("molecule_structures") or {}).get("canonical_smiles")
            mols[m["molecule_chembl_id"]] = {
                "smiles": smi, "mw": m.get("molecule_properties", {}).get("full_mwt")
                if m.get("molecule_properties") else None,
                "pref_name": m.get("pref_name")}
    return mols


def main():
    acts = fetch_activities()
    print(f"atividades Ki baixadas do ChEMBL ({TARGET}): {len(acts)}")

    best = {}
    for a in acts:
        try:
            ki = float(a["standard_value"])
        except (TypeError, ValueError):
            continue
        if a.get("standard_units") != "nM":
            continue
        cid = a.get("molecule_chembl_id")
        if not cid:
            continue
        if cid not in best or ki < best[cid]:
            best[cid] = ki
    print(f"moléculas distintas com Ki em nM: {len(best)}")

    potentes = {k: v for k, v in best.items() if v <= 100}
    print(f"com Ki <= 100 nM (antagonistas reais e potentes): {len(potentes)}")

    mols = fetch_molecules(potentes.keys())
    print(f"estruturas recuperadas: {sum(1 for m in mols.values() if m['smiles'])}")

    payload = [{"chembl_id": k, "ki_nM": potentes.get(k), **mols.get(k, {})}
               for k in potentes]
    with open("results/chembl_a2a.json", "w") as fh:
        json.dump(payload, fh, indent=2)
    print("-> results/chembl_a2a.json")


if __name__ == "__main__":
    main()
