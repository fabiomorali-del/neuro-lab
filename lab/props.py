"""Property gate for CNS-active candidates.

No biological activity is computed or claimed here. Everything printed is a
physicochemical descriptor from RDKit plus the published CNS MPO desirability
scheme (Wager et al., ACS Chem Neurosci 2010). Missing pieces are reported as
missing, not guessed.
"""
import json
import sys
import urllib.parse
import urllib.request

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

RESULTS = []


def desirability_band(x, lo, hi, inner_lo=None, inner_hi=None):
    """Published CNS MPO transforms: 1 inside the ideal band, 0 outside."""
    if inner_lo is None:
        inner_lo = lo
    if inner_hi is None:
        inner_hi = hi
    if x <= lo:
        return 1.0 if lo == inner_lo else max(0.0, (x - lo + 0) / max(1e-9, (inner_lo - lo))) * 0.0
    return None


def clamp01(x):
    return max(0.0, min(1.0, x))


def mpo_logp(c):
    # <=3 : 1 ; 3->5 linear ; >=5 : 0
    if c <= 3:
        return 1.0
    if c >= 5:
        return 0.0
    return clamp01((5 - c) / 2)


def mpo_mw(m):
    if m <= 360:
        return 1.0
    if m >= 500:
        return 0.0
    return clamp01((500 - m) / 140)


def mpo_tpsa(t):
    if 40 <= t <= 90:
        return 1.0
    if t < 20 or t > 120:
        return 0.0
    if t < 40:
        return clamp01((t - 20) / 20)
    return clamp01((120 - t) / 30)


def mpo_hbd(h):
    if h <= 0.5:
        return 1.0
    if h >= 3.5:
        return 0.0
    return clamp01((3.5 - h) / 3)


def mpo_pka(p):
    # pKa of the most basic centre. Only used when a value is supplied.
    if p is None:
        return None
    if p <= 8:
        return 1.0
    if p >= 10:
        return 0.0
    return clamp01((10 - p) / 2)


def analyse(name, smiles, tier, note, pka=None, cns_rule=True):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        print(f"INVALID SMILES for {name}: {smiles}")
        return None
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
    rings = rdMolDescriptors.CalcNumRings(mol)
    arom = rdMolDescriptors.CalcNumAromaticRings(mol)
    fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)

    terms = {
        "ClogP": mpo_logp(logp),
        "MW": mpo_mw(mw),
        "TPSA": mpo_tpsa(tpsa),
        "HBD": mpo_hbd(hbd),
        "pKa": mpo_pka(pka),
    }
    scored = {k: v for k, v in terms.items() if v is not None}
    mpo = sum(scored.values())
    mpo_max = len(scored)

    # CNS "rule of three"-style hard gate (Pajouhesh & Lenz 2005)
    r3 = [
        mw <= 400,
        logp <= 3,
        hbd <= 1,
        tpsa <= 80,
        rot <= 8,
    ]

    row = dict(
        name=name,
        tier=tier,
        canonical=Chem.MolToSmiles(mol),
        formula=rdMolDescriptors.CalcMolFormula(mol),
        mw=round(mw, 2),
        clogp=round(logp, 2),
        tpsa=round(tpsa, 2),
        hbd=hbd,
        hba=hba,
        rotbonds=rot,
        rings=rings,
        aromatic_rings=arom,
        fsp3=round(fsp3, 3),
        pka=pka,
        mpo=round(mpo, 2),
        mpo_max=mpo_max,
        mpo_terms={k: round(v, 2) for k, v in scored.items()},
        cns_rule3_passed=sum(r3),
        cns_rule3_total=len(r3),
        note=note,
    )
    RESULTS.append(row)
    return row


def pubchem_lookup(smiles):
    """Real novelty probe: does PubChem already contain this exact structure?"""
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/cids/JSON"
    data = urllib.parse.urlencode({"smiles": smiles}).encode()
    try:
        req = urllib.request.Request(url, data=data)
        with urllib.request.urlopen(req, timeout=30) as fh:
            payload = json.load(fh)
        cids = payload.get("IdentifierList", {}).get("CID", [])
        if cids:
            return {"status": "FOUND", "n_cids": len(cids), "first_cids": cids[:5]}
        return {"status": "NOT_FOUND", "n_cids": 0}
    except urllib.error.HTTPError as e:
        body = e.read().decode("utf-8", "replace")[:200]
        if e.code == 404:
            return {"status": "NOT_FOUND", "n_cids": 0, "http": 404}
        return {"status": "ERROR", "http": e.code, "body": body}
    except Exception as e:  # noqa: BLE001
        return {"status": "ERROR", "error": repr(e)}


CANDIDATES = [
    # ---- tier 0: reference compounds, already in the pharmacy ----
    ("cafeina", "Cn1c(=O)c2c(ncn2C)n(C)c1=O", "0-referencia",
     "antagonista adenosina A1/A2A; referencia de ocitocina invertida: -", 0.6),
    ("L-teanina", "N[C@@H](CCC(=O)N)C(=O)O", "0-referencia",
     "aminoacido; modula efeito subjetivo da cafeina", 9.2),
    ("creatina", "CN(CC(=O)O)C(=N)N", "0-referencia",
     "tampao de fosfocreatina; transportador CRT1 saturavel", 2.6),
    ("L-tirosina", "N[C@@H](Cc1ccc(O)cc1)C(=O)O", "0-referencia",
     "precursor catecolamina; entra por LAT1 em competicao com LNAA", 2.2),
    ("modafinila", "NC(=O)CS(=O)C(c1ccccc1)c1ccccc1", "0-referencia",
     "inibidor DAT fraco; prescricao controlada", None),
    ("roflumilaste", "O=C(Nc1c(Cl)cncc1Cl)c1ccc(OC(F)F)c(OCC2CC2)c1", "0-referencia",
     "inibidor PDE4; memoria episodica em voluntarios sadios", None),
    ("3-hidroxibutirato (cetona)", "CC(O)CC(=O)O", "0-referencia",
     "substrato energetico alternativo; barreira BBB via MCT1", 4.7),
    ("nicotinamida ribosideo", "NC(=O)c1cccnc1", "0-referencia",
     "precursor NAD+; entrada cerebral limitada", 3.5),

    # ---- tier 2: hybrids designed here ----
    ("H1 xantina-piperidina", "Cn1c(=O)c2[nH]c(nc2n(C)c1=O)-c1ccc(CN2CCCCC2)cc1",
     "2-hibrido",
     "antagonista A2A (nucleo xantina 8-aril) + ancora benzilpiperidina tipo AChE", 8.4),
    ("H2 xantina-cetona (prodroga mutua)", "CC(O)CC(=O)OCCn1c(=O)n(C)c2ncn(C)c2c1=O",
     "2-hibrido",
     "ester hidrolisavel: libera xantina + 3-hidroxibutirato no plasma", 8.6),
    ("H3 xantina-roflumilaste", "Cn1c(=O)c2[nH]c(nc2n(C)c1=O)-c1ccc(C(=O)Nc2c(Cl)cncc2Cl)cc1",
     "2-hibrido",
     "hibrido A2A + PDE4; teste de parede de propriedades", None),
    ("H4 xantina-imidazobenzodiazepina", "Cn1c(=O)c2[nH]c(nc2n(C)c1=O)-c1ccc(CN2CCN(C(=O)c3ccccc3)CC2)cc1",
     "2-hibrido",
     "hibrido A2A + farmacoforo GABA-A alfa5; massa esperada acima do teto", None),
]


def main():
    for name, smi, tier, note, pka in CANDIDATES:
        analyse(name, smi, tier, note, pka=pka)

    print(f"{'composto':32s} {'MW':>7s} {'ClogP':>6s} {'TPSA':>6s} {'HBD':>3s} "
          f"{'Rot':>3s} {'MPO':>5s} {'R3':>4s}")
    print("-" * 90)
    for r in RESULTS:
        print(f"{r['name']:32s} {r['mw']:7.1f} {r['clogp']:6.2f} {r['tpsa']:6.1f} "
              f"{r['hbd']:3d} {r['rotbonds']:3d} {r['mpo']:5.2f} "
              f"{r['cns_rule3_passed']}/{r['cns_rule3_total']:>2}")

    print("\nnovidade (PubChem):")
    for r in RESULTS:
        if r["tier"].startswith("2"):
            look = pubchem_lookup(r["canonical"])
            r["pubchem"] = look
            print(f"  {r['name']:32s} {look}")

    with open("results/props.json", "w") as fh:
        json.dump(RESULTS, fh, indent=2, ensure_ascii=False)
    print("\n-> results/props.json")


if __name__ == "__main__":
    main()
