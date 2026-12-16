"""Fragment-based enumeration of xanthine hybrids + property gate.

Question this answers: is the "dual-target hybrid" space actually accessible to a
small CNS-active molecule, or is it blocked by physicochemical walls?

No biological activity is predicted. The only output is descriptor space and the
published CNS MPO desirability score (Wager 2010). pKa is NOT computed (no
predictor installed) and is reported as missing rather than guessed.
"""
import itertools
import json

from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors

RDLogger.DisableLog("rdApp.*")

clamp = lambda x: max(0.0, min(1.0, x))  # noqa: E731


def mpo(logp, mw, tpsa, hbd):
    t = {}
    t["ClogP"] = 1.0 if logp <= 3 else (0.0 if logp >= 5 else clamp((5 - logp) / 2))
    t["MW"] = 1.0 if mw <= 360 else (0.0 if mw >= 500 else clamp((500 - mw) / 140))
    if 40 <= tpsa <= 90:
        t["TPSA"] = 1.0
    elif tpsa < 20 or tpsa > 120:
        t["TPSA"] = 0.0
    elif tpsa < 40:
        t["TPSA"] = clamp((tpsa - 20) / 20)
    else:
        t["TPSA"] = clamp((120 - tpsa) / 30)
    t["HBD"] = 1.0 if hbd <= 0.5 else (0.0 if hbd >= 3.5 else clamp((3.5 - hbd) / 3))
    return sum(t.values()), t


# core: 8-aryl xanthine, para position open for attachment
CORES = {
    "cafeina-C8": "Cn1c(=O)c2[nH]c(nc2n(C)c1=O)-c1ccc({X})cc1",
    "teofilina-C8": "Cn1c(=O)c2[nH]c(nc2n(C)c1=O)-c1ccc({X})cc1",
}

# linkers: attachment point -> fragment head
LINKERS = {
    "none":        "{H}",
    "CH2":         "C{H}",
    "OCH2":        "OC{H}",
    "CONH":        "C(=O)N{H}",
    "CH2CH2":      "CC{H}",
}

# fragment heads, chosen for distinct target pharmacophores
HEADS = {
    "piperidina":        "C1CCNCC1",
    "N-benzilpiperazina": "N1CCN(Cc2ccccc2)CC1",
    "morfolina-CH2":     "CN1CCOCC1",
    "AChE-benzilamina":  "NCc1ccccc1",
    "donepezila-frag":   "C(=O)c1ccc2c(c1)CC(=O)N2",
    "GABA-a5-frag":      "c1ccc2nc3ccccc3n2c1",
    "PDE4-amida":        "NC(=O)c1ccc(F)cc1",
    "cetona-BHB":        "C(=O)CC(C)O",
    "tirosina-frag":     "Cc1ccc(O)cc1",
    "cafeina-2a":        "n1cnc2c1n(C)c(=O)n(C)c2=O",
}

rows = []
for core_name, core_smi in CORES.items():
    for lname, linker in LINKERS.items():
        for hname, head in HEADS.items():
            frag = linker.format(H=head)
            smi = core_smi.format(X=frag)
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                rows.append(dict(core=core_name, linker=lname, head=hname,
                                 smi=smi, valid=False))
                continue
            mw = Descriptors.MolWt(mol)
            logp = Crippen.MolLogP(mol)
            tpsa = rdMolDescriptors.CalcTPSA(mol)
            hbd = Lipinski.NumHDonors(mol)
            rot = rdMolDescriptors.CalcNumRotatableBonds(mol)
            score, terms = mpo(logp, mw, tpsa, hbd)
            rule3 = dict(mw=mw <= 400, logp=logp <= 3, hbd=hbd <= 1,
                         tpsa=tpsa <= 80, rot=rot <= 8)
            rows.append(dict(
                core=core_name, linker=lname, head=hname, valid=True,
                smi=Chem.MolToSmiles(mol),
                formula=rdMolDescriptors.CalcMolFormula(mol),
                mw=round(mw, 1), clogp=round(logp, 2), tpsa=round(tpsa, 1),
                hbd=hbd, hba=Lipinski.NumHAcceptors(mol), rot=rot,
                mpo=round(score, 2), mpo_terms={k: round(v, 2) for k, v in terms.items()},
                rule3_pass=sum(rule3.values()), rule3=rule3,
            ))

valid = [r for r in rows if r["valid"]]
n = len(valid)
print(f"biblioteca enumerada: {len(rows)} moleculas, {n} SMILES validos")
print()

print("QUANTO A PAREDE DE PROPRIEDADES MORDE")
print("-" * 74)
for crit, label in ((5, "passa nas 5 regras CNS (MW<=400, logP<=3, HBD<=1, TPSA<=80, rot<=8)"),
                    (4, "passa em 4 de 5"),
                    (3, "passa em >=3 de 5")):
    k = sum(1 for r in valid if r["rule3_pass"] >= crit)
    print(f"  {label:58s} {k:3d}/{n}  ({100*k/n:5.1f}%)")
print()
for r_name, key, limit in (("MW > 400", "mw", lambda r: r["mw"] > 400),
                           ("ClogP > 3", "clogp", lambda r: r["clogp"] > 3),
                           ("TPSA > 80", "tpsa", lambda r: r["tpsa"] > 80),
                           ("HBD > 1", "hbd", lambda r: r["hbd"] > 1),
                           ("rot > 8", "rot", lambda r: r["rot"] > 8)):
    k = sum(1 for r in valid if limit(r))
    print(f"  viola {r_name:12s} em {k:3d}/{n} ({100*k/n:5.1f}%)")

print()
print("TOP 8 por CNS MPO (sem juizo de atividade):")
print("-" * 74)
best = sorted(valid, key=lambda r: -r["mpo"])[:8]
print(f"{'core':12s} {'linker':8s} {'head':20s} {'MW':>6s} {'logP':>6s} {'TPSA':>6s} {'MPO':>5s} {'R3':>4s}")
for r in best:
    print(f"{r['core']:12s} {r['linker']:8s} {r['head']:20s} {r['mw']:6.1f} "
          f"{r['clogp']:6.2f} {r['tpsa']:6.1f} {r['mpo']:5.2f} {r['rule3_pass']}/5")

print()
print("Por head (media de MPO, taxa de aprovacao nas 5 regras):")
byhead = {}
for r in valid:
    byhead.setdefault(r["head"], []).append(r)
for h, rs in sorted(byhead.items(), key=lambda kv: -sum(x["mpo"] for x in kv[1]) / len(kv[1])):
    m = sum(x["mpo"] for x in rs) / len(rs)
    p = sum(1 for x in rs if x["rule3_pass"] == 5) / len(rs)
    print(f"  {h:20s} MPO {m:5.2f}   aprovacao 5/5: {100*p:5.1f}%")

with open("results/library.json", "w") as fh:
    json.dump(rows, fh, indent=2)
print("\n-> results/library.json")
