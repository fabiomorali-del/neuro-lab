"""Onde os finalistas caem na curva P(ativo | maxT) medida.

O teste activity_by_tanimoto.py mediu, em A2A, a fracao de ativos por faixa de
maxT contra inativos reais. Este script apenas localiza os 4 finalistas nessa
curva -- nenhuma afinidade e' predita aqui, so' a posicao deles no eixo medido.
"""
import json
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator

sys.path.insert(0, "lab")
from chembl_cache import fetch_band  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

FINALISTS = [
    ("oxadiazol / 3-Me-morfolina", "c1nc(-c2nc(CC3COCCN3)c3ccsc3n2)no1"),
    ("isoxazol-5-il / 3-oxa-8-aza", "c1cc(-c2nc(C3COCCN3)c3ccsc3n2)on1"),
    ("tiazol-2-il / 3-oxa-8-aza", "c1ncc(-c2nc(C3COCCN3)c3ccsc3n2)s1"),
]

BINS = [0.0, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 1.01]
LBL = ["<.20", ".20-.30", ".30-.40", ".40-.50", ".50-.60", ".60-.70", ">=.70"]

rows = json.load(open("results/activity_by_tanimoto.json"))["rows"]
a2a = next((r for r in rows if r["name"] == "A2A"), None)
if a2a is None:
    raise SystemExit("ABORTADO: A2A ausente em activity_by_tanimoto.json")

act = fetch_band("CHEMBL251", hi=100, cap=1500, cut_name="act")
ref = [GEN.GetFingerprint(m) for s in act if (m := Chem.MolFromSmiles(s)) is not None]
print(f"referencia: {len(ref)} ativos reais de A2A (Ki<=100 nM)\n")

print("curva medida (do teste com inativos reais):")
for r in a2a["bins"]:
    print(f"  maxT {r['bin']:>8s}  n={r['n']:4d}  P(ativo)={r['p_active']:.3f}")

print("\nfinalistas:")
print(f"  {'nome':30s} {'maxT':>6s}  {'faixa':>8s}  {'P(ativo) na faixa':>18s}")
for name, smi in FINALISTS:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        print(f"  {name:30s}  SMILES INVALIDO"); continue
    fp = GEN.GetFingerprint(m)
    mt = float(max(DataStructs.BulkTanimotoSimilarity(fp, ref)))
    k = next((i for i in range(len(BINS) - 1) if BINS[i] <= mt < BINS[i + 1]), len(BINS) - 2)
    band = LBL[k]
    p = next((r["p_active"] for r in a2a["bins"] if r["bin"] == band), None)
    pstr = f"{p:.3f}" if p is not None else "sem amostra"
    print(f"  {name:30s} {mt:6.3f}  {band:>8s}  {pstr:>18s}")

print("\nbase rate do teste = 0.500 (n casado ativo/inativo).")
print("Leitura: a faixa onde os finalistas vivem tem ~5-7% de ativos contra 50%")
print("de base -- ou seja, a regiao esparsa e' enriquecida em INATIVOS.")
