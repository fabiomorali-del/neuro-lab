"""T7. O vies que explica tudo: maxT pune quimiotipos minoritarios?

Fato novo: o nucleo tieno[3,2-d]pirimidina-4-amino tem 39 ativos em A2A (de 1500),
10 em D2, 0 em A1/CA II/5-HT2A/Trombina. E' um quimiotipo real e especifico de
alvo -- e a serie de 78 construida nele pontua maxT 0,22-0,53, faixa onde a curva
global diz P(ativo)~0,07.

Se a curva global estivesse certa, esses 78 seriam quase todos inativos. Mas eles
sao construidos sobre um nucleo que TEM 39 ativos reais. Duas leituras possiveis:

  H1 (curva universal): maxT mede afinidade, o quimiotipo tem 39 ativos mas os
      substituintes especificos da serie sao ruins -> 0,07 esta' certo.
  H2 (vies de quimiotipo): maxT mede proximidade ao quimiotipo MAJORITARIO.
      Ativos de quimiotipos minoritarios pontuam baixo por nao terem vizinhos,
      nao por serem inativos. A curva global entao subestima quimiotipos raros,
      e a serie--que esta' num deles--e' penalizada por construcao.

Teste decisivo: usar os proprios ATIVOS como gabarito (todos sao ativos, por
construcao). Medir a taxa de falso-negativo da curva global (maxT<0,35 -> "inativo")
como funcao do TAMANHO DA FAMILIA de scaffold. Se H2 for verdadeira, familias
pequenas tem muito mais falso-negativo que familias grandes -- e a curva nao e'
universal, e' um classificador de frequencia.

Tambem: maxT leave-family-out (contra ativos de OUTRAS familias) vs leave-one-out.
Se o LFO despenca para familias pequenas, o sinal de maxT dentro da familia e'
maior que o vies -- e da' para corrigir.
"""
import json
import sys
from collections import defaultdict

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0, "lab")
from chembl_cache import fetch_band  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
TARGETS = [("CHEMBL251", "A2A"), ("CHEMBL209", "A1"), ("CHEMBL273", "D2"),
           ("CHEMBL1867", "D3"), ("CHEMBL233", "Mu"), ("CHEMBL204", "Trombina"),
           ("CHEMBL279", "VEGFR2"), ("CHEMBL203", "EGFR"), ("CHEMBL220", "AChE"),
           ("CHEMBL205", "CA II"), ("CHEMBL1914", "Nav1.7"), ("CHEMBL224", "5-HT2A"),
           ("CHEMBL214", "5-HT1A"), ("CHEMBL231", "H1"), ("CHEMBL210", "Beta-2"),
           ("CHEMBL216", "M1")]
THRESH = 0.35  # abaixo disso a curva global chama de inativo


def familia(m):
    s = MurckoScaffold.GetScaffoldForMol(m)
    return Chem.MolToSmiles(s) if s.GetNumAtoms() else ""


rows = []
print(f"limiar de falso-negativo: maxT(LOO) < {THRESH}\n")
print(f"{'alvo':10s} {'n':>5s} | {'familias':>8s} | {'singleton':>10s} | "
      f"{'FN global':>9s} | FN em fam grande(>=5) vs pequena(1-4)")
print("-" * 96)
for tid, name in TARGETS:
    smis = fetch_band(tid, hi=100, cap=1500, cut_name="act")
    mols, fps, fams = [], [], []
    for s in smis:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        mols.append(m); fps.append(GEN.GetFingerprint(m)); fams.append(familia(m))
    n = len(fps)
    if n < 60:
        continue
    # maxT leave-one-out
    mt = np.zeros(n)
    for k in range(n):
        v = DataStructs.BulkTanimotoSimilarity(fps[k], fps)
        v[k] = -1.0
        mt[k] = max(v)
    fn = mt < THRESH
    byfam = defaultdict(list)
    for k, f in enumerate(fams):
        byfam[f].append(k)
    sizes = {f: len(v) for f, v in byfam.items()}
    n_sing = sum(1 for f, v in byfam.items() if len(v) == 1)
    # FN por tamanho de familia
    big = [k for f, v in byfam.items() if len(v) >= 5 for k in v]
    small = [k for f, v in byfam.items() if 1 <= len(v) <= 4 for k in v]
    fn_big = fn[big].mean() if big else float("nan")
    fn_small = fn[small].mean() if small else float("nan")
    print(f"{name:10s} {n:5d} | {len(byfam):8d} | {n_sing:6d} ({100*n_sing/n:4.0f}%) | "
          f"{100*fn.mean():7.1f}% | {100*fn_big:5.1f}% vs {100*fn_small:5.1f}%")
    rows.append({"name": name, "n": n, "n_fam": len(byfam),
                 "frac_singleton": n_sing / n, "fn_rate": float(fn.mean()),
                 "fn_big": float(fn_big), "fn_small": float(fn_small),
                 "sizes": sorted(sizes.values(), reverse=True)})

print()
if rows:
    # correlacao tamanho da familia x maxT medio (o vies central)
    xs, ys, ws = [], [], []
    for r in rows:
        s = np.array(r["sizes"], float)
        xs.append(s); ys.append(np.full(len(s), r["fn_rate"]))
    tot_big = np.nanmean([r["fn_big"] for r in rows])
    tot_small = np.nanmean([r["fn_small"] for r in rows])
    print(f"  FN medio em familias GRANDES (>=5): {100*tot_big:.1f}%")
    print(f"  FN medio em familias PEQUENAS (1-4): {100*tot_small:.1f}%")
    print(f"  razao pequena/grande: {tot_small/max(tot_big,1e-9):.1f}x")
    fn_all = np.mean([r["fn_rate"] for r in rows])
    print(f"  FN global (todos os ativos, todos os alvos): {100*fn_all:.1f}%")
    print()
    print("  Por alvo, fracao de ativos REAIS que a curva chama de inativos:")
    for r in sorted(rows, key=lambda z: -z["fn_rate"]):
        print(f"    {r['name']:10s} {100*r['fn_rate']:5.1f}%  "
              f"(fam grandes {100*r['fn_big']:5.1f}% | pequenas {100*r['fn_small']:5.1f}%)")
    if tot_small > 2 * tot_big:
        v = ("VIES DE QUIMIOTIPO CONFIRMADO: ativos de familias pequenas sao chamados de "
             "inativos muito mais que ativos de familias grandes. maxT nao mede afinidade, "
             "mede proximidade ao quimiotipo majoritario. A curva global NAO e' universal: "
             "e' um classificador de frequencia. Corrigir: calibrar leave-family-out.")
    elif tot_small > 1.3 * tot_big:
        v = "VIES PARCIAL: familias pequenas erram mais, mas a diferenca e' moderada."
    else:
        v = ("SEM VIES: falso-negativo nao depende do tamanho da familia. A curva global "
             "e' valida e os 78 sao mesmo improvaveis.")
    print(f"  VEREDITO T7: {v}")
    json.dump({"rows": rows, "fn_all": float(fn_all), "fn_big": float(tot_big),
               "fn_small": float(tot_small), "verdict": v},
              open("results/chemotype_bias.json", "w"), indent=1)
    print("\n-> results/chemotype_bias.json")
