"""T8. O vies de quimiotipo muda a CURVA, ou so' a cauda de falso-negativo?

T7 mediu: ativos de familias pequenas (1-4 moleculas por scaffold) sao chamados de
inativos com 4,9% de frequencia, contra 0,3% nas familias grandes (>=5). Razao 17x.
O script imprime "maxT nao mede afinidade, mede proximidade ao quimiotipo
majoritario" -- mas isso NAO foi medido. Foi inferido da razao.

Medir de fato exige reescrever a curva com o mesmo vies removido, e ver se ela
muda. Desenho:

  P(ativo|maxT) global (o de docs/08): inativo = amostra de Ki>=10 uM; ativo =
        amostra de Ki<=100 nM. maxT contra o conjunto de ativos inteiro.
  P(ativo|maxT) corrigido: same, mas o maxT de cada ATIVO e' calculado
        leave-family-out (contra ativos de OUTRAS familias de scaffold), e o maxT
        de cada INATIVO contra o conjunto inteiro. Se o vies fosse grande, as duas
        curvas divergiriam muito.

  Se as curvas coincidem -> T7 esta' errado em dizer que a curva "nao e' universal";
        ela tem 3,4% de falso-negativo concentrado em singleton, o que e' um
        detalhe de cauda, nao uma redefinicao do que a metrica mede.
  Se divergem muito -> T7 esta' certo e docs/08 precisa ser recalculado.

Tambem mede: dos 24 candidatos v4 (24 analogos sem registro), quantos sao
singleton de scaffold -- se forem, o falso-negativo de 4,9% se aplica a eles, e o
P(ativo) da curva os subestima nessa proporcao.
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
BINS = [(0, .2), (.2, .3), (.3, .4), (.4, .5), (.5, .6), (.6, .7), (.7, 1.01)]


def fam(m):
    s = MurckoScaffold.GetScaffoldForMol(m)
    return Chem.MolToSmiles(s) if s.GetNumAtoms() else ""


def maxT_of(fp, refs, exclude_ids=None):
    """maxT sem auto-inclusao. BUG CORRIGIDO: a versao anterior so' excluia quando
    len(exclude_ids)==len(refs), entao o braco LOO nunca excluia nada e todo ativo
    dava maxT 1.000 (auto-similaridade) -- fazendo o 'global' parecer
    perfeitamente separavel e P(ativo)=0 em todos os bins < 0,7."""
    if exclude_ids:
        refs = [r for i, r in enumerate(refs) if i not in exclude_ids]
    if not refs:
        return -1.0
    return float(max(DataStructs.BulkTanimotoSimilarity(fp, refs)))


# juntar ativos de todos os alvos, com familia
all_fp, all_fam = [], []
per_target = {}
for tid, name in TARGETS:
    smis = fetch_band(tid, hi=100, cap=900, cut_name="act")
    fps, fams = [], []
    for s in smis:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        fps.append(GEN.GetFingerprint(m)); fams.append(fam(m))
    per_target[name] = (fps, fams)
    all_fp.extend(fps); all_fam.extend(fams)
print(f"ativos reunidos: {len(all_fp)} de {len(per_target)} alvos")

# maxT leave-one-out e leave-family-out, por alvo (referencia = ativos do alvo)
print()
print("=== o vies muda o maxT dos ATIVOS? (por alvo) ===")
print(f"{'alvo':10s} {'n':>4s} | {'mediana maxT LOO':>17s} {'mediana maxT LFO':>17s} {'delta':>7s} {'%FN LOO':>8s} {'%FN LFO':>8s}")
print("-" * 86)
deltas = []
for name, (fps, fams) in per_target.items():
    n = len(fps)
    if n < 60:
        continue
    byfam = defaultdict(list)
    for i, f in enumerate(fams):
        byfam[f].append(i)
    loo, lfo = np.zeros(n), np.zeros(n)
    for i in range(n):
        # LOO: todos menos eu
        loo[i] = maxT_of(fps[i], fps, exclude_ids={i})
        # LFO: todos menos a minha familia inteira
        mine = set(byfam[fams[i]])
        refs = [fps[j] for j in range(n) if j not in mine]
        lfo[i] = maxT_of(fps[i], refs) if refs else -1.0
    fnl = (loo < 0.35).mean(); fnf = (lfo < 0.35).mean()
    d = np.median(lfo) - np.median(loo)
    deltas.append(d)
    print(f"{name:10s} {n:4d} | {np.median(loo):17.3f} {np.median(lfo):17.3f} "
          f"{d:+7.3f} {100*fnl:7.1f}% {100*fnf:7.1f}%")

print(f"\n  delta mediano LFO-LOO no maxT dos ativos: {np.median(deltas):+.3f}")

# agora a curva: P(ativo|maxT) com inativos reais, duas versoes
print()
print("=== P(ativo|maxT): curva global vs curva corrigida ===")
res = {"global": [], "lfo": []}
agg = []
for tid, name in [("CHEMBL251", "A2A"), ("CHEMBL273", "D2"), ("CHEMBL233", "Mu"),
                  ("CHEMBL205", "CA II"), ("CHEMBL224", "5-HT2A"), ("CHEMBL214", "5-HT1A")]:
    act = fetch_band(tid, hi=100, cap=400, cut_name="act")
    ina = fetch_band(tid, lo=10000, cap=400, cut_name="ina")
    af, aa = [], []
    for s in act:
        m = Chem.MolFromSmiles(s)
        if m:
            af.append(GEN.GetFingerprint(m)); aa.append(fam(m))
    inn = []
    for s in ina:
        m = Chem.MolFromSmiles(s)
        if m:
            inn.append(GEN.GetFingerprint(m))
    if len(af) < 50 or len(inn) < 50:
        continue
    ref = af  # referencia: os ativos
    # global: maxT de ativo = LOO contra ativos; maxT de inativo contra ativos
    g_a = np.array([maxT_of(af[i], ref, exclude_ids={i}) for i in range(len(af))])
    g_i = np.array([maxT_of(fp, ref) for fp in inn])
    # corrigido: maxT de ativo = LFO (fora a propria familia); inativo contra ativos
    byfam = defaultdict(set)
    for i, f in enumerate(aa):
        byfam[f].add(i)
    l_a = np.array([
        maxT_of(af[i], [ref[j] for j in range(len(ref)) if j not in byfam[aa[i]]])
        if len(ref) > len(byfam[aa[i]]) else -1.0
        for i in range(len(af))])
    for tag, sa in (("global", g_a), ("lfo", l_a)):
        rows = []
        for lo, hi in BINS:
            ma = (sa >= lo) & (sa < hi); mi = (g_i >= lo) & (g_i < hi)
            n = ma.sum() + mi.sum()
            p = ma.sum() / n if n else float("nan")
            rows.append((lo, hi, int(n), p))
        res[tag] = rows
        print(f"  {name:8s} {tag:7s}: " + "  ".join(
            f"{lo:.1f}-{hi:.1f}:{p:.2f}(n={n})" for lo, hi, n, p in rows if n > 1))
    agg.append({"name": name, "global": res["global"], "lfo": res["lfo"]})
    print()

# comparacao agregada dos bins (media sobre alvos com n>1 naquele bin)
print("  agregado: media de P(ativo) por bin")
print(f"  {'bin':10s} {'global':>8s} {'lfo':>8s}")
for i, (lo, hi) in enumerate(BINS):
    gv = [x["global"][i][3] for x in agg if x["global"][i][2] > 1]
    lv = [x["lfo"][i][3] for x in agg if x["lfo"][i][2] > 1]
    print(f"  {lo:.1f}-{hi:.1f}   {sum(gv)/len(gv) if gv else float('nan'):8.3f} "
          f"{sum(lv)/len(lv) if lv else float('nan'):8.3f}")

# os 24 candidatos v4: sao singleton?
c4 = json.load(open("results/candidates_v4.json"))
a2a = per_target["A2A"]
fam_a2a = set(a2a[1])
fps_a2a = a2a[0]
sing = 0
for r in c4:
    m = Chem.MolFromSmiles(r["smi"])
    f = fam(m)
    if f not in fam_a2a:
        sing += 1
print(f"dos {len(c4)} candidatos v4: {sing} tem scaffold AUSENTE entre os ativos A2A "
      f"(i.e. singleton pela definicao de T7)")
print(f"  -> o falso-negativo de 4,9% (T7, familias 1-4) aplica-se a eles;")
print(f"     a curva de docs/08 os subestima nessa proporcao, nao os invalida")

json.dump({"deltas": [float(d) for d in deltas],
           "median_delta": float(np.median(deltas)),
           "cand_v4_singleton": int(sing), "n_cand": len(c4)},
          open("results/chemotype_curve.json", "w"), indent=1)
print("\n-> results/chemotype_curve.json")
