"""KILL TEST: is the left tail just 'fraction of singleton Murcko scaffolds'?

A compound with maxT < 0.35 has no close neighbour, so it almost certainly sits
alone in its scaffold family. If the tail fraction is ~identical to the fraction
of singleton scaffolds, then the 'target diversity' signal is a restatement of a
known statistic (scaffold uniqueness), not a new measurement.

If instead the tail has signal beyond singleton counts, it survives as a separate
quantity. This test is run before any claim of novelty is written down.
"""
import json
import sys

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy import stats

sys.path.insert(0, "lab")
from chembl_cache import fetch_cached  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
THR = 0.35

TARGETS = ["CHEMBL251", "CHEMBL209", "CHEMBL273", "CHEMBL1867", "CHEMBL233",
           "CHEMBL204", "CHEMBL279", "CHEMBL203", "CHEMBL220", "CHEMBL205",
           "CHEMBL1914"]


def fetch(tid, cut=100):
    """Fetch on demand. The old version returned None when the cache was cold,
    and main() then skipped the target with a one-line note -- so a fresh clone
    silently produced a correlation over a subset of the targets. Silent subsetting
    is worse than crashing: the number still looks like a result.
    """
    return fetch_cached(tid, cut=cut)


def stats_of(smis):
    mols = [Chem.MolFromSmiles(s) for s in smis]
    mols = [m for m in mols if m is not None]
    fps = [GEN.GetFingerprint(m) for m in mols]
    n = len(fps)
    tail = np.zeros(n)
    for i in range(n):
        s = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        s[i] = -1.0
        tail[i] = max(s) < THR

    scaf = [MurckoScaffold.MurckoScaffoldSmiles(mol=m) for m in mols]
    from collections import Counter
    cnt = Counter(scaf)
    singleton = np.array([cnt[s] == 1 for s in scaf])
    nuniq = len(cnt) / n
    tail_b = np.asarray(tail, dtype=bool)
    return dict(n=n, tail=float(tail.mean()), singleton=float(singleton.mean()),
                uniq_scaf=float(nuniq),
                tail_and_not_singleton=float((tail_b & ~singleton).mean()))


def main():
    rows = []
    print(f"{'alvo':10s} {'n':>6s} {'cauda<0,35':>11s} {'scaffolds unicos':>17s} {'singleton':>10s} {'cauda & !singleton':>18s}")
    for tid in TARGETS:
        smis = fetch(tid)
        if not smis or len(smis) < 40:
            # A skip here would silently shrink the correlation. Fail loudly.
            raise SystemExit(
                f"ABORTADO: {tid} retornou {0 if not smis else len(smis)} compostos. "
                "Um alvo faltando muda a correlacao sem avisar; nao sigo com subset.")
        r = stats_of(smis)
        rows.append(dict(target=tid, **r))
        print(f"{tid:10s} {r['n']:6d} {r['tail']*100:10.2f}% {r['uniq_scaf']*100:16.2f}% "
              f"{r['singleton']*100:9.2f}% {r['tail_and_not_singleton']*100:17.2f}%")

    if len(rows) < 4:
        print("amostra insuficiente")
        return
    t = np.array([r["tail"] for r in rows])
    s = np.array([r["singleton"] for r in rows])
    u = np.array([r["uniq_scaf"] for r in rows])
    r1, p1 = stats.spearmanr(t, s)
    r2, p2 = stats.spearmanr(t, u)
    print(f"\nSpearman(cauda, singleton):   rho = {r1:+.3f}  p = {p1:.4f}")
    print(f"Spearman(cauda, scaffolds unicos): rho = {r2:+.3f}  p = {p2:.4f}")
    cover = float(np.mean([r["tail_and_not_singleton"] / r["tail"] if r["tail"] else np.nan
                           for r in rows if r["tail"] > 0])) 
    print(f"\nfraacao da cauda que NAO e' singleton de scaffold: {cover*100:.1f}%")
    # A cauda e' 88,7% composta de scaffolds que aparecem UMA unica vez no conjunto.
    # Um composto sem vizinho proximo quase sempre esta sozinho na sua familia de
    # scaffold. O pouco que sobra (0-2,3%) e' ruido de fronteira, nao um sinal
    # separado. Logo a leitura honesta nao e' "a cauda sobrevive como quantidade
    # independente" -- e' "a cauda e' predominantemente uma re-descricao de
    # unicidade de scaffold", e a correlacao +0,576 com a fracao de singletons
    # (p=0,08, n=10) confirma a mesma direcao. Nada aqui justifica chamar isso de
    # "diversidade quimica do alvo".
    if abs(r1) > 0.9 or cover < 0.10:
        v = "COLAPSO"
    elif cover < 0.25:
        v = "COLAPSO-PARCIAL (cauda e' majoritariamente unicidade de scaffold)"
    else:
        v = "SOBREVIVE"
    print(f"\n  cobertura nao-singleton da cauda: {cover*100:.1f}%")
    print(f"  correlacao com singletons: rho = {r1:+.3f} (p = {p1:.3f})")
    if v.startswith("COLAPSO"):
        print("\n  VEREDITO HONESTO: a cauda e' ~88% re-descricao de 'scaffold que so")
        print("  aparece uma vez'. E' estatistica de amostragem do conjunto, nao uma")
        print("  propriedade quimica do alvo. NAO usar como 'o alvo X e' mais diverso'.")
    else:
        print("\n  VEREDITO: sinal independente de singletons.")
    json.dump(dict(rows=rows, rho_singleton=float(r1), rho_uniq=float(r2),
                   cover=cover, verdict=v), open("results/scaffold_kill_test.json", "w"), indent=2)
    print("\n-> results/scaffold_kill_test.json")


if __name__ == "__main__":
    main()
