"""Does low maxTanimoto predict ACTIVITY or INACTIVITY?

Everything measured so far describes where a compound sits (sparse region) without
saying what lives there. "Design margin on sparse targets" is only real if
compounds with low similarity to known actives are still likely to BE active.

Test: for each target, take n actives (Ki<=100 nM) and n inactives (Ki>=10 uM),
class-balanced so the base rate is exactly 0.5. Compute each molecule's max
Tanimoto (Morgan2, 2048) to the ACTIVE set (self excluded for actives), then ask:
what fraction of molecules in each maxT bin is active?

  P(active | bin) ~ 0.5 everywhere  -> maxT carries no information about activity;
                                       sparse region is not an opportunity, and the
                                       whole "design margin" axis is empty.
  P(active | bin) falls in low bins -> sparse region is where INACTIVES live: the
                                       finalists sit in the enriched-inactive zone.
  P(active | bin) RISES in low bins -> genuinely counterintuitive: activity lives
                                       where chemistry is unusual. Would be a finding.

Second axis: the same question using scaffold maxT instead of molecule maxT, since
scaffold_kill.py showed the tail is 88% "a scaffold seen once". If activity tracks
scaffold novelty rather than molecule novelty, that is a usable design signal.

Both axes get a random-split control: if the AUC of a random score is not ~0.5 on
the same data, the sampling is biased and nothing here is interpretable.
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
N_PER_CLASS = 400
BINS = [0.0, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70, 1.01]
BIN_LBL = ["<.20", ".20-.30", ".30-.40", ".40-.50", ".50-.60", ".60-.70", ">=.70"]

TARGETS = [("CHEMBL251", "A2A"), ("CHEMBL209", "A1"), ("CHEMBL273", "D2"),
           ("CHEMBL1867", "D3"), ("CHEMBL233", "Mu"), ("CHEMBL204", "Trombina"),
           ("CHEMBL279", "VEGFR2"), ("CHEMBL203", "EGFR"), ("CHEMBL220", "AChE"),
           ("CHEMBL205", "CA II"), ("CHEMBL1914", "Nav1.7")]


def fps(smiles):
    out, keep = [], []
    for s in smiles:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        out.append(GEN.GetFingerprint(m))
        keep.append(m)
    return out, keep


def maxsim(query_fps, ref_fps, exclude_self=False):
    """Max Tanimoto of each query against all refs. Sparse bulk, then row max."""
    M = np.zeros((len(query_fps), len(ref_fps)), dtype=np.float32)
    for i, q in enumerate(query_fps):
        v = DataStructs.BulkTanimotoSimilarity(q, ref_fps)
        if exclude_self:
            v[i] = -1.0
        M[i] = v
    return M.max(axis=1), M


def scaffold_fps(mols):
    out = []
    for m in mols:
        try:
            sc = MurckoScaffold.GetScaffoldForMol(m)
            out.append(GEN.GetFingerprint(sc) if sc.GetNumAtoms() else None)
        except Exception:
            out.append(None)
    return out


def auc(scores, labels):
    """Rank AUC, ties at 0.5. labels: 1=active."""
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels)
    n1, n0 = labels.sum(), (1 - labels).sum()
    if n1 == 0 or n0 == 0:
        return float("nan")
    order = np.argsort(scores, kind="mergesort")
    ranks = np.empty(len(scores))
    s = scores[order]
    i = 0
    r = np.empty(len(s))
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]:
            j += 1
        r[i:j + 1] = (i + j) / 2.0 + 1
        i = j + 1
    ranks[order] = r
    return (ranks[labels == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def run_target(tid, name, rng):
    act = fetch_band(tid, hi=100, cap=1500, cut_name="act")
    ina = fetch_band(tid, lo=10000, cap=1500, cut_name="ina")
    if len(act) < 60 or len(ina) < 60:
        print(f"  {name:9s} PULADO (ativo {len(act)}, inativo {len(ina)})")
        return None

    n = min(N_PER_CLASS, len(act), len(ina))
    a = list(rng.choice(len(act), n, replace=False))
    b = list(rng.choice(len(ina), n, replace=False))
    act_s = [act[i] for i in a]
    ina_s = [ina[i] for i in b]

    fa, ma = fps(act_s)
    fi, mi = fps(ina_s)
    if len(fa) < n * 0.8 or len(fi) < n * 0.8:
        print(f"  {name:9s} PULADO (SMILES invalidos)")
        return None

    # reference set = all actives kept (fingerprints)
    ref = fa
    ta, _ = maxsim(fa, ref, exclude_self=True)
    ti, _ = maxsim(fi, ref)

    sa = scaffold_fps(ma)
    si = scaffold_fps(mi)

    # Scaffold axis, vectorised: max scaffold-Tanimoto to the ACTIVE scaffolds.
    # Missing scaffolds get -1 (never similar to anything), and are excluded from
    # the scaffold AUC instead of silently scoring as maximally dissimilar.
    def scaf_max(sfps, exclude_self=False):
        idx = [i for i, x in enumerate(sfps) if x is not None]
        refs = [sfps[i] for i in idx]
        out = np.full(len(sfps), -1.0)
        for i in idx:
            v = np.asarray(DataStructs.BulkTanimotoSimilarity(sfps[i], refs),
                           dtype=np.float32)
            if exclude_self:
                v[idx.index(i)] = -1.0
            out[i] = v.max() if v.size else -1.0
        return out

    va = scaf_max(sa, exclude_self=True)
    vi = scaf_max(si)

    scores = np.concatenate([ta, ti])
    labels = np.concatenate([np.ones(len(ta), int), np.zeros(len(ti), int)])
    scaf_scores = np.concatenate([va, vi])

    a_mol = auc(scores, labels)
    ok = scaf_scores > -1
    a_scaf = auc(scaf_scores[ok], labels[ok])
    # random control: same shapes, no information
    rnd = rng.random(len(labels))
    a_rnd = auc(rnd, labels)

    rows = []
    for k in range(len(BINS) - 1):
        lo, hi = BINS[k], BINS[k + 1]
        m = (scores >= lo) & (scores < hi)
        if m.sum() >= 20:
            rows.append({"bin": BIN_LBL[k], "n": int(m.sum()),
                         "p_active": float(labels[m].mean())})
    return {"target": tid, "name": name, "n_per_class": int(n),
            "auc_mol": float(a_mol), "auc_scaf": float(a_scaf), "auc_rand": float(a_rnd),
            "bins": rows,
            "low_bin_p_active": (rows[0]["p_active"] if rows and rows[0]["bin"] == "<.20" else None)}


def main():
    rng = np.random.default_rng(20261216)
    out = []
    print(f"P(ativo | maxT) -- {N_PER_CLASS} ativos vs {N_PER_CLASS} inativos por alvo")
    print("base rate = 0.500 por construcao (n casado)\n")
    for tid, name in TARGETS:
        r = run_target(tid, name, rng)
        if r is None:
            continue
        out.append(r)
        print(f"  {name:9s} n={r['n_per_class']:4d}  AUC_mol={r['auc_mol']:.3f}  "
              f"AUC_scaf={r['auc_scaf']:.3f}  AUC_rand={r['auc_rand']:.3f}")
        for row in r["bins"]:
            print(f"      maxT {row['bin']:>8s}  n={row['n']:4d}  P(ativo)={row['p_active']:.3f}")
        print()

    if not out:
        raise SystemExit("ABORTADO: nenhum alvo utilizavel")

    am = np.array([r["auc_mol"] for r in out])
    as_ = np.array([r["auc_scaf"] for r in out])
    ar = np.array([r["auc_rand"] for r in out])
    print("=== AGREGADO ===")
    print(f"  AUC_mol  mediana {np.median(am):.3f}  min {am.min():.3f}  max {am.max():.3f}")
    print(f"  AUC_scaf mediana {np.median(as_):.3f}  min {as_.min():.3f}  max {as_.max():.3f}")
    print(f"  AUC_rand mediana {np.median(ar):.3f}  (controle: deve ser ~0.5)")
    print(f"  alvos com AUC_mol>0.55: {(am > 0.55).sum()}/{len(am)}")
    print(f"  alvos com AUC_mol<0.45: {(am < 0.45).sum()}/{len(am)}")

    if abs(np.median(ar) - 0.5) > 0.05:
        print("\n  ATENCAO: controle aleatorio fora de 0.45-0.55 -> amostragem enviesada,")
        print("  os AUCs acima nao sao interpretaveis.")

    if np.median(am) > 0.55:
        v = ("maxT INFORMA atividade: compostos parecidos com ativos sao mais "
             "provavelmente ativos -> regiao esparsa e' onde estao os INATIVOS")
    elif np.median(am) < 0.45:
        v = ("INVERTIDO: atividade mora onde a quimica e' incomum -> sinal inesperado, "
             "checar antes de comemorar")
    else:
        v = ("maxT NAO informa atividade -> 'margem de design' por esparsidade e' "
             "vocabulario vazio; a cauda nao prediz nada")
    print(f"\n  VEREDITO: {v}")

    json.dump({"rows": out, "auc_mol_median": float(np.median(am)),
               "auc_scaf_median": float(np.median(as_)),
               "auc_rand_median": float(np.median(ar)), "verdict": v},
              open("results/activity_by_tanimoto.json", "w"), indent=1)
    print("\n-> results/activity_by_tanimoto.json")


if __name__ == "__main__":
    main()
