"""Is a low Tanimoto to the known actives a signal of NOVELTY or of being OFF-MANIFOLD?

The 40 finalists from lab/design.py sit at maxTanimoto 0.175-0.193 to the 1218
real A2A actives. That number is only interpretable against a null: what does a
REAL, potent A2A active score against the rest of the same set?

If a real active typically sits at maxT ~0.5, then 0.18 is not 'new' -- it is
outside the region where the data says anything, and the honest label is
'off-manifold'. This script measures that baseline and also applies the
scaffold-split classifier out-of-domain to the finalists.
"""
import json

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def fp(smi):
    m = Chem.MolFromSmiles(smi)
    return GEN.GetFingerprint(m) if m else None


def main():
    rows = [r for r in json.load(open("results/chembl_a2a.json")) if r.get("smiles")]
    fps = [fp(r["smiles"]) for r in rows]
    keep = [i for i, f in enumerate(fps) if f is not None]
    rows = [rows[i] for i in keep]
    fps = [fps[i] for i in keep]
    n = len(rows)
    print(f"conjunto de referencia: {n} ativos A2A reais (Ki <= 100 nM)")

    # leave-one-out max Tanimoto for every real active
    loo = np.zeros(n)
    for i in range(n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps)
        sims[i] = -1.0
        loo[i] = max(sims)

    pot = np.array([r["ki_nM"] for r in rows])
    print(f"\nDISTRIBUICAO do maxTanimoto (leave-one-out) de ATIVOS REAIS:")
    for q in (10, 25, 50, 75, 90):
        print(f"  p{q:<3d} = {np.percentile(loo, q):.3f}")
    print(f"  media = {loo.mean():.3f}   min = {loo.min():.3f}   max = {loo.max():.3f}")

    # split by potency: the most potent are the more drug-like; check whether potent
    # actives live in dense regions or sparse ones
    strong = pot <= 10
    print(f"\n  ativos Ki<=10 nM (n={strong.sum()}): maxT mediano {np.median(loo[strong]):.3f}")
    print(f"  ativos Ki>10 nM  (n={(~strong).sum()}): maxT mediano {np.median(loo[~strong]):.3f}")
    from scipy import stats
    rho, p = stats.spearmanr(loo, -np.log10(pot))
    print(f"  Spearman(maxT, -log10 Ki) rho={rho:+.3f} p={p:.2e}")

    # how many real actives live as SParse as our finalists?
    fin = json.load(open("results/validated_series.json"))
    gate = [r for r in fin if r["gate"] and not r["flags"]]
    ft = np.array([r["max_tanimoto"] for r in gate])
    print(f"\nFINALISTAS (n={len(gate)}): maxT mediano {np.median(ft):.3f} "
          f"faixa {ft.min():.3f}-{ft.max():.3f}")
    for thr in (0.2, 0.25, 0.3, 0.35, 0.4):
        frac_real = (loo < thr).mean()
        frac_fin = (ft < thr).mean()
        print(f"  maxT < {thr:.2f}: ativos reais {frac_real*100:5.1f}%   finalistas {frac_fin*100:5.1f}%")

    # out-of-domain view: train on real, score finalists, and also score the
    # distribution of real actives to see where the finalists land
    def to_bits(f, nbits=2048):
        """ExplicitBitVect -> uint8 vector. RDKit has no ToBitVector here."""
        bits = np.zeros(nbits, dtype=np.uint8)
        for b in f.GetOnBits():
            bits[b] = 1
        return bits

    try:
        from sklearn.ensemble import RandomForestClassifier
        X = np.array([to_bits(f) for f in fps], dtype=np.uint8)
        y = strong.astype(int)
        scaf = [MurckoScaffold.MurckoScaffoldSmilesFromSmiles(r["smiles"]) for r in rows]
        uniq = sorted(set(scaf))
        rng = np.random.default_rng(7)
        rng.shuffle(uniq)
        test_scaf = set(uniq[: len(uniq) // 5])
        te = np.array([s in test_scaf for s in scaf])
        clf = RandomForestClassifier(n_estimators=400, random_state=0, n_jobs=-1)
        clf.fit(X[~te], y[~te])
        from sklearn.metrics import roc_auc_score
        auc = roc_auc_score(y[te], clf.predict_proba(X[te])[:, 1])
        prob_real = clf.predict_proba(X)[:, 1]
        Xf = np.array([to_bits(fp(r["smi"])) for r in gate], dtype=np.uint8)
        prob_fin = clf.predict_proba(Xf)[:, 1]
        print(f"\nCLASSIFICADOR (RF, split por scaffold, AUC {auc:.3f}):")
        print(f"  prob(Ki<=10nM) ativos reais: mediana {np.median(prob_real):.3f} "
              f"p10 {np.percentile(prob_real,10):.3f} p90 {np.percentile(prob_real,90):.3f}")
        print(f"  prob(Ki<=10nM) finalistas : mediana {np.median(prob_fin):.3f} "
              f"p10 {np.percentile(prob_fin,10):.3f} p90 {np.percentile(prob_fin,90):.3f}")
        print(f"  fracao de ativos reais com prob >= mediana dos finalistas: "
              f"{(prob_real >= np.median(prob_fin)).mean()*100:.1f}%")
        print("\n  AVISO: os finalistas estao FORA do dominio de treino (maxT 0.18 vs "
              "mediana real " f"{np.median(loo):.2f}). A probabilidade e extrapolacao.")
    except ImportError as e:
        print("sklearn ausente:", e)

    json.dump(dict(loo_median=float(np.median(loo)), loo_p10=float(np.percentile(loo, 10)),
                   loo_p90=float(np.percentile(loo, 90)),
                   finalist_median=float(np.median(ft)),
                   spearman_maxT_vs_ki=float(rho), p=float(p)),
              open("results/offmanifold.json", "w"), indent=2)


if __name__ == "__main__":
    main()
