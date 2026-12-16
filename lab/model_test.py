"""Can a property/fingerprint model rank potency well enough to be worth trusting?

Honest test: scaffold-split cross-validation. Random splits leak near-analogs
between train and test and inflate AUC; a scaffold split simulates "predict a
chemistry family you have never seen", which is the actual task when proposing
a new core.

If AUC is near 0.5, no model of this kind substitutes for an assay and the
program stops here, documented. That is a real result, not a failure.
"""
import json

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

RDLogger.DisableLog("rdApp.*")

GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
THRESH = 10.0  # nM, "potente"


def load():
    raw = [r for r in json.load(open("results/chembl_a2a.json")) if r.get("smiles")]
    X, y, groups = [], [], []
    for r in raw:
        m = Chem.MolFromSmiles(r["smiles"])
        if m is None:
            continue
        fp = GEN.GetFingerprint(m)
        arr = np.zeros((2048,), dtype=np.float32)
        DataStructs.ConvertToNumpyArray(fp, arr)
        X.append(arr)
        y.append(1 if float(r["ki_nM"]) <= THRESH else 0)
        groups.append(Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)))
    return np.array(X), np.array(y), np.array(groups)


def evaluate(X, y, groups, splitter, name):
    aucs, aps = [], []
    for tr, te in splitter.split(X, y, groups):
        if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
            continue
        clf = LogisticRegression(max_iter=2000, C=1.0)
        sc = StandardScaler(with_mean=False)
        Xtr = sc.fit_transform(X[tr])
        Xte = sc.transform(X[te])
        clf.fit(Xtr, y[tr])
        p = clf.predict_proba(Xte)[:, 1]
        aucs.append(roc_auc_score(y[te], p))
        aps.append(average_precision_score(y[te], p))
    aucs, aps = np.array(aucs), np.array(aps)
    print(f"{name:28s} folds={len(aucs):3d}  AUC {aucs.mean():.3f} ± {aucs.std():.3f}"
          f"  |  AP {aps.mean():.3f}")
    return aucs.mean()


def main():
    X, y, groups = load()
    n_pos = int(y.sum())
    print(f"n={len(y)}  positivos (Ki<=10 nM)={n_pos} ({100*n_pos/len(y):.1f}%)"
          f"  scaffolds distintos={len(set(groups))}")
    print()

    # baseline: prever a classe majoritária
    base = max(y.mean(), 1 - y.mean())
    print(f"baseline (classe majoritária) acurácia: {base:.3f}   AUC de um modelo nulo: 0.500")
    print()

    auc_random = evaluate(X, y, groups,
                          StratifiedKFold(n_splits=5, shuffle=True, random_state=0),
                          "split ALEATORIO (vaza)")
    print("   ^ este numero e' otimista: analogos proximos caem em lados opostos")
    print()

    auc_scaf = evaluate(X, y, groups, GroupKFold(n_splits=5),
                        "split POR SCAFFOLD (honesto)")

    print()
    print("=" * 70)
    if auc_scaf < 0.60:
        print(f"VEREDITO: AUC scaffold-split = {auc_scaf:.3f}. Modelo de fingerprint")
        print("NAO generaliza para quimica nova. Nenhum escore de propriedades substitui")
        print("ensaio. O programa morre aqui, documentado.")
        verdict = "INUTIL"
    elif auc_scaf < 0.75:
        print(f"VEREDITO: AUC = {auc_scaf:.3f}. Sinal fraco. Serve para priorizar")
        print("dentro de uma familia conhecida, nao para validar um nucleo novo.")
        verdict = "FRACO"
    else:
        print(f"VEREDITO: AUC = {auc_scaf:.3f}. Modelo generaliza; pode priorizar.")
        verdict = "UTIL"

    gap = auc_random - auc_scaf
    print(f"\nvies do split aleatorio: {gap:+.3f} de AUC inflada por leakage")
    json.dump(dict(n=len(y), n_pos=n_pos, auc_random=float(auc_random),
                   auc_scaffold=float(auc_scaf), verdict=verdict,
                   n_scaffolds=len(set(groups))),
              open("results/model_validation.json", "w"), indent=2)
    print("-> results/model_validation.json")


if __name__ == "__main__":
    main()
