"""O AUC 0,915 e' ciencia ou procedencia de biblioteca?

Hipotese nula adversarial: maxT a ativos nao mede atividade, mede "isto veio de
uma serie de quimica medicinal". Analogo sintetizado por quimico costuma ser
ativo (foi feito a partir de um ativo); composto de deck de triagem aleatorio
costuma ser inativo e diverso. Se for so' isso, o descritor recupera a
PROCEDENCIA, nao a atividade, e o resultado inteiro e' tautologico.

Dois testes que separam as duas coisas:

TESTE A -- AUC dentro da serie (pooled).
Para cada scaffold de Murcko que contenha >=3 ativos E >=3 inativos, comparar
pares (ativo, inativo) da MESMA serie. Se maxT ordena ativo acima de inativo
mesmo dentro da serie, ha' sinal de SAR. Se da 0,5, e' pertencimento.

TESTE B -- referencia sem a propria serie.
maxT medido contra ativos de OUTROS scaffolds (o scaffold da molecula consultada
e' removido da referencia). Mesma regra para ativo e inativo. Se o AUC cai para
~0,5, o poder original era reconhecer a propria serie.

Sem esses dois, "AUC 0,915" e' um numero que soa forte e nao distingue duas
explicacoes completamente diferentes.
"""
import json
import sys
from collections import Counter, defaultdict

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
           ("CHEMBL205", "CA II"), ("CHEMBL1914", "Nav1.7")]


def prep(smis):
    """Return (mols, fps, scaffold_smiles) dropping invalid SMILES."""
    mols, fps, scaf = [], [], []
    for s in smis:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        mols.append(m)
        fps.append(GEN.GetFingerprint(m))
        sc = MurckoScaffold.GetScaffoldForMol(m)
        scaf.append(Chem.MolToSmiles(sc) if sc.GetNumAtoms() else "")
    return mols, fps, scaf


def pooled_within_auc(fa, sa, fi, si):
    """Test A. Pool concordant/discordant pairs across scaffolds that have BOTH.

    Within a group, pair every active with every inactive and ask whether the
    active's maxT (to all actives, self excluded) exceeds the inactive's. Ties
    count 0.5. Pooling pairs instead of averaging per-group AUCs avoids letting a
    scaffold with 3+3 dominate or vanish.
    """
    groups_a = defaultdict(list)
    groups_i = defaultdict(list)
    for k, s in enumerate(sa):
        if s:
            groups_a[s].append(k)
    for k, s in enumerate(si):
        if s:
            groups_i[s].append(k)

    shared = [s for s in groups_a if s in groups_i
              and len(groups_a[s]) >= 3 and len(groups_i[s]) >= 3]
    if not shared:
        return None, 0, 0

    def maxT_to_actives(fp, exclude=None):
        v = DataStructs.BulkTanimotoSimilarity(fp, fa)
        if exclude is not None:
            v[exclude] = -1.0
        return max(v) if len(v) else -1.0

    conc = disc = 0
    for s in shared:
        av = [(k, maxT_to_actives(fa[k], exclude=k)) for k in groups_a[s]]
        iv = [(k, maxT_to_actives(fi[k])) for k in groups_i[s]]
        for _, x in av:
            for _, y in iv:
                if x > y:
                    conc += 1
                elif x < y:
                    disc += 1
                else:
                    conc += 0.5
                    disc += 0.5
    return conc / (conc + disc), conc + disc, len(shared)


def excluded_scaffold_auc(fa, sa, fi, si):
    """Test B. maxT to actives from OTHER scaffolds only; same rule both classes."""
    # group actives by scaffold, keep fingerprints per scaffold
    by_scaf = defaultdict(list)
    for k, f in enumerate(fa):
        by_scaf[sa[k]].append(f)

    def score(fp, own_scaf):
        ref = [g for s, lst in by_scaf.items() if s != own_scaf for g in lst]
        if not ref:
            return -1.0
        return float(max(DataStructs.BulkTanimotoSimilarity(fp, ref)))

    sa_scores = np.array([score(fa[k], sa[k]) for k in range(len(fa))])
    si_scores = np.array([score(fi[k], si[k]) for k in range(len(fi))])
    ok = np.r_[sa_scores > -1, si_scores > -1]
    sc = np.r_[sa_scores, si_scores][ok]
    lb = np.r_[np.ones(len(sa_scores), int), np.zeros(len(si_scores), int)][ok]
    n1, n0 = lb.sum(), (1 - lb).sum()
    if n1 == 0 or n0 == 0:
        return float("nan")
    o = np.argsort(sc, kind="mergesort")
    s_sorted = sc[o]
    ranks = np.empty(len(sc))
    i = 0
    while i < len(s_sorted):
        j = i
        while j + 1 < len(s_sorted) and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        ranks[i:j + 1] = (i + j) / 2.0 + 1
        i = j + 1
    rr = np.empty(len(sc))
    rr[o] = ranks
    return (rr[lb == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def main():
    rng = np.random.default_rng(20261216)
    rows = []
    print(f"{'alvo':9s} {'AUC_global':>10s} {'AUC_dentro':>10s} {'pares':>7s} {'scafs':>5s} {'AUC_sem_serie':>13s}")
    for tid, name in TARGETS:
        act = fetch_band(tid, hi=100, cap=1500, cut_name="act")
        ina = fetch_band(tid, lo=10000, cap=1500, cut_name="ina")
        if len(act) < 60 or len(ina) < 60:
            print(f"{name:9s} PULADO")
            continue
        n = min(len(act), len(ina), 400)
        ai = rng.choice(len(act), n, replace=False)
        bi = rng.choice(len(ina), n, replace=False)
        _, fa, sa = prep([act[i] for i in ai])
        _, fi, si = prep([ina[i] for i in bi])
        if len(fa) < 40 or len(fi) < 40:
            print(f"{name:9s} PULADO (SMILES)")
            continue

        # global AUC (reproduce docs/08 for comparability)
        def maxT_excl(fp, k):
            v = DataStructs.BulkTanimotoSimilarity(fp, fa)
            v[k] = -1.0
            return float(max(v))

        ga = np.array([maxT_excl(fa[k], k) for k in range(len(fa))])
        gi = np.array([float(max(DataStructs.BulkTanimotoSimilarity(f, fa))) for f in fi])
        sc = np.r_[ga, gi]
        lb = np.r_[np.ones(len(ga), int), np.zeros(len(gi), int)]
        o = np.argsort(sc, kind="mergesort")
        ss = sc[o]
        rk = np.empty(len(sc))
        i = 0
        while i < len(ss):
            j = i
            while j + 1 < len(ss) and ss[j + 1] == ss[i]:
                j += 1
            rk[i:j + 1] = (i + j) / 2.0 + 1
            i = j + 1
        rr = np.empty(len(sc))
        rr[o] = rk
        n1, n0 = lb.sum(), (1 - lb).sum()
        a_glob = (rr[lb == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)

        a_within, npairs, nscafs = pooled_within_auc(fa, sa, fi, si)
        a_excl = excluded_scaffold_auc(fa, sa, fi, si)

        rows.append({"name": name, "n": int(n), "auc_global": float(a_glob),
                     "auc_within": (None if a_within is None else float(a_within)),
                     "pairs": int(npairs), "n_scafs": int(nscafs),
                     "auc_scaf_excluded": float(a_excl)})
        w = f"{a_within:.3f}" if a_within is not None else "  n/a"
        print(f"{name:9s} {a_glob:10.3f} {w:>10s} {npairs:7d} {nscafs:5d} {a_excl:13.3f}")

    if not rows:
        raise SystemExit("ABORTADO: nenhum alvo")

    w = [r["auc_within"] for r in rows if r["auc_within"] is not None]
    e = [r["auc_scaf_excluded"] for r in rows]
    g = [r["auc_global"] for r in rows]
    print(f"\n=== AGREGADO (n={len(rows)} alvos) ===")
    print(f"  AUC global (docs/08)      mediana {np.median(g):.3f}")
    print(f"  AUC dentro da serie       mediana {np.median(w) if w else float('nan'):.3f}"
          f"   ({len(w)} alvos tinham scaffold com >=3+3)")
    print(f"  AUC sem a propria serie   mediana {np.median(e):.3f}")

    kept = np.median(w) if w else 0.5
    kept_b = np.median(e)
    if kept < 0.55 and kept_b < 0.55:
        v = ("PROCEDENCIA: nem dentro da serie nem fora dela o maxT separa ativo de "
             "inativo. O AUC 0,915 recupera 'veio de uma serie de medchem', nao "
             "atividade. Resultado de docs/08 e' tautologico.")
    elif kept_b < 0.55:
        v = ("SERIE: o sinal esta' em reconhecer a propria serie (AUC sem a serie "
             "cai a ~0,5), mas dentro da serie ainda ha' ordenacao -> SAR residual.")
    else:
        v = ("SAR: o maxT ordena ativo acima de inativo mesmo fora da propria serie "
             "-> o descritor carrega informacao de atividade, nao so' procedencia.")
    print(f"\n  VEREDITO: {v}")
    json.dump({"rows": rows, "verdict": v}, open("results/within_series.json", "w"), indent=1)
    print("\n-> results/within_series.json")


if __name__ == "__main__":
    main()
