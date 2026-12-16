"""Teste A com potencia real: SAR residual agregando os 11 alvos.

O teste dentro-da-serie em docs/08 rodou em 4 de 11 alvos (86% dos pares vindos
de CA II). Aqui a unidade de analise deixa de ser o alvo e passa a ser o SCAFFOLD,
agregando todos os alvos:

- para cada (alvo, scaffold) com >=2 ativos E >=2 inativos, parear todos os
  ativo-inativo e contar concordancia;
- nulo correto: para cada scaffold, sortear os rotulos (mantendo os tamanhos) e
  recalcular; repetir 200x para obter a distribuicao nula do pool.

Sem esse nulo de permutacao, um pool de milhares de pares parece "significante"
so' porque tem n grande. O que importa e' a fracao concordante contra o que o
acaso produz com a MESMA estrutura de scaffold.

Interpretacao:
  fracao concordante ~ nulo  -> maxT dentro da serie e' pertencimento, nao SAR
  fracao concordante >> nulo -> ha' ordenacao de potencia dentro da serie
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
MIN_PER_CLASS = 2
N_PERM = 200

TARGETS = [("CHEMBL251", "A2A"), ("CHEMBL209", "A1"), ("CHEMBL273", "D2"),
           ("CHEMBL1867", "D3"), ("CHEMBL233", "Mu"), ("CHEMBL204", "Trombina"),
           ("CHEMBL279", "VEGFR2"), ("CHEMBL203", "EGFR"), ("CHEMBL220", "AChE"),
           ("CHEMBL205", "CA II"), ("CHEMBL1914", "Nav1.7")]


def concordance(groups, rng=None):
    """groups: list of (act_scores, ina_scores). Returns fraction of concordant pairs."""
    conc = tot = 0
    for a, i in groups:
        if rng is not None:
            pooled = np.r_[a, i]
            rng.shuffle(pooled)
            a, i = pooled[:len(a)], pooled[len(a):]
        for x in a:
            for y in i:
                if x > y:
                    conc += 1
                elif x < y:
                    pass
                else:
                    conc += 0.5
                tot += 1
    return (conc / tot if tot else float("nan")), tot


def main():
    rng = np.random.default_rng(20261216)
    groups = []
    per_target = {}
    for tid, name in TARGETS:
        act = fetch_band(tid, hi=100, cap=1500, cut_name="act")
        ina = fetch_band(tid, lo=10000, cap=1500, cut_name="ina")
        if len(act) < 60 or len(ina) < 60:
            continue
        # fingerprints + scaffolds, drop invalid
        def load(smis):
            fps, scaf = [], []
            for s in smis:
                m = Chem.MolFromSmiles(s)
                if m is None:
                    continue
                fps.append(GEN.GetFingerprint(m))
                sc = MurckoScaffold.GetScaffoldForMol(m)
                scaf.append(Chem.MolToSmiles(sc) if sc.GetNumAtoms() else "")
            return fps, scaf

        fa, sa = load(act)
        fi, si = load(ina)
        if len(fa) < 40 or len(fi) < 40:
            continue

        # score = maxT to actives of the SAME target, EXCLUDING the entire own
        # scaffold group for BOTH classes. Without this the test is circular: an
        # active scored against a reference containing its own series-mates gets
        # high maxT by construction, and the "within series" comparison would just
        # rediscover the series. Excluding the group from both sides makes the
        # question honest: does within-series activity track similarity to the
        # REST of the target's chemistry?
        act_by_scaf = defaultdict(list)
        for k, s in enumerate(sa):
            act_by_scaf[s].append(k)

        def ref_for(own_scaf):
            return [fa[k] for s, lst in act_by_scaf.items()
                    if s != own_scaf for k in lst]

        def score(fp, own_scaf, self_idx=None):
            ref = ref_for(own_scaf)
            if not ref:
                return -1.0
            v = np.array(DataStructs.BulkTanimotoSimilarity(fp, ref), dtype=float)
            return float(v.max())

        ga = np.array([score(fa[k], sa[k]) for k in range(len(fa))])
        gi = np.array([score(fi[k], si[k]) for k in range(len(fi))])

        by_a = defaultdict(list)
        by_i = defaultdict(list)
        for k, s in enumerate(sa):
            if s:
                by_a[s].append(k)
        for k, s in enumerate(si):
            if s:
                by_i[s].append(k)

        used = 0
        for s, idx_a in by_a.items():
            idx_i = by_i.get(s, [])
            if len(idx_a) >= MIN_PER_CLASS and len(idx_i) >= MIN_PER_CLASS:
                groups.append((ga[idx_a], gi[idx_i]))
                used += 1
        per_target[name] = used
        print(f"  {name:9s} scaffolds com >={MIN_PER_CLASS}+{MIN_PER_CLASS}: {used}")

    if not groups:
        raise SystemExit("ABORTADO: nenhum scaffold com >=2 ativos e >=2 inativos")

    obs, tot = concordance(groups)
    null = np.array([concordance(groups, rng)[0] for _ in range(N_PERM)])
    mu, sd = null.mean(), null.std()
    print(f"\n=== {len(groups)} scaffolds, {tot} pares ativo-inativo ===")
    print(f"  fracao concordante observada : {obs:.4f}")
    print(f"  nulo de permutacao ({N_PERM}x)  : {mu:.4f} +- {sd:.4f}")
    z = (obs - mu) / sd if sd else float("nan")
    print(f"  z = {z:+.2f}")
    p = float((null >= obs).mean())
    print(f"  p (permutacao, unilateral)   : {p:.4f}")

    if p < 0.05 and obs > 0.60:
        v = ("SAR RESIDUAL: dentro da serie, maxT ordena ativo acima de inativo alem "
             "do acaso. Ha' sinal de estrutura-atividade, nao so' pertencimento.")
    elif p >= 0.05:
        v = ("PERTENCIMENTO: a fracao concordante nao supera o nulo de permutacao -> "
             "dentro da serie o maxT nao ordena. Era reconhecimento de serie.")
    else:
        v = (f"SINAL FRACO: p={p:.3f} mas fracao {obs:.3f} < 0,60 -> existe efeito "
             "mensuravel e pequeno; nao o suficiente para priorizacao fina.")
    print(f"\n  VEREDITO: {v}")
    json.dump({"n_groups": len(groups), "n_pairs": tot, "obs": float(obs),
               "null_mean": float(mu), "null_sd": float(sd), "z": float(z),
               "p": p, "per_target": per_target, "verdict": v},
              open("results/within_series_pooled.json", "w"), indent=1)
    print("\n-> results/within_series_pooled.json")


if __name__ == "__main__":
    main()
