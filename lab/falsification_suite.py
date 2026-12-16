"""Suite de falsificacao: roda TODOS os testes declarados como pendentes.

Cada bloco corresponde a uma afirmacao escrita em docs/ e ainda nao testada.
Nenhum bloco ajusta parametro para passar; cada um tem criterio de falha
declarado ANTES, e o veredito e' impresso mesmo quando derruba a hipotese.

T1. Pareamento de MW +-10 Da (docs/08 dizia "nao testado ainda").
    docs/08: se a AUC colapsar para ~0,5 com criterio duro, o sinal e' tamanho.

T2. Ilhas na cauda COM potencia (docs/08: teste anterior tinha n=5 e era
    inconclusivo). Pool de ativos de 16 alvos, cauda maxT<0,45, cluster por
    scaffold, controle por permutacao de tamanho casado.
    docs/08: se a cauda for dispersao pura, nao ha' rota por la'.

T3. Retencao prospectiva (a afirmacao central da ferramenta, nunca testada:
    "maxT alto com substituicoes novas supera maxT baixo em taxa de acerto").
    Metade dos ativos vira referencia; a outra metade + inativos vira query.
    Os ativos de query NUNCA tocaram a referencia. Mede precision@top-k e AUC.
    docs/08: se maxT alto nao superar maxT baixo aqui, "novo + denso" cai.

T4. O instrumento aplicado aos 78: ranquear por densidade e ver quantos mudam
    de posicao vs a ordem antiga (dissimilaridade), e onde caem os finalistas.
"""
import json
import sys
from collections import Counter, defaultdict

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import DataStructs, Descriptors, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0, "lab")
from chembl_cache import fetch_band  # noqa: E402

RDLogger.DisableLog("rdApp.*")
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
TARGETS = [("CHEMBL251", "A2A"), ("CHEMBL209", "A1"), ("CHEMBL273", "D2"),
           ("CHEMBL1867", "D3"), ("CHEMBL233", "Mu"), ("CHEMBL204", "Trombina"),
           ("CHEMBL279", "VEGFR2"), ("CHEMBL203", "EGFR"), ("CHEMBL220", "AChE"),
           ("CHEMBL205", "CA II"), ("CHEMBL1914", "Nav1.7"),
           ("CHEMBL224", "5-HT2A"), ("CHEMBL214", "5-HT1A"), ("CHEMBL231", "H1"),
           ("CHEMBL210", "Beta-2"), ("CHEMBL216", "M1")]


def auc(sc, lb):
    sc = np.asarray(sc, float); lb = np.asarray(lb)
    n1, n0 = lb.sum(), (1 - lb).sum()
    if n1 == 0 or n0 == 0:
        return float("nan")
    o = np.argsort(sc, kind="mergesort"); ss = sc[o]
    rk = np.empty(len(sc)); i = 0
    while i < len(ss):
        j = i
        while j + 1 < len(ss) and ss[j + 1] == ss[i]:
            j += 1
        rk[i:j + 1] = (i + j) / 2.0 + 1; i = j + 1
    rr = np.empty(len(sc)); rr[o] = rk
    return (rr[lb == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def load(smis):
    out = []
    for s in smis:
        m = Chem.MolFromSmiles(s)
        if m is None:
            continue
        sc = MurckoScaffold.GetScaffoldForMol(m)
        out.append({"fp": GEN.GetFingerprint(m), "mw": Descriptors.MolWt(m),
                    "scaf": Chem.MolToSmiles(sc) if sc.GetNumAtoms() else ""})
    return out


def maxT_scores(query, ref):
    if not ref:
        return np.array([-1.0] * len(query))
    return np.array([float(max(DataStructs.BulkTanimotoSimilarity(q, ref)))
                     for q in query])


def block_t1(rng):
    """T1: pareamento MW +-10 Da (o doc dizia 'nao testado')."""
    print("\n" + "=" * 62)
    print("T1. PAREA MENTO DE MW +-10 Da (declarado 'nao testado')")
    print("=" * 62)
    res = []
    for tid, name in TARGETS:
        act = load(fetch_band(tid, hi=100, cap=1500, cut_name="act"))
        ina = load(fetch_band(tid, lo=10000, cap=1500, cut_name="ina"))
        if len(act) < 60 or len(ina) < 60:
            continue
        a_mw = np.array([a["mw"] for a in act])
        used = set(); pairs = []
        for i, x in enumerate(ina):
            d = np.abs(a_mw - x["mw"])
            for j in used:
                d[j] = 1e9
            j = int(np.argmin(d))
            if d[j] <= 10.0:
                used.add(j); pairs.append((j, i))
        if len(pairs) < 30:
            print(f"  {name:9s} PULADO ({len(pairs)} pares <=10 Da)")
            continue
        ref = [a["fp"] for k, a in enumerate(act) if k not in used]
        if len(ref) < 20:
            print(f"  {name:9s} PULADO (referencia {len(ref)})")
            continue
        qa = maxT_scores([act[j]["fp"] for j, _ in pairs], ref)
        qi = maxT_scores([ina[i]["fp"] for _, i in pairs], ref)
        lb = np.r_[np.ones(len(qa), int), np.zeros(len(qi), int)]
        a10 = auc(np.r_[qa, qi], lb)
        res.append((name, a10, len(pairs)))
        print(f"  {name:9s} n_pares={len(pairs):4d}  AUC(+-10 Da)={a10:.3f}")
    med = np.median([r[1] for r in res]) if res else float("nan")
    print(f"\n  mediana AUC com +-10 Da: {med:.3f}   (com +-25 Da era 0,841; sem parear 0,915)")
    if med < 0.60:
        v = "COLAPSOU -> o sinal era TAMANHO. docs/08 precisa ser reescrito."
    elif med < 0.75:
        v = "CAIU MUITO -> tamanho explica a maior parte; sinal residual fraco."
    else:
        v = "SOBREVIVE -> quimica, nao tamanho (criterio duro mantem AUC alta)."
    print(f"  VEREDITO T1: {v}")
    return {"median_auc_10": float(med), "rows": res, "verdict": v}


def block_t2(rng):
    """T2: ilhas na cauda com potencia (teste anterior: n=5, inconclusivo)."""
    print("\n" + "=" * 62)
    print("T2. ILHAS NA CAUDA COM POTENCIA (antes: n=5, inconclusivo)")
    print("=" * 62)
    pool = []  # (target, fp, scaffold)
    for tid, name in TARGETS:
        act = load(fetch_band(tid, hi=100, cap=1200, cut_name="act"))
        if len(act) < 60:
            continue
        fps = [a["fp"] for a in act]
        for k, a in enumerate(act):
            v = DataStructs.BulkTanimotoSimilarity(a["fp"], fps)
            v[k] = -1.0
            pool.append((name, float(max(v)), a["scaf"]))
    mt = np.array([p[1] for p in pool])
    print(f"  pool: {len(pool)} ativos de {len(set(p[0] for p in pool))} alvos")
    print(f"  maxT LOO: p10 {np.percentile(mt,10):.3f}  p25 {np.percentile(mt,25):.3f} "
          f"mediana {np.median(mt):.3f}")
    tail = [p for p in pool if p[1] < 0.45]
    print(f"  cauda (<0,45): {len(tail)} moleculas")
    if len(tail) < 60:
        print("  PULADO: cauda pequena demais para cluster")
        return {"n_tail": len(tail), "verdict": "PULADO"}
    c = Counter(p[2] for p in tail if p[2])
    sizes = sorted(c.values(), reverse=True)
    multi = {k: v for k, v in c.items() if v >= 3}
    frac_multi = sum(multi.values()) / max(len(tail), 1)
    print(f"  scaffolds distintos: {len(c)}; clusters >=3: {len(multi)}")
    print(f"  fracao da cauda em clusters >=3: {frac_multi:.3f}")
    print(f"  top tamanhos: {sizes[:10]}")
    # controle: amostras de mesmo tamanho da regiao densa
    dense = [p for p in pool if p[1] >= 0.60]
    ctrl = []
    for _ in range(200):
        s = rng.choice(len(dense), size=len(tail), replace=False)
        cc = Counter(dense[i][2] for i in s if dense[i][2])
        mm = {k: v for k, v in cc.items() if v >= 3}
        ctrl.append(sum(mm.values()) / max(len(tail), 1))
    ctrl = np.array(ctrl)
    z = (frac_multi - ctrl.mean()) / ctrl.std() if ctrl.std() else float("nan")
    print(f"  controle (densa, mesmo n, 200x): {ctrl.mean():.3f} +- {ctrl.std():.3f}")
    print(f"  z = {z:+.2f}   p = {(ctrl >= frac_multi).mean():.4f}")
    if z > 2:
        v = ("ILHAS: a cauda tem quimiotipos coerentes acima do esperado por acaso "
             "— existe rota na cauda, o descritor 2D e' que nao a ve.")
    elif z < -2:
        v = "MENOS cluster que o acaso -> cauda e' ainda mais dispersa que a densa."
    else:
        v = ("SEM ILHAS: a cauda nao tem estrutura de cluster diferente da densa. "
             "Nao ha' rota por quimiotipo; 'cauda vazia' se sustenta.")
    print(f"  VEREDITO T2: {v}")
    return {"n_tail": len(tail), "frac_multi": float(frac_multi),
            "ctrl_mean": float(ctrl.mean()), "z": float(z),
            "p": float((ctrl >= frac_multi).mean()), "verdict": v}


def block_t3(rng):
    """T3: retencao prospectiva — a afirmacao central da ferramenta."""
    print("\n" + "=" * 62)
    print("T3. RETENCAO PROSPECTIVA (ativos de query nunca viram referencia)")
    print("=" * 62)
    rows = []
    for tid, name in TARGETS:
        act = load(fetch_band(tid, hi=100, cap=1500, cut_name="act"))
        ina = load(fetch_band(tid, lo=10000, cap=1500, cut_name="ina"))
        if len(act) < 80 or len(ina) < 80:
            continue
        idx = rng.permutation(len(act))
        half = len(idx) // 2
        ref = [act[k]["fp"] for k in idx[:half]]
        qa = [act[k]["fp"] for k in idx[half:]]
        n_q = min(len(qa), 300)
        qi_sel = rng.choice(len(ina), size=min(n_q, len(ina)), replace=False)
        qi = [ina[k]["fp"] for k in qi_sel]
        qa = qa[:n_q]
        sa = maxT_scores(qa, ref); si = maxT_scores(qi, ref)
        lb = np.r_[np.ones(len(sa), int), np.zeros(len(si), int)]
        sc = np.r_[sa, si]
        a = auc(sc, lb)
        # precision@top-20%: pega os 20% com maior maxT e mede fracao de ativos
        k = max(10, int(0.2 * len(sc)))
        top = np.argsort(-sc)[:k]
        prec_top = lb[top].mean()
        base = lb.mean()
        # e o bottom-20% (a "regiao esparsa" que o criterio antigo escolhia)
        bot = np.argsort(sc)[:k]
        prec_bot = lb[bot].mean()
        rows.append({"name": name, "auc_heldout": float(a), "n": int(len(sc)),
                     "prec_top20": float(prec_top), "prec_bot20": float(prec_bot),
                     "base": float(base)})
        print(f"  {name:9s} n={len(sc):4d}  AUC_heldout={a:.3f}  "
              f"prec_top20%={prec_top:.2f}  prec_bot20%={prec_bot:.2f}  base={base:.2f}")
    if not rows:
        return {"verdict": "SEM DADOS"}
    a_med = np.median([r["auc_heldout"] for r in rows])
    top = np.median([r["prec_top20"] for r in rows])
    bot = np.median([r["prec_bot20"] for r in rows])
    print(f"\n  mediana AUC held-out : {a_med:.3f}   (com referencia completa: 0,915)")
    print(f"  mediana prec@top20%  : {top:.3f}")
    print(f"  mediana prec@bot20%  : {bot:.3f}")
    print(f"  razao top/bot        : {top/max(bot,1e-9):.1f}x")
    if top > 2 * bot and a_med > 0.80:
        v = ("CONFIRMA: com referencia so' de metade dos ativos, maxT alto ainda "
             "recupera ativos. 'Denso + novo' supera 'esparso' em taxa de acerto.")
    elif a_med > 0.80:
        v = "PARCIAL: AUC alta, mas a vantagem top/bot e' menor que 2x."
    else:
        v = ("DERRUBA: sem ver os ativos de query, maxT perde poder. A ferramenta "
             "so' funciona in-sample ('novo + denso' NAO esta' demonstrado).")
    print(f"  VEREDITO T3: {v}")
    return {"median_auc_heldout": float(a_med), "prec_top20": float(top),
            "prec_bot20": float(bot), "rows": rows, "verdict": v}


def block_t4():
    """T4: o instrumento aplicado aos 78."""
    print("\n" + "=" * 62)
    print("T4. INSTRUMENTO APLICADO AOS 78 (densidade vs dissimilaridade)")
    print("=" * 62)
    act = load(fetch_band("CHEMBL251", hi=100, cap=1500, cut_name="act"))
    ref = [a["fp"] for a in act]
    series = json.load(open("results/validated_series.json"))
    rows = []
    for c in series:
        m = Chem.MolFromSmiles(c["smi"])
        if m is None:
            continue
        fp = GEN.GetFingerprint(m)
        dens = float(max(DataStructs.BulkTanimotoSimilarity(fp, ref)))
        rows.append({"c2": c["c2"], "amine": c["amine"], "smi": c["smi"],
                     "dens": dens, "old_maxT": c["max_tanimoto"]})
    rows.sort(key=lambda r: -r["dens"])
    print(f"  {'#':>3s} {'C2':16s} {'amina':18s} {'dens':>5s} {'old':>5s}")
    for i, r in enumerate(rows[:8]):
        print(f"  {i+1:3d} {r['c2']:16s} {r['amine']:18s} {r['dens']:5.3f} {r['old_maxT']:5.3f}")
    # correlacao entre as duas ordens
    old_order = {r["smi"]: i for i, r in enumerate(
        sorted(rows, key=lambda r: r["old_maxT"]))}
    new_order = {r["smi"]: i for i, r in enumerate(rows)}
    common = set(old_order) & set(new_order)
    o = np.array([old_order[s] for s in common], float)
    n = np.array([new_order[s] for s in common], float)
    rho = np.corrcoef(o, n)[0, 1]
    print(f"\n  Spearman entre ordem antiga (dissimilaridade) e nova (densidade): {rho:+.3f}")
    print(f"  densidade na serie: max {rows[0]['dens']:.3f}  mediana "
          f"{np.median([r['dens'] for r in rows]):.3f}")
    n_hi = sum(1 for r in rows if r["dens"] >= 0.50)
    print(f"  em densidade >=0,50 (P(ativo)>=0,62): {n_hi} de {len(rows)}")
    v = (f"INSTRUMENTO MUDA A ORDEM: rho {rho:+.2f} entre criterio antigo e novo; "
         f"{n_hi}/{len(rows)} passam o limiar denso.")
    print(f"  VEREDITO T4: {v}")
    return {"rho_old_vs_new": float(rho), "n_dense": n_hi, "n": len(rows),
            "top": [{k: r[k] for k in ("c2", "amine", "dens")} for r in rows[:5]],
            "verdict": v}


def main():
    rng = np.random.default_rng(20261216)
    out = {}
    out["T1"] = block_t1(rng)
    out["T2"] = block_t2(rng)
    out["T3"] = block_t3(rng)
    out["T4"] = block_t4()
    print("\n" + "=" * 62)
    print("SUMARIO")
    print("=" * 62)
    for k in ("T1", "T2", "T3", "T4"):
        print(f"  {k}: {out[k]['verdict']}")
    json.dump(out, open("results/falsification_suite.json", "w"), indent=1)
    print("\n-> results/falsification_suite.json")


if __name__ == "__main__":
    main()
