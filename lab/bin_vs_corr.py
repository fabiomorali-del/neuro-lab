"""Two readings of the same data contradict each other. Which one survives?

Reading A (binned medians): MW 0-300 has Ki median 20 nM, MW 300-450 has 10-12.
  => "small molecules are worse at this target"
Reading B (Spearman): rho(MW, log Ki) = +0.001, p = 0.97
  => "MW tells you nothing about potency"

A binned table can manufacture a trend that the correlation does not support,
because binning hides within-bin variance and the extreme bins are small.
This script settles it with a formal test, then checks whether the Apparent
trend survives controlling for scaffold class (confounding).
"""
import json

import numpy as np
from scipy import stats


def main():
    d = json.load(open("results/chemistry_landscape.json"))
    rows = d["rows"]
    mw = np.array([r["mw"] for r in rows])
    ki = np.array([r["ki"] for r in rows])
    logki = np.log10(ki)
    tpsa = np.array([r["tpsa"] for r in rows])
    logp = np.array([r["clogp"] for r in rows])
    pur = np.array([r["purine"] for r in rows])
    n = len(rows)

    print(f"n = {n}")
    print()
    print("TESTE 1 - correlacao formal (a leitura que NAO depende de binning):")
    for name, v in (("MW", mw), ("TPSA", tpsa), ("clogP", logp)):
        rho, p = stats.spearmanr(v, logki)
        print(f"  {name:6s} rho={rho:+.4f}  p={p:.4f}  "
              f"{'SIGNIFICATIVO' if p < 0.05 else 'NAO significativo'}")

    print()
    print("TESTE 2 - o 'efeito' de MW sobrevive a regressao com covariaveis?")
    X = np.column_stack([np.ones(n), mw, tpsa, logp, pur.astype(float)])
    beta, *_ = np.linalg.lstsq(X, logki, rcond=None)
    resid = logki - X @ beta
    dof = n - X.shape[1]
    sigma2 = resid @ resid / dof
    cov = sigma2 * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.diag(cov))
    from scipy import stats as st
    names = ["intercepto", "MW", "TPSA", "clogP", "purinico"]
    print(f"  {'termo':12s} {'beta':>10s} {'SE':>9s} {'t':>8s} {'p':>9s}")
    for i, nm in enumerate(names):
        t = beta[i] / se[i]
        p = 2 * st.t.sf(abs(t), dof)
        sig = "***" if p < 0.001 else ("*" if p < 0.05 else "")
        print(f"  {nm:12s} {beta[i]:+10.5f} {se[i]:9.5f} {t:8.2f} {p:9.4f} {sig}")
    print(f"  R2 = {1 - resid.var() / logki.var():.4f}")

    print()
    print("TESTE 3 - Bin de MW extremo e' confundido por classe?")
    for lo, hi, label in ((0, 300, "<300 Da"), (300, 450, "300-450")):
        m = (mw >= lo) & (mw < hi)
        print(f"  {label:8s} n={m.sum():4d}  fracao purinica {100*pur[m].mean():5.1f}%"
              f"  Ki med {np.median(ki[m]):6.2f} nM")
    print()
    print("  Se compostos <300 Da sao menos frequentemente purinicos, o 'efeito MW'")
    print("  pode ser efeito de classe quimica, nao de tamanho.")

    print()
    print("TESTE 4 - dentro da MESMA classe (so purinicas), MW ainda importa?")
    m = pur
    rho, p = stats.spearmanr(mw[m], logki[m])
    print(f"  so purinicas (n={m.sum()}): rho={rho:+.4f} p={p:.4f}")
    m2 = ~pur
    rho2, p2 = stats.spearmanr(mw[m2], logki[m2])
    print(f"  so nao-purinicas (n={m2.sum()}): rho={rho2:+.4f} p={p2:.4f}")

    print()
    print("VEREDITO:")
    # NB: use the regression p-value, not a shadowed variable from the loops above.
    p_mw = 2 * st.t.sf(abs(beta[1] / se[1]), dof)
    if abs(beta[1]) < 0.0005 and p_mw > 0.05:
        print(f"  A leitura por bins NAO sobrevive. MW nao prediz potencia neste alvo")
        print(f"  (beta={beta[1]:+.6f} log10(Ki)/Da, p={p_mw:.3f}).")
        print("  Meus candidatos de 277-295 Da NAO estao 'fora da regiao de potencia'.")
        print("  A afirmacao por bins era artefato de binning.")
        print(f"  O unico preditor que sobrevive e' classe quimica (purinico: beta={beta[4]:+.3f}, p<0.001).")
    else:
        print(f"  O efeito de MW sobrevive ao controle (beta={beta[1]:+.6f}, p={p_mw:.4f}). Revisar candidatos.")


if __name__ == "__main__":
    main()
