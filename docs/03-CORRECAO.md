# Correção de um erro meu: "MW prevê potência A2A" era artefato de binning

Data: 2026-12-16. Repo: https://github.com/fabiomorali-del/neuro-lab

## O que eu afirmei e estava errado

No documento `docs/00-RESULTADO.md` da primeira sessão, e no meu relatório ao
usuário, escrevi:

> "MW 300-450 é onde 46-51% dos ativos têm Ki≤10 nM. Abaixo de 300 Da cai para
> 33.6%. Meus candidatos estão em 277-295. Eu otimizei PARA FORA da região de
> potência."

**Isso é falso.** Foi lido numa tabela de bins e não sobrevive ao teste formal.

## O teste que derruba

Base: 1218 antagonistas A2A reais com Ki medido, baixados do ChEMBL (alvo
CHEMBL251, Adenosine receptor A2a humano).

  Correlação de Spearman (MW, log10 Ki):   rho = +0.0012   p = 0.966   NS
  Regressão com covariáveis (MW, TPSA, logP, classe purínica):
    MW       beta = +0.000025   p = 0.950   NS
    TPSA     beta = -0.00006    p = 0.963   NS
    logP     beta = +0.0398     p = 0.111   NS
    purínico beta = -0.442      p < 0.001   ***
    R² = 0.06

Nenhum descritor de tamanho ou polaridade prediz potência. O único preditor que
sobrevive é **classe química**: ter núcleo purínico vale -0.44 log10(Ki), isto é,
**2.8× mais potente** em mediana (9.95 nM vs 35.00 nM), e 51.0% vs 21.0% dos
compostos com Ki≤10 nM.

## Por que a leitura por bins enganou

- O bin <300 Da tem n=128 e apenas **67.2%** de purínicas, contra 82.4% no bin
  300-450. A diferença de Ki mediano era **classe**, não tamanho.
- Dentro da classe purínica (n=1018), rho(MW, logKi) = +0.066 com p=0.034 — e o
  sinal é positivo, ou seja: MW maior associado a Ki pior, o oposto do que a
  tabela sugeria.
- Bins escondem variância intragrupo e os bins extremos são pequenos.

## O que permanece válido da primeira sessão

- Orçamento energético do cérebro: folga de ~8 ordens sobre Landauer. Não afetado.
- Tabela de poder estatístico (d=0.31 → 84 sessões/braço). Não afetado.
- Regra ligante vs anelação (+99 Da por farmacóforo via ligante). Não afetado.
- Gate calibrado aceita 398/1218 (32.7%) dos ativos reais — restritivo mas funcional.

## O que muda na conclusão

Meus 6 candidatos tienopirimidina-diona:
- **não** estão fora da região de potência (a região não existe em MW);
- são **purínicos** (C0 casa o padrão de anel com 2 N), ou seja, estão na classe
  que carrega a potência real;
- Tanimoto máximo contra toda a base real: 0.180–0.286 para os tieno-diona,
  contra 0.485–0.578 dos análogos gerados sobre scaffolds de alta potência.

Interpretação correta do Tanimoto 0.18-0.29: **não é novidade**, é **baixa
similaridade com o que já foi medido**. Significa "esta região do espaço químico
não foi explorada". Não significa "vai funcionar", nem "é patenteável" — a busca
por similaridade não cobre patentes Markush.

## Lição de método (vai para o vault)

Duas leituras do mesmo dado se contradizendo é sinal de que uma delas é artefato.
Nesse caso a errada era a minha, e a resolveu a correlação formal com covariáveis,
não a tabela bonita. Regra: **antes de afirmar tendência a partir de bins, rodar
a correlação nos dados brutos e a regressão com a variável de confusão.**

Segundo bug na mesma sessão: minha variável `p` foi sobrescrita por um loop, e o
script imprimiu "o efeito sobrevive" quando a condição era o contrário. Verificação
de saída deve usar a variável recomputada no ponto de uso, nunca uma reutilizada.
