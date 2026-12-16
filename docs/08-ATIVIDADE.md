# 08 — O teste que faltava: P(ativo | maxT)

Data: 2026-12-16. Substitui a decisao por oraculo (Laya) por medicao direta.

## Por que este teste

Tudo ate aqui media **onde** um composto esta (regiao esparsa, maxT baixo) sem
dizer **o que mora la**. "Margem de design em alvos de cauda" era vocabulario
vazio: ninguem havia medido se um composto parecido com ativos reais tem mais ou
menos chance de ser ativo.

A resposta decide o programa inteiro:

- se P(ativo) sobe com maxT, regiao esparsa e' onde estao os **inativos** e o eixo
  "novidade por dissimilaridade" e' um gerador de fracassos;
- se P(ativo) cai com maxT, novidade quimica e' vantagem e ha achado;
- se P(ativo) e' plano, maxT nao informa nada e a metrica morre.

## Desenho

Para cada um dos 11 alvos, direto do ChEMBL:

- **ATIVO**: `standard_type=Ki`, `standard_units=nM`, `standard_value <= 100`
- **INATIVO**: `standard_type=Ki`, `standard_units=nM`, `standard_value >= 10000`

n casado por classe (400/400 quando o alvo permitir), base rate **exatamente
0,500** por construcao. Sem isso, "P(ativo)" so' refletiria a proporcao de
ativos no conjunto, que varia 0,5 (Nav1.7) a 11,1 (D2) na fonte.

maxT = Morgan2 (2048 bits), maximo de Tanimoto contra o conjunto de ativos.
Inativos sao medidos contra ativos; ativos contra os demais ativos (self fora).

Resultados: `results/activity_by_tanimoto.json` e `.txt`.

## Resultado

| alvo | n/classe | AUC_mol | AUC_scaf | AUC_rand |
|---|---|---|---|---|
| A2A | 400 | 0,915 | 0,199 | 0,462 |
| A1 | 260 | 0,978 | 0,381 | 0,526 |
| D2 | 232 | 0,703 | 0,166 | 0,470 |
| D3 | 100 | 0,913 | 0,235 | 0,532 |
| Mu | 400 | 0,840 | 0,200 | 0,525 |
| Trombina | 400 | 0,961 | 0,253 | 0,513 |
| VEGFR2 | 127 | 0,861 | 0,224 | 0,473 |
| EGFR | 71 | 0,945 | 0,225 | 0,587 |
| AChE | 269 | 0,940 | 0,305 | 0,401 |
| CA II | 400 | 0,883 | 0,236 | 0,493 |
| Nav1.7 | 104 | 0,942 | 0,327 | 0,514 |

**AUC_mol mediana 0,915; 11 de 11 alvos acima de 0,55; 0 de 11 abaixo de 0,45.**
Controle aleatorio mediana 0,513 — a amostragem nao esta enviesada.

Curva de A2A (a que interessa para os finalistas):

| maxT | n | P(ativo) |
|---|---|---|
| < 0,20 | 22 | **0,045** |
| 0,20-0,30 | 150 | **0,067** |
| 0,30-0,40 | 119 | 0,118 |
| 0,40-0,50 | 94 | 0,287 |
| 0,50-0,60 | 92 | 0,620 |
| 0,60-0,70 | 159 | 0,836 |
| >= 0,70 | 164 | 0,963 |

Monotonica, sem inversao, em todos os 11 alvos.

## Onde os finalistas caem

| finalista | maxT | faixa | P(ativo) na faixa |
|---|---|---|---|
| oxadiazol / 3-Me-morfolina | 0,200 | 0,20-0,30 | **0,067** |
| tiazol-2-il / 3-oxa-8-aza | 0,212 | 0,20-0,30 | **0,067** |
| isoxazol-5-il / 3-oxa-8-aza | 0,224 | 0,20-0,30 | **0,067** |

Contra base rate 0,500: a faixa onde os finalistas vivem e' **7,5x enriquecida
em INATIVOS**.

## Correcao 5: o AUC_scaf 0,235 era artefato meu

O primeiro calculo do eixo de scaffold deu mediana **0,235** (abaixo de 0,5, ou
seja, "scaffold novo prediz inativo") — resultado que teria virado conclusao se eu
nao tivesse estranhado. O desenho estava assimetrico: os ativos tinham o proprio
scaffold removido da referencia (self-exclusion) e os inativos nao. Como 88,8% dos
scaffolds sao singletons, remover o proprio scaffold de um ativo **garante** que
ele nao encontre nada parecido; os inativos nunca perdem o melhor match.

Teste simetrico (50% dos ativos como referencia; os outros 50% + inativos como
query, nenhum self-exclusion):

| alvo | AUC_scaf_sim | AUC_mol_sim |
|---|---|---|
| A2A | 0,874 | 0,916 |
| A1 | 0,914 | 0,970 |
| D2 | 0,725 | 0,785 |
| D3 | 0,814 | 0,881 |
| Mu | 0,873 | 0,886 |
| Trombina | 0,906 | 0,971 |
| VEGFR2 | 0,878 | 0,860 |
| EGFR | 0,969 | 0,969 |
| AChE | 0,859 | 0,924 |
| CA II | 0,713 | 0,896 |
| Nav1.7 | 0,855 | 0,934 |

**mediana AUC_scaf_sim 0,873** (nao 0,235). Os dois eixos concordam: molecula e
scaffold carregam a mesma informacao. O 0,235 era o meu desenho, nao a quimica.

## Correcao 6: controle de tamanho molecular

Inativos reais sao menores que ativos em varios alvos (VEGFR2 +221,9 Da;
EGFR +207,6; Nav1.7 +210,3). Inativo pequeno tem maxT baixo **por tamanho**, nao
por quimica. Pareando ativos e inativos por MW +-25 Da (greedy), com a referencia
de ativos independente dos pares:

| alvo | n pares | AUC_mol pareado |
|---|---|---|
| A2A | 628 | 0,869 |
| A1 | 186 | 0,957 |
| D2 | 230 | 0,789 |
| D3 | 99 | 0,851 |
| Mu | 424 | 0,867 |
| Trombina | 862 | 0,953 |
| VEGFR2 | 65 | 0,631 |
| AChE | 153 | 0,832 |
| CA II | 978 | 0,824 |
| Nav1.7 | 54 | 0,810 |
| EGFR | — | PULADO (so 20 pares) |

**mediana pareada 0,841** contra 0,915 nao pareada. O tamanho explica ~8% do
sinal; a quimica explica o resto. 10 de 10 alvos acima de 0,55.

## Veredito

**A dissimilaridade aos ativos conhecidos nao e' margem de design: e' o eixo do
fracasso.** A curva P(ativo | maxT) e' monotonica e sobe forte em 11 de 11 alvos,
6 familias, com controle aleatorio limpo e sobrevive ao pareamento por tamanho.

O unico eixo que este programa tinha ("novidade aparente por baixa similaridade")
esta medido como **anti-preditivo**: quanto mais "novo" o composto, menor a chance
de ser ativo. Os finalistas nao estao na fronteira do desconhecido — estao na
faixa onde 93,3% das moleculas sao inativas.

Isto nao e' "os finalistas sao ruins". E' mais forte: **o criterio que os
selecionou e' o criterio errado**, e isso vale para qualquer programa futuro que
use dissimilaridade como proxy de novidade.

## O que sobrevive

- AUC_mol ~0,92 e' um **classificador de atividade** de primeira linha, barato
  (Morgan2 + max) e reproduzivel. Como metrica de *priorizacao de acertos* serve;
  como metrica de *novidade* serve ao contrario do pretendido.
- A pergunta certa deixa de ser "quao diferente dos ativos conhecidos" e passa a
  ser "quao bem a molecula ocupa a regiao onde P(ativo) e' alto" — ou seja,
  **maxT alto com substituicoes novas**, nao maxT baixo.
- Alvos onde a curva sobe mais devagar (D2 0,703; AChE 0,940 com P=0,051 em
  <.20) sao os de quimica mais fragmentada; D3 manteve 0,913 com n=100.

## Falsificabilidade

- Se um unico finalista for ensaiado e tiver Ki < 1 uM em A2A, este veredito
  esta errado para ele — e a curva diria que a probabilidade disso e' ~7% com
  inativos de Ki>=10 uM como comparacao (nao e' probabilidade de hit real, e' a
  fracao da faixa).
- Se maxT alto com **substituicoes novas** nao superar maxT baixo em taxa de
  acerto num conjunto de teste, a leitura "novo + denso" tambem cai.
- Se o pareamento por MW for refeito com criterio mais duro (+-10 Da) e a AUC
  colapsar para ~0,5, o sinal e' tamanho, nao quimica. Nao testado ainda.

## Nao feito

- Nenhuma sintese. Nenhuma predicao de afinidade. Nenhuma afirmacao de novidade.
- 4o finalista (tiazol-5-il / 3-Me-morfolina, maxT 0,192) nao entrou na tabela
  por estar abaixo da faixa medida com amostra; o SMILES esta em docs/04.
