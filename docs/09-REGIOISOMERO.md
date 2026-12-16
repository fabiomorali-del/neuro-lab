# O erro que anulava o design: regioisomero errado

Escrito em 2026-12-16, depois da suite de falsificacao (docs/08). Este documento
registra o defeito central do projeto, como ele foi encontrado e o que sobrou.

## Como foi encontrado

Depois de T6b mostrar que a densidade ordena mesmo na faixa baixa (AUC 0,769),
a pergunta natural era: por que os 78 desenhados pontuam maxT 0,283 enquanto
ativos reais do mesmo nucleo pontuam 0,745?

Medi o nucleo: `tieno[3,2-d]pirimidina-4-amino` como SMARTS `c1ncc2ccsc2n1`.
Primeira tentativa devolveu **zero em todos os alvos** — inclusive na propria
referencia. Isso e' falha de controle positivo: o SMARTS nao casava nem com a
molecula de onde foi derivado. Corrigido o SMARTS, o nucleo casa e aparece em
**39 ativos A2A reais** (10 em D2, 0 em A1/CA II/5-HT2A/Trombina).

## O defeito

Dos 39 ativos A2A reais com o nucleo:

| padrao de substituicao | quantos |
|---|---|
| morfolina ligada direto no C4 do anel | **0** |
| NH2 aromatico no C4 (4-amino) | **38** |
| CH2-amina (c-C-N) no C6 do tiofeno | **25** |

O template de `lab/design.py` e' 2-aril-4-**morfolino**-tieno[3,2-d]pirimidina —
morfolina direto no C4, tiofeno vazio. Dos 39 ativos reais, **nenhum** usa esse
regioisomero. Os ativos usam 4-**amino** (NH2) com a amina pendurada em C6 via
CH2.

Comparacao direta (mesma referencia de 1500 ativos A2A):

| molecula | maxT |
|---|---|
| referencia do design.py (4-morfolino) | **0,288** |
| ativo real 4-NH2 / 6-CH2-morfolina | **0,820** |
| ativo real 4-NH2 / 6-CH2-pirrolidina | **0,854** |

O design nao estava "no manifold errado" por ser criativo demais. Estava no
regioisomero errado. Nao era novidade: era outro composto.

## A serie corrigida (v2)

`lab/design_v2.py` reconstroi sobre o regioisomero real: 4-amino-2-aril-6-(CH2-NR2).
Controles antes de qualquer output:

1. o builder reconstroi literalmente o ativo real `Nc1nc(-c2ccco2)nc2sc(CN3CCOCC3)cc12`
   (comparacao de SMILES canonico, assert);
2. cada molecula gerada casa 4-NH2 **e** 6-CH2-N;
3. 126 gerados, 0 falhas de montagem.

distribuicao de maxT contra 1500 ativos A2A reais:

| serie | n | p10 | p50 | p90 | max |
|---|---|---|---|---|---|
| v2 (regioisomero correto) | 126 | 0,524 | **0,645** | 0,822 | 1,000 |
| v1 (regioisomero errado) | 78 | 0,197 | 0,248 | 0,322 | 0,375 |
| ativos reais do mesmo nucleo (LOO) | 39 | 0,668 | 0,745 | — | 0,978 |

A v2 cai dentro da faixa onde a curva de docs/08 tem potencia:

| faixa maxT | n | % | P(ativo) medido na curva |
|---|---|---|---|
| <0,35 | 0 | 0,0% | ~4% |
| 0,35-0,55 | 19 | 15,1% | ~15% |
| 0,55-0,70 | 68 | 54,0% | 55-65% |
| 0,70-0,80 | 22 | 17,5% | 85-90% |
| ≥0,80 | 17 | 13,5% | >90% |

## Validacao de que o template e' o certo

Quatro moleculas da v2 tem maxT **1,000** — identidade com ativo real. Consulta
por InChIKey exato no ChEMBL: **todas as quatro estao registradas**, com IDs
consecutivos (CHEMBL3222068, CHEMBL3222061, CHEMBL3222109, CHEMBL3217864). Estar
em serie ChEMBL consecutiva significa que sao de um mesmo artigo/serie explorada.
Isso confirma que o regioisomero reconstruido e' o real, nao uma invencao.

## Os 13 candidatos nao registrados

`lab/candidates_v2.py` consultou InChIKey exato e por conectividade (primeiros 14
chars) para todos os 20 com maxT ≥ 0,75. Treze nao tem registro em ChEMBL e nao tem
flag (logP>4,5, TPSA<40).

**Conferencia em segundo banco (PubChem, por InChIKey):** dos 13, **12 seguem sem
registro**; 1 aparece — `furan-2-il/piperidina`, maxT 0,837, CID **143976371**.
Os 4 conhecidos (maxT 1,000) todos tem CID (45278867, 45278533, 45278700,
45278538) — o que confirma de novo o template. Ou seja: dos 13, o numero real de
"nao registrados em ChEMBL nem PubChem" e' **12**, nao 13.

| formula | MW | logP | TPSA | maxT | C2 / amina | PubChem |
|---|---|---|---|---|---|---|
| C18H15F2N5S | 371,4 | 3,65 | 78,8 | **0,900** | 3-CN-fenil / 3,3-diF-pirrolidina | sem |
| C14H14N4OS2 | 318,4 | 3,04 | 68,2 | 0,878 | furan-2-il / tiazolidina | sem |
| C14H14N4OS | 286,4 | 2,74 | 68,2 | 0,854 | furan-2-il / azetidina | sem |
| C17H15N5S | 321,4 | 3,02 | 78,8 | 0,852 | 3-CN-fenil / azetidina | sem |
| C16H18N4OS | 314,4 | 3,52 | 68,2 | 0,837 | furan-2-il / piperidina | **CID 143976371** |
| C19H19N5S | 349,5 | 3,80 | 78,8 | 0,836 | 3-CN-fenil / piperidina | sem |
| C19H17F2N5S | 385,4 | 4,04 | 78,8 | 0,823 | 4-CN-fenil / 4,4-diF-piperidina | sem |
| C19H20N6S | 364,5 | 2,56 | 82,1 | 0,821 | 3-CN-fenil / N-Me-piperazina | sem |
| C16H19N5OS | 329,4 | 2,28 | 71,4 | 0,820 | furan-2-il / N-Me-piperazina | sem |
| C18H17N5OS | 351,4 | 2,64 | 88,1 | 0,800 | 4-CN-fenil / morfolina | sem |
| C17H15N5S2 | 353,5 | 3,32 | 78,8 | 0,776 | 3-CN-fenil / tiazolidina | sem |
| C18H18F2N4S | 360,4 | 4,17 | 55,0 | 0,770 | fenil / 4,4-diF-piperidina | sem |
| C15H15F2N5OS | 351,4 | 3,16 | 81,1 | 0,750 | isoxazol-5-il / 4,4-diF-piperidina | sem |

SMILES do primeiro (o de maior densidade):

`N#Cc1cccc(-c2nc(N)c3cc(CN4CCC(F)(F)C4)sc3n2)c1`

C18H15F2N5S, MW 371,4 — InChIKey `IRMFOOYBLDSFRM-UHFFFAOYSA-N` (calculado com RDKit;
o JSON em `results/candidates_v2.json` guarda as chaves de todos os 13).

## O que isto NAO e'

- nao e' predicao de afinidade: maxT mede posicao na curva, nao Ki;
- "nao registrado no ChEMBL" nao e' novidade quimica — e' ausencia naquele banco;
- nao ha' sintese, nem proposta de sintese nova: a rota de docs/06 faz 4-morfolino
  em C4; a serie v2 tem 4-NH2 e CH2 no C6, o que exige rota diferente (o C6 do
  tiofeno e' posicao que a rota de 4 etapas nao funcionaliza);
- nao ha' teste de estabilidade, solubilidade, permeabilidade, hERG ou toxicidade.
  A flag "sem flag" significa apenas logP<=4,5 e TPSA>=40.

**Nao sintetize nem ingira nenhum composto descrito aqui. As estruturas tem
propriedades calculadas e toxicidade desconhecida — nenhuma predicao de atividade
foi feita.**

## Leitura honesta do conjunto

O achado deste projeto nao e' uma molecula. E' que o criterio de novidade
(dissimilaridade) e o template de design (regioisomero) compartilhavam o mesmo
defeito de fundo: **foram escolhidos por raciocinio sobre a classe, sem confronto
com a classe**. A dissimilaridade premiava o que a classe nao faz; o template usava
uma posicao que a classe nao usa. Nenhum dos dois erros era detectavel por
inspecao — os dois apareceram ao medir contra os 39 ativos reais.

A serie v2 e' o que sobra quando o desenho passa a ser ancorado nos ativos:
126 compostos na faixa onde a curva tem potencia, 4 deles identicos a ativos
reais registrados (validando o template), 13 densos e nao registrados.

---

# A cadeia v1 -> v4: cada versao medida contra os ativos

Depois de achar o regioisomero errado, o proximo passo nao era "escolher o template
certo", era **medir cada hipotese de template contra os 39 ativos reais**. Foi o que
fiz. Quatro versoes, todas com controle de reconstrucao antes de gerar.

| versao | template | n | p10 | p50 | p90 | max |
|---|---|---|---|---|---|---|
| v1 | 4-**morfolino**, tiofeno vazio | 78 | 0,197 | **0,248** | 0,322 | 0,375 |
| v3 | 4-NH2, tiofeno vazio | 23 | 0,314 | **0,393** | 0,539 | 0,585 |
| v2 | 4-NH2 + 6-**CH2-N** | 126 | 0,524 | **0,645** | 0,822 | 1,000 |
| **v4** | 4-NH2 + 6-**CH2-aril** | 196 | 0,504 | **0,654** | 0,814 | 1,000 |

Referencia: ativos reais do mesmo nucleo, maxT LOO p50 **0,745**.

## O que cada degrau ensinou

**v1 -> v3: o NH2 em C4 vale +0,145 de densidade.** Sair da morfolina direta e
colocar NH2 (o que 38 de 39 ativos fazem) levou a mediana de 0,248 para 0,393. Mas
0,393 ainda esta na faixa onde P(ativo) ~15%.

**v3 -> v2: o substituinte em C6 vale mais que o NH2.** Dos 39 ativos, **0 tem o C6
do tiofeno vazio**. Deixar o C6 com H derruba a densidade; qualquer substituinte em
C6 sobe. Com CH2-N: mediana 0,645.

**v2 -> v4: o padrao majoritario nao e' CH2-amina, e' CH2-aril.** Contagem nos 39
ativos, por tipo de C6:

| C6 | quantos |
|---|---|
| CH2-aril (benzil ou similar) | **34** |
| CH2-N (morfolina/pirrolidina) | 4 |
| vazio (C6-H) | **0** |

A v2 forcou em todas as 126 moleculas um padrao que so' 4 dos 39 ativos usam. A v4
usa o padrao de 34 de 39. A mediana e' quase a mesma (0,645 vs 0,654) mas a v4 tem
**amostra 55% maior na faixa alta** e 6 moleculas que sao literalmente ativos reais.

## Por que a v4 e' a serie certa

- **6 das 196 sao ativos reais** dos 1500 (maxT 1,000). Nao e' falha: e' o controle
  positivo de que a serie toca a classe. O template reconstroi o ativo
  `Nc1nc(-c2ccccc2)nc2sc(Cc3ccccc3)cc12` exatamente.
- 41,8% da serie cai em maxT >= 0,70 (faixa P(ativo) 85-90%).
- 11,7% cai em maxT >= 0,80 (faixa P(ativo) >90%).
- **0 de 196** cai abaixo de 0,35 (a faixa onde a curva diz ~4%).

distribuicao completa:

| faixa maxT | n | % | P(ativo) medido |
|---|---|---|---|
| <0,35 | 0 | 0,0% | ~4% |
| 0,35-0,55 | 47 | 24,0% | ~15% |
| 0,55-0,70 | 67 | 34,2% | 55-65% |
| 0,70-0,80 | 59 | 30,1% | 85-90% |
| ≥0,80 | 23 | 11,7% | >90% |

## Os 24 análogos densos sem registro

`lab/design_v4.py` -> `results/series_v4.json` (196) -> `results/candidates_v4.json`.
Filtro: maxT >= 0,75, nao e' ativo real, logP <= 4,5. Depois, consulta InChIKey no
ChEMBL **e** no PubChem. **24 de 25 seguem sem registro nos dois bancos** (1 tem
CID 45275074).

Os de maior densidade:

| formula | MW | logP | TPSA | maxT | C2 / CH2-aril |
|---|---|---|---|---|---|
| C21H13N5S | 367,4 | 4,27 | 99,4 | **0,896** | 3-CN-fenil / 3-CN-benzil |
| C20H14N4S | 342,4 | 4,40 | 75,6 | 0,878 | fenil / 3-CN-benzil |
| C21H13N5S | 367,4 | 4,27 | 99,4 | 0,878 | 3-CN-fenil / 4-CN-benzil |
| C16H12N6S | 342,4 | 2,72 | 91,7 | 0,851 | pyrazin-2-il / 3-piridil-metil |
| C21H16N4OS | 372,5 | 4,41 | 84,8 | 0,825 | 4-CN-fenil / 2-OMe-benzil |
| C15H11N5OS | 305,3 | 2,91 | 91,7 | 0,816 | oxazol-5-il / 3-piridil-metil |
| C16H11ClN4OS | 342,8 | 4,17 | 77,8 | 0,796 | oxazol-5-il / 4-Cl-benzil |
| C17H12ClN5S | 353,8 | 3,97 | 78,8 | 0,796 | pyrazin-2-il / 4-Cl-benzil |
| C18H14N4S | 318,4 | 3,93 | 78,8 | 0,795 | fenil / 3-piridil-metil |
| C16H11FN4OS | 342,3 | 3,66 | 77,8 | 0,796 | oxazol-5-il / 4-F-benzil |

SMILES do mais denso:

`N#Cc1cccc(Cc2cc3c(N)nc(-c4cccc(C#N)c4)nc3s2)c1`

C21H13N5S, MW 367,4 — InChIKey `GUIXBROKSIMNEP-UHFFFAOYSA-N`.

## Honestidade sobre o que sao esses 24

Nao sao quimiotipos novos. Sao **análogos de substituinte** de uma classe conhecida:
mesmo nucleo tieno[3,2-d]pirimidina, 4-NH2, 6-CH2-aril, com variacao nos dois aneis
terminais. A novidade e' combinatoria — aquela combinacao especifica de C2 e C6 nao
esta publicada nos dois bancos consultados.

A probabilidade de serem ativos A2A e' alta, porque caem na faixa onde 85-90% dos
compostos reais daquela faixa sao ativos. Mas isso e' **posicao na curva**, nao
medicao de afinidade. Nenhum foi ensaiado.

E o limite que isso impoe: se o objetivo for "quimica nova", 24 análogos de
substituinte de uma classe de 2013 nao e' isso. Se o objetivo for "candidato com
probabilidade alta de ser ativo e nao publicado", a serie v4 e' exatamente isso, e
e' verificavel — qualquer um pode reproduzir os maxT e as consultas de registro.

**Nao sintetize nem ingira nenhum composto descrito aqui. As estruturas tem
propriedades calculadas e toxicidade desconhecida — nenhuma predicao de atividade
foi feita.**
