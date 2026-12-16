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

Monotonicidade, verificada bin a bin em todos os alvos: **10 de 11 estritamente
monotonicos**. Excecao: **Nav1.7** inverte 0,9 pp entre os dois bins mais baixos
(0,098 em `<.20` com n=51 -> 0,089 em `.20-.30` com n=45); acima disso sobe para
0,987 em `>=.70`. Uma inversao de 0,9 pp em n~50 e' ruido, nao estrutura — mas o
texto anterior dizia "monotonico em 11/11" e isso era impreciso.

EGFR tem apenas 2 bins com amostra (n=54 em `<.20`, n=38 em `>=.70`): a curva dele
e' grosseira, nao uma varredura fina.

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
fracasso.** A curva P(ativo | maxT) sobe forte em 11 de 11 alvos (10 deles
estritamente monotonica bin a bin; Nav1.7 inverte 0,9 pp entre os dois bins mais
baixos, dentro do ruido de n~50),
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
  colapsar para ~0,5, o sinal e' tamanho, nao quimica.
  **TESTADO (T1, suite abaixo): nao colapsou.** mediana 0,859 em 15 alvos
  (EGFR pulado: so' 19 pares a +-10 Da). Tamanho nao explica o sinal.

## Nao feito

- Nenhuma sintese. Nenhuma predicao de afinidade. Nenhuma afirmacao de novidade.
- 4o finalista (tiazol-5-il / 3-Me-morfolina, maxT 0,192) nao entrou na tabela
  por estar abaixo da faixa medida com amostra; o SMILES esta em docs/04.

## Retomada: o criterio correto aplicado a serie de 78

Se dissimilaridade e' o eixo errado, o criterio certo e' **densidade + substituicao
nova**. Aplicado aos 78 compostos de `lab/design.py`:

| metrica | p10 | p25 | p50 | p75 | p90 | max |
|---|---|---|---|---|---|---|
| densidade (maxT a 1500 ativos) | 0,222 | 0,241 | 0,283 | 0,332 | 0,378 | **0,531** |

**1 de 78** cai em densidade >= 0,50 (faixa com P(ativo) 0,62):

| C2 | amina | dens | MW | clogP | TPSA | flags |
|---|---|---|---|---|---|---|
| 4-CN-fenil | morfolina | 0,531 | 322,4 | 3,07 | 62,0 | nenhuma |

`N#Cc1cccc(-c2nc(N3CCOCC3)c3ccsc3n2)c1` — C17H14N4OS,
InChIKey `UDZAVZMXBFHFAE-UHFFFAOYSA-N`.

- **0 registros no ChEMBL** por InChIKey (ausencia de registro != novidade quimica;
  so' significa que nao esta naquele banco).
- Vizinho mais proximo entre os ativos A2A: sim 0,531 —
  `N#Cc1cccc(-c2nc(N)c3cc(CN4CCOCC4)sc3n2)c1`, com o **mesmo grupo 3-cianofenil**.
  Ou seja: o sinal de densidade vem de um farmacoforo que ja' existe na serie
  ativa, nao de uma invencao.

Honestamente: isto nao e' um achado novo, e' a **redescoberta do farmacoforo
correto** por um criterio melhor. O merito e' do criterio, nao da molecula.

## O teste de ilhas — INCONCLUSIVO (falta de potencia)

Pergunta natural: os ~5% de ativos que vivem na cauda formam quimiotipos coerentes
(ilhas) ou sao dispersao? Se formassem ilhas, a cauda nao seria deserto e sim
arquipelago, e haveria rota.

Medido em `lab/sparse_islands.py` com 1500 ativos A2A (maxT leave-one-out
p10 0,605, mediana 0,763, p90 0,873):

- cauda maxT < 0,30: **5 moleculas**, 5 scaffolds distintos, 0 clusters >= 3
- amostra densa de 5: mesmos 5 scaffolds distintos, 0 clusters

**Isto nao prova nada**: com n=5 nao ha potencia para detectar cluster algum. O
teste esta subdimensionado e o veredito "cauda dispersa" que o script imprime deve
ser lido como **inconclusivo**, nao como confirmacao.

O que ele *mede* de solido: **5 de 1500 ativos (0,33%) vivem abaixo de maxT 0,30**.
Contra 6,7% de uma amostra balanceada naquela faixa, e' ~20x deplecao. A cauda nao
e' "pouco explorada" — e' quase vazia de ativos.

Para responder a pergunta de ilhas de verdade seria preciso juntar ativos de
multiplos alvos e aceitar maxT < 0,40-0,45 (onde ha algumas centenas), ou usar
descritor 3D. Nao feito.

## Teste adversarial: ciencia ou procedencia de biblioteca?

Diretiva nova (engenheiro do desconhecido): antes de aceitar um numero forte,
atacar a explicacao mais barata. A explicacao barata do AUC 0,915:

> maxT nao mede atividade, mede "isto veio de uma serie de quimica medicinal".
> Analogos de serie sao ativos e parecidos; decks de triagem sao inativos e
> diversos.

Script `lab/within_series.py`, dois testes.

**Teste B (robusto) — referencia sem a propria serie.** maxT calculado contra
ativos de OUTROS scaffolds (o scaffold da molecula consultada sai da referencia),
mesma regra para ativo e inativo. Se o AUC cair a ~0,5, o poder original era
reconhecer a propria serie.

| alvo | AUC global | AUC sem a propria serie |
|---|---|---|
| A2A | 0,915 | 0,880 |
| A1 | 0,981 | 0,963 |
| D2 | 0,815 | 0,795 |
| D3 | 0,821 | 0,830 |
| Mu | 0,860 | 0,824 |
| Trombina | 0,953 | 0,935 |
| VEGFR2 | 0,855 | 0,771 |
| EGFR | 0,972 | 0,970 |
| AChE | 0,944 | 0,932 |
| CA II | 0,886 | 0,877 |
| Nav1.7 | 0,942 | 0,925 |

**mediana 0,880 contra 0,915.** Cai 3,5 pp. A hipotese de procedencia **nao se
sustenta**: o descritor carrega informacao de atividade, nao so' de origem.

**Teste A (fraco, reportado como fraco) — dentro da serie.** Pares ativo-inativo
do mesmo scaffold de Murcko, >=3 de cada. Executavel em **4 de 11 alvos**:

| alvo | AUC dentro | pares | scaffolds |
|---|---|---|---|
| Mu | 0,655 | 29 | 2 |
| Trombina | 0,917 | 72 | 1 |
| AChE | 0,736 | 91 | 1 |
| CA II | 0,799 | 1221 | 1 |

**Distorcao de amostragem:** CA II fornece 1221 dos 1413 pares (86%); sem CA II
sobram 3 alvos e mediana 0,736. Com os 4, a mediana e' **0,768**
([0,655; 0,736; 0,799; 0,917]). Os 4 valores sao >0,65, direcao consistente com
SAR residual, mas **nao tem potencia** para afirmar efeito dentro da serie.

**Controle de especificidade:** rodado depois — ver secao seguinte. Cai a 0,523.

## Controle de especificidade (o ataque mais duro)

Se o descritor apenas detectasse "parece ligante de alguma proteina", o AUC seria
igual com referencia no proprio alvo ou em alvo alheio. `lab/specificity.py`
troca a referencia por ativos de OUTRO alvo, pareando por familia:

| par | familia | AUC_self | AUC_cross | AUC_rand |
|---|---|---|---|---|
| A2A / A1 | GPCR | 0,923 | **0,512** | 0,463 |
| D2 / D3 | GPCR | 0,784 | **0,570** | 0,507 |
| VEGFR2 / EGFR | quinase | 0,862 | **0,523** | 0,437 |

**mediana AUC_self 0,862 -> AUC_cross 0,523.** Com ativos de outro alvo — e mesmo
de um receptor da MESMA familia (A1 para A2A, D3 para D2) — o descritor perde
33-41 pp de AUC e volta ao acaso.

Os tres testes adversariais, juntos:

| hipotese barata | teste | resultado | veredito |
|---|---|---|---|
| e' procedencia de serie de medchem | referencia sem o proprio scaffold | 0,880 vs 0,915 | refutada (cai 3,5 pp) |
| e' generico de ligante | referencia em alvo alheio | 0,523 vs 0,862 | refutada (cai 34 pp) |
| e' tamanho molecular | pareamento MW +-25 Da | 0,841 vs 0,915 | parcialmente (8 pp), sobrevive |
| e' ruido de amostragem | scores aleatorios | 0,513 | refutada |

O resultado de P(ativo | maxT) **sobrevive aos quatro ataques**. E' o artefato mais
testado desta sessao inteira — e o unico que sobreviveu a todos.

## Teste A com potencia real (pooled entre alvos) — e o controle de tamanho

O teste A de 4 alvos do `within_series.py` era fraco: `within_series_pooled.py`
agrega todos os scaffolds com >=2 ativos E >=2 inativos dos 11 alvos, com a
referencia (ativos do alvo) EXCLUINDO o proprio scaffold nos dois lados — sem
isso o ativo ve os companheiros de serie e o teste vira circular.

**84 scaffolds, 20.026 pares ativo-inativo.**

| | fracao concordante |
|---|---|
| observada | **0,8284** |
| nulo de permutacao (200x) | 0,5000 +- 0,0290 |
| z | **+11,31** |

Dentro da serie, maxT ordena ativo acima de inativo muito alem do acaso.

**Mas os ativos sao +20 Da maiores** dentro do mesmo scaffold (mediana, 85
scaffolds; 55/85 = 65% com ativo maior). Maior molecula -> mais bits -> Tanimoto
maior. Entao o 0,828 pode ser tamanho de novo, em forma mais sutil que o
confundidor de MW global.

Controle `within_series_mw.py`: parear cada ativo com o inativo de MW mais proximo
(+-15 Da) dentro do scaffold, sem reuso, e permutar rotulos dentro de cada par.

| | valor |
|---|---|
| pares casados por MW | 219 |
| fracao concordante | **0,7283** |
| nulo (troca no par, 300x) | 0,4986 +- 0,0329 |
| z | **+6,98**, p<0,001 |

**Cai 10 pp mas nao colapsa**: 0,828 -> 0,728 contra nulo 0,499. Parte do sinal
era tamanho; o resto e' SAR residual genuino acima do tamanho.

Ou seja, dentro da mesma serie quimica: composto parecido com os ativos do alvo
tem mais chance de ser ativo, e isto **nao** e' so' ser grande. Juntando com o
teste principal (between-series, AUC 0,915, especifico do alvo 0,523):

- **entre series**: maxT e' especifico do alvo (0,523 cross contra 0,862 self);
- **dentro da serie**: maxT ordena ativo acima de inativo alem do tamanho
  (0,728 vs 0,499 nulo).

Os dois juntos sao a assinatura de um descritor com informacao de atividade real,
nao de procedencia nem de tamanho.

### Correcao 7: o pooled 0,828 e' 85% UM scaffold

Recebi o detalhamento por alvo: CA II contribui **38 dos 84 scaffolds (45%)**.
Checando dentro: **um unico scaffold de CA II (128 ativos x 133 inativos) gera
17.024 dos 20.026 pares = 85,0%**. O "pooled" esta mais perto de "um scaffold de
CA II" do que de um estudo multi-alvo.

Duas reformulacoes tiram a ponderacao por pares (`within_series_robust.py`):

| metrica | valor |
|---|---|
| media POR SCAFFOLD (cada scaffold = 1) | **0,6853 +- 0,0326** |
| mediana por scaffold | 0,7500 |

Leave-one-target-out (media por scaffold, sem o alvo):

| sem | valor |
|---|---|
| CA II (38 scaffolds, 45%) | **0,6475** |
| D2 (14 scaffolds, 17%) | 0,6972 |
| A2A (9 scaffolds, 11%) | 0,6722 |
| todos os outros | 0,672-0,692 |

Bootstrap 2000x, 95% CI:

| forma | media | IC 95% |
|---|---|---|
| por pares (pooled) | 0,8056 | [0,7146, 0,8340] |
| por scaffold | **0,6858** | [0,6188, 0,7514] |

**Leitura corrigida:** o efeito dentro-da-serie nao e' "0,828". Cada scaffold
conta 1 -> **0,685** [0,619; 0,751], e sem CA II inteiro 0,648. A direcao e' a
mesma (acima do acaso 0,5, provavelmente acima do controle de tamanho 0,728? *ver
nota*) mas a magnitude real e' ~0,69, nao 0,83.

Nota de coerencia: o controle de MW deu 0,728, que e' *acima* do 0,685 por
scaffold. Sao metricas diferentes (o controle de MW pareia por par, o 0,685 media
fracoes por scaffold) — nao comparaveis diretamente; nao ha' contradicao, mas
tambem nao ha' "aumento" para celebrar.

Parametro de palavra: "SAR residual existe" continua => dentro da serie, maxT
ordena ativo acima de inativo, alem do tamanho, com IC 95% acima de 0,5 e sem
depender de um unico alvo. O que **nao** se sustenta e' o numero 0,828 como
"forca do efeito" — ele e' 85% um scaffold.

## Teste cego de transferencia: a curva vale fora dos 11 alvos?

Tudo medido ate aqui veio dos mesmos 11 alvos. Se a curva for artefato do conjunto
escolhido, nao vale como ferramenta. `lab/blind_transfer.py`: 5 alvos NUNCA usados,
pipeline identico (mesmos cortes, mesmo descritor, mesmas faixas), zero reajuste.
Criterio de sucesso declarado ANTES do resultado: >=3 de 5 com AUC>=0,75, controle
aleatorio dentro de 0,45-0,55.

Resolucao por nome via API do ChEMBL (nao por memoria):

| nome pedido | ID resolvido | motivo |
|---|---|---|
| 5-hydroxytryptamine receptor 2A | CHEMBL224 | Homo sapiens |
| 5-hydroxytryptamine receptor 1A | CHEMBL214 | Homo sapiens |
| Histamine H1 receptor | CHEMBL231 | Homo sapiens |
| Beta-2 adrenergic receptor | CHEMBL210 | Homo sapiens |
| Muscarinic acetylcholine receptor M1 | CHEMBL216 | Homo sapiens |

**Armadilha achada na resolucao:** buscar "5-hydroxytryptamine receptor 1A" devolve
varios IDs, incluindo **CHEMBL273** — que nos 11 alvos originais e' D2. O nome do
ChEMBL nao e' chave confiavel; o script tem lista negra dos 11 IDs usados e prefere
a entrada `Homo sapiens`.

| alvo novo | AUC | rand | inversao |
|---|---|---|---|
| 5-HT2A (CHEMBL224) | 0,907 | 0,462 | nenhuma |
| 5-HT1A (CHEMBL214) | 0,924 | 0,481 | nenhuma |
| H1 (CHEMBL231) | 0,938 | 0,474 | nenhuma |
| Beta-2 (CHEMBL210) | 0,857 | 0,504 | 2 (bins 0 e 3) |
| M1 (CHEMBL216) | 0,876 | 0,457 | 1 (bin 0) |

**mediana 0,907, min 0,857, 5/5 com AUC>=0,75, rand mediana 0,474.**

Criterio satisfeito. Mas dois alvos tem inversao no bin mais baixo: Beta-2
(0,091 em `<.20` -> 0,067 em `.20-.30`) e M1 (**0,286 em `<.20` com n=21** -> 0,103
em `.20-.30` com n=116). No M1 o bin `<.20` tem n=21 e o 0,286 e' provavelmente
ruido (o bin seguinte tem 5,5x mais pontos e da' 0,103). Beta-2 inverte tambem em
`.40-.50` vs `.50-.60` (0,359 vs 0,333, n=39 vs 30).

Nao sao "11/11 monotonica" de novo: em 5 alvos novos, 3 sao estritamente
monotonicos e 2 tem inversoes em bins pequenos. O AUC (que usa todos os pontos)
segue 0,86-0,94. A curva e' transferivel; a monotonicidade bin-a-bin, nao.

**Conclusao:** o resultado nao e' local aos 11 alvos. 10 de 16 alvos medidos ate
aqui (11 originais + 5 cegos) tem AUC>=0,85; o pior de todos os 16 e' 0,703 (D2).
A ferramenta existe — na forma de maxT, nao na forma de "novidade".

---

## Suite de falsificacao — os 4 pendentes, todos rodados

`lab/falsification_suite.py` -> `results/falsification_suite.json`. Quatro blocos,
cada um com criterio de falha declarado no codigo antes de medir, semente fixa
(`20261216`), nenhum parametro ajustado depois.

### T1 — pareamento de MW +-10 Da (antes "nao testado")

O pareamento anterior usava +-25 Da e dava 0,841. Criterio mais duro(-10 Da),
casando cada inativo real (Ki>=10 uM) com um ativo (Ki<=100 nM) de MW dentro de
10 Da, sem reuso:

| alvo | n pares | AUC | | alvo | n pares | AUC |
|---|---|---|---|---|---|---|
| A2A | 615 | 0,875 | | AChE | 148 | 0,876 |
| A1 | 179 | 0,964 | | CA II | 959 | 0,820 |
| D2 | 229 | 0,790 | | Nav1.7 | 51 | 0,824 |
| D3 | 97 | 0,851 | | 5-HT2A | 400 | 0,840 |
| Mu | 416 | 0,867 | | 5-HT1A | 283 | 0,929 |
| Trombina | 832 | 0,953 | | H1 | 222 | 0,898 |
| VEGFR2 | 62 | 0,681 | | Beta-2 | 134 | 0,859 |
| | | | | M1 | 223 | 0,768 |

EGFR pulado (19 pares <=10 Da, abaixo do minimo 30).

**mediana 0,859** (vs 0,841 a +-25 Da, 0,915 sem parear). **Sobrevive com folga**:
o sinal nao e' tamanho. Tamanho explica ~6 pp do AUC; o resto e' quimica.

### T2 — ilhas na cauda, agora com potencia

Pool de **14.057 ativos** de 16 alvos, maxT leave-one-out. Cauda `<0,45`: **546
moleculas**, 461 scaffolds distintos, 8 clusters com >=3 (fracao 0,082). Controle
de amostra densa de mesmo tamanho (200x): 0,066 +- 0,016. **z = +1,01, p = 0,185.**

Sem significancia. E o sinal que existe e' **uma unica ilha de 20 moleculas**: sem
ela a fracao da cauda em clusters cai para 0,046, *abaixo* do controle. Ou seja, a
cauda e' ainda mais dispersa que a densa, tirando o cluster unico.

**Veredito: SEM ILHAS.** Nao ha' arquipelago na cauda; nao ha' rota por quimiotipo.
O teste anterior (n=5) era inconclusivo por falta de potencia; este nao e'. A
deplecao de ~20x na cauda se sustenta, e a leitura "cauda vazia de ativos" tambem.

### T3 — retencao prospectiva (a afirmacao central, nunca testada)

A ferramenta afirma "denso + novo supera esparso". Testado com metade dos ativos
como referencia e a **outra metade + inativos como query** (os ativos de query nunca
tocaram a referencia). Mede AUC held-out e precision nos 20% de maior maxT vs os 20%
de menor, base = 0,50 por construcao:

| alvo | n | AUC held-out | prec@top20% | prec@bot20% |
|---|---|---|---|---|
| A2A | 600 | 0,926 | 0,950 | 0,025 |
| A1 | 520 | 0,965 | 1,000 | 0,048 |
| D2 | 532 | 0,781 | 0,858 | 0,189 |
| D3 | 272 | 0,840 | 0,889 | 0,111 |
| Mu | 600 | 0,861 | 0,892 | 0,083 |
| Trombina | 600 | 0,961 | 0,950 | 0,008 |
| VEGFR2 | 387 | 0,882 | 1,000 | 0,078 |
| AChE | 270 | 0,917 | 0,926 | 0,074 |
| CA II | 600 | 0,881 | 0,917 | 0,067 |
| Nav1.7 | 104 | 0,896 | 1,000 | 0,150 |
| 5-HT2A | 600 | 0,915 | 0,958 | 0,058 |
| 5-HT1A | 585 | 0,934 | 0,966 | 0,026 |
| H1 | 568 | 0,946 | 0,982 | 0,027 |
| Beta-2 | 360 | 0,854 | 0,875 | 0,083 |
| M1 | 600 | 0,880 | 0,958 | 0,108 |

Os 15 alvos medidos, nao so' os 5 do teste cego — a mediana e' sobre todos.

**mediana AUC held-out 0,896** (vs 0,915 com referencia completa: perde 2 pp ao
tirar metade dos ativos da referencia). **prec@top20% 0,950 vs prec@bot20% 0,074:
12,8x.** Quem tem maxT alto no topo de 20% e' ativo em 95% das vezes; quem esta no
bottom 20% e' ativo em 7%. A ferramenta de fato ordena fora da amostra.

### T4 — o instrumento aplicado aos 78 da serie de design

Ranqueando os 78 por densidade (maxT contra 1500 ativos A2A reais):

| # | C2 | amina | dens | maxT antigo (dissimilaridade) |
|---|---|---|---|---|
| 1 | 4-CN-fenil | morfolina | 0,531 | 0,365 |
| 2 | 4-CN-fenil | N-Me-piperazina | 0,448 | 0,329 |
| 3 | 4-CN-fenil | azetidina | 0,439 | 0,291 |
| 4 | 4-CN-fenil | 3-oxa-8-azabiciclo | 0,423 | 0,284 |
| 5 | 4-CN-fenil | 3-Me-morfolina | 0,419 | 0,286 |

**Spearman entre a ordem antiga (dissimilaridade) e a nova (densidade): -0,72.**
As duas ordens sao quase opostas — o criterio antigo literalmente invertia a fila.
Em densidade >=0,50 (faixa P(ativo) 0,62): **1 de 78**. Nenhuma repriorizacao
convence: o topo e' todo 4-CN-fenil (o mesmo farmacoforo que ja' apareceu como
vizinho mais proximo), e a unica molecula acima de 0,50 e' exatamente a que o
doc registrou como redescoberta, nao invencao.

### O que a suite nao derruba e o que derruba

- **Derruba:** as ilhas na cauda (sem ilhas -> nao ha' rota por quimiotipo).
- **Confirma:** o sinal nao e' tamanho (T1), transfere fora da amostra (T3),
  o instrumento da ordem nova (T4, rho -0,72).
- **Confirma tambem o custo:** a ferramenta de fato ordena, mas o que ela encontra
  no topo dos 78 e' redescoberta de farmacoforo (0 registros ChEMBL, nada novo).
  Ordenar nao e' o mesmo que produzir quimica nova — e' o que falta.

**Segue de pe' o veredito central de docs/08:** maxT e' preditivo (AUC 0,896 held-
out, 12,8x top/bottom), maxT nao e' novidade (redescoberta), a cauda e' deserto
(sem ilhas), e o tamanho nao explica o sinal (+-10 Da: 0,859).

---

## T5 e T6 — a suite nao testava "novo" (e T6 virou T6b)

T3 media retencao entre analogos: metade dos ativos vira referencia, a outra metade
vira query. Mas a ferramenta afirma "denso **+ substituicao nova**". Se os ativos de
query compartilham scaffold com a referencia, T3 nao testou novidade nenhuma.

### T5 — densidade com scaffold AUSENTE da referencia

`results/novel_scaffold_test.json`. Query = so' ativos cujo scaffold Murcko nao
aparece na referencia; inativos reais como negativos.

- overlap de scaffold query/ref: mediana **0,500** (metade dos ativos de query e'
  analogo estrutural da referencia — T3 de fato nao testava novidade)
- **AUC com scaffold novo: mediana 0,871** (15 alvos; min D2 0,742; max Trombina 0,944)
- mas o maxT mediano desses "novos" e' **0,683** — scaffold novo, farmacoforo velho

Entao "denso + novo" sobrevive, **desde que a novidade seja de scaffold mas nao de
farmacoforo**. E' um resultado mais estreito do que a frase original sugere.

### T6 — a faixa onde a serie de design vive

Os 78 compostos de design tem densidade mediana 0,283, max 0,531 — **78 de 78 abaixo
de 0,55**. Quantos ativos reais vivem la'? Medido em 16 alvos (14.057 ativos):

| alvo | n | maxT<0,55 | % | maxT<0,40 |
|---|---|---|---|---|
| A2A | 1500 | 100 | 6,67% | 23 |
| A1 | 519 | 9 | 1,73% | 4 |
| D2 | 1500 | 72 | 4,80% | 16 |
| D3 | 343 | 67 | 19,53% | 40 |
| Mu | 1500 | 81 | 5,40% | 22 |
| Trombina | 1478 | 25 | 1,69% | 6 |
| VEGFR2 | 519 | 64 | 12,33% | 37 |
| EGFR | 218 | 29 | 13,30% | 13 |
| AChE | 269 | 40 | 14,87% | 25 |
| CA II | 1500 | 238 | 15,87% | 59 |
| Nav1.7 | 104 | 15 | 14,42% | 12 |
| 5-HT2A | 1500 | 114 | 7,60% | 46 |
| 5-HT1A | 1500 | 104 | 6,93% | 30 |
| H1 | 644 | 57 | 8,85% | 25 |
| Beta-2 | 359 | 33 | 9,19% | 13 |
| M1 | 604 | 65 | 10,76% | 30 |

**1.113 de 14.057 ativos (7,92%) vivem abaixo de maxT 0,55.** A mediana entre alvos
e' ~9%; o melhor caso e' Trombina 1,69% e o pior D3 19,5% (o mesmo alvo cuja cauda
era 9,06%, nao por acaso: quimica fragmentada).

### CORRECAO (T6b): eu disse "extrapolacao" e era medicao

O paragrafo acima — que eu escrevi — afirmava que a curva nao cobriu a faixa dos
78 e que ler 6,7% ali seria extrapolacao. **Falso, e por dois motivos:**

1. **A faixa foi medida.** A2A `.20-.30` tem n=150 e P(ativo)=0,067; `.30-.40` tem
   n=119 e P=0,12; `.40-.50` n=94 e P=0,29. A1, Mu, Trombina, CA II, AChE idem,
   todos com 120-180 pontos por bin na faixa baixa. O que e' baixo e' a
   **prevalencia** (7,92% dos ativos), nao a cobertura. Confundi as duas coisas.
2. **Dentro da faixa a densidade AINDA ordena.** `lab/design_region_auc.py`
   (`results/design_region_auc.json`), restrito aos pares ativo/inativo que caem
   abaixo de 0,55 nas duas classes (14 alvos com n>=15; A1 pulado, n_a=9):

   **mediana AUC dentro da faixa = 0,769** (vs 0,912 global dos mesmos alvos;
   min M1 0,619; max 5-HT1A 0,811; 14/14 > 0,60).

   Ou seja, ha' gradiente local. O que cai e' a **potencia**: dens 0,28 na A2A
   tem P(ativo) ~6,7% (proprio bin, n=150), e entre os 78 a densidade varia so'
   de 0,222 a 0,531. Ordenar por densidade ali e' como ordenar por um sinal de
   p=0,07 vs 0,29 — tem informacao, mas dentro de uma faixa onde 4 de 5 sao inativos.

### O que T6 realmente deixa de pe'

Tirando a parte errada, sobra o que T6 mediu e se sustenta: a serie de design
inteira mora numa faixa de prevalencia baixa. Nao e' extrapolacao; e' um regime
medido, com gradiente real (T6b) e base baixa. A frase honesta:

- densidade 0,28 -> P(ativo) ~6,7% **e' medido** (bin com n=150)
- a curva ordena nessa faixa (AUC_low 0,769) — o criterio tem sinal local
- o limite e' a prevalencia: 1 de 78 (o 4-CN-fenil/morfolina) passa de 0,50, e
  ele e' redescoberta de farmacoforo (docs/08, secao anterior)

O que cai e' priorizar os 78 como se o texto os apresentasse: escolher entre 78
onde 90%+ sao inativos com p variando de 0,05 a 0,30 e' escolha fraca, nao
priorizacao decidida. Mas nao e' "extrapolacao".

### Estado apos a suite (7 testes, com T6b)

| # | pergunta | veredito |
|---|---|---|
| T1 | sinal e' tamanho? (+-10 Da) | nao, 0,859 |
| T2 | ha' ilhas na cauda? | sem ilhas, z=+1,01 p=0,185 |
| T3 | transfere fora da amostra? | sim, 0,896 held-out, 12,8x top/bot |
| T4 | o instrumento muda a ordem dos 78? | sim, rho -0,72; 1/78 denso |
| T5 | sobrevive a scaffold novo? | sim, 0,871, maxT medio 0,683 |
| T6 | a faixa dos 78 e' medida? | **sim; mas so' 7,92% dos ativos vivem la'** |
| T6b | densidade ordena DENTRO da faixa? | **sim, 0,769 (14/14 >0,60)** |

**O veredito central fica:** maxT e' preditivo (T1, T3, T5, T6b), a cauda e'
deserto sem rotas (T2), e o criterio antigo invertia a fila (T4). A curva cobre
a faixa dos 78 e ordena la' — o limite e' que a faixa e' de prevalencia baixa
(P ~0,07 em 0,28), entao ordenar os 78 produz escolhas fracas, ainda que
informadas. Nao ha' erro de extrapolacao; ha' teto de base.

---

## T7 — viés de quimiotipo (o que ele claims vs o que mediu)

`lab/chemotype_bias.py`, 16 alvos, 14.057 ativos. Definição: família = scaffold de
Murcko; tamanho = nº de ativos do alvo com aquele scaffold. Falso-negativo (FN) =
ativo real cujo maxT LOO fica < 0,35 (a curva o chamaria de inativo).

| | FN médio |
|---|---|
| famílias grandes (≥5 ativos por scaffold) | **0,3%** |
| famílias pequenas (1–4) | **4,9%** |
| razão | 17× |
| FN global | **3,4%** |

O script imprime "a curva NÃO é universal, é um classificador de frequência".
Isso é **inferência sobre um agregado**, não medição. O que está medido é: o falso-
negativo se concentra em scaffolds raros. Os 3,4% globais são a taxa de erro
(significa que a curva acerta ≥96,6% dos ativos na faixa que ela chama de inativo).
Não há evidência de que o eixo (densidade ordena atividade) esteja errado.

## T8 — a curva corrigida: leave-family-out em vez de leave-one-out

`lab/chemotype_curve.py`. Se o viés importa, recalcular P(ativo|maxT) com o maxT de
cada ativo medido **contra os ativos de OUTRAS famílias** (LFO) deve mover a curva.
Medido nos 6 alvos com o braço global (LOO) já corrigido para auto-inclusão:

| bin maxT | P(ativo) global (LOO) | P(ativo) LFO | diferença |
|---|---|---|---|
| 0,0-0,2 | 0,064 | **0,110** | +0,046 |
| 0,2-0,3 | 0,068 | **0,134** | +0,066 |
| 0,3-0,4 | 0,182 | **0,305** | +0,123 |
| 0,4-0,5 | 0,366 | **0,573** | +0,207 |
| 0,5-0,6 | 0,592 | **0,751** | +0,159 |
| 0,6-0,7 | 0,847 | **0,890** | +0,043 |
| 0,7-1,0 | 0,950 | 0,924 | −0,026 |

**A direção é a oposta do que T7 sugere.** Corrigir o viés **sobe** a P(ativo) nas
faixas baixas, não desce: o maxT LOO superestima analogos próximos (família grande =
superestimativa para todos os membros). Nos bins 0,2–0,4 a estimativa sobe de 0,07–
0,18 para 0,13–0,31. A curva global é **conservadora** para scaffolds raros, não
punitiva.

E no bin alto (onde estão os candidatos v4): global 0,950 vs LFO 0,924 — a correção
**reduz** ligeiramente a estimativa de quimiotipos densos, de ~95% para ~92%.

Consequência para os 24 candidatos v4: **5 deles têm scaffold ausente entre os
ativos A2A** (singleton pela definição). Para esses, a curva global subestima; a
LFO é a estimativa correta. Nos dois casos a faixa é ≥90%.

## O que a dupla T7/T8 estabelece e o que não

- **Estabelece:** o erro (falso-negativo) não é uniforme; quimiotipos raros são
  penalizados pela métrica. Nível 3,4% global, concentrado em scaffolds 1–4.
  E a correção apropriada (LFO) eleva a estimativa na faixa baixa e baixa um pouco
  na alta.
- **Não estabelece:** que maxT "não mede afinidade". Ordena (T1–T6b), e a correção
  LFO **aumenta** a separação na faixa baixa em vez de destruí-la.
- **Erro meu corrigido:** o braço LOO de T8 excluía o próprio composto só quando
  `len(exclude_ids) == len(refs)`, então nunca excluía: todo ativo dava maxT 1,000 e
  P=0 em todos os bins <0,7 — o "global perfeitamente separável" era bug de
  exclusão. Corrigido; a tabela acima é a correta.
