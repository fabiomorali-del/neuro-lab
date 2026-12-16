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
  colapsar para ~0,5, o sinal e' tamanho, nao quimica. Nao testado ainda.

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
