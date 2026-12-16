# 04 — O candidato sintetizavel e o muro do manifold

Data: 2026-12-15/16. Este documento substitui a direcao de `12-CANDIDATOS` para
efeito de conclusao: o que foi entregue antes nao era um candidato, era uma
estrutura com propriedades calculadas.

## 1. O que mudou de direcao

Ao buscar a rota sintetica, a patente WO2017090058A1 mostrou que a
tieno[3,2-d]pirimidina-2,4-diona (a diona dos candidatos C0-C6) e feita em UMA
etapa a partir de 3-aminotiofeno-2-carboxilato de metila + ureia. Ou seja: a
diona nao e o ativo, e **intermediario** de sintese.

A serie ativa validada contra A2A e a **2-aril-4-amino-tieno[3,2-d]pirimidina**
(Gillespie et al., BMCL 2008). A diona e o precursor de onde se instala a amina
em C4 e o arila em C2.

Consequencia: os candidatos C0-C6 nao eram analogos de um ativo — eram
precursores de sintese. Isso invalida a leitura anterior de que estavam "na
regiao de potencia".

## 2. O que o design entregou (medido)

`lab/design.py` gerou 78 moleculas 2-aril-4-amino-tieno[3,2-d]pirimidina,
cruzando 13 grupos arila em C2 com 6 aminas em C4.

- 78/78 passam o filtro de propriedades calibrado no p90 de 15 farmacos CNS
  aprovados (MW<=436, logP<=4,41, TPSA<=94, HBD<=2, rot<=6).
- 40/78 passam o filtro **e** nao disparam nenhuma flag de seguranca derivada da
  literatura: nada de furano nu em C2 (labilidade metabolica) e nada de amina
  basica terciaria (risco hERG).

O melhor finalista por similaridade:
`c1nc(-c2nc(CC3COCCN3)c3ccsc3n2)no1` — 1,2,4-oxadiazol em C2, 3-metilmorfolina
em C4, C13H13N5O2S, MW 303,3, logP 1,27, TPSA 86,0, maxTanimoto 0,175.

Referencia de calibracao: o composto 2-(furan-2-il)-4-morfolino-tieno[3,2-d]
pirimidina (C14H13N3O2S, MW 287,3) e reproduzido pelo construtor por assert
automatico antes de qualquer saida.

## 3. O muro: maxTanimoto baixo nao e novidade, e extrapolacao

`lab/offmanifold.py` mediu a linha de base que faltava. Para cada um dos 1218
ativos A2A **reais**, calculei o maxTanimoto leave-one-out contra os outros 1217:

    p10 = 0,672   p25 = 0,741   MEDIANA = 0,805   p75 = 0,853   p90 = 0,915   min = 0,188

Um ligante A2A real e tipicamente 0,80 similar a algum outro ligante conhecido.
O conjunto e denso.

Meus 40 finalistas tem maxTanimoto mediano **0,244** (faixa 0,175-0,365).

Fracao de ativos reais abaixo de cada limiar, contra a fracao dos meus candidatos:

| maxT abaixo de | ativos reais | meus finalistas |
|---|---|---|
| 0,20 | 0,1% | 20,0% |
| 0,25 | 0,2% | 52,5% |
| 0,30 | 0,5% | 85,0% |
| 0,35 | 0,7% | 97,5% |
| 0,40 | 1,2% | 100,0% |

Os candidatos vivem numa regiao onde praticamente nao existe ativo A2A
conhecido. Isso nao e "espaco quimico novo": e ausencia de informacao.

Evidencia independente na mesma direcao: classificador RandomForest (2048 bits,
split por scaffold de Murcko, AUC 0,819 fora da amostra) treinado a prever
Ki <= 10 nM atribui aos finalistas probabilidade mediana 0,174, contra 0,352 do
ativo real mediano. 59,8% dos ativos reais pontuam **acima** da mediana dos meus
finalistas. E o sinal de similaridade e *positivamente* correlacionado com
potencia (Spearman rho = +0,146, p = 3,3e-7): os ativos mais potentes estao em
regioes mais densas, nao menos.

## 4. O trade-off, declarado

Nao existe, com os dados que tenho, um ponto onde novidade estrutural e
probabilidade de afinidade sejam ambas altas:

- maxT < 0,35 => 0,7% dos ativos reais vivem ali => classificador colapsa para
  ~0,17, perto da taxa base => "novo" e indistinguivel de "inativo".
- maxT > 0,60 => probabilidade alta, mas e decoracao de composto conhecido =>
  novidade zero (medido antes: 0 de 28 analogos com Tanimoto < 0,40).

O espaco intermediario nao foi encontrado por decoracao nem por troca de nucleo.

## 5. Retratacao explicita

Afirmei, numa etapa anterior, que "meus candidatos de 277-295 Da estao fora da
regiao de potencia do alvo". Era artefato de binning: a regressao sobre 1218
compostos da MW beta = +0,000025 com p = 0,950. O unico preditor que sobreviveu
foi classe purinica (beta = -0,442, p < 0,001, R2 = 0,06). Ver `03-CORRECAO.md`.

Afirmo agora, e este e o erro que corrijo neste documento: tratar maxTanimoto
baixo como sinal de novidade. E sinal de extrapolacao. A linha de base
(mediana 0,805) e o que torna a leitura possivel, e ela nao existia antes.

## 6. O que continua verdadeiro

- A diona e intermediario sintetico com rota de 1 etapa documentada. Isso e
  util: e o ponto de partida de qualquer sintese real desta serie.
- O filtro de propriedades calibrado (78/78 aprovados) nao discrimina nada neste
  conjunto — todos passam. Um filtro que aprova tudo nao e filtro; e' o piso
  da serie, nao um merito.
- 83,6% dos 1218 ativos A2A tem nucleo purinico, e purinicos sao 2,8x mais
  potentes (Ki mediano 9,95 vs 35,0 nM). O farmacoforo A2A e, em boa medida, a
  propria purina. O espaco de design e estreito por construcao do alvo.

## 7. O que este projeto ensina (generalizavel)

1. **Verificador primeiro, gerador depois.** Gerar 78 moleculas foi trivial;
   descobrir que elas nao valem nada exigiu medir a linha de base do conjunto.
2. **Similaridade so significa algo contra um null.** "Tanimoto 0,18 e baixo" e
   uma frase vazia ate se medir que o ativo real mediano esta em 0,80.
3. **Um filtro que aprova 100% nao e filtro.** O gate calibrado aprovou 78/78 e
   por isso nao carrega informacao sobre esta serie.
4. **Intermediario nao e ativo.** Confundir precursor de sintese com farmacoforo
   foi o erro de direcao que custou a metade do trabalho.

## 8. Fronteira

Nao medido, e portanto nao afirmado:
- nenhuma predicao de afinidade A2A para nenhum dos 78 compostos;
- nenhuma rota sintetica completa para os finalistas (a diona tem rota de 1
  etapa; instalar arila em C2 e amina em C4 nao foi verificado em detalhe);
- nenhuma evidencia de que A2A seja alvo relevante para cognicao (istradefilina
  e aprovada como adjuvante de levodopa em Parkinson, nao para cognicao).

**Nao sintetize nem ingira nenhum composto descrito aqui.** As estruturas tem
propriedades calculadas e toxicidade desconhecida; nenhuma predicao de atividade
foi feita.

---

## ATUALIZACAO (mesma sessao): a cadeia de controles

O numero maxTanimoto foi submetido a 6 controles em sequencia. Resumo do que
sobreviveu, em `07-CONTROLES.md`:

- 11 alvos de 6 familias: mediana maxT dos ativos REAIS e' 0,746-0,848. Nenhum
  alvo chega perto de 0,35. E' um piso do descritor, nao do alvo.
- a cauda (<0,35) varia 30x entre alvos e sobrevive a n casado (5,9x o ruido),
  a corte de Ki<=10 nM (rho=+0,909) e nao correlaciona com exploracao.
- MAS 88,8% dessa cauda e' re-descricao de "scaffold unico" (rho=+0,618). Nao e'
  diversidade quimica do alvo.

Resultado: o numero serve como contagem de fragmentacao de scaffold — estatistica
que ja existe — e nao como metrica de novidade ou de densidade quimica. O veredito
deste documento (novidade aparente = extrapolacao) permanece intacto.
