# 07 — A cauda de similaridade: o que sobreviveu aos controles

Data: 2026-12-16. Este documento registra uma cadeia de 6 controles sobre um unico
numero. Cada controle foi desenhado para MATAR a hipotese anterior. O que sobrou
e o que esta escrito aqui — inclusive a parte que colapsou.

## O ponto de partida

Os 78 compostos de `lab/design.py` tem maxTanimoto (Morgan r=2, 2048 bits) de
0,175 a 0,365 contra os 1218 ativos A2A reais. A primeira leitura seria "sao
novos". `lab/offmanifold.py` mostrou que ativos A2A **reais** tem maxT leave-one-out
mediano 0,805 — um ligante real e muito parecido com algum outro. Nossos
compostos vivem onde 0,2% dos ativos reais vivem.

Conclusao 1 (solida): **similaridade baixa nao e novidade, e ausencia de
evidencia.** Detalhes em `04-MANIFOLD.md`.

## Controle 1 — o null e' especifico do alvo, ou universal?

`lab/viability.py` e `lab/viability_multi.py`: 11 alvos de 6 familias proteicas
(GPCR, protease, quinase, enzima, metalbenzima, canal ionico), ativos com
Ki <= 100 nM do ChEMBL.

| Alvo | Familia | n | maxT mediano | frac < 0,35 |
|---|---|---|---|---|
| Adenosina A2A | GPCR | 1218 | 0,805 | 0,74% |
| Adenosina A1 | GPCR | 519 | 0,845 | 0,39% |
| Dopamina D2 | GPCR | 1887 | 0,820 | 0,48% |
| Dopamina D3 | GPCR | 343 | 0,745 | 9,33% |
| Mu opioide | GPCR | 1343 | 0,847 | 0,30% |
| Trombina | protease | 1333 | 0,838 | 0,30% |
| VEGFR2 | quinase | 519 | 0,796 | 5,01% |
| EGFR | quinase | 218 | 0,773 | 3,67% |
| AChE | enzima | 311 | 0,775 | 8,68% |
| Anidrase carbonica II | metalbenzima | 1646 | 0,793 | 0,85% |
| Nav1.7 | canal ionico | 114 | 0,782 | 8,77% |

Tabela gerada por `lab/viability_multi.py` APOS correcao de bug (ver nota abaixo).
A primeira execucao usou `limit=1200` e truncava os conjuntos grandes: CA II
aparecia com 1180 ativos em vez de 1646, D2 com 1019 em vez de 1887. Como maxT e'
um maximo sobre n-1, o truncamento empurrava maxT para baixo e a cauda para cima.
Numeros corrigidos: mediana 0,745-0,847; cauda 0,30%-9,33% (media 3,50%). A
conclusao nao muda; a magnitude de CA II e D2 sim.

**A mediana e' notavelmente estavel: 0,745 a 0,847 em 6 familias.** Nenhum alvo
chega perto de 0,35. A **cauda** esquerda, porem, varia de 0,30% a 9,33% — 31x.

Conclusao 2: a mediana maxT ~0,8 e' propriedade do metodo (Morgan r=2 sobre
conjuntos de ligantes reais), nao do alvo. E' um piso empirico do descritor.

## Controle 2 — a cauda e' artefato de tamanho? (circular!)

maxT e' um MAXIMO sobre n-1 comparacoes. Conjuntos maiores mecanicamente tem
maxT maior. Comparar caudas entre n=114 e n=1180 e' invalido.

`lab/matched_n.py`: reamostragem de TODOS os alvos para n=114 (o menor), 30
replicas. Numeros APOS a correcao do cache (a primeira execucao usou o conjunto
truncado e dava ranking diferente; o sinal sobrevive, a magnitude cai):

| Alvo | frac < 0,35 (n=114) |
|---|---|
| Dopamina D3 | 16,90% |
| AChE | 15,44% |
| VEGFR2 | 12,69% |
| Mu opioide | 11,32% |
| Dopamina D2 | 10,32% |
| Adenosina A2A | 9,97% |
| CA II | 8,89% |
| Nav1.7 | 8,77% |
| Trombina | 8,33% |
| EGFR | 7,40% |
| Adenosina A1 | 5,85% |

Amplitude 11,05 pontos percentuais; desvio-padrao combinado 2,31 pp.
**Amplitude / ruido = 4,8x** (era 5,9x com o cache truncado). O sinal sobrevive
com folga menor, mas sobrevive.

Teste pareado adicional: A1 e VEGFR2 tem ambos n=519 (identico).
n=100: 6,30% vs 14,75% (2,3x) | n=200: 2,78% vs 9,05% (3,3x) | n=300: 1,73% vs
6,92% (4,0x). A razao cresce com n — nao e' tamanho.

## Controle 3 — e' maturidade de exploracao?

Hipotese: alvo pouco estudado parece esparso porque nao conhecemos seus ligantes.

`lab/confound.py`: correlacionei a cauda com o total de atividades ChEMBL por
alvo (medida independente de exploracao): **rho = -0,082, p = 0,811** (era
-0,055 com o cache truncado; a conclusao nao muda).

A correlacao com `n` (rho = -0,697, p = 0,017) e' **circular** e descartada — o
proprio script imprimiu um veredito errado ("MATURIDADE") antes de eu perceber
que correlacionar a cauda com n usa a mesma variavel por construcao. Corrigido
no codigo.

Conclusao 3: maturidade de exploracao **rejeitada** como explicacao.

## Controle 4 — e' ruido de ensaio de Ki?

Hipotese: alvo com ensaios ruins tem muitos "ativos" fracos (Ki 50-100 nM), e
compostos ruins sao estruturalmente variados. A cauda seria qualidade de ensaio.

`lab/noise_control.py`: recalculei com corte Ki <= 10 nM (1 log mais apertado).

| Alvo | cauda @100 nM | cauda @10 nM |
|---|---|---|
| Adenosina A2A | 0,74% | 1,25% |
| Adenosina A1 | 0,39% | 1,06% |
| Dopamina D2 | 0,48% | 0,43% |
| Dopamina D3 | 9,33% | 9,21% |
| Mu opioide | 0,30% | 0,40% |
| Trombina | 0,30% | 0,25% |
| VEGFR2 | 5,01% | 3,45% |
| EGFR | 3,67% | 5,68% |
| AChE | 8,68% | 11,33% |
| CA II | 0,85% | 1,06% |
| Nav1.7 | 8,77% | 8,70% |

Correlacao do ranking entre os dois cortes: **rho = +0,909 (p = 0,0001)**.
Com n casado em 46: rho = +0,882 (p = 0,0003).

Conclusao 4: a cauda e' sobre quimica, nao sobre ruido de ensaio. Sobrevive.

## Controle 5 — o teste que quase matou tudo

Hipotese: a cauda e' so "fracao de scaffolds de Murcko que aparecem uma vez".

`lab/scaffold_kill.py`:

| Alvo | cauda < 0,35 | cauda que NAO e' singleton |
|---|---|---|
| Adenosina A2A | 0,74% | 0,00% |
| Adenosina A1 | 0,39% | 0,00% |
| Dopamina D2 | 0,48% | 0,00% |
| Dopamina D3 | 9,33% | 1,17% |
| Mu opioide | 0,30% | 0,00% |
| Trombina | 0,30% | 0,08% |
| VEGFR2 | 5,01% | 0,00% |
| EGFR | 3,67% | 0,00% |
| AChE | 8,68% | 2,25% |
| CA II | 0,85% | 0,43% |

**88,8% da cauda e' composta de scaffolds unicos.** Correlacao cauda vs fracao de
singletons: rho = +0,618 (p = 0,043); com scaffolds unicos totais rho = +0,627
(p = 0,039). Numeros identicos antes e depois da correcao do cache — o teste ja
usava os conjuntos completos via `kicache`.

Conclusao 5 (o resultado desconfortavel): **a cauda e' essencialmente uma
re-descricao de "este composto e' o unico da sua familia de scaffold".** E'
estatistica de amostragem do conjunto, nao uma propriedade quimica do alvo.
Nao da' para chamar de "o alvo X e' mais diverso quimicamente" — o que se mede e'
o quanto o conjunto e' fragmentado em familias.

## O que sobrou, com precisao

**Solido, medido, com controles:**

1. maxT leave-one-out de ligantes reais tem mediana ~0,80 e essa mediana e'
   estavel entre familias proteicas (0,745-0,847; 11 alvos, 6 familias). E' um
   piso empirico do descritor Morgan r=2, nao do alvo.
2. A **cauda** (< 0,35) varia 31x entre alvos. Sobrevive a n casado (4,8x ruido;
   era 5,9x com o cache truncado), a corte de Ki 10 nM (rho = +0,909) e nao
   correlaciona com exploracao (rho = -0,082, p = 0,81).
3. Essa cauda e' 88,8% re-descricao de unicidade de scaffold. **Nao e'**
   "diversidade quimica do alvo".

**Portanto:** o unico uso defensavel do numero e' como **contagem de fragmentacao
de scaffolds** de um conjunto de ligantes — que ja' existe na literatura. Nao
como metrica nova de novidade, e nao como "densidade quimica do alvo".

## Retratacao desta sessao

Eu escrevi em `lab/viability.py` o veredito "DETECTOR UTIL" comparando mediana
maxT entre alvos. As medianas (0,843-0,983) diferem por 14x o erro-padrao, mas
isso **nao** valida um detector de novidade: mede densidade de conjunto, e a
variacao esta confundida com n e com fragmentacao de scaffold. O script tambem
imprimiu "MATURIDADE" a partir de uma correlacao circular. Ambos corrigidos no
codigo; o veredito honesto esta acima.

Tambem registrado: `lab/offmanifold.py` e o parecer da comissao (`05-COMISSAO.md`)
sustentam-se — o que caiu foi a tentativa de transformar o numero numa metrica
de viabilidade por alvo.

### Bug de truncamento (3a correcao desta sessao)

`lab/viability_multi.py` tinha `limit=1200` no fetch, que para depois de duas
paginas de 1000 atividades. Isso truncava os conjuntos maiores: CA II 1180 em vez
de 1646, D2 1019 em vez de 1887, A2A 486 em vez de 1218. Como maxT e' um MAXIMO
sobre n-1 comparacoes, truncar empurra maxT para baixo e a cauda para cima —
exatamente na direcao que sustentava a hipotese. Corrigido (`limit=4000`, com
cache compartilhado com `noise_control.py`).

Todos os testes que dependiam desse cache foram RE-RODADOS com os conjuntos
completos:

| teste | antes | depois | sobrevive? |
|---|---|---|---|
| mediana entre alvos | 0,746-0,848 | 0,745-0,847 | sim |
| cauda entre alvos | 0,32%-9,06% | 0,30%-9,33% | sim |
| matched-n amplitude/ruido | 5,9x | 4,8x | sim (menor) |
| confound vs exploracao | rho=-0,055 | rho=-0,082 | sim |
| cauda nao-singleton | 11,2% | 11,2% | identico |

O sinal sobrevive em todos, com folga menor no teste principal. Registrado para
que nenhuma conclusao deste documento dependa do conjunto truncado.

## Fronteira

Nao medido:
- nenhum Ki para nenhum dos 78 compostos;
- nenhuma prova de que a fragmentacao de scaffold se traduza em oportunidade de
  design;
- 11 alvos e' pouco para generalizar por familia (2 GPCRs densos, 2 quinases).

### Correcao 4: cache a frio falhava em silencio

Ao desversionar os caches (1,9 MB de JSON regeneravel), testei um clone limpo.
Dois scripts quebravam:

- `lab/matched_n.py`: `FileNotFoundError` em `results/actives_cache.json`. Ruidoso,
  mas fatal.
- `lab/scaffold_kill.py`: **pior** — `fetch()` devolvia `None` quando o cache
  faltava, e `main()` pulava o alvo com uma linha discreta. A correlacao era
  calculada sobre um SUBCONJUNTO e impressa como resultado. Um numero que parece
  resultado mas foi medido em 10 de 11 alvos e' a pior classe de falha.

Corrigido com `lab/chembl_cache.py`: um unico fetcher cacheado, download sob
demanda, e os dois scripts agora ABORTAM se faltar alvo em vez de seguir.

Validacao a frio (caches apagados, refeitos pela rede):

| metrica | run quente (doc acima) | cold start | igual? |
|---|---|---|---|
| rho_singleton | +0,618 | +0,618 | sim |
| rho_uniq | +0,627 | +0,627 | sim |
| cover nao-singleton | 11,2% | 11,2% | sim |
| alvos medidos | 10 | **11** | melhor |

A diferenca de alvos e' a prova do bug: o run quente pulava Nav1.7 porque o cache
dele ainda nao existia quando o script rodou. O veredito (COLAPSO-PARCIAL) e' o
mesmo — e agora esta medido em todos os alvos.
