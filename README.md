# neuro-lab

Pesquisa sobre "substância que aumenta capacidade cerebral" com verificador
independente. Não afirma nada que não tenha sido medido ou citado.

## Resultado principal

Energia não é o gargalo do cérebro (folga de ~8 ordens de grandeza sobre o
limite de Landauer a 310 K). O gargalo é número de elementos e confiabilidade
de sinal. Droga não cria sinapse; muda ganho e alocação. Ver `docs/00-RESULTADO.md`.

**Segundo resultado (2026-12-16): novidade aparente é extrapolação.** Os 40
melhores compostos desenhados têm similaridade máxima 0,244 contra os 1218
ligantes A2A reais — mas um ligante A2A *real* tem similaridade máxima mediana
0,805 contra os outros. Só 0,2% dos ativos reais vivem onde os meus vivem. Um
classificador por scaffold (AUC 0,819) colapsa para 0,174 neles, contra 0,352 do
ativo real mediano. Ver `docs/04-MANIFOLD.md`. Submetido a 6 controles em
`docs/07-CONTROLES.md` — um deles mostrou que 88,8% da cauda é re-descrição de
unicidade de scaffold, o que matou a métrica mas não o veredito.

**Terceiro resultado (2026-12-16): o design estava no regioisomero errado.** Dos
39 ativos A2A reais com o nucleo tieno[3,2-d]pirimidina, **0** usam 4-morfolino
(o template do projeto), **38** usam 4-NH2 e **0** tem o C6 do tiofeno vazio; dos
substituintes em C6, 34 sao CH2-aril e 4 sao CH2-N. Corrigido o eixo, a serie
reconstruida (v4, 196 compostos) tem maxT mediano **0,654** contra **0,248** da
serie antiga, com 6 moleculas identicas a ativos reais registrados (controle do
template) e 24 análogos densos sem registro em ChEMBL nem PubChem. Ver
`docs/09-REGIOISOMERO.md`.

## Estrutura

```
docs/00-RESULTADO.md    veredito, FATOs com fonte, bugs meus, fronteira
docs/01-FARMACIA.md     substâncias por nível de evidência e disponibilidade BR
docs/02-ESTUDO.md       protocolo N-of-1 cego para cafeína
docs/03-CORRECAO.md     retratação: efeito de MW era artefato de binning
docs/04-MANIFOLD.md     veredito: similaridade baixa ≠ novidade
docs/05-COMISSAO.md     parecer da comissão de IAS (2 modelos convergiram)
docs/06-ROTA.md         rota sintética em 4 etapas, blocos com CID verificado
docs/07-CONTROLES.md    6 controles sobre a cauda + retratações
docs/08-ATIVIDADE.md    P(ativo | maxT): o teste que faltava, 11 alvos + suite de 7 falsificacoes
docs/09-REGIOISOMERO.md o regioisomero errado: 0 de 39 ativos usam o template antigo
lab/falsification_suite.py   T1-T4: MW +-10 Da, ilhas, retencao held-out, ordem dos 78
lab/novel_scaffold_test.py   T5: densidade com scaffold novo (overlap revelou que T3 nao testava)
lab/design_region_test.py    T6: 7,92% dos ativos reais vivem abaixo de maxT 0,55
lab/design_region_auc.py     T6b: dentro dessa faixa a densidade ainda ordena (AUC 0,769)
lab/chemotype_bias.py        T7: vies de quimiotipo (17x mais falso-negativo em familias pequenas)
lab/design_v2.py             serie 4-NH2 + 6-CH2-N (126; p50 0,645)
lab/design_v3.py             serie so'-NH2 com tiofeno vazio (23; p50 0,393 -- mostra que C6 nao pode ser H)
lab/design_v4.py             serie 4-NH2 + 6-CH2-aril (196; p50 0,654) -- a correta
lab/candidates_v2.py         novidade dos v2 (13, 12 sem registro)
lab/candidates_v4.py         novidade dos v4 (24 sem registro)

`docs/08-ATIVIDADE.md` e' o desfecho: medido com inativos reais do ChEMBL, P(ativo)
sobe com maxT em 11 de 11 alvos (AUC 0,915; 10 curvas estritamente monotonicas
bin a bin, Nav1.7 inverte 0,9 pp no ruido) e a faixa onde os finalistas vivem
(0,20-0,22) tem 6,7% de ativos contra base 0,500. A dissimilaridade aos ativos
conhecidos nao e' margem de design — e' o eixo do fracasso.

lab/analyzer.py         analise pareada + poder + selftest (PASSA)
lab/props.py            gate de propriedades CNS (CNS MPO + regra-de-3)
lab/library.py          enumeracao de 100 hibridos de xantina
lab/chembl_fetch.py     baixa Ki medido do ChEMBL (alvo CHEMBL251, A2A humano)
lab/chembl_cache.py     fetcher unico cacheado, compartilhado por todos os scripts
lab/gate_test.py        teste do gate contra 1218 ativos reais
lab/landscape.py        paisagem quimica real do alvo
lab/novelty.py          geracao de analogos + Tanimoto contra a base real
lab/bin_vs_corr.py      teste que derrubou minha conclusao por bins
lab/model_test.py       classificador por scaffold (AUC 0,753 / RF 0,819)
lab/design.py           78 compostos da serie ativa + controle do construtor
lab/offmanifold.py      linha de base leave-one-out (o null que faltava)
lab/viability.py        maxT por alvo (veredito corrigido em 07)
lab/viability_multi.py  11 alvos, 6 familias proteicas
lab/matched_n.py        n casado: cauda e sinal real (4,8x o ruido)
lab/confound.py         exploracao como confundidor (rejeitada)
lab/noise_control.py    ruido de ensaio: corte Ki<=10 nM (ranking sobrevive)
lab/scaffold_kill.py    kill test: 88,8% da cauda e singleton de scaffold
results/                saidas JSON e .txt, incluindo as reprovacoes
```

## Rodar

```
/usr/bin/python3.12 -m venv .venv
.venv/bin/pip install rdkit numpy scipy scikit-learn
.venv/bin/python lab/analyzer.py selftest    # controle: deve PASSAR
.venv/bin/python lab/design.py               # controle do construtor incluso
.venv/bin/python lab/offmanifold.py          # o null que decide o veredito
```

Caches do ChEMBL nao sao versionados (1,9 MB, regeneravel). O primeiro run de
`matched_n.py` / `scaffold_kill.py` baixa pela rede via `lab/chembl_cache.py` e
leva ~10 min; os seguintes usam o cache local.

## O que este repo NAO contem

Sintese. Predicao de atividade biologica. Afirmacao de novidade quimica.
Os compostos em `results/final_candidates.json` sao estruturas com propriedades
calculadas; nada sobre afinidade ou toxicidade e conhecido.

## Licenca / uso

Documentacao e analise: uso livre. Nao ingerir nenhum composto aqui descrito.
