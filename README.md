# neuro-lab

Pesquisa sobre "substância que aumenta capacidade cerebral" com verificador
independente. Não afirma nada que não tenha sido medido ou citado.

## Resultado principal

Energia não é o gargalo do cérebro (folga de ~8 ordens de grandeza sobre o
limite de Landauer a 310 K). O gargalo é número de elementos e confiabilidade
de sinal. Droga não cria sinapse; muda ganho e alocação. Ver `docs/00-RESULTADO.md`.

## Estrutura

```
docs/00-RESULTADO.md    veredito, FATOs com fonte, bugs meus, fronteira
docs/01-FARMACIA.md     substâncias por nível de evidência e disponibilidade BR
docs/02-ESTUDO.md       protocolo N-of-1 cego para cafeína
lab/analyzer.py         analise pareada + poder + selftest (PASSA)
lab/props.py            gate de propriedades CNS (CNS MPO + regra-de-3)
lab/library.py          enumeracao de 100 hibridos de xantina
lab/chembl_fetch.py     baixa Ki medido do ChEMBL (alvo CHEMBL251, A2A humano)
lab/gate_test.py        teste do gate contra 1218 ativos reais
lab/landscape.py        paisagem quimica real do alvo
lab/novelty.py          geracao de analogos + Tanimoto contra a base real
lab/bin_vs_corr.py      teste que derrubou minha conclusao por bins
results/                saidas JSON e .txt, incluindo as reprovacoes
```

## Rodar

```
/usr/bin/python3.12 -m venv .venv
.venv/bin/pip install rdkit numpy scipy
.venv/bin/python lab/analyzer.py selftest    # controle: deve PASSAR
.venv/bin/python lab/props.py
.venv/bin/python lab/library.py
```

## O que este repo NAO contem

Sintese. Predicao de atividade biologica. Afirmacao de novidade quimica.
Os compostos em `results/final_candidates.json` sao estruturas com propriedades
calculadas; nada sobre afinidade ou toxicidade e conhecido.

## Licenca / uso

Documentacao e analise: uso livre. Nao ingerir nenhum composto aqui descrito.
