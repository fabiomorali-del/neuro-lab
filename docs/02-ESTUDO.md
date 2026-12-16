# neuro-lab — protocolo N-of-1 para cafeína (o único experimento que vale rodar em casa)

Por que só este: os efeitos reais documentados estão entre d=0.10 e d=0.43, e o
poder estatístico exige 45 a 547 sessões por braço. Cafeína em vigília é o único
candidato em farmácia com efeito plausível (atenção sustentada) e sem risco
relevante em dose moderada.

## 1. Desenho

- **N-of-1, duplo-cego, cruzado, ABBA por bloco.** 34 pares = 68 sessões.
- 1 sessão por dia, ~25 min, mesmo horário, mesma cadeira, mesma luminosidade.
- Braços: cafeína 200 mg (cápsula manipulada ou comprimido de 200 mg) vs placebo
  (celulose). Encapsular em farmácia de manipulação com código anonimizado;
  o código só quebrado ao final.
- Randomização de ordem por bloco ABBA feita por terceiro (ou planilha com hash
  entregue antes à pessoa que não vai testar).
- Duração: ~10 semanas (5 dias/semana, fins de semana fora para lavar efeito).

## 2. O que medir (desfecho primário — objetivo, não subjetivo)

**PVT-B (Psychomotor Vigilance Test)**: 10 min, mede tempo de reação a estímulos
aleatórios. Lapsos = RT > 500 ms. É o desfecho mais sensível a cafeína e a
privação de sono. Desfecho primário: **taxa de lapsos** (menor melhor).

Secundários (pré-registrar e não usar para conclusão):
- RT mediano;
- 3-back d' (memória de trabalho) — 5 min;
- questionário de sono da noite anterior e hora do último café (covariáveis).

## 3. Controle obrigatório

- Placebo idêntico, 4 cápsulas com mesmo peso visual/tato.
- Registro de adesão (foto da cápsula), consumo de bebida com cafeína proibido
  nas 8 h anteriores (registrar se falhar).
- **Controle de sanidade**: rodar `analyzer.py selftest` antes de analisar.
- Checagem cega: no fim do dia 1, palpite cego do braço. Se >60% de acerto,
  o cego falhou → os dados são descartados.

## 4. Análise (pré-registrada)

```bash
# por braço, em JSON {"sessions":[...]}
.venv/bin/python lab/analyzer.py paired cafeina.json placebo.json \
    --metric pvt_lapse_rate
```

- Teste principal: t pareado + teste de permutação (20k) nos scores por par.
- Tamanho de efeito: dz com IC95.
- Critério de decisão: só rejeitar a nula se p_perm < 0.05 **e** |dz| ≥
  `min_detectable_d` para o n que você tem. Se não, o veredito é "não sei".
- Multiple comparisons: 1 desfecho primário; os secundários são exploratórios.

## 5. Poder (de `lab/analyzer.py`)

| dz | sessões por braço (80%) | sessões por braço (90%) |
|---|---|---|
| 0.12 | 547 | 732 |
| 0.21 | 180 | 241 |
| 0.31 | 84 | 112 |
| 0.43 | 45 | 59 |
| 0.50 | 34 | 44 |
| 0.78 | 15 | 20 |

**Leitura**: com 34 sessões/braço só se detecta d≥0.5. Abaixo disso, "não achei
efeito" é ausência de poder, não ausência de efeito.

## 6. Como reportar

- Escrever no repo `results/estudo-cafeina-YYYYMMDD/` com:
  `design.md`, `randomization.csv` (hash antes da coleta), `sessions.json`,
  saída do `analyzer.py`, e `conclusion.md` com o veredito e o limite de detecção.
- Se o estudo for descartado por falha de cego ou de adesão, registrar igual.
  O arquivo do que foi abandonado é o mais útil que existe.
