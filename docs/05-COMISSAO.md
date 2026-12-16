# 05 — Parecer da comissao de IAS

Data: 2026-12-16. Painel: console-cantrustai/deepseek-v4-pro-0813 (75 linhas) e
opencode/flint-v1.1-free (respondeu). opencode/mimo-v2.6-flash-free travou
(2 linhas, so o header) — falha ja documentada na skill, nao e resposta.

Prompt completo: `ias_prompt.txt`. Respostas integrais em `results/ias_*.txt`.

## Convergencia entre dois modelos independentes

| Pergunta | deepseek-v4-pro | flint-v1.1-free | Convergem? |
|---|---|---|---|
| P1: existe eixo onde novidade nao implica extrapolacao cega? | Nao existe, no sentido forte | Nao existe | SIM |
| P2: teto de ganho cognitivo | d ~ 0,4 | d ~ 0,5 | SIM (ordem de grandeza) |
| P3: o farmacoforo e a purina? | Necessaria mas nao suficiente (R2 = 0,06); estreito mas nao vazio | Nao intrinsecamente estreito; R2 = 0,06 mostra que purina explica pouco | SIM |
| P4: custo ate Ki validado | 7 meses-pessoa (6-9), quebra na sintese | ~9 meses-pessoa (6-12), quebra no ensaio | SIM (faixa 6-12) |
| P5: vale a pena? | Nao como farmaco; vale como metrica de viabilidade | Nao como farmaco; vale como metodo | SIM |

Duas convergencias independentes sobre o mesmo ponto e o sinal forte. Ambas
confirmam, por argumento proprio, o que `lab/offmanifold.py` mediu.

## Imprecisao de flint, registrada

flint afirmou que "a regiao maxT < 0,35 e vazia no conjunto real: nela nao ha
nenhum dos compostos medidos". **Falso.** O minimo medido e 0,188 e 0,7% dos
1218 ativos reais estao abaixo de 0,35. A conclusao sobrevive, o numero absoluto
nao. Regra confirmada: numero de modelo free e hipotese, nunca resultado.

## O que a comissao acrescentou que eu nao tinha formulado

1. **A metrica de novidade deve ser calculada ANTES de gerar**, comparada ao
   p10/p90 do proprio conjunto, nunca a um limiar absoluto. Novidade nao e um
   numero absoluto — e uma posicao relativa a densidade do conjunto.
2. **O colapso do classificador a taxa base e o sinal canonico de saida do
   dominio de aplicabilidade.** Isso vira rotina de calibracao: "este candidato
   e novo, mas a novidade nao e evidencia — e ausencia de evidencia".
3. **A licao de curadoria**: verificar se o gerador reproduz o *ligante* e nao o
   *intermediario*. Foi exatamente o erro da diona.
4. O uso legitimo do pipeline: **detector de inviabilidade**, nao gerador de
   farmaco. Para alvo esparso, o mesmo pipeline vira gerador util; para A2A —
   um dos alvos mais densamente ligados da quimica medicinal — ele responde
   corretamente "nao tente ser novo aqui".

## Status

Nao ha' nada aqui que mereca comemoracao. O resultado do projeto e um negativo
medido e um metodo reutilizavel. Ver `04-MANIFOLD.md`.
