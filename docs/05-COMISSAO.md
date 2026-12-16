# 05 — Parecer da comissao de IAS

Data: 2026-12-16. Painel: console-cantrustai/deepseek-v4-pro-0813 (respondeu,
75 linhas). opencode/flint-v1.1-free e opencode/mimo-v2.6-flash-free travaram no
prompt longo (2 linhas, so o header) — falha conhecida, nao e resposta.

Prompt completo: `ias_prompt.txt`. Resposta integral:
`results/ias_console-cantrustai_deepseek_deepseek-v4-pro-0813.txt`.

## Convergencia com a medicao local

O parecer confirma, por argumento independente, o que `lab/offmanifold.py` mediu:

| Pergunta | Resposta da comissao |
|---|---|
| P1: existe eixo onde novidade nao implica extrapolacao cega? | **Nao existe**, no sentido forte. Justificativa: o proprio Morgan r=2 e o que sustenta a discriminacao; forcar maxT<0,35 remove a informacao local que faz o classificador funcionar. O 0,17 e a taxa base sob remocao de informacao, nao um vies. |
| P2: teto de ganho cognitivo | **d ~ 0,4** em saudaveis sem deplecao — o mesmo teto ja medido para cafeina/teanina/tirosina. Em clinica (Parkinson) o efeito e maior, mas e restauracao de deficit, nao ganho sobre teto. |
| P3: o farmacoforo e a purina? | **Necessaria mas nao suficiente.** R2 = 0,06: a purina carrega o regime de alta potencia, mas explica 6% da variancia. Espaco estreito, nao vazio — estreito demais para o limiar maxT<0,35, nao para existir. |
| P4: custo ate Ki validado | **7 meses-pessoa (6-9).** Quebra na sintese (3-5), nao no ensaio (1-2). |
| P5: vale a pena? | **Nao como farmaco.** Vale como metrica de viabilidade de novidade, generalizavel a outros alvos. |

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
