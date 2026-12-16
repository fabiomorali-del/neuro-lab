# 06 — A rota sintetica, com blocos verificados

Data: 2026-12-16. Objetivo deste documento: responder ao criterio "candidato
sintetizavel" com uma rota documentada e blocos com CID confirmado no PubChem,
nao com plausibilidade.

Fonte primaria da rota: **US20130109852A1** (Genentech, "Process for making
thienopyrimidine compounds"), Scheme 1, com as etapas descritas em [0036]-[0037].
Fonte secundaria, rota alternativa de 3 etapas: Atlantis Press 25870493
(condensacao com formamidina acetato, cloracao, substituicao nucleofilica).

## A rota em 4 etapas

```
etapa 1            etapa 2              etapa 3              etapa 4
metil 3-amino-  -> tieno[3,2-d]     -> 2,4-dicloro-     -> 4-cloro-2-aril-
tiofeno-2-         pirimidina-          tieno[3,2-d]        tieno[3,2-d]
carboxilato       2,4-diona            pirimidina          pirimidina
   (Gewald)         (ciclo com KOCN)     (POCl3)             + morfolina (SNAr)
                                                              + aril-B(OH)2 (Suzuki)
```

### Etapa 1 — tiona/diona
`metil 3-aminotiofeno-2-carboxilato` + `KOCN` em AcOH/H2O, temperatura ambiente
-> `tieno[3,2-d]pirimidina-2,4(1H,3H)-diona`.
A patente registra explicitamente a troca de ureia por **cianato de potassio**
como melhoria desta etapa.

### Etapa 2 — dicloro
`POCl3` + N,N-dimetilanilina catalitica (0,75 equiv.) em acetonitrila
-> `2,4-diclorotieno[3,2-d]pirimidina`.

### Etapa 3 — SNAr seletiva em C4
morfolina substitui **seletivamente** o cloro em C4 (o C2 permanece clorado).
A patente descreve essa seletividade como fato experimental, nao como suposicao.
-> `4-cloro-2-cloro-tieno[3,2-d]pirimidina` + morfolina -> `4-morfolino-2-cloro`.

### Etapa 4 — instalacao do arila em C2
Acoplamento cruzado (Suzuki) do cloro remanescente em C2 com o acido aril boronico
escolhido -> `2-aril-4-morfolino-tieno[3,2-d]pirimidina`.

## Blocos com CID verificado (PubChem, consultado nesta sessao)

| Bloco | CID | Formula | MW |
|---|---|---|---|
| metil 3-aminotiofeno-2-carboxilato | 89652 | C6H7NO2S | 157,19 |
| tieno[3,2-d]pirimidina-2,4-diona | 7059273 | C6H4N2O2S | 168,18 |
| 2,4-diclorotieno[3,2-d]pirimidina | 12712832 | C6H2Cl2N2S | 205,06 |
| morfolina | 8083 | C4H9NO | 87,12 |
| formamidina acetato (rota alternativa) | 160693 | C3H8N2O2 | 104,11 |

O intermediario `4-(tieno[3,2-d]pirimidin-4-il)morfolina` retornou 404 no
PubChem: sem CID, portanto **nao verificado** — nao afirmo que seja comercial.

Acidos aril boronicos para a etapa 4 sao catalogo comum (furan-2-boronico,
tiazol-2-boronico, etc.), nao verificados individualmente aqui.

## Custo estimado

Parecer da comissao (deepseek-v4-pro): **6 a 9 meses-pessoa, mediana 7**, ate
um Ki medido contra hA2A. O custo quebra na **sintese** (3-5 meses), nao no
ensaio de binding (1-2 meses). Ensaio tipico: [3H]-ZM241385 ou CGS15943
competitivo contra hA2A.

## O problema de liberdade operacional (achado desta sessao)

O scaffold **2-aril-4-morfolino-tieno[3,2-d]pirimidina** nao esta livre:

- **US20130109852A1 / US8431694B1** (Genentech, prioridade 2012-12-12, concedida
  2013-04-30) reivindica o composto `4-(2-(1H-indazol-4-il)-6-((4-
  (metilsulfonil)piperazin-1-il)metil)tieno[3,2-d]pirimidin-4-il)morfolina` e
  processos de preparo e intermediarios da serie. O alvo declarado e **PI3K**,
  nao A2A.
- Gillespie et al., BMCL 2008 (Partes 1 e 2): a serie 2-aril-4-amino-
  tieno[3,2-d]pirimidina como antagonista A2A.

Leitura correta: o **nucleo** tem prior art em dois campos independentes (PI3K e
A2A). Isso nao impede pesquisa, mas elimina qualquer pretensao de novidade
composicional sobre o scaffold. O que poderia ser reivindicavel seria uma
combinacao especifica de C2 + C4 nova, e isso nao foi verificado contra bases
de patente — **nao afirmo novidade de nenhum dos 78 compostos**.

## O que esta rota nao resolve

1. Nao verifica rendimento real de nenhuma etapa. Os numeros de rendimento da
   patente sao para os compostos dela, nao para os meus C2 substituidos.
2. Nao verifica compatibilidade do acido boronico com as condicoes da etapa 4
   (heteroarilas ricos em eletrons podem falhar em Suzuki).
3. Nao mede afinidade. Nenhum dos 78 compostos tem Ki medido ou predito.
4. Nao resolve o problema central documentado em `04-MANIFOLD.md`: mesmo
   sintetizando, os candidatos estao fora do manifold dos ativos conhecidos.

**Nao sintetize nem ingira nenhum composto descrito aqui.**
