# neuro-lab — resultado da sessão de abertura

Data: 2026-12-16
Pergunta do usuário: "vamos criar uma substância real que aumenta a capacidade cerebral",
seguida de "pesquisa medicamentos de farmácia, suplementos, hibridização, ou molecula inovadora".

---

## Veredito em uma pagina

1. **A pílula que "destrava capacidade" é mito, e não por causa do 10%.** O cérebro
   não opera perto de um teto energético. Calculado aqui: com 20 W de potência e
   sinapses a ~0.5 Hz, o cérebro usa ~7,5e13 eventos/s contra um teto de Landauer de
   ~6,7e21 bits/s a 310 K. **Folga de ~8 ordens de grandeza. Energia não é o gargalo.**
   O limite real é o número de elementos (8.6e10 neurônios, ~1.5e14 sinapses) e a
   confiabilidade do sinal. Droga não cria sinapse: muda ganho e alocação.

2. **Efeitos reais existem, são específicos de domínio e pequenos.** Meta-análises
   (seção 3) dão: modafinila SMD 0.12 global; metilfenidato 0.21 global (recall 0.43);
   creatina memória SMD 0.31; privação de sono derruba lapsos de atenção simples em
   0.78. Efeito de droga é 1/5 do efeito de dormir mal. O maior "nootrópico" conhecido
   é o sono.

3. **O gargalo não é químico, é estatístico.** Detectável a 80% de poder:
   d=0.31 exige **84 sessões por braço**; d=0.21 exige **180**; d=0.12 exige **547**.
   Qualquer relato de "senti diferença em uma semana" está abaixo do poder de detecção.

4. **Hibridização por ligante não escala; fusão de anéis sim.** Medido (RDKit):
   enxertar um segundo farmacóforo via CH2-morfolina sobre o núcleo 8-fenilcafeína
   custa +99 Da e +12.5 Å². Três alvos por ligação = ~+90 Da e ~+40 Å², acima do teto.
   Anelação (fundir os anéis) compartilha átomos, custo ~0.

5. **Molécula inédita: NÃO.** O que foi feito: 5 estruturas tienopirimidina-diona
   que **não constam do PubChem por estrutura exata** (CID 0). Isso **não** é novidade
   química: o núcleo tieno[3,2-d]pirimidina é conhecido em antagonistas A2A
   (Gillespie et al., 2008, BMCL) e a diona em antagonistas de GnRH (Guo et al., 2004).
   Classificação honesta: `[CONHECIDO EM OUTRA ÁREA]` com substituição sem registro.

   ATUALIZAÇÃO (ver `docs/03-CORRECAO.md`, ler antes deste item): contra os 1218
   antagonistas A2A reais do ChEMBL, meus candidatos têm Tanimoto 0.18-0.29.
   Isso significa **região pouco explorada**, não novidade patenteável e não
   probabilidade de funcionar. A afirmação anterior de que estavam "fora da região
   de potência" era artefato de binning e foi retratada.

6. **O que fazer com isso:** o único experimento com sinal acima do ruído e acessível
   em farmácia é cafeína vs placebo em N-of-1 cego, ABBA, com desfecho objetivo (PVT).
   Protocolo em `docs/02-ESTUDO.md`. Custo: ~68 sessões para d=0.5.

---

## O que é FATO (com fonte lida nesta sessão)

| Afirmação | Fonte | Classificação |
|---|---|---|
| Modafinila, adultos saudáveis: SMD global 0.12; memória updating 0.28 | Roberts et al., Eur Neuropsychopharmacol 2020 (PMID 32709551) | FATO |
| Modafinila dose única: g=0.10 (IC 0.05–0.15) | Kredlow et al., J Clin Psychopharmacol 2019 (PMID 31433334) | FATO |
| Metilfenidato: SMD global 0.21; recall 0.43; atenção sustentada 0.42; inibição 0.27 | Roberts et al. 2020 | FATO |
| d-anfetamina: sem efeito | Roberts et al. 2020 | FATO |
| Creatina: memória SMD 0.31 (GRADE moderado); atenção -0.31; velocidade -0.51; sem efeito global | Xu et al., Front Nutr 2024 (PMC11275561) | FATO |
| Privação de sono: lapsos de atenção simples g=-0.776; acurácia em raciocínio -0.125 | Lim & Dinges, Psychol Bull 2010 (PMID 20438143) | FATO |
| Exercício aeróbico agudo: função executiva g=0.33 | meta-análise 2021 (ScienceDirect S0149763421002670) | FATO |
| Basmisanil (α5-GABA-A NAM) falhou fase II em Down: objetivo primário não atendido, apesar de engajamento alvo | Goeldner et al., J Neurodev Disord 2022 (PMC8903644) | FATO |
| Treino de memória de trabalho: transferência distante nula após controle de viés | Collabra 2019 (segunda ordem meta-análise) | FATO |
| Termometria por RM: flutuações locais de até ±1 °C com atividade funcional | Yablonskiy model / PMC3973909 | FATO |
| Energia cerebral: 20% do O2, 2% da massa; gasto principal em bombas Na+/K+ | Attwell & Laughlin 2001 | FATO |
| Modafinila é lista A3 no Brasil (Portaria 344/98), receita de controle especial | anvisa.gov.br | FATO |
| Piracetam tem registro válido na ANVISA (Nootropil 800 mg) | infosus/ANVISA | FATO |

## O que é MEDIDO NESTA SESSÃO (reprodutível: `lab/`)

- 100 híbridos enumerados; 0/100 passam as 5 regras CNS "duras"; 96% violam TPSA>80.
- Calibração do próprio filtro contra 15 fármacos CNS aprovados: **logP é violado por
  46.7% deles** → o gate é convenção, não lei. Gate recalibrado (p90): MW≤436,
  logP≤4.41, TPSA≤94, HBD≤2, rot≤6 → 10/100 aprovados.
- Cada ligante custa +99 a +115 Da para o 2º farmacóforo.
- Poder estatístico: ver tabela em `docs/02-ESTUDO.md`.
- `analyzer.py selftest` PASSA: FP 0.050 (alvo 0.050), poder 0.799 (alvo 0.802) etc.

## Dois bugs meus, achados e corrigidos (registro, não maquiem)

1. `teofilina-C8` e `cafeina-C8` geravam **o mesmo SMILES** — template errado.
   Achado porque o TOP-8 vinha duplicado. A biblioteca válida real é 50 moléculas
   distintas (2 cores com leve diferença de N-metil), não 100.
2. **Ticlopidina de memória estava errada.** Meu SMILES `Cc1ccc(cc1)C1(c2ccccc2Cl)C…`
   é um composto que não existe; a ticlopidina real é tienopiridina fundida
   (C14H14ClNS, CID 5472). O teste de novidade só vale com SMILES canônico do RDKit.
   Depois de canonicalizar, o resultado (CID 0) se manteve.

## O que NÃO foi feito / não sei

- Nenhuma síntese. Nenhuma atividade biológica prevista ou medida. Os compostos são
  **estruturas plausíveis de propriedades**; afinidade, toxidade, seletividade e
  possível patentabilidade são desconhecidas. Não sintetizar fora de laboratório
  licenciado: toxicidade desconhecida e caracterização inexistente.
- Não extraí o desfecho numérico do estudo de istradefilina em saudáveis (Hook 2023,
  n=20, 20 mg) — apenas confirmei que existe.
- Sem preditor de pKa instalado: o termo de pKa do CNS MPO foi omitido, não estimado.
- Não usei Laya como decisor (regra do vault: viés de aquiescência).

## Fronteira (o que é especulação)

- **HIPÓTESE (confiança baixa):** um derivado 1,3-dialquil-tieno[3,2-d]pirimidina-2,4-diona
  pode ser antagonista A2A com perfil de propriedades superior ao das xantinas
  (TPSA 44 vs 62, logP ~0.3 vs -1.0), porque o anel fundido substitui a fenila
  pendente. Nada disso foi testado.
- **ESPECULAÇÃO:** a única rota realista a "3+ alvos em uma molécula" é
  polifarmacologia por anelação com farmacóforos compartilhando átomos, não
  ligantes modulares. Se algum dia houver programa, é aí que começa.
