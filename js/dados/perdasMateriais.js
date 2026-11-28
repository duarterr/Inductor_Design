// ============================================================================
//  MAPA DE PERDAS NO NÚCLEO — pontos lidos das curvas Pv×B dos datasheets
// ============================================================================
//  Modelo mais preciso que o Steinmetz de um ponto só (Pv100/α/β da tabela de
//  materiais): aqui cada material guarda vários pontos (f, B, Pv) das curvas do
//  datasheet. O cálculo (perdasNucleo.js) interpola em log-log para achar a perda
//  senoidal no ponto de operação — capturando a variação de α e β com f e B — e a
//  iGSE adapta para a onda triangular/trapezoidal do flyback. A curva Pv×T corrige
//  a temperatura. Materiais sem mapa (ou com pontos de menos) usam o Steinmetz de
//  tabela como antes; assim todos os materiais são tratados do mesmo jeito.
//
//  Como preencher cada material (tudo nas unidades dos eixos do datasheet):
//    tref  temperatura (°C) em que as curvas Pv×B foram lidas (quase sempre 100)
//    pts   pontos [{ f: kHz, B: mT (pico), Pv: kW/m³ }] lidos das curvas senoidais.
//          Precisa de pelo menos 2 frequências e, em cada uma, pelo menos 2 valores
//          de B — senão o material cai no Steinmetz de tabela.
//    temp  curva Pv×T normalizada [{ T: °C, rel: Pv(T)/Pv(tref) }] (opcional).
//          Sem ela, não há correção de temperatura (como no modelo antigo).
//    fonte TDK, Ferroxcube, Ouge… (só para rotular; informativo)
//
//  Limites conhecidos: as curvas são senoidais, "típicas" (dispersão de peça ±20%),
//  e não incluem polarização CC nem a perda extra do entreferro — que o flyback tem.
//  ~10–15% é o piso prático de precisão.
// ============================================================================
const LOSS_MAP = {
  // Exemplo do formato (ver cabeçalho):
  //   "Mat": { tref:100, fonte:"X", pts:[{f:kHz,B:mT,Pv:kW/m³}…], temp:[{T:°C,rel:…}…] }

  // --- TDK N87 — datasheet "SIFERRIT material N87" (curvas FAL0942/0605/0604, toroides R34) ---
  //  Grade ancorada nos 4 pontos tabelados do datasheet (100 °C): 25 kHz/200 mT=57,
  //  100 kHz/200 mT=375, 300 kHz/100 mT=390, 500 kHz/50 mT=215 kW/m³; demais lidos das curvas.
  "N87": {
    tref: 100, fonte: "TDK",
    pts: [
      { f: 50,  B: 25, Pv: 1.3 }, { f: 50,  B: 50, Pv: 6.0 }, { f: 50,  B: 100, Pv: 29.5 }, { f: 50,  B: 200, Pv: 146 },
      { f: 100, B: 25, Pv: 3.6 }, { f: 100, B: 50, Pv: 17 },  { f: 100, B: 100, Pv: 80 },   { f: 100, B: 200, Pv: 375 },
      { f: 200, B: 25, Pv: 11.5 },{ f: 200, B: 50, Pv: 50 },  { f: 200, B: 100, Pv: 217 },  { f: 200, B: 200, Pv: 960 },
      { f: 300, B: 25, Pv: 25 },  { f: 300, B: 50, Pv: 100 }, { f: 300, B: 100, Pv: 390 },  { f: 300, B: 200, Pv: 1650 },
      { f: 500, B: 25, Pv: 44 },  { f: 500, B: 50, Pv: 215 }, { f: 500, B: 100, Pv: 920 },  { f: 500, B: 200, Pv: 3950 },
    ],
    temp: [ { T: 25, rel: 1.3 }, { T: 60, rel: 1.1 }, { T: 80, rel: 1.03 }, { T: 100, rel: 1 }, { T: 120, rel: 1.1 } ],
  },

  // --- TDK N97 — datasheet "SIFERRIT material N97" (curvas FAL0939/0625/0624, toroides R34) ---
  //  Âncoras tabeladas (100 °C): 25 kHz/200 mT=45, 100 kHz/200 mT=300, 300 kHz/100 mT=340,
  //  500 kHz/50 mT=205 kW/m³; demais da grade com β≈2,3 e α crescente com f. N97 < N87.
  "N97": {
    tref: 100, fonte: "TDK",
    pts: [
      { f: 25,  B: 25, Pv: 0.38 },{ f: 25,  B: 50, Pv: 1.86 },{ f: 25,  B: 100, Pv: 9.2 },  { f: 25,  B: 200, Pv: 45 },
      { f: 50,  B: 25, Pv: 0.98 },{ f: 50,  B: 50, Pv: 4.8 }, { f: 50,  B: 100, Pv: 23.6 }, { f: 50,  B: 200, Pv: 116 },
      { f: 100, B: 25, Pv: 2.5 }, { f: 100, B: 50, Pv: 12.4 },{ f: 100, B: 100, Pv: 61 },   { f: 100, B: 200, Pv: 300 },
      { f: 200, B: 25, Pv: 6.8 }, { f: 200, B: 50, Pv: 33.5 },{ f: 200, B: 100, Pv: 165 },  { f: 200, B: 200, Pv: 812 },
      { f: 300, B: 25, Pv: 14 },  { f: 300, B: 50, Pv: 69 },  { f: 300, B: 100, Pv: 340 },  { f: 300, B: 200, Pv: 1673 },
      { f: 500, B: 25, Pv: 41.7 },{ f: 500, B: 50, Pv: 205 }, { f: 500, B: 100, Pv: 1009 }, { f: 500, B: 200, Pv: 4964 },
    ],
    temp: [ { T: 25, rel: 1.35 }, { T: 60, rel: 1.12 }, { T: 80, rel: 1.03 }, { T: 100, rel: 1 }, { T: 120, rel: 1.08 } ],
  },

  // --- TDK N95 — datasheet "SIFERRIT material N95" (curvas FAL0941/0753/0752, toroides R34) ---
  //  Âncoras tabeladas (100 °C): 100 kHz/200 mT=350, 300 kHz/100 mT=410, 500 kHz/50 mT=250 kW/m³;
  //  fator T=1,21 do próprio datasheet (425→350 de 25→100 °C). Material de perdas planas na temp.
  "N95": {
    tref: 100, fonte: "TDK",
    pts: [
      { f: 50,  B: 25, Pv: 0.88 },{ f: 50,  B: 50, Pv: 4.4 }, { f: 50,  B: 100, Pv: 23.3 }, { f: 50,  B: 200, Pv: 123 },
      { f: 100, B: 25, Pv: 2.4 }, { f: 100, B: 50, Pv: 12.6 },{ f: 100, B: 100, Pv: 66 },   { f: 100, B: 200, Pv: 350 },
      { f: 200, B: 25, Pv: 7.5 }, { f: 200, B: 50, Pv: 39.6 },{ f: 200, B: 100, Pv: 209 },  { f: 200, B: 200, Pv: 1104 },
      { f: 300, B: 25, Pv: 14.7 },{ f: 300, B: 50, Pv: 77.6 },{ f: 300, B: 100, Pv: 410 },  { f: 300, B: 200, Pv: 2165 },
      { f: 500, B: 25, Pv: 47.3 },{ f: 500, B: 50, Pv: 250 }, { f: 500, B: 100, Pv: 1320 }, { f: 500, B: 200, Pv: 6970 },
    ],
    temp: [ { T: 25, rel: 1.21 }, { T: 60, rel: 1.07 }, { T: 80, rel: 1 }, { T: 100, rel: 1 }, { T: 120, rel: 1.1 } ],
  },

  // --- TDK PC95 — "Mn-Zn Material characteristics" (2022), p.7, curvas Pcv×Bm e Pcv×T (sine) ---
  //  Âncora da tabela (100 °C): 100 kHz/200 mT=290 kW/m³ (25 °C=350 → fator T≈1,21). PC95 ≈ 3C95.
  "PC95": {
    tref: 100, fonte: "TDK",
    pts: [
      { f: 50,  B: 25, Pv: 0.83 },{ f: 50,  B: 50, Pv: 4.4 }, { f: 50,  B: 100, Pv: 23.1 }, { f: 50,  B: 200, Pv: 122 },
      { f: 100, B: 25, Pv: 1.97 },{ f: 100, B: 50, Pv: 10.4 },{ f: 100, B: 100, Pv: 55 },   { f: 100, B: 200, Pv: 290 },
      { f: 200, B: 25, Pv: 4.7 }, { f: 200, B: 50, Pv: 24.8 },{ f: 200, B: 100, Pv: 131 },  { f: 200, B: 200, Pv: 690 },
      { f: 300, B: 25, Pv: 7.8 }, { f: 300, B: 50, Pv: 41 },  { f: 300, B: 100, Pv: 217 },  { f: 300, B: 200, Pv: 1146 },
    ],
    temp: [ { T: 25, rel: 1.21 }, { T: 60, rel: 0.9 }, { T: 80, rel: 0.92 }, { T: 100, rel: 1 }, { T: 120, rel: 1.21 } ],
  },

  // --- TDK PC40 — "Mn-Zn Material characteristics" (2022), p.17 ---
  //  Só há pontos de 200 mT na folha do PC40 (100 °C): 25 kHz=70, 100 kHz=420 kW/m³ (sine).
  //  Sem varredura em B publicada aqui: a dependência em B usa o β≈2,6 padrão do PC40
  //  (mesmo da tabela de materiais). A dependência em f vem dos 2 pontos reais. Pcv×T: p.17.
  "PC40": {
    tref: 100, fonte: "TDK",
    pts: [
      { f: 25,  B: 25, Pv: 0.32 },{ f: 25,  B: 50, Pv: 1.91 },{ f: 25,  B: 100, Pv: 11.6 }, { f: 25,  B: 200, Pv: 70 },
      { f: 50,  B: 25, Pv: 0.77 },{ f: 50,  B: 50, Pv: 4.66 },{ f: 50,  B: 100, Pv: 28.2 }, { f: 50,  B: 200, Pv: 171 },
      { f: 100, B: 25, Pv: 1.89 },{ f: 100, B: 50, Pv: 11.4 },{ f: 100, B: 100, Pv: 69.3 }, { f: 100, B: 200, Pv: 420 },
      { f: 200, B: 25, Pv: 5.0 }, { f: 200, B: 50, Pv: 30.2 },{ f: 200, B: 100, Pv: 183 },  { f: 200, B: 200, Pv: 1110 },
      { f: 300, B: 25, Pv: 8.8 }, { f: 300, B: 50, Pv: 53.1 },{ f: 300, B: 100, Pv: 322 },  { f: 300, B: 200, Pv: 1952 },
    ],
    temp: [ { T: 25, rel: 1.48 }, { T: 60, rel: 1.12 }, { T: 80, rel: 1.02 }, { T: 100, rel: 1 }, { T: 120, rel: 1.15 } ],
  },

  // --- Ferroxcube 3C90 — datasheet 3C90 (2008), Fig.6/Fig.7, toroides, 100 °C ---
  //  Âncoras da tabela: Pv(100k,200mT)=450, (100k,100mT)=80, (25k,200mT)≤80 kW/m³; (200k,100mT)≈230 da Fig.7.
  "3C90": {
    tref: 100, fonte: "Ferroxcube",
    pts: [
      { f: 25,  B: 50, Pv: 2.0 }, { f: 25,  B: 100, Pv: 11 },  { f: 25,  B: 200, Pv: 62 },
      { f: 50,  B: 50, Pv: 5.2 }, { f: 50,  B: 100, Pv: 29 },  { f: 50,  B: 200, Pv: 165 },
      { f: 100, B: 50, Pv: 14 },  { f: 100, B: 100, Pv: 80 },  { f: 100, B: 200, Pv: 450 },
      { f: 200, B: 50, Pv: 41 },  { f: 200, B: 100, Pv: 230 }, { f: 200, B: 200, Pv: 1292 },
    ],
    temp: [ { T: 25, rel: 1.25 }, { T: 60, rel: 1.1 }, { T: 80, rel: 1.02 }, { T: 100, rel: 1 }, { T: 120, rel: 1.08 } ],
  },

  // --- Ferroxcube 3C95 — datasheet 3C95 (2015), Fig.4/Fig.5, toroides, 100 °C ---
  //  Âncoras: Pv(100k,200mT)=290 (350 a 25 °C → fator T=1,21); Fig.5 (200k,100mT)≈130, (400k,50mT)≈100.
  "3C95": {
    tref: 100, fonte: "Ferroxcube",
    pts: [
      { f: 50,  B: 50, Pv: 4.4 },  { f: 50,  B: 100, Pv: 23 },  { f: 50,  B: 200, Pv: 123 },
      { f: 100, B: 50, Pv: 10.4 }, { f: 100, B: 100, Pv: 55 },  { f: 100, B: 200, Pv: 290 },
      { f: 200, B: 50, Pv: 24.6 }, { f: 200, B: 100, Pv: 130 }, { f: 200, B: 200, Pv: 687 },
      { f: 400, B: 50, Pv: 100 },  { f: 400, B: 100, Pv: 480 }, { f: 400, B: 200, Pv: 2300 },
    ],
    temp: [ { T: 25, rel: 1.21 }, { T: 60, rel: 1.06 }, { T: 80, rel: 1 }, { T: 100, rel: 1 }, { T: 120, rel: 1.15 } ],
  },

  // --- Ferroxcube 3F3 — datasheet 3F3 (2008), Fig.6/Fig.7, toroides, 100 °C ---
  //  Âncoras: Pv(100k,100mT)=80, (400k,50mT)≤150; Fig.7 (200k,100mT)≈190, (25k,200mT)≈100 kW/m³.
  "3F3": {
    tref: 100, fonte: "Ferroxcube",
    pts: [
      { f: 25,  B: 50, Pv: 3.4 },  { f: 25,  B: 100, Pv: 18 },  { f: 25,  B: 200, Pv: 100 },
      { f: 100, B: 50, Pv: 15 },   { f: 100, B: 100, Pv: 80 },  { f: 100, B: 200, Pv: 437 },
      { f: 200, B: 50, Pv: 35 },   { f: 200, B: 100, Pv: 190 }, { f: 200, B: 200, Pv: 1037 },
      { f: 400, B: 50, Pv: 150 },  { f: 400, B: 100, Pv: 690 }, { f: 400, B: 200, Pv: 3160 },
    ],
    temp: [ { T: 25, rel: 1.5 }, { T: 60, rel: 1.15 }, { T: 100, rel: 1 }, { T: 120, rel: 1.1 } ],
  },
};
