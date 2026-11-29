// ============================================================================
//  BANCO DE MATERIAIS DE FERRITE — tudo o que o cálculo usa de cada material
// ============================================================================
//  Um registro por material:
//    nome     nome usado no app (único)
//    fonte    fabricante
//    Bsat     indução de saturação, em T, a 100 °C
//    mur      permeabilidade relativa inicial (µr)
//    obs      de onde vieram os dados (datasheet, figuras, âncoras)
//    curvas   perdas lidas do datasheet (modelo preferido):
//      tref   temperatura (°C) em que as curvas Pv×B foram lidas (quase sempre 100)
//      pv     pontos [f (kHz), B (mT, pico), Pv (kW/m³)] das curvas senoidais. Precisa de pelo
//             menos 2 frequências e, em cada uma, pelo menos 2 valores de B
//      temp   curva Pv×T normalizada [T (°C), Pv(T)/Pv(tref)] (opcional; sem ela, não há
//             correção de temperatura)
//    steinmetz  só para material sem curvas: { Pv100 (kW/m³ a 100 kHz, 200 mT, ~100 °C),
//             alfa (expoente da frequência), beta (expoente da indução) }
//
//  Com curvas, o cálculo (perdasNucleo.js) interpola a perda senoidal em log-log no ponto de
//  operação, o que dá α e β locais (variam com f e B), a iGSE adapta para a forma do fluxo e a
//  curva Pv×T corrige a temperatura. Sem curvas, usa o Steinmetz de 1 ponto, sem correção de T.
//  Limites: as curvas são senoidais e típicas (±20% entre peças) e não incluem polarização CC
//  nem a perda extra do entreferro.
// ============================================================================
var MATERIAIS = [
  {
    nome: "N87", fonte: "TDK", Bsat: 0.39, mur: 2200,
    obs: "Datasheet SIFERRIT N87 (curvas FAL0942/0605/0604, toroides R34). Grade ancorada nos 4 pontos tabelados a 100 °C: 25 kHz/200 mT = 57, 100 kHz/200 mT = 375, 300 kHz/100 mT = 390, 500 kHz/50 mT = 215 kW/m³; os demais lidos das curvas.",
    curvas: {
      tref: 100,
      pv: [
        [50, 25, 1.3],   [50, 50, 6.0],   [50, 100, 29.5],  [50, 200, 146],
        [100, 25, 3.6],  [100, 50, 17],   [100, 100, 80],   [100, 200, 375],
        [200, 25, 11.5], [200, 50, 50],   [200, 100, 217],  [200, 200, 960],
        [300, 25, 25],   [300, 50, 100],  [300, 100, 390],  [300, 200, 1650],
        [500, 25, 44],   [500, 50, 215],  [500, 100, 920],  [500, 200, 3950],
      ],
      temp: [[25, 1.3], [60, 1.1], [80, 1.03], [100, 1], [120, 1.1]],
    },
  },
  {
    nome: "N97", fonte: "TDK", Bsat: 0.41, mur: 2300,
    obs: "Datasheet SIFERRIT N97 (curvas FAL0939/0625/0624, toroides R34). Âncoras tabeladas a 100 °C: 25 kHz/200 mT = 45, 100 kHz/200 mT = 300, 300 kHz/100 mT = 340, 500 kHz/50 mT = 205 kW/m³; demais da grade com β ≈ 2,3 e α crescente com f.",
    curvas: {
      tref: 100,
      pv: [
        [25, 25, 0.38],  [25, 50, 1.86],  [25, 100, 9.2],   [25, 200, 45],
        [50, 25, 0.98],  [50, 50, 4.8],   [50, 100, 23.6],  [50, 200, 116],
        [100, 25, 2.5],  [100, 50, 12.4], [100, 100, 61],   [100, 200, 300],
        [200, 25, 6.8],  [200, 50, 33.5], [200, 100, 165],  [200, 200, 812],
        [300, 25, 14],   [300, 50, 69],   [300, 100, 340],  [300, 200, 1673],
        [500, 25, 41.7], [500, 50, 205],  [500, 100, 1009], [500, 200, 4964],
      ],
      temp: [[25, 1.35], [60, 1.12], [80, 1.03], [100, 1], [120, 1.08]],
    },
  },
  {
    nome: "N95", fonte: "TDK", Bsat: 0.41, mur: 3000,
    obs: "Datasheet SIFERRIT N95 (curvas FAL0941/0753/0752, toroides R34). Âncoras tabeladas a 100 °C: 100 kHz/200 mT = 350, 300 kHz/100 mT = 410, 500 kHz/50 mT = 250 kW/m³; fator de temperatura 1,21 do próprio datasheet (425 → 350 de 25 a 100 °C).",
    curvas: {
      tref: 100,
      pv: [
        [50, 25, 0.88],  [50, 50, 4.4],   [50, 100, 23.3],  [50, 200, 123],
        [100, 25, 2.4],  [100, 50, 12.6], [100, 100, 66],   [100, 200, 350],
        [200, 25, 7.5],  [200, 50, 39.6], [200, 100, 209],  [200, 200, 1104],
        [300, 25, 14.7], [300, 50, 77.6], [300, 100, 410],  [300, 200, 2165],
        [500, 25, 47.3], [500, 50, 250],  [500, 100, 1320], [500, 200, 6970],
      ],
      temp: [[25, 1.21], [60, 1.07], [80, 1], [100, 1], [120, 1.1]],
    },
  },
  {
    nome: "PC40", fonte: "TDK", Bsat: 0.39, mur: 2300,
    obs: "TDK Mn-Zn Material characteristics (2022), p. 17. Só há pontos de 200 mT (100 °C): 25 kHz = 70, 100 kHz = 420 kW/m³ (senoidal). A dependência em B usa β ≈ 2,6; a dependência em f vem dos 2 pontos reais. Pv×T da p. 17.",
    curvas: {
      tref: 100,
      pv: [
        [25, 25, 0.32],  [25, 50, 1.91],  [25, 100, 11.6],  [25, 200, 70],
        [50, 25, 0.77],  [50, 50, 4.66],  [50, 100, 28.2],  [50, 200, 171],
        [100, 25, 1.89], [100, 50, 11.4], [100, 100, 69.3], [100, 200, 420],
        [200, 25, 5.0],  [200, 50, 30.2], [200, 100, 183],  [200, 200, 1110],
        [300, 25, 8.8],  [300, 50, 53.1], [300, 100, 322],  [300, 200, 1952],
      ],
      temp: [[25, 1.48], [60, 1.12], [80, 1.02], [100, 1], [120, 1.15]],
    },
  },
  {
    nome: "PC95", fonte: "TDK", Bsat: 0.41, mur: 3300,
    obs: "TDK Mn-Zn Material characteristics (2022), p. 7, curvas Pcv×Bm e Pcv×T (senoidal). Âncora da tabela a 100 °C: 100 kHz/200 mT = 290 kW/m³ (25 °C = 350, fator ≈ 1,21). PC95 ≈ 3C95.",
    curvas: {
      tref: 100,
      pv: [
        [50, 25, 0.83],  [50, 50, 4.4],   [50, 100, 23.1],  [50, 200, 122],
        [100, 25, 1.97], [100, 50, 10.4], [100, 100, 55],   [100, 200, 290],
        [200, 25, 4.7],  [200, 50, 24.8], [200, 100, 131],  [200, 200, 690],
        [300, 25, 7.8],  [300, 50, 41],   [300, 100, 217],  [300, 200, 1146],
      ],
      temp: [[25, 1.21], [60, 0.9], [80, 0.92], [100, 1], [120, 1.21]],
    },
  },
  {
    nome: "3C95", fonte: "Ferroxcube", Bsat: 0.41, mur: 3000,
    obs: "Datasheet 3C95 (2015), Fig. 4/Fig. 5, toroides, 100 °C. Âncoras: 100 kHz/200 mT = 290 (350 a 25 °C, fator 1,21); Fig. 5: 200 kHz/100 mT ≈ 130, 400 kHz/50 mT ≈ 100 kW/m³.",
    curvas: {
      tref: 100,
      pv: [
        [50, 50, 4.4],   [50, 100, 23],   [50, 200, 123],
        [100, 50, 10.4], [100, 100, 55],  [100, 200, 290],
        [200, 50, 24.6], [200, 100, 130], [200, 200, 687],
        [400, 50, 100],  [400, 100, 480], [400, 200, 2300],
      ],
      temp: [[25, 1.21], [60, 1.06], [80, 1], [100, 1], [120, 1.15]],
    },
  },
  {
    nome: "3C90", fonte: "Ferroxcube", Bsat: 0.38, mur: 2300,
    obs: "Datasheet 3C90 (2008), Fig. 6/Fig. 7, toroides, 100 °C. Âncoras da tabela: 100 kHz/200 mT = 450, 100 kHz/100 mT = 80, 25 kHz/200 mT ≤ 80 kW/m³; 200 kHz/100 mT ≈ 230 da Fig. 7.",
    curvas: {
      tref: 100,
      pv: [
        [25, 50, 2.0],   [25, 100, 11],   [25, 200, 62],
        [50, 50, 5.2],   [50, 100, 29],   [50, 200, 165],
        [100, 50, 14],   [100, 100, 80],  [100, 200, 450],
        [200, 50, 41],   [200, 100, 230], [200, 200, 1292],
      ],
      temp: [[25, 1.25], [60, 1.1], [80, 1.02], [100, 1], [120, 1.08]],
    },
  },
  {
    nome: "3F3", fonte: "Ferroxcube", Bsat: 0.37, mur: 2000,
    obs: "Datasheet 3F3 (2008), Fig. 6/Fig. 7, toroides, 100 °C. Âncoras: 100 kHz/100 mT = 80, 400 kHz/50 mT ≤ 150; Fig. 7: 200 kHz/100 mT ≈ 190, 25 kHz/200 mT ≈ 100 kW/m³.",
    curvas: {
      tref: 100,
      pv: [
        [25, 50, 3.4],   [25, 100, 18],   [25, 200, 100],
        [100, 50, 15],   [100, 100, 80],  [100, 200, 437],
        [200, 50, 35],   [200, 100, 190], [200, 200, 1037],
        [400, 50, 150],  [400, 100, 690], [400, 200, 3160],
      ],
      temp: [[25, 1.5], [60, 1.15], [100, 1], [120, 1.1]],
    },
  },
];
