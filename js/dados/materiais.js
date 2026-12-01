// ============================================================================
//  BANCO DE MATERIAIS DE FERRITE — tudo o que o cálculo usa de cada material
// ============================================================================
//  Um registro por material:
//    nome     nome usado no app (único)
//    fonte    fabricante
//    Bsat     indução de saturação, em T, a 100 °C
//    mur      permeabilidade relativa inicial (µr)
//    obs      de onde vieram os dados (datasheet, figuras, âncoras)
//    nota     observação curta mostrada na coluna Observações da tabela de materiais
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
    nota: "Curvas do datasheet TDK.",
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
    nota: "Curvas do datasheet TDK; parte da grade estimada com β ≈ 2,3.",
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
    nota: "Curvas do datasheet TDK.",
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
    nota: "Datasheet sem curva Pv×B; β ≈ 2,6 estimado.",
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
    nota: "Curvas do datasheet TDK.",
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
    nota: "Curvas do datasheet Ferroxcube.",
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
    nota: "Curvas do datasheet Ferroxcube.",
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
    nota: "Curvas do datasheet Ferroxcube.",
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
  // ---- Ouge (OGP): a tabela só traz µi, Bsat e Pv a 100 kHz/200 mT em 25/60/100/120 °C.
  //      Forma Pv×f×B emprestada de um material equivalente e escalada para a âncora de 100 °C;
  //      a curva Pv×T é a real da tabela.
  {
    nome: "OGP44", fonte: "Ouge", Bsat: 0.40, mur: 2400,
    obs: "Tabela Ouge: Pv a 100 kHz/200 mT = 650/430/310/400 kW/m³ a 25/60/100/120 °C. Forma f×B emprestada do N87 (escala 0,827); só o ponto de 100 kHz/200 mT e a Pv×T são reais.",
    nota: "Só 100 kHz/200 mT e Pv×T reais; forma das curvas do N87.",
    curvas: {
      tref: 100,
      pv: [
        [50, 25, 1.07],  [50, 50, 4.96],  [50, 100, 24.4],  [50, 200, 121],
        [100, 25, 2.98], [100, 50, 14.1], [100, 100, 66.1], [100, 200, 310],
        [200, 25, 9.51], [200, 50, 41.3], [200, 100, 179],  [200, 200, 794],
        [300, 25, 20.7], [300, 50, 82.7], [300, 100, 322],  [300, 200, 1360],
        [500, 25, 36.4], [500, 50, 178],  [500, 100, 761],  [500, 200, 3270],
      ],
      temp: [[25, 2.1], [60, 1.39], [100, 1], [120, 1.29]],
    },
  },
  {
    nome: "OGP47", fonte: "Ouge", Bsat: 0.40, mur: 2400,
    obs: "Tabela Ouge: Pv a 100 kHz/200 mT = 650/430/300/400 kW/m³ a 25/60/100/120 °C. Forma f×B emprestada do N87 (escala 0,8); só o ponto de 100 kHz/200 mT e a Pv×T são reais.",
    nota: "Só 100 kHz/200 mT e Pv×T reais; forma das curvas do N87.",
    curvas: {
      tref: 100,
      pv: [
        [50, 25, 1.04],  [50, 50, 4.8],   [50, 100, 23.6],  [50, 200, 117],
        [100, 25, 2.88], [100, 50, 13.6], [100, 100, 64],   [100, 200, 300],
        [200, 25, 9.2],  [200, 50, 40],   [200, 100, 174],  [200, 200, 768],
        [300, 25, 20],   [300, 50, 80],   [300, 100, 312],  [300, 200, 1320],
        [500, 25, 35.2], [500, 50, 172],  [500, 100, 736],  [500, 200, 3160],
      ],
      temp: [[25, 2.17], [60, 1.43], [100, 1], [120, 1.33]],
    },
  },
  {
    nome: "OGP90", fonte: "Ouge", Bsat: 0.44, mur: 1800,
    obs: "Tabela Ouge: Pv a 100 kHz/200 mT = 700/520/380/520 kW/m³ a 25/60/100/120 °C. Forma f×B emprestada do N87 (escala 1,013); só o ponto de 100 kHz/200 mT e a Pv×T são reais.",
    nota: "Só 100 kHz/200 mT e Pv×T reais; forma das curvas do N87.",
    curvas: {
      tref: 100,
      pv: [
        [50, 25, 1.32],  [50, 50, 6.08],  [50, 100, 29.9],  [50, 200, 148],
        [100, 25, 3.65], [100, 50, 17.2], [100, 100, 81.1], [100, 200, 380],
        [200, 25, 11.7], [200, 50, 50.7], [200, 100, 220],  [200, 200, 973],
        [300, 25, 25.3], [300, 50, 101],  [300, 100, 395],  [300, 200, 1670],
        [500, 25, 44.6], [500, 50, 218],  [500, 100, 932],  [500, 200, 4000],
      ],
      temp: [[25, 1.84], [60, 1.37], [100, 1], [120, 1.37]],
    },
  },
  {
    nome: "OGP95", fonte: "Ouge", Bsat: 0.40, mur: 3300,
    obs: "Tabela Ouge: Pv a 100 kHz/200 mT = 350/290/320/350 kW/m³ a 25/60/100/120 °C. Forma f×B emprestada do PC95 (escala 1,103); só o ponto de 100 kHz/200 mT e a Pv×T são reais.",
    nota: "Só 100 kHz/200 mT e Pv×T reais; forma das curvas do PC95.",
    curvas: {
      tref: 100,
      pv: [
        [50, 25, 0.916], [50, 50, 4.86],  [50, 100, 25.5],  [50, 200, 135],
        [100, 25, 2.17], [100, 50, 11.5], [100, 100, 60.7], [100, 200, 320],
        [200, 25, 5.19], [200, 50, 27.4], [200, 100, 145],  [200, 200, 761],
        [300, 25, 8.61], [300, 50, 45.2], [300, 100, 239],  [300, 200, 1260],
      ],
      temp: [[25, 1.09], [60, 0.906], [100, 1], [120, 1.09]],
    },
  },
  {
    nome: "OGP95B", fonte: "Ouge", Bsat: 0.41, mur: 3200,
    obs: "Tabela Ouge: Pv a 100 kHz/200 mT = 360/350/340/380 kW/m³ a 25/60/100/120 °C. Forma f×B emprestada do PC95 (escala 1,172); só o ponto de 100 kHz/200 mT e a Pv×T são reais.",
    nota: "Só 100 kHz/200 mT e Pv×T reais; forma das curvas do PC95.",
    curvas: {
      tref: 100,
      pv: [
        [50, 25, 0.973], [50, 50, 5.16],  [50, 100, 27.1],  [50, 200, 143],
        [100, 25, 2.31], [100, 50, 12.2], [100, 100, 64.5], [100, 200, 340],
        [200, 25, 5.51], [200, 50, 29.1], [200, 100, 154],  [200, 200, 809],
        [300, 25, 9.14], [300, 50, 48.1], [300, 100, 254],  [300, 200, 1340],
      ],
      temp: [[25, 1.06], [60, 1.03], [100, 1], [120, 1.12]],
    },
  },
  {
    nome: "OGP96", fonte: "Ouge", Bsat: 0.41, mur: 3300,
    obs: "Tabela Ouge: Pv a 100 kHz/200 mT = 350/300/300/340 kW/m³ a 25/60/100/120 °C. Forma f×B emprestada do PC95 (escala 1,034); só o ponto de 100 kHz/200 mT e a Pv×T são reais.",
    nota: "Só 100 kHz/200 mT e Pv×T reais; forma das curvas do PC95.",
    curvas: {
      tref: 100,
      pv: [
        [50, 25, 0.859], [50, 50, 4.55],  [50, 100, 23.9],  [50, 200, 126],
        [100, 25, 2.04], [100, 50, 10.8], [100, 100, 56.9], [100, 200, 300],
        [200, 25, 4.86], [200, 50, 25.7], [200, 100, 136],  [200, 200, 714],
        [300, 25, 8.07], [300, 50, 42.4], [300, 100, 224],  [300, 200, 1190],
      ],
      temp: [[25, 1.17], [60, 1], [100, 1], [120, 1.13]],
    },
  },
];
