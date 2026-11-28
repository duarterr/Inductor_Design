// ============================================================================
//  TABELA DE MATERIAIS DE FERRITE — perdas pelo modelo de Steinmetz (iGSE)
// ============================================================================
//  Colunas: nome; Pv (kW/m³) a 100 kHz, 200 mT (pico), ~100 °C; α (expoente da frequência);
//           β (expoente da indução); Bsat (T) a 100 °C; µr inicial
//  Pv(f, B) = Pv100 · (f/100 kHz)^α · (B/200 mT)^β  — senoidal; a iGSE adapta para rampas.
//  Pv100/α/β são o modelo de 1 ponto, usado quando o material NÃO tem curvas de
//  datasheet. Os materiais com curvas Pv×B em perdasMateriais.js usam o modelo mais
//  preciso (interpolação + iGSE + temperatura). Bsat, µr e fonte são dados do fabricante.
// ============================================================================
var TABELA_MATERIAIS = `
# nome; Pv100; α; β; Bsat; µr; fonte
N87; 375; 1.4; 2.6; 0.39; 2200; TDK
N97; 300; 1.4; 2.6; 0.41; 2300; TDK
N95; 330; 1.4; 2.6; 0.41; 3000; TDK
PC40; 410; 1.4; 2.6; 0.39; 2300; TDK
PC95; 280; 1.4; 2.6; 0.41; 3300; TDK
3C95; 300; 1.4; 2.6; 0.41; 3000; Ferroxcube
3C90; 450; 1.4; 2.6; 0.38; 2300; Ferroxcube
3F3; 450; 1.6; 2.5; 0.37; 2000; Ferroxcube
`;
