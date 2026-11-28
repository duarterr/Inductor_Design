// ============================================================================
//  TABELA DE MATERIAIS DE FERRITE — perdas pelo modelo de Steinmetz (iGSE)
// ============================================================================
//  Colunas: nome; Pv (kW/m³) a 100 kHz, 200 mT (pico), ~100 °C; α (expoente da frequência);
//           β (expoente da indução); Bsat (T) a 100 °C; µr inicial
//  Pv(f, B) = Pv100 · (f/100 kHz)^α · (B/200 mT)^β  — senoidal; a iGSE adapta para rampas.
//  Os valores são típicos e valem melhor perto de 100 kHz. Para outra faixa, ajuste α, β e Pv
//  pelas curvas do datasheet do material na sua frequência e indução.
// ============================================================================
var TABELA_MATERIAIS = `
# nome; Pv100; α; β; Bsat; µr
N87; 375; 1.4; 2.6; 0.39; 2200
N97; 300; 1.4; 2.6; 0.41; 2300
N95; 330; 1.4; 2.6; 0.41; 3000
PC40; 410; 1.4; 2.6; 0.39; 2300
PC95; 280; 1.4; 2.6; 0.41; 3300
3C95; 300; 1.4; 2.6; 0.41; 3000
3C90; 450; 1.4; 2.6; 0.38; 2300
3F3; 450; 1.6; 2.5; 0.37; 2000
`;
