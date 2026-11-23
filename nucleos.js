// ============================================================================
//  TABELA DE NÚCLEOS (núcleo + carretel) — edite à vontade, uma linha por conjunto
// ============================================================================
//  Separador: ponto e vírgula (;). Pode colar linhas copiadas do Excel (tabulação também vale).
//  Decimal com ponto ou vírgula. Linhas vazias ou começando com # são ignoradas.
//
//  Colunas:
//   1 nome          ex.: RM12, PQ32/30, E25/13/7
//   2 família       PQ, RM, E, EFD, ETD… (usada para agrupar no seletor)
//   3 Ae   (mm²)    área efetiva
//   4 Amin (mm²)    área mínima (informativa; pode ficar vazia)
//   5 le   (mm)     caminho magnético efetivo
//   6 Ve   (mm³)    volume efetivo
//   7 AN   (mm²)    área de enrolamento do carretel
//   8 lN   (mm)     comprimento médio de espira do carretel (MLT)
//   9 b    (mm)     largura útil do carretel (direção axial, onde as espiras de uma camada se alinham)
//  10 h    (mm)     altura útil de bobinagem (direção radial, onde as camadas se empilham)
//  11 perna         round (perna central redonda: PQ, RM, ETD) ou rect (retangular: E, EFD)
//
//  Ae, Amin, le, Ve, AN e lN: datasheets TDK.
//  b: largura de bobinagem entre abas, lida nos desenhos do carretel TDK (pasta datasheets_TDK).
//  h: altura útil; RM = (Ø aba − Ø tubo)/2 do desenho; demais = AN/b. Sempre b·h ≈ AN.
// ============================================================================
var TABELA_NUCLEOS = `
# nome; família; Ae; Amin; le; Ve; AN; lN; b; h; perna
EFD15/8/5; EFD; 15; ; 34; 510; 15.5; 35.9; 8.85; 1.75; rect
EFD20/10/7; EFD; 31; 31; 47; 1460; 28.1; 40.2; 13.2; 2.13; rect
EFD25/13/9; EFD; 58; ; 57; 3310; 40.7; 50; 16.4; 2.48; rect
EFD30/15/9; EFD; 69; ; 68; 4690; 52.3; 56.7; 20.1; 2.6; rect
PQ26/20; PQ; 122.6; 108.8; 44.4; 5440; 33; 56; 9; 3.67; round
PQ26/25; PQ; 122.2; 108.8; 53.5; 6540; 47; 56; 12.7; 3.7; round
PQ32/20; PQ; 154.2; 127.5; 48.4; 7460; 47; 66; 9.1; 5.16; round
PQ32/30; PQ; 153.8; 127.5; 67.8; 10440; 104; 62; 18.5; 5.62; round
PQ40/40; PQ; 189; 174; 93; 17580; 309; 87; 25.4; 12.17; round
PQ50/50; PQ; 332; 314; 113; 37630; 340; 100.5; 30.4; 11.18; round
PQ65/60; PQ; 600; 531; 137; 81950; 407; 127.7; 41.2; 9.88; round
E13/7/4; E; 12.4; 12.2; 29.6; 367; 11.6; 27.2; 7.5; 1.55; rect
E16/8/5; E; 20.1; 19.4; 37.6; 756; 22.3; 34; 10; 2.23; rect
E20/10/6; E; 32.1; 31.9; 46.3; 1490; 34; 41.2; 12.5; 2.72; rect
E25/13/7; E; 52.5; 51.5; 57.5; 3020; 61; 50; 15.6; 3.91; rect
E30/15/7; E; 60; 49; 67; 4000; 90; 56; 17.5; 5.14; rect
E32/16/9; E; 83; 81.4; 74; 6140; 108.5; 64.4; 20.1; 5.4; rect
E36/18/11; E; 120; 112; 81; 9720; 122.55; 76.4; 21.5; 5.7; rect
E42/21/20; E; 234; 229; 97; 22700; 172; 100; 26.1; 6.59; rect
E55/28/21; E; 354; 351; 124; 43900; 280; 113; 33.4; 8.38; rect
E55/28/25; E; 420; 420; 124; 52100; 290; 140; 34.1; 8.5; rect
E65/32/27; E; 535; 529; 147; 78650; 426; 188; 42; 10.14; rect
E70/33/32; E; 683; 676; 149; 102000; 456; 209; 40.4; 11.29; rect
RM4; RM; 13; 11.3; 22; 286; 7.7; 20; 5.13; 1.5; round
RM5; RM; 23.8; 18; 22.1; 526; 9.5; 25; 4.58; 2.075; round
RM6; RM; 36.6; 31; 28.6; 1050; 15; 30; 6.19; 2.425; round
RM7; RM; 43; 39; 30.4; 1310; 22.4; 36; 7.06; 3.175; round
RM8; RM; 64; 55; 38; 2430; 30; 42; 8.63; 3.475; round
RM10; RM; 98; 90; 44; 4310; 41.5; 52; 9.76; 4.25; round
RM12; RM; 146; 125; 57; 8320; 73; 61; 14.3; 5.1; round
RM14; RM; 200; 170; 70; 14000; 107; 71.5; 17.83; 6; round
`;
