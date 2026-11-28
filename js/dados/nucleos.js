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
//  12 placa X (mm)  contorno do componente montado (núcleo + carretel) visto de cima, na placa
//  13 placa Y (mm)  idem, na outra direção (opcionais; sem eles a área é estimada pelo Ve)
//  14 altura Z (mm) altura do componente acima da placa, sem os pinos (opcional)
//  15 tubo A (mm)   tubo do carretel (onde encosta a 1ª camada), medida externa:
//                   perna redonda = diâmetro; perna retangular = largura
//  16 tubo B (mm)   perna retangular: profundidade externa do tubo (vazio na redonda)
//                   Sem tubo, a espira junto ao carretel sai de lN − π·h.
//
//  Ae, Amin, le, Ve, AN e lN: datasheets TDK.
//  b: largura de bobinagem entre abas, lida nos desenhos do carretel TDK (pasta datasheets_TDK).
//  h: altura útil; RM = (Ø aba − Ø tubo)/2 do desenho; demais = AN/b. Sempre b·h ≈ AN.
//  placa X × Y, dos desenhos TDK (maior entre núcleo e carretel em cada direção):
//   PQ  carretel vertical de pinos (B6587xE…, B6598xE…), maior entre vista de cima e de baixo
//   E   carretel horizontal de pinos (E13…E36); E42 carretel B66243B; E55…E70 (carretel sem
//       pinos) pelo núcleo deitado: A × 2B
//   EFD carretel de pinos (B664xxW…)
//   RM  lado do quadrado do núcleo (montado alinhado à grade de furos)
//  altura Z: maior entre a altura do carretel (sem pinos) e a do conjunto de núcleos;
//   RM = altura do conjunto de núcleos; E55…E70 = altura da aba do carretel
//  tubo A × B: medida externa do tubo do carretel nos desenhos TDK (os mesmos carretéis acima).
//   E55/28/25, E65 e E70: o desenho só dá a medida interna; tubo = interna + 2 × 1 mm de parede
// ============================================================================
var TABELA_NUCLEOS = `
# nome;  família;  Ae;  Amin;  le;  Ve;  AN;  lN;  b;  h;  perna;  placa X;  placa Y;  altura Z;  tubo A;  tubo B;  fonte
EFD15/8/5; EFD; 15; ; 34; 510; 15.5; 35.9; 8.85; 1.75; rect; 15; 16.5; 8.3; 6.95; 4; TDK
EFD20/10/7; EFD; 31; 31; 47; 1460; 28.1; 40.2; 13.2; 2.13; rect; 20; 20.3; 10.4; 10.6; 5.3; TDK
EFD25/13/9; EFD; 58; ; 57; 3310; 40.7; 50; 16.4; 2.48; rect; 25; 26; 12.9; 13.1; 6.9; TDK
EFD30/15/9; EFD; 69; ; 68; 4690; 52.3; 56.7; 20.1; 2.6; rect; 30; 31; 13; 16.4; 6.6; TDK
PQ26/20; PQ; 122.6; 108.8; 44.4; 5440; 33; 56; 9; 3.67; round; 26.5; 29.3; 24.9; 14.2; ; TDK
PQ26/25; PQ; 122.2; 108.8; 53.5; 6540; 47; 56; 12.7; 3.7; round; 26.5; 29.3; 29; 14.2; ; TDK
PQ32/20; PQ; 154.2; 127.5; 48.4; 7460; 47; 66; 9.1; 5.16; round; 32; 34; 20.5; 16; ; TDK
PQ32/30; PQ; 153.8; 127.5; 67.8; 10440; 104; 62; 18.5; 5.62; round; 33; 34.4; 32.8; 15.9; ; TDK
PQ40/40; PQ; 189; 174; 93; 17580; 309; 87; 25.4; 12.17; round; 42; 40.5; 45; 17.5; ; TDK
PQ50/50; PQ; 332; 314; 113; 37630; 340; 100.5; 30.4; 11.18; round; 51.6; 51; 51; 23.2; ; TDK
PQ65/60; PQ; 600; 531; 137; 81950; 407; 127.7; 41.2; 9.88; round; 62; 66; 65; 29.5; ; TDK
E13/7/4; E; 12.4; 12.2; 29.6; 367; 11.6; 27.2; 7.5; 1.55; rect; 14.2; 16.2; 10.4; 5.1; 5.1; TDK
E16/8/5; E; 20.1; 19.4; 37.6; 756; 22.3; 34; 10; 2.23; rect; 17.8; 20; 12.1; 6.1; 6.1; TDK
E20/10/6; E; 32.1; 31.9; 46.3; 1490; 34; 41.2; 12.5; 2.72; rect; 22; 21.2; 16.8; 7.6; 7.6; TDK
E25/13/7; E; 52.5; 51.5; 57.5; 3020; 61; 50; 15.6; 3.91; rect; 27.5; 28; 17.8; 9.4; 9.4; TDK
E30/15/7; E; 60; 49; 67; 4000; 90; 56; 17.5; 5.14; rect; 35.4; 31.4; 20; 8.9; 8.9; TDK
E32/16/9; E; 83; 81.4; 74; 6140; 108.5; 64.4; 20.1; 5.4; rect; 37.5; 35; 23; 11.6; 11.6; TDK
E36/18/11; E; 120; 112; 81; 9720; 122.55; 76.4; 21.5; 5.7; rect; 38.5; 37.4; 27.7; 12.8; 14; TDK
E42/21/20; E; 234; 229; 97; 22700; 172; 100; 26.1; 6.59; rect; 45.5; 37.2; 50.9; 14.6; 22.4; TDK
E55/28/21; E; 354; 351; 124; 43900; 280; 113; 33.4; 8.38; rect; 55; 55; 44; 19.6; 23.6; TDK
E55/28/25; E; 420; 420; 124; 52100; 290; 140; 34.1; 8.5; rect; 55; 55; 45; 19.6; 27.5; TDK
E65/32/27; E; 535; 529; 147; 78650; 426; 188; 42; 10.14; rect; 65; 64; 52; 22.5; 29.6; TDK
E70/33/32; E; 683; 676; 149; 102000; 456; 209; 40.4; 11.29; rect; 70; 66; 58; 24.5; 34.3; TDK
RM4; RM; 13; 11.3; 22; 286; 7.7; 20; 5.13; 1.5; round; 9.8; 9.8; 10.5; 4.9; ; TDK
RM5; RM; 23.8; 18; 22.1; 526; 9.5; 25; 4.58; 2.075; round; 12.3; 12.3; 10.5; 5.95; ; TDK
RM6; RM; 36.6; 31; 28.6; 1050; 15; 30; 6.19; 2.425; round; 14.7; 14.7; 12.5; 7.45; ; TDK
RM7; RM; 43; 39; 30.4; 1310; 22.4; 36; 7.06; 3.175; round; 17.2; 17.2; 13.5; 8.3; ; TDK
RM8; RM; 64; 55; 38; 2430; 30; 42; 8.63; 3.475; round; 19.7; 19.7; 16.5; 9.95; ; TDK
RM10; RM; 98; 90; 44; 4310; 41.5; 52; 9.76; 4.25; round; 24.7; 24.7; 18.7; 12.5; ; TDK
RM12; RM; 146; 125; 57; 8320; 73; 61; 14.3; 5.1; round; 29.8; 29.8; 24.6; 14.5; ; TDK
RM14; RM; 200; 170; 70; 14000; 107; 71.5; 17.83; 6; round; 34.8; 34.8; 30.2; 16.8; ; TDK
ETD29/16/10; ETD; 76; 71; 70.4; 5350; 97; 52.8; 21.8; 4.45; round; 24; 35.5; 41.2; 11.8; ; TDK
ETD34/17/11; ETD; 97.1; 91.6; 78.6; 7630; 122; 60.5; 25.4; 4.8; round; 27.5; 40; 46; 13.5; ; TDK
ETD39/20/13; ETD; 125; 123; 92.2; 11500; 178; 69; 29.1; 6.12; round; 48; 45; 38; 15.1; ; TDK
ETD44/22/15; ETD; 173; 172; 103; 17800; 210; 77.7; 32.3; 6.5; round; 53; 50; 41; 17.7; ; TDK
ETD49/25/16; ETD; 211; 209; 114; 24100; 269.4; 86; 35.9; 7.5; round; 58; 55; 43.5; 19.3; ; TDK
ETD54/28/19; ETD; 280; 280; 127; 35600; 315.6; 96; 39.5; 7.99; round; 62; 62; 47; 22; ; TDK
ETD59/31/22; ETD; 368; 368; 139; 51200; 365.6; 106.1; 43; 8.5; round; 67; 71; 50; 24.9; ; TDK
# ---- Ouge ATQ (datasheet ATQ Core.pdf, material OGP95) ------------------------
#  Ae, le, Ve: datasheet Ouge (valores oficiais; ATQ17/13, ATQ17/15.6 e ATQ23.7/13
#   têm Ae·le ≠ Ve no próprio datasheet — mantidos como publicados).
#  Derivados da geometria do núcleo (não há datasheet de carretel por tamanho):
#   tubo A = 2·√(Ae/π)+1 (poste equiv. + parede); h = (E−tubo)/2 (E = OD da janela);
#   b = 2·F (duas metades); AN = b·h; lN = π·(tubo+h); placa X/Y = A; altura Z = 2·B.
ATQ17/11.6; ATQ; 40.47; ; 32.98; 1335.14; 20.4; 33.9; 7.8; 2.61; round; 17; 17; 11.7; 8.2; ; Ouge
ATQ17/11; ATQ; 40.47; ; 31.88; 1262.14; 18.5; 33.9; 7.1; 2.61; round; 17; 17; 10.9; 8.2; ; Ouge
ATQ17/12; ATQ; 40.53; ; 33.42; 1342.36; 21.1; 33.9; 8.1; 2.61; round; 17; 17; 12; 8.2; ; Ouge
ATQ17/13; ATQ; 40.47; ; 34.02; 1556.21; 23.5; 33.9; 9; 2.61; round; 17; 17; 13; 8.2; ; Ouge
ATQ17/15.6; ATQ; 40.47; ; 39.8; 1819.6; 30; 33.9; 11.5; 2.61; round; 17; 17; 15.2; 8.2; ; Ouge
ATQ23.7/12.5; ATQ; 101; ; 32.9; 3391; 28.9; 52.7; 6.5; 4.44; round; 23.9; 23.9; 12.5; 12.3; ; Ouge
ATQ23.7/13; ATQ; 106; ; 33.9; 3406; 31; 53.2; 7.2; 4.3; round; 23.9; 23.9; 13.2; 12.6; ; Ouge
ATQ23.7/14.6; ATQ; 103; ; 38.2; 3934.6; 37.7; 52.9; 8.6; 4.38; round; 23.9; 23.9; 14.6; 12.5; ; Ouge
ATQ23.7/15; ATQ; 103.3; ; 38.9; 3942; 39.6; 52.9; 9.1; 4.38; round; 23.9; 23.9; 15.1; 12.5; ; Ouge
ATQ23.7/17; ATQ; 98.14; ; 43.39; 4257.98; 49.7; 52.5; 11; 4.52; round; 23.9; 23.9; 17; 12.2; ; Ouge
ATQ24/14; ATQ; 104; ; 40; 4160; 43; 53.5; 9.5; 4.52; round; 24; 24; 14.4; 12.5; ; Ouge
ATQ24/18; ATQ; 98.25; ; 44.7; 4392.58; 51.5; 52.6; 11.3; 4.56; round; 24; 24; 18; 12.2; ; Ouge
ATQ25/16; ATQ; 97.68; ; 43.44; 4243.42; 50.7; 53.5; 10.4; 4.87; round; 25.1; 25.1; 16.2; 12.2; ; Ouge
ATQ25/17; ATQ; 100.61; ; 41.75; 4200.1; 55.6; 53.7; 11.6; 4.79; round; 25.1; 25.1; 17.2; 12.3; ; Ouge
ATQ27/12; ATQ; 132.12; ; 36.58; 4832.77; 28.2; 58.4; 6.1; 4.62; round; 27; 27; 12; 14; ; Ouge
ATQ28/18; ATQ; 153; ; 47.7; 7290.5; 52.8; 61.7; 11.3; 4.67; round; 28; 28; 18.1; 15; ; Ouge`;
