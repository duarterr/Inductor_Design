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
//   4 le   (mm)     caminho magnético efetivo
//   5 Ve   (mm³)    volume efetivo
//   6 lN   (mm)     comprimento médio de espira do carretel (MLT)
//   7 b    (mm)     largura útil do carretel (direção axial, onde as espiras de uma camada se alinham)
//   8 h    (mm)     altura útil de bobinagem (direção radial, onde as camadas se empilham)
//   9 perna         round (perna central redonda: PQ, RM, ETD), rect (retangular: E, EFD) ou
//                   oval (oblonga, retângulo com as pontas em semicírculo: ATQ)
//  10 placa X (mm)  contorno do componente montado (núcleo + carretel) visto de cima, na placa
//  11 placa Y (mm)  idem, na outra direção (opcionais; sem eles a área é estimada pelo Ve)
//  12 altura Z (mm) altura do componente acima da placa, sem os pinos (opcional)
//  13 tubo A (mm)   tubo do carretel (onde encosta a 1ª camada), medida externa:
//                   perna redonda = diâmetro; retangular ou oblonga = medida na direção X
//  14 tubo B (mm)   perna retangular ou oblonga: medida externa na direção Y (vazio na redonda)
//                   Sem tubo, a espira junto ao carretel sai de lN − π·h.
//  15 fonte         fabricante
//  Geometria do núcleo (opcionais; modelo em camadas e rede térmica), em mm e mm²; a figura das
//  medidas aparece na aba Tabelas. Sem elas, a janela e a perna saem do carretel e as superfícies do Ve:
//  16 C             profundidade do núcleo (E, ETD, PQ, RM, ATQ)
//  17 D             metade da altura da janela (a janela do par tem 2·D)
//  18 E             distância entre as faces internas das pernas externas (Ø da janela em PQ, RM, ATQ)
//  19 F             perna central: diâmetro (ETD, PQ, RM) ou largura na direção da janela (E, EFD);
//                   ATQ: eixo maior da perna oblonga (na direção das pernas externas)
//  20 F2            EFD: espessura da perna central; ATQ: eixo menor da perna oblonga
//  21 G             PQ, RM, ATQ: abertura entre as pernas externas
//  22 A             largura externa do núcleo
//  23 B             altura externa de uma metade (o par tem 2·B)
//  24 Sv  (mm²)     área lateral exposta do par: faces verticais menos as aberturas da janela
//  25 St  (mm²)     área do topo (= a da base)
//  26 cov           fração do contorno do enrolamento coberta pelas pernas externas (o resto fica ao ar)
//                   Sv, St e cov vazios saem das fórmulas abaixo (contorno retangular A × C).
//  A forma da janela vem da família (coluna 2): E, EFD, ETD, PQ, RM ou ATQ.
//
//  Ae, le, Ve e lN: datasheets TDK.
//  b: largura de bobinagem entre abas, lida nos desenhos do carretel TDK (pasta datasheets_TDK).
//  h: altura útil; RM = (Ø aba − Ø tubo)/2 do desenho; demais = AN/b, com a área de enrolamento AN do datasheet.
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
//  Geometria (C a cov):
//   E13 a E32, E55/28/21, E65, ETD, PQ: medidas IEC 62317 dos datasheets TDK; A, B, Sv, St e cov como em
//    ferrite_cores.jsonl do framework de modelagem de magnéticos (J. R. Neusser, BSD-3)
//   EFD: medidas TDK; A, B, Sv, St e cov pelas fórmulas da E com a perna F × F2
//   E30, E36, E42, E55/28/25, E70 (TDK): St = A·C; Sv = 2·2B·(A + C) − 2·E·2D;
//    cov = 2C / [2(F + C) + π(E − F)] (reproduzem as linhas E acima)
//   RM (TDK): C, St e o perímetro do contorno medidos na vista de cima do desenho vetorial, em escala
//    pela cota A (o mesmo método dá C dos PQ com 0,2% e St 5 a 9% acima); Sv = perímetro·2B − 2·G·2D
//   ATQ (Ouge): tabela do ATQ Core.pdf (A, B, C, D1 = F, D2 = F2, E, F = D, G); contorno retangular
//    A × C (o desenho não tem escala): St = A·C; Sv = 2(A + C)·2B − 2·G·2D
//   RM e ATQ: cov = 1 − 2·asin(G/E)/π, a fração do contorno fora das aberturas (reproduz os PQ)
// ============================================================================
var TABELA_NUCLEOS = `
# nome;  família;  Ae;  le;  Ve;  lN;  b;  h;  perna;  placa X;  placa Y;  altura Z;  tubo A;  tubo B;  fonte;  C;  D;  E;  F;  F2;  G;  A;  B;  Sv;  St;  cov
EFD15/8/5; EFD; 15; 34; 510; 35.9; 8.85; 1.75; rect; 15; 16.5; 8.3; 6.95; 4; TDK; 4.65; 5.5; 11; 5.3; 2.4; ; 15; 7.5; 347.5; 69.75; 0.2792
EFD20/10/7; EFD; 31; 47; 1460; 40.2; 13.2; 2.13; rect; 20; 20.3; 10.4; 10.6; 5.3; TDK; 6.65; 7.7; 15.4; 8.9; 3.6; ; 20; 10; 591.68; 133; 0.2928
EFD25/13/9; EFD; 58; 57; 3310; 50; 16.4; 2.48; rect; 25; 26; 12.9; 13.1; 6.9; TDK; 9.1; 9.3; 18.7; 11.4; 5.2; ; 25; 12.5; 1009.4; 227.5; 0.3242
EFD30/15/9; EFD; 69; 68; 4690; 56.7; 20.1; 2.6; rect; 30; 31; 13; 16.4; 6.6; TDK; 9.1; 11.2; 22.4; 14.6; 4.9; ; 30; 15; 1342.5; 273; 0.2866
PQ20/20; PQ; 62.9; 45.2; 2843; 44; 11.7; 2.99; round; 23; 23; 22.3; 10.9; ; TDK; 14; 7.15; 18; 8.8; ; 12.5; 20.5; 10.1; 1103.2; 230.3; 0.5113
PQ26/20; PQ; 122.6; 44.4; 5440; 56; 9; 3.67; round; 26.5; 29.3; 24.9; 14.2; ; TDK; 19; 5.75; 22.5; 12; ; 15.5; 26.5; 10.25; 1673.1; 396.77; 0.5162
PQ26/25; PQ; 122.2; 53.5; 6540; 56; 12.7; 3.7; round; 26.5; 29.3; 29; 14.2; ; TDK; 19; 8.05; 22.5; 12; ; 15.5; 26.5; 12.38; 1939.1; 396.77; 0.5162
PQ32/20; PQ; 154.2; 48.4; 7460; 66; 9.1; 5.16; round; 32; 34; 20.5; 16; ; TDK; 22; 5.75; 27.5; 13.45; ; 19; 32; 10.25; 1902.8; 574.9; 0.5144
PQ32/30; PQ; 153.8; 67.8; 10440; 62; 18.5; 5.62; round; 33; 34.4; 32.8; 15.9; ; TDK; 22; 10.65; 27.5; 13.45; ; 19; 32; 15.17; 2642.4; 569.96; 0.5144
PQ40/40; PQ; 189; 93; 17580; 87; 25.4; 12.17; round; 42; 40.5; 45; 17.5; ; TDK; 28; 14.75; 37; 14.9; ; 28; 40.5; 19.9; 4174.6; 833.77; 0.4536
PQ50/50; PQ; 332; 113; 37630; 100.5; 30.4; 11.18; round; 51.6; 51; 51; 23.2; ; TDK; 32; 18.05; 44; 20; ; 31.5; 50; 25; 6173.4; 1299.8; 0.492
PQ65/60; PQ; 600; 137; 81950; 127.7; 41.2; 9.88; round; 62; 66; 65; 29.5; ; TDK; 45; 21; 55; 26; ; 40.8; 65; 30.3; 11023; 2252.8; 0.4679
E13/7/4; E; 12.4; 29.6; 367; 27.2; 7.5; 1.55; rect; 14.2; 16.2; 10.4; 5.1; 5.1; TDK; 3.7; 4.5; 8.9; 3.7; ; ; 12.6; 6.5; 263.6; 46.62; 0.2377
E16/8/5; E; 20.1; 37.6; 756; 34; 10; 2.23; rect; 17.8; 20; 12.1; 6.1; 6.1; TDK; 4.7; 5.7; 11.3; 4.7; ; ; 16; 8.2; 421.32; 75.2; 0.2378
E20/10/6; E; 32.1; 46.3; 1490; 41.2; 12.5; 2.72; rect; 22; 21.2; 16.8; 7.6; 7.6; TDK; 5.9; 7; 14.1; 5.9; ; ; 20.4; 10.1; 667.72; 120.36; 0.2391
E25/13/7; E; 52.5; 57.5; 3020; 50; 15.6; 3.91; rect; 27.5; 28; 17.8; 9.4; 9.4; TDK; 7.5; 8.7; 17.5; 7.5; ; ; 25; 12.8; 1055; 187.5; 0.2442
E30/15/7; E; 60; 67; 4000; 56; 17.5; 5.14; rect; 35.4; 31.4; 20; 8.9; 8.9; TDK; 7.3; 9.7; 19.5; 7.2; ; ; 30; 15.2; 1511.2; 219; 0.2158
E32/16/9; E; 83; 74; 6140; 64.4; 20.1; 5.4; rect; 37.5; 35; 23; 11.6; 11.6; TDK; 9.5; 11.2; 22.7; 9.5; ; ; 32; 16.4; 1705.4; 304; 0.2391
E36/18/11; E; 120; 81; 9720; 76.4; 21.5; 5.7; rect; 38.5; 37.4; 27.7; 12.8; 14; TDK; 11.5; 12; 24.5; 10.2; ; ; 36; 18; 2244; 414; 0.2604
E42/21/20; E; 234; 97; 22700; 100; 26.1; 6.59; rect; 45.5; 37.2; 50.9; 14.6; 22.4; TDK; 20; 14.8; 29.5; 12.2; ; ; 42; 21.2; 3511.2; 840; 0.3368
E55/28/21; E; 354; 124; 43900; 113; 33.4; 8.38; rect; 55; 55; 44; 19.6; 23.6; TDK; 21; 18.5; 37.5; 17.2; ; ; 55; 27.8; 5676.2; 1155; 0.2996
E55/28/25; E; 420; 124; 52100; 140; 34.1; 8.5; rect; 55; 55; 45; 19.6; 27.5; TDK; 25; 18.5; 37.5; 17.2; ; ; 55; 27.8; 6121; 1375; 0.3374
E65/32/27; E; 535; 147; 78650; 188; 42; 10.14; rect; 65; 64; 52; 22.5; 29.6; TDK; 27.4; 22.2; 44.2; 20; ; ; 65; 32.8; 8197.9; 1781; 0.3208
E70/33/32; E; 683; 149; 102000; 209; 40.4; 11.29; rect; 70; 66; 58; 24.5; 34.3; TDK; 32; 21.9; 48; 22; ; ; 70.5; 33.2; 9407.2; 2256; 0.3374
RM4; RM; 13; 22; 286; 20; 5.13; 1.5; round; 9.8; 9.8; 10.5; 4.9; ; TDK; 6.46; 3.5; 8; 3.9; ; 5.8; 11; 5.25; 228.6; 52.8; 0.4837
RM5; RM; 23.8; 22.1; 526; 25; 4.58; 2.075; round; 12.3; 12.3; 10.5; 5.95; ; TDK; 8.87; 3.15; 10.2; 4.9; ; 6; 14.6; 5.25; 337; 96.2; 0.5996
RM6; RM; 36.6; 28.6; 1050; 30; 6.19; 2.425; round; 14.7; 14.7; 12.5; 7.45; ; TDK; 10.9; 4; 12.4; 6.4; ; 8.4; 17.9; 6.25; 468.1; 147.8; 0.5262
RM7; RM; 43; 30.4; 1310; 36; 7.06; 3.175; round; 17.2; 17.2; 13.5; 8.3; ; TDK; 12.04; 4.2; 14.75; 7.25; ; 9.3; 20.3; 6.75; 617.3; 171.6; 0.5657
RM8; RM; 64; 38; 2430; 42; 8.63; 3.475; round; 19.7; 19.7; 16.5; 9.95; ; TDK; 14.18; 5.4; 17; 8.55; ; 9.8; 23.2; 8.25; 826.2; 243.6; 0.6089
RM10; RM; 98; 44; 4310; 52; 9.76; 4.25; round; 24.7; 24.7; 18.7; 12.5; ; TDK; 19.27; 6.2; 21.2; 10.9; ; 12.6; 28.5; 9.35; 1208; 398.4; 0.5948
RM12; RM; 146; 57; 8320; 61; 14.3; 5.1; round; 29.8; 29.8; 24.6; 14.5; ; TDK; 23.8; 8.4; 25; 12.8; ; 13.4; 37.6; 12.3; 2093; 628.9; 0.6399
RM14; RM; 200; 70; 14000; 71.5; 17.83; 6; round; 34.8; 34.8; 30.2; 16.8; ; TDK; 25.09; 10.4; 29; 15; ; 17; 42.2; 15.1; 2705; 752.8; 0.6012
# ---- ETD (TDK, datasheets TDK_etd_*.pdf) -------------------------------------------
#  Uma linha por carretel: H (eixo magnético horizontal) e V (vertical); ETD39 a ETD59 só têm H.
#  b = largura mínima entre abas no desenho; h = AN/b (confere com (aba − tubo)/2 e lN = π·(tubo + h));
#  tubo = Ø máx. do tubo; placa X × Y e altura Z = medidas máx. do carretel (maiores que o núcleo).
ETD29/16/10 H; ETD; 76; 70.4; 5350; 52.8; 19.4; 5; round; 35.3; 35.2; 25; 11.8; ; TDK; 9.5; 11; 22.7; 9.5; ; ; 29.8; 15.8; 1576.6; 283.1; 0.2749
ETD29/16/10 V; ETD; 76; 70.4; 5350; 52.8; 19.4; 5; round; 35.2; 24; 39.75; 11.8; ; TDK; 9.5; 11; 22.7; 9.5; ; ; 29.8; 15.8; 1576.6; 283.1; 0.2749
ETD34/17/11 H; ETD; 97.1; 78.6; 7630; 60.5; 20.9; 5.84; round; 39.6; 41.8; 33.1; 13.4; ; TDK; 10.8; 11.8; 25.6; 10.8; ; ; 34.2; 17.3; 2018.5; 369.36; 0.2773
ETD34/17/11 V; ETD; 97.1; 78.6; 7630; 60.5; 20.9; 5.84; round; 39.6; 27; 44; 13.5; ; TDK; 10.8; 11.8; 25.6; 10.8; ; ; 34.2; 17.3; 2018.5; 369.36; 0.2773
ETD39/20/13 H; ETD; 125; 92.2; 11500; 69; 25.7; 6.93; round; 44.6; 46.8; 35.5; 15.1; ; TDK; 12.5; 14.2; 29.3; 12.5; ; ; 39; 20; 2614.8; 487.5; 0.2806
ETD44/22/15 H; ETD; 173; 103; 17800; 77.7; 29.5; 7.12; round; 49.6; 51; 38.4; 17.7; ; TDK; 14.8; 16.5; 32.5; 14.8; ; ; 44; 22.3; 3335.3; 651.2; 0.301
ETD49/25/16 H; ETD; 211; 114; 24100; 86; 32.7; 8.24; round; 54.5; 56.2; 40.9; 19.3; ; TDK; 16.3; 18.1; 36.1; 16.3; ; ; 48.5; 24.7; 4070.2; 790.55; 0.2982
ETD54/28/19 H; ETD; 280; 127; 35600; 96; 36.8; 8.58; round; 61.6; 61.4; 46; 22; ; TDK; 18.9; 20.2; 41.2; 18.9; ; ; 54.6; 27.6; 5156.4; 1031.9; 0.3034
ETD59/31/22 H; ETD; 368; 139; 51200; 106.1; 41.2; 8.87; round; 66.9; 66.2; 49.2; 24.9; ; TDK; 21.6; 22.5; 43.6; 21.6; ; ; 59.8; 31; 6685; 1291.7; 0.33
# ---- Ouge ATQ (ATQ Core.pdf + ATQ Bobbin.pdf, material OGP95) ----------------
#  Só os núcleos que têm carretel no ATQ Bobbin.pdf; uma linha por carretel, "H/V (código)".
#  Ae, le, Ve: datasheet do núcleo, como publicados. O núcleo de cada carretel é o que
#   recebe a perna no furo do tubo e o carretel (medida externa entre abas) na janela 2F.
#  Do desenho do carretel: b = largura entre abas; tubo A × B = medida externa (A na direção
#   da janela; sem cota externa, interna + a mesma parede da outra direção); h = (aba − tubo A)/2;
#   lN = perímetro oblongo do tubo + π·h (tubo octogonal do 2516 tomado como oblongo).
#  Horizontal: placa X = A do núcleo, Y = maior entre 2B e a base; altura Z = aba com a base.
#  Vertical: placa X = base com pinos, Y = A do núcleo; altura Z = maior entre 2B e o carretel.
#  Fora: ATQ2401 (nenhum núcleo ATQ24 casa perna e janela), ATQ2520 (não cabe em nenhuma janela)
#   e os núcleos sem carretel (ATQ17, ATQ23.7/12.5, /13, /15, ATQ25/17, ATQ27/12, ATQ28/18).
ATQ23.7/14.6 H (2301); ATQ; 103; 38.2; 3934.6; 50.5; 6.7; 3.35; oval; 23.9; 14.6; 19.1; 13.7; 11; Ouge; 17.85; 4.3; 21.22; 12.3; 9.7; 14.5; 23.9; 7.3; 969.7; 426.6; 0.5211
ATQ23.7/14.6 H (2304); ATQ; 103; 38.2; 3934.6; 50.6; 6.6; 3.35; oval; 23.9; 14.6; 18.7; 13.7; 11.1; Ouge; 17.85; 4.3; 21.22; 12.3; 9.7; 14.5; 23.9; 7.3; 969.7; 426.6; 0.5211
ATQ23.7/17 V (2307); ATQ; 98.14; 43.39; 4257.98; 51.7; 8.5; 3.53; oval; 24.9; 23.9; 17; 13.5; 11.9; Ouge; 17.85; 5.5; 21.22; 12.3; 9.7; 14.5; 23.9; 8.5; 1100; 426.6; 0.5211
ATQ24/14 H (2516); ATQ; 104; 40; 4160; 54.9; 7.8; 3.35; oval; 24; 15.6; 22.3; 14; 14.2; Ouge; 20; 4.75; 21.55; 11.6; 10.8; 13.4; 24; 7.2; 1013; 480; 0.5728
ATQ24/18 V (2310); ATQ; 98.25; 44.7; 4392.58; 51.4; 9; 2.93; oval; 19.2; 24; 18; 14.5; 11.6; Ouge; 17.85; 5.65; 21.3; 12.35; 9.7; 14.5; 24; 9; 1179; 428.4; 0.5233
ATQ25/16 H (2521); ATQ; 97.68; 43.44; 4243.42; 50.7; 8.3; 2.85; oval; 25.1; 16.2; 18.8; 14.7; 10.8; Ouge; 17.85; 5.2; 21.9; 13.2; 8.9; 16.2; 25.1; 8.1; 1055; 448; 0.4699
ATQ25/16 H (2522/2522A); ATQ; 97.68; 43.44; 4243.42; 51.6; 8.05; 3.2; oval; 25.1; 16.2; 17.85; 14.8; 10.5; Ouge; 17.85; 5.2; 21.9; 13.2; 8.9; 16.2; 25.1; 8.1; 1055; 448; 0.4699`;
