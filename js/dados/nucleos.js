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
// ============================================================================
var TABELA_NUCLEOS = `
# nome;  família;  Ae;  le;  Ve;  lN;  b;  h;  perna;  placa X;  placa Y;  altura Z;  tubo A;  tubo B;  fonte
EFD15/8/5; EFD; 15; 34; 510; 35.9; 8.85; 1.75; rect; 15; 16.5; 8.3; 6.95; 4; TDK
EFD20/10/7; EFD; 31; 47; 1460; 40.2; 13.2; 2.13; rect; 20; 20.3; 10.4; 10.6; 5.3; TDK
EFD25/13/9; EFD; 58; 57; 3310; 50; 16.4; 2.48; rect; 25; 26; 12.9; 13.1; 6.9; TDK
EFD30/15/9; EFD; 69; 68; 4690; 56.7; 20.1; 2.6; rect; 30; 31; 13; 16.4; 6.6; TDK
PQ20/20; PQ; 62.9; 45.2; 2843; 44; 11.7; 2.99; round; 23; 23; 22.3; 10.9; ; TDK
PQ26/20; PQ; 122.6; 44.4; 5440; 56; 9; 3.67; round; 26.5; 29.3; 24.9; 14.2; ; TDK
PQ26/25; PQ; 122.2; 53.5; 6540; 56; 12.7; 3.7; round; 26.5; 29.3; 29; 14.2; ; TDK
PQ32/20; PQ; 154.2; 48.4; 7460; 66; 9.1; 5.16; round; 32; 34; 20.5; 16; ; TDK
PQ32/30; PQ; 153.8; 67.8; 10440; 62; 18.5; 5.62; round; 33; 34.4; 32.8; 15.9; ; TDK
PQ40/40; PQ; 189; 93; 17580; 87; 25.4; 12.17; round; 42; 40.5; 45; 17.5; ; TDK
PQ50/50; PQ; 332; 113; 37630; 100.5; 30.4; 11.18; round; 51.6; 51; 51; 23.2; ; TDK
PQ65/60; PQ; 600; 137; 81950; 127.7; 41.2; 9.88; round; 62; 66; 65; 29.5; ; TDK
E13/7/4; E; 12.4; 29.6; 367; 27.2; 7.5; 1.55; rect; 14.2; 16.2; 10.4; 5.1; 5.1; TDK
E16/8/5; E; 20.1; 37.6; 756; 34; 10; 2.23; rect; 17.8; 20; 12.1; 6.1; 6.1; TDK
E20/10/6; E; 32.1; 46.3; 1490; 41.2; 12.5; 2.72; rect; 22; 21.2; 16.8; 7.6; 7.6; TDK
E25/13/7; E; 52.5; 57.5; 3020; 50; 15.6; 3.91; rect; 27.5; 28; 17.8; 9.4; 9.4; TDK
E30/15/7; E; 60; 67; 4000; 56; 17.5; 5.14; rect; 35.4; 31.4; 20; 8.9; 8.9; TDK
E32/16/9; E; 83; 74; 6140; 64.4; 20.1; 5.4; rect; 37.5; 35; 23; 11.6; 11.6; TDK
E36/18/11; E; 120; 81; 9720; 76.4; 21.5; 5.7; rect; 38.5; 37.4; 27.7; 12.8; 14; TDK
E42/21/20; E; 234; 97; 22700; 100; 26.1; 6.59; rect; 45.5; 37.2; 50.9; 14.6; 22.4; TDK
E55/28/21; E; 354; 124; 43900; 113; 33.4; 8.38; rect; 55; 55; 44; 19.6; 23.6; TDK
E55/28/25; E; 420; 124; 52100; 140; 34.1; 8.5; rect; 55; 55; 45; 19.6; 27.5; TDK
E65/32/27; E; 535; 147; 78650; 188; 42; 10.14; rect; 65; 64; 52; 22.5; 29.6; TDK
E70/33/32; E; 683; 149; 102000; 209; 40.4; 11.29; rect; 70; 66; 58; 24.5; 34.3; TDK
RM4; RM; 13; 22; 286; 20; 5.13; 1.5; round; 9.8; 9.8; 10.5; 4.9; ; TDK
RM5; RM; 23.8; 22.1; 526; 25; 4.58; 2.075; round; 12.3; 12.3; 10.5; 5.95; ; TDK
RM6; RM; 36.6; 28.6; 1050; 30; 6.19; 2.425; round; 14.7; 14.7; 12.5; 7.45; ; TDK
RM7; RM; 43; 30.4; 1310; 36; 7.06; 3.175; round; 17.2; 17.2; 13.5; 8.3; ; TDK
RM8; RM; 64; 38; 2430; 42; 8.63; 3.475; round; 19.7; 19.7; 16.5; 9.95; ; TDK
RM10; RM; 98; 44; 4310; 52; 9.76; 4.25; round; 24.7; 24.7; 18.7; 12.5; ; TDK
RM12; RM; 146; 57; 8320; 61; 14.3; 5.1; round; 29.8; 29.8; 24.6; 14.5; ; TDK
RM14; RM; 200; 70; 14000; 71.5; 17.83; 6; round; 34.8; 34.8; 30.2; 16.8; ; TDK
# ---- ETD (TDK, datasheets TDK_etd_*.pdf) -------------------------------------------
#  Uma linha por carretel: H (eixo magnético horizontal) e V (vertical); ETD39 a ETD59 só têm H.
#  b = largura mínima entre abas no desenho; h = AN/b (confere com (aba − tubo)/2 e lN = π·(tubo + h));
#  tubo = Ø máx. do tubo; placa X × Y e altura Z = medidas máx. do carretel (maiores que o núcleo).
ETD29/16/10 H; ETD; 76; 70.4; 5350; 52.8; 19.4; 5; round; 35.3; 35.2; 25; 11.8; ; TDK
ETD29/16/10 V; ETD; 76; 70.4; 5350; 52.8; 19.4; 5; round; 35.2; 24; 39.75; 11.8; ; TDK
ETD34/17/11 H; ETD; 97.1; 78.6; 7630; 60.5; 20.9; 5.84; round; 39.6; 41.8; 33.1; 13.4; ; TDK
ETD34/17/11 V; ETD; 97.1; 78.6; 7630; 60.5; 20.9; 5.84; round; 39.6; 27; 44; 13.5; ; TDK
ETD39/20/13 H; ETD; 125; 92.2; 11500; 69; 25.7; 6.93; round; 44.6; 46.8; 35.5; 15.1; ; TDK
ETD44/22/15 H; ETD; 173; 103; 17800; 77.7; 29.5; 7.12; round; 49.6; 51; 38.4; 17.7; ; TDK
ETD49/25/16 H; ETD; 211; 114; 24100; 86; 32.7; 8.24; round; 54.5; 56.2; 40.9; 19.3; ; TDK
ETD54/28/19 H; ETD; 280; 127; 35600; 96; 36.8; 8.58; round; 61.6; 61.4; 46; 22; ; TDK
ETD59/31/22 H; ETD; 368; 139; 51200; 106.1; 41.2; 8.87; round; 66.9; 66.2; 49.2; 24.9; ; TDK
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
ATQ23.7/14.6 H (2301); ATQ; 103; 38.2; 3934.6; 50.5; 6.7; 3.35; oval; 23.9; 14.6; 19.1; 13.7; 11; Ouge
ATQ23.7/14.6 H (2304); ATQ; 103; 38.2; 3934.6; 50.6; 6.6; 3.35; oval; 23.9; 14.6; 18.7; 13.7; 11.1; Ouge
ATQ23.7/17 V (2307); ATQ; 98.14; 43.39; 4257.98; 51.7; 8.5; 3.53; oval; 24.9; 23.9; 17; 13.5; 11.9; Ouge
ATQ24/14 H (2516); ATQ; 104; 40; 4160; 54.9; 7.8; 3.35; oval; 24; 15.6; 22.3; 14; 14.2; Ouge
ATQ24/18 V (2310); ATQ; 98.25; 44.7; 4392.58; 51.4; 9; 2.93; oval; 19.2; 24; 18; 14.5; 11.6; Ouge
ATQ25/16 H (2521); ATQ; 97.68; 43.44; 4243.42; 50.7; 8.3; 2.85; oval; 25.1; 16.2; 18.8; 14.7; 10.8; Ouge
ATQ25/16 H (2522/2522A); ATQ; 97.68; 43.44; 4243.42; 51.6; 8.05; 3.2; oval; 25.1; 16.2; 17.85; 14.8; 10.5; Ouge`;
