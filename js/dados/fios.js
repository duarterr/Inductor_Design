// ============================================================================
//  TABELA DE FIOS — edite à vontade, uma linha por fio
// ============================================================================
//  Separador: ponto e vírgula (;). Pode colar do Excel. Linhas com # são ignoradas.
//
//  Colunas:
//   1 tipo          esmaltado | tiw | litz
//   2 nome          como aparece nos resultados (ex.: AWG26, TIW 0,40, 40/38)
//   3 AWG           AWG do fio (esmaltado) ou do fio elementar (litz); vazio para TIW em mm
//   4 Ø cobre (mm)  diâmetro do cobre do fio (esmaltado/TIW) ou do fio elementar (litz)
//   5 Ø externo (mm) diâmetro externo com isolação (litz: diâmetro do cordão)
//   6 fios          número de fios elementares (só litz)
//   7 usar          1 = o otimizador pode escolher; 0 = fica fora
//
//  Esmaltados e TIW: o otimizador também monta arranjos manuais com 1 até "Fios em paralelo" fios
//  lado a lado. Litz: são cordões comerciais já trançados (até 2 em paralelo). Por padrão só entram
//  litz de AWG38; inclua outras construções com usar = 1.
// ============================================================================
var TABELA_FIOS = `
# tipo; nome; AWG; Ø cobre; Ø externo; fios; usar
esmaltado; AWG14; 14; 1.6277; 1.714; ; 1
esmaltado; AWG15; 15; 1.4495; 1.532; ; 1
esmaltado; AWG16; 16; 1.2908; 1.369; ; 1
esmaltado; AWG17; 17; 1.1495; 1.224; ; 1
esmaltado; AWG18; 18; 1.0237; 1.095; ; 1
esmaltado; AWG19; 19; 0.9116; 0.980; ; 1
esmaltado; AWG20; 20; 0.8118; 0.879; ; 1
esmaltado; AWG21; 21; 0.7229; 0.787; ; 1
esmaltado; AWG22; 22; 0.6438; 0.701; ; 1
esmaltado; AWG23; 23; 0.5733; 0.632; ; 1
esmaltado; AWG24; 24; 0.5106; 0.566; ; 1
esmaltado; AWG25; 25; 0.4547; 0.505; ; 1
esmaltado; AWG26; 26; 0.4049; 0.452; ; 1
esmaltado; AWG27; 27; 0.3606; 0.409; ; 1
esmaltado; AWG28; 28; 0.3211; 0.366; ; 1
esmaltado; AWG29; 29; 0.2859; 0.330; ; 1
esmaltado; AWG30; 30; 0.2546; 0.295; ; 1
esmaltado; AWG31; 31; 0.2268; 0.267; ; 1
esmaltado; AWG32; 32; 0.2019; 0.241; ; 1
esmaltado; AWG33; 33; 0.1798; 0.216; ; 1
esmaltado; AWG34; 34; 0.1601; 0.190; ; 1
esmaltado; AWG35; 35; 0.1426; 0.170; ; 1
esmaltado; AWG36; 36; 0.1270; 0.152; ; 1
esmaltado; AWG37; 37; 0.1131; 0.140; ; 1
esmaltado; AWG38; 38; 0.1007; 0.124; ; 1
esmaltado; AWG39; 39; 0.0897; 0.109; ; 1
esmaltado; AWG40; 40; 0.0799; 0.097; ; 1
esmaltado; AWG41; 41; 0.0711; 0.086; ; 1
esmaltado; AWG42; 42; 0.0633; 0.076; ; 1
tiw; TIW 0,20; ; 0.20; 0.417; ; 1
tiw; TIW 0,21; ; 0.21; 0.427; ; 1
tiw; TIW 0,22; ; 0.22; 0.437; ; 1
tiw; TIW 0,23; ; 0.23; 0.447; ; 1
tiw; TIW 0,24; ; 0.24; 0.457; ; 1
tiw; TIW 0,25; ; 0.25; 0.467; ; 1
tiw; TIW 0,26; ; 0.26; 0.477; ; 1
tiw; TIW 0,27; ; 0.27; 0.487; ; 1
tiw; TIW 0,28; ; 0.28; 0.497; ; 1
tiw; TIW 0,29; ; 0.29; 0.507; ; 1
tiw; TIW 0,30; ; 0.30; 0.520; ; 1
tiw; TIW 0,32; ; 0.32; 0.540; ; 1
tiw; TIW 0,35; ; 0.35; 0.570; ; 1
tiw; TIW 0,37; ; 0.37; 0.590; ; 1
tiw; TIW 0,40; ; 0.40; 0.625; ; 1
tiw; TIW 0,45; ; 0.45; 0.675; ; 1
tiw; TIW 0,50; ; 0.50; 0.725; ; 1
tiw; TIW 0,55; ; 0.55; 0.775; ; 1
tiw; TIW 0,60; ; 0.60; 0.825; ; 1
tiw; TIW 0,65; ; 0.65; 0.875; ; 1
tiw; TIW 0,70; ; 0.70; 0.925; ; 1
tiw; TIW 0,75; ; 0.75; 0.975; ; 1
tiw; TIW 0,80; ; 0.80; 1.030; ; 1
tiw; TIW 0,85; ; 0.85; 1.080; ; 1
tiw; TIW 0,90; ; 0.90; 1.130; ; 1
tiw; TIW 0,95; ; 0.95; 1.180; ; 1
tiw; TIW 1,00; ; 1.00; 1.230; ; 1
litz; 16/38; 38; 0.1007; 0.533; 16; 1
litz; 25/38; 38; 0.1007; 0.660; 25; 1
litz; 40/38; 38; 0.1007; 0.838; 40; 1
litz; 64/38; 38; 0.1007; 1.067; 64; 1
litz; 100/38; 38; 0.1007; 1.321; 100; 1
litz; 162/38; 38; 0.1007; 1.803; 162; 1
litz; 260/38; 38; 0.1007; 2.286; 260; 1
`;
