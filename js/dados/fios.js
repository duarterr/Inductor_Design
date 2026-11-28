// ============================================================================
//  TABELA DE FIOS — edite à vontade, uma linha por fio
// ============================================================================
//  Separador: ponto e vírgula (;). Pode colar do Excel. Linhas com # são ignoradas.
//
//  Colunas:
//   1 tipo          esmaltado | tiw | litz | foil
//   2 nome          como aparece nos resultados (ex.: AWG26, TIW 0,40, 40/38)
//   3 AWG           AWG do fio (esmaltado) ou do fio elementar (litz); vazio para TIW/folha
//   4 Ø cobre (mm)  diâmetro do cobre do fio (esmaltado/TIW) ou do fio elementar (litz)
//   5 Ø externo (mm) diâmetro externo com isolação (litz: diâmetro do cordão)
//   6 fios          número de fios elementares (só litz)
//
//  Folha: espessura do cobre na coluna 4; largura definida pela janela util do carretel.
//  Esmaltados e TIW: o otimizador também monta arranjos manuais com 1 até "Fios em paralelo" fios
//  lado a lado. Litz: são cordões comerciais já trançados (até 2 em paralelo). Quais fios o otimizador
//  usa se escolhe no app, no card "Núcleos, materiais e fios" (faixa de AWG, paralelo e litz).
// ============================================================================
var TABELA_FIOS = `
# tipo; nome; AWG; cobre/espessura; externo; fios
esmaltado; AWG14; 14; 1.6277; 1.714; 
esmaltado; AWG15; 15; 1.4495; 1.532; 
esmaltado; AWG16; 16; 1.2908; 1.369; 
esmaltado; AWG17; 17; 1.1495; 1.224; 
esmaltado; AWG18; 18; 1.0237; 1.095; 
esmaltado; AWG19; 19; 0.9116; 0.980; 
esmaltado; AWG20; 20; 0.8118; 0.879; 
esmaltado; AWG21; 21; 0.7229; 0.787; 
esmaltado; AWG22; 22; 0.6438; 0.701; 
esmaltado; AWG23; 23; 0.5733; 0.632; 
esmaltado; AWG24; 24; 0.5106; 0.566; 
esmaltado; AWG25; 25; 0.4547; 0.505; 
esmaltado; AWG26; 26; 0.4049; 0.452; 
esmaltado; AWG27; 27; 0.3606; 0.409; 
esmaltado; AWG28; 28; 0.3211; 0.366; 
esmaltado; AWG29; 29; 0.2859; 0.330; 
esmaltado; AWG30; 30; 0.2546; 0.295; 
esmaltado; AWG31; 31; 0.2268; 0.267; 
esmaltado; AWG32; 32; 0.2019; 0.241; 
esmaltado; AWG33; 33; 0.1798; 0.216; 
esmaltado; AWG34; 34; 0.1601; 0.190; 
esmaltado; AWG35; 35; 0.1426; 0.170; 
esmaltado; AWG36; 36; 0.1270; 0.152; 
esmaltado; AWG37; 37; 0.1131; 0.140; 
esmaltado; AWG38; 38; 0.1007; 0.124; 
esmaltado; AWG39; 39; 0.0897; 0.109; 
esmaltado; AWG40; 40; 0.0799; 0.097; 
esmaltado; AWG41; 41; 0.0711; 0.086; 
esmaltado; AWG42; 42; 0.0633; 0.076; 
tiw; TIW 0,20; ; 0.20; 0.417; 
tiw; TIW 0,21; ; 0.21; 0.427; 
tiw; TIW 0,22; ; 0.22; 0.437; 
tiw; TIW 0,23; ; 0.23; 0.447; 
tiw; TIW 0,24; ; 0.24; 0.457; 
tiw; TIW 0,25; ; 0.25; 0.467; 
tiw; TIW 0,26; ; 0.26; 0.477; 
tiw; TIW 0,27; ; 0.27; 0.487; 
tiw; TIW 0,28; ; 0.28; 0.497; 
tiw; TIW 0,29; ; 0.29; 0.507; 
tiw; TIW 0,30; ; 0.30; 0.520; 
tiw; TIW 0,32; ; 0.32; 0.540; 
tiw; TIW 0,35; ; 0.35; 0.570; 
tiw; TIW 0,37; ; 0.37; 0.590; 
tiw; TIW 0,40; ; 0.40; 0.625; 
tiw; TIW 0,45; ; 0.45; 0.675; 
tiw; TIW 0,50; ; 0.50; 0.725; 
tiw; TIW 0,55; ; 0.55; 0.775; 
tiw; TIW 0,60; ; 0.60; 0.825; 
tiw; TIW 0,65; ; 0.65; 0.875; 
tiw; TIW 0,70; ; 0.70; 0.925; 
tiw; TIW 0,75; ; 0.75; 0.975; 
tiw; TIW 0,80; ; 0.80; 1.030; 
tiw; TIW 0,85; ; 0.85; 1.080; 
tiw; TIW 0,90; ; 0.90; 1.130; 
tiw; TIW 0,95; ; 0.95; 1.180; 
tiw; TIW 1,00; ; 1.00; 1.230; 
litz; 16/38; 38; 0.1007; 0.533; 16
litz; 25/38; 38; 0.1007; 0.660; 25
litz; 40/38; 38; 0.1007; 0.838; 40
litz; 64/38; 38; 0.1007; 1.067; 64
litz; 100/38; 38; 0.1007; 1.321; 100
litz; 162/38; 38; 0.1007; 1.803; 162
litz; 260/38; 38; 0.1007; 2.286; 260
foil; Folha 0,05; ; 0.05; ; ;
foil; Folha 0,08; ; 0.08; ; ;
foil; Folha 0,10; ; 0.10; ; ;
foil; Folha 0,15; ; 0.15; ; ;
foil; Folha 0,20; ; 0.20; ; ;
`;
