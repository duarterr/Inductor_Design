// ============================================================================
//  GEOMETRIA DO NÚCLEO (janela, perna central e superfícies) — modelo de campo 2D e rede térmica
// ============================================================================
//  A tabela de núcleos (nucleos.js) descreve o carretel; o modelo 2D precisa também da janela
//  do núcleo e da perna central. Medidas IEC 62317 dos datasheets TDK, em mm, como em
//  ferrite_cores.jsonl do framework de modelagem de magnéticos (J. R. Neusser, BSD-3):
//   C   profundidade do núcleo (E, ETD, PQ)
//   D   meia altura da janela (a janela tem 2·D)
//   E   distância interna entre as pernas externas
//   F   perna central: diâmetro (ETD, PQ) ou largura na direção da janela (E, EFD)
//   F2  EFD: espessura da perna central (a perna da E tem profundidade C)
//   G   PQ: abertura entre as pernas externas (define o ângulo dentro da janela)
//   A   largura externa do núcleo;  B  meia altura externa (o par tem 2·B)
//   Sv  área lateral exposta do par (mm²): faces verticais menos as aberturas da janela
//   St  área do topo (= a da base) (mm²)
//   cov fração do contorno do enrolamento coberta pelas pernas externas (o resto fica ao ar)
//  A, B, Sv, St e cov: do mesmo framework (geometria térmica guardada por família); EFD, que o
//  framework não traz, pelas fórmulas da E com a perna F × F2.
//  O nome casa com a 1ª coluna de nucleos.js sem o sufixo de carretel (" H", " V (…)").
//  Núcleo fora desta tabela: a janela e a perna são estimadas pelo carretel (ver modelo2d.js) e as
//  superfícies pelo Ve (ver redeTermica.js).
// ============================================================================
var GEOMETRIA_NUCLEOS_TXT = `
# nome; família; C; D; E; F; F2; G; A; B; Sv; St; cov
E13/7/4; EE; 3.7; 4.5; 8.9; 3.7; ;; 12.6; 6.5; 263.6; 46.62; 0.2377
E16/8/5; EE; 4.7; 5.7; 11.3; 4.7; ;; 16; 8.2; 421.32; 75.2; 0.2378
E20/10/6; EE; 5.9; 7; 14.1; 5.9; ;; 20.4; 10.1; 667.72; 120.36; 0.2391
E25/13/7; EE; 7.5; 8.7; 17.5; 7.5; ;; 25; 12.8; 1055; 187.5; 0.2442
E32/16/9; EE; 9.5; 11.2; 22.7; 9.5; ;; 32; 16.4; 1705.4; 304; 0.2391
E55/28/21; EE; 21; 18.5; 37.5; 17.2; ;; 55; 27.8; 5676.2; 1155; 0.2996
E65/32/27; EE; 27.4; 22.2; 44.2; 20; ;; 65; 32.8; 8197.9; 1781; 0.3208
EFD15/8/5; EFD; 4.65; 5.5; 11; 5.3; 2.4;; 15; 7.5; 347.5; 69.75; 0.2792
EFD20/10/7; EFD; 6.65; 7.7; 15.4; 8.9; 3.6;; 20; 10; 591.68; 133; 0.2928
EFD25/13/9; EFD; 9.1; 9.3; 18.7; 11.4; 5.2;; 25; 12.5; 1009.4; 227.5; 0.3242
EFD30/15/9; EFD; 9.1; 11.2; 22.4; 14.6; 4.9;; 30; 15; 1342.5; 273; 0.2866
ETD29/16/10; ETD; 9.5; 11; 22.7; 9.5; ;; 29.8; 15.8; 1576.6; 283.1; 0.2749
ETD34/17/11; ETD; 10.8; 11.8; 25.6; 10.8; ;; 34.2; 17.3; 2018.5; 369.36; 0.2773
ETD39/20/13; ETD; 12.5; 14.2; 29.3; 12.5; ;; 39; 20; 2614.8; 487.5; 0.2806
ETD44/22/15; ETD; 14.8; 16.5; 32.5; 14.8; ;; 44; 22.3; 3335.3; 651.2; 0.301
ETD49/25/16; ETD; 16.3; 18.1; 36.1; 16.3; ;; 48.5; 24.7; 4070.2; 790.55; 0.2982
ETD54/28/19; ETD; 18.9; 20.2; 41.2; 18.9; ;; 54.6; 27.6; 5156.4; 1031.9; 0.3034
ETD59/31/22; ETD; 21.6; 22.5; 43.6; 21.6; ;; 59.8; 31; 6685; 1291.7; 0.33
PQ20/20; PQ; 14; 7.15; 18; 8.8; ; 12.5; 20.5; 10.1; 1103.2; 230.3; 0.5113
PQ26/20; PQ; 19; 5.75; 22.5; 12; ; 15.5; 26.5; 10.25; 1673.1; 396.77; 0.5162
PQ26/25; PQ; 19; 8.05; 22.5; 12; ; 15.5; 26.5; 12.38; 1939.1; 396.77; 0.5162
PQ32/20; PQ; 22; 5.75; 27.5; 13.45; ; 19; 32; 10.25; 1902.8; 574.9; 0.5144
PQ32/30; PQ; 22; 10.65; 27.5; 13.45; ; 19; 32; 15.17; 2642.4; 569.96; 0.5144
PQ40/40; PQ; 28; 14.75; 37; 14.9; ; 28; 40.5; 19.9; 4174.6; 833.77; 0.4536
PQ50/50; PQ; 32; 18.05; 44; 20; ; 31.5; 50; 25; 6173.4; 1299.8; 0.492
PQ65/60; PQ; 45; 21; 55; 26; ; 40.8; 65; 30.3; 11023; 2252.8; 0.4679
`;
// nome → { fam, C, D, E, F, F2, G, A, B (mm), Sv, St (mm²), cov }
var GEOMETRIA_NUCLEOS = (() => {
  const T = {};
  GEOMETRIA_NUCLEOS_TXT.split("\n").forEach((l) => {
    l = l.trim();
    if (!l || l.startsWith("#")) return;
    const c = l.split(";").map((s) => s.trim());
    const n = (i) => (c[i] === "" || c[i] === undefined ? null : +c[i].replace(",", "."));
    T[c[0]] = { fam: c[1], C: n(2), D: n(3), E: n(4), F: n(5), F2: n(6), G: n(7), A: n(8), B: n(9), Sv: n(10), St: n(11), cov: n(12) };
  });
  return T;
})();
