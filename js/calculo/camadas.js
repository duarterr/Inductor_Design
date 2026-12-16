// ===================================================================
//  Modelo em camadas da janela (EWALD, 2026, cap. 3 e 4): campo magnético, energia, indutâncias
//  e perdas no cobre de enrolamentos em que uma camada fica sobre a outra.
//
//  A janela (altura h, largura W, da face da perna central à perna externa) é uma pilha de
//  camadas na direção x: não condutoras (NC: carretel, fitas, esmalte, ar) e parcialmente
//  condutoras (PC: fio redondo ou litz, com a corrente da camada espalhada na sua largura de
//  cobre). O entreferro vira uma folha de corrente K na face da perna (eq. 3.41). Em cada
//  camada, o potencial é a parte média ψ0 (campo de dispersão, Ampère 1D) mais uma série de
//  cossenos em y com kn = nπ/h (eq. 3.44 e 3.46), cujos coeficientes saem da continuidade de
//  Hy e Bx entre camadas (eq. 3.62 a 3.66).
//
//  Implementação:
//   · com todas as camadas NC ou PC, a constante de propagação é kn em todas, e o sistema
//     2M × 2M de cada harmônico espacial se resolve por recorrência (B para fora, A para
//     dentro), estável e em tempo proporcional ao número de camadas; A está referido à face
//     externa de cada camada, para que nenhuma exponencial passe de 1
//   · extensão desta ferramenta: a camada PC pode ocupar só parte da altura (y1…y2, a largura
//     útil do carretel ou uma camada incompleta); a densidade de corrente entra então também nos
//     harmônicos (termo particular −Jn/kn²). Com y1 = 0 e y2 = h, é exatamente a tese
//   · o campo é linear nas correntes: guarda-se, por camada, a matriz de energia G[i][j] =
//     ∫∫ Hi·Hj dA por corrente unitária de cada enrolamento (por metro, G0, e com peso radial,
//     G1, para os trechos curvos), e daí saem indutâncias (W = µ0/4 · Iᴴ G I), o campo médio
//     quadrático de cada camada (eq. 3.52) e as perdas por proximidade (eq. 3.53)
//   · trechos retos (comprimento L) e curvos (ângulo θ em torno de um eixo a r0 da face da
//     perna) como na fig. 3.7, com o mesmo campo da janela em todos
//   · perdas no condutor redondo: pelicular e proximidade de Bessel (eq. 3.22 e 3.28); litz:
//     filamentos com o campo interno do feixe (eq. 3.38 e 3.39)
//   · indutância do núcleo e do entreferro com o fator de correção da permeabilidade Cµ
//     (eq. 4.21 e 4.25)
//  Folha (camadas FC, eq. 3.54 a 3.58) ainda não: a camada de folha entra como PC no campo e
//  nas indutâncias, e as perdas dela ficam com o modelo 1D (Dowell).
// ===================================================================
class ModeloCamadas {
  constructor() {
    this.NH = 300; // harmônicos espaciais da série de cossenos
  }

  // pilha de camadas de x = 0 (face da perna central) a x = W (perna externa).
  //  cond: trechos condutores { x1, x2, y1, y2, w (enrolamento), NI (ampère-espiras do trecho
  //  por A do enrolamento) }. Trechos com o mesmo x1 formam uma camada só (enrolamentos diferentes
  //  em alturas diferentes da mesma coluna). Devolve [{ x, b, pc, seg: [{ i (índice em cond), w,
  //  NI, y1, y2 }] }]
  pilha(W, cond) {
    const P = [], ord = cond.map((c, i) => ({ c, i })).sort((a, b) => a.c.x1 - b.c.x1);
    let x = 0;
    for (const { c, i } of ord) {
      const ult = P[P.length - 1], sg = { i, w: c.w, NI: c.NI, y1: c.y1, y2: c.y2 };
      if (ult && ult.pc && Math.abs(c.x1 - ult.x0) < 1e-9) { ult.seg.push(sg); continue; }
      const x1 = Math.max(c.x1, x), x2 = Math.max(c.x2, x1 + 1e-9);
      if (x1 > x + 1e-12) P.push({ x, b: x1 - x, pc: false });
      P.push({ x: x1, x0: c.x1, b: x2 - x1, pc: true, seg: [sg] });
      x = x2;
    }
    if (W > x + 1e-12) P.push({ x, b: W - x, pc: false });
    return P;
  }

  // integrais de exponenciais em [0, b] sem cancelamento para u = k·b pequeno
  //  ex1(u) = (1 − e^−u)/u ; ex2(u) = (1 − e^−u·(1+u))/u² ; ex3(u) = (u − 1 + e^−u)/u²
  ex1(u) { return u < 1e-3 ? 1 - u / 2 + (u * u) / 6 : -Math.expm1(-u) / u; }
  ex2(u) { return u < 1e-2 ? 0.5 - u / 3 + (u * u) / 8 - (u * u * u) / 30 : (-Math.expm1(-u) - u * Math.exp(-u)) / (u * u); }
  ex3(u) { return u < 1e-2 ? 0.5 - u / 6 + (u * u) / 24 - (u * u * u) / 120 : (u + Math.expm1(-u)) / (u * u); }

  // matrizes de energia por camada para fontes unitárias: as correntes dos nW enrolamentos e, com
  //  entreferro, uma fonte a mais (índice nW): a folha de corrente do entreferro para 1 A·esp de MMF
  //  com Cµ = 1 (K = −1/lg na faixa y…y+g). Separada, a folha entra depois com a amplitude
  //  Cµ·Σθi·Ii (reduzir), e trocar lg não exige refazer o campo (só a forma da faixa muda, pouco).
  //  jan = { h, W }; P = pilha; gap = { y, g, K } ou null.
  //  Devolve { G0, G1, nS }: por camada, Float64Array(nS²) com ∫∫ Hi·Hj dA por metro (G0) e com o
  //  peso radial (x_m + x̂) (G1), em m² e m³ por A²
  energias(jan, P, nW, gap) {
    const nS = nW + (gap ? 1 : 0);
    const h = jan.h, M = P.length, NH = this.NH, nn = nS * nS;
    nW = nS; // daqui em diante, nW conta as fontes (a folha não tem corrente nas camadas)
    const G0 = P.map(() => new Float64Array(nn)), G1 = P.map(() => new Float64Array(nn));
    // parte média: H na entrada de cada camada e J da camada, por enrolamento (eq. 3.48 e 3.43)
    const H = P.map(() => new Float64Array(nW)), J = P.map(() => new Float64Array(nW));
    const acc = new Float64Array(nW);
    for (let m = M - 1; m >= 0; m--) {
      const L = P[m];
      if (L.pc) for (const g of L.seg) { acc[g.w] += g.NI; J[m][g.w] += g.NI / (L.b * h); }
      for (let i = 0; i < nW; i++) H[m][i] = -acc[i] / h;
    }
    for (let m = 0; m < M; m++) {
      const b = P[m].b, xm = P[m].x, Hm = H[m], Jm = J[m], g0 = G0[m], g1 = G1[m];
      const b2 = b * b, b3 = b2 * b, b4 = b3 * b;
      for (let i = 0; i < nW; i++) for (let j = 0; j < nW; j++) {
        const hh = Hm[i] * Hm[j], hj = Hm[i] * Jm[j] + Hm[j] * Jm[i], jj = Jm[i] * Jm[j];
        const s0 = b * hh + (b2 / 2) * hj + (b3 / 3) * jj;
        g0[i * nW + j] += h * s0;
        g1[i * nW + j] += h * (xm * s0 + (b2 / 2) * hh + (b3 / 3) * hj + (b4 / 4) * jj);
      }
    }
    // harmônicos espaciais
    const E = new Float64Array(M), c = new Float64Array(M * nW), A = new Float64Array(M * nW), B = new Float64Array(M * nW);
    const bs = new Float64Array(M), bc = new Float64Array(M), as = new Float64Array(M), acn = new Float64Array(M), dl = new Float64Array(M);
    for (let n = 1; n <= NH; n++) {
      const k = (n * Math.PI) / h;
      for (let m = 0; m < M; m++) E[m] = Math.exp(-k * P[m].b);
      // folha do entreferro: derivada na face da perna por A·esp de MMF (eq. 3.62)
      const kn = gap ? ((2 * gap.K) / (k * h)) * (Math.sin(k * (gap.y + gap.g)) - Math.sin(k * gap.y)) : 0;
      // termo particular das camadas PC: c = −Jn/k², Jn = cosseno n da densidade de corrente
      c.fill(0);
      for (let m = 0; m < M; m++) {
        const L = P[m];
        if (!L.pc) continue;
        for (const g of L.seg) {
          const Js = g.NI / (L.b * (g.y2 - g.y1)), Jn = ((2 * Js) / (k * h)) * (Math.sin(k * g.y2) - Math.sin(k * g.y1));
          c[m * nW + g.w] -= Jn / (k * k);
        }
      }
      // recorrência por enrolamento: B_{m+1} = B_m·E_m − δ_m (para fora), A_m = A_{m+1}·E_{m+1} + δ_m
      //  (para dentro), δ_m = k·(c_{m+1} − c_m)/2; A_M = B_M·E_M (perna externa) e
      //  A_1·E_1 − B_1 = bn (face da perna), com B_1 = s
      for (let i = 0; i < nW; i++) {
        const bn = gap && i === nS - 1 ? kn : 0;
        for (let m = 0; m < M - 1; m++) dl[m] = (k * (c[(m + 1) * nW + i] - c[m * nW + i])) / 2;
        bs[0] = 1; bc[0] = 0;
        for (let m = 0; m < M - 1; m++) { bs[m + 1] = bs[m] * E[m]; bc[m + 1] = bc[m] * E[m] - dl[m]; }
        as[M - 1] = bs[M - 1] * E[M - 1]; acn[M - 1] = bc[M - 1] * E[M - 1];
        for (let m = M - 2; m >= 0; m--) { as[m] = as[m + 1] * E[m + 1]; acn[m] = acn[m + 1] * E[m + 1] + dl[m]; }
        const s = (bn - acn[0] * E[0]) / (as[0] * E[0] - 1);
        for (let m = 0; m < M; m++) { A[m * nW + i] = as[m] * s + acn[m]; B[m * nW + i] = bs[m] * s + bc[m]; }
      }
      // energia do harmônico em cada camada: ½∫(k²ψiψj + ψi'ψj') dx; os termos cruzados A·B se
      //  anulam (e^{k(x−b)}·e^{−kx} é constante e entra com sinais opostos)
      let maxRel = 0;
      for (let m = 0; m < M; m++) {
        const b = P[m].b, xm = P[m].x, u = k * b;
        const I2 = b * this.ex1(2 * u);              // ∫e^{2k(x−b)} = ∫e^{−2kx}
        const I1 = b * this.ex1(u);                  // ∫e^{k(x−b)} = ∫e^{−kx}
        const I2xA = b * b * this.ex3(2 * u);        // ∫x·e^{2k(x−b)}
        const I2xB = b * b * this.ex2(2 * u);        // ∫x·e^{−2kx}
        const I1xA = b * b * this.ex3(u);            // ∫x·e^{k(x−b)}
        const I1xB = b * b * this.ex2(u);            // ∫x·e^{−kx}
        const g0 = G0[m], g1 = G1[m], o = m * nW;
        for (let i = 0; i < nW; i++) {
          const Ai = A[o + i], Bi = B[o + i], ci = c[o + i];
          for (let j = i; j < nW; j++) {
            const Aj = A[o + j], Bj = B[o + j], cj = c[o + j];
            const s0 = Ai * Aj * I2 + Bi * Bj * I2 + 0.5 * k * ((ci * Aj + cj * Ai) * I1 + (ci * Bj + cj * Bi) * I1) + 0.5 * k * k * ci * cj * b;
            const sx = Ai * Aj * I2xA + Bi * Bj * I2xB + 0.5 * k * ((ci * Aj + cj * Ai) * I1xA + (ci * Bj + cj * Bi) * I1xB) + 0.5 * k * k * ci * cj * (b * b) / 2;
            const v0 = h * s0, v1 = h * (xm * s0 + sx);
            g0[i * nW + j] += v0; g1[i * nW + j] += v1;
            if (j !== i) { g0[j * nW + i] += v0; g1[j * nW + i] += v1; }
            if (i === j && Math.abs(g0[i * nW + i]) > 0) maxRel = Math.max(maxRel, Math.abs(v0 / g0[i * nW + i]));
          }
        }
      }
      // a folha do entreferro converge devagar na camada junto à perna: com 1e-7 por harmônico, o L
      //  do exemplo E20 caía 0,4%; 1e-9 (ou o limite NH) mantém a cauda
      if (n > 20 && maxRel < 1e-9) break;
    }
    return { G0, G1, nS };
  }

  // matriz nW×nW de uma matriz de fontes (nW+1)², com a folha do entreferro de amplitude a·Σθj·Ij
  //  (a = Cµ): G = Gww + a·(Gwg·θᵀ + θ·Gwgᵀ) + a²·Ggg·θ·θᵀ
  reduzir(Gx, nW, theta, a) {
    if (Gx.length === nW * nW) return Gx;
    const nS = nW + 1, G = new Float64Array(nW * nW), gg = Gx[nS * nS - 1];
    for (let i = 0; i < nW; i++) for (let j = 0; j < nW; j++)
      G[i * nW + j] = Gx[i * nS + j] + a * (theta[i] * Gx[nW * nS + j] + theta[j] * Gx[i * nS + nW]) + a * a * theta[i] * theta[j] * gg;
    return G;
  }

  // campo da estrutura com a forma de faixa do entreferro lg (guardado em est._base e reaproveitado
  //  enquanto lg ficar a menos de 10% dele): matrizes de fontes por camada e somadas nos trechos
  base(est, lg) {
    const b = est._base, comGap = lg > 0;
    if (b && b.comGap === comGap && (!comGap || Math.abs(Math.log(lg / b.lg)) < 0.1)) return b;
    const P = est.P || (est.P = this.pilha(est.jan.W, est.cond));
    const gap = comGap ? { y: est.yg - lg / 2, g: lg, K: -1 / lg } : null;
    const { G0, G1, nS } = this.energias(est.jan, P, est.nW, gap);
    const Gw = new Float64Array(nS * nS);
    P.forEach((_, m) => { const g = this.noTrechos(G0[m], G1[m], est.trechos, nS); for (let q = 0; q < Gw.length; q++) Gw[q] += g[q]; });
    return (est._base = { comGap, lg, P, G0, G1, Gw, nS });
  }

  // indutância L[w][w] (H) para o entreferro lg com o campo da base b (forma da faixa fixa)
  Lrapida(est, b, w, lg) {
    const f = this.folha(lg, est.nuc), nW = est.nW, nS = b.nS, t = est.theta;
    if (nS === nW) return MU0 * (b.Gw[w * nW + w] + f.nucleo * t[w] * t[w]);
    const gw = b.Gw[w * nS + nW], gg = b.Gw[nS * nS - 1];
    return MU0 * (b.Gw[w * nS + w] + 2 * f.Cmu * t[w] * gw + f.Cmu * f.Cmu * t[w] * t[w] * gg + f.nucleo * t[w] * t[w]);
  }

  // soma das matrizes de energia nos trechos: retos { L } e curvos { th, r0 }. Devolve Float64Array(nW²)
  noTrechos(G0, G1, trechos, nW) {
    const out = new Float64Array(nW * nW);
    for (const t of trechos) {
      for (let q = 0; q < out.length; q++) out[q] += t.L ? t.L * G0[q] : t.th * (t.r0 * G0[q] + G1[q]);
    }
    return out;
  }
  // comprimento médio de espira da camada que começa em x com largura b
  mlt(trechos, x, b) { return trechos.reduce((s, t) => s + (t.L ? t.L : t.th * (t.r0 + x + b / 2)), 0); }

  // fator de correção da permeabilidade (eq. 4.21) e folha de corrente por A·esp (eq. 3.41)
  folha(lg, nuc) {
    if (!(lg > 0)) return { Cmu: 1, K: 0, nucleo: (nuc.mur * nuc.Ve) / (nuc.le * nuc.le) };
    const Cmu = 1 / (1 + nuc.le / (nuc.mur * lg));
    // energia no núcleo e no entreferro por (A·esp)²: Cµ²/lg²·(Vg + Ve/µr) (eq. 4.25, sem µ0)
    return { Cmu, K: -Cmu / lg, nucleo: ((Cmu * Cmu) / (lg * lg)) * (nuc.Ag * lg + nuc.Ve / nuc.mur) };
  }

  // estrutura completa para um entreferro lg: { P, G0, G1, Gw (janela, nos trechos), L (H) }
  //  est = { jan: { h, W }, cond, nW, theta, trechos, nuc: { le, Ve, Ag, mur }, yg (centro do entreferro) }
  resolver(est, lg) {
    const b = this.base(est, lg), P = b.P, nW = est.nW;
    const f = this.folha(lg, est.nuc), red = (G) => this.reduzir(G, nW, est.theta, f.Cmu);
    const G0 = b.G0.map(red), G1 = b.G1.map(red), Gw = red(b.Gw);
    const L = [];
    for (let i = 0; i < nW; i++) {
      L.push([]);
      for (let j = 0; j < nW; j++) L[i].push(MU0 * (Gw[i * nW + j] + f.nucleo * est.theta[i] * est.theta[j]));
    }
    return { P, G0, G1, Gw, L, Cmu: f.Cmu, lg };
  }

  // entreferro que dá L[w][w] = Lalvo (bisseção no log de lg, partindo de lg0). O campo é resolvido
  //  uma vez com a faixa do entreferro de lg0 e a raiz sai da conta escalar (Lrapida); se a raiz cai
  //  a mais de 10% de lg0, refaz uma vez com a faixa dela
  entreferroPara(est, w, Lalvo, lg0) {
    let lg = this.raizEntreferro(est, this.base(est, lg0), w, Lalvo, lg0);
    if (lg > 0 && Math.abs(Math.log(lg / lg0)) >= 0.1) lg = this.raizEntreferro(est, this.base(est, lg), w, Lalvo, lg);
    return lg;
  }
  raizEntreferro(est, base, w, Lalvo, lg0) {
    const Lw = (lg) => this.Lrapida(est, base, w, lg);
    let a = Math.max(lg0 || 1e-4, 1e-6) / 4, b = Math.max(lg0 || 1e-4, 1e-6) * 4;
    let La = Lw(a), Lb = Lw(b);
    for (let t = 0; t < 30 && La < Lalvo; t++) { a /= 4; La = Lw(a); }
    for (let t = 0; t < 30 && Lb > Lalvo; t++) { b *= 4; Lb = Lw(b); }
    if (!(La >= Lalvo && Lb <= Lalvo)) return NaN;
    for (let t = 0; t < 40; t++) {
      // interpolação em log-log (L ≈ c/lg) com salvaguarda de bisseção
      let m = Math.exp(Math.log(a) + (Math.log(La / Lalvo) / Math.log(La / Lb)) * (Math.log(b) - Math.log(a)));
      if (!(m > a && m < b)) m = Math.sqrt(a * b);
      const Lm = Lw(m);
      if (Math.abs(Lm / Lalvo - 1) < 1e-6) return m;
      if (Lm > Lalvo) { a = m; La = Lm; } else { b = m; Lb = Lm; }
      if (b / a - 1 < 1e-7) break;
    }
    return Math.sqrt(a * b);
  }

  // fatores de Bessel de um condutor redondo de raio rs na frequência f (ρ = resistividade):
  //  F = Rca/Rcc pelicular (eq. 3.22) e G (W/m por (A/m)² de pico) da proximidade (eq. 3.28)
  besselFG(f, rs, rho) {
    if (!(f > 0)) return { F: 1, G: 0 };
    const d = Math.sqrt(rho / (Math.PI * f * MU0)), x = rs / d;
    if (x > 35) return { F: x / 2, G: 2 * Math.PI * rho * x };
    const z = [x, x], z2 = [0, 2 * x * x];
    let t0 = [1, 0], t1 = [z[0] / 2, z[1] / 2], s0 = [1, 0], s1 = [t1[0], t1[1]];
    const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
    for (let k = 1; k < 200; k++) {
      const q = mul(t0, z2); t0 = [q[0] / (4 * k * k), q[1] / (4 * k * k)];
      const r = mul(t1, z2); t1 = [r[0] / (4 * k * (k + 1)), r[1] / (4 * k * (k + 1))];
      s0 = [s0[0] + t0[0], s0[1] + t0[1]]; s1 = [s1[0] + t1[0], s1[1] + t1[1]];
      if (Math.abs(t0[0]) + Math.abs(t0[1]) < 1e-17 * (Math.abs(s0[0]) + Math.abs(s0[1]))) break;
    }
    const div = (a, b) => { const m = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / m, (a[1] * b[0] - a[0] * b[1]) / m]; };
    return { F: mul(z, div(s0, s1))[0] / 2, G: 2 * Math.PI * rho * mul(z, div(s1, s0))[0] };
  }

  // perdas (W) por camada condutora e por enrolamento.
  //  sol = resolver(…); est.cond[i].fio = { tipo: "round" | "litz" | "foil", rs (raio do cobre ou do
  //  filamento), ns (filamentos), rd (raio externo do litz), npar, N (espiras na camada), fr (fração
  //  da corrente do enrolamento em cada espira) }; fas[w] = { dc, re[], im[] } amplitudes de PICO;
  //  f0 = fundamental; rho(i) = resistividade da camada condutora i (permite temperatura por camada)
  perdas(est, sol, fas, f0, rho) {
    const nW = est.nW, P = sol.P, h = est.jan.h, NHf = fas[0].re.length - 1;
    const Pc = new Float64Array(est.cond.length), Pw = new Float64Array(nW);
    // fatores de Bessel guardados entre chamadas (mesmos fios e frequência em muitos projetos), com ρ
    //  arredondada a 0,2% (cerca de 0,5 °C): o erro em F e G fica abaixo de 0,1%
    const cache = this._bessel || (this._bessel = new Map());
    if (cache.size > 20000) cache.clear();
    // o campo médio quadrático é o da camada inteira, também quando ela tem trechos de enrolamentos diferentes
    P.forEach((L, m) => { if (L.pc) for (const sg of L.seg) {
      const cd = est.cond[sg.i], fio = cd.fio;
      if (fio.tipo === "foil") continue; // folha: fica com o modelo 1D
      const w = sg.w, r = rho(sg.i), Ge = this.noTrechos(sol.G0[m], sol.G1[m], est.trechos, nW), mlt = this.mlt(est.trechos, L.x, L.b);
      const ns = fio.ns || 1, ncond = cd.N * (fio.npar || 1), Rdc = r / (ns * Math.PI * fio.rs * fio.rs);
      const ic = cd.fr / (fio.npar || 1); // corrente do condutor por A do enrolamento
      let p = Rdc * Math.pow(fas[w].dc * ic, 2) * mlt * ncond;
      for (let n = 1; n <= NHf; n++) {
        const yr = fas[w].re[n] * ic, yi = fas[w].im[n] * ic, I2 = yr * yr + yi * yi;
        // campo médio quadrático da camada × comprimento: Σ Re(Ii·Ij*)·Ge[i][j] / (b·h) (eq. 3.52)
        let He2L = 0;
        for (let i = 0; i < nW; i++) for (let j = 0; j < nW; j++) {
          const g = Ge[i * nW + j];
          if (g) He2L += (fas[i].re[n] * fas[j].re[n] + fas[i].im[n] * fas[j].im[n]) * g;
        }
        He2L /= L.b * h;
        const rq = Math.exp(Math.round(Math.log(r) / 0.002) * 0.002), key = fio.rs + "|" + n * f0 + "|" + rq;
        let fg = cache.get(key);
        if (!fg) { fg = this.besselFG(n * f0, fio.rs, rq); cache.set(key, fg); }
        // pelicular (por filamento, no litz) + proximidade externa e, no litz, do campo interno do feixe
        let pp = 0.5 * I2 * Rdc * fg.F * mlt + ns * fg.G * Math.max(0, He2L);
        if (fio.tipo === "litz") pp += ns * fg.G * (I2 / (8 * Math.PI * Math.PI * fio.rd * fio.rd)) * mlt;
        p += pp * ncond;
      }
      Pc[sg.i] = p; Pw[w] += p;
    } });
    return { Pc, Pw };
  }

  // série de Fourier de uma forma de onda amostrada em um período: { dc, re[], im[] } de PICO até NH
  harmonicosSinal(i, NH) {
    const n = i.length, re = new Float64Array(NH + 1), im = new Float64Array(NH + 1);
    let dc = 0;
    for (let k = 0; k < n; k++) dc += i[k];
    dc /= n;
    for (let h = 1; h <= NH; h++) {
      let a = 0, b = 0;
      for (let k = 0; k < n; k++) { const th = (2 * Math.PI * h * k) / n; a += i[k] * Math.cos(th); b -= i[k] * Math.sin(th); }
      re[h] = (2 * a) / n; im[h] = (2 * b) / n;
    }
    return { dc, re, im };
  }
}
