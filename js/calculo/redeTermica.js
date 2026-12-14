// ===================================================================
//  Rede térmica do componente (regime permanente), como no capítulo 7 de Ewald (2026) e no
//  framework de modelagem de magnéticos de J. R. Neusser (power_magnetics 0.6.0, BSD-3), cujas
//  resistências esta classe reproduz:
//   nós: corpo do núcleo, perna central e cada bloco de enrolamento (uma camada ou porção);
//   perna central → corpo: condução com geração uniforme, R = h/(12·κ·A) (h = 2D − entreferro);
//   corpo → ambiente: convecção natural nas faces verticais, topo e base + radiação;
//   bloco ↔ bloco: condução pela metade da largura (ou altura) de cada um, κ homogeneizado;
//   bloco interno → perna central: tubo do carretel (κ do carretel) + meia largura do bloco;
//   face externa: a fração coberta pelas pernas externas (cov) troca com o núcleo por condução
//    no ar da fresta + radiação; o resto vai ao ambiente por convecção + radiação;
//   faces axiais (junto às abas): a fração cov vai ao núcleo pela aba do carretel; o resto ao
//    ambiente como placa horizontal.
//  Convecção: Nusselt de Churchill e Chu (placa vertical), placas horizontais e frestas (VDI),
//  com o ar a (Ts + T∞)/2; radiação de Stefan-Boltzmann, secante exata. Resolve por ponto fixo
//  com relaxação (as condutâncias dependem das temperaturas).
//  Unidades SI (m, W, K); temperaturas em °C na interface.
// ===================================================================
class RedeTermica {
  constructor() {
    // materiais e contorno padrão do framework
    this.mat = { kCarretel: 0.2, kCobre: 400, kNucleo: 5, kIsol: 0.41, epsNucleo: 0.9, epsEnrol: 0.8 };
    this.g = 9.80665;
    this.sigma = 5.670374419e-8;
    this.relax = 0.65;
    this.maxIter = 200;
  }

  // ar seco a T (K), 1 atm: gás ideal, Sutherland para µ e k, cp constante
  ar(T) {
    const rho = 101325 / (287.05 * T);
    const mu = 1.716e-5 * Math.pow(T / 273.15, 1.5) * (273.15 + 110.4) / (T + 110.4);
    const k = 0.0241 * Math.pow(T / 273.15, 1.5) * (273.15 + 194) / (T + 194);
    const cp = 1006, nu = mu / rho, a = k / (rho * cp);
    return { k, nu, a, Pr: nu / a, beta: 1 / T };
  }
  rayleigh(dT, L, p) { return (this.g * p.beta * Math.abs(dT) * L * L * L) / (p.nu * p.a); }
  // placa vertical (Churchill e Chu, Eq. 7.11)
  nuVertical(Ra, Pr) { const C1 = Ra * Math.pow(1 + Math.pow(0.492 / Pr, 9 / 16), -16 / 9); return Math.pow(0.825 + 0.387 * Math.pow(C1, 1 / 6), 2); }
  // placa horizontal: topo aquecido (face de cima) ou base (face de baixo)
  nuHorizontal(Ra, Pr, lado) {
    if (lado === "top") { const C2 = Ra * Math.pow(1 + Math.pow(0.322 / Pr, 11 / 20), -20 / 11); return C2 <= 7e4 ? 0.766 * Math.pow(C2, 0.2) : 0.15 * Math.cbrt(C2); }
    const C1 = Ra * Math.pow(1 + Math.pow(0.492 / Pr, 9 / 16), -16 / 9);
    return Math.max(1, 0.6 * Math.pow(C1, 0.2));
  }
  // fresta vertical de largura a e altura H (abaixo de Ra = 1e4, só condução)
  nuFresta(Ra, Pr, H, a) {
    if (Ra > 1e7) return Math.max(1, 0.049 * Math.cbrt(Ra));
    if (Ra > 1e4) return Math.max(1, 0.42 * Math.pow(Pr, 0.012) * Math.pow(Ra, 0.25) * Math.pow(H / a, -0.25));
    return 1;
  }
  // condutância de convecção externa (W/K): superfície a Ts, ar a Ta (K)
  gConveccao(Ts, Ta, A, L, orient) {
    const p = this.ar((Ts + Ta) / 2), dT = Math.max(Math.abs(Ts - Ta), 1e-6), Ra = this.rayleigh(dT, L, p);
    let lado = orient;
    if (orient !== "vertical" && Ts < Ta) lado = orient === "top" ? "bottom" : "top"; // superfície mais fria: inverte
    // Nu ≥ 1: abaixo disso as correlações saem da faixa e fica a condução pura no ar
    const Nu = Math.max(1, orient === "vertical" ? this.nuVertical(Ra, p.Pr) : this.nuHorizontal(Ra, p.Pr, lado));
    return (Nu * p.k * A) / L;
  }
  // radiação (secante exata) entre superfície a Ta e meio a Tb (K)
  gRadiacao(Ta, Tb, A, eps) {
    if (Math.abs(Ta - Tb) < 1e-9) return 4 * eps * this.sigma * A * Ta * Ta * Ta;
    return (eps * this.sigma * A * (Ta ** 4 - Tb ** 4)) / (Ta - Tb);
  }
  epsEfetiva(e1, e2) { return 1 / (1 / e1 + 1 / e2 - 1); }
  // fresta de ar (largura gap) entre o enrolamento e o núcleo: condução/convecção + radiação
  gFresta(Ta, Tb, A, H, gap, eps) {
    const p = this.ar((Ta + Tb) / 2), Ra = this.rayleigh(Ta - Tb, gap, p);
    const Nu = H > 0 ? this.nuFresta(Ra, p.Pr, H, gap) : 1;
    return (Nu * p.k * A) / gap + (eps ? this.gRadiacao(Ta, Tb, A, eps) : 0);
  }

  // condutividade homogeneizada de um bloco de enrolamento (W/m/K): média geométrica entre o cobre
  //  e o isolante, ponderada pela fração de cobre ks (Ewald, 2026, seç. 7.4.4).
  //  litz: ks = n·ds²/D² (como no framework); fio maciço/TIW: fração de cobre na célula quadrada
  //  (extensão, sem validação); folha: série (radial) e paralelo (axial) de cobre e isolação
  condutividade(fio) {
    const M = this.mat;
    if (fio.tipo === "foil") {
      const t = fio.t, ti = fio.tIsol || 0;
      const kr = (t + ti) / (t / M.kCobre + ti / M.kIsol), ka = (t * M.kCobre + ti * M.kIsol) / (t + ti);
      return { kt: kr, ka };
    }
    const ks = fio.tipo === "litz" ? (fio.n * fio.ds * fio.ds) / (fio.D * fio.D) : (Math.PI / 4) * Math.pow(fio.dcu / fio.D, 2);
    const k = Math.pow(M.kCobre, ks) * Math.pow(M.kIsol, 1 - ks);
    return { kt: k, ka: k };
  }

  // monta a rede.
  //  nuc = { Acl, hcl (m, já sem o entreferro), Vcl, Ve (m³), Sv, St (m²), H (altura externa), Ltopo
  //         (comprimento característico do topo), cov }
  //  jan = { ww (largura da janela), hw (altura), tTubo (parede do carretel junto à perna),
  //          abaInf, abaSup (y onde começa e termina a câmara: abas do carretel) }
  //  blocos = [{ x1, x2, y1, y2 (m, x a partir da perna central, y a partir da base da janela),
  //             mlt (espira média), kt, ka, P (W) }]
  //  opcoes.fendaAxial: "ar" (fresta de ar entre a aba e o bloco, como no framework) ou "carretel"
  montar(nuc, jan, blocos, opcoes = {}) {
    const M = this.mat, nB = blocos.length, tol = 1e-9;
    const N = nB + 2, CORPO = 0, PERNA = 1, nb = (i) => i + 2;
    const arestas = [];
    const cte = (a, b, R, tipo) => arestas.push({ a, b, tipo, R });
    // perna central e corpo
    cte(PERNA, CORPO, nuc.hcl / (12 * M.kNucleo * nuc.Acl), "perna");
    arestas.push({ a: CORPO, b: -1, tipo: "nucleo_vertical", conv: { A: nuc.Sv, L: nuc.H, orient: "vertical" }, eps: M.epsNucleo, Rs: 0 });
    arestas.push({ a: CORPO, b: -1, tipo: "nucleo_topo", conv: { A: nuc.St, L: nuc.Ltopo, orient: "top" }, eps: M.epsNucleo, Rs: 0 });
    arestas.push({ a: CORPO, b: -1, tipo: "nucleo_base", conv: { A: nuc.St, L: nuc.Ltopo, orient: "bottom" }, eps: M.epsNucleo, Rs: 0 });
    const ov = (a1, a2, b1, b2) => Math.max(0, Math.min(a2, b2) - Math.max(a1, b1));
    // comprimentos característicos da convecção: medidos no grupo do bloco (b.grupo; no app, a
    //  porção de enrolamento, como um bloco do framework), não em cada camada fina, que inflaria
    //  h = k/L com Nu = 1. Sem grupo, o próprio bloco. Hv = altura do grupo, Wax = espessura
    const grupo = (b, i) => (b.grupo !== undefined ? b.grupo : "#" + i);
    const ext = {};
    blocos.forEach((b, i) => {
      const e = (ext[grupo(b, i)] ||= { x1: Infinity, x2: -Infinity, y1: Infinity, y2: -Infinity });
      e.x1 = Math.min(e.x1, b.x1); e.x2 = Math.max(e.x2, b.x2); e.y1 = Math.min(e.y1, b.y1); e.y2 = Math.max(e.y2, b.y2);
    });
    // trechos de [a, b) não cobertos pela lista de intervalos
    const livre = (a, b, cob) => {
      let s = [[a, b]];
      cob.forEach(([c, d]) => { s = s.flatMap(([u, v]) => (d <= u || c >= v ? [[u, v]] : [[u, Math.max(u, c)], [Math.min(v, d), v]].filter(([p, q]) => q - p > tol))); });
      return s;
    };
    blocos.forEach((b, i) => {
      const w = b.x2 - b.x1, h = b.y2 - b.y1, eg = ext[grupo(b, i)], Hv = eg.y2 - eg.y1, Wax = eg.x2 - eg.x1;
      // vizinhos radiais: o mais próximo para fora em cada trecho de altura
      const fora = blocos.map((o, j) => ({ o, j })).filter(({ o, j }) => j !== i && o.x1 >= b.x2 - tol && ov(b.y1, b.y2, o.y1, o.y2) > tol);
      const xs = [...new Set(fora.map(({ o }) => o.x1))].sort((p, q) => p - q);
      let cobExt = [];
      xs.forEach((x) => {
        fora.filter(({ o }) => o.x1 === x).forEach(({ o, j }) => {
          const tr = livre(Math.max(b.y1, o.y1), Math.min(b.y2, o.y2), cobExt);
          const hh = tr.reduce((s, [p, q]) => s + q - p, 0);
          if (hh <= tol) return;
          const A = hh * (b.mlt + o.mlt) / 2, gap = o.x1 - b.x2;
          cte(nb(i), nb(j), (w / 2) / (b.kt * A) + gap / (M.kCarretel * A) + ((o.x2 - o.x1) / 2) / (o.kt * A), "radial");
          cobExt = cobExt.concat(tr);
        });
      });
      // vizinhos axiais (para cima)
      const cima = blocos.map((o, j) => ({ o, j })).filter(({ o, j }) => j !== i && o.y1 >= b.y2 - tol && ov(b.x1, b.x2, o.x1, o.x2) > tol);
      const ys = [...new Set(cima.map(({ o }) => o.y1))].sort((p, q) => p - q);
      let cobCima = [];
      ys.forEach((y) => {
        cima.filter(({ o }) => o.y1 === y).forEach(({ o, j }) => {
          const tr = livre(Math.max(b.x1, o.x1), Math.min(b.x2, o.x2), cobCima);
          const ww = tr.reduce((s, [p, q]) => s + q - p, 0);
          if (ww <= tol) return;
          const A = ww * (b.mlt + o.mlt) / 2, gap = o.y1 - b.y2;
          cte(nb(i), nb(j), (h / 2) / (b.ka * A) + gap / (M.kCarretel * A) + ((o.y2 - o.y1) / 2) / (o.ka * A), "axial");
          cobCima = cobCima.concat(tr);
        });
      });
      // face interna: se nada há entre o bloco e o tubo do carretel, conduz para a perna central
      const dentro = blocos.some((o, j) => j !== i && o.x2 <= b.x1 + tol && ov(b.y1, b.y2, o.y1, o.y2) > tol);
      if (!dentro) { const A = b.mlt * h; cte(nb(i), PERNA, b.x1 / (M.kCarretel * A) + (w / 2) / (b.kt * A), "perna_central"); }
      // face externa exposta: fração cov para o núcleo (fresta de ar), o resto ao ambiente
      livre(b.y1, b.y2, cobExt).forEach(([p, q]) => {
        const hh = q - p, Lv = b.grupo !== undefined ? Hv : hh, A = b.mlt * hh, gap = Math.max(jan.ww - b.x2, 1e-5);
        if (nuc.cov > 0) arestas.push({ a: nb(i), b: CORPO, tipo: "fresta_externa", fresta: { A: A * nuc.cov, H: hh, gap }, eps: this.epsEfetiva(M.epsEnrol, M.epsNucleo), Rs: (w / 2) / (b.kt * A * nuc.cov) });
        if (nuc.cov < 1) arestas.push({ a: nb(i), b: -1, tipo: "enrolamento_ambiente", conv: { A: A * (1 - nuc.cov), L: Lv, orient: "vertical" }, eps: M.epsEnrol, Rs: (w / 2) / (b.kt * A * (1 - nuc.cov)) });
      });
      // faces axiais expostas (base e topo), voltadas para as abas
      const baixo = blocos.filter((o, j) => j !== i && o.y2 <= b.y1 + tol && ov(b.x1, b.x2, o.x1, o.x2) > tol).map((o) => [o.x1, o.x2]);
      [["bottom", livre(b.x1, b.x2, baixo), b.y1 - jan.abaInf], ["top", livre(b.x1, b.x2, cobCima), jan.hw - jan.abaSup - b.y2]].forEach(([lado, tr, folga]) => {
        tr.forEach(([p, q]) => {
          const ww = q - p, A = ww * b.mlt, Ac = A * nuc.cov, Aa = A - Ac, aba = lado === "bottom" ? jan.abaInf : jan.abaSup;
          if (Ac > 0) {
            const Rs = (h / 2) / (b.ka * Ac) + aba / (M.kCarretel * Ac);
            if (folga > 1e-6 && opcoes.fendaAxial !== "carretel") arestas.push({ a: nb(i), b: CORPO, tipo: "axial_nucleo", fresta: { A: Ac, H: 0, gap: folga }, eps: this.epsEfetiva(M.epsEnrol, M.epsNucleo), Rs });
            else cte(nb(i), CORPO, Rs + Math.max(folga, 0) / (M.kCarretel * Ac), "axial_nucleo");
          }
          if (Aa > 0) { const bb = b.mlt * (1 - nuc.cov); arestas.push({ a: nb(i), b: -1, tipo: "axial_ambiente", conv: { A: Aa, L: (Wax * bb) / (2 * (Wax + bb)), orient: lado }, eps: M.epsEnrol, Rs: (h / 2) / (b.ka * Aa) }); }
        });
      });
    });
    // perdas: núcleo dividido pelo volume da perna central
    const fcl = Math.min(1, nuc.Vcl / nuc.Ve);
    return { N, arestas, fcl, nomes: ["corpo", "perna", ...blocos.map((b, i) => b.nome || "bloco " + (i + 1))] };
  }

  // resolve a rede para perdas Pcore (W) e P de cada bloco (W), ambiente Tamb (°C).
  //  Devolve { T: [°C por nó], Tmax, imax, iter, ok, Q (perdas por nó), R (resistências finais) }
  resolver(rede, Pcore, Pblocos, Tamb) {
    const N = rede.N, Ta = Tamb + 273.15;
    const Q = new Array(N).fill(0);
    Q[0] = Pcore * (1 - rede.fcl); Q[1] = Pcore * rede.fcl;
    Pblocos.forEach((p, i) => (Q[i + 2] = p));
    let T = new Array(N).fill(Ta + 20), it = 0, ok = false, Rf = [];
    for (; it < this.maxIter; it++) {
      const A = Array.from({ length: N }, () => new Array(N).fill(0)), bvec = new Array(N).fill(0);
      Rf = rede.arestas.map((e) => {
        let R;
        if (e.R !== undefined) R = e.R;
        else {
          const Ts = T[e.a], To = e.b < 0 ? Ta : T[e.b];
          let G;
          if (e.conv) G = this.gConveccao(Ts, To, e.conv.A, e.conv.L, e.conv.orient) + this.gRadiacao(Ts, To, e.conv.A, e.eps);
          else G = this.gFresta(Ts, To, e.fresta.A, e.fresta.H, e.fresta.gap, e.eps);
          R = e.Rs + 1 / G;
        }
        const g = 1 / R;
        A[e.a][e.a] += g;
        if (e.b >= 0) { A[e.b][e.b] += g; A[e.a][e.b] -= g; A[e.b][e.a] -= g; } else bvec[e.a] += g * Ta;
        return R;
      });
      for (let i = 0; i < N; i++) bvec[i] += Q[i];
      const Tn = this.gauss(A, bvec);
      let dmax = 0;
      for (let i = 0; i < N; i++) { const v = T[i] + this.relax * (Tn[i] - T[i]); dmax = Math.max(dmax, Math.abs(v - T[i])); T[i] = v; }
      if (dmax < 1e-6) { ok = true; break; }
    }
    const Tc = T.map((t) => t - 273.15);
    let imax = 0;
    Tc.forEach((t, i) => { if (t > Tc[imax]) imax = i; });
    return { T: Tc, Tmax: Tc[imax], imax, iter: it + 1, ok, Q, R: Rf };
  }

  // eliminação de Gauss com pivoteamento parcial (matriz pequena, densa)
  gauss(A, b) {
    const n = b.length, M = A.map((r, i) => [...r, b[i]]);
    for (let c = 0; c < n; c++) {
      let p = c;
      for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
      [M[c], M[p]] = [M[p], M[c]];
      const d = M[c][c] || 1e-30;
      for (let r = c + 1; r < n; r++) { const f = M[r][c] / d; if (f) for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k]; }
    }
    const x = new Array(n).fill(0);
    for (let r = n - 1; r >= 0; r--) { let s = M[r][n]; for (let k = r + 1; k < n; k++) s -= M[r][k] * x[k]; x[r] = s / (M[r][r] || 1e-30); }
    return x;
  }
}
