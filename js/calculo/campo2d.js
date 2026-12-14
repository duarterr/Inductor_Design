// ===================================================================
//  Campo 2D na janela do núcleo (modelo de "espaço harmônico" de Roth) e os modelos
//  que se apoiam nele:
//   · matriz de indutâncias de dispositivos com entreferro (Neusser et al., 2026):
//     o entreferro vira uma folha fictícia de corrente −N·I na face da perna central
//     (largura wg = 0,01·ww), o que zera a MMF total da janela e permite usar Roth;
//     Lii = 2·(Wjanela + Wentreferro + Wnúcleo)/Ii² e Lij pelo caso de MMF total nula
//   · composição quase-3D (Schlesinger, Ewald & Biela, 2023): energia e perdas por
//     unidade de comprimento nos trechos retos e por unidade de ângulo nos curvos,
//     dentro (IW) e fora (OW) da janela do núcleo
//   · perdas no cobre (Meng & Biela, 2023/2025): efeito pelicular por Bessel e
//     proximidade ns·G(f)·⟨|H|²⟩ com o campo 2D médio na seção de cada espira,
//     harmônico a harmônico e com o campo de todos os enrolamentos
//  Coordenadas da janela: x a partir da face da perna central (0…ww), y a partir do
//  fundo da janela (0…hw). Unidades SI. Bloco: { x1, x2, y1, y2, NI } (ampère-espiras).
// ===================================================================
class Campo2D {
  constructor() {
    this.kOW = 5;        // afastamento das bordas na região OW, em larguras/alturas de bloco
    this.MOWmin = 500;   // harmônicos mínimos na região OW (Neusser, eq. 14)
    this.MOWmax = 900;   // teto de segurança
    this.Mperdas = 200;  // harmônicos para o campo nas espiras (perdas)
    this.nsub = 4;       // pontos de Gauss por direção na seção de cada espira
  }

  // ---------------- solução de Roth: J e A em série dupla de cossenos (Neumann em todo o contorno)
  //  J(x,y) = Σ Jmn·cos(km·x)·cos(ln·y), A = µ0·J/(km² + ln²), termo (0,0) nulo (MMF total zero)
  roth(blocos, ww, hw, M, N) {
    const M1 = M + 1, N1 = N + 1, J = new Float64Array(M1 * N1), A = new Float64Array(M1 * N1);
    const km = new Float64Array(M1), ln = new Float64Array(N1), X = new Float64Array(M1), Y = new Float64Array(N1);
    for (let m = 0; m < M1; m++) km[m] = (m * Math.PI) / ww;
    for (let n = 0; n < N1; n++) ln[n] = (n * Math.PI) / hw;
    for (const b of blocos) {
      if (!b.NI) continue;
      const j0 = b.NI / ((b.x2 - b.x1) * (b.y2 - b.y1)) / (ww * hw);
      X[0] = b.x2 - b.x1;
      for (let m = 1; m < M1; m++) X[m] = (2 * (Math.sin(km[m] * b.x2) - Math.sin(km[m] * b.x1))) / km[m];
      Y[0] = b.y2 - b.y1;
      for (let n = 1; n < N1; n++) Y[n] = (2 * (Math.sin(ln[n] * b.y2) - Math.sin(ln[n] * b.y1))) / ln[n];
      for (let m = 0; m < M1; m++) {
        const c = j0 * X[m], o = m * N1;
        for (let n = 0; n < N1; n++) J[o + n] += c * Y[n];
      }
    }
    for (let m = 0; m < M1; m++) for (let n = 0; n < N1; n++) {
      if (!m && !n) continue;
      A[m * N1 + n] = (MU0 * J[m * N1 + n]) / (km[m] * km[m] + ln[n] * ln[n]);
    }
    return { J, A, km, ln, M, N, ww, hw };
  }
  // energia por unidade de comprimento: ½∫A·J dA
  energia(s) {
    const N1 = s.N + 1;
    let W = 0;
    for (let m = 0; m <= s.M; m++) for (let n = 0; n <= s.N; n++) {
      const k = m * N1 + n;
      W += (s.A[k] * s.J[k]) / ((m ? 2 : 1) * (n ? 2 : 1));
    }
    return 0.5 * W * s.ww * s.hw;
  }
  // energia por unidade de ângulo de um trecho curvo com centro de rotação a r0 da face da perna:
  //  ∫(r0 + x)·w dA = r0·W + ½∫x·A·J dA − 1/(4µ0)·∫[A²(ww,y) − A²(0,y)] dy
  energiaAngular(s, blocos, r0) {
    const M1 = s.M + 1, N1 = s.N + 1, km = s.km, ln = s.ln;
    let W = r0 * this.energia(s), sx = 0;
    const Xx = new Float64Array(M1), Y = new Float64Array(N1);
    const fx = (k, x) => (k ? (x * Math.sin(k * x)) / k + Math.cos(k * x) / (k * k) : (x * x) / 2);
    for (const b of blocos) {
      if (!b.NI) continue;
      const j0 = b.NI / ((b.x2 - b.x1) * (b.y2 - b.y1));
      for (let m = 0; m < M1; m++) Xx[m] = fx(km[m], b.x2) - fx(km[m], b.x1);
      Y[0] = b.y2 - b.y1;
      for (let n = 1; n < N1; n++) Y[n] = (Math.sin(ln[n] * b.y2) - Math.sin(ln[n] * b.y1)) / ln[n];
      for (let m = 0; m < M1; m++) {
        let t = 0;
        const o = m * N1;
        for (let n = 0; n < N1; n++) t += s.A[o + n] * Y[n];
        sx += j0 * Xx[m] * t;
      }
    }
    let cont = 0;
    for (let n = 0; n < N1; n++) {
      let a1 = 0, a0 = 0;
      for (let m = 0; m < M1; m++) { const a = s.A[m * N1 + n]; a0 += a; a1 += m & 1 ? -a : a; }
      cont += (s.hw / (n ? 2 : 1)) * (a1 * a1 - a0 * a0);
    }
    return W + 0.5 * sx - cont / (4 * MU0);
  }
  // campo H (por unidade da excitação dos blocos) na grade xs × ys: { Hx, Hy } com índice i·ny + j
  campo(s, xs, ys) {
    const M1 = s.M + 1, N1 = s.N + 1, nx = xs.length, ny = ys.length;
    // T1[i][n] = Σm A·cos(km·x), T2[i][n] = Σm A·km·sin(km·x)
    const T1 = new Float64Array(nx * N1), T2 = new Float64Array(nx * N1);
    for (let i = 0; i < nx; i++) for (let m = 0; m < M1; m++) {
      const c = Math.cos(s.km[m] * xs[i]), sn = s.km[m] * Math.sin(s.km[m] * xs[i]), o = m * N1, q = i * N1;
      for (let n = 0; n < N1; n++) { const a = s.A[o + n]; T1[q + n] += a * c; T2[q + n] += a * sn; }
    }
    const Hx = new Float64Array(nx * ny), Hy = new Float64Array(nx * ny);
    for (let j = 0; j < ny; j++) {
      const sy = new Float64Array(N1), cy = new Float64Array(N1);
      for (let n = 0; n < N1; n++) { sy[n] = s.ln[n] * Math.sin(s.ln[n] * ys[j]); cy[n] = Math.cos(s.ln[n] * ys[j]); }
      for (let i = 0; i < nx; i++) {
        let hx = 0, hy = 0;
        const q = i * N1;
        for (let n = 0; n < N1; n++) { hx += T1[q + n] * sy[n]; hy += T2[q + n] * cy[n]; }
        Hx[i * ny + j] = -hx / MU0; Hy[i * ny + j] = hy / MU0;
      }
    }
    return { Hx, Hy };
  }

  // ---------------- janela estendida da região OW (Neusser, eqs. 12–13): x mantido, cada bloco
  //  fica a k larguras da borda em +x e a k alturas em ±y, recentrado em y
  janelaOW(blocos, ww, hw) {
    const k = this.kOW, yc = hw / 2;
    let wwo = ww, up = yc, dn = yc;
    for (const b of blocos) {
      wwo = Math.max(wwo, b.x2 + k * (b.x2 - b.x1));
      up = Math.max(up, b.y2 + k * (b.y2 - b.y1) - yc);
      dn = Math.max(dn, hw - b.y1 + k * (b.y2 - b.y1) - yc);
    }
    const d = dn - yc;
    return { ww: wwo, hw: up + dn, dy: d, blocos: blocos.map((b) => ({ ...b, y1: b.y1 + d, y2: b.y2 + d })) };
  }
  // número de harmônicos: IW (eq. 11) e OW (eq. 14), com hg = altura do entreferro (ou do menor bloco)
  harmonicos(geo, hg, ow) {
    const wg = 0.01 * geo.ww;
    if (!ow) return Math.round(1.5 * Math.max(geo.ww / wg, geo.hw / hg));
    return Math.min(this.MOWmax, Math.round(Math.max(ow.ww / wg, ow.hw / hg, this.MOWmin)));
  }
  // energia na janela (J) pela composição quase-3D dos trechos do núcleo (geo.segs):
  //  { reg: "IW"|"OW", L } trecho reto de comprimento L; { reg, th, r0 } trecho curvo de ângulo th
  energiaJanela(geo, blocos, hg) {
    const hgr = hg || Math.min(...blocos.map((b) => b.y2 - b.y1));
    let W = 0, sIW = null, sOW = null, ow = null;
    for (const sg of geo.segs) {
      let s, bl;
      if (sg.reg === "IW") { if (!sIW) { const M = this.harmonicos(geo, hgr); sIW = this.roth(blocos, geo.ww, geo.hw, M, M); } s = sIW; bl = blocos; }
      else { if (!sOW) { ow = this.janelaOW(blocos, geo.ww, geo.hw); const M = this.harmonicos(geo, hgr, ow); sOW = this.roth(ow.blocos, ow.ww, ow.hw, M, M); } s = sOW; bl = ow.blocos; }
      W += sg.L ? sg.L * this.energia(s) : sg.th * this.energiaAngular(s, bl, sg.r0);
    }
    return W;
  }
  // folha fictícia de corrente do entreferro na face da perna central
  folhaGap(geo, hg, yg, NI) {
    const wg = 0.01 * geo.ww;
    return { x1: 0, x2: wg, y1: yg - hg / 2, y2: yg + hg / 2, NI };
  }

  // ---------------- matriz de indutâncias (H). blocos: { x1,x2,y1,y2, N (espiras), w (enrolamento), fr }
  //  fr = fração da corrente do enrolamento que passa no bloco (1/p num ramo em paralelo)
  //  Nt[w] = espiras do enrolamento; gap = { hg, yg } (null: sem entreferro); mur = µr do núcleo
  matrizL(geo, blocos, Nt, gap, mur) {
    const W = Nt.length, L = [...Array(W)].map(() => new Array(W).fill(0));
    const exc = (f) => blocos.map((b) => ({ x1: b.x1, x2: b.x2, y1: b.y1, y2: b.y2, NI: f(b) }));
    const hg = gap ? gap.hg : 0;
    const kmu = gap ? 1 / (1 + geo.le / (mur * hg)) : 0;
    for (let i = 0; i < W; i++) {
      const bl = exc((b) => (b.w === i ? b.N * b.fr : 0));
      if (gap) {
        bl.push(this.folhaGap(geo, hg, gap.yg, -Nt[i]));
        const Ww = this.energiaJanela(geo, bl, hg);
        const Hg = (kmu * Nt[i]) / hg;
        L[i][i] = 2 * (Ww + (MU0 / 2) * Hg * Hg * (geo.Ag * hg + geo.Ve / mur));
      } else {
        // sem entreferro: só a parte do núcleo (a energia da janela é desprezível diante dela)
        L[i][i] = (mur * MU0 * Nt[i] * Nt[i] * geo.Ae) / geo.le;
      }
    }
    for (let i = 0; i < W; i++) for (let j = i + 1; j < W; j++) {
      const Ij = -Nt[i] / Nt[j];
      const W0 = this.energiaJanela(geo, exc((b) => (b.w === i ? b.N * b.fr : b.w === j ? b.N * b.fr * Ij : 0)), gap ? gap.hg : 0);
      L[i][j] = L[j][i] = (W0 - 0.5 * L[i][i] - 0.5 * L[j][j] * Ij * Ij) / Ij;
    }
    return L;
  }
  // indutância própria do enrolamento w com entreferro hg (H)
  indutanciaPropria(geo, blocos, Nt, w, hg, yg, mur) {
    const bl = blocos.filter((b) => b.w === w).map((b) => ({ x1: b.x1, x2: b.x2, y1: b.y1, y2: b.y2, NI: b.N * b.fr }));
    bl.push(this.folhaGap(geo, hg, yg, -Nt[w]));
    const kmu = 1 / (1 + geo.le / (mur * hg)), Hg = (kmu * Nt[w]) / hg;
    return 2 * (this.energiaJanela(geo, bl, hg) + (MU0 / 2) * Hg * Hg * (geo.Ag * hg + geo.Ve / mur));
  }
  // entreferro (m) que dá a indutância Lalvo ao enrolamento w (secante em log, L decresce com hg)
  entreferroPara(geo, blocos, Nt, w, Lalvo, yg, mur, hg0) {
    const f = (hg) => Math.log(this.indutanciaPropria(geo, blocos, Nt, w, hg, yg, mur) / Lalvo);
    let a = Math.max(hg0 || 1e-4, 2e-5), fa = f(a), b = a * (fa > 0 ? 1.3 : 0.75), fb = f(b);
    for (let it = 0; it < 30 && Math.abs(fb) > 1e-5; it++) {
      if (fb === fa) break;
      const c = Math.max(b / 4, Math.min(b * 4, Math.exp(Math.log(b) - (fb * (Math.log(b) - Math.log(a))) / (fb - fa))));
      a = b; fa = fb; b = Math.min(c, geo.hw / 2); fb = f(b);
    }
    return b;
  }

  // ---------------- perdas no cobre
  // fatores de um condutor redondo de raio rs: F (Rca/Rcc pelicular) e G (W/m por (A/m)² de pico)
  besselFG(f, rs, rho) {
    if (!(f > 0)) return { F: 1, G: 0 };
    const d = Math.sqrt(rho / (Math.PI * f * MU0)), x = rs / d;
    // fio muito grosso diante de δ: I1/I0 → 1, z·I0/I1 → z
    if (x > 35) return { F: x / 2, G: 2 * Math.PI * rho * x };
    // I0, I1 de argumento complexo z = x·(1+j) pela série de potências
    const z = [x, x], z2 = [0, 2 * x * x]; // z² = 2j·x²
    let t0 = [1, 0], t1 = [z[0] / 2, z[1] / 2], s0 = [1, 0], s1 = [t1[0], t1[1]];
    const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
    for (let k = 1; k < 200; k++) {
      const q = mul(t0, z2); t0 = [q[0] / (4 * k * k), q[1] / (4 * k * k)];
      const r = mul(t1, z2); t1 = [r[0] / (4 * k * (k + 1)), r[1] / (4 * k * (k + 1))];
      s0 = [s0[0] + t0[0], s0[1] + t0[1]]; s1 = [s1[0] + t1[0], s1[1] + t1[1]];
      if (Math.abs(t0[0]) + Math.abs(t0[1]) < 1e-17 * (Math.abs(s0[0]) + Math.abs(s0[1]))) break;
    }
    const div = (a, b) => { const m = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / m, (a[1] * b[0] - a[0] * b[1]) / m]; };
    const zr = div(s0, s1), zq = div(s1, s0);
    const F = mul(z, zr)[0] / 2;
    const G = ((2 * Math.PI) / (1 / rho)) * mul(z, zq)[0];
    return { F, G };
  }
  // perdas (W) por enrolamento.
  //  cond: condutores { x, y, w, fr, rs (raio do cobre ou do filamento), ns (filamentos), Acel (área
  //        da célula do condutor), litz }; fas[w] = { dc, re[], im[] } amplitudes de PICO por harmônico
  //  blocos como em matrizL; f0 = frequência fundamental; gap = { hg, yg } ou null; rho = resistividade
  perdas(geo, blocos, cond, Nt, fas, f0, gap, rho) {
    const W = Nt.length, NH = fas[0].re.length - 1, ns = this.nsub;
    const gl = this.gauss(ns);
    const reg = {};
    const hgr = gap ? gap.hg : Math.min(...blocos.map((b) => b.y2 - b.y1));
    const regs = [...new Set(geo.segs.map((s) => s.reg))];
    for (const rg of regs) {
      // excitação unitária de cada enrolamento (com a folha do entreferro levando −N·I)
      const base = blocos.map((b) => ({ x1: b.x1, x2: b.x2, y1: b.y1, y2: b.y2 }));
      let ww = geo.ww, hw = geo.hw, dy = 0, M;
      if (rg === "OW") {
        const ow = this.janelaOW(gap ? [...base, this.folhaGap(geo, gap.hg, gap.yg, 0)] : base, geo.ww, geo.hw);
        ww = ow.ww; hw = ow.hw; dy = ow.dy; M = this.harmonicos(geo, hgr, ow);
      } else M = this.harmonicos(geo, hgr);
      M = Math.min(M, this.Mperdas);
      // grade de pontos: cada condutor com ns×ns pontos de Gauss na sua célula quadrada
      const xs = [], ys = [], ix = [], iy = [];
      const key = new Map(), keyy = new Map();
      for (const c of cond) {
        const h = Math.sqrt(c.Acel) / 2, a = [], bb = [];
        for (let k = 0; k < ns; k++) {
          const xv = c.x + gl.x[k] * h, yv = c.y + dy + gl.x[k] * h;
          const kx = Math.round(xv * 1e9), ky = Math.round(yv * 1e9);
          if (!key.has(kx)) { key.set(kx, xs.length); xs.push(xv); }
          if (!keyy.has(ky)) { keyy.set(ky, ys.length); ys.push(yv); }
          a.push(key.get(kx)); bb.push(keyy.get(ky));
        }
        ix.push(a); iy.push(bb);
      }
      const H = [];
      for (let w = 0; w < W; w++) {
        const bl = blocos.map((b) => ({ x1: b.x1, x2: b.x2, y1: b.y1 + dy, y2: b.y2 + dy, NI: b.w === w ? b.N * b.fr : 0 }));
        if (gap) bl.push(this.folhaGap(geo, gap.hg, gap.yg + dy, -Nt[w]));
        H.push(this.campo(this.roth(bl, ww, hw, M, M), xs, ys));
      }
      reg[rg] = { H, ix, iy, ny: ys.length };
    }
    // comprimento de cada condutor em cada região
    const Lr = cond.map((c) => {
      const o = {};
      for (const sg of geo.segs) o[sg.reg] = (o[sg.reg] || 0) + (sg.L ? sg.L : sg.th * (sg.r0 + c.x));
      return o;
    });
    const P = new Array(W).fill(0), Pdc = new Array(W).fill(0), Pc = new Float64Array(cond.length);
    const FG = [];
    cond.forEach((c, ci) => {
      const w = c.w, Rdc = rho / (c.ns * Math.PI * c.rs * c.rs), Ltot = Object.values(Lr[ci]).reduce((a, b) => a + b, 0);
      const Idc = fas[w].dc * c.fr;
      Pdc[w] += Rdc * Idc * Idc * Ltot;
      P[w] += Rdc * Idc * Idc * Ltot;
      Pc[ci] += Rdc * Idc * Idc * Ltot;
      for (let n = 1; n <= NH; n++) {
        const yr = fas[w].re[n] * c.fr, yi = fas[w].im[n] * c.fr, I2 = yr * yr + yi * yi;
        const kk = c.rs + "|" + n;
        let fg = FG[kk];
        if (!fg) fg = FG[kk] = this.besselFG(n * f0, c.rs, rho);
        // H médio quadrático na célula do condutor, por região
        for (const rg of regs) {
          const R = reg[rg], a = R.ix[ci], bb = R.iy[ci];
          let H2 = 0;
          for (let p = 0; p < ns; p++) for (let q = 0; q < ns; q++) {
            const k = a[p] * R.ny + bb[q];
            let hxr = 0, hxi = 0, hyr = 0, hyi = 0;
            for (let v = 0; v < W; v++) {
              const cr = fas[v].re[n], cim = fas[v].im[n];
              if (!cr && !cim) continue;
              const hx = R.H[v].Hx[k], hy = R.H[v].Hy[k];
              hxr += cr * hx; hxi += cim * hx; hyr += cr * hy; hyi += cim * hy;
            }
            H2 += gl.w[p] * gl.w[q] * (hxr * hxr + hxi * hxi + hyr * hyr + hyi * hyi);
          }
          // fio maciço: o próprio campo do condutor já está no efeito pelicular; desconta o campo
          //  próprio médio da célula homogeneizada (⟨H²⟩ = I²/(8π²a²), a = raio da célula)
          if (!c.litz) H2 = Math.max(0, H2 - (I2 * Math.PI) / (8 * Math.PI * Math.PI * c.Acel));
          const pp = (0.5 * I2 * Rdc * fg.F + c.ns * fg.G * H2) * Lr[ci][rg];
          P[w] += pp; Pc[ci] += pp;
        }
      }
    });
    return { P, Pdc, Pc };
  }
  // pesos e abscissas de Gauss-Legendre em [−1, 1], normalizados (soma dos pesos = 1)
  gauss(n) {
    const T = {
      1: [[0], [1]],
      2: [[-0.5773502691896258, 0.5773502691896258], [0.5, 0.5]],
      3: [[-0.7745966692414834, 0, 0.7745966692414834], [5 / 18, 8 / 18, 5 / 18]],
      4: [[-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526], [0.1739274225687269, 0.3260725774312731, 0.3260725774312731, 0.1739274225687269]],
      6: [[-0.932469514203152, -0.6612093864662645, -0.2386191860831969, 0.2386191860831969, 0.6612093864662645, 0.932469514203152], [0.0856622461895852, 0.1803807865240693, 0.2339569672863455, 0.2339569672863455, 0.1803807865240693, 0.0856622461895852]],
    };
    const t = T[n] || T[4];
    return { x: t[0], w: t[1] };
  }
  // amplitudes complexas de PICO (dc, re[], im[]) de um período amostrado i[0…n−1] até NH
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
