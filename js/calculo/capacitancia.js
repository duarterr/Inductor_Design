// ===================================================================
//  Capacitâncias do enrolamento pela energia elétrica entre camadas (EWALD, 2026, cap. 5,
//  modelo de caminhos de campo de Albach).
//
//  Só as camadas não condutoras entre duas camadas de condutores (ou entre a camada e o núcleo)
//  guardam energia: a energia entre espiras da mesma camada e entre camadas não vizinhas é
//  desprezada (sec. 5.1). Em cada par de camadas vizinhas:
//   · redondo × redondo: linhas de campo horizontais, do cobre pelo esmalte (δ, εD), pelo ar
//     (ξ = r − √(r² − y²)) e pela metade do filme entre as camadas (fita, εF). Com
//     S(y) = δ/(εD·sinθ) + ξ + filme/εF (comprimento equivalente em ar), a energia por metro de
//     um lado do par é ε0·N·I/κ²·⟨Δφ²⟩, I = ∫₀ʳ dy/S(y); κ = (p̂ + p̂')/p̂ corrige o caminho
//     quando os dois condutores diferem (sec. 5.1.4, p̂ = caminho médio, eq. 5.31); com
//     condutores iguais, κ = 2 e volta-se à eq. 5.18
//   · redondo × placa (núcleo ou folha): κ = 1 e o filme é toda a distância até a placa
//     (eq. 5.25 e 5.27)
//   · folha × folha e folha × núcleo: capacitor de placas, ½·ε0·h/Σ(t/ε)·⟨Δφ²⟩ (eq. 5.33)
//  ⟨Δφ²⟩ é a média do quadrado da diferença de potencial entre as duas camadas ao longo da
//  altura em que se encaram (eq. 5.21 a 5.23): o potencial cresce linearmente pelas espiras de
//  cada camada, no sentido em que ela foi enrolada (camadas em zigue-zague numa porção).
//  A energia por metro é multiplicada pelo comprimento da espira na interface (trechos retos e
//  curvos, como no modelo magnético); junto às pernas externas, só nos trechos dentro da janela.
//
//  O potencial de toda a estrutura é linear em x = [V₁…V_W (tensão de cada enrolamento, do início
//  ao fim), e₁…e_W (potencial do início de cada enrolamento), φ₀ (núcleo)], e a energia é
//  U = ½·xᵀ·Q·x. O núcleo flutua: φ₀ é o que minimiza a energia (sec. 5.2), eliminado de Q.
//  Daí saem:
//   · C própria de cada enrolamento (os outros curto-circuitados e ligados ao início dele)
//   · capacitância estática entre enrolamentos (cada um curto-circuitado como um nó)
//   · capacitância equivalente vista do enrolamento 1 em operação: todos os enrolamentos com a
//     mesma tensão por espira (mesmo fluxo), com os inícios no mesmo potencial
//  Permissividades como na validação da tese (sec. 8): 3,2 para toda isolação, 1 para o ar.
// ===================================================================
class ModeloCapacitancia {
  constructor() {
    this.e0 = 8.8541878128e-12;
    this.eIso = 3.2;  // esmalte, fita, isolação da folha, carretel
    this.cobertura = 0.04e-3; // cobertura (serving) do feixe litz
    // Gauss–Legendre de 16 pontos em [0, π/2] para as integrais do caminho de campo
    const x = [0.0950125098376374, 0.2816035507792589, 0.4580167776572274, 0.6178762444026438, 0.7554044083550030, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499];
    const w = [0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767, 0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541];
    this.gq = [];
    x.forEach((xi, i) => { [-xi, xi].forEach((s) => this.gq.push({ t: (Math.PI / 4) * (1 + s), w: (Math.PI / 4) * w[i] })); });
  }

  // isolação equivalente do feixe litz (m): a superfície condutora fica no centro dos fios da
  //  camada de fora do feixe; até ela há meio fio (cobre + esmalte grau 2) e a cobertura
  isolacaoLitz(ds) { return (ds + 0.02e-3 + 0.045 * ds) / 2 + this.cobertura; }

  // integral I = ∫₀ʳ dy/S(y) (adimensional) e caminho médio p̂ (m, eq. 5.31) de um condutor
  //  redondo de raio r com isolação δ (εD) e Lf metros equivalentes de ar até o meio do filme
  //  (ou até a placa)
  caminho(r, d, eD, Lf) {
    let I = 0;
    for (const { t, w } of this.gq) {
      const s = Math.sin(t);
      I += (w * r * s) / (d / (eD * s) + r * (1 - s) + Lf);
    }
    return { I, p: (d / eD) * (Math.PI / 2) + r * (1 - Math.PI / 4) + Lf };
  }

  // coeficientes de potencial de uma camada na altura y: φ(y) = g·x
  g(c, y, nW) {
    const v = new Float64Array(2 * nW + 1);
    let f = 0.5;
    if (c.tipo !== "foil" && c.y2 > c.y1) f = Math.min(1, Math.max(0, (y - c.y1) / (c.y2 - c.y1)));
    if (c.dir < 0) f = 1 - f;
    v[c.w] = (c.s0 + c.N * f) / c.Ns;
    v[nW + c.w] = 1;
    return v;
  }

  // soma em Q o termo de energia U = k·⟨Δφ²⟩ na faixa [ya, yb] entre a camada a e b (b = null:
  //  núcleo). ⟨Δφ²⟩ é quadrático em y: Gauss de 2 pontos é exato
  somar(Q, k, a, b, ya, yb, nW) {
    const n = 2 * nW + 1, h = (yb - ya) / (2 * Math.sqrt(3)), ym = (ya + yb) / 2;
    for (const y of [ym - h, ym + h]) {
      const d = this.g(a, y, nW);
      if (b) { const gb = this.g(b, y, nW); for (let i = 0; i < n; i++) d[i] -= gb[i]; }
      else d[2 * nW] -= 1;
      for (let i = 0; i < n; i++) if (d[i]) for (let j = 0; j < n; j++) Q[i * n + j] += k * d[i] * d[j]; // 2·k·½ por ponto
    }
  }

  // cam: camadas { w, tipo ("round" | "foil"), xc (centro, m da face da perna central), r (raio
  //  do condutor ou meia espessura da folha), d (isolação do condutor), nc (condutores na camada),
  //  N (espiras), y1, y2, s0 (espiras do enrolamento antes do início da camada), dir (±1), Ns
  //  (espiras em série do enrolamento) }
  //  nuc: { W (largura da janela), trechos, ml(x) (comprimento da espira em x), mlIW(x) (só dentro
  //   da janela), Lin, Lout: { t, e }[] o que há entre a perna e a primeira/última camada além de ar }
  //  nW: enrolamentos. Devolve { Q (2nW+1)², Qr (núcleo eliminado, 2nW), C, Cij, Ceq, phi0 }
  calcular(cam, nuc, nW, Nt) {
    const e0 = this.e0, eI = this.eIso, n = 2 * nW + 1, Q = new Float64Array(n * n);
    // colunas: camadas com o mesmo centro
    const col = [];
    [...cam].sort((a, b) => a.xc - b.xc).forEach((c) => {
      const u = col[col.length - 1];
      if (u && Math.abs(u.xc - c.xc) < 1e-7) u.cs.push(c); else col.push({ xc: c.xc, cs: [c] });
    });
    const ext = (c) => c.r + (c.tipo === "foil" ? 0 : c.d); // meia largura com a isolação
    const ov = (a, b) => [Math.max(a.y1, b.y1), Math.min(a.y2, b.y2)];
    const det = [];
    // pares de colunas vizinhas
    for (let k = 0; k + 1 < col.length; k++) {
      for (const a of col[k].cs) for (const b of col[k + 1].cs) {
        const [ya, yb] = ov(a, b);
        if (!(yb > ya)) continue;
        const filme = Math.max(0, b.xc - ext(b) - (a.xc + ext(a))), xm = (a.xc + ext(a) + b.xc - ext(b)) / 2;
        const ml = nuc.ml(xm), H = yb - ya;
        let kk;
        if (a.tipo === "foil" && b.tipo === "foil") kk = (0.5 * e0 * H) / Math.max(filme / eI, 1e-6);
        else if (a.tipo === "foil" || b.tipo === "foil") {
          const c = a.tipo === "foil" ? b : a, q = this.caminho(c.r, c.d, eI, filme / eI);
          kk = e0 * c.nc * (H / (c.y2 - c.y1)) * q.I;
        } else {
          const qa = this.caminho(a.r, a.d, eI, filme / 2 / eI), qb = this.caminho(b.r, b.d, eI, filme / 2 / eI);
          const ka = (qa.p + qb.p) / qa.p, kb = (qa.p + qb.p) / qb.p;
          kk = e0 * (a.nc * (H / (a.y2 - a.y1)) * qa.I / (ka * ka) + b.nc * (H / (b.y2 - b.y1)) * qb.I / (kb * kb));
        }
        this.somar(Q, kk * ml, a, b, ya, yb, nW);
        det.push({ a, b, kk: kk * ml });
      }
    }
    // primeira coluna × perna central (comprimento inteiro da espira) e última × pernas externas
    //  (só dentro da janela)
    const placa = (c, dist, Lmat, ml) => {
      if (!(dist > 0) || !(ml > 0)) return;
      let t = 0, Lf = 0;
      Lmat.forEach((m) => { const tt = Math.min(m.t, dist - t); if (tt > 0) { Lf += tt / m.e; t += tt; } });
      Lf += dist - t;
      const H = c.y2 - c.y1;
      const kk = c.tipo === "foil" ? (0.5 * e0 * H) / Math.max(Lf, 1e-6) : e0 * c.nc * this.caminho(c.r, c.d, eI, Lf).I;
      this.somar(Q, kk * ml, c, null, c.y1, c.y2, nW);
      det.push({ a: c, b: null, kk: kk * ml });
    };
    if (col.length) {
      col[0].cs.forEach((c) => placa(c, c.xc - ext(c), nuc.Lin, nuc.ml(0)));
      col[col.length - 1].cs.forEach((c) => placa(c, nuc.W - c.xc - ext(c), nuc.Lout, nuc.mlIW(nuc.W)));
    }
    // núcleo flutuante: φ₀ = −Σ Q[φ₀,i]·xᵢ / Q[φ₀,φ₀]; elimina pelo complemento de Schur
    const m = 2 * nW, Qr = new Float64Array(m * m), qcc = Q[n * n - 1];
    for (let i = 0; i < m; i++) for (let j = 0; j < m; j++) Qr[i * m + j] = Q[i * n + j] - (qcc > 0 ? (Q[i * n + m] * Q[m * n + j]) / qcc : 0);
    const C = [], Cij = [];
    for (let w = 0; w < nW; w++) C.push(Qr[w * m + w]);
    for (let i = 0; i < nW; i++) { Cij.push([]); for (let j = 0; j < nW; j++) Cij[i].push(i === j ? NaN : -Qr[(nW + i) * m + nW + j]); }
    // em operação: Vj = V1·Nj/N1 (mesma tensão por espira), inícios em 0
    let Ceq = 0;
    for (let i = 0; i < nW; i++) for (let j = 0; j < nW; j++) Ceq += (Nt[i] / Nt[0]) * (Nt[j] / Nt[0]) * Qr[i * m + j];
    return { Q, Qr, C, Cij, Ceq, det, nucFlutua: qcc > 0 };
  }
}
