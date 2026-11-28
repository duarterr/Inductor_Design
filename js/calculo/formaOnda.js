// ===================================================================
//  Forma de onda das correntes: deduzida de Ipk e Irms, espectro de Fourier,
//  reescala para outro conjunto de espiras e referência de fluxo para o núcleo
// ===================================================================
class EstimadorFormaOnda {
  //  Irms/Ipk ≤ 1/√3 → pulso triangular partindo de zero (DCM/BCM), condução d = 3·(Irms/Ipk)²
  //  Irms/Ipk > 1/√3 → ondulação triangular sobre nível contínuo (CCM), simétrica
  deduzir(Ipk, Irms) {
    Ipk = Math.max(0, +Ipk || 0);
    Irms = Math.max(0, Math.min(+Irms || 0, Ipk));
    if (Ipk <= 0 || Irms <= 0) return { mode: "zero", Ipk: 0, Irms: 0, d: 0, Idc: 0, dI: 0 };
    const r = Irms / Ipk;
    if (r <= 1 / Math.sqrt(3)) { const d = 3 * r * r; return { mode: "pulse", Ipk, Irms, d, Idc: (Ipk * d) / 2, dI: Ipk }; }
    const x = (2 * Ipk - Math.sqrt(Math.max(0, 4 * Ipk * Ipk - (16 / 3) * (Ipk * Ipk - Irms * Irms)))) / (8 / 3);
    return { mode: "ccm", Ipk, Irms, d: 1, Idc: Ipk - x, dI: 2 * x };
  }
  // amostra um período da forma de onda (t de 0 a 1)
  amostra(wv, t) {
    if (wv.mode === "pulse") return t < wv.d ? (wv.Ipk * t) / wv.d : 0;
    const lo = wv.Ipk - wv.dI;
    return lo + wv.dI * (t < 0.5 ? 2 * t : 2 * (1 - t));
  }
  // espectro (valores eficazes por harmônico) até NH; o resíduo acima de NH vai para o último
  espectro(wd, NH) {
    const wv = this.deduzir(wd.ipk, wd.irms);
    const Ih = new Float64Array(NH + 1);
    if (wv.mode === "zero") return { Idc: 0, Ih, Irms: 0, Ipk: 0, wv };
    const M = 2048, f = new Float64Array(M);
    for (let i = 0; i < M; i++) f[i] = this.amostra(wv, (i + 0.5) / M);
    let s1 = 0, s2 = 0;
    for (let i = 0; i < M; i++) { s1 += f[i]; s2 += f[i] * f[i]; }
    const Idc = s1 / M, Irms = Math.sqrt(s2 / M);
    let sh = 0;
    for (let n = 1; n <= NH; n++) {
      let a = 0, b = 0;
      for (let i = 0; i < M; i++) { const th = (2 * Math.PI * n * (i + 0.5)) / M; a += f[i] * Math.cos(th); b += f[i] * Math.sin(th); }
      a *= 2 / M; b *= 2 / M;
      Ih[n] = Math.sqrt((a * a + b * b) / 2);
      sh += Ih[n] * Ih[n];
    }
    const res = Math.max(0, Irms * Irms - Idc * Idc - sh);
    Ih[NH] = Math.sqrt(Ih[NH] * Ih[NH] + res);
    return { Idc, Ih, Irms, Ipk: wv.Ipk, wv };
  }
  // espectro multiplicado por k (mesma forma, outra amplitude)
  escalar(sp, k) {
    const Ih = new Float64Array(sp.Ih.length);
    for (let n = 0; n < Ih.length; n++) Ih[n] = sp.Ih[n] * k;
    return { Idc: sp.Idc * k, Ih, Irms: sp.Irms * k, Ipk: sp.Ipk * k };
  }
  // envoltória de baixa frequência sobre a amplitude da corrente HF:
  //   "const" → corrente de amplitude fixa (CC-CC); "sin" → amplitude modulada por |sen| (rede/PFC).
  //   rho  = valor eficaz da envoltória: escala o espectro do ciclo de pico para o RMS no período da rede
  //          (copper); para |sen|, rms(|sen|) = 1/√2.
  //   samp = amostras de e(φ) no semiciclo, para integrar a perda do núcleo ao longo da envoltória
  //          (ΔB e Bpk de cada ciclo HF escalam com e(φ)). Em "const", [1] → cai no ponto único de sempre.
  envoltoria(kind, K = 16) {
    if (kind !== "sin") return { kind: "const", rho: 1, samp: [1] };
    const samp = [];
    for (let k = 0; k < K; k++) samp.push(Math.sin((Math.PI * (k + 0.5)) / K));
    return { kind: "sin", rho: Math.SQRT1_2, samp };
  }
  // fluxo a partir do enrolamento 1; tempos de subida/descida para a iGSE
  referenciaMagnetica(wind, spec) {
    const w0 = spec[0].wv;
    if (w0.mode === "pulse") {
      let d2 = 0;
      spec.forEach((s, i) => { if (i > 0 && wind[i].role === "S" && s.wv.mode === "pulse") d2 = Math.max(d2, s.wv.d); });
      if (!d2) d2 = 1 - w0.d;
      d2 = Math.max(0.01, Math.min(d2, 1 - w0.d));
      return { Ipk: w0.Ipk, dI: w0.Ipk, D1: w0.d, D2: d2, mode: "pulse" };
    }
    if (w0.mode === "ccm") return { Ipk: w0.Ipk, dI: w0.dI, D1: 0.5, D2: 0.5, mode: "ccm" };
    return { Ipk: 0, dI: 0, D1: 0.5, D2: 0.5, mode: "zero" };
  }
  // correntes de cada enrolamento para um conjunto de espiras N (conserva ampère-espiras)
  //  e MMF por espira (por A do primário) no instante de comutação
  correntesPara(ctx, N) {
    const W = ctx.wind.length, N0 = ctx.wind.map((w) => w.N);
    const sp = ctx.spec.map((s, i) => {
      if (i === 0) return s;
      const k = ((N0[i] / N0[0]) / (N[i] / N[0])) || 1;
      return this.escalar(s, k);
    });
    let sum = 0;
    for (let i = 1; i < W; i++) if (ctx.wind[i].role !== "P") sum += N[i] * sp[i].Ipk;
    const s = new Array(W).fill(0);
    s[0] = 1;
    for (let i = 1; i < W; i++) s[i] = sum > 0 ? (-N[0] * sp[i].Ipk) / sum : 0;
    const hasSec = sum > 0 && ctx.wind.some((w) => w.role === "S");
    return { sp, s, hasSec };
  }
}
