// ===================================================================
//  Forma de onda das correntes: deduzida da forma escolhida e de Ipk e Irms, espectro de
//  Fourier, reescala para outro conjunto de espiras e referência de fluxo para o núcleo
// ===================================================================
// formas de corrente por enrolamento (a 1ª é o padrão)
const FORMAS_CORRENTE = { tri: _t("triangular"), serra: _t("dente de serra"), quad: _t("quadrada"), quad2: _t("quadrada ±"), sen: _t("senoide"), msen: _t("meia senoide") };
// modos com corrente zero numa parte do período (a condução d vale como duty)
const PULSOS = ["pulse", "tripulse", "quad", "msen"];
class EstimadorFormaOnda {
  // forma no período (t de 0 a 1) a partir de Ipk (maior |i|) e Irms; r = Irms/Ipk.
  //  tri   /\ simétrica. r ≤ 1/√3: pulso triangular de 0 a Ipk e de volta a 0 em d = 3r², zero no resto;
  //        r > 1/√3: ondulação triangular sobre nível contínuo (CCM), Irms² = Idc² + ΔI²/12, Ipk = Idc + ΔI/2
  //  serra /| (rampa de subida e queda instantânea). r ≤ 1/√3: rampa de 0 a Ipk em d = 3r², zero no
  //        resto (flyback em DCM/BCM); r > 1/√3: dente de serra sobre nível contínuo, mesmas equações
  //        da triangular (o RMS da ondulação não depende de onde fica o pico; muda o espectro)
  //  quad  pulso retangular 0…Ipk, condução d = r²
  //  quad2 ±Ipk, cada polaridade durante d/2 de cada meio período (d = r²; d = 1 é a quadrada cheia)
  //  sen   Idc + A·sen: Ipk = Idc + A e Irms² = Idc² + A²/2; fica a raiz de maior A (AC puro em
  //        r = 1/√2; com r até ~0,72 arredonda para AC puro); r > 1/√2 dá senoide sobre nível CC
  //  msen  pulsos de meia senoide (retificador ressonante), condução d = 2r²
  //  ok = false quando Irms não é compatível com a forma (a forma é ajustada ao limite)
  deduzir(Ipk, Irms, forma = "tri") {
    Ipk = Math.max(0, +Ipk || 0);
    Irms = Math.max(0, Math.min(+Irms || 0, Ipk));
    if (Ipk <= 0 || Irms <= 0) return { forma, mode: "zero", Ipk: 0, Irms: 0, d: 0, Idc: 0, dI: 0, ok: true };
    const r = Irms / Ipk, base = { forma, Ipk, Irms, ok: true };
    if (forma === "quad") { const d = r * r; return { ...base, mode: "quad", d, Idc: Ipk * d, dI: Ipk }; }
    if (forma === "quad2") { const d = r * r; return { ...base, mode: "quad2", d, Idc: 0, dI: 2 * Ipk }; }
    if (forma === "msen") {
      const d = Math.min(1, 2 * r * r);
      return { ...base, ok: 2 * r * r <= 1.0001, mode: "msen", d, Idc: (2 * Ipk * d) / Math.PI, dI: Ipk };
    }
    if (forma === "sen") {
      const disc = 4 * Ipk * Ipk - 6 * (Ipk * Ipk - Irms * Irms);
      if (disc < 0) return { ...base, ok: false, mode: "sen", d: 1, Idc: 0, A: Ipk, dI: 2 * Ipk };
      const A2 = (2 * Ipk + Math.sqrt(disc)) / 3, A1 = (2 * Ipk - Math.sqrt(disc)) / 3;
      const A = A2 <= Ipk * 1.02 ? Math.min(A2, Ipk) : A1;
      return { ...base, mode: "sen", d: 1, Idc: Ipk - A, A, dI: 2 * A };
    }
    const serra = forma === "serra";
    if (r <= 1 / Math.sqrt(3)) { const d = 3 * r * r; return { ...base, mode: serra ? "pulse" : "tripulse", d, Idc: (Ipk * d) / 2, dI: Ipk }; }
    const x = (2 * Ipk - Math.sqrt(Math.max(0, 4 * Ipk * Ipk - (16 / 3) * (Ipk * Ipk - Irms * Irms)))) / (8 / 3);
    return { ...base, mode: serra ? "serraccm" : "ccm", d: 1, Idc: Ipk - x, dI: 2 * x };
  }
  // amostra um período da forma de onda (t de 0 a 1)
  amostra(wv, t) {
    const P = wv.Ipk;
    switch (wv.mode) {
      case "zero": return 0;
      case "pulse": return t < wv.d ? (P * t) / wv.d : 0;
      case "tripulse": return t < wv.d ? P * (1 - Math.abs((2 * t) / wv.d - 1)) : 0;
      case "serraccm": return P - wv.dI + wv.dI * t;
      case "quad": return t < wv.d ? P : 0;
      case "quad2": return t < wv.d / 2 ? P : t >= 0.5 && t < 0.5 + wv.d / 2 ? -P : 0;
      case "sen": return wv.Idc + wv.A * Math.sin(2 * Math.PI * t);
      case "msen": return t < wv.d ? P * Math.sin((Math.PI * t) / wv.d) : 0;
    }
    const lo = P - wv.dI;
    return lo + wv.dI * (t < 0.5 ? 2 * t : 2 * (1 - t));
  }
  // fração do período em que a corrente conduz (pulsos); 0,5 nas formas contínuas
  conducao(wv) { return PULSOS.includes(wv.mode) ? wv.d : 0.5; }
  // espectro (valores eficazes por harmônico) até NH; o resíduo acima de NH vai para o último.
  //  re/im = fasor eficaz de cada harmônico (|re + j·im| = Ih), com t = 0 no início do período
  espectro(wd, NH) {
    const wv = this.deduzir(wd.ipk, wd.irms, wd.forma);
    const Ih = new Float64Array(NH + 1), re = new Float64Array(NH + 1), im = new Float64Array(NH + 1);
    if (wv.mode === "zero") return { Idc: 0, Ih, re, im, Irms: 0, Ipk: 0, wv };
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
      re[n] = a / Math.SQRT2; im[n] = -b / Math.SQRT2;
      sh += Ih[n] * Ih[n];
    }
    const res = Math.max(0, Irms * Irms - Idc * Idc - sh);
    const hN = Math.sqrt(Ih[NH] * Ih[NH] + res);
    if (Ih[NH] > 0) { re[NH] *= hN / Ih[NH]; im[NH] *= hN / Ih[NH]; } else re[NH] = hN;
    Ih[NH] = hN;
    return { Idc, Ih, re, im, Irms, Ipk: wv.Ipk, wv };
  }
  // espectro multiplicado por k (mesma forma, outra amplitude)
  escalar(sp, k) {
    const L = sp.Ih.length, Ih = new Float64Array(L), re = new Float64Array(L), im = new Float64Array(L);
    for (let n = 0; n < L; n++) { Ih[n] = sp.Ih[n] * k; re[n] = sp.re[n] * k; im[n] = sp.im[n] * k; }
    return { Idc: sp.Idc * k, Ih, re, im, Irms: sp.Irms * k, Ipk: sp.Ipk * k };
  }
  // condução alternada: com fluxo pela corrente e 2+ enrolamentos (flyback, indutor acoplado) os
  //  enrolamentos não conduzem juntos: o 1º no início do período, os demais logo depois dele (início
  //  dos outros = fim da condução do 1º), com a MMF no mesmo sentido (o fluxo é contínuo na comutação).
  //  Devolve o atraso de cada enrolamento (fração do período) ou null (transformador / um enrolamento)
  atrasosAlternados(wind, spec, op) {
    if (!op || op.fluxo === "tensao" || wind.length < 2) return null;
    const t1 = this.conducao(spec[0].wv);
    return wind.map((w, i) => (i === 0 ? 0 : t1));
  }
  // fluxo no núcleo: Bpk = Bk/(N1·Ae) e ΔB = dBk/(N1·Ae); D1/D2 = frações de subida/descida para a
  //  iGSE; mode "sen" = fluxo senoidal. op.fluxo:
  //   "corrente" (indutor, flyback, indutor ressonante): fluxo segue a corrente do enrolamento 1, Bk = L·Ipk
  //     e dBk = L·ΔI; em pulsos, a subida dura a condução do enr. 1 e a descida a dos secundários
  //   "tensao" (transformador: forward, ponte, LLC, DAB): fluxo pela tensão V aplicada no enrolamento 1;
  //     "quad2" (±V, meio período cada): ΔB·N·Ae = V/(2f), Bpk = ΔB/2;
  //     "pulso" (forward, +V durante D, reset 1:1): ΔB·N·Ae = V·D/f, Bpk = ΔB, D = condução do enr. 1
  referenciaMagnetica(wind, spec, op) {
    const w0 = spec[0].wv;
    if (op && op.fluxo === "tensao") {
      const V = Math.max(0, +op.V || 0), f = op.f;
      if (!(V > 0) || !(f > 0)) return { Bk: 0, dBk: 0, D1: 0.5, D2: 0.5, mode: "zero" };
      if (op.formaV === "pulso") {
        const D = Math.max(0.01, Math.min(0.99, this.conducao(w0)));
        const dBk = (V * D) / f;
        return { Bk: dBk, dBk, D1: D, D2: Math.max(0.01, Math.min(D, 1 - D)), mode: "tri" };
      }
      const dBk = V / (2 * f);
      return { Bk: dBk / 2, dBk, D1: 0.5, D2: 0.5, mode: "tri" };
    }
    const L = op ? op.L : 0;
    // pulso triangular simétrico: o fluxo sobe e desce dentro da própria condução
    if (w0.mode === "tripulse") return { Bk: L * w0.Ipk, dBk: L * w0.Ipk, D1: Math.max(0.01, w0.d / 2), D2: Math.max(0.01, w0.d / 2), mode: "tri" };
    if (PULSOS.includes(w0.mode)) {
      let d2 = 0;
      spec.forEach((s, i) => { if (i > 0 && wind[i].role === "S" && s.wv && PULSOS.includes(s.wv.mode)) d2 = Math.max(d2, s.wv.d); });
      if (!d2) d2 = 1 - w0.d;
      d2 = Math.max(0.01, Math.min(d2, 1 - w0.d));
      return { Bk: L * w0.Ipk, dBk: L * w0.Ipk, D1: Math.max(0.01, w0.d), D2: d2, mode: "tri" };
    }
    if (w0.mode === "sen") return { Bk: L * w0.Ipk, dBk: L * w0.dI, D1: 0.5, D2: 0.5, mode: "sen" };
    if (w0.mode === "ccm" || w0.mode === "serraccm" || w0.mode === "quad2") return { Bk: L * w0.Ipk, dBk: L * w0.dI, D1: 0.5, D2: 0.5, mode: "tri" };
    return { Bk: 0, dBk: 0, D1: 0.5, D2: 0.5, mode: "zero" };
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
  // correntes de uma porção quando o enrolamento é dividido em p ramos em paralelo (p[w], 1 = não
  //  dividido): cada ramo leva 1/p da corrente (divisão igual, válida com ramos simétricos).
  //  Devolve { sp: espectro do ramo, s: MMF por espira do ramo, fr: fração 1/p } por enrolamento
  correntesRamo(ws, p) {
    return {
      sp: ws.sp.map((sp, w) => (p[w] > 1 ? this.escalar(sp, 1 / p[w]) : sp)),
      s: ws.s.map((s, w) => s / p[w]),
      fr: p.map((x) => 1 / x),
    };
  }
}
