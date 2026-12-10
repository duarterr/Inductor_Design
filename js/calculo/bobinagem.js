// ===================================================================
//  Bobinagem: distribuição das espiras de uma porção em camadas, cálculo da porção
//  (perdas por metro, altura, integral de dispersão) e empilhamento das porções
//  na janela (posições, MLT de cada porção, perdas por enrolamento)
// ===================================================================
class Bobinagem {
  // espiras de uma porção distribuídas em camadas
  //  espiras por camada = ⌊k·b_útil / largura axial do fio⌋
  camadas(w, T, beff, C) {
    if (w.kind === "foil") return { tpl: 1, layers: new Array(T).fill(1), Acu: w.t * beff };
    const tpl = Math.floor((C.kpack * beff) / w.wax);
    if (tpl < 1) return null;
    const L = Math.ceil(T / tpl), layers = [];
    if (C.fill === "full") {
      let r = T;
      for (let i = 0; i < L; i++) { const t = Math.min(tpl, r); layers.push(t); r -= t; }
    } else {
      const base = Math.floor(T / L), r = T % L;
      for (let i = 0; i < L; i++) layers.push(base + (i < r ? 1 : 0));
    }
    return { tpl, layers, Acu: w.Acu };
  }

  // uma porção (perdas por metro de MLT, altura, integral de dispersão)
  //  Fb  = MMF (por A do primário) na entrada da porção
  //  s   = MMF por espira deste enrolamento (por A do primário)
  //  detail = guarda os dados de cada camada (para desenho, comprimentos e relatório)
  //  memo = { G: Map, cam: Map } opcional, reaproveitado entre porções do mesmo fio (mesmo núcleo,
  //  espectro e modo "porcao"): coeficientes de Dowell por espiras/camada e perda de cada camada
  porcao(w, T, beff, Fb, s, sp, C, ctx, detail, memo) {
    const lay = this.camadas(w, T, beff, C);
    if (!lay) return null;
    const Pc = MODELOS.perdasCobre, Dp = MODELOS.dispersao;
    const Acu = lay.Acu, cache = memo ? memo.G : new Map(), cam = memo && C.mode !== "bal" ? memo.cam : null;
    let cLoss = 0, cum = 0, I2 = 0, build = 0, F = Fb, pdc = 0;
    const L = lay.layers.length, info = detail ? [] : null;
    for (let li = 0; li < L; li++) {
      const tl = lay.layers[li];
      let G = cache.get(tl);
      if (!G) { G = Pc.coeficientes(w, tl, beff, sp, ctx.delta1); cache.set(tl, G); }
      const dF = tl * s;
      const a0 = Pc.posicaoMMF(C.mode, F, dF, cum, tl);
      let pl;
      if (cam) {
        const k = tl * 1e6 + a0; // a0 = cum/tl: posição da camada no perfil de MMF
        pl = cam.get(k);
        if (!pl) { pl = Pc.perdaCamada(w, tl, Acu, G, a0, sp, ctx.rho); cam.set(k, pl); }
      } else pl = Pc.perdaCamada(w, tl, Acu, G, a0, sp, ctx.rho);
      cLoss += pl.p; pdc += pl.pdc;
      const F1 = F, F2 = F + dF;
      const dl = Dp.integralCamada(w, tl, Acu, beff, F1, F2);
      I2 += dl.I2;
      if (detail) info.push({ turns: tl, x0: build, rad: w.rad, hcu: dl.hcu, F1, F2, fr: pl.fr, a0, pl: pl.p });
      build += w.rad;
      if (li < L - 1 && C.til > 0) { I2 += Dp.integralEspaco(C.til, F2); build += C.til; }
      F = F2; cum += tl;
    }
    return { cLoss, build, I2, FbEnd: F, layers: lay.layers, tpl: lay.tpl, Acu, wire: w, info, pdc };
  }

  // condução alternada: espiras de cada enrolamento nas porções mais externas que cada porção
  //  (O[i][k]); valem para qualquer fio, só dependem do arranjo e das espiras. Um ramo em paralelo
  //  leva 1/p da corrente do enrolamento: conta T/p espiras efetivas
  espirasFora(toks, W) {
    const O = new Array(toks.length), acc = new Array(W).fill(0);
    for (let i = toks.length - 1; i >= 0; i--) { O[i] = acc.slice(); acc[toks[i].w] += toks[i].T / (toks[i].p || 1); }
    return O;
  }
  // fasores das correntes na base de tempo comum (condução alternada), guardados em ws.
  //  Os enrolamentos depois do 1º entram invertidos no tempo dentro da própria condução: no flyback o
  //  secundário começa no pico e decai (|\), o contrário do primário (/|); assim, nas camadas que veem
  //  os dois, o campo fica contínuo na comutação. Nas formas simétricas a inversão não muda nada.
  //  Fasor de x(d − t): conj(X)·e^(−j2πnd); atraso τ: ·e^(−j2πnτ)
  fasores(ws, ctx) {
    if (ws._fas) return ws._fas;
    const at = ctx.atrasos;
    ws._fas = ws.sp.map((sp, k) => {
      const NH = sp.re.length - 1, re = new Float64Array(NH + 1), im = new Float64Array(NH + 1);
      const inv = k > 0, wv = ctx.spec[k].wv, d = inv && PULSOS.includes(wv.mode) ? wv.d : 0;
      for (let n = 1; n <= NH; n++) {
        const xr = sp.re[n], xi = inv ? -sp.im[n] : sp.im[n];
        const th = -2 * Math.PI * n * (at[k] + d), c = Math.cos(th), s = Math.sin(th);
        re[n] = xr * c - xi * s; im[n] = xr * s + xi * c;
      }
      return { re, im };
    });
    return ws._fas;
  }
  // perdas (W/m de MLT) de uma porção do enrolamento w com condução alternada; Oi = espiras de cada
  //  enrolamento fora desta porção; cf = coeficientes de perdasCobre.coefCampo (calcula se faltar);
  //  fr = fração da corrente do enrolamento nesta porção (1/p num ramo em paralelo)
  perdaAlternada(wire, layers, Acu, beff, Oi, w, ws, ctx, cf, fr = 1) {
    const F = this.fasores(ws, ctx), NH = F[w].re.length - 1, W = F.length;
    if (!cf) cf = MODELOS.perdasCobre.coefCampo(wire, layers, Acu, beff, NH, ctx.rho, ctx.delta1);
    // forma quadrática de perdasCobre.perdaCampo, com o campo externo E' = Σ_k Oi[k]·F_k montado direto
    const Y = F[w], Idc = ws.sp[w].Idc * fr;
    let p = cf.Rdc * Idc * Idc;
    for (let n = 1; n <= NH; n++) {
      let er = 0, ei = 0;
      for (let k = 0; k < W; k++) { const o = Oi[k]; if (o) { er += o * F[k].re[n]; ei += o * F[k].im[n]; } }
      const yr = Y.re[n] * fr, yi = Y.im[n] * fr;
      p += cf.Sa[n] * (er * er + ei * ei) + cf.Sb[n] * (er * yr + ei * yi) + cf.Sc[n] * (yr * yr + yi * yi);
    }
    return p;
  }
  // empilha as porções do carretel para fora: posições, MLT, perdas no cobre e Σ∫F²·MLT
  empilhar(core, toks, pcs, C, W) {
    const Cmp = MODELOS.comprimento, Dp = MODELOS.dispersao;
    const h = core.h * 1e-3, MLTin = Cmp.espiraInterna(core), tape = C.ntape * C.ttape;
    let x = 0, LI = 0;
    const Pw = new Array(W).fill(0), pos = [];
    for (let i = 0; i < toks.length; i++) {
      const pc = pcs[i], bl = pc.build * C.bulge, M = Cmp.espiraMedia(MLTin, x + bl / 2);
      Pw[toks[i].w] += pc.cLoss * M;
      LI += pc.I2 * M;
      pos.push({ x0: x, bl, M });
      x += bl;
      if (i < toks.length - 1 && tape > 0) {
        LI += Dp.integralEspaco(tape, pc.FbEnd) * Cmp.espiraMedia(MLTin, x + tape / 2);
        x += tape;
      }
    }
    x += C.nout * C.ttape;
    return { Pw, LI, build: x, pos, hav: h };
  }
}
