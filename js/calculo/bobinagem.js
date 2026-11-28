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
  porcao(w, T, beff, Fb, s, sp, C, ctx, detail) {
    const lay = this.camadas(w, T, beff, C);
    if (!lay) return null;
    const Pc = MODELOS.perdasCobre, Dp = MODELOS.dispersao;
    const Acu = lay.Acu, cache = new Map();
    let cLoss = 0, cum = 0, I2 = 0, build = 0, F = Fb, pdc = 0;
    const L = lay.layers.length, info = detail ? [] : null;
    for (let li = 0; li < L; li++) {
      const tl = lay.layers[li];
      let G = cache.get(tl);
      if (!G) { G = Pc.coeficientes(w, tl, beff, sp, ctx.delta1); cache.set(tl, G); }
      const dF = tl * s;
      const a0 = Pc.posicaoMMF(C.mode, F, dF, cum, tl);
      const pl = Pc.perdaCamada(w, tl, Acu, G, a0, sp, ctx.rho);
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
