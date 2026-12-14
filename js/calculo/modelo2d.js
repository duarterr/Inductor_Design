// ===================================================================
//  Modelo de campo 2D aplicado a um projeto avaliado (R, de avaliador.js): monta a janela
//  do núcleo, os blocos de cobre (um por camada) e os condutores na mesma posição do corte
//  desenhado, e calcula com campo2d.js:
//   · entreferro que dá a indutância alvo com espraiamento e posição real do enrolamento
//   · matriz de indutâncias, dispersão com os secundários em curto e circuitos T
//   · perdas no cobre por enrolamento com o campo 2D (inclui o espraiamento do entreferro)
//   · temperaturas pela rede térmica (redeTermica.js) com essas perdas por camada
//  É mais lento que os modelos 1D (dezenas a centenas de ms), por isso roda nos melhores
//  projetos da busca e no projeto selecionado, e não na varredura inteira.
// ===================================================================
class Modelo2D {
  constructor() {
    // carretel típico, usado quando a geometria do núcleo é estimada
    this.parede = 0.8e-3;  // parede do tubo do carretel (m)
    this.folga = 0.5e-3;   // folga entre a última camada útil e a perna externa (m)
  }
  // nome do núcleo sem o sufixo de carretel ("ETD34/17/11 H" → "ETD34/17/11")
  nomeBase(n) { return String(n || "").replace(/\s+[HV](\s*\(.*\))?$/i, "").replace(/\s*\(.*\)$/, "").trim(); }

  // janela do núcleo, trechos quase-3D e posição do carretel (m)
  //  { ww, hw, x0 (face da perna → tubo), y0 (fundo da janela → início da largura útil b),
  //    segs, Ae, le, Ve, Ag (área do entreferro), estimada, fam }
  geometria(core) {
    const mm = 1e-3, g = GEOMETRIA_NUCLEOS[this.nomeBase(core.n)];
    const b = core.b * mm, h = core.h * mm, base = { Ae: core.Ae * 1e-6, le: core.le * mm, Ve: core.Ve * 1e-9 };
    if (g) {
      const hw = 2 * g.D * mm, F = g.F * mm, ww = ((g.E - g.F) / 2) * mm;
      let segs, Ag, legW = F, perim;
      if (g.fam === "EE" || g.fam === "EI" || g.fam === "EFD") {
        const legD = (g.fam === "EFD" ? g.F2 : g.C) * mm;
        segs = [{ reg: "IW", L: 2 * legD }, { reg: "OW", L: 2 * F }, { reg: "OW", th: 2 * Math.PI, r0: 0 }];
        Ag = F * legD;
        perim = 2 * (F + legD);
      } else {
        perim = Math.PI * F;
        const th = g.fam === "PQ" ? 2 * Math.atan(g.C / g.G) : 2 * Math.atan(g.C / g.E);
        segs = [{ reg: "IW", th: 2 * th, r0: F / 2 }, { reg: "OW", th: 2 * (Math.PI - th), r0: F / 2 }];
        Ag = (Math.PI * F * F) / 4;
      }
      const x0 = core.tA > 0 ? Math.max(0, (core.tA * mm - legW) / 2) : this.parede;
      return { ...base, ww, hw, x0, y0: Math.max(0, (hw - b) / 2), segs, Ag, perim, estimada: false, fam: g.fam, g };
    }
    // estimada pelo carretel: perna = tubo − 2·parede; janela = carretel + abas/folga
    const p = this.parede, aba = Math.max(0.7e-3, 0.05 * b);
    const hw = b + 2 * aba, ww = p + h + this.folga;
    let segs, legW, perim;
    if (core.shape === "rect" || core.shape === "oval") {
      const A = core.tA > 0 ? core.tA * mm - 2 * p : Math.sqrt(base.Ae), B = core.tB > 0 ? core.tB * mm - 2 * p : base.Ae / A;
      legW = A;
      perim = core.shape === "rect" ? 2 * (A + B) : 2 * Math.abs(A - B) + Math.PI * Math.min(A, B);
      if (core.shape === "rect") segs = [{ reg: "IW", L: 2 * B }, { reg: "OW", L: 2 * A }, { reg: "OW", th: 2 * Math.PI, r0: 0 }];
      else {
        // oblonga: lados retos (maior − menor) e duas pontas em semicírculo de Ø = menor
        const lo = Math.max(A, B), cu = Math.min(A, B), th = 0.5 * Math.PI;
        segs = [{ reg: B >= A ? "IW" : "OW", L: 2 * (lo - cu) }, { reg: "IW", th: 2 * th, r0: cu / 2 }, { reg: "OW", th: 2 * (Math.PI - th), r0: cu / 2 }];
      }
    } else {
      legW = core.tA > 0 ? core.tA * mm - 2 * p : Math.sqrt((4 * base.Ae) / Math.PI);
      perim = Math.PI * legW;
      const th = 0.55 * Math.PI; // fração dentro da janela típica de PQ/RM
      segs = [{ reg: "IW", th: 2 * th, r0: legW / 2 }, { reg: "OW", th: 2 * (Math.PI - th), r0: legW / 2 }];
    }
    return { ...base, ww, hw, x0: p, y0: aba, segs, Ag: base.Ae, perim, estimada: true, fam: core.fam, shape: core.shape };
  }

  // dados térmicos do núcleo para redeTermica.js (m, m², m³): perna central (área, altura sem o
  //  entreferro), superfícies externas e fração do contorno do enrolamento coberta pelas pernas
  //  externas. Da tabela de geometria (framework de J. R. Neusser) ou estimados pelo Ve
  nucleoTermico(geo, lg) {
    const mm = 1e-3, g = geo.g, Acl = geo.Ag, hcl = Math.max(geo.hw - lg, 0.5 * geo.hw);
    const base = { Acl, hcl, Vcl: Math.min(Acl * hcl, 0.9 * geo.Ve), Ve: geo.Ve };
    if (g && g.Sv > 0 && g.A > 0) {
      const A = g.A * mm, C = g.C * mm;
      return { ...base, Sv: g.Sv * 1e-6, St: g.St * 1e-6, H: 2 * g.B * mm, Ltopo: (A * C) / (2 * (A + C)), cov: g.cov, estimada: false };
    }
    // estimada: razões medianas da tabela de geometria (superfície ∝ Ve^(2/3), medidas ∝ Ve^(1/3))
    const r = geo.shape === "round" || geo.fam === "PQ" || geo.fam === "RM", v13 = Math.cbrt(geo.Ve), v23 = v13 * v13;
    return { ...base, Sv: (r ? 5.5 : 5.0) * v23, St: (r ? 1.2 : 0.95) * v23, H: (r ? 1.4 : 1.75) * v13, Ltopo: (r ? 0.3 : 0.21) * v13,
      cov: r ? 0.5 : geo.shape === "oval" ? 0.3 : 0.25, estimada: true };
  }

  // temperaturas pela rede térmica, com as perdas no cobre de cada bloco (Pb, W) e Pcore (W)
  termico(R, ctx, geo, blocos, Pb, lg) {
    const RT = MODELOS.redeTermica, C = ctx.cons, nuc = this.nucleoTermico(geo, lg);
    const b = R.core.b * 1e-3, mg = C.margin;
    // a fita de margem conta como aba do carretel; o resto da folga axial é ar
    const jan = { ww: geo.ww, hw: geo.hw, abaInf: geo.y0 + mg, abaSup: Math.max(0, geo.hw - geo.y0 - b) + mg };
    const W = ctx.wind;
    const bt = blocos.map((bl, i) => {
      const k = RT.condutividade(bl.fio);
      return { grupo: bl.grupo, x1: bl.x1, x2: bl.x2, y1: bl.y1, y2: bl.y2, mlt: geo.perim + Math.PI * (bl.x1 + bl.x2), kt: k.kt, ka: k.ka, P: Pb[i], nome: W[bl.w].name + " " + (bl.camada || i + 1) };
    });
    const rede = RT.montar(nuc, jan, bt);
    const Tamb = isFinite(ctx.op.Tamb) ? ctx.op.Tamb : 25;
    const r = RT.resolver(rede, R.Pcore, Pb, Tamb);
    return { ...r, Tamb, nomes: rede.nomes, nucEstimado: nuc.estimada || geo.estimada, dT: r.Tmax - Tamb };
  }

  // blocos (um por camada) e condutores na posição do corte desenhado (drawSection)
  montar(R, ctx, geo) {
    const C = ctx.cons, W = ctx.wind.length;
    const b = R.core.b * 1e-3, mg = C.margin, beff = b - 2 * mg;
    const blocos = [], cond = [], fr = R.ramos.map((p) => 1 / p), camadas = new Array(W).fill(0);
    R.toks.forEach((t, i) => {
      const pc = R.pcs[i], p = R.st.pos[i], w = pc.wire, f = fr[t.w];
      // grupo térmico (comprimento característico da convecção): a porção inteira, como o bloco
      //  único por enrolamento dos exemplos do framework
      const grupo = i;
      pc.info.forEach((L) => {
        const xc = geo.x0 + p.x0 + (L.x0 + L.rad / 2) * C.bulge;
        const cam = ++camadas[t.w];
        if (w.kind === "foil") {
          blocos.push({ x1: xc - w.t / 2, x2: xc + w.t / 2, y1: geo.y0 + mg, y2: geo.y0 + mg + beff, N: L.turns, w: t.w, fr: f, foil: true, camada: cam, grupo, fio: { tipo: "foil", t: w.t, tIsol: C.tfoil } });
          return;
        }
        const n = L.turns, pitch = C.fill === "full" ? w.wax / C.kpack : beff / n;
        const y1 = geo.y0 + mg, y2 = y1 + Math.min(beff, n * pitch);
        const bl = { x1: xc - w.rad / 2, x2: xc + w.rad / 2, y1, y2, N: n, w: t.w, fr: f, camada: cam, grupo,
          fio: w.kind === "litz" ? { tipo: "litz", n: w.strands, ds: w.dcu, D: w.dout } : { tipo: "round", dcu: w.dcu, D: w.dout } };
        blocos.push(bl);
        const Acel = ((bl.x2 - bl.x1) * (bl.y2 - bl.y1)) / (n * w.npar);
        for (let j = 0; j < n; j++) {
          const yc = y1 + pitch * (j + 0.5);
          for (let k = 0; k < w.npar; k++) {
            const litz = w.kind === "litz";
            cond.push({ x: xc, y: yc + (k - (w.npar - 1) / 2) * w.dout, w: t.w, fr: f / w.npar, rs: w.dcu / 2, ns: litz ? w.strands : 1, Acel, litz, b: blocos.length - 1 });
          }
        }
      });
    });
    const Nt = R.d.N.slice(0, W);
    return { blocos, cond, Nt };
  }

  // fasores de PICO por enrolamento (dc, re[], im[]) com o sinal de cada MMF
  fasores(R, ctx) {
    const ws = R.ws, W = ctx.wind.length;
    const F = ctx.atrasos ? MODELOS.bobinagem.fasores(ws, ctx) : null;
    return ws.sp.map((sp, w) => {
      const NH = sp.re.length - 1, re = new Float64Array(NH + 1), im = new Float64Array(NH + 1);
      // transformador (condução simultânea): secundários com a MMF contrária à do primário
      const sg = F ? 1 : w === 0 ? 1 : Math.sign(ws.s[w]) || -1;
      for (let n = 1; n <= NH; n++) { re[n] = Math.SQRT2 * sg * (F ? F[w].re[n] : sp.re[n]); im[n] = Math.SQRT2 * sg * (F ? F[w].im[n] : sp.im[n]); }
      return { dc: sg * sp.Idc, re, im };
    }).slice(0, W);
  }

  // cálculo completo para o projeto R; resultado guardado em R.m2d
  calcular(R, ctx) {
    if (R.m2d) return R.m2d;
    const C2 = MODELOS.campo2d, geo = this.geometria(R.core);
    const { blocos, cond, Nt } = this.montar(R, ctx, geo);
    const W = Nt.length, mu = R.mat.mu, out = { geo, W };
    if (!blocos.length) return (R.m2d = null);
    const yg = geo.hw / 2;
    // entreferro: o do modelo empírico e o que o modelo 2D pede para a indutância alvo
    const lgEmp = R.ce.gap.ok ? R.ce.gap.lg : 0;
    const comGap = lgEmp > 0 && ctx.op.L > 0;
    out.lgEmp = lgEmp;
    if (comGap) {
      out.L11emp = C2.indutanciaPropria(geo, blocos, Nt, 0, lgEmp, yg, mu);
      out.lg = C2.entreferroPara(geo, blocos, Nt, 0, ctx.op.L, yg, mu, lgEmp);
    } else out.lg = 0;
    const gap = out.lg > 0 ? { hg: out.lg, yg } : null;
    out.L = C2.matrizL(geo, blocos, Nt, gap, mu);
    // dispersão vista do enrolamento 1 com os secundários em curto, na mesma divisão de MMF do
    //  modelo 1D (s = MMF por espira por A do primário): Llk = 2·W(MMF total zero)/I1²
    if (W > 1 && R.ws.hasSec) {
      const s = R.ws.s;
      const ex = blocos.map((b) => ({ x1: b.x1, x2: b.x2, y1: b.y1, y2: b.y2, NI: b.N * b.fr * s[b.w] }));
      out.Llk = 2 * C2.energiaJanela(geo, ex, gap ? gap.hg : 0);
      // circuitos T de cada par (1, j), referidos ao enrolamento 1
      out.T = [];
      for (let j = 1; j < W; j++) {
        const n = Nt[0] / Nt[j], Lm = n * out.L[0][j];
        out.T.push({ j, Lm, Lk1: out.L[0][0] - Lm, Lk2: n * n * out.L[j][j] - Lm, Lsc: out.L[0][0] - (out.L[0][j] * out.L[0][j]) / out.L[j][j] });
      }
    }
    // perdas no cobre com o campo 2D (folha: fica o valor do modelo 1D)
    const fas = this.fasores(R, ctx);
    const pr = C2.perdas(geo, blocos, cond, Nt, fas, ctx.op.f, gap, ctx.rho);
    const temFolha = new Array(W).fill(false);
    blocos.forEach((b) => { if (b.foil) temFolha[b.w] = true; });
    out.Pw = pr.P.map((p, w) => (temFolha[w] ? R.Pw[w] : p));
    out.folha = temFolha;
    out.Pcu = out.Pw.reduce((a, b) => a + b, 0);
    // perdas por bloco (camada): soma dos condutores; folha, o 1D do enrolamento dividido pelas espiras
    const Pb = new Array(blocos.length).fill(0);
    cond.forEach((c, i) => (Pb[c.b] += pr.Pc[i]));
    blocos.forEach((bl, i) => {
      if (!bl.foil) return;
      const Nw = blocos.filter((o) => o.foil && o.w === bl.w).reduce((s, o) => s + o.N, 0);
      Pb[i] = (out.Pw[bl.w] * bl.N) / (Nw || 1);
    });
    out.Pb = Pb;
    try { out.term = this.termico(R, ctx, geo, blocos, Pb, out.lg > 0 ? out.lg : lgEmp); } catch (e) { out.term = null; }
    return (R.m2d = out);
  }

  // troca no resultado R as grandezas do modelo 1D pelas do 2D (Pcu por enrolamento, Ptot, ΔT,
  //  dispersão, entreferro) e refaz restrições, alertas e nota de fabricação. Os valores 1D ficam
  //  em R.v1d. Devolve false se o 2D não se aplica (sem enrolamentos) ou falha
  aplicar(R, ctx) {
    if (R.v1d || !R.pcs) return !!R.v1d;
    let m;
    try { m = this.calcular(R, ctx); } catch (e) { return false; }
    if (!m) return false;
    const M = MODELOS, I = (w) => R.ws.sp[w].Irms;
    R.v1d = { Pw: R.Pw, Pcu: R.Pcu, Ptot: R.Ptot, dT: R.dT, Llk: R.Llk, LlkPct: R.LlkPct, lg: R.ce.gap.lg, manuf: R.manuf, Fr: R.Fr };
    R.Pw = m.Pw.slice(); R.Pcu = m.Pcu; R.Ptot = R.Pcu + R.Pcore;
    R.dT = m.term && m.term.ok ? m.term.dT : M.termico.elevacao(R.core, R.Ptot);
    if (R.ws.hasSec && isFinite(m.Llk)) { R.Llk = m.Llk; R.LlkPct = ctx.op.L > 0 ? (R.Llk / ctx.op.L) * 100 : NaN; }
    R.lg = m.lg > 0 ? m.lg : R.ce.gap.lg;
    R.Fr = R.Pw.map((p, w) => (I(w) > 0 && R.Rdc[w] > 0 ? p / (R.Rdc[w] * I(w) * I(w)) : 1));
    R.ok = true; R.reasons = []; R.flags = [];
    M.avaliador.restricoes(R, ctx);
    M.avaliador.alertas(R, ctx);
    R.manufWhy = [];
    R.manuf = M.fabricacao.calcular(R.d, R.pcs, R.toks, R.lg, R.fill, ctx.wind.length, R.manufWhy);
    return true;
  }

  // reavalia com o 2D os K primeiros da lista já ordenada (assíncrono, cede a vez à tela).
  //  onProg(i, K) a cada projeto; cancelar() → true interrompe (a lista fica como está).
  //  Os que deixam de atender os limites saem; os demais ficam no topo, na ordem da nota com os
  //  valores 2D; o resto segue na ordem do 1D. Devolve { n, fora, cancelado }
  async refinar(lista, ctx, K, onProg, cancelar) {
    K = Math.min(Math.max(0, Math.floor(+K) || 0), lista.length);
    const top = lista.slice(0, K);
    let fora = 0;
    for (let i = 0; i < top.length; i++) {
      if (cancelar && cancelar()) {
        top.forEach((r) => (r.v1d ? this.desfazer(r, ctx) : null));
        return { n: 0, fora: 0, cancelado: true };
      }
      this.aplicar(top[i], ctx);
      if (onProg) onProg(i + 1, K);
      await cederVez(false);
    }
    const ok = top.filter((r) => r.ok && r.v1d), sem2d = top.filter((r) => r.ok && !r.v1d);
    fora = top.length - ok.length - sem2d.length;
    lista.splice(0, K, ...ok, ...sem2d);
    if (lista.length) { MODELOS.classificador.pontuar(lista, ctx.weights); MODELOS.classificador.ordenar(lista); }
    return { n: ok.length, fora, cancelado: false };
  }

  // volta R aos valores 1D (cancelamento no meio do refino)
  desfazer(R, ctx) {
    const v = R.v1d;
    if (!v) return;
    Object.assign(R, { Pw: v.Pw, Pcu: v.Pcu, Ptot: v.Ptot, dT: v.dT, Llk: v.Llk, LlkPct: v.LlkPct, manuf: v.manuf, Fr: v.Fr });
    delete R.lg; delete R.v1d;
    R.ok = true; R.reasons = []; R.flags = [];
    MODELOS.avaliador.restricoes(R, ctx); MODELOS.avaliador.alertas(R, ctx);
    R.manufWhy = [];
    R.manuf = MODELOS.fabricacao.calcular(R.d, R.pcs, R.toks, R.ce.gap.lg, R.fill, ctx.wind.length, R.manufWhy);
  }
}
