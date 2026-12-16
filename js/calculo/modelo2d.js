// ===================================================================
//  Modelo de campo 2D aplicado a um projeto avaliado (R, de avaliador.js): monta a janela
//  do núcleo e as camadas de cobre na mesma posição do corte desenhado, e calcula com o
//  modelo em camadas de Ewald (camadas.js):
//   · entreferro que dá a indutância alvo com espraiamento e posição real do enrolamento
//   · matriz de indutâncias, dispersão com os secundários em curto e circuitos Γ
//   · capacitâncias pela energia elétrica entre camadas (capacitancia.js)
//   · perdas no cobre por enrolamento com o campo 2D (inclui o espraiamento do entreferro)
//   · temperaturas pela rede térmica (redeTermica.js) com essas perdas por camada
//  É mais lento que os modelos 1D, por isso roda nos melhores projetos da busca (ou em todos os
//  guardados, no modo Somente 2D) e no projeto selecionado, e não na varredura inteira.
// ===================================================================
class Modelo2D {
  constructor() {
    // carretel típico, usado quando a geometria do núcleo é estimada
    this.parede = 0.8e-3;  // parede do tubo do carretel (m)
    this.folga = 0.5e-3;   // folga entre a última camada útil e a perna externa (m)
  }
  // nome do núcleo sem o sufixo de carretel ("ETD34/17/11 H" → "ETD34/17/11")

  // janela do núcleo, trechos quase-3D e posição do carretel (m)
  //  { ww, hw, x0 (face da perna → tubo), y0 (fundo da janela → início da largura útil b),
  //    segs, Ae, le, Ve, Ag (área do entreferro), estimada, fam }
  geometria(core) {
    const mm = 1e-3, g = geometriaNucleo(core);
    const b = core.b * mm, h = core.h * mm, base = { Ae: core.Ae * 1e-6, le: core.le * mm, Ve: core.Ve * 1e-9 };
    if (g) {
      const hw = 2 * g.D * mm, F = g.F * mm, ww = ((g.E - g.F) / 2) * mm;
      let segs, Ag, legW = F, perim;
      if (g.fam === "E" || g.fam === "EFD") {
        const legD = (g.fam === "EFD" ? g.F2 : g.C) * mm;
        segs = [{ reg: "IW", L: 2 * legD }, { reg: "OW", L: 2 * F }, { reg: "OW", th: 2 * Math.PI, r0: 0 }];
        Ag = F * legD;
        perim = 2 * (F + legD);
      } else if ((g.fam === "RM" || g.fam === "ATQ") && g.G > 0) {
        // RM e ATQ: as pernas externas cobrem o contorno do enrolamento fora das duas aberturas de
        //  largura G na janela de diâmetro E (ângulo aberto 4·asin(G/E), o mesmo do cov da tabela)
        const ab = 4 * Math.asin(Math.min(1, g.G / g.E));
        if (g.fam === "ATQ" && g.F2 > 0) {
          // perna oblonga: eixo maior F na direção das pernas externas, menor F2; os lados retos
          //  ficam nas aberturas
          const F2 = g.F2 * mm, reto = Math.max(0, F - F2);
          segs = [{ reg: "OW", L: 2 * reto }, { reg: "IW", th: 2 * Math.PI - ab, r0: F2 / 2 }, { reg: "OW", th: ab, r0: F2 / 2 }];
          Ag = (Math.PI * F2 * F2) / 4 + F2 * reto;
          perim = Math.PI * F2 + 2 * reto;
        } else {
          segs = [{ reg: "IW", th: 2 * Math.PI - ab, r0: F / 2 }, { reg: "OW", th: ab, r0: F / 2 }];
          Ag = (Math.PI * F * F) / 4;
          perim = Math.PI * F;
        }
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
  //  externas. Das colunas de geometria da tabela de núcleos ou estimados pelo Ve
  nucleoTermico(geo, lg) {
    const mm = 1e-3, g = geo.g, Acl = geo.Ag, hcl = Math.max(geo.hw - lg, 0.5 * geo.hw);
    const base = { Acl, hcl, Vcl: Math.min(Acl * hcl, 0.9 * geo.Ve), Ve: geo.Ve };
    if (g && g.Sv > 0 && g.St > 0 && g.A > 0 && g.B > 0 && g.C > 0 && g.cov > 0) {
      // comprimento característico do topo = área / perímetro do contorno real. O perímetro sai de
      //  Sv = perímetro·2B − 2·abertura·2D (abertura G nos núcleos abertos, E nos E): para E, EFD e
      //  ATQ é o retângulo A × C; para RM e PQ, o contorno medido no desenho
      const ab = (g.fam === "PQ" || g.fam === "RM" || g.fam === "ATQ" ? g.G : g.E) || 0;
      const perim = (g.Sv + 4 * ab * (g.D || 0)) / (2 * g.B);
      const A = g.A * mm, C = g.C * mm, Ltopo = perim > 0 ? (g.St / perim) * mm : (A * C) / (2 * (A + C));
      return { ...base, Sv: g.Sv * 1e-6, St: g.St * 1e-6, H: 2 * g.B * mm, Ltopo, cov: g.cov, estimada: false };
    }
    // estimada: razões medianas da tabela de geometria (superfície ∝ Ve^(2/3), medidas ∝ Ve^(1/3))
    const r = geo.shape === "round" || geo.fam === "PQ" || geo.fam === "RM", v13 = Math.cbrt(geo.Ve), v23 = v13 * v13;
    return { ...base, Sv: (r ? 5.5 : 5.0) * v23, St: (r ? 1.2 : 0.95) * v23, H: (r ? 1.4 : 1.75) * v13, Ltopo: (r ? 0.3 : 0.21) * v13,
      cov: r ? 0.5 : geo.shape === "oval" ? 0.3 : 0.25, estimada: true };
  }

  // temperaturas pela rede térmica, com as perdas no cobre de cada bloco (Pb, W) e no núcleo (Pcore, W).
  //  Devolve também Tb (°C de cada bloco) e Tnuc (média do corpo e da perna, pesada pela perda)
  //  rede: a já montada (iterações eletrotérmicas); T0: temperaturas de partida (°C por nó)
  termico(R, ctx, geo, blocos, Pb, lg, Pcore, rede, T0) {
    const RT = MODELOS.redeTermica;
    if (!rede) rede = this.redeTermica(R, ctx, geo, blocos, lg);
    const Tamb = isFinite(ctx.op.Tamb) ? ctx.op.Tamb : 25;
    const r = RT.resolver(rede, Pcore, Pb, Tamb, T0);
    const fcl = isFinite(rede.fcl) ? rede.fcl : 0.5;
    return { ...r, Tamb, nomes: rede.nomes, nucEstimado: rede.nucEstimado, dT: r.Tmax - Tamb, rede,
      Tb: r.T.slice(2), Tnuc: fcl * r.T[1] + (1 - fcl) * r.T[0] };
  }
  // monta a rede térmica do projeto (geometria e materiais; as perdas entram em resolver)
  redeTermica(R, ctx, geo, blocos, lg) {
    const RT = MODELOS.redeTermica, C = ctx.cons, nuc = this.nucleoTermico(geo, lg);
    const b = R.core.b * 1e-3, mg = C.margin;
    // a fita de margem conta como aba do carretel; o resto da folga axial é ar
    const jan = { ww: geo.ww, hw: geo.hw, abaInf: geo.y0 + mg, abaSup: Math.max(0, geo.hw - geo.y0 - b) + mg };
    const W = ctx.wind;
    const bt = blocos.map((bl, i) => {
      const k = RT.condutividade(bl.fio);
      return { grupo: bl.grupo, x1: bl.x1, x2: bl.x2, y1: bl.y1, y2: bl.y2, mlt: geo.perim + Math.PI * (bl.x1 + bl.x2), kt: k.kt, ka: k.ka, P: 0, nome: W[bl.w].name + " " + (bl.camada || i + 1) };
    });
    const rede = RT.montar(nuc, jan, bt);
    rede.nucEstimado = nuc.estimada || geo.estimada;
    return rede;
  }

  // blocos (um por camada, extensão externa do fio: rede térmica) e camadas condutoras (largura
  //  de cobre: modelo em camadas) na posição do corte desenhado (drawSection)
  montar(R, ctx, geo) {
    const C = ctx.cons, W = ctx.wind.length;
    const b = R.core.b * 1e-3, mg = C.margin, beff = b - 2 * mg;
    const blocos = [], cond = [], fr = R.ramos.map((p) => 1 / p), camadas = new Array(W).fill(0);
    // capacitância: espiras do enrolamento antes de cada camada (ramos em paralelo recomeçam do 0)
    //  e sentido de cada camada (zigue-zague dentro da porção, a primeira de baixo para cima)
    const CP = MODELOS.capacitancia, feitas = new Array(W).fill(0);
    R.toks.forEach((t, i) => {
      const pc = R.pcs[i], p = R.st.pos[i], w = pc.wire, f = fr[t.w];
      if (R.ramos[t.w] > 1) feitas[t.w] = 0;
      let dir = 1;
      // grupo térmico (comprimento característico da convecção): a porção inteira do enrolamento
      const grupo = i;
      pc.info.forEach((L) => {
        const xc = geo.x0 + p.x0 + (L.x0 + L.rad / 2) * C.bulge;
        const cam = ++camadas[t.w];
        const y1 = geo.y0 + mg;
        if (w.kind === "foil") {
          blocos.push({ x1: xc - w.t / 2, x2: xc + w.t / 2, y1, y2: y1 + beff, N: L.turns, w: t.w, fr: f, foil: true, camada: cam, grupo, fio: { tipo: "foil", t: w.t, tIsol: C.tfoil } });
          cond.push({ x1: xc - w.t / 2, x2: xc + w.t / 2, y1, y2: y1 + beff, w: t.w, N: L.turns, fr: f, NI: L.turns * f, b: blocos.length - 1, fio: { tipo: "foil", t: w.t },
            el: { tipo: "foil", xc, r: w.t / 2, d: 0, nc: L.turns, s0: feitas[t.w], dir } });
          feitas[t.w] += L.turns; dir = -dir;
          return;
        }
        const n = L.turns, pitch = C.fill === "full" ? w.wax / C.kpack : beff / n;
        const y2 = y1 + Math.min(beff, n * pitch);
        const litz = w.kind === "litz";
        const bl = { x1: xc - w.rad / 2, x2: xc + w.rad / 2, y1, y2, N: n, w: t.w, fr: f, camada: cam, grupo,
          fio: litz ? { tipo: "litz", n: w.strands, ds: w.dcu, D: w.dout } : { tipo: "round", dcu: w.dcu, D: w.dout } };
        blocos.push(bl);
        // camada PC: só o cobre (fio redondo) ou o feixe sem a cobertura externa (litz; aqui o Ø externo)
        const lc = litz ? w.dout : w.dcu;
        cond.push({ x1: xc - lc / 2, x2: xc + lc / 2, y1, y2, w: t.w, N: n, fr: f, NI: n * f, b: blocos.length - 1,
          fio: litz ? { tipo: "litz", rs: w.dcu / 2, ns: w.strands, rd: w.dout / 2, npar: w.npar } : { tipo: "round", rs: w.dcu / 2, ns: 1, npar: w.npar },
          // eletrostática: raio da superfície condutora e isolação até a face externa do fio
          el: litz ? { tipo: "round", xc, r: w.dout / 2 - CP.isolacaoLitz(w.dcu), d: CP.isolacaoLitz(w.dcu), nc: n * w.npar, s0: feitas[t.w], dir }
            : { tipo: "round", xc, r: w.dcu / 2, d: (w.dout - w.dcu) / 2, nc: n * w.npar, s0: feitas[t.w], dir } });
        feitas[t.w] += n; dir = -dir;
      });
    });
    const Nt = R.d.N.slice(0, W);
    return { blocos, cond, Nt };
  }

  // capacitâncias (capacitancia.js) das camadas montadas: não dependem do material nem da
  //  temperatura, e ficam na montagem (pre)
  capacitancias(R, ctx, geo, cond, Nt) {
    const C = ctx.cons, MC = MODELOS.camadas, W = Nt.length;
    const cam = cond.map((c) => ({ ...c.el, w: c.w, N: c.N, y1: c.y1, y2: c.y2, Ns: Nt[c.w] || 1 }));
    const nuc = { W: geo.ww, ml: (x) => MC.mlt(geo.segs, x, 0), mlIW: (x) => MC.mlt(geo.segs.filter((s) => s.reg === "IW"), x, 0),
      Lin: [{ t: geo.x0, e: MODELOS.capacitancia.eIso }], Lout: [{ t: C.nout * C.ttape, e: MODELOS.capacitancia.eIso }] };
    const r = MODELOS.capacitancia.calcular(cam, nuc, W, Nt);
    delete r.Q; delete r.Qr; delete r.det;
    return r;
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

  // estrutura para camadas.js: janela, camadas condutoras, MMF por A de cada enrolamento,
  //  trechos retos e curvos e núcleo
  estrutura(R, ctx, geo, cond, W) {
    const theta = new Array(W).fill(0);
    cond.forEach((c) => (theta[c.w] += c.NI));
    return { jan: { h: geo.hw, W: geo.ww }, cond, nW: W, theta, trechos: geo.segs, yg: geo.hw / 2,
      nuc: { le: geo.le, Ve: geo.Ve, Ag: geo.Ag, mur: R.mat.mu } };
  }

  // cálculo completo para o projeto R; resultado guardado em R.m2d.
  //  pre (opcional): a montagem de outro projeto com o mesmo núcleo, espiras, arranjo e fios (out.pre),
  //  que só difere no material: geometria, camadas e campo são reaproveitados (a busca em 2D)
  calcular(R, ctx, pre) {
    if (R.m2d) return R.m2d;
    const MC = MODELOS.camadas;
    if (!pre) {
      const geo = this.geometria(R.core), mt = this.montar(R, ctx, geo);
      pre = { geo, ...mt, est: mt.blocos.length ? this.estrutura(R, ctx, geo, mt.cond, mt.Nt.length) : null };
    }
    const { geo, blocos, cond, Nt } = pre;
    const W = Nt.length, out = { geo, W, pre };
    if (!blocos.length) return (R.m2d = null);
    if (!pre.cap) { try { pre.cap = this.capacitancias(R, ctx, geo, cond, Nt); } catch (e) { pre.cap = null; } }
    out.cap = pre.cap;
    // o campo não depende do material; o núcleo (µr) entra só na folha do entreferro e na energia do núcleo
    const est = pre.est.nuc.mur === R.mat.mu ? pre.est : { ...pre.est, nuc: { ...pre.est.nuc, mur: R.mat.mu } };
    // entreferro: o do modelo empírico e o que o modelo em camadas pede para a indutância alvo
    const lgEmp = R.ce.gap.ok ? R.ce.gap.lg : 0;
    const comGap = lgEmp > 0 && ctx.op.L > 0;
    out.lgEmp = lgEmp;
    if (comGap) {
      out.L11emp = MC.resolver(est, lgEmp).L[0][0];
      out.lg = MC.entreferroPara(est, 0, ctx.op.L, lgEmp);
      if (!(out.lg > 0)) out.lg = lgEmp;
    } else out.lg = 0;
    const sol = MC.resolver(est, out.lg);
    out.L = sol.L;
    // dispersão vista do enrolamento 1 com os secundários em curto, na mesma divisão de MMF do
    //  modelo 1D (s = corrente de cada enrolamento por A do primário): Llk = sᵀ·L·s
    if (W > 1 && R.ws.hasSec) {
      const s = R.ws.s;
      let Llk = 0;
      for (let i = 0; i < W; i++) for (let j = 0; j < W; j++) Llk += s[i] * s[j] * out.L[i][j];
      out.Llk = Llk;
      // circuito Γ (cantiléver) de cada par (1, j), referido ao enrolamento 1: dispersão Lσ (= Lcc, o que
      //  se mede no 1 com o j em curto) em série, Lm' = M²/Lj em derivação e transformador ideal a:1 com
      //  a = M/Lj. Reproduz L1, Lj e M sem escolher uma relação de espiras, e nunca dá indutância negativa
      //  (o circuito T com a relação de espiras divide a dispersão entre os lados de forma arbitrária)
      out.G = [];
      for (let j = 1; j < W; j++) {
        const M = out.L[0][j], Lj = out.L[j][j];
        out.G.push({ j, Ls: out.L[0][0] - (M * M) / Lj, Lm: (M * M) / Lj, a: M / Lj, n: Nt[0] / Nt[j] });
      }
    }
    // perdas no cobre (folha: o valor do modelo 1D, corrigido por ρ) e no núcleo, em equilíbrio
    //  eletrotérmico com a rede: cada camada com a resistividade da sua temperatura, o núcleo com a
    //  dele; repete até nenhuma temperatura mudar mais de 0,2 °C. Parte da temperatura do 1D (R.T)
    const fas = this.fasores(R, ctx), Cu = MODELOS.cobre;
    const temFolha = new Array(W).fill(false);
    cond.forEach((c) => { if (c.fio.tipo === "foil") temFolha[c.w] = true; });
    const T1 = isFinite(R.T) ? R.T : ctx.op.T, lgT = out.lg > 0 ? out.lg : lgEmp;
    let Tb = blocos.map(() => T1), Tnuc = T1, term = null, Pb = null, Pw = null, Pcore = R.Pcore, it = 0;
    for (; it < 25; it++) {
      const pr = MC.perdas(est, sol, fas, ctx.op.f, (i) => Cu.resistividade(Tb[cond[i].b]));
      Pb = new Array(blocos.length).fill(0);
      cond.forEach((c, i) => (Pb[c.b] += pr.Pc[i]));
      // folha: 1D do enrolamento dividido pelas espiras, com ρ da temperatura de cada camada
      blocos.forEach((bl, i) => {
        if (!bl.foil) return;
        const Nw = blocos.filter((o) => o.foil && o.w === bl.w).reduce((s, o) => s + o.N, 0);
        Pb[i] = ((R.Pw[bl.w] * bl.N) / (Nw || 1)) * (Cu.resistividade(Tb[i]) / Cu.resistividade(T1));
      });
      Pw = Array.from(pr.Pw);
      temFolha.forEach((f, w) => { if (f) Pw[w] = blocos.reduce((s, bl, i) => s + (bl.foil && bl.w === w ? Pb[i] : 0), 0); });
      Pcore = MODELOS.nucleo.perdaEm(R.core, R.mat, R.ce, ctx, Tnuc);
      try { term = this.termico(R, ctx, geo, blocos, Pb, lgT, Pcore, term && term.rede, term && term.T); } catch (e) { term = null; }
      if (!term || !term.ok) break;
      let dmax = Math.abs(term.Tnuc - Tnuc);
      term.Tb.forEach((t, i) => (dmax = Math.max(dmax, Math.abs(t - Tb[i]))));
      // muito acima do limite (disparo térmico): para, e o ΔT reprova o projeto
      const quente = term.Tmax > ctx.op.Tamb + 3 * ctx.tgt.dT;
      const a = it < 6 ? 1 : 0.5; // amortece se oscilar
      Tb = Tb.map((t, i) => t + a * (term.Tb[i] - t)); Tnuc += a * (term.Tnuc - Tnuc);
      if (dmax < 0.2 || quente) break;
    }
    out.Pw = Pw; out.folha = temFolha; out.Pcu = Pw.reduce((a, b) => a + b, 0);
    out.Pcore = Pcore; out.Pb = Pb; out.term = term; out.iterTerm = it + 1;
    out.Tb = Tb; out.Tnuc = Tnuc;
    return (R.m2d = out);
  }

  // troca no resultado R as grandezas do modelo 1D pelas do 2D (Pcu por enrolamento, Ptot, ΔT,
  //  dispersão, entreferro) e refaz restrições, alertas e nota de fabricação. Os valores 1D ficam
  //  em R.v1d. Devolve false se o 2D não se aplica (sem enrolamentos) ou falha
  aplicar(R, ctx, pre) {
    if (R.v1d || !R.pcs) return !!R.v1d;
    let m;
    try { m = this.calcular(R, ctx, pre); } catch (e) { return false; }
    if (!m) return false;
    // a montagem (com o campo) fica em this.pre para o próximo material da mesma combinação, não no projeto
    this.pre = m.pre; delete m.pre;
    const M = MODELOS, I = (w) => R.ws.sp[w].Irms;
    R.v1d = { Pw: R.Pw, Pcu: R.Pcu, Pcore: R.Pcore, Ptot: R.Ptot, dT: R.dT, T: R.T, Llk: R.Llk, LlkPct: R.LlkPct, lg: R.ce.gap.lg, manuf: R.manuf, Fr: R.Fr };
    R.Pw = m.Pw.slice(); R.Pcu = m.Pcu; R.Pcore = m.Pcore; R.Ptot = R.Pcu + R.Pcore;
    R.dT = m.term && m.term.ok ? m.term.dT : M.termico.elevacao(R.core, R.Ptot);
    if (R.ws.hasSec && isFinite(m.Llk)) { R.Llk = m.Llk; R.LlkPct = ctx.op.L > 0 ? (R.Llk / ctx.op.L) * 100 : NaN; }
    R.lg = m.lg > 0 ? m.lg : R.ce.gap.lg;
    // Fr contra a Rcc na temperatura do 1D (R.Rdc): com o enrolamento mais quente no 2D, entra no Fr
    R.Fr = R.Pw.map((p, w) => (I(w) > 0 && R.Rdc[w] > 0 ? p / (R.Rdc[w] * I(w) * I(w)) : 1));
    R.ok = true; R.reasons = []; R.flags = [];
    M.avaliador.restricoes(R, ctx);
    M.avaliador.alertas(R, M.termico.ctxEm(ctx, R.T));
    R.manufWhy = [];
    R.manuf = M.fabricacao.calcular(R.d, R.pcs, R.toks, R.lg, R.fill, ctx.wind.length, R.manufWhy);
    return true;
  }

  // reavalia com o 2D os K primeiros da lista já ordenada (assíncrono, cede a vez à tela) e continua,
  //  em lotes de K, enquanto algum projeto só com o 1D tiver nota maior que o melhor já reavaliado:
  //  o 1D costuma dar menos perda que o 2D (não conta o espraiamento do entreferro), então parar nos K
  //  primeiros deixava logo abaixo do escolhido projetos com perda 1D menor que a 2D dele. Teto de
  //  maxR projetos (padrão 200·K, só proteção: no pior caso, só perdas, foram ~6000 em poucos segundos). onProg(i, total previsto) a cada projeto; cancelar() → true volta os
  //  reavaliados ao 1D e para. Os que deixam de atender os limites saem; os reavaliados ficam no topo,
  //  na ordem da nota. Devolve { n, fora, cancelado, teto (parou pelo teto) }
  async refinar(lista, ctx, K, onProg, cancelar, maxR) {
    K = Math.min(Math.max(0, Math.floor(+K) || 0), lista.length);
    if (!K) return { n: 0, fora: 0, cancelado: false, teto: false };
    const C = MODELOS.classificador, teto = Math.max(K, +maxR || 200 * K), feitos = [];
    let fora = 0, lote = lista.slice(0, K), prev = K, parouTeto = false;
    while (lote.length) {
      for (const r of lote) {
        if (cancelar && cancelar()) {
          feitos.forEach((x) => (x.v1d ? this.desfazer(x, ctx) : null));
          return { n: 0, fora: 0, cancelado: true, teto: false };
        }
        this.aplicar(r, ctx);
        r.tent2d = true;   // já tentado (o 2D pode falhar: fica com o 1D e não é tentado de novo)
        feitos.push(r);
        if (onProg) onProg(feitos.length, prev);
        await cederVez(false);
      }
      // os que deixaram de atender os limites saem da lista
      const sai = new Set(lote.filter((r) => !r.ok));
      fora += sai.size;
      if (sai.size) for (let k = lista.length - 1; k >= 0; k--) if (sai.has(lista[k])) lista.splice(k, 1);
      if (!lista.length) break;
      C.pontuar(lista, ctx.weights); C.ordenar(lista);
      // melhor reavaliado × candidatos só com o 1D de nota maior
      const melhor = lista.find((r) => r.v1d), lim = melhor ? melhor.score : -Infinity;
      const cand = lista.filter((r) => !r.tent2d && r.score > lim);
      if (!cand.length) break;
      if (feitos.length >= teto) { parouTeto = true; break; }
      lote = cand.slice(0, Math.min(K, teto - feitos.length));
      prev = feitos.length + Math.min(cand.length, teto - feitos.length);
    }
    return { n: feitos.filter((r) => r.v1d && r.ok).length, fora, cancelado: false, teto: parouTeto };
  }

  // volta R aos valores 1D (cancelamento no meio do refino)
  desfazer(R, ctx) {
    const v = R.v1d;
    if (!v) return;
    Object.assign(R, { Pw: v.Pw, Pcu: v.Pcu, Pcore: v.Pcore, Ptot: v.Ptot, dT: v.dT, Llk: v.Llk, LlkPct: v.LlkPct, manuf: v.manuf, Fr: v.Fr });
    delete R.lg; delete R.v1d; delete R.tent2d;
    R.ok = true; R.reasons = []; R.flags = [];
    MODELOS.avaliador.restricoes(R, ctx); MODELOS.avaliador.alertas(R, MODELOS.termico.ctxEm(ctx, R.T));
    R.manufWhy = [];
    R.manuf = MODELOS.fabricacao.calcular(R.d, R.pcs, R.toks, R.ce.gap.lg, R.fill, ctx.wind.length, R.manufWhy);
  }
}
