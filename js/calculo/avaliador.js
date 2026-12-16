// ===================================================================
//  Avaliação completa de um projeto: junta todos os modelos, verifica as
//  restrições (motivos de inviabilidade) e gera os alertas
//  d = { ci, mi, N:[], arr:[{w,k}], wires:[fio por enrolamento] }
// ===================================================================
class AvaliadorProjeto {
  // projeto d → resultado R com perdas, dispersão, núcleo, ocupação, alertas e motivos de inviabilidade,
  //  no equilíbrio eletrotérmico: avalia com cobre e núcleo a T, faz T = Tamb + ΔT e repete até T mudar
  //  menos de 0,5 °C. Parte da estimativa da busca (d.T) ou da temperatura de referência. R.T = a
  //  temperatura em que as perdas foram calculadas
  avaliar(d, ctx) {
    const TM = MODELOS.termico, Ta = ctx.op.Tamb, Tlim = Ta + 3 * ctx.tgt.dT;
    let T = isFinite(d.T) ? d.T : ctx.op.T, R = null;
    for (let it = 0; it < 12; it++) {
      R = this.avaliarEm(d, TM.ctxEm(ctx, T));
      if (!R.pcs || !isFinite(R.dT)) break;
      const Tn = Ta + R.dT;
      if (Math.abs(Tn - T) < 0.5) break;
      // disparo térmico ou muito acima do limite: ΔT da última avaliação já reprova o projeto
      if (Tn > Tlim) break;
      T = it < 4 ? Tn : (T + Tn) / 2; // amortece se oscilar
    }
    R.T = T;
    return R;
  }

  // avaliação com cobre e núcleo a uma temperatura só (a de ctx.op.T e ctx.rho)
  avaliarEm(d, ctx) {
    const M = MODELOS;
    const core = ctx.cores[d.ci], mat = ctx.mats[d.mi], C = ctx.cons, W = ctx.wind.length;
    const beff = core.b * 1e-3 - 2 * C.margin;
    const ws = M.formaOnda.correntesPara(ctx, d.N);
    const toks = M.arranjos.dividirEspiras(d.arr, d.N);
    const R = { d, core, mat, ok: true, reasons: [], flags: [], ws };
    R.ramos = M.arranjos.ramos(d.arr, W);
    if (!toks) { R.ok = false; R.reasons.push(_t("arranjo inválido")); return R; }
    if (beff <= 0) { R.ok = false; R.reasons.push(_t("margem maior que o carretel")); return R; }
    // ramos em paralelo (P‖2): cada porção do enrolamento leva 1/p da corrente
    const wr = M.formaOnda.correntesRamo(ws, M.arranjos.ramos(d.arr, W));
    let Fb = 0;
    const pcs = [];
    for (let i = 0; i < toks.length; i++) {
      const w = toks[i].w;
      const pc = M.bobinagem.porcao(d.wires[w], toks[i].T, beff, Fb, wr.s[w], wr.sp[w], C, ctx, true);
      if (!pc) { R.ok = false; R.reasons.push(_t("{0}: fio mais largo que o carretel", [ctx.wind[w].name])); return R; }
      pcs.push(pc); Fb = pc.FbEnd;
    }
    // condução alternada (flyback, indutor acoplado): perdas com o campo de todos os enrolamentos
    if (ctx.atrasos) {
      const O = M.bobinagem.espirasFora(toks, W);
      pcs.forEach((pc, i) => { pc.cLoss = M.bobinagem.perdaAlternada(pc.wire, pc.layers, pc.Acu, beff, O[i], toks[i].w, ws, ctx, null, wr.fr[toks[i].w]); });
    }
    const st = M.bobinagem.empilhar(core, toks, pcs, C, W);
    const ce = M.nucleo.avaliar(core, mat, d.N[0], ctx);
    R.toks = toks; R.pcs = pcs; R.st = st; R.ce = ce;
    R.Pw = st.Pw; R.Pcu = st.Pw.reduce((a, b) => a + b, 0);
    R.Pcore = ce.Pcore; R.Ptot = R.Pcu + R.Pcore;
    R.Rth = M.termico.rth(core); R.dT = M.termico.elevacao(core, R.Ptot);
    R.Llk = ws.hasSec ? M.dispersao.indutancia(core, st.LI) : NaN;
    R.LlkPct = ctx.op.L > 0 ? (R.Llk / ctx.op.L) * 100 : NaN;
    R.build = st.build; R.fill = st.build / (core.h * 1e-3);
    R.Ve = core.Ve;
    R.fp = M.footprint.dimensoes(core, ctx.cores); R.Afp = R.fp.area;
    R.Vol = M.volume.volume(core, R);
    R.J = d.wires.map((w, i) => {
      const pc = pcs.find((p, k) => toks[k].w === i);
      return ws.sp[i].Irms / R.ramos[i] / (pc ? pc.Acu : w.Acu) / 1e6;
    });
    // resistências equivalentes por enrolamento: partes em série somam; ramos em paralelo, 1/Σ(1/R)
    R.Rdc = new Array(W).fill(0); R.Fr = new Array(W).fill(1);
    R.RdcRamo = pcs.map((pc, i) => ((ctx.rho * pc.layers.reduce((a, b) => a + b, 0)) / pc.Acu) * st.pos[i].M);
    const G = new Array(W).fill(0);
    R.RdcRamo.forEach((r, i) => { const w = toks[i].w; if (R.ramos[w] > 1) G[w] += 1 / r; else R.Rdc[w] += r; });
    for (let i = 0; i < W; i++) if (R.ramos[i] > 1 && G[i] > 0) R.Rdc[i] = 1 / G[i];
    for (let i = 0; i < W; i++) { const I = ws.sp[i].Irms; R.Fr[i] = I > 0 && R.Rdc[i] > 0 ? R.Pw[i] / (R.Rdc[i] * I * I) : 1; }
    this.restricoes(R, ctx);
    this.alertas(R, ctx);
    R.manufWhy = [];
    R.manuf = M.fabricacao.calcular(d, pcs, toks, ce.gap.lg, R.fill, W, R.manufWhy);
    return R;
  }

  // entreferro do projeto (m): o do modelo 2D se R foi reavaliado com ele (R.lg), senão o empírico
  entreferro(R) { return R.lg !== undefined ? R.lg : R.ce.gap.lg; }

  // motivos de inviabilidade (R.ok = false)
  restricoes(R, ctx) {
    const T = ctx.tgt, ce = R.ce, core = R.core;
    if (ce.Bpk > T.Bmax * 1.0005) { R.ok = false; R.reasons.push(`Bpk ${ce.Bpk.toFixed(3)} T > ${T.Bmax} T`); }
    if (!ce.gap.ok) { R.ok = false; R.reasons.push(_t("L exige AL acima do núcleo sem entreferro")); }
    else if (this.entreferro(R) > T.gapMax * 1e-3) { R.ok = false; R.reasons.push(_t("entreferro {0} mm > {1} mm", [(this.entreferro(R) * 1e3).toFixed(2), T.gapMax])); }
    if (R.fill > 1.0001) { R.ok = false; R.reasons.push(_t("não cabe: altura {0} de {1} mm", [(R.st.build * 1e3).toFixed(2), core.h])); }
    R.J.forEach((j, i) => { if (j > T.J * 1.0005) { R.ok = false; R.reasons.push(`${ctx.wind[i].name}: J = ${j.toFixed(1)} A/mm²`); } });
    if (R.dT > T.dT) { R.ok = false; R.reasons.push(`ΔT ≈ ${R.dT.toFixed(0)} °C > ${T.dT} °C`); }
    if (T.LlkReq && R.ws.hasSec && R.LlkPct > T.Llk) { R.ok = false; R.reasons.push(_t("dispersão {0}% > {1}%", [R.LlkPct.toFixed(2), T.Llk])); }
  }

  // alertas (não tornam o projeto inviável)
  alertas(R, ctx) {
    const T = ctx.tgt, C = ctx.cons, ce = R.ce, ws = R.ws, d = R.d;
    if (ws.hasSec && R.LlkPct > T.Llk) R.flags.push(_t("dispersão {0}% acima do alvo ({1}%)", [R.LlkPct.toFixed(2), T.Llk]));
    if (ce.gap.ok && this.entreferro(R) > 1.5e-3) R.flags.push(_t("entreferro > 1,5 mm: espraiamento aquece as camadas próximas — afaste a 1ª camada ou distribua o entreferro"));
    R.pcs.forEach((pc, i) => {
      const w = ctx.wind[R.toks[i].w];
      if (pc.layers.length > 1 && C.fill === "full" && pc.layers[pc.layers.length - 1] < 0.6 * pc.tpl) R.flags.push(_t("{0}: última camada parcial ({1}/{2}) — espaçar as espiras", [w.name, pc.layers[pc.layers.length - 1], pc.tpl]));
      if (pc.wire.kind !== "foil" && pc.wire.dcu > 2.2 * ctx.delta1) R.flags.push(_t("{0}: fio Ø{1} mm > 2,2·δ ({2} mm)", [w.name, (pc.wire.dcu * 1e3).toFixed(2), (ctx.delta1 * 1e3).toFixed(3)]));
    });
    // ramos em paralelo: o cálculo supõe a corrente dividida por igual entre eles
    for (let w = 0; w < R.ramos.length; w++) {
      if (R.ramos[w] < 2) continue;
      const idx = R.toks.map((t, i) => (t.w === w ? i : -1)).filter((i) => i >= 0);
      if (idx.some((i, j) => j > 0 && i === idx[j - 1] + 1)) R.flags.push(_t("{0}: ramos em paralelo vizinhos, sem outro enrolamento entre eles — em alta frequência a corrente não se divide por igual", [ctx.wind[w].name]));
      // dividida pela Rcc (espira média diferente em cada ramo), o ramo interno leva mais que 1/p:
      //  só alerta se isso passa do J máx. (as perdas não pioram: a divisão pela Rcc é a de menor perda)
      const g = idx.map((i) => 1 / R.RdcRamo[i]), gs = g.reduce((a, b) => a + b, 0);
      const Jr = idx.map((i, j) => (ws.sp[w].Irms * g[j]) / gs / R.pcs[i].Acu / 1e6), jm = Jr.indexOf(Math.max(...Jr));
      if (Jr[jm] > T.J * 1.0005) R.flags.push(_t("{0}: dividida pela Rcc, o ramo {1} leva {2}% da corrente (J ≈ {3} A/mm² > {4}); o cálculo supõe divisão igual", [ctx.wind[w].name, jm + 1, ((g[jm] / gs) * 100).toFixed(0), Jr[jm].toFixed(1), T.J]));
    }
    if (R.fp.estimado) R.flags.push(_t("área na placa estimada pelo Ve ({0} sem placa X/Y na tabela de núcleos)", [R.core.n]));
    if (R.fill > 0.95 && R.fill <= 1) R.flags.push(_t("ocupação {0}% da altura — pouca folga para abaulamento e fita", [(R.fill * 100).toFixed(0)]));
    // projeto dado (avaliar, Abrir com magnético, edição à mão) com esmaltado fora da lista: só alerta
    const lista = ctx.opt && Array.isArray(ctx.opt.awgs) && ctx.opt.awgs.length ? ctx.opt.awgs : null;
    if (lista) d.wires.forEach((w, i) => { if (w.kind === "round" && !lista.includes(w.awg)) R.flags.push(_t("{0}: fio {1} fora da lista de AWGs disponíveis", [ctx.wind[i].name, w.label])); });
    if (ws.hasSec && !d.wires.some((w) => w.kind === "tiw") && C.margin <= 0) R.flags.push(_t("sem fio triplo isolado nem margem: confirme a isolação P–S exigida"));
    const dev = d.N.map((n, i) => (i === 0 ? 0 : (d.N[0] / n) / (ctx.wind[0].N / ctx.wind[i].N) - 1));
    R.ratioDev = dev;
    dev.forEach((e, i) => { if (Math.abs(e) > 0.005) R.flags.push(_t("{0}: relação N1/N desvia {1}% da original", [ctx.wind[i].name, (e * 100).toFixed(1)])); });
  }
}
