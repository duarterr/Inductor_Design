// ===================================================================
//  Otimizador: para cada núcleo × N1 × arranjo, escolhe material e fios,
//  descarta o que viola os limites e guarda a fronteira de Pareto (Ptot × Llk × fios)
// ===================================================================
// devolve a vez ao navegador (tela, botão Cancelar) no máximo a cada ~50 ms. Usa MessageChannel em
// vez de setTimeout: timers são limitados a ≥ 4 ms em foco e a ≥ 1 s com a aba em segundo plano
// (o cálculo parecia parar), mensagens não
let _ultimaVez = 0;
function cederVez(forcar) {
  const t = performance.now();
  if (!forcar && t - _ultimaVez < 50) return null;
  _ultimaVez = t;
  // fecha o canal depois (no Node, uma porta aberta segura o processo)
  return new Promise((res) => { const ch = new MessageChannel(); ch.port1.onmessage = () => { ch.port1.close(); res(); }; ch.port2.postMessage(0); });
}
class Otimizador {
  // varredura completa; onProgress(fração, núcleo, nº de candidatos) é chamado ao fim de cada núcleo
  //  (e pode devolver uma Promise para a tela atualizar). Devolve a lista de candidatos, a contagem dos
  //  descartes por motivo (why), o nº de grupos testados e os mais próximos (near) quando falham só ΔT/dispersão.
  async otimizar(ctx, onProgress, shouldCancel = () => false) {
    const C = ctx.cons;
    const reg = { why: {}, near: [], bump(k) { this.why[k] = (this.why[k] || 0) + 1; } };
    const out = [];
    let groups = 0;
    for (let ci0 = 0; ci0 < ctx.selCores.length; ci0++) {
      await cederVez(true);
      if (shouldCancel()) return { list: [], why: reg.why, groups, near: [], cancelled: true };
      const ci = ctx.selCores[ci0], core = ctx.cores[ci];
      const beff = core.b * 1e-3 - 2 * C.margin, hav = core.h * 1e-3;
      if (beff <= 0) { reg.bump("margem"); continue; }
      const Nlist = this.faixaN1(ctx, core, beff, hav, reg);
      if (!Nlist) continue;
      // fios candidatos de cada enrolamento, criados uma vez por núcleo (J é conferido para cada N em
      // candidatosFio), e o cache de porções, que vale para todos os N e arranjos deste núcleo
      const opts0 = ctx.wind.map((wd) => MODELOS.fio.candidatos(wd, 0, ctx));
      this._pcCache = new Map();
      for (const N1 of Nlist) {
        if (shouldCancel()) return { list: [], why: reg.why, groups, near: [], cancelled: true };
        const N = this.espirasPara(ctx, N1);
        if (!N) { reg.bump("relação de espiras"); continue; }
        const ws = MODELOS.formaOnda.correntesPara(ctx, N);
        const okMats = this.materiaisViaveis(ctx, core, N1, reg);
        if (!okMats) continue;
        // série cortada (P/2*) e contínua (P/2) têm o mesmo resultado elétrico: calcula uma vez e copia
        const feitos = new Map();
        for (const A of ctx.arrs) {
          if (shouldCancel()) return { list: [], why: reg.why, groups, near: [], cancelled: true };
          groups++;
          const chave = MODELOS.arranjos.chaveEletrica(A.arr), ja = feitos.get(chave);
          if (ja) {
            // em 2D, o resultado avaliado (R) é refeito com o outro arranjo (nota de fabricação, pinos),
            //  reaproveitando a montagem e o campo
            ja.forEach((r) => {
              if (!r.R) { out.push({ ...r, arr: A.arr }); return; }
              const R = this.avaliar2D(ctx, { ci: r.ci, mi: r.mi, N: r.N, arr: A.arr, wires: r.wires, T: r.T }, r.pre);
              if (R && R.ok) out.push({ ...r, arr: A.arr, R, pre: undefined });
            });
            continue;
          }
          const res = this.avaliarArranjo(ctx, ci, core, N, ws, A, opts0, okMats, beff, hav, reg);
          feitos.set(chave, res);
          res.forEach((r) => out.push(r));
          const v = cederVez(); if (v) await v;
        }
        // as montagens do 2D (com o campo) só servem dentro do grupo de espiras
        feitos.forEach((rs) => rs.forEach((r) => delete r.pre));
      }
      if (onProgress) await onProgress((ci0 + 1) / ctx.selCores.length, core.n, out.length);
    }
    this._pcCache = null;
    reg.near.sort((a, b) => a.vio - b.vio || a.Ptot - b.Ptot);
    return { list: out, why: reg.why, groups, near: reg.near.slice(0, 300) };
  }

  // valores de N1 a testar no núcleo: de N mín. (Bmax) até encher a janela, respeitando as relações
  faixaN1(ctx, core, beff, hav, reg) {
    const W = ctx.wind.length, C = ctx.cons, T = ctx.tgt, N0 = ctx.wind.map((w) => w.N);
    // testa todos os N1 de N mín. a N máx.:
    //  mínimo: Bpk ≤ Bmax
    //  máximo: o menor entre o limite do entreferro (lg ≤ entreferro máx. no material que mais permite)
    //          e a janela cheia com o fio de menor seção que atende J em cada enrolamento
    const Nmin = MODELOS.nucleo.espirasMinimas(core, ctx, T.Bmax);
    const NmaxG = MODELOS.nucleo.semEntreferro(ctx) ? Infinity : Math.max(...ctx.selMats.map((mi) => MODELOS.entreferro.espirasMaximas(core, ctx.mats[mi], ctx.op.L, T.gapMax * 1e-3)));
    let foot = 0;
    for (let i = 0; i < W; i++) {
      const ops = MODELOS.fio.candidatos(ctx.wind[i], ctx.spec[i].Irms, ctx);
      let fp = Infinity;
      ops.forEach((w) => { const f = w.kind === "foil" ? (w.rad * beff) : (w.wax * w.rad) / C.kpack; if (f < fp) fp = f; });
      foot += (N0[i] / N0[0]) * fp;
    }
    const NmaxJ = isFinite(foot) && foot > 0 ? Math.floor((beff * hav) / (foot * Math.max(1, C.bulge))) : Nmin;
    if (NmaxG < Nmin) { reg.bump("entreferro"); return null; }
    const Nmax = Math.max(Nmin, Math.min(NmaxG, NmaxJ));
    const all = [];
    for (let n = Nmin; n <= Nmax; n++) if (this.espirasPara(ctx, n)) all.push(n);
    if (!all.length) { reg.bump(NmaxJ < Nmin ? "janela pequena" : "relação de espiras"); return null; }
    return all;
  }

  // espiras de todos os enrolamentos para N1 (null se alguma relação sai da tolerância)
  espirasPara(ctx, N1) {
    const W = ctx.wind.length, O = ctx.opt, N0 = ctx.wind.map((w) => w.N);
    const N = [N1];
    for (let i = 1; i < W; i++) {
      const n = Math.max(1, Math.round((N1 * N0[i]) / N0[0]));
      const dev = Math.abs((N1 / n) / (N0[0] / N0[i]) - 1);
      const tol = ctx.wind[i].role === "A" ? O.tolA : O.tolS;
      if (dev > tol / 100 + 1e-9) return null;
      N.push(n);
    }
    return N;
  }

  // materiais selecionados que atendem Bpk, AL e entreferro com N1 espiras
  materiaisViaveis(ctx, core, N1, reg) {
    const T = ctx.tgt;
    const ces = ctx.selMats.map((mi) => {
      const ce = MODELOS.nucleo.avaliar(core, ctx.mats[mi], N1, ctx);
      let bad = null;
      if (ce.Bpk > T.Bmax * 1.0005) bad = "Bpk";
      else if (!ce.gap.ok) bad = "AL insuficiente";
      else if (ce.gap.lg > T.gapMax * 1e-3) bad = "entreferro";
      return { mi, ce, bad };
    });
    const ok = ces.filter((c) => !c.bad);
    if (!ok.length) { ces.forEach((c) => reg.bump(c.bad)); return null; }
    return ok;
  }

  // por enrolamento: avalia os fios candidatos e poda (Pareto perda × altura)
  //  devolve cand[w] = [{ wire, pcs:{índice da porção: porção}, loss, bld }] ou null
  //  wr = correntes por porção (ws com o espectro e a MMF por espira de um ramo: ver correntesRamo)
  candidatosFio(ctx, core, toks, Fst, ws, opts0, beff, hav, reg, wr) {
    const W = ctx.wind.length, O = ctx.opt, C = ctx.cons, T = ctx.tgt;
    const cand = [];
    const Ofora = ctx.atrasos ? MODELOS.bobinagem.espirasFora(toks, W) : null;
    for (let w = 0; w < W; w++) {
      const ti = [];
      toks.forEach((t, i) => { if (t.w === w) ti.push(i); });
      const L = [];
      const Jmax = T.J * 1.0005, hmax = hav / C.bulge, Areq = wr.sp[w].Irms / (T.J * 1e6);
      for (const wire of opts0[w]) {
        // J não depende da porção (exceto na folha): mesmo critério de fio.candidatos, antes de calcular
        if (wire.kind !== "foil" && wire.Acu < Areq * 0.9995) continue;
        let loss = 0, bld = 0, ok = true;
        const pcs = {};
        for (const i of ti) {
          const pc = this.porcaoRapida(wire, toks[i].T, beff, Fst[i], wr.s[w], wr.sp[w], C, ctx, w);
          if (!pc) { ok = false; break; }
          if (Ofora) pc.cLoss = this.perdaAlternadaRapida(wire, toks[i].T, pc, beff, Ofora[i], w, ws, ctx, wr.fr[w]);
          if (wr.sp[w].Irms / pc.Acu / 1e6 > Jmax) { ok = false; break; }
          pcs[i] = pc; loss += pc.cLoss * core.MLT * 1e-3; bld += pc.build;
          if (bld >= hmax) { ok = false; break; } // já não cabe na altura
        }
        if (ok && bld * C.bulge < hav) L.push({ wire, pcs, loss, bld });
      }
      if (!L.length) { reg.bump("fio não cabe / J"); return null; }
      // enrolamento de sinal: o fio mais fino, de preferência simples
      if (ctx.wind[w].role === "A") {
        const L1 = L.filter((o) => o.wire.npar === 1 && o.wire.kind !== "foil");
        const LL = (L1.length ? L1 : L).sort((a, b) => a.bld - b.bld || a.loss - b.loss);
        cand.push(LL.slice(0, 1));
        continue;
      }
      // fronteira perda × altura × penalidade do fio: sem a penalidade, 10×AWG14 eliminava 1×AWG14
      // por uma perda CA desprezível, antes que a nota de fabricação pudesse pesar
      L.forEach((o) => (o.pen = MODELOS.fabricacao.penalidadeFio(o.wire)));
      // o de menor altura fica sempre: em janela apertada é o único que cabe, e a amostragem por perda
      // o descartava (fronteira com o fio mais grosso de cada nível e os paralelos de menor perda)
      const P = this.naoDominados(L, [(o) => o.loss, (o) => o.bld, (o) => o.pen]);
      const baixo = P.reduce((m, o) => (o.bld < m.bld || (o.bld === m.bld && o.loss < m.loss) ? o : m));
      cand.push(this.amostrarFronteira(P, O.K, (o) => o.loss, (o) => o.pen, [baixo]));
    }
    return cand;
  }

  // porção com cache por (fio, espiras) em todo o núcleo. No modo "porcao", calcula uma vez com o
  // espectro base do enrolamento (ctx.spec[w]) e s = 1, e reescala:
  //  - para outro N o espectro é o base × k (mesma forma), então as perdas escalam com k²;
  //  - perdas, altura e camadas não dependem de Fb (MMF na entrada da porção); só ∫F² depende.
  //    Em cada camada F1 = Fb + s·a e F2 = Fb + s·b (a, b = espiras acumuladas), então
  //    ∫F² = s²·∫F²(Fb=0, s=1) + qa·Fb² + s·qb·Fb, com qa = Σ rad (+ til entre camadas) e
  //    qb = Σ rad·(a+b) (+ 2·til·b).
  // No modo "bal" a perda depende de Fb: calcula direto.
  porcaoRapida(wire, T, beff, Fb, s, sp, C, ctx, w) {
    const Bb = MODELOS.bobinagem;
    if ((C.mode === "bal" && !ctx.atrasos) || !this._pcCache) return Bb.porcao(wire, T, beff, Fb, s, sp, C, ctx, false);
    const base = ctx.spec[w], k = base.Irms > 0 ? sp.Irms / base.Irms : 1, spB = base.Irms > 0 ? base : sp;
    let c = this._pcCache.get(wire);
    if (!c) { c = { porT: new Map(), memo: { G: new Map(), cam: new Map() } }; this._pcCache.set(wire, c); }
    let e = c.porT.get(T);
    if (e === undefined) {
      const p0 = Bb.porcao(wire, T, beff, 0, 1, spB, C, ctx, false, c.memo);
      e = null;
      if (p0) {
        let qa = 0, qb = 0, cum = 0;
        const L = p0.layers.length;
        for (let li = 0; li < L; li++) {
          const a = cum, b = cum + p0.layers[li];
          qa += wire.rad; qb += wire.rad * (a + b);
          if (li < L - 1 && C.til > 0) { qa += C.til; qb += 2 * C.til * b; }
          cum += p0.layers[li];
        }
        e = { p0, qa, qb };
      }
      c.porT.set(T, e);
    }
    if (!e) return null;
    const p0 = e.p0, k2 = k * k;
    // só o que a busca usa (candidatosFio e bobinagem.empilhar); o projeto final é recalculado completo
    return { cLoss: p0.cLoss * k2, build: p0.build, Acu: p0.Acu, layers: p0.layers, I2: p0.I2 * s * s + e.qa * Fb * Fb + e.qb * s * Fb, FbEnd: Fb + T * s };
  }

  // perda alternada de uma porção: os coeficientes da forma quadrática (perdasCobre.coefCampo)
  //  dependem só de (fio, espiras) e ficam no cache do núcleo; o resto é uma conta curta por caso
  perdaAlternadaRapida(wire, T, pc, beff, Oi, w, ws, ctx, fr = 1) {
    let c = this._pcCache && this._pcCache.get(wire), cf = null;
    if (c) {
      if (!c.coef) c.coef = new Map();
      cf = c.coef.get(T);
      if (!c.gAll) c.gAll = new Map();
      if (!cf) { cf = MODELOS.perdasCobre.coefCampo(wire, pc.layers, pc.Acu, beff, ws.sp[w].re.length - 1, ctx.rho, ctx.delta1, c.gAll); c.coef.set(T, cf); }
    }
    return MODELOS.bobinagem.perdaAlternada(wire, pc.layers, pc.Acu, beff, Oi, w, ws, ctx, cf, fr);
  }

  // itens que nenhum outro domina (menor ou igual em todos os critérios e menor em algum)
  naoDominados(L, fns) {
    const v = L.map((o) => fns.map((f) => f(o)));
    const ord = L.map((_, i) => i).sort((a, b) => { for (let j = 0; j < fns.length; j++) { const d = v[a][j] - v[b][j]; if (d) return d; } return 0; });
    const F = [];
    for (const i of ord) {
      const dom = F.some((f) => { let lt = false; for (let j = 0; j < fns.length; j++) { if (v[f][j] > v[i][j]) return false; if (v[f][j] < v[i][j]) lt = true; } return lt; });
      if (!dom) F.push(i);
    }
    return F.map((i) => L[i]);
  }
  // até K itens da fronteira: primeiro os fixos, depois o melhor (key) de cada nível de penalidade
  // (assim o fio simples nunca sai), depois o restante espaçado igualmente na ordem de key
  amostrarFronteira(P, K, key, nivel, fixos = []) {
    P = P.slice().sort((a, b) => key(a) - key(b));
    if (P.length <= K) return P;
    const sel = fixos.slice(), vistos = new Set();
    for (const o of P.slice().sort((a, b) => nivel(a) - nivel(b) || key(a) - key(b))) {
      if (sel.length >= K) break;
      if (!vistos.has(nivel(o))) { vistos.add(nivel(o)); sel.push(o); }
    }
    const resto = P.filter((o) => !sel.includes(o)), n = K - sel.length;
    for (let j = 0; j < n && resto.length; j++) sel.push(resto[n === 1 ? 0 : Math.round((j * (resto.length - 1)) / (n - 1))]);
    return [...new Set(sel)].sort((a, b) => key(a) - key(b));
  }

  // um grupo núcleo × N × arranjo: combina os fios candidatos e os materiais viáveis
  //  devolve até 6 projetos da fronteira Ptot × Llk × penalidade dos fios
  avaliarArranjo(ctx, ci, core, N, ws, A, opts0, okMats, beff, hav, reg) {
    const W = ctx.wind.length, C = ctx.cons, T = ctx.tgt, em2d = ctx.opt.modelo === "2d";
    const toks = MODELOS.arranjos.dividirEspiras(A.arr, N);
    if (!toks) { reg.bump("arranjo"); return []; }
    // Fb na entrada de cada porção (independe do fio)
    const wr = MODELOS.formaOnda.correntesRamo(ws, MODELOS.arranjos.ramos(A.arr, W));
    const Fst = [];
    let Fb = 0;
    toks.forEach((t) => { Fst.push(Fb); Fb += t.T * wr.s[t.w]; });
    const cand = this.candidatosFio(ctx, core, toks, Fst, ws, opts0, beff, hav, reg, wr);
    if (!cand) return [];
    // combinações
    const local = [];
    const idx = new Array(W).fill(0);
    const pcsArr = new Array(toks.length);
    const rec = (w) => {
      if (w === W) {
        for (let i = 0; i < toks.length; i++) pcsArr[i] = cand[toks[i].w][idx[toks[i].w]].pcs[i];
        const st = MODELOS.bobinagem.empilhar(core, toks, pcsArr, C, W);
        if (st.build > hav * 1.0001) { reg.bump("altura da janela"); return; }
        const Pcu = st.Pw.reduce((a, b) => a + b, 0);
        const Llk1 = ws.hasSec ? MODELOS.dispersao.indutancia(core, st.LI) : 0;
        let pre = null; // montagem 2D da combinação de fios, reaproveitada entre os materiais
        for (const cm of okMats) {
          // equilíbrio eletrotérmico: cobre e núcleo na temperatura a que as próprias perdas os levam
          const et = this.equilibrio(ctx, core, cm, Pcu);
          let Ptot = et.Ptot, dT = et.dT, Llk = Llk1, R = null;
          if (em2d) {
            // modelo "2d": a combinação é avaliada com o modelo em camadas e a rede térmica. O 1D só
            //  corta o que está muito longe do limite de ΔT (mais que o dobro), para não gastar o 2D
            if (!(et.dT <= 2 * T.dT)) { reg.bump("ΔT"); continue; }
            R = this.avaliar2D(ctx, { ci, mi: cm.mi, N: N.slice(), arr: A.arr, wires: idx.map((j, k) => cand[k][j].wire), T: et.T }, pre);
            if (!R) { reg.bump("modelo 2D"); continue; }
            pre = MODELOS.modelo2d.pre;
            if (MODELOS.avaliador.entreferro(R) > T.gapMax * 1e-3) { reg.bump("entreferro"); continue; }
            Ptot = R.Ptot; dT = R.dT; Llk = ws.hasSec ? R.Llk : 0;
          }
          const LlkPct = ctx.op.L > 0 ? (Llk / ctx.op.L) * 100 : NaN; // sem L (transformador sem entreferro): sem alvo em %
          const vio = (dT > T.dT ? dT / T.dT : 1) * (T.LlkReq && ws.hasSec && LlkPct > T.Llk ? LlkPct / T.Llk : 1);
          if (vio > 1) {
            reg.bump(dT > T.dT ? "ΔT" : "dispersão");
            if (reg.near.length < 4000) reg.near.push({ ci, mi: cm.mi, N: N.slice(), arr: A.arr, wires: idx.map((j, k) => cand[k][j].wire), Ptot: isFinite(Ptot) ? Ptot : Pcu + cm.ce.Pcore, Llk, vio: isFinite(vio) ? vio : 1e9, T: et.T, R: R || undefined });
            continue;
          }
          local.push({ mi: cm.mi, wsel: idx.slice(), Ptot, Llk, T: et.T, R, pre });
        }
        return;
      }
      for (let j = 0; j < cand[w].length; j++) { idx[w] = j; rec(w + 1); }
    };
    rec(0);
    // Pareto (Ptot × Llk × penalidade dos fios) dentro do grupo; com um enrolamento só, Llk = 0
    // e sobra Ptot × fios (antes ficava só o de menor perda, sempre o maço com mais paralelos)
    const F = MODELOS.fabricacao;
    local.forEach((r) => (r.pen = r.wsel.reduce((s, j, k) => s + F.penalidadeFio(cand[k][j].wire), 0)));
    const P = this.naoDominados(local, [(r) => r.Ptot, (r) => r.Llk, (r) => r.pen]);
    return this.amostrarFronteira(P, 6, (r) => r.Ptot, (r) => r.pen).map((r) =>
      ({ ci, mi: r.mi, N: N.slice(), arr: A.arr, wires: r.wsel.map((j, k) => cand[k][j].wire), Ptot: r.Ptot, Llk: r.Llk, pen: r.pen, T: r.T, R: r.R || undefined, pre: r.pre || undefined }));
  }

  // um projeto avaliado com o modelo 2D (modelo "2d" da busca): avaliação completa na temperatura
  //  estimada pelo 1D (d.T) e o modelo em camadas com a rede térmica, em equilíbrio eletrotérmico.
  //  pre = montagem de outro material da mesma combinação. Devolve R (com R.v1d) ou null
  avaliar2D(ctx, d, pre) {
    const R = MODELOS.avaliador.avaliarEm(d, MODELOS.termico.ctxEm(ctx, d.T));
    R.T = d.T;
    if (!R.pcs || !R.ce) return null;
    return MODELOS.modelo2d.aplicar(R, ctx, pre) ? R : null;
  }

  // equilíbrio eletrotérmico de um candidato pela Rth (termico.equilibrio): Pcu foi calculada à
  //  temperatura de referência ctx.op.T; a perda no núcleo a cada T fica guardada em cm (por 0,5 °C)
  equilibrio(ctx, core, cm, Pcu) {
    const mat = ctx.mats[cm.mi];
    if (!cm.pT) cm.pT = new Map();
    const PnucEm = (T) => {
      const k = Math.round(T * 2);
      let p = cm.pT.get(k);
      if (p === undefined) { p = MODELOS.nucleo.perdaEm(core, mat, cm.ce, ctx, k / 2); cm.pT.set(k, p); }
      return p;
    };
    // acima de 3× a elevação máxima o projeto já está fora: para a iteração (e o disparo térmico)
    return MODELOS.termico.equilibrio(core, Pcu, ctx.op.T, PnucEm, ctx.op.Tamb, ctx.op.Tamb + 3 * ctx.tgt.dT);
  }
}
