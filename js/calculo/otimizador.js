// ===================================================================
//  Otimizador: para cada núcleo × N1 × arranjo, escolhe material e fios,
//  descarta o que viola os limites e guarda a fronteira de Pareto (Ptot × Llk)
// ===================================================================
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
      await new Promise((resolve) => setTimeout(resolve, 0));
      if (shouldCancel()) return { list: [], why: reg.why, groups, near: [], cancelled: true };
      const ci = ctx.selCores[ci0], core = ctx.cores[ci];
      const beff = core.b * 1e-3 - 2 * C.margin, hav = core.h * 1e-3;
      if (beff <= 0) { reg.bump("margem"); continue; }
      const Nlist = this.faixaN1(ctx, core, beff, hav, reg);
      if (!Nlist) continue;
      for (const N1 of Nlist) {
        if (shouldCancel()) return { list: [], why: reg.why, groups, near: [], cancelled: true };
        const N = this.espirasPara(ctx, N1);
        if (!N) { reg.bump("relação de espiras"); continue; }
        const ws = MODELOS.formaOnda.correntesPara(ctx, N);
        const okMats = this.materiaisViaveis(ctx, core, N1, reg);
        if (!okMats) continue;
        const opts0 = ctx.wind.map((wd, i) => MODELOS.fio.candidatos(wd, ws.sp[i].Irms, ctx));
        for (const A of ctx.arrs) {
          if (shouldCancel()) return { list: [], why: reg.why, groups, near: [], cancelled: true };
          groups++;
          this.avaliarArranjo(ctx, ci, core, N, ws, A, opts0, okMats, beff, hav, reg).forEach((r) => out.push(r));
          await new Promise((resolve) => setTimeout(resolve, 0));
        }
      }
      if (onProgress) await onProgress((ci0 + 1) / ctx.selCores.length, core.n, out.length);
    }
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
    const NmaxG = Math.max(...ctx.selMats.map((mi) => MODELOS.entreferro.espirasMaximas(core, ctx.mats[mi], ctx.op.L, T.gapMax * 1e-3)));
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
  candidatosFio(ctx, core, toks, Fst, ws, opts0, beff, hav, reg) {
    const W = ctx.wind.length, O = ctx.opt, C = ctx.cons, T = ctx.tgt;
    const cand = [];
    for (let w = 0; w < W; w++) {
      const ti = [];
      toks.forEach((t, i) => { if (t.w === w) ti.push(i); });
      const L = [];
      for (const wire of opts0[w]) {
        let loss = 0, bld = 0, ok = true;
        const pcs = {};
        for (const i of ti) {
          const pc = MODELOS.bobinagem.porcao(wire, toks[i].T, beff, Fst[i], ws.s[w], ws.sp[w], C, ctx, false);
          if (!pc) { ok = false; break; }
          if (ws.sp[w].Irms / pc.Acu / 1e6 > T.J * 1.0005) { ok = false; break; }
          pcs[i] = pc; loss += pc.cLoss * core.MLT * 1e-3; bld += pc.build;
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
      L.sort((a, b) => a.loss - b.loss);
      const P = [];
      let best = Infinity;
      for (const o of L) if (o.bld < best - 1e-9) { P.push(o); best = o.bld; }
      const K = O.K;
      let sel = P;
      if (P.length > K) { sel = []; for (let j = 0; j < K; j++) sel.push(P[Math.round((j * (P.length - 1)) / (K - 1))]); }
      cand.push(sel);
    }
    return cand;
  }

  // um grupo núcleo × N × arranjo: combina os fios candidatos e os materiais viáveis
  //  devolve até 4 projetos da fronteira Ptot × Llk
  avaliarArranjo(ctx, ci, core, N, ws, A, opts0, okMats, beff, hav, reg) {
    const W = ctx.wind.length, C = ctx.cons, T = ctx.tgt;
    const toks = MODELOS.arranjos.dividirEspiras(A.arr, N);
    if (!toks) { reg.bump("arranjo"); return []; }
    // Fb na entrada de cada porção (independe do fio)
    const Fst = [];
    let Fb = 0;
    toks.forEach((t) => { Fst.push(Fb); Fb += t.T * ws.s[t.w]; });
    const cand = this.candidatosFio(ctx, core, toks, Fst, ws, opts0, beff, hav, reg);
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
        const Llk = ws.hasSec ? MODELOS.dispersao.indutancia(core, st.LI) : 0;
        for (const cm of okMats) {
          const Ptot = Pcu + cm.ce.Pcore, dT = MODELOS.termico.elevacao(core, Ptot);
          const LlkPct = (Llk / ctx.op.L) * 100;
          const vio = (dT > T.dT ? dT / T.dT : 1) * (T.LlkReq && ws.hasSec && LlkPct > T.Llk ? LlkPct / T.Llk : 1);
          if (vio > 1) {
            reg.bump(dT > T.dT ? "ΔT" : "dispersão");
            if (reg.near.length < 4000) reg.near.push({ ci, mi: cm.mi, N: N.slice(), arr: A.arr, wires: idx.map((j, k) => cand[k][j].wire), Ptot, Llk, vio });
            continue;
          }
          local.push({ mi: cm.mi, wsel: idx.slice(), Ptot, Llk });
        }
        return;
      }
      for (let j = 0; j < cand[w].length; j++) { idx[w] = j; rec(w + 1); }
    };
    rec(0);
    // Pareto (Ptot × Llk) dentro do grupo
    local.sort((a, b) => a.Ptot - b.Ptot);
    const out = [];
    let bl = Infinity;
    for (const r of local) {
      if (r.Llk < bl - 1e-12 || out.length === 0) {
        out.push({ ci, mi: r.mi, N: N.slice(), arr: A.arr, wires: r.wsel.map((j, k) => cand[k][j].wire), Ptot: r.Ptot, Llk: r.Llk });
        bl = r.Llk;
        if (out.length >= 4) break;
      }
    }
    return out;
  }
}
