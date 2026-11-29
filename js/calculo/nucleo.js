// ===================================================================
//  Núcleo: indução (Bpk, ΔB) a partir do enrolamento 1, perdas e entreferro
// ===================================================================
class AvaliadorNucleo {
  // Bpk (T) com N1 espiras: L·Ipk/(N·Ae)
  inducaoPico(core, N1, ctx) { return (ctx.op.L * ctx.mag.Ipk) / (N1 * core.Ae * 1e-6); }
  // menor N1 que respeita Bmax
  espirasMinimas(core, ctx, Bmax) { return Math.max(1, Math.ceil((ctx.op.L * ctx.mag.Ipk) / (Bmax * (core.Ae * 1e-6)))); }

  // Bpk e ΔB com N1 espiras, perda volumétrica e total no núcleo e o entreferro necessário
  avaliar(core, mat, N1, ctx) {
    const Ae = core.Ae * 1e-6, L = ctx.op.L, m = ctx.mag;
    const Bpk = (L * m.Ipk) / (N1 * Ae), dB = (L * m.dI) / (N1 * Ae);
    const perdaNucleo = MODELOS.perdasNucleo;
    const lossModel = perdaNucleo.modelo(mat, Bpk, ctx.op.f, ctx.op.Tcore);
    const Pv = perdaNucleo.volumetrica(mat, dB, ctx.op.f, m.D1, m.D2, Bpk, ctx.op.Tcore, m.mode);
    const Pcore = MODELOS.perdasNucleo.total(core, Pv);
    const gap = MODELOS.entreferro.calcular(core, mat, N1, L);
    return { Bpk, dB, Pv, Pcore, gap, lossModel };
  }
}
