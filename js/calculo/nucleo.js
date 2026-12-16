// ===================================================================
//  Núcleo: indução (Bpk, ΔB) pela referência de fluxo (corrente ou tensão do enrolamento 1),
//  perdas e entreferro
// ===================================================================
class AvaliadorNucleo {
  // Bpk (T) com N1 espiras: Bk/(N·Ae) (Bk = L·Ipk pela corrente, volts·segundo pela tensão)
  inducaoPico(core, N1, ctx) { return ctx.mag.Bk / (N1 * core.Ae * 1e-6); }
  // menor N1 que respeita Bmax
  espirasMinimas(core, ctx, Bmax) { return Math.max(1, Math.ceil(ctx.mag.Bk / (Bmax * (core.Ae * 1e-6)))); }
  // sem entreferro: fluxo pela tensão com L = 0 (transformador de núcleo inteiro)
  semEntreferro(ctx) { return ctx.op.fluxo === "tensao" && !(ctx.op.L > 0); }

  // Bpk e ΔB com N1 espiras, perda volumétrica e total no núcleo e o entreferro necessário
  avaliar(core, mat, N1, ctx) {
    const Ae = core.Ae * 1e-6, L = ctx.op.L, m = ctx.mag;
    const Bpk = m.Bk / (N1 * Ae), dB = m.dBk / (N1 * Ae);
    const perdaNucleo = MODELOS.perdasNucleo;
    const lossModel = perdaNucleo.modelo(mat, Bpk, ctx.op.f, ctx.op.Tcore);
    const Pv = perdaNucleo.volumetrica(mat, dB, ctx.op.f, m.D1, m.D2, Bpk, ctx.op.Tcore, m.mode);
    const Pcore = MODELOS.perdasNucleo.total(core, Pv);
    const gap = this.semEntreferro(ctx)
      ? { lg0: 0, lg: 0, F: 1, AL: ((mat.mu * MU0 * Ae) / (core.le * 1e-3)) * 1e9, ok: true }
      : MODELOS.entreferro.calcular(core, mat, N1, L);
    return { Bpk, dB, Pv, Pcore, gap, lossModel };
  }
  // perda no núcleo (W) com o ponto ce de avaliar, à temperatura T (°C)
  perdaEm(core, mat, ce, ctx, T) {
    const m = ctx.mag, PN = MODELOS.perdasNucleo;
    return PN.total(core, PN.volumetrica(mat, ce.dB, ctx.op.f, m.D1, m.D2, ce.Bpk, T, m.mode));
  }
}
