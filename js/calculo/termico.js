// ===================================================================
//  Elevação de temperatura: ΔT ≈ Rth·Ptot, Rth ≈ 53·Ve^−0,54 (Ve em cm³)
//  Convecção natural; serve só para comparar projetos.
//  As perdas dependem da temperatura (ρ do cobre, Pv do núcleo) e a temperatura das perdas: só o
//  ambiente é dado, e o ponto de operação sai por iteração (ctxEm, equilibrio).
// ===================================================================
class EstimadorTermico {
  // resistência térmica (°C/W)
  rth(core) { return 53 * Math.pow(core.Ve / 1000, -0.54); }
  // elevação (°C) para perdas totais P (W)
  elevacao(core, P) { return this.rth(core) * P; }

  // contexto do motor com o cobre e o núcleo à temperatura T (°C): resistividade, profundidade
  //  pelicular e a temperatura das perdas no núcleo
  ctxEm(ctx, T) {
    if (!isFinite(T) || Math.abs(T - ctx.op.T) < 1e-9) return ctx;
    const Cu = MODELOS.cobre, rho = Cu.resistividade(T);
    return { ...ctx, op: { ...ctx.op, T, Tcore: T }, rho, delta1: Cu.profundidadePelicular(rho, ctx.op.f) };
  }

  // equilíbrio eletrotérmico pela Rth (ponto fixo T = Tamb + Rth·(Pcu(T) + Pnúcleo(T))): Pcu0 = perda
  //  no cobre calculada a Tref, escalada por ρ(T)/ρ(Tref) (aproximação da busca; o projeto final é
  //  recalculado na temperatura convergida); PnucEm(T) = perda no núcleo a T. Sem convergência
  //  (disparo térmico) ou acima de Tmax, devolve ok = false e dT = Infinity
  equilibrio(core, Pcu0, Tref, PnucEm, Tamb, Tmax) {
    const Cu = MODELOS.cobre, rth = this.rth(core), r0 = Cu.resistividade(Tref);
    let T = Tref, Pcu = Pcu0, Pn = PnucEm(T);
    for (let it = 0; it < 40; it++) {
      Pcu = (Pcu0 * Cu.resistividade(T)) / r0; Pn = PnucEm(T);
      const Tn = Tamb + rth * (Pcu + Pn);
      if (Tn > Tmax) return { ok: false, T: Tn, dT: Infinity, Pcu, Pcore: Pn, Ptot: Infinity };
      if (Math.abs(Tn - T) < 0.05) { T = Tn; return { ok: true, T, dT: T - Tamb, Pcu, Pcore: Pn, Ptot: Pcu + Pn }; }
      T = Tn;
    }
    return { ok: false, T, dT: Infinity, Pcu, Pcore: Pn, Ptot: Infinity };
  }
}
