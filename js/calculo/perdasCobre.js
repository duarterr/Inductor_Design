// ===================================================================
//  Perdas no cobre: Dowell camada a camada, em cada harmônico
//  Fr = Δ[G1·(m²+(m−1)²) − 4·G2·m(m−1)], Δ = h/δ·√η
//  Litz: cada camada vira √n subcamadas de fio elementar. Folha: η = 1.
// ===================================================================
class PerdasCobreDowell {
  // Δ, G1, G2 de Dowell
  g12(D) {
    D = Math.min(Math.max(D, 1e-3), 25);
    const c2 = Math.cosh(2 * D) - Math.cos(2 * D);
    return [D, (Math.sinh(2 * D) + Math.sin(2 * D)) / c2, (Math.sinh(D) * Math.cos(D) + Math.cosh(D) * Math.sin(D)) / c2];
  }
  // fator de perdas de uma camada cujo MMF entra com a·ΔF e sai com (a+1)·ΔF
  fatorCamada(g, a) { return g[0] * (g[1] * (a * a + (a + 1) * (a + 1)) - 4 * g[2] * a * (a + 1)); }

  // coeficientes de Dowell por harmônico para uma camada de tl espiras (dependem só de tl)
  coeficientes(w, tl, beff, sp, delta1) {
    const NH = sp.Ih.length - 1;
    const eta = w.kind === "foil" ? 1 : Math.min(1, (tl * w.waxcu) / beff);
    const G = [];
    for (let n = 1; n <= NH; n++) G[n] = sp.Ih[n] > 0 ? this.g12(((w.heq / delta1) * Math.sqrt(n)) * Math.sqrt(eta)) : null;
    return G;
  }
  // posição da camada no perfil de MMF (a = MMF de entrada / ΔF da camada)
  //  "porcao": o MMF parte de zero no início de cada porção
  //  "bal": usa o MMF com equilíbrio de ampère-espiras (Fb vindo das porções anteriores)
  posicaoMMF(modo, F, dF, cum, tl) {
    return modo === "bal" && Math.abs(dF) > 1e-12 ? F / dF : cum / tl;
  }
  // perdas de uma camada por metro de MLT
  //  devolve p (W/m, CC + CA), pdc (W/m só com Irms em CC) e fr (Fr médio da camada)
  perdaCamada(w, tl, Acu, G, a0, sp, rho) {
    const NH = sp.Ih.length - 1, ks = w.ksub;
    let ac = 0, iac2 = 0;
    for (let n = 1; n <= NH; n++) {
      if (!G[n]) continue;
      let fr = 0;
      for (let j = 0; j < ks; j++) fr += this.fatorCamada(G[n], ks * a0 + j);
      fr /= ks;
      const i2 = sp.Ih[n] * sp.Ih[n];
      ac += i2 * fr; iac2 += i2;
    }
    const Rl = (rho * tl) / Acu; // Ω por metro de MLT
    return { p: Rl * (sp.Idc * sp.Idc + ac), pdc: Rl * sp.Irms * sp.Irms, fr: iac2 > 0 ? ac / iac2 : 1 };
  }
}
