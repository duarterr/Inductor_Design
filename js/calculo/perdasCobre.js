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
  // perdas de uma porção (W por metro de MLT) com campo de todos os enrolamentos, para condução
  //  alternada. Modelo 1D com entreferro na perna central: o campo é zero na borda externa da janela e,
  //  numa posição x, vale Σ_k (espiras do enrolamento k fora de x)·i_k. Em cada harmônico n, os campos
  //  nas faces de cada (sub)camada são fasores F1, F2 e a perda por correntes parasitas é
  //    ρ·ks/(Acu·tl) · Δ[G1·(|F1|²+|F2|²) − 4·G2·Re(F1·F2*)]
  //  (com F1 = (a+1)·tl·I e F2 = a·tl·I volta ao fator de camada usual). Inclui o campo dos outros
  //  enrolamentos, que gera perdas também nas camadas de quem não está conduzindo.
  //  Na porção, F = E' + r·Y, com E' = campo de tudo o que está fora dela (outros enrolamentos e as
  //  espiras do próprio nas porções externas), Y = corrente própria e r = espiras da porção fora da
  //  face (real). Expandindo, a perda do harmônico n é a forma quadrática
  //    Sa·|E'|² + Sb·Re(E'·Y*) + Sc·|Y|²
  //  cujos coeficientes só dependem do fio, das camadas e do núcleo: coefCampo calcula uma vez,
  //  perdaCampo avalia para as correntes de cada caso.
  //  gcache (opcional): Map espiras/camada → g12 por harmônico, reaproveitado entre porções do mesmo fio
  coefCampo(w, layers, Acu, beff, NH, rho, delta1, gcache) {
    const ks = w.ksub, Sa = new Float64Array(NH + 1), Sb = new Float64Array(NH + 1), Sc = new Float64Array(NH + 1);
    let rem = 0;
    for (let li = 0; li < layers.length; li++) rem += layers[li];
    const T = rem;
    for (let li = 0; li < layers.length; li++) {
      const tl = layers[li], cl = (rho * ks) / (Acu * tl), h = tl / ks;
      let G = gcache && gcache.get(tl);
      if (!G) {
        const eta = w.kind === "foil" ? 1 : Math.min(1, (tl * w.waxcu) / beff);
        G = [];
        for (let n = 1; n <= NH; n++) G[n] = this.g12(((w.heq / delta1) * Math.sqrt(n)) * Math.sqrt(eta));
        if (gcache) gcache.set(tl, G);
      }
      // somas nas subcamadas (não dependem do harmônico): faces r1 = rem − j·h e r2 = r1 − h
      let s1 = 0, s2 = 0, s3 = 0;
      for (let j = 0; j < ks; j++) { const r1 = rem - j * h, r2 = r1 - h; s1 += r1 + r2; s2 += r1 * r1 + r2 * r2; s3 += r1 * r2; }
      for (let n = 1; n <= NH; n++) {
        const g = G[n], A = 2 * g[1] - 4 * g[2], c = cl * g[0];
        Sa[n] += c * A * ks; Sb[n] += c * A * s1; Sc[n] += c * (g[1] * s2 - 4 * g[2] * s3);
      }
      rem -= tl;
    }
    return { Sa, Sb, Sc, Rdc: (rho * T) / Acu };
  }
  // perdas (W/m) para o campo externo Ep e a corrente própria Y (fasores re/im) e a componente contínua Idc
  perdaCampo(cf, Ep, Y, Idc) {
    let p = cf.Rdc * Idc * Idc;
    for (let n = 1; n < cf.Sa.length; n++) {
      const er = Ep.re[n], ei = Ep.im[n], yr = Y.re[n], yi = Y.im[n];
      p += cf.Sa[n] * (er * er + ei * ei) + cf.Sb[n] * (er * yr + ei * yi) + cf.Sc[n] * (yr * yr + yi * yi);
    }
    return p;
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
