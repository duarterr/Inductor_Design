// ===================================================================
//  Indutância de dispersão: modelo 1D pela energia do campo entre camadas
//  Llk = µ0/b · ∫ (F(x)/I1)²·MLT(x) dx
//  F rampa dentro da altura de cobre equivalente de cada camada e fica constante
//  no espaço do esmalte e das fitas.
// ===================================================================
class EstimadorDispersao {
  // ∫F² dx de uma camada (por metro de MLT); F vai de F1 a F2 dentro da altura de cobre
  integralCamada(w, tl, Acu, beff, F1, F2) {
    const hcu = Math.min(w.rad, (tl * Acu) / beff);
    return { I2: (hcu * (F1 * F1 + F1 * F2 + F2 * F2)) / 3 + ((w.rad - hcu) * (F1 * F1 + F2 * F2)) / 2, hcu };
  }
  // ∫F² dx de um espaço sem cobre (fita, isolação) de espessura t com MMF F constante
  integralEspaco(t, F) { return t * F * F; }
  // indutância (H) a partir de Σ ∫F²·MLT dx; largura do campo ≈ largura do carretel + 1 mm
  indutancia(core, LI) { return (MU0 / (core.b * 1e-3 + 1e-3)) * LI; }
}
