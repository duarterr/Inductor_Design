// ===================================================================
//  Entreferro: lg = F·µ0N²Ae/L − le/µr, com espraiamento
//  F = 1 + lg/√Ae·ln(2G/lg) (G ≈ largura do carretel + 1 mm), iterado
// ===================================================================
class EstimadorEntreferro {
  // entreferro na perna central para obter a indutância L com N espiras; ok = false quando nem sem
  //  entreferro o núcleo dá a indutância (AL necessário maior que o do material)
  calcular(core, mat, N, L) {
    const Ae = core.Ae * 1e-6, le = core.le * 1e-3, G = (core.b + 1.0) * 1e-3;
    const lg0 = (MU0 * N * N * Ae) / L - le / mat.mu;
    if (lg0 <= 0) return { lg0, lg: lg0, F: 1, AL: (L / N / N) * 1e9, ok: false };
    let lg = lg0, F = 1;
    for (let i = 0; i < 20; i++) {
      F = 1 + (lg / Math.sqrt(Ae)) * Math.log((2 * G) / lg);
      lg = (F * MU0 * N * N * Ae) / L - le / mat.mu;
      if (lg <= 0) { lg = lg0; break; }
    }
    return { lg0, lg, F, AL: (L / N / N) * 1e9, ok: true };
  }
  // maior N com entreferro ≤ lgMax (m). Usa lg sem espraiamento: como o espraiamento (F ≥ 1)
  //  só aumenta o entreferro necessário, o valor é um teto seguro para a varredura
  espirasMaximas(core, mat, L, lgMax) {
    const Ae = core.Ae * 1e-6, le = core.le * 1e-3;
    return Math.floor(Math.sqrt(((lgMax + le / mat.mu) * L) / (MU0 * Ae)));
  }
}
