// ===================================================================
//  Comprimento de espira e de fio, pela geometria da perna central e do carretel
//
//  Cada espira contorna o tubo do carretel afastada dele por r (raio do centro do fio).
//  O comprimento é o perímetro da curva paralela ao tubo a essa distância:
//    tubo redondo (Ø D):           π·(D + 2r)          = π·D       + 2π·r
//    tubo retangular (A × B):      2·(A + B) + 2π·r    (lados retos + quatro quartos de círculo)
//    tubo oblongo (A × B, estádio: retângulo com as pontas em semicírculo de Ø = menor lado):
//                                  2·(maior − menor) + π·menor + 2π·r
//  Logo as espiras da 1ª camada são as mais curtas e cada camada acima é 2π·Δr mais longa.
//  Sem as medidas do tubo na tabela, a espira junto ao carretel sai de lN − π·h
//  (lN do datasheet tomado como espira no meio da janela).
// ===================================================================
class EstimadorComprimentoFio {
  // perímetro (m) da espira encostada no tubo do carretel (r = 0)
  espiraInterna(core) {
    const g = this.tubo(core);
    if (g.forma === "redondo") return Math.PI * g.A * 1e-3;
    if (g.forma === "retangular") return 2 * (g.A + g.B) * 1e-3;
    if (g.forma === "oblongo") { const L = Math.max(g.A, g.B), w = Math.min(g.A, g.B); return (2 * (L - w) + Math.PI * w) * 1e-3; }
    return core.MLT * 1e-3 - Math.PI * (core.h * 1e-3);
  }
  // geometria do tubo usada: { forma: "redondo" | "retangular" | "oblongo" | "lN", A, B (mm) }
  tubo(core) {
    if (core.shape === "round" && core.tA > 0) return { forma: "redondo", A: core.tA };
    if (core.shape === "oval" && core.tA > 0 && core.tB > 0) return { forma: "oblongo", A: core.tA, B: core.tB };
    if (core.shape === "rect" && core.tA > 0 && core.tB > 0) return { forma: "retangular", A: core.tA, B: core.tB };
    return { forma: "lN" };
  }
  // perímetro da espira a uma distância r (m) do tubo
  espiraMedia(MLTin, r) { return MLTin + 2 * Math.PI * r; }

  // comprimento de cada passo (porção) do projeto R, camada a camada pelo raio do centro da camada
  //  devolve [{ layers:[{turns, M, len}], len, Mavg }] na ordem de R.toks
  porPasso(R, C) {
    const MLTin = this.espiraInterna(R.core);
    return R.toks.map((t, i) => {
      const pc = R.pcs[i], p = R.st.pos[i];
      const layers = pc.info.map((L) => { const M = this.espiraMedia(MLTin, p.x0 + (L.x0 + L.rad / 2) * C.bulge); return { turns: L.turns, M, len: L.turns * M }; });
      const len = layers.reduce((a, b) => a + b.len, 0);
      return { layers, len, Mavg: len / t.T };
    });
  }
  // comprimento total de cada enrolamento (soma dos passos)
  porEnrolamento(R, C) {
    const out = new Array(R.d.N.length).fill(0);
    this.porPasso(R, C).forEach((L, i) => (out[R.toks[i].w] += L.len));
    return out;
  }
  // comprimento de fita (m, sem sobreposição): voltas entre passos + acabamento
  fita(R, C) {
    const MLTin = this.espiraInterna(R.core), tapeT = C.ntape * C.ttape;
    let len = 0;
    R.toks.forEach((t, i) => { if (i < R.toks.length - 1) { const p = R.st.pos[i]; len += C.ntape * this.espiraMedia(MLTin, p.x0 + p.bl + tapeT / 2); } });
    return len + C.nout * this.espiraMedia(MLTin, R.build);
  }
}
