// ===================================================================
//  Classificação: nota ponderada adimensional, menor é melhor
//  wP·P/Pmín + wL·Llk/Llkmín + wF·(1+F)/(1+Fmín) + wV·V/Vmín + wA·A/Amín
//  (A = área ocupada na placa)
// ===================================================================
class Classificador {
  // avalia cada projeto da lista, descarta os inviáveis (a menos de keepBad) e ordena pela nota
  classificar(list, ctx, keepBad) {
    if (!list.length) return [];
    const R = list.map((d) => MODELOS.avaliador.avaliar(d, ctx)).filter((r) => r.ok || keepBad);
    if (!R.length) return [];
    this.pontuar(R, ctx.weights);
    R.sort((a, b) => a.score - b.score);
    return R;
  }
  // grava em cada resultado: score, scoreParts e scoreMin (melhor nota possível)
  pontuar(R, w) {
    const Pmin = Math.min(...R.map((r) => r.Ptot));
    const hasL = R.some((r) => isFinite(r.Llk) && r.Llk > 0);
    const Lmin = hasL ? Math.min(...R.filter((r) => r.Llk > 0).map((r) => r.Llk)) : 1;
    const Mmin = Math.min(...R.map((r) => r.manuf));
    const Vmin = Math.min(...R.map((r) => r.Ve));
    const Amin = Math.min(...R.map((r) => r.Afp));
    const wA = w.A || 0;
    R.forEach((r) => {
      const sp = { P: w.P * (r.Ptot / Pmin), L: hasL ? w.L * (r.Llk / Lmin) : 0, M: w.M * ((1 + r.manuf) / (1 + Mmin)), V: w.V * (r.Ve / Vmin), A: wA * (r.Afp / Amin) };
      r.scoreParts = sp; r.scoreMin = w.P + (hasL ? w.L : 0) + w.M + w.V + wA;
      r.score = sp.P + sp.L + sp.M + sp.V + sp.A;
    });
  }
}
