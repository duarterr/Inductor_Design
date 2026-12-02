// ===================================================================
//  Classificação: custo ponderado adimensional
//  pesos de 0 a 1, normalizados para somar 1 (ŵ = w / Σw): só a proporção entre eles conta
//  custo = ŵP·P/Pmín + ŵL·Llk/Llkmín + ŵF·(1+F)/(1+Fmín) + ŵV·V/Vmín + ŵA·A/Amín
//  (V = volume do componente montado, A = área ocupada na placa); nota = 1 / custo, de 0 a 1
//  (1 = melhor em tudo). Empate na nota: menor perda primeiro.
// ===================================================================
const PESOS = ["P", "L", "M", "V", "A"];
class Classificador {
  // avalia cada projeto da lista, descarta os inviáveis (a menos de keepBad) e ordena pela nota
  classificar(list, ctx, keepBad) {
    if (!list.length) return [];
    const R = list.map((d) => MODELOS.avaliador.avaliar(d, ctx)).filter((r) => r.ok || keepBad);
    if (!R.length) return [];
    this.pontuar(R, ctx.weights);
    this.ordenar(R);
    return R;
  }
  // maior nota primeiro; empate (ex.: só o peso de volume, vários projetos no mesmo núcleo) pela perda
  ordenar(R) { return R.sort((a, b) => b.score - a.score || a.Ptot - b.Ptot); }
  // pesos limitados a 0…1 e normalizados (Σ = 1); sem nenhum peso, todos iguais
  pesosNormalizados(w, hasL) {
    const v = {};
    PESOS.forEach((k) => (v[k] = k === "L" && !hasL ? 0 : Math.min(1, Math.max(0, +(w && w[k]) || 0))));
    let s = PESOS.reduce((a, k) => a + v[k], 0);
    if (!(s > 0)) { PESOS.forEach((k) => (v[k] = k === "L" && !hasL ? 0 : 1)); s = PESOS.reduce((a, k) => a + v[k], 0); }
    PESOS.forEach((k) => (v[k] /= s));
    return v;
  }
  // grava em cada resultado: score (nota = 1 / custo) e scoreParts (parcelas do custo, com os pesos
  //  normalizados; somam 1 no projeto que fosse o melhor em tudo)
  pontuar(R, w) {
    const Pmin = Math.min(...R.map((r) => r.Ptot));
    const hasL = R.some((r) => isFinite(r.Llk) && r.Llk > 0);
    const Lmin = hasL ? Math.min(...R.filter((r) => r.Llk > 0).map((r) => r.Llk)) : 1;
    const Mmin = Math.min(...R.map((r) => r.manuf));
    const Vmin = Math.min(...R.map((r) => r.Vol));
    const Amin = Math.min(...R.map((r) => r.Afp));
    const n = this.pesosNormalizados(w, hasL);
    R.forEach((r) => {
      const sp = { P: n.P * (r.Ptot / Pmin), L: hasL ? n.L * (r.Llk / Lmin) : 0, M: n.M * ((1 + r.manuf) / (1 + Mmin)), V: n.V * (r.Vol / Vmin), A: n.A * (r.Afp / Amin) };
      r.scoreParts = sp;
      r.score = 1 / (sp.P + sp.L + sp.M + sp.V + sp.A);
    });
  }
}
