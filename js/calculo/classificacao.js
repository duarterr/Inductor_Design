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
    // d.R: já avaliado na busca (modo "2d", com o modelo 2D)
    const R = list.map((d) => d.R || MODELOS.avaliador.avaliar(d, ctx)).filter((r) => r.ok || keepBad);
    if (!R.length) return [];
    this.pontuar(R, ctx.weights);
    this.ordenar(R);
    return R;
  }
  // maior nota primeiro; empate (ex.: só o peso de volume, vários projetos no mesmo núcleo) pela perda.
  //  Os reavaliados pelo modelo 2D (R.v1d) vêm antes dos que só têm o 1D: os números dos dois
  //  modelos não se comparam (o 2D costuma dar mais perda no cobre)
  ordenar(R) { return R.sort((a, b) => (b.v1d ? 1 : 0) - (a.v1d ? 1 : 0) || b.score - a.score || a.Ptot - b.Ptot); }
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
  // projetos a guardar de R (já ordenado pela nota): os max primeiros e, para nenhum núcleo × material
  //  sumir por ter só notas baixas, os porPar melhores de cada par. Devolve uma máscara (1 = guardar)
  guardados(R, max, porPar = 20) {
    const m = new Uint8Array(R.length), cont = new Map();
    R.forEach((r, i) => {
      const k = r.core.n + "|" + r.mat.n, c = cont.get(k) || 0;
      cont.set(k, c + 1);
      if (i < max || c < porPar) m[i] = 1;
    });
    return m;
  }
}
