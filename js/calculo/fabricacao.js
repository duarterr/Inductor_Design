// ===================================================================
//  Índice de fabricabilidade (0 = trivial)
//  Soma de penalidades empíricas; cada parcela fica em why[] para o tooltip.
// ===================================================================
// penalidade por fio em paralelo e por tipo de fio (esmaltado simples = 0)
const PEN_PARALELO = 0.4, PEN_TIPO = { litz: 0.8, foil: 1.2, tiw: 0.3 }, NOME_TIPO = { litz: "litz", foil: _t("folha"), tiw: "TIW" };
class IndiceFabricacao {
  // parcela do índice que depende só do fio de um enrolamento (usada também na poda do otimizador)
  penalidadeFio(w) { return (w.npar - 1) * PEN_PARALELO + (PEN_TIPO[w.kind] || 0); }
  // d = projeto, pcs = porções calculadas, toks = porções do arranjo, lg = entreferro (m),
  //  fillRatio = ocupação da altura, W = nº de enrolamentos; why recebe a lista das parcelas
  calcular(d, pcs, toks, lg, fillRatio, W, why) {
    let m = 0;
    const add = (v, t) => { if (v > 1e-9) { m += v; why && why.push(`${t}: +${v.toFixed(2).replace(".", ",")}`); } };
    d.wires.forEach((w, k) => {
      add((w.npar - 1) * PEN_PARALELO, _t("fios em paralelo ({0}×) no enr. {1}", [w.npar, k + 1]));
      if (PEN_TIPO[w.kind]) add(PEN_TIPO[w.kind], _t("{0} no enr. {1}", [NOME_TIPO[w.kind], k + 1]));
    });
    add(0.15 * (toks.length - W), _t("{0} porção(ões) extra de intercalação", [toks.length - W]));
    let layers = 0, part = 0;
    pcs.forEach((pc) => {
      layers += pc.layers.length;
      const last = pc.layers[pc.layers.length - 1];
      if (pc.layers.length > 1 && last < 0.6 * pc.tpl) part++;
    });
    add(0.2 * part, _t("{0} porção(ões) terminando em camada parcial (< 60%)", [part]));
    add(0.05 * layers, _t("{0} camadas no total", [layers]));
    if (lg > 1.5e-3) add(((lg - 1.5e-3) / 1e-3) * 0.5, _t("entreferro {0} mm > 1,5 mm", [(lg * 1e3).toFixed(2)]));
    if (fillRatio > 0.95) add(0.3, _t("janela > 95% cheia"));
    return m;
  }
}
