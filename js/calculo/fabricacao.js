// ===================================================================
//  Índice de fabricabilidade (0 = trivial)
//  Soma de penalidades empíricas; cada parcela fica em why[] para o tooltip.
// ===================================================================
class IndiceFabricacao {
  // d = projeto, pcs = porções calculadas, toks = porções do arranjo, lg = entreferro (m),
  //  fillRatio = ocupação da altura, W = nº de enrolamentos; why recebe a lista das parcelas
  calcular(d, pcs, toks, lg, fillRatio, W, why) {
    let m = 0;
    const add = (v, t) => { if (v > 1e-9) { m += v; why && why.push(`${t}: +${v.toFixed(2).replace(".", ",")}`); } };
    d.wires.forEach((w, k) => {
      add((w.npar - 1) * 0.4, `fios em paralelo (${w.npar}×) no enr. ${k + 1}`);
      if (w.kind === "litz") add(0.8, `litz no enr. ${k + 1}`);
      if (w.kind === "foil") add(1.2, `folha no enr. ${k + 1}`);
      if (w.kind === "tiw") add(0.3, `TIW no enr. ${k + 1}`);
    });
    add(0.15 * (toks.length - W), `${toks.length - W} porção(ões) extra de intercalação`);
    let layers = 0, part = 0;
    pcs.forEach((pc) => {
      layers += pc.layers.length;
      const last = pc.layers[pc.layers.length - 1];
      if (pc.layers.length > 1 && last < 0.6 * pc.tpl) part++;
    });
    add(0.2 * part, `${part} porção(ões) terminando em camada parcial (< 60%)`);
    add(0.05 * layers, `${layers} camadas no total`);
    if (lg > 1.5e-3) add(((lg - 1.5e-3) / 1e-3) * 0.5, `entreferro ${(lg * 1e3).toFixed(2)} mm > 1,5 mm`);
    if (fillRatio > 0.95) add(0.3, `janela > 95% cheia`);
    return m;
  }
}
