// ===================================================================
//  Índice de fabricabilidade (0 = trivial)
//  Soma de penalidades empíricas; cada parcela fica em why[] para o tooltip.
// ===================================================================
// penalidade por fio em paralelo e por tipo de fio (esmaltado simples = 0)
const PEN_PARALELO = 0.4, PEN_TIPO = { litz: 0.8, foil: 1.2, tiw: 0.3 }, NOME_TIPO = { litz: "litz", foil: _t("folha"), tiw: "TIW" };
// porção extra de um enrolamento: com fio contínuo, ele passa por cima das outras porções até a
//  seguinte; cortada e ligada nos pinos (P/2*), só termina num pino; ramo em paralelo (P‖2), termina
//  nos mesmos pinos dos outros ramos (dois fios por pino)
const PEN_PORCAO = 0.15, PEN_PORCAO_PINO = 0.05, PEN_RAMO = 0.1;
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
    let cont = 0, cort = 0, ram = 0;
    const n = MODELOS.arranjos.contagem(toks, W);
    for (let w = 0; w < W; w++) {
      if (n[w] < 2) continue;
      const t = toks.find((x) => x.w === w);
      if (t.p > 1) ram += n[w] - 1; else if (t.x) cort += n[w] - 1; else cont += n[w] - 1;
    }
    add(PEN_PORCAO * cont, _t("{0} porção(ões) extra de intercalação", [cont]));
    add(PEN_PORCAO_PINO * cort, _t("{0} porção(ões) extra ligada(s) nos pinos do carretel", [cort]));
    add(PEN_RAMO * ram, _t("{0} ramo(s) extra em paralelo nos pinos do carretel", [ram]));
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
