// ===================================================================
//  API: o mesmo motor da página, chamado por outro programa (por exemplo, o otimizador de um
//  conversor, que muda f, L e as correntes a cada passo e pede o magnético).
//
//  Entradas: o mesmo formato do .json do botão Salvar (op, wind, tgt, cons, opt, weights, arrOff,
//  customArr, coreSel, matSel e, opcional, extras); o que faltar vem dos valores padrão da página.
//  opt.awgs: AWGs de esmaltado disponíveis, lista de inteiros (ex.: [22,23,24,25,26,27,28,29,34,37]; também
//      aceita o texto "22-29, 34, 37"). Vazia ou ausente = toda a faixa opt.awgMin–opt.awgMax.
//      Com lista, a busca usa só os AWGs da lista que estão na tabela de fios e dentro de awgMin–awgMax
//      (interseção); o TIW fica entre os diâmetros do menor e do maior AWG que sobram. Litz e folha não
//      mudam. Em avaliar/carregar (projeto dado), um esmaltado fora da lista só gera um alerta.
//      Lista ilegível: erro "opt.awgs inválido".
//  opt.modelo ("1d" | "1d2d" padrão | "2d") e opt.n2d (padrão 50): em "1d2d", depois da busca 1D os n2d
//      melhores são reavaliados com o modelo de campo 2D (Pcu, dispersão, entreferro, ΔT) e reordenados
//      por ele, e o refino segue em lotes de n2d enquanto algum só com o 1D tiver nota maior que o melhor
//      do 2D; os que deixam de atender os limites saem. Em "2d", a própria busca avalia cada combinação
//      com o 2D (bem mais lenta). Em "1d", só os modelos 1D. Em avaliar/carregar, fora de "1d", o
//      projeto dado sai com os valores 2D. No resumo: modelo ("2D" ou "1D") e valores_1d (entreferro,
//      Pcu, Ptot, ΔT, Llk do 1D).
//
//  MagAPI.otimizar(entradas, opcoes) → Promise<{ ok, viaveis, proximos, combinacoes, descartes,
//      modelo2d: { reavaliados, sairam } | null, tempo_s, projetos: [resumo…] }>   varredura completa,
//      como o botão Calcular
//      opcoes.max: quantos projetos devolver, do melhor para o pior (padrão 20; 0 = todos)
//  MagAPI.avaliar(entradas, magnetico, opcoes?) → { ok, projeto: resumo }   um projeto dado, sem busca
//      opcoes.modelo2d: true acrescenta projeto.modelo2d (detalhes do modelo de campo 2D, ~1 ms):
//      { geometria_estimada, entreferro_mm, entreferro_1d_mm, L_com_entreferro_1d_uH, L_uH (matriz),
//        Llk_uH (secundários em curto), circuitos_gama: [{ enrolamento, Lsigma_uH, Lm_uH, a, n_espiras }],
//        Pcu_W, Pcu_enrolamentos_W, capacitancia: { C_propria_pF: [por enrolamento], C_entre_pF (matriz,
//        diagonal null), C_equivalente_pF (vista do 1º em operação) } }
//      magnetico = { nucleo, material, N: [N1, N2…] (ou N1), arranjo: "P/2 S P/2", fios: [fio…] }
//      fio = { tipo: "round", awg, npar } | { tipo: "tiw" | "litz", nome, npar } | { tipo: "foil", t_mm }
//      O resumo de cada projeto traz o próprio "magnetico", que pode voltar em avaliar.
//  MagAPI.catalogo(entradas?) → { ok, nucleos, materiais, fios, formas_corrente, formas_tensao, padrao }
//      o que pode ser escolhido nas entradas (coreSel, matSel, opt.litzSel, opt.foils, forma…), com os
//      dados de cada item; com entradas.extras, inclui os núcleos, materiais e fios acrescentados
//      (cada núcleo traz tubo_mm e geometria: { familia, informada, C, D, E, F, F2, G, A, B, Sv, St, cov } ou null;
//      um núcleo de extras pode trazer geo: { fam: "E"|"EFD"|"ETD"|"PQ"|"RM"|"ATQ", C, D, … } em mm)
//
//  Onde roda: na página publicada (https://duarterr.github.io/Inductor_Design/), no navegador de
//  quem chama: window.MagAPI (console, Playwright) ou mensagens de outra janela/iframe:
//    postMessage({ magapi: "otimizar" | "avaliar" | "catalogo", id, entradas, opcoes, magnetico })
//    → resposta { magapi_resposta: id, ...resultado }
//  Ao carregar dentro de um iframe ou aberta por window.open, a página avisa quem a abriu com
//  { magapi_pronto: versao } (versao ≥ 1, verdadeiro).
//
//  Carregar na tela (só de quem abriu a página: window.opener ou o iframe pai):
//    postMessage({ magapi: "carregar", id, entradas, magnetico? })
//    → aplica as entradas na tela, como o botão Abrir; com magnetico, avalia esse projeto (o mesmo
//      cálculo de avaliar, sem busca) e o mostra como único resultado, selecionado, com o detalhe e o
//      relatório de produção prontos. Resposta { magapi_resposta: id, ok, erro?, projeto? } (projeto
//      = resumo; viavel e motivos dizem se atende os limites). Sem magnetico, só as entradas.
//    Fluxo típico em outra página:
//      const w = window.open(url + "#carregar");      // #carregar: a página mostra que espera o projeto
//      addEventListener("message", (e) => { if (e.source === w && e.data.magapi_pronto)
//        w.postMessage({ magapi: "carregar", id: 1, entradas, magnetico }, "*"); });
// ===================================================================
const MagAPI = {
  versao: 1,

  // entradas → contexto do motor (lança erro com mensagem se não der)
  contexto(entradas) {
    if (!entradas || typeof entradas !== "object") throw new Error(_t("entradas ausentes"));
    if (entradas.extras) Projeto.incorporaExtras(semDoc(entradas.extras));
    const st = Projeto.normalizar(entradas, DEF_STATE);
    if (!st) throw new Error(_t("entradas sem enrolamentos (wind)"));
    return Projeto.contexto(st);
  },

  // o que pode ser escolhido nas entradas, com os dados de cada item (unidades no nome do campo).
  //  Os nomes são os que coreSel, matSel, opt.litzSel, opt.foils e magnetico.fios aceitam
  catalogo(entradas) {
    if (entradas && entradas.extras) Projeto.incorporaExtras(semDoc(entradas.extras));
    const num = (v, k = 5) => (isFinite(v) ? +(+v).toPrecision(k) : null);
    // geometria do núcleo (colunas de nucleos.js ou geo de um núcleo acrescentado): medidas em mm, Sv e St em mm²
    const geoApi = (g) => (g ? { familia: g.fam, informada: !!g.informada, ...Object.fromEntries(["C", "D", "E", "F", "F2", "G", "A", "B", "Sv", "St", "cov"].map((k) => [k, g[k] ? num(g[k]) : null])) } : null);
    const mm = (v) => (isFinite(v) ? +(v * 1e3).toPrecision(4) : null);
    return {
      ok: true,
      nucleos: CORES.map((c) => ({
        nome: c.n, familia: c.fam, Ae_mm2: num(c.Ae), le_mm: num(c.le), Ve_mm3: num(c.Ve), lN_mm: num(c.MLT),
        b_mm: num(c.b), h_mm: num(c.h), perna: c.shape,
        placa_mm: isFinite(c.Lx) && isFinite(c.Ly) ? { x: num(c.Lx), y: num(c.Ly), z: num(c.Lz) } : null,
        tubo_mm: isFinite(c.tA) ? { a: num(c.tA), b: isFinite(c.tB) ? num(c.tB) : null } : null,
        geometria: geoApi(geometriaNucleo(c)),
        fonte: c.src || "", acrescentado: !!c.user,
      })),
      materiais: MATS.map((m) => ({
        nome: m.n, fonte: m.src || "", Bsat_T: num(m.Bsat), mur: num(m.mu), curvas_datasheet: !!m.curvas,
        steinmetz: m.curvas ? null : { Pv100: num(m.P100), alfa: num(m.a), beta: num(m.bt) }, obs: m.obs || "", acrescentado: !!m.user,
      })),
      fios: {
        round: WIRES.round.map((r) => ({ awg: r.awg, nome: r.nome, dcu_mm: mm(r.d), dext_mm: mm(r.dout) })),
        tiw: WIRES.tiw.map((r) => ({ nome: r.nome, dcu_mm: mm(r.d), dext_mm: mm(r.dout) })),
        litz: WIRES.litz.map((r) => ({ nome: r.nome, fios: r.n, awg_elementar: isFinite(r.awg) ? r.awg : null, delementar_mm: mm(r.d), dext_mm: mm(r.dout) })),
        foil_t_mm: WIRES.foil.map((r) => mm(r.d)),
      },
      formas_corrente: { ...FORMAS_CORRENTE },
      formas_tensao: { quad2: _t("quadrada ±"), pulso: _t("pulso (forward)") },
      padrao: { coreSel: CORES.map((c) => c.n), matSel: DEF_STATE.matSel.slice(), litzSel: DEF_STATE.opt.litzSel.slice(), foils: DEF_STATE.opt.foils.slice() },
    };
  },

  // varredura completa: mesmos passos do botão Calcular. Sem projeto viável, devolve os mais
  //  próximos (que só violam ΔT ou a dispersão exigida), com proximos = true
  async otimizar(entradas, opcoes = {}) {
    const ctx = this.contexto(entradas);
    if (!ctx.selCores.length || !ctx.selMats.length || !ctx.arrs.length) return { ok: false, erro: _t("Selecione ao menos um núcleo, um material e um arranjo.") };
    const semFio = fioImpossivel(ctx);
    if (semFio) return { ok: false, erro: semFio };
    const t0 = Date.now();
    const r = await MODELOS.otimizador.otimizar(ctx, null);
    const C = MODELOS.classificador;
    let lista = C.classificar(r.list, ctx), proximos = false;
    if (!lista.length && r.near && r.near.length) { lista = C.classificar(r.near, ctx, true).sort((a, b) => a.dT - b.dT); proximos = true; }
    // "1d2d": os opt.n2d melhores reavaliados com o modelo de campo 2D e reordenados por ele
    //  (em "2d" a busca já é 2D e n2d = 0: nada a refinar)
    let ref = null;
    const K2 = ctx.opt.n2d;
    if (!proximos && ctx.opt.m2d && K2 > 0) ref = await MODELOS.modelo2d.refinar(lista, ctx, K2);
    const max = opcoes.max === undefined ? 20 : +opcoes.max;
    return {
      ok: true, viaveis: proximos ? 0 : lista.length, proximos, combinacoes: r.groups, descartes: r.why,
      modelo2d: ref ? { reavaliados: ref.n, sairam: ref.fora } : null,
      tempo_s: (Date.now() - t0) / 1000,
      projetos: (max > 0 ? lista.slice(0, max) : lista).map((R) => this.resumo(R, ctx)),
    };
  },

  // um projeto dado (núcleo, material, espiras, arranjo e fios), sem busca: perdas, ΔT, dispersão
  //  e se atende os limites (viavel, motivos). Nota só faz sentido entre vários: não vem aqui
  avaliar(entradas, mag, opcoes) {
    const ctx = this.contexto(entradas);
    const R = MODELOS.avaliador.avaliar(this.projeto(ctx, mag), ctx);
    if (ctx.opt.m2d && R.pcs) MODELOS.modelo2d.aplicar(R, ctx);
    const projeto = this.resumo(R, ctx);
    if (opcoes && opcoes.modelo2d && R.pcs) projeto.modelo2d = this.resumo2d(R, ctx);
    return { ok: true, projeto };
  },
  // modelo de campo 2D do projeto R → JSON (unidades no nome de cada campo)
  resumo2d(R, ctx) {
    const m = MODELOS.modelo2d.calcular(R, ctx), num = (v, k = 6) => (isFinite(v) ? +(+v).toPrecision(k) : null);
    if (!m) return null;
    const uH = (v) => num(v * 1e6);
    return {
      geometria_estimada: m.geo.estimada,
      entreferro_mm: m.lg > 0 ? num(m.lg * 1e3, 4) : null, entreferro_1d_mm: m.lgEmp > 0 ? num(m.lgEmp * 1e3, 4) : null,
      L_com_entreferro_1d_uH: m.L11emp ? uH(m.L11emp) : null,
      L_uH: m.L.map((r) => r.map(uH)),
      Llk_uH: isFinite(m.Llk) ? uH(m.Llk) : null,
      circuitos_gama: (m.G || []).map((t) => ({ enrolamento: ctx.wind[t.j].name, Lsigma_uH: uH(t.Ls), Lm_uH: uH(t.Lm), a: +t.a.toFixed(5), n_espiras: +t.n.toFixed(5) })),
      Pcu_W: num(m.Pcu), Pcu_enrolamentos_W: m.Pw.map((v) => num(v)),
      capacitancia: m.cap ? { C_propria_pF: m.cap.C.map((c) => num(c * 1e12, 4)), C_entre_pF: m.cap.Cij.map((r) => r.map((c) => (isFinite(c) ? num(c * 1e12, 4) : null))),
        C_equivalente_pF: num(m.cap.Ceq * 1e12, 4) } : null,
    };
  },

  // magnético da API → projeto do motor { ci, mi, N, arr, wires } no contexto ctx (lança erro com
  //  mensagem se algo não existe ou não confere). Usado por avaliar e pelo Abrir/carregar da tela
  projeto(ctx, mag) {
    const W = ctx.wind.length;
    if (!mag || typeof mag !== "object") throw new Error(_t("magnético ausente"));
    const ci = ctx.cores.findIndex((c) => c.n === mag.nucleo);
    if (ci < 0) throw new Error(_t("núcleo desconhecido: {0}", [mag.nucleo]));
    const mi = ctx.mats.findIndex((m) => m.n === mag.material);
    if (mi < 0) throw new Error(_t("material desconhecido: {0}", [mag.material]));
    let N = Array.isArray(mag.N) ? mag.N.map((n) => Math.round(+n)) : MODELOS.otimizador.espirasPara(ctx, Math.round(+mag.N));
    if (!N || N.length !== W || N.some((n) => !(n >= 1))) throw new Error(_t("espiras inválidas: dê N com {0} valores (um por enrolamento) ou N1 com a relação dentro da tolerância", [W]));
    const arr = mag.arranjo ? MODELOS.arranjos.interpretar(String(mag.arranjo), ctx.wind) : ctx.arrs[0] && ctx.arrs[0].arr;
    if (!arr) throw new Error(_t("arranjo inválido: {0}", [mag.arranjo]));
    if (!Array.isArray(mag.fios) || mag.fios.length !== W) throw new Error(_t("dê um fio por enrolamento ({0})", [W]));
    const wires = mag.fios.map((f, i) => this.fio(f, ctx, i));
    return { ci, mi, N, arr, wires };
  },
  // projeto do motor → magnético da API (o inverso de projeto; vai no resumo e no .json do Salvar)
  magneticoDe(R, ctx) {
    const d = R.d || R;
    return { nucleo: R.core.n, material: R.mat.n, N: d.N.slice(), arranjo: MODELOS.arranjos.rotulo(d.arr, ctx.wind), fios: d.wires.map((w) => this.descreveFio(w)) };
  },

  // descrição de fio da API → fio do motor
  fio(f, ctx, i) {
    const C = ctx.cons, nome = ctx.wind[i].name, tipo = f && (f.tipo === "esmaltado" ? "round" : f.tipo);
    const npar = Math.max(1, Math.round(+(f && f.npar) || 1));
    if (tipo === "round" && WIRES.round.some((r) => r.awg === +f.awg)) return MODELOS.fio.criar("round", { awg: +f.awg, npar }, C);
    if (tipo === "tiw" && WIRES.tiw.some((r) => r.nome === f.nome)) return MODELOS.fio.criar("tiw", { nome: f.nome, npar }, C);
    if (tipo === "litz" && WIRES.litz.some((r) => r.nome === f.nome)) return MODELOS.fio.criar("litz", { nome: f.nome, npar }, C);
    if (tipo === "foil" && +f.t_mm > 0) return MODELOS.fio.criar("foil", { t: +f.t_mm * 1e-3 }, C);
    throw new Error(_t("{0}: fio inválido ou fora da tabela: {1}", [nome, JSON.stringify(f)]));
  },
  // fio do motor → descrição da API (o inverso de fio)
  descreveFio(w) {
    if (w.kind === "foil") return { tipo: "foil", t_mm: +(w.dcu * 1e3).toFixed(4) };
    if (w.kind === "round") return { tipo: "round", awg: w.awg, npar: w.npar };
    return { tipo: w.kind, nome: w.nome, npar: w.npar };
  },

  // resultado completo do motor → JSON simples (unidades no nome de cada campo)
  resumo(R, ctx) {
    const d = R.d, W = ctx.wind.length, ce = R.ce;
    const comp = R.pcs ? MODELOS.comprimento.porEnrolamento(R, ctx.cons) : [];
    const num = (v, k = 6) => (isFinite(v) ? +(+v).toPrecision(k) : null);
    const magnetico = this.magneticoDe(R, ctx);
    // parou antes do cálculo completo (arranjo inválido, fio mais largo que o carretel)
    if (!ce) return { magnetico, viavel: false, motivos: R.reasons.slice(), alertas: [] };
    return {
      magnetico,
      viavel: R.ok, motivos: R.reasons.slice(), alertas: R.flags.slice(),
      nota: R.score !== undefined ? num(R.score, 4) : null,
      Bpk_T: num(ce.Bpk, 4), dB_T: num(ce.dB, 4), entreferro_mm: ce.gap.ok ? num(MODELOS.avaliador.entreferro(R) * 1e3, 4) : null, AL_nH: num(ce.gap.AL, 4),
      modelo: R.v1d ? "2D" : "1D",
      valores_1d: R.v1d ? { entreferro_mm: ce.gap.ok ? num(R.v1d.lg * 1e3, 4) : null, Pcu_W: num(R.v1d.Pcu), Ptot_W: num(R.v1d.Ptot), dT_C: num(R.v1d.dT, 4), Llk_uH: isFinite(R.v1d.Llk) ? num(R.v1d.Llk * 1e6) : null } : null,
      Pcu_W: num(R.Pcu), Pnucleo_W: num(R.Pcore), Ptot_W: num(R.Ptot), dT_C: num(R.dT, 4), T_operacao_C: num(ctx.op.Tamb + R.dT, 4),
      Llk_uH: R.st && isFinite(R.Llk) ? num(R.Llk * 1e6) : null, Llk_pct: isFinite(R.LlkPct) ? num(R.LlkPct, 4) : null,
      ocupacao: R.st ? num(R.fill, 4) : null, volume_cm3: num(R.Vol / 1000, 4), area_placa_cm2: num(R.Afp / 100, 4),
      placa_mm: R.fp ? { x: R.fp.x, y: R.fp.y, z: num(R.fp.z, 4), estimado: !!(R.fp.estimado || R.fp.zEstimado) } : null,
      fabricacao: R.manuf !== undefined ? num(R.manuf, 4) : null,
      enrolamentos: ctx.wind.map((wd, i) => ({
        nome: wd.name, N: d.N[i], fio: d.wires[i].label,
        Irms_A: num(R.ws.sp[i].Irms, 4), J_A_mm2: R.J ? num(R.J[i], 4) : null,
        Pcu_W: R.Pw ? num(R.Pw[i]) : null, Rdc_mohm: R.Rdc ? num(R.Rdc[i] * 1e3) : null, Fr: R.Fr ? num(R.Fr[i], 4) : null,
        camadas: R.pcs ? R.pcs.filter((p, k) => R.toks[k].w === i).reduce((a, p) => a + p.layers.length, 0) : null,
        comprimento_m: comp.length ? num(comp[i], 4) : null,
      })).slice(0, W),
    };
  },
};

// na página: window.MagAPI e mensagens de outra janela ou iframe
if (typeof window !== "undefined" && window.addEventListener) {
  window.MagAPI = MagAPI;
  window.addEventListener("message", async (e) => {
    const m = e.data;
    if (!m || typeof m !== "object" || !(["otimizar", "avaliar", "catalogo", "carregar"].includes(m.magapi))) return;
    // carregar muda a tela (e as entradas salvas no navegador): só de quem abriu esta página
    if (m.magapi === "carregar" && !(e.source && (e.source === window.opener || (window.parent !== window && e.source === window.parent)))) return;
    let r;
    try {
      if (m.magapi === "carregar") r = typeof carregaProjeto === "function" ? carregaProjeto({ ...(m.entradas || {}), magnetico: m.magnetico !== undefined ? m.magnetico : m.entradas && m.entradas.magnetico }, { base: DEF_STATE }) : { ok: false, erro: _t("tela ainda não carregada") };
      else r = m.magapi === "catalogo" ? MagAPI.catalogo(m.entradas) : m.magapi === "avaliar" ? MagAPI.avaliar(m.entradas, m.magnetico, m.opcoes) : await MagAPI.otimizar(m.entradas, m.opcoes || {});
    }
    catch (err) { r = { ok: false, erro: String((err && err.message) || err) }; }
    (e.source || window).postMessage({ magapi_resposta: m.id === undefined ? null : m.id, ...r }, e.origin && e.origin !== "null" ? e.origin : "*");
  });
  // avisa quem abriu a página que a API já atende
  const quem = window.parent !== window ? window.parent : window.opener;
  if (quem) window.addEventListener("load", () => quem.postMessage({ magapi_pronto: MagAPI.versao }, "*"));
}
