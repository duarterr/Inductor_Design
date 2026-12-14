// ===================================================================
//  Projeto: entradas (o mesmo formato do .json do botão Salvar) → contexto do motor de cálculo.
//  Não usa a tela: serve à interface (js/ui/interface.js) e à API (js/api/api.js).
// ===================================================================
// cópia profunda de objetos simples (dados de entrada)
const clone = (o) => JSON.parse(JSON.stringify(o));
// número formatado com d casas e o separador decimal da língua ("—" quando não é um número)
const fx = (v, d = 2) => (v === undefined || v === null || !isFinite(v) ? "—" : (+v).toFixed(d).replace(".", I18N.dec()));

// núcleos, materiais e fios vêm das tabelas em js/dados (nucleos.js, materiais.js, fios.js)
const CORES = DEF_CORES;
const MATS = DEF_MATS;
const LITZ_PADRAO = WIRES.litz.map((r) => r.nome);
const FOIL_PADRAO = WIRES.foil.map((r) => r.d * 1e3);

// valores iniciais de todas as entradas (1ª abertura do app, botão Novo e o que faltar nas entradas
// da API): um exemplo pronto para calcular — flyback 60 kHz, 400 µH, primário e secundário 1:1 e
// auxiliar de alimentação — com uma busca ampla
const AWG_TAB = WIRES.round.map((r) => r.awg).filter((a) => isFinite(a));
// modelo da busca (opt.modelo): "1d" = só os modelos 1D; "1d2d" = busca 1D e os opt.n2d melhores
//  reavaliados com o modelo 2D; "2d" = todos os projetos guardados da busca reavaliados com o 2D.
//  Arquivos antigos trazem opt.m2d (true/false) no lugar: false vira "1d", salvo modelo explícito "2d"
function modeloBusca(o) {
  const m = o.modelo;
  if ((o.m2d === false || o.m2d === "false") && m !== "2d" && m !== "1d") return "1d";
  return m === "1d" || m === "2d" ? m : "1d2d";
}
const DEF_STATE = {
  op: { f: 60, L: 400, T: 100, Tcore: 90, Tamb: 25, NH: 15, fluxo: "corrente", V: 400, formaV: "quad2" },
  wind: [
    { name: "P", N: 40, ipk: 3, irms: 0.75, forma: "serra", allow: { E: 1 }, pIni: "1", pFim: "2" },
    { name: "S", N: 40, ipk: 3, irms: 1.5, forma: "serra", allow: { E: 1 }, pIni: "6", pFim: "5" },
    { name: "Aux", N: 8, ipk: 0.15, irms: 0.05, forma: "serra", allow: { E: 1 }, pIni: "4", pFim: "3" },
  ],
  tgt: { Bmax: 0.28, J: 6, dT: 50, Llk: 1, LlkReq: false, gapMax: 2.5 },
  cons: { margin: 0, ntape: 1, ttape: 0.05, nout: 1, til: 0, kpack: 0.95, bulge: 1.0, fill: "even", tfoil: 0.05, tiw: 0.2, mode: "porcao" },
  // AWG: toda a faixa da tabela de fios
  opt: { tolS: 2, tolA: 8, awgMin: AWG_TAB.length ? Math.min(...AWG_TAB) : 14, awgMax: AWG_TAB.length ? Math.max(...AWG_TAB) : 42, awgs: [], npMax: 10, ligExt: true, K: 10, modelo: "1d2d", n2d: 50, litzSel: LITZ_PADRAO.slice(), foils: FOIL_PADRAO.slice() },
  weights: { P: 1, L: 0.3, M: 0.2, V: 0.4, A: 0.3 },
  arrOff: {}, customArr: "",
  coreSel: CORES.map((c) => c.n), matSel: ["N87", "PC95"],
  info: { nome: _t("Exemplo – flyback 60 kHz, 400 µH"), projetista: "Equipe GEDRE", email: "gedre@gedre.ufsm.br", cliente: "exemplo", codigo: "EX-0001", rev: "A", obs: _t("Projeto de exemplo com os valores padrão. Troque as entradas pelas do seu projeto.") },
};
// exemplos do botão Exemplos: só o que muda em relação a DEF_STATE (o resto vem dele)
const EXEMPLOS = [
  { nome: _t("Indutor (1 enrolamento)"), o: {
    op: { f: 100, L: 100, fluxo: "corrente" },
    wind: [{ name: "L", N: 30, ipk: 2.5, irms: 2.02, forma: "tri", allow: { E: 1, L: 1 }, pIni: "1", pFim: "2" }],
    info: { nome: _t("Exemplo – indutor buck 100 kHz, 100 µH"), obs: _t("Indutor de buck em CCM: 2 A médios com 1 A de ondulação (triangular). Troque as entradas pelas do seu projeto.") },
  } },
  // flyback: o de DEF_STATE, com TIW permitido no secundário (isolação sem margem no carretel)
  { nome: _t("Flyback"), o: { wind: DEF_STATE.wind.map((w) => (w.name === "S" ? { ...w, allow: { E: 1, T: 1 } } : w)), info: DEF_STATE.info } },
  { nome: _t("Transformador"), o: {
    op: { f: 100, L: 0, fluxo: "tensao", V: 48, formaV: "quad2" },
    wind: [
      { name: "P", N: 16, ipk: 2.5, irms: 2.35, forma: "quad2", allow: { E: 1, L: 1 }, pIni: "1", pFim: "2" },
      { name: "S", N: 4, ipk: 10, irms: 9.4, forma: "quad2", allow: { E: 1, L: 1 }, pIni: "6", pFim: "5" },
    ],
    info: { nome: _t("Exemplo – transformador de ponte completa 100 kHz, 48 V → 12 V"), obs: _t("Transformador de ponte completa, ±48 V no primário, relação 4:1, sem entreferro (L = 0). Troque as entradas pelas do seu projeto.") },
  } },
];
// partes das entradas salvas no navegador e no arquivo .json (além de coreSel e matSel)
const SAVE_KEYS = ["op", "wind", "tgt", "cons", "opt", "weights", "arrOff", "customArr", "info"];

// forma da corrente de um enrolamento salvo; arquivos de antes do seletor não têm a forma e eram
// calculados como dente de serra com Irms/Ipk ≤ 1/√3 e triangular contínua acima: mantém o mesmo cálculo
function formaSalva(w) {
  if (FORMAS_CORRENTE[w.forma]) return w.forma;
  return (+w.irms || 0) <= (+w.ipk || 0) / Math.sqrt(3) ? "serra" : "tri";
}
// tira as chaves que começam com "_" (explicações do template_projeto.json) do arquivo e de cada seção
function semDoc(o) {
  const limpa = (x) => (x && typeof x === "object" && !Array.isArray(x) ? Object.fromEntries(Object.entries(x).filter(([k]) => !k.startsWith("_")).map(([k, v]) => [k, limpa(v)])) : Array.isArray(x) ? x.map(limpa) : x);
  return limpa(o);
}
// papel deduzido: enrolamento 1 = referência; os demais são "de potência" (S) ou "de sinal" (A),
// conforme a parcela de ampère-espiras eficazes em relação ao enrolamento 1 (abaixo de 10% → sinal)
function comPapeis(list) {
  const at0 = (+list[0].N || 1) * (+list[0].irms || 0) || 1e-12;
  list.forEach((w, i) => { w.role = i === 0 ? "P" : ((+w.N || 1) * (+w.irms || 0)) / at0 < 0.1 ? "A" : "S"; });
  return list;
}

// lista de AWGs disponíveis em texto: faixas e itens soltos ("22-29, 34, 37"; vírgula, ponto e vírgula
//  ou espaço separam). → { ok, lista: [inteiros em ordem, sem repetir] } ou { ok: false, erro: trecho ilegível }
function lerAWGs(txt) {
  const lista = new Set();
  for (const t of String(txt ?? "").replace(/\s*[-–]\s*/g, "-").split(/[,;\s]+/).filter(Boolean)) {
    const m = t.match(/^(\d{1,2})(?:[-–](\d{1,2}))?$/);
    if (!m) return { ok: false, erro: t };
    let a = +m[1], b = m[2] === undefined ? a : +m[2];
    if (a > b) [a, b] = [b, a];
    for (let k = a; k <= b; k++) lista.add(k);
  }
  return { ok: true, lista: [...lista].sort((x, y) => x - y) };
}
// lista de AWGs → texto curto com faixas ("22-29, 34, 37")
function formataAWGs(lista) {
  const a = [...new Set((lista || []).map(Number))].sort((x, y) => x - y), out = [];
  for (let i = 0; i < a.length; i++) {
    let j = i;
    while (j + 1 < a.length && a[j + 1] === a[j] + 1) j++;
    out.push(j > i + 1 ? a[i] + "-" + a[j] : j === i + 1 ? a[i] + ", " + a[j] : String(a[i]));
    i = j;
  }
  return out.join(", ");
}
// opt.awgs como chega (lista de inteiros, ou texto "22-29, 34, 37") → lista de inteiros; lança erro se não der
function listaAWGs(v) {
  if (v === undefined || v === null || v === "") return [];
  if (typeof v === "string") { const r = lerAWGs(v); if (!r.ok) throw new Error(_t("opt.awgs inválido: “{0}”", [r.erro])); return r.lista; }
  if (!Array.isArray(v) || v.some((x) => !Number.isInteger(+x) || +x < 0 || +x > 99 || x === "" || x === null)) throw new Error(_t("opt.awgs inválido: use uma lista de inteiros, ex.: [22, 23, 24, 34, 37]"));
  return [...new Set(v.map(Number))].sort((x, y) => x - y);
}

// mensagem quando algum enrolamento não tem fio permitido que atenda J ("" se todos têm)
function fioImpossivel(ctx) {
  const msgs = [];
  let pelaLista = false;
  ctx.wind.forEach((wd) => {
    if (!wd.irms || MODELOS.fio.candidatos(wd, wd.irms, ctx).length) return;
    const O = ctx.opt, C = ctx.cons, need = (wd.irms / ctx.tgt.J);
    // a culpa é da lista de AWGs disponíveis se, sem ela, haveria fio: diz isso, em vez do descarte genérico
    if (O.awgs && O.awgs.length && MODELOS.fio.candidatos(wd, wd.irms, { ...ctx, opt: { ...O, awgs: [] } }).length) {
      const ok = MODELOS.fio.awgsPermitidos(O);
      msgs.push(ok.length
        ? _t("{0}: nenhum AWG da lista de AWGs disponíveis ({1}) atende J máx. {2} A/mm² (Irms {3} A) com até {4} fios em paralelo.", [wd.name, formataAWGs(ok), fx(ctx.tgt.J, 1), fx(wd.irms, 2), O.npMax])
        : _t("{0}: nenhum AWG da lista de AWGs disponíveis ({1}) está na tabela de fios dentro da faixa AWG {2}–{3}.", [wd.name, formataAWGs(O.awgs), O.awgMin, O.awgMax]));
      pelaLista = true;
      return;
    }
    let best = null;
    const cand = [];
    if (wd.allow.E) MODELOS.fio.awgsPermitidos(O).forEach((awg) => cand.push(MODELOS.fio.criar("round", { awg, npar: O.npMax }, C)));
    if (wd.allow.L) WIRES.litz.forEach((r) => { if ((O.litzSel || []).includes(r.nome)) cand.push(MODELOS.fio.criar("litz", { nome: r.nome, npar: 2 }, C)); });
    if (wd.allow.T) WIRES.tiw.forEach((r) => cand.push(MODELOS.fio.criar("tiw", { nome: r.nome, npar: O.npMax }, C)));
    cand.forEach((w) => { if (!best || w.Acu > best.Acu) best = w; });
    msgs.push(_t("{0}: Irms {1} A com J {2} A/mm² exige {3} mm² de cobre, mas o maior fio permitido ", [wd.name, fx(wd.irms, 2), fx(ctx.tgt.J, 1), fx(need, 2)]) +
      (best ? _t("({0}) tem {1} mm²", [best.label, fx(best.Acu * 1e6, 2)]) : _t("não existe (nenhum tipo de fio marcado)")) + ".");
  });
  return msgs.length ? _t("Nenhum fio permitido atende a densidade de corrente. ") + msgs.join(" ") +
    (pelaLista ? _t(" Acrescente AWGs mais grossos em “AWGs disponíveis”, aumente “Paralelo máx.” ou J máx., ou habilite litz/folha no enrolamento.")
      : _t(" Em Otimização, diminua “AWG mín.” ou aumente “Paralelo máx.”; ou habilite litz/folha no enrolamento; ou aumente J máx.")) : "";
}

const Projeto = {
  // acrescenta às tabelas os núcleos, materiais e fios de extras que ainda não existem (pelo nome)
  incorporaExtras(x) {
    (x.cores || []).forEach((c) => { if (c && c.n && !CORES.some((k) => k.n === c.n)) CORES.push({ ...c, user: true }); });
    (x.mats || []).map(Tabelas.material).forEach((m) => { if (m && !MATS.some((k) => k.n === m.n)) MATS.push({ ...m, user: true }); });
    (x.fios || []).forEach((r) => { const L = r && WIRES[r.tipo]; if (L && !L.some((k) => k.nome === r.nome)) { const { tipo, ...w } = r; L.push({ ...w, user: true }); } });
  },

  // entradas o (de um .json ou da API) sobre a base (o estado atual da tela, ou DEF_STATE),
  //  completando o que faltar e descartando núcleos, materiais e litz que não existem mais.
  //  Devolve um estado novo { op, wind, tgt, cons, opt, weights, arrOff, customArr, info,
  //  coreSel: Set, matSel: Set }, ou null se não houver enrolamentos.
  normalizar(o, base = DEF_STATE) {
    if (!o || !Array.isArray(o.wind) || !o.wind.length) return null;
    o = semDoc(o);
    const st = {};
    SAVE_KEYS.forEach((k) => {
      const b = base[k];
      st[k] = o[k] === undefined ? clone(b) : typeof b === "object" && !Array.isArray(b) && b ? { ...clone(b), ...o[k] } : o[k];
    });
    st.wind = o.wind.map((w) => ({ name: w.name, N: w.N, ipk: w.ipk ?? 0, irms: w.irms ?? 0, forma: formaSalva(w), allow: w.allow || { E: 1 }, pIni: w.pIni || "", pFim: w.pFim || "" }));
    delete st.op.Ilim; delete st.tgt.Blim;
    // pesos de 0 a 1 (arquivos antigos iam até 2; só a proporção conta, então divide pelo maior)
    const wmax = Math.max(0, ...Object.values(st.weights).map(Number).filter(isFinite));
    if (wmax > 1) Object.keys(st.weights).forEach((k) => (st.weights[k] = +st.weights[k] / wmax));
    st.coreSel = new Set((o.coreSel || [...base.coreSel]).filter((n) => CORES.some((c) => c.n === n)));
    st.matSel = new Set((o.matSel || [...base.matSel]).filter((n) => MATS.some((m) => m.n === n)));
    if (!st.coreSel.size) st.coreSel = new Set(CORES.map((c) => c.n));
    if (!st.matSel.size) st.matSel = new Set(MATS.slice(0, 2).map((m) => m.n));
    // lista de AWGs disponíveis: arquivo (ou entradas da API) sem o campo = toda a faixa, como antes;
    //  não herda a lista da tela. Lista ilegível: erro com mensagem
    st.opt.awgs = o.opt && o.opt.awgs !== undefined ? listaAWGs(o.opt.awgs) : [];
    if (!Array.isArray(st.opt.litzSel)) st.opt.litzSel = LITZ_PADRAO.slice();
    st.opt.litzSel = st.opt.litzSel.filter((n) => WIRES.litz.some((r) => r.nome === n));
    if (typeof st.opt.foils === "string") st.opt.foils = st.opt.foils.split(/[,;\s]+/).map((t) => parseFloat(t.replace(",", "."))).filter((v) => v > 0);
    if (!Array.isArray(st.opt.foils)) st.opt.foils = FOIL_PADRAO.slice();
    st.opt.foils = st.opt.foils.map(Number).filter((t) => WIRES.foil.some((r) => Math.abs(r.d * 1e3 - t) < 1e-6));
    return st;
  },

  // contexto para o motor (unidades SI, papéis, espectros, arranjos, seleção) a partir do estado
  contexto(S) {
    const op = { f: S.op.f * 1e3, L: (+S.op.L || 0) * 1e-6, T: +S.op.T, Tcore: +S.op.Tcore, Tamb: isFinite(+S.op.Tamb) && S.op.Tamb !== "" ? +S.op.Tamb : 25, fluxo: S.op.fluxo === "tensao" ? "tensao" : "corrente", V: +S.op.V || 0, formaV: S.op.formaV === "pulso" ? "pulso" : "quad2" };
    const NH = Math.max(1, Math.min(40, Math.round(S.op.NH || 15)));
    // N informado vale só como relação (aceita frações, ex.: 36 : 10 : 2,5); as espiras do projeto saem inteiras
    const wind = S.wind.map((w) => ({ ...w, N: +w.N > 0 ? +w.N : 1, ipk: +w.ipk || 0, irms: +w.irms || 0 }));
    comPapeis(wind);
    const spec = wind.map((w) => MODELOS.formaOnda.espectro(w, NH));
    const rho = MODELOS.cobre.resistividade(op.T);
    const c = S.cons;
    const cons = { margin: c.margin * 1e-3, ntape: +c.ntape, ttape: c.ttape * 1e-3, nout: +c.nout, til: c.til * 1e-3, kpack: +c.kpack, bulge: +c.bulge, fill: c.fill, tfoil: c.tfoil * 1e-3, tiw: c.tiw * 1e-3, mode: c.mode };
    const o = S.opt;
    const foils = (Array.isArray(o.foils) ? o.foils : []).map((v) => +v * 1e-3).filter((v) => v > 0);
    const ctx = {
      cores: CORES, mats: MATS, wind, op, spec, rho, delta1: MODELOS.cobre.profundidadePelicular(rho, op.f), cons,
      tgt: { ...S.tgt, LlkReq: !!S.tgt.LlkReq },
      opt: { tolS: +o.tolS, tolA: +o.tolA, awgMin: +o.awgMin, awgMax: +o.awgMax, awgs: (o.awgs || []).map(Number), npMax: Math.max(1, +o.npMax), ligExt: !!o.ligExt, K: Math.max(2, +o.K), modelo: modeloBusca(o), m2d: modeloBusca(o) !== "1d", n2d: modeloBusca(o) === "2d" ? Infinity : Math.max(0, Math.floor(+o.n2d) || 0), litzSel: (o.litzSel || []).slice(), foils },
      weights: S.weights,
    };
    ctx.mag = MODELOS.formaOnda.referenciaMagnetica(wind, spec, op);
    ctx.atrasos = MODELOS.formaOnda.atrasosAlternados(wind, spec, op);
    const auto = MODELOS.arranjos.automaticos(wind, !!o.ligExt).filter((a) => !S.arrOff[a.label]);
    const custom = (S.customArr || "").split("\n").map((l) => l.trim()).filter(Boolean).map((l) => { const a = MODELOS.arranjos.interpretar(l, wind); return a ? { arr: a, label: MODELOS.arranjos.rotulo(a, wind) } : null; }).filter(Boolean);
    ctx.arrs = [...auto, ...custom];
    ctx.selCores = CORES.map((c, i) => (S.coreSel.has(c.n) ? i : -1)).filter((i) => i >= 0);
    ctx.selMats = MATS.map((m, i) => (S.matSel.has(m.n) ? i : -1)).filter((i) => i >= 0);
    return ctx;
  },
};
