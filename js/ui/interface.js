// ===================================================================
//  Interface
// ===================================================================
const $ = (s, r = document) => r.querySelector(s);
// cor de cada enrolamento (na ordem da lista) e de cada família de núcleo nos gráficos
const COLORS = ["#c2410c", "#1d4ed8", "#15803d", "#7c3aed", "#be185d", "#0e7490"];
const FAMC = { PQ: "#c2410c", RM: "#7c3aed", EFD: "#0e7490", ETD: "#1d4ed8", E: "#15803d", ATQ: "#b45309" };
// escapa texto para inserir em HTML/SVG
const esc = (t) => String(t).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
// cria um elemento: h("div", { class, onclick, html, ... }, filhos...)
//  atributos on* viram eventos; "html" define o innerHTML; filhos podem ser texto ou elementos
function h(tag, attrs = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (k === "class") e.className = v;
    else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (k === "html") e.innerHTML = v;
    else if (v !== false && v !== null && v !== undefined) e.setAttribute(k, v === true ? "" : v);
  }
  kids.flat().forEach((c) => { if (c !== null && c !== undefined && c !== false) e.append(c.nodeType ? c : document.createTextNode(c)); });
  return e;
}
// leitura e gravação em localStorage (JSON), sem erro quando o navegador bloqueia o armazenamento
const store = {
  get(k) { try { const v = localStorage.getItem(k); return v ? JSON.parse(v) : null; } catch (e) { return null; } },
  set(k, v) { try { localStorage.setItem(k, JSON.stringify(v)); } catch (e) { } },
};

// ---------------- estado (salvo automaticamente neste navegador)
// valores iniciais: DEF_STATE (js/api/projeto.js)
const S = {
  op: clone(DEF_STATE.op), wind: clone(DEF_STATE.wind), tgt: clone(DEF_STATE.tgt), cons: clone(DEF_STATE.cons), opt: clone(DEF_STATE.opt),
  weights: clone(DEF_STATE.weights), arrOff: {}, customArr: "", info: clone(DEF_STATE.info),
  coreSel: new Set(DEF_STATE.coreSel), matSel: new Set(DEF_STATE.matSel),
  res: [], why: {}, cur: null, compare: [], sortKey: "score", sortDir: 1, filter: "",
};
let optRunning = false, optCancelRequested = false, compareOpen = false;
// estado salvável, em forma de JSON (conjuntos viram listas)
function snapshot() {
  const o = {};
  SAVE_KEYS.forEach((k) => (o[k] = S[k]));
  o.coreSel = [...S.coreSel]; o.matSel = [...S.matSel];
  return o;
}
// aplica um estado salvo (do navegador ou de um .json) sobre as entradas atuais,
// completando com os valores padrão o que faltar e descartando núcleos/materiais/litz que não existem mais
function applySnap(o) {
  let st;
  try { st = Projeto.normalizar(o, S); } catch (e) { return false; }
  if (!st) return false;
  Object.assign(S, st);
  return true;
}
// salva as entradas no navegador 0,4 s depois da última edição
let saveT = null;
function autosave() { clearTimeout(saveT); saveT = setTimeout(() => store.set("magd_state", snapshot()), 400); }
// botão Novo: volta todas as entradas ao exemplo padrão e limpa os resultados
function resetAll() {
  ["op", "wind", "tgt", "cons", "opt", "weights", "arrOff", "customArr", "info"].forEach((k) => (S[k] = clone(DEF_STATE[k])));
  S.coreSel = new Set(CORES.map((c) => c.n)); // todos, inclusive os acrescentados na aba Tabelas
  S.matSel = new Set(DEF_STATE.matSel);
  S.res = []; S.cur = null; S.compare = []; compareOpen = false; S.why = {}; S.semFio = "";
  renderInputs(); renderResults(); renderDetail(); autosave();
}
// botão Exemplos: menu com os projetos de EXEMPLOS (js/api/projeto.js); escolher um troca todas as entradas
function menuExemplos(e) {
  e.stopPropagation();
  const ant = $(".menu-ex");
  if (ant) { ant.remove(); return; }
  const m = h("div", { class: "menu-ex" });
  EXEMPLOS.forEach((ex) => {
    const b = h("button", {}, ex.nome);
    b.addEventListener("click", () => { m.remove(); carregaExemplo(ex); });
    m.append(b);
  });
  e.currentTarget.parentElement.append(m);
  const fecha = (ev) => { if (!m.contains(ev.target)) { m.remove(); document.removeEventListener("click", fecha); } };
  document.addEventListener("click", fecha);
}
function carregaExemplo(ex) {
  const st = Projeto.normalizar(ex.o, DEF_STATE);
  if (!st) return;
  Object.assign(S, st);
  S.coreSel = new Set(CORES.map((c) => c.n)); // todos os núcleos
  S.info = { ...defInfo(), ...clone(DEF_STATE.info), ...(ex.o.info || {}) };
  S.res = []; S.cur = null; S.compare = []; compareOpen = false; S.why = {}; S.semFio = "";
  renderInputs(); renderResults(); renderDetail(); autosave();
  status(_t("Exemplo \"{0}\" carregado.", [ex.nome]));
}
// botão Salvar: baixa as entradas como .json (nome = nome do projeto)
function saveFile() {
  const name = (prompt_name() || "projeto_magnetico") + ".json";
  // leva junto os núcleos, materiais e fios acrescentados na aba Tabelas (o projeto pode usá-los)
  const o = { ...snapshot(), extras: extrasAtuais() };
  // com um projeto selecionado, grava também o magnético dele: Abrir mostra exatamente esse projeto
  if (S.cur && S.ctx && S.cur.d && S.cur.d.N.length === S.wind.length) o.magnetico = MagAPI.magneticoDe(S.cur, S.ctx);
  const blob = new Blob([JSON.stringify(o, null, 1)], { type: "application/json" });
  const a = h("a", { href: URL.createObjectURL(blob), download: name });
  document.body.append(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500);
}
// nome do projeto limpo para usar em nome de arquivo
function prompt_name() { return ((S.info && S.info.nome) || "").trim().replace(/[^\w\-. ]+/g, "_"); }
// botão Abrir: lê um .json salvo e aplica as entradas
function openFile(file) {
  const r = new FileReader();
  r.onload = () => {
    let o;
    try { o = JSON.parse(String(r.result).replace(/^﻿/, "")); } catch (e) { status(_t("Arquivo inválido.")); return; }
    carregaProjeto(o, { nome: file.name.replace(/\.json$/i, ""), arquivo: file.name });
  };
  r.readAsText(file);
}
// aplica um projeto (o .json do Salvar, ou entradas + magnetico vindos da API) na tela.
//  Sem "magnetico": só as entradas, como sempre. Com "magnetico": avalia esse projeto pelo mesmo
//  caminho de MagAPI.avaliar (sem busca) e o mostra como único resultado, selecionado.
//  op.base: de onde vem o que faltar nas entradas (padrão: a tela atual; a API usa DEF_STATE)
//  Devolve { ok, erro?, projeto? } (projeto = resumo da API) e escreve o resultado no status
function carregaProjeto(o, op = {}) {
  if (!o || typeof o !== "object") { status(_t("Arquivo inválido.")); return { ok: false, erro: _t("Arquivo inválido.") }; }
  let st;
  try { st = Projeto.normalizar(o, op.base || S); } catch (e) { status(String(e.message || e)); return { ok: false, erro: String(e.message || e) }; }
  if (!st) { status(_t("Arquivo inválido.")); return { ok: false, erro: _t("entradas sem enrolamentos (wind)") }; }
  if (o.extras) incorporaExtras(semDoc(o.extras));
  // de novo, já com os núcleos, materiais e fios acrescentados (a seleção pode citá-los)
  Object.assign(S, Projeto.normalizar(o, op.base || S));
  S.info = { ...defInfo(), ...semDoc(o.info || {}) };
  if (!S.info.nome && op.nome) S.info.nome = op.nome;
  S.res = []; S.cur = null; S.compare = []; compareOpen = false; S.why = {}; S.nearMode = false; S.semFio = "";
  const nome = op.arquivo || S.info.nome || "";
  let r = { ok: true }, msg = op.arquivo ? _t("Projeto \"{0}\" aberto.", [op.arquivo]) : _t("Projeto carregado.");
  if (o.magnetico) {
    try {
      const ctx = buildCtx();
      const R = MODELOS.classificador.classificar([MagAPI.projeto(ctx, semDoc(o.magnetico))], ctx, true)[0];
      // parou antes do cálculo completo (arranjo que não cabe, fio mais largo que o carretel)
      if (!R || !R.ce || !R.pcs) throw new Error(R && R.reasons.length ? R.reasons.join("; ") : _t("o projeto não pôde ser montado"));
      if (ctx.opt.m2d) MODELOS.modelo2d.aplicar(R, ctx);
      S.ctx = ctx; S.res = [R]; S.cur = R; S.why = {};
      r.projeto = MagAPI.resumo(R, ctx);
      const desc = R.core.n + " · " + R.mat.n + " · N " + R.d.N.join(" : ");
      msg = R.ok ? _t("{0}: magnético {1} aberto, sem busca.", [nome, desc]) : _t("{0}: magnético {1} aberto, mas inviável: {2}", [nome, desc, R.reasons.join("; ")]);
    } catch (e) {
      r = { ok: false, erro: String((e && e.message) || e) };
      msg = _t("{0}: entradas aplicadas, mas o magnético não pôde ser avaliado: {1}", [nome, r.erro]);
    }
  }
  renderInputs(); renderResults(); renderDetail(); autosave();
  status(msg);
  if (!r.ok) $("#detail").prepend(h("div", { class: "bad" }, msg));
  return r;
}

// ---------------- contexto para o motor (js/api/projeto.js)
function buildCtx() { return Projeto.contexto(S); }

// ---------------- entradas

// caixa numérica ligada a obj[key]; opts.on é chamado a cada edição
function num(obj, key, opts = {}) {
  return h("input", {
    type: "number", step: opts.step || "any", value: obj[key], class: opts.cls || "", title: opts.title || "",
    oninput: (e) => { obj[key] = e.target.value === "" ? "" : +e.target.value; if (opts.on) opts.on(); }
  });
}
// "AWGs disponíveis": lista de esmaltados em estoque, com faixas e itens soltos ("22-29, 34, 37").
//  Vazio = toda a faixa AWG mín.–máx. Embaixo, a lista que a busca vai usar de fato (ou o erro de leitura)
function campoAWGs() {
  const inp = h("input", {
    type: "text", class: "awgs", value: formataAWGs(S.opt.awgs || []), placeholder: _t("vazio = toda a faixa AWG mín.–máx."),
    oninput: (e) => { const r = lerAWGs(e.target.value); if (r.ok) S.opt.awgs = r.lista; mostraAWGs(r); },
  });
  const box = h("div", {},
    h("label", { class: "fld awgf", title: _t("Só os esmaltados destes AWGs entram na busca (litz, TIW e folha não mudam). Faixas e itens soltos separados por vírgula, ex.: 22-29, 34, 37. Vale a parte da lista que está dentro de AWG mín.–máx. Vazio = toda a faixa.") }, h("span", { class: "fl" }, _t("AWGs disponíveis")), inp),
    h("div", { class: "awg-info muted", id: "awgInfo" }));
  setTimeout(() => mostraAWGs(lerAWGs(inp.value)), 0);
  return box;
}
function mostraAWGs(r) {
  const el = $("#awgInfo");
  if (!el) return;
  if (!r || r.ok === undefined) r = { ok: true, lista: S.opt.awgs || [] };
  el.classList.toggle("bad", !r.ok);
  if (!r.ok) { el.textContent = _t("Não consegui ler “{0}”: use números e faixas, ex.: 22-29, 34, 37", [r.erro]); return; }
  if (!r.lista.length) { el.textContent = ""; return; }
  const usa = MODELOS.fio.awgsPermitidos({ ...S.opt, awgMin: +S.opt.awgMin, awgMax: +S.opt.awgMax, awgs: r.lista });
  const fora = r.lista.filter((a) => !usa.includes(a));
  el.textContent = (usa.length ? _t("Usa AWG {0}", [formataAWGs(usa)]) : _t("Nenhum AWG da lista está na tabela de fios dentro de AWG mín.–máx.")) +
    (fora.length && usa.length ? _t(" (fora da faixa ou da tabela: {0})", [formataAWGs(fora)]) : "");
}
// campo com rótulo, caixa e unidade; tip vira o tooltip
function field(label, input, unit, tip) {
  // caixa numérica sem unidade ganha a coluna de unidade vazia, para ficar alinhada com as demais
  const comUn = unit || (input.tagName === "INPUT" && input.type === "number");
  // rótulo com "/" pode quebrar depois da barra (espaço de largura zero), em vez de no meio da palavra
  const rot = typeof label === "string" ? label.replace(/\//g, "/\u200b") : label;
  return h("label", { class: "fld", title: tip || "" }, h("span", { class: "fl" }, rot), input, comUn ? h("span", { class: "un" }, unit || "") : null);
}
// caixa de marcar ligada a obj[key] (verdadeiro/falso)
function chk(obj, key, label, on) {
  return h("label", { class: "chk" }, h("input", { type: "checkbox", checked: !!obj[key], onchange: (e) => { obj[key] = e.target.checked; on && on(); } }), label);
}
// lista de opções ligada a obj[key]; options = { valor: texto }
function sel(obj, key, options, on) {
  const s = h("select", { onchange: (e) => { obj[key] = e.target.value; on && on(); } });
  Object.entries(options).forEach(([v, t]) => s.append(h("option", { value: v, selected: String(obj[key]) === v }, t)));
  return s;
}
// card recolhível da coluna de entradas (details/summary)
function section(title, open, ...kids) {
  return h("details", { class: "sec", open }, h("summary", {}, title), h("div", { class: "secb" }, ...kids));
}

// desabilita um campo (e o que estiver dentro dele) quando não se aplica, dizendo o motivo no tooltip
function offIf(el, cond, motivo) {
  if (!cond) return el;
  el.classList.add("off");
  el.title = motivo;
  el.querySelectorAll("input,select,textarea,button").forEach((i) => (i.disabled = true));
  return el;
}
const SO_UM = _t("Não se aplica com um enrolamento só (sem relação de espiras nem dispersão entre enrolamentos).");
// botões "todos" / "nenhum" de uma lista de seleção
const todosNenhum = (todos, nenhum) => [
  h("button", { class: "lk", title: _t("Marca todos os itens desta lista."), onclick: () => { todos(); renderInputs(); } }, _t("todos")),
  h("button", { class: "lk", title: _t("Desmarca todos os itens desta lista."), onclick: () => { nenhum(); renderInputs(); } }, _t("nenhum")),
];
// desenha a coluna de entradas inteira a partir do estado S (chamado quando algo estrutural muda,
// como acrescentar ou remover um enrolamento)
function renderInputs() {
  S.opt.modelo = modeloBusca(S.opt);
  const box = $("#inputs");
  box.innerHTML = "";
  const soUm = S.wind.length < 2;
  box.append(infoSection());
  // operação
  box.append(section(_t("Operação (pior caso)"), true,
    h("div", { class: "g2" },
      field("fs", num(S.op, "f", { on: updWave }), "kHz"),
      field(_t("L (enr. 1)"), num(S.op, "L"), "µH", S.op.fluxo === "tensao" ? _t("Indutância magnetizante vista do enrolamento 1. 0 = núcleo sem entreferro.") : _t("Indutância magnetizante vista do enrolamento 1")),
      field(_t("T ambiente"), num(S.op, "Tamb"), "°C", _t("Ar em volta do componente: a única temperatura de entrada. A do cobre e a do núcleo, que mudam as perdas, saem por iteração em cada projeto (perdas → ΔT → perdas), e o ΔT é contado a partir dela.")),
      field(_t("Harmônicos"), num(S.op, "NH", { step: 1 }), "nº"),
      field(_t("Fluxo"), sel(S.op, "fluxo", { corrente: _t("pela corrente"), tensao: _t("pela tensão") }, renderInputs), "",
        _t("Fluxo no núcleo. Pela corrente do enr. 1: indutor, flyback, indutor ressonante (B = L·i/(N·Ae)). Pela tensão do enr. 1: transformador — forward, ponte, LLC, DAB, push-pull (ΔB = volts·segundo/(N·Ae)).")),
      S.op.fluxo === "tensao" ? field(_t("V (enr. 1)"), num(S.op, "V"), "V", _t("Tensão de pico aplicada no enrolamento 1.")) : null,
      S.op.fluxo === "tensao" ? field(_t("Tensão"), sel(S.op, "formaV", { quad2: _t("quadrada ±"), pulso: _t("pulso (forward)") }), "",
        _t("Quadrada ±: ponte, LLC, DAB, push-pull (±V, meio período cada). Pulso: forward, +V durante a condução da corrente do enr. 1, reset 1:1.")) : null,
    )));
  // enrolamentos
  const tb = h("div", { class: "wlist" });
  S.wind.forEach((w, i) => {
    tb.append(h("div", { class: "wbox", style: `border-left-color:${COLORS[i % COLORS.length]}` },
      // nome/espiras e Ipk/Irms em grade: rótulos e caixas alinhados em colunas; à direita, pinos e forma
      h("div", { class: "wgrid" },
        h("label", { class: "inl" }, _t("Nome")), h("span", { class: "wc" }, h("input", { type: "text", value: w.name, class: "nm", title: _t("nome (usado nos arranjos)"), oninput: (e) => { w.name = e.target.value.replace(/[\s/|,;·–*‖-]/g, "") || "W" + i; }, onchange: renderInputs })),
        offIf(h("label", { class: "inl" }, _t("Espiras")), soUm, ""), offIf(h("span", { class: "wc" }, num(w, "N")), soUm, _t("Com um enrolamento só, o cálculo acha as espiras (este valor é ignorado).")),
        h("span", { class: "wdir" },
          h("label", { class: "inl", title: _t("Pino de início (ponto) — opcional") }, _t("pinos "), h("input", { type: "text", class: "pin", value: w.pIni || "", placeholder: _t("início"), oninput: (e) => (w.pIni = e.target.value.trim()), onchange: () => S.cur && renderDetail() })),
          h("label", { class: "inl", title: _t("Pino de fim — opcional") }, "→ ", h("input", { type: "text", class: "pin", value: w.pFim || "", placeholder: _t("fim"), oninput: (e) => (w.pFim = e.target.value.trim()), onchange: () => S.cur && renderDetail() }))),
        h("label", { class: "inl" }, "Ipk"), h("span", { class: "wc" }, num(w, "ipk", { on: updWave }), h("span", { class: "inl" }, "A")),
        h("label", { class: "inl" }, "Irms"), h("span", { class: "wc" }, num(w, "irms", { on: updWave }), h("span", { class: "inl" }, "A")),
        h("span", { class: "wdir" }, h("label", { class: "inl" }, _t("Forma")), Object.assign(sel(w, "forma", FORMAS_CORRENTE, updWave), { className: "wforma" }))),
      // remover: canto superior direito do card (o 1º enrolamento, referência, não sai)
      i > 0 ? h("button", { class: "x wdel", title: _t("Remover o enrolamento {0}", [w.name]), onclick: () => { S.wind.splice(i, 1); renderInputs(); } }, "×") : null,
      h("div", { class: "wr" },
        h("span", { class: "irms", id: "irms" + i }, ""),
        h("span", { class: "wdir" }, h("button", { class: "sm wave-btn", type: "button", title: _t("Ver dois períodos de fsw com a forma deduzida de Ipk e Irms"), onclick: () => abrirOndaCorrente(i) }, _t("Visualizar")))),
      h("div", { class: "wr" },
        h("span", { class: "inl" }, _t("Fios:")),
        ...[["E", _t("esmaltado")], ["T", "TIW"], ["L", "litz"], ["F", _t("folha")]].map(([k, t]) =>
          h("label", { class: "tg" + (w.allow[k] ? " on" : "") }, h("input", { type: "checkbox", checked: !!w.allow[k], onchange: (e) => { w.allow[k] = e.target.checked ? 1 : 0; e.target.parentNode.classList.toggle("on", e.target.checked); } }), t)))));
  });
  box.append(section(_t("Enrolamentos"), true, tb,
    h("div", { class: "row" },
      h("button", { class: "sm", onclick: () => { S.wind.push({ name: "S" + S.wind.length, N: 10, ipk: 1, irms: 0.5, forma: "serra", allow: { E: 1 }, pIni: "", pFim: "" }); renderInputs(); } }, _t("+ enrolamento")),
      h("span", { class: "muted" }, _t("O 1º enrolamento é a referência: L é vista dele, e o fluxo vem da corrente ou da tensão dele, conforme “Fluxo”. Ipk, Irms e Forma definem a corrente de cada enrolamento; a condução e o nível CC saem de Irms/Ipk. As espiras valem só como relação entre enrolamentos: o cálculo varia as do 1º de N mín. (B pico máx.) até o limite do entreferro ou da janela, e as dos demais seguem a relação, dentro da tolerância (com um enrolamento só, são ignoradas).")))));
  // metas
  box.append(section(_t("Metas e limites"), true,
    h("div", { class: "g2" },
      field(_t("B pico máx."), num(S.tgt, "Bmax"), "T"),
      field(_t("J máx."), num(S.tgt, "J"), "A/mm²"),
      field(_t("ΔT máx."), num(S.tgt, "dT"), "°C"),
      offIf(field(_t("Dispersão alvo"), num(S.tgt, "Llk"), "% L"), soUm, SO_UM),
      field(_t("Entreferro máx."), num(S.tgt, "gapMax"), "mm")),
    offIf(chk(S.tgt, "LlkReq", _t("Exigir dispersão ≤ alvo (senão só penaliza)")), soUm, SO_UM)));
  // construção
  box.append(section(_t("Construção"), false,
    h("div", { class: "g2" },
      field(_t("Margem/lado"), num(S.cons, "margin"), "mm", _t("Fita de margem para distância de escoamento; reduz a largura útil")),
      field(_t("Fita entre enr."), num(S.cons, "ntape", { step: 1 }), "×"),
      field(_t("Espessura fita"), num(S.cons, "ttape"), "mm"),
      field(_t("Fita externa"), num(S.cons, "nout", { step: 1 }), "×"),
      field(_t("Fita/camada"), num(S.cons, "til"), "mm", _t("Dentro do mesmo enrolamento (0 = sem fita)")),
      field(_t("Empacot. axial"), num(S.cons, "kpack"), "–", _t("Fração da largura útil efetivamente ocupada por espiras")),
      field(_t("Abaulamento"), num(S.cons, "bulge"), "×", _t("Multiplica a altura radial dos enrolamentos")),
      field(_t("Isol. folha"), num(S.cons, "tfoil"), "mm")),
    h("div", { class: "g1" },
      field(_t("Camadas"), sel(S.cons, "fill", { even: _t("espiras distribuídas"), full: _t("cheias + parcial") }), ""),
      offIf(field(_t("Modelo de Fr"), sel(S.cons, "mode", { porcao: _t("Dowell por porção"), bal: _t("1D com equilíbrio de A·esp") }), ""), S.op.fluxo !== "tensao" && S.wind.length > 1,
        _t("Fluxo pela corrente com 2+ enrolamentos (flyback, indutor acoplado): os enrolamentos conduzem alternadamente e as perdas usam o campo de todos eles em cada camada.")))));

  // núcleos, materiais e fios que o otimizador pode usar
  box.append(section(_t("Núcleos, materiais e fios"), true,
    h("div", { class: "sub" }, _t("Núcleos "),
      ...todosNenhum(() => CORES.forEach((c) => S.coreSel.add(c.n)), () => S.coreSel.clear()),
      ...[...new Set(CORES.map((c) => c.fam))].map((f) => h("button", { class: "lk", onclick: () => { const on = CORES.filter((c) => c.fam === f).every((c) => S.coreSel.has(c.n)); CORES.filter((c) => c.fam === f).forEach((c) => (on ? S.coreSel.delete(c.n) : S.coreSel.add(c.n))); renderInputs(); } }, f))),
    h("div", { class: "chips" }, ...CORES.map((c) => h("label", { class: "chip" + (S.coreSel.has(c.n) ? " on" : "") },
      h("input", { type: "checkbox", checked: S.coreSel.has(c.n), onchange: (e) => { e.target.checked ? S.coreSel.add(c.n) : S.coreSel.delete(c.n); e.target.parentNode.classList.toggle("on", e.target.checked); } }), c.n))),
    h("div", { class: "sub" }, _t("Materiais "), ...todosNenhum(() => (S.matSel = new Set(MATS.map((m) => m.n))), () => S.matSel.clear())),
    h("div", { class: "chips" }, ...MATS.map((m) => h("label", { class: "chip" + (S.matSel.has(m.n) ? " on" : "") },
      h("input", { type: "checkbox", checked: S.matSel.has(m.n), onchange: (e) => { e.target.checked ? S.matSel.add(m.n) : S.matSel.delete(m.n); e.target.parentNode.classList.toggle("on", e.target.checked); } }), m.n))),
    h("div", { class: "sub" }, _t("Esmaltados e TIW")),
    h("div", { class: "g2" },
      field(_t("AWG mín."), num(S.opt, "awgMin", { step: 1, on: mostraAWGs }), ""),
      field(_t("AWG máx."), num(S.opt, "awgMax", { step: 1, on: mostraAWGs }), ""),
    ),
    campoAWGs(),
    h("div", { class: "g2 g2-seg" }, field(_t("Paralelo máx."), num(S.opt, "npMax", { step: 1 }), "")),
    h("div", { class: "sub" }, _t("Litz comerciais "), ...todosNenhum(() => (S.opt.litzSel = WIRES.litz.map((r) => r.nome)), () => (S.opt.litzSel = []))),
    h("div", { class: "chips" }, ...WIRES.litz.map((r) => h("label", { class: "chip" + (S.opt.litzSel.includes(r.nome) ? " on" : ""), title: _t("{0} fios AWG{1}, Ø {2} mm — {3}", [r.n, r.awg, fx(r.dout * 1e3, 2), r.src]) },
      h("input", { type: "checkbox", checked: S.opt.litzSel.includes(r.nome), onchange: (e) => { const a = S.opt.litzSel.filter((x) => x !== r.nome); if (e.target.checked) a.push(r.nome); S.opt.litzSel = a; e.target.parentNode.classList.toggle("on", e.target.checked); autosave(); } }), r.nome))),
    h("div", { class: "sub", title: _t("Folhas de cobre que o otimizador testa nos enrolamentos com \"folha\" marcado. A largura é a do carretel menos as margens; entre voltas vai a isolação de folha (Construção).") }, _t("Folhas de cobre")),
    h("div", { class: "sub" }, _t("Espessuras de folhas de cobre "), ...todosNenhum(() => { S.opt.foils = WIRES.foil.map((r) => r.d * 1e3); renderInputs(); }, () => { S.opt.foils = []; renderInputs(); })),
    h("div", { class: "chips" }, ...WIRES.foil.map((r) => { const t = r.d * 1e3, on = S.opt.foils.some((x) => Math.abs(x - t) < 1e-6); return h("label", { class: "chip" + (on ? " on" : ""), title: _t("Espessura de cobre; isolamento entre voltas definido na construção") }, h("input", { type: "checkbox", checked: on, onchange: (e) => { S.opt.foils = S.opt.foils.filter((x) => Math.abs(x - t) >= 1e-6); if (e.target.checked) S.opt.foils.push(t); e.target.parentNode.classList.toggle("on", e.target.checked); autosave(); } }), r.nome); })),
  ));
  // otimização
  const autoL = MODELOS.arranjos.automaticos(comPapeis(S.wind.map((w) => ({ ...w }))), !!S.opt.ligExt);
  box.append(section(_t("Otimização"), true,
    h("div", { class: "g2" },
      offIf(field(_t("Tol. N principais"), num(S.opt, "tolS"), "%", _t("Desvio máximo da relação de espiras N1/N dos enrolamentos principais (de potência: 10% ou mais dos ampère-espiras do 1º)")), soUm, SO_UM),
      offIf(field(_t("Tol. N auxiliares"), num(S.opt, "tolA"), "%", _t("Desvio máximo da relação de espiras N1/N dos enrolamentos auxiliares (menos de 10% dos ampère-espiras do 1º, como alimentação e sensoriamento). Com poucas espiras, o arredondamento pede mais folga.")), soUm, SO_UM),
      field(_t("Candidatos/enr."), num(S.opt, "K", { step: 1 }), "", _t("Fios mantidos por enrolamento após a poda de Pareto (perda × altura)")),
      field(_t("Modelo"), sel(S.opt, "modelo", { "1d": _t("Somente 1D"), "1d2d": _t("1D + refino 2D"), "2d": _t("Somente 2D") }, () => { autosave(); renderInputs(); }), "", _t("Somente 1D: perdas, ΔT, dispersão e entreferro pelos modelos 1D (rápido). 1D + refino 2D: a busca usa o 1D e os melhores (Projetos no 2D) são reavaliados com o modelo de campo 2D e a rede térmica e reordenados por eles. Somente 2D: a própria busca calcula cada combinação com o 2D e a rede térmica (muito mais lenta: minutos).")),
      offIf(field(_t("Projetos no 2D"), num(S.opt, "n2d", { step: 10 }), "", _t("Lote de projetos reavaliados com o modelo de campo 2D (Fr e perdas no cobre, dispersão, entreferro e temperatura) e reordenados por ele: primeiro os melhores da busca; depois, lote a lote, enquanto algum projeto só com o 1D tiver nota maior que o melhor do 2D (o 1D costuma dar menos perda, por não contar o espraiamento do entreferro). Assim o escolhido é o melhor também no 2D. 0 = desliga.")), S.opt.modelo !== "1d2d", _t("Só no modelo “1D + refino 2D”"))),
    h("div", { class: "sub" }, _t("Arranjos")),
    chk(S.opt, "ligExt", _t("Incluir arranjos ligados nos pinos do carretel (P/2*, P‖2)"), () => { autosave(); renderInputs(); }),
    h("div", { class: "chips" }, ...autoL.map((a) => h("label", { class: "chip" + (S.arrOff[a.label] ? "" : " on") },
      h("input", { type: "checkbox", checked: !S.arrOff[a.label], onchange: (e) => { S.arrOff[a.label] = !e.target.checked; e.target.parentNode.classList.toggle("on", e.target.checked); } }), a.label))),
    h("textarea", { rows: 2, title: _t("Arranjos extras a testar, um por linha, do carretel para fora. Use os nomes dos enrolamentos; P/2 = metade das espiras de P na porção."), placeholder: _t("Arranjos próprios, um por linha, do carretel para fora. Ex.: P/2 S Aux P/2"), oninput: (e) => (S.customArr = e.target.value) }, S.customArr),
    h("div", { class: "sub", title: TIP_NOTA }, _t("Pesos da classificação")),
    ...[["P", _t("Perdas")], ["L", _t("Dispersão")], ["M", _t("Fabricação")], ["V", _t("Volume")], ["A", _t("Área na placa")]].map(([k, t]) =>
      offIf(h("label", { class: "rng", title: TIP_PESO[k] }, h("span", {}, t), h("input", { type: "range", min: 0, max: 1, step: 0.05, value: S.weights[k], oninput: (e) => { S.weights[k] = +e.target.value; e.target.nextSibling.textContent = fx(+e.target.value, 2); }, onchange: reclassificar }), h("b", {}, fx(S.weights[k], 2))), soUm && k === "L", SO_UM))
  ));
  updWave();
}
// atualiza, embaixo de cada enrolamento, a forma de onda deduzida de Ipk e Irms
function updWave() {
  try {
    const ctx = buildCtx();
    ctx.spec.forEach((s, i) => {
      const c = $("#irms" + i), v = s.wv;
      if (!c) return;
      const bad = +S.wind[i].irms > +S.wind[i].ipk;
      c.innerHTML = bad ? `<span class="warn">Irms > Ipk</span>` : !v.ok ? `<span class="warn">${esc(_t("Irms incompatível com {0}", [FORMAS_CORRENTE[v.forma]]))}</span>` : descreverOnda(v);
    });
    autosave();
  } catch (e) { }
}

// resumo da forma deduzida (linha embaixo de cada enrolamento)
function descreverOnda(v) {
  const c = _t("condução {0}%", [fx(v.d * 100, 0)]), cc = _t("cc {0} A", [fx(v.Idc, 3)]);
  switch (v.mode) {
    case "pulse": return _t("dente de serra · {0} · {1}", [c, cc]);
    case "tripulse": return _t("pulso triangular · {0} · {1}", [c, cc]);
    case "ccm": return _t("triangular contínua · {0} · ΔI {1} A", [cc, fx(v.dI, 3)]);
    case "serraccm": return _t("dente de serra contínuo · {0} · ΔI {1} A", [cc, fx(v.dI, 3)]);
    case "quad": return _t("quadrada · {0} · {1}", [c, cc]);
    case "quad2": return _t("quadrada ± · {0}", [c]);
    case "sen": return v.Idc > 1e-3 * v.Ipk ? _t("senoide · {0} · pico a pico {1} A", [cc, fx(v.dI, 3)]) : _t("senoide CA");
    case "msen": return _t("meia senoide · {0} · {1}", [c, cc]);
  }
  return _t("sem corrente");
}
// Popup de forma de onda: um período de chaveamento com a aproximação que o
// cálculo realmente deduz de Ipk/Irms para esse enrolamento.
function abrirOndaCorrente(i) {
  const wd = S.wind[i];
  if (!wd) return;
  const Ipk = Math.max(0, +wd.ipk || 0), Irms = Math.max(0, +wd.irms || 0);
  const wv = MODELOS.formaOnda.deduzir(Ipk, Irms, wd.forma);
  // dois períodos de fsw (t de 0 a 2, em períodos)
  const NP = 2, N = 1200, corrente = [];
  for (let j = 0; j <= N; j++) {
    const t = (j / N) * NP;
    corrente.push(MODELOS.formaOnda.amostra(wv, j === N ? 1 - 1e-9 : t - Math.floor(t)));
  }
  const pontos = [];
  for (let j = 0; j <= N; j++) pontos.push({ t: j / N, I: corrente[j] });
  const Imin = Math.min(...corrente);
  let lo = Imin < 0 ? Imin * 1.05 : wv.mode === "ccm" ? Math.max(0, Imin * 0.75) : 0, hi = Ipk > 0 ? Ipk : 1;
  if (hi <= lo) hi = lo + 1;
  const fswKHz = +S.op.f, TswUs = fswKHz > 0 ? 1000 / fswKHz : NaN;
  const Nint = 4096;
  let sumSq = 0;
  for (let j = 0; j < Nint; j++) {
    const value = MODELOS.formaOnda.amostra(wv, (j + 0.5) / Nint);
    sumSq += value * value;
  }
  const IrmsCurva = Math.sqrt(sumSq / Nint);
  let regime = "";
  if (wv.mode === "pulse" || wv.mode === "tripulse") regime = wv.d >= 0.999 ? _t("BCM (fronteira do modelo)") : _t("Pulso descontínuo (compatível com DCM)");
  else if (wv.mode === "ccm" || wv.mode === "serraccm") regime = Ipk - wv.dI <= 0.01 * Ipk ? _t("BCM (I mínimo ≈ 0)") : _t("CCM (I mínimo > 0)");
  else if (wv.mode === "zero") regime = _t("sem corrente");
  const W = 560, H = 250, L = 58, R = 18, T = 34, B = 46, pw = W - L - R, ph = H - T - B;
  const x = (j) => L + (j / N) * pw, y = (v) => T + ((hi - v) / (hi - lo)) * ph;
  const path = pontos.map((p, j) => `${j ? "L" : "M"}${(L + p.t * pw).toFixed(1)},${y(p.I).toFixed(1)}`).join(" ");
  const grid = Array.from({ length: 5 }, (_, j) => {
    const v = hi - (j / 4) * (hi - lo), yy = y(v);
    return `<line x1="${L}" y1="${yy.toFixed(1)}" x2="${W - R}" y2="${yy.toFixed(1)}" class="wave-grid"/><text x="${L - 8}" y="${(yy + 4).toFixed(1)}" text-anchor="end" class="wave-axis">${fx(v, 2)}</text>`;
  }).join("");
  // eixo x em µs a cada meio período; linhas verticais nos limites de período, marcados Tsw e 2·Tsw,
  // e a cota do 1º período acima do gráfico
  const us = (k) => (isFinite(TswUs) ? `${fx((TswUs * k) / 2, 2)} µs` : "—");
  const xt = Array.from({ length: 2 * NP + 1 }, (_, k) => {
    const xx = L + (k / (2 * NP)) * pw, lim = k % 2 === 0;
    return (lim && k > 0 ? `<line x1="${xx.toFixed(1)}" y1="${T}" x2="${xx.toFixed(1)}" y2="${H - B}" class="wave-axis-line" stroke-dasharray="4 3"/>` : "") +
      `<line x1="${xx.toFixed(1)}" y1="${H - B}" x2="${xx.toFixed(1)}" y2="${H - B + 4}" class="wave-axis-line"/>` +
      `<text x="${xx.toFixed(1)}" y="${H - B + 16}" text-anchor="${k === 0 ? "start" : k === 2 * NP ? "end" : "middle"}" class="wave-axis">${k === 0 ? "0" : us(k)}</text>` +
      (lim && k > 0 ? `<text x="${xx.toFixed(1)}" y="${H - B + 30}" text-anchor="${k === 2 * NP ? "end" : "middle"}" class="wave-label">${k === 2 ? "Tsw" : k / 2 + "·Tsw"}</text>` : "");
  }).join("");
  const x1p = L + pw / NP, ya = T - 14;
  const cota = `<line x1="${L}" y1="${ya}" x2="${x1p.toFixed(1)}" y2="${ya}" class="wave-axis-line" marker-start="url(#wseta)" marker-end="url(#wseta)"/>` +
    `<text x="${((L + x1p) / 2).toFixed(1)}" y="${ya - 4}" text-anchor="middle" class="wave-label">Tsw = ${isFinite(TswUs) ? fx(TswUs, 2) + " µs" : "—"}</text>`;
  const svg = `<svg class="wave-plot" viewBox="0 0 ${W} ${H}" role="img" aria-label="Corrente assumida em dois períodos de chaveamento">
    <defs><marker id="wseta" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,1 L9,5 L0,9 z" fill="#9ca3af"/></marker></defs>
    ${grid}${xt}${cota}<line x1="${L}" y1="${T}" x2="${L}" y2="${H - B}" class="wave-axis-line"/><line x1="${L}" y1="${H - B}" x2="${W - R}" y2="${H - B}" class="wave-axis-line"/>
    <path d="${path}" class="wave-model"/>
    <text x="15" y="${T + ph / 2}" transform="rotate(-90 15 ${T + ph / 2})" text-anchor="middle" class="wave-label">I (A)</text></svg>`;
  const shape = wv.mode === "ccm" || wv.mode === "serraccm" ? _t("{0} contínuo · I mínimo {1} A · ondulação {2} A", [wv.mode === "ccm" ? "Triangular" : _t("Dente de serra"), fx(Ipk - wv.dI, 3), fx(wv.dI, 3)])
    : descreverOnda(wv);
  const invalid = Irms > Ipk || !wv.ok;
  const dialog = h("dialog", { class: "wave-dialog", "aria-labelledby": "waveTitle" },
    h("div", { class: "wave-head" }, h("div", {}, h("b", { id: "waveTitle" }, _t("Corrente — {0} · 2 períodos de fsw", [wd.name])), h("div", { class: "muted" }, [regime, shape].filter(Boolean).join(" · "))),
      h("button", { class: "x wave-close", type: "button", title: _t("Fechar"), onclick: () => dialog.close() }, "×")),
    h("div", { class: "wave-body" },
      h("div", { class: "wave-chart", html: svg }),
      h("p", { class: "wave-values" }, _t("fsw {0} kHz · Tsw {1} µs · Ipk informado {2} A · Irms informado {3} A · Irms da curva {4} A.", [fx(fswKHz, 2), isFinite(TswUs) ? fx(TswUs, 3) : "—", fx(Ipk, 3), fx(Irms, 3), fx(IrmsCurva, 3)])),
      invalid ? h("p", { class: "wave-warning" }, Irms > Ipk ? _t("Irms é maior que Ipk; o cálculo limita a forma deduzida a Ipk até corrigir a entrada.") : _t("Irms não é compatível com {0} de pico Ipk; o cálculo usa a forma no limite.", [FORMAS_CORRENTE[wv.forma]])) : null));
  dialog.addEventListener("click", (e) => { if (e.target === dialog) dialog.close(); });
  dialog.addEventListener("close", () => dialog.remove(), { once: true });
  document.body.append(dialog);
  dialog.showModal();
}

// ---------------- otimizar
// Antes de varrer núcleos: algum fio permitido atende J em cada enrolamento? (não depende do núcleo)
async function runOpt() {
  const btn = $("#bOpt");
  if (optRunning) {
    optCancelRequested = true;
    btn.disabled = true;
    btn.textContent = _t("Cancelando…");
    btn.title = _t("Solicitação de cancelamento enviada.");
    status(_t("Cancelando cálculo…"));
    return;
  }
  optRunning = true;
  optCancelRequested = false;
  btn.disabled = false;
  btn.textContent = _t("Cancelar");
  btn.title = _t("Interrompe a busca em andamento e mantém os resultados do cálculo anterior.");
  btn.classList.add("cancel");
  try {
    const ctx = buildCtx();
    if (!ctx.selCores.length || !ctx.selMats.length || !ctx.arrs.length) { status(_t("Selecione ao menos um núcleo, um material e um arranjo.")); return; }
    const semFio = fioImpossivel(ctx);
    S.semFio = semFio;
    if (semFio) { S.res = []; S.why = {}; S.cur = null; S.compare = []; compareOpen = false; S.nearMode = false; status(semFio); renderResults(); renderDetail(); return; }
    const t0 = performance.now();
    status(_t("Calculando…"), 0);
    const r = await MODELOS.otimizador.otimizar(ctx, (fr, name, n) => { status(_t("Calculando… {0} ({1} candidatos)", [name, n]), fr); return cederVez(true); }, () => optCancelRequested);
    if (r.cancelled || optCancelRequested) { status(_t("Cálculo cancelado.")); return; }
    let list = r.list;
    status(_t("Classificando…"), 1);
    await new Promise((res) => setTimeout(res, 0));
    if (optCancelRequested) { status(_t("Cálculo cancelado.")); return; }
    // classifica todos (barato perto da busca) e mantém os MAX_RES de maior nota, mais toda a
    // fronteira de Pareto, para que nenhum ponto dela suma do gráfico por ter nota baixa
    const todos = MODELOS.classificador.classificar(list, ctx);
    S.res = limitarResultados(todos, ctx);
    // contados antes do refino: com até MAX_RES, S.res é o próprio todos e o refino tira dele os que saem
    const nTodos = todos.length, nGuard = S.res.length;
    // os melhores pelo 1D são reavaliados com o modelo de campo 2D e reordenados por ele
    let ref = null;
    const K = ctx.opt.m2d ? Math.min(ctx.opt.n2d || 0, S.res.length) : 0, todos2d = ctx.opt.modelo === "2d";
    if (K > 0) {
      ref = await MODELOS.modelo2d.refinar(S.res, ctx, K, (i, n) => status(_t("Refinando com o modelo 2D… {0} de {1}", [i, n]), i / n), () => optCancelRequested);
      if (ref.cancelado) { status(_t("Cálculo cancelado.")); return; }
    }
    S.compare = []; compareOpen = false;
    S.why = r.why; S.ctx = ctx; S.nearMode = false;
    const dt = (performance.now() - t0) / 1000;
    const nv = nTodos - (ref ? ref.fora : 0);
    status(_t("{0} projetos viáveis{1} ({2} combinações núcleo × espiras × arranjo) em {3} s.", [nv, nTodos > nGuard ? _t(" (guardados {0}: os de maior nota, os melhores de cada núcleo × material e a fronteira de Pareto)", [S.res.length]) : "", r.groups, fx(dt, 1)])
      + (todos2d ? " " + _t("Todas as combinações calculadas com o modelo 2D.") : ref ? " " + _t("Os {0} primeiros reavaliados com o modelo 2D{1}.", [ref.n + ref.fora, ref.fora ? _t("; {0} deixaram de atender os limites e saíram", [ref.fora]) : ""]) + (ref.teto ? " " + _t("O refino parou no teto de {0} projetos: abaixo deles pode haver projetos só com o 1D de nota maior.", [ref.n + ref.fora]) : "") : ""), null);
    if (!S.res.length && r.near && r.near.length) {
      S.res = MODELOS.classificador.classificar(r.near, ctx, true).sort((a, b) => a.dT - b.dT).slice(0, 60);
      S.nearMode = true;
      const T = ctx.tgt, best = S.res.reduce((m, x) => Math.min(m, x.dT), Infinity);
      status(_t("Nenhum projeto atende todas as metas. Mostrando os {0} mais próximos, que só violam {1} (menor ΔT encontrado: {2} °C; limite {3} °C). Veja os descartes abaixo do gráfico.", [S.res.length, T.LlkReq ? _t("ΔT/dispersão") : "ΔT", fx(best, 0), fx(T.dT, 0)]), null);
    }
    S.cur = S.res[0] || null;
    renderResults(); renderDetail();
    // numa coluna só, os resultados ficam abaixo das entradas: leva a página até eles
    if (window.matchMedia("(max-width:1100px)").matches) $("main").scrollIntoView({ behavior: "smooth" });
  } finally {
    optRunning = false;
    optCancelRequested = false;
    btn.disabled = false;
    btn.textContent = _t("Calcular");
    btn.title = _t("Varre núcleos, materiais, espiras, arranjos e fios e lista os projetos viáveis, do melhor (maior nota) para o pior.");
    btn.classList.remove("cancel");
  }
}
// pesos mudados: refaz a nota e a ordem dos resultados já calculados, sem refazer a busca. Com o
//  refino 2D, faz o mesmo que o Calcular: volta todos aos valores 1D, ordena com os pesos novos e
//  reavalia com o 2D os n2d primeiros (o campo 2D de cada projeto fica guardado: só os novos custam).
//  Sem isso, os reavaliados com os pesos antigos ficavam na frente (a ordem põe os do 2D primeiro)
//  e o melhor com os pesos novos podia nem aparecer no topo
let reclassRodando = false, reclassPendente = false;
async function reclassificar() {
  autosave();
  if (optRunning) return;
  if (reclassRodando) { reclassPendente = true; return; }
  reclassRodando = true;
  try { do { reclassPendente = false; await reclassificarUma(); } while (reclassPendente); }
  finally { reclassRodando = false; }
}
async function reclassificarUma() {
  if (!S.res.length || !S.ctx) return;
  const C = MODELOS.classificador, ctx = S.ctx;
  ctx.weights = clone(S.weights);
  if (S.nearMode) { C.pontuar(S.res, ctx.weights); renderResults(); renderDetail(); return; }
  const K = ctx.opt.m2d && ctx.opt.modelo !== "2d" ? Math.min(ctx.opt.n2d || 0, S.res.length) : 0;
  if (K > 0) S.res.forEach((r) => r.v1d && MODELOS.modelo2d.desfazer(r, ctx));
  C.pontuar(S.res, ctx.weights); C.ordenar(S.res);
  if (K > 0) {
    const st = $("#status").textContent;
    const ref = await MODELOS.modelo2d.refinar(S.res, ctx, K, (i, n) => status(_t("Refinando com o modelo 2D… {0} de {1}", [i, n]), i / n));
    status(st + (ref.fora ? " " + _t("Com os pesos novos, {0} dos reavaliados com o modelo 2D deixaram de atender os limites e saíram.", [ref.fora]) : ""), null);
  }
  S.cur = S.res[0];
  renderResults(); renderDetail();
}
// texto da barra de status e, opcionalmente, a fração da barra de progresso (0 a 1)
function status(t, fr) {
  $("#status").textContent = t;
  const b = $("#prog");
  b.style.width = fr === null || fr === undefined ? "0" : fr * 100 + "%";
}

// ---------------- resultados
const COLS = [
  ["#", null], [_t("Núcleo"), (r) => r.core.n], [_t("Mat."), (r) => r.mat.n], [_t("Espiras"), (r) => r.d.N[0]], [_t("Arranjo"), null], [_t("Fios"), null],
  ["Bpk T", (r) => r.ce.Bpk], [_t("lg mm"), (r) => MODELOS.avaliador.entreferro(r)], ["Pcu W", (r) => r.Pcu], [_t("Pnúc W"), (r) => r.Pcore], ["Ptot W", (r) => r.Ptot],
  ["ΔT °C", (r) => r.dT], ["Llk µH", (r) => r.Llk], [_t("Ocup."), (r) => r.fill], [_t("Placa cm²"), (r) => r.Afp], [_t("Fabr."), (r) => r.manuf], [_t("Nota"), ordemNota],
];
// textos dos tooltips da nota e dos pesos da classificação
const TIP_NOTA = _t("Nota = 1 / custo, de 0 a 1. Custo = soma ponderada de 5 critérios, cada um dividido pelo melhor valor entre os projetos viáveis, com os pesos (0 a 1) normalizados para somar 1:\n") +
  _t("  wP·P/Pmín + wL·Llk/Llkmín + wF·(1+F)/(1+Fmín) + wV·V/Vmín + wA·A/Amín  (V = volume do componente, A = área na placa)\n") +
  _t("MAIOR é melhor. O projeto que fosse o melhor em tudo teria nota 1.\n") +
  _t("A lista já vem ordenada pela nota; o 1º da lista é o escolhido. (Sem projeto viável, a lista de “mais próximos” é ordenada por ΔT.)");
const TIP_PESO = {
  P: _t("Peso das perdas totais (cobre + núcleo).\nParcela do custo = peso × Ptot / Ptot mínimo. Um projeto com o dobro da perda do melhor soma 2× este peso ao custo."),
  L: _t("Peso da indutância de dispersão (só conta com 2+ enrolamentos).\nParcela = peso × Llk / Llk mínimo. Pesa no snubber/grampeador e no rendimento do flyback."),
  M: _t("Peso da dificuldade de fabricação F (0 = trivial). F soma penalidades empíricas:\n") +
    _t("  +0,4 por fio extra em paralelo · +0,8 litz · +1,2 folha · +0,3 TIW (por enrolamento)\n") +
    _t("  +0,15 por porção extra de intercalação · +0,2 por porção que termina em camada < 60% cheia\n") +
    _t("  +0,05 por camada · +0,5 por mm de entreferro acima de 1,5 mm · +0,3 se a janela > 95% cheia\n") +
    _t("Parcela = peso × (1+F)/(1+Fmín)."),
  V: _t("Peso do volume do componente montado (placa X × placa Y × altura Z da tabela de núcleos; sem elas, estimado pelo Ve).\nParcela = peso × V / V mínimo. Aumente para favorecer componentes menores."),
  A: _t("Peso da área ocupada na placa (contorno núcleo + carretel visto de cima, colunas placa X/Y da tabela de núcleos).\nParcela = peso × A / A mínima. Aumente para favorecer componentes que ocupam menos placa (RM, EFD)."),
};
// tooltips extras de algumas colunas da tabela de resultados
const COL_TIP = {
  "Fabr.": _t("Índice de fabricação F (0 = trivial; maior = mais trabalhoso). Passe o mouse na célula para ver as parcelas."),
  "Nota": TIP_NOTA + _t("\nPasse o mouse na célula para ver as parcelas."),
  "Ocup.": _t("Altura ocupada / altura útil do carretel (h)."),
  "Placa cm²": _t("Área ocupada na placa (X × Y do componente montado). * = estimada pelo Ve (núcleo sem placa X/Y na tabela)."),
};
// tooltip da célula Nota: as parcelas de cada critério
function notaTip(r) {
  const p = r.scoreParts; if (!p) return "";
  return _t("Nota {0} = 1 / custo {1} (1 = melhor em tudo)\nParcelas do custo (pesos normalizados para somar 1):", [fx(r.score, 3), fx(1 / r.score, 2)]) +
    _t("  perdas {0} · dispersão {1} · fabricação {2} · volume {3} · placa {4}", [fx(p.P, 2), fx(p.L, 2), fx(p.M, 2), fx(p.V, 2), fx(p.A || 0, 2)]);
}
// resultados filtrados pelo texto de busca e ordenados pela coluna escolhida
// ordem pela nota, como Classificador.ordenar: os reavaliados pelo 2D (R.v1d) antes dos só 1D
//  (nota entre 0 e 1: somar 1 nos do 2D os põe todos à frente)
function ordemNota(r) { return -(r.score + (r.v1d ? 1 : 0)); }
function sortedRes() {
  let L = S.res;
  if (S.soFronteira && S.front) L = L.filter((r) => S.front.has(r));
  if (S.filter) { const f = S.filter.toLowerCase(); L = L.filter((r) => (r.core.n + " " + r.mat.n + " " + MODELOS.arranjos.rotulo(r.d.arr, S.ctx.wind) + " " + r.d.wires.map((w) => w.label).join(" ")).toLowerCase().includes(f)); }
  const col = COLS.find((c) => c[0] === S.sortKey);
  const fn = col && col[1] ? col[1] : ordemNota;
  return [...L].sort((a, b) => { const x = fn(a), y = fn(b); return (typeof x === "string" ? x.localeCompare(y) : (isFinite(x) ? x : 1e9) - (isFinite(y) ? y : 1e9)) * S.sortDir; });
}
// motivos de descarte do otimizador (chaves de reg.bump em otimizador.js) em texto legível
const MOTIVOS = {
  "entreferro": _t("entreferro acima do máximo"),
  "ΔT": _t("ΔT acima do máximo"),
  "dispersão": _t("dispersão acima do alvo (exigida)"),
  "Bpk": _t("Bpk acima do B máx."),
  "AL insuficiente": _t("L pede AL maior que o do núcleo sem entreferro"),
  "fio não cabe / J": _t("nenhum fio cabe na largura do carretel e atende J"),
  "altura da janela": _t("enrolamentos não cabem na altura da janela"),
  "janela pequena": _t("janela pequena até para o N mínimo"),
  "relação de espiras": _t("relação de espiras fora da tolerância"),
  "arranjo": _t("arranjo não comporta as espiras"),
  "margem": _t("margem maior que a largura do carretel"),
};
const TIP_DESCARTES = _t("Quantas vezes cada limite eliminou uma combinação durante a busca, do motivo mais frequente para o menos frequente.\n") +
  _t("A busca testa núcleo × N1 × material × arranjo × fios e corta na 1ª etapa que falha: o que falha cedo (entreferro, Bpk, fio que não atende J)\n") +
  _t("elimina de uma vez todas as combinações seguintes daquele grupo e conta 1; o que falha no fim (altura da janela, ΔT, dispersão) conta cada combinação.\n") +
  _t("Os números não somam projetos: mostram quais limites mais restringem a busca (para relaxar, se quiser mais opções).");
function textoDescartes(why, n) {
  const fmt = (v) => v.toLocaleString(I18N.locale());
  return Object.entries(why || {}).sort((a, b) => b[1] - a[1]).slice(0, n || 99).map(([k, v]) => `${MOTIVOS[k] || k} (${fmt(v)})`).join(" · ");
}
// área de resultados: aviso (se não há viáveis), gráfico de Pareto e card com tabela + editor
function renderResults() {
  const box = $("#results");
  box.innerHTML = "";
  if (!S.res.length) {
    const w = Object.entries(S.why || {});
    if (S.semFio) { box.append(h("div", { class: "flags" }, S.semFio)); return; }
    box.append(h("div", { class: "empty" }, S.ctx && w.length ? h("div", { title: TIP_DESCARTES }, h("b", {}, _t("Nenhum projeto viável. ")), _t("Combinações descartadas por: "), textoDescartes(S.why), ".") :
      _t("Ajuste as entradas e clique em Calcular. Depois, escolha um projeto da lista para ver o detalhe e editá-lo à mão.")));
    return;
  }
  if (S.nearMode) box.append(h("div", { class: "flags" }, h("b", {}, _t("Nenhum projeto atende todas as metas. ")), _t("A lista mostra os mais próximos, que violam só o limite de ΔT (ou de dispersão). Use como ponto de partida: relaxe a meta, ou amplie núcleos, materiais e tipos de fio (litz/folha).")));
  const tituloPareto = S.ctx.wind.length < 2 ? _t("Perdas × volume") : _t("Perdas × dispersão × volume");
  box.append(h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, tituloPareto), h("span", { class: "muted" }, _t(" — cada ponto é um projeto viável; clique para abrir"))), paretoSVG()));
  const bCompare = h("button", { class: "sm compare-button", disabled: S.compare.length < 2, title: _t("Abre uma comparação lado a lado dos projetos selecionados."), onclick: () => { compareOpen = !compareOpen; renderTable(); renderComparison(); } }, _t("Comparar ({0})", [S.compare.length]));
  const bClearCompare = h("button", { class: "lk compare-clear", style: S.compare.length ? "" : "display:none", title: _t("Limpa a seleção para comparação."), onclick: () => { S.compare = []; compareOpen = false; renderTable(); renderComparison(); } }, _t("limpar seleção"));
  const ctrl = h("div", { class: "row" },
    h("input", { type: "search", placeholder: _t("filtrar (núcleo, material, arranjo, fio)…"), value: S.filter, oninput: (e) => { S.filter = e.target.value; renderTable(); } }),
    h("label", { class: "inl", title: _t("Mostra só os projetos da fronteira de Pareto da vista atual do gráfico (nenhum outro é melhor em todos os eixos).") },
      h("input", { type: "checkbox", checked: !!S.soFronteira, onchange: (e) => { S.soFronteira = e.target.checked; renderTable(); } }), _t(" só fronteira de Pareto")),
    bCompare, bClearCompare,
    h("span", { class: "muted", title: TIP_DESCARTES }, _t("Combinações descartadas por: ") + textoDescartes(S.why)));
  box.append(h("div", { class: "card" }, ctrl, h("div", { id: "tbl", class: "tblw" }), h("div", { id: "comparebox" }), h("div", { id: "edbox" })));
  fillEditor();
  renderTable();
  renderComparison();
}
// tabela de resultados (mostra até 120 linhas; clicar numa linha abre o projeto no detalhe)
function renderTable() {
  const L = sortedRes().slice(0, 120);
  const t = h("table", { class: "rt" });
  t.append(h("thead", {}, h("tr", {}, h("th", { class: "cmp", title: _t("Marque até quatro projetos para comparar.") }, "✓"), ...COLS.map((c) => h("th", { title: COL_TIP[c[0]] || "", class: c[1] ? "s" + (S.sortKey === c[0] ? " on" : "") : "", onclick: c[1] ? () => { S.sortDir = S.sortKey === c[0] ? -S.sortDir : 1; S.sortKey = c[0]; renderTable(); } : null }, c[0] + (S.sortKey === c[0] ? (S.sortDir > 0 ? " ▴" : " ▾") : ""))))));
  const tb = h("tbody");
  const W = S.ctx.wind;
  L.forEach((r, i) => {
    const check = h("input", {
      type: "checkbox", checked: S.compare.includes(r), title: _t("Selecionar para comparação"), onchange: (e) => {
        e.stopPropagation();
        if (e.target.checked && !S.compare.includes(r)) {
          if (S.compare.length >= 4) { e.target.checked = false; status(_t("Compare até quatro projetos por vez.")); return; }
          S.compare.push(r);
        } else S.compare = S.compare.filter((x) => x !== r);
        if (S.compare.length < 2) compareOpen = false;
        renderTable(); renderComparison();
      }
    });
    check.addEventListener("click", (e) => e.stopPropagation());
    tb.append(h("tr", { class: (S.cur === r ? "sel " : "") + (S.compare.includes(r) ? "cmp" : ""), onclick: () => { S.cur = r; renderTable(); renderDetail(); updPareto(); } },
      h("td", { class: "cmp" }, check),
      h("td", {}, i + 1), h("td", {}, h("span", { class: "fam", style: `background:${FAMC[r.core.fam] || "#555"}` }), r.core.n), h("td", {}, r.mat.n),
      h("td", { class: "mono" }, r.d.N.join(":")), h("td", { class: "arr" }, MODELOS.arranjos.rotulo(r.d.arr, W)),
      h("td", { class: "wires" }, r.d.wires.map((w, k) => (W[k].role === "A" ? null : h("span", { style: `color:${COLORS[k % COLORS.length]}` }, w.label))).filter(Boolean).reduce((a, x) => (a.length ? [...a, " · ", x] : [x]), [])),
      h("td", { class: "mono" }, fx(r.ce.Bpk, 3)), h("td", { class: "mono", title: r.v1d ? _t("entreferro do modelo 2D (1D: {0} mm)", [fx(r.v1d.lg * 1e3, 2)]) : "" }, fx(MODELOS.avaliador.entreferro(r) * 1e3, 2) + (r.v1d ? "²ᴰ" : "")),
      h("td", { class: "mono" }, fx(r.Pcu, 2)), h("td", { class: "mono" }, fx(r.Pcore, 2)), h("td", { class: "mono b" }, fx(r.Ptot, 2)),
      h("td", { class: "mono" }, fx(r.dT, 0)), h("td", { class: "mono" }, isFinite(r.Llk) ? fx(r.Llk * 1e6, 2) : "—"),
      h("td", { class: "mono" }, fx(r.fill * 100, 0) + "%"), h("td", { class: "mono", title: `${fx(r.fp.x, 1)} × ${fx(r.fp.y, 1)} mm${r.fp.estimado ? _t(" (estimado pelo Ve)") : ""}` }, fx(r.Afp / 100, 1) + (r.fp.estimado ? "*" : "")), h("td", { class: "mono", title: `F = ${fx(r.manuf, 2)}\n` + ((r.manufWhy || []).join("\n") || _t("sem penalidades")) }, fx(r.manuf, 1)), h("td", { class: "mono", title: notaTip(r) }, fx(r.score, 3))));
  });
  t.append(tb);
  const box = $("#tbl");
  const st = box.scrollTop, sl = box.scrollLeft;   // mantém a rolagem interna da tabela
  box.innerHTML = "";
  box.append(t);
  box.scrollTop = st; box.scrollLeft = sl;
  if (S.res.length > 120) box.append(h("div", { class: "muted pad" }, _t("Mostrando 120 de {0}. Use o filtro ou a ordenação.", [sortedRes().length])));
  const compareButton = document.querySelector("#results .compare-button");
  if (compareButton) {
    compareButton.textContent = `${compareOpen ? "Fechar comparação" : "Comparar"} (${S.compare.length})`;
    compareButton.disabled = S.compare.length < 2;
  }
  const clearButton = document.querySelector("#results .compare-clear");
  if (clearButton) clearButton.style.display = S.compare.length ? "" : "none";
}
// comparação lado a lado dos projetos marcados na tabela
// critérios de um projeto (rótulo, valor formatado): comparação e detalhes do projeto selecionado
function linhasProjeto() {
  const fmtLlk = (r) => S.ctx.wind.length < 2 ? _t("não se aplica") : isFinite(r.Llk) ? `${fx(r.Llk * 1e6, 2)} µH` : "—";
  return [
    [_t("Núcleo"), (r) => r.core.n], [_t("Material"), (r) => r.mat.n], [_t("Espiras"), (r) => r.d.N.join(" : ")],
    [_t("Arranjo"), (r) => MODELOS.arranjos.rotulo(r.d.arr, S.ctx.wind)],
    [_t("Fios"), (r) => r.d.wires.map((w) => w.label).join(" · ")],
    ["Bpk", (r) => `${fx(r.ce.Bpk, 3)} T`], [_t("Entreferro"), (r) => `${fx(MODELOS.avaliador.entreferro(r) * 1e3, 2)} mm`],
    [_t("Perda no cobre"), (r) => `${fx(r.Pcu, 2)} W`], [_t("Perda no núcleo"), (r) => `${fx(r.Pcore, 2)} W`],
    [_t("Perda total"), (r) => `${fx(r.Ptot, 2)} W`], [_t("Elevação de temperatura"), (r) => _t("{0} °C (opera a {1} °C)", [fx(r.dT, 0), fx(S.ctx.op.Tamb + r.dT, 0)])],
    [_t("Dispersão"), fmtLlk], [_t("Ocupação da janela"), (r) => `${fx(r.fill * 100, 0)}%`],
    [_t("Área na placa"), (r) => `${fx(r.Afp / 100, 1)} cm²`], [_t("Dificuldade de fabricação"), (r) => fx(r.manuf, 2)],
    [_t("Nota"), (r) => fx(r.score, 3)],
  ];
}
// detalhes do projeto selecionado (antes do editor): os critérios, a posição na nota e, por
// enrolamento, perda, Fr e J — vale também para pontos do gráfico que não estão na tabela
function detalhesProjeto(R) {
  const W = S.ctx.wind, k = S.res.indexOf(R);
  const L = linhasProjeto().map(([lab, f]) => [lab, f(R)]);
  L.push([_t("Posição na nota"), R._edited ? _t("editado") : k >= 0 ? _t("{0}º de {1}", [k + 1, S.res.length]) : "—"]);
  if (R.Pw) W.forEach((w, i) => L.push([_t("Enrolamento {0}", [w.name]), _t("{0} W · Fr {1} · J {2} A/mm²", [fx(R.Pw[i], 3), fx(R.Fr[i], 2), fx(R.J[i], 1)])]));
  return h("div", { class: "edin det" }, h("div", { class: "ch" }, h("b", {}, _t("Detalhes do projeto"))),
    h("div", { class: "kvg" }, ...L.flatMap(([a, b]) => [h("span", { class: "kl" }, a), h("span", { class: "kv" }, b)])));
}
function renderComparison() {
  const box = $("#comparebox");
  if (!box) return;
  box.innerHTML = "";
  if (!compareOpen || S.compare.length < 2) return;
  const projects = S.compare;
  const rows = linhasProjeto();
  const table = h("table", { class: "compare" });
  table.append(h("thead", {}, h("tr", {}, h("th", {}, _t("Critério")), ...projects.map((r, i) => h("th", {}, h("b", {}, _t("Projeto {0}", [i + 1])), h("small", {}, `${r.core.n} · ${r.mat.n}`))))));
  const body = h("tbody");
  rows.forEach(([label, value]) => body.append(h("tr", {}, h("th", {}, label), ...projects.map((r) => h("td", {}, value(r))))));
  table.append(body);
  box.append(h("div", { class: "comparebox" }, h("div", { class: "ch" }, h("b", {}, _t("Comparação de projetos")), h("span", { class: "muted" }, _t(" — valores calculados com as entradas atuais"))), h("div", { class: "compare-scroll" }, table)));
}
// gráfico perdas × volume (um enrolamento; acoplado vai para a nuvem 3D); cada ponto é um projeto clicável
// volume ocupado (cm³): caixa do componente montado; sem medidas de placa, o Ve
const volOcupado = (r) => (r.fp ? r.fp.volume : r.Ve) / 1000;
// limite de projetos guardados após a classificação (gráfico e tabela leves)
const MAX_RES = 6000;
// R já vem ordenado pela nota: os MAX_RES primeiros, os 20 melhores de cada núcleo × material (nenhum
// some da lista nem do refino 2D) e os da fronteira de Pareto (perdas × dispersão × volume com 2+
// enrolamentos; perdas × Ve com um só, como no gráfico), na ordem da nota
function limitarResultados(R, ctx) {
  if (R.length <= MAX_RES) return R;
  const acop = ctx.wind.length >= 2 && R.some((r) => isFinite(r.Llk));
  const fr = fronteiraPareto(acop ? [R.map((r) => r.Ptot), R.map((r) => r.Llk), R.map(volOcupado)] : [R.map((r) => r.Ptot), R.map((r) => r.Ve)]);
  const g = MODELOS.classificador.guardados(R, MAX_RES);
  return R.filter((r, i) => g[i] || fr[i]);
}
// fronteira de Pareto (todos os objetivos a minimizar). obj = [valores do objetivo 1, do 2, ...],
// um valor por projeto; devolve 1 para os projetos que nenhum outro domina (melhor ou igual em
// tudo e melhor em algum). Ordenado pelo 1º objetivo, só quem já está na fronteira pode dominar.
function fronteiraPareto(obj) {
  const n = obj[0].length, k = obj.length, v = (i, j) => (isFinite(obj[j][i]) ? obj[j][i] : Infinity);
  const ord = [...Array(n).keys()].sort((a, b) => { for (let j = 0; j < k; j++) { const d = v(a, j) - v(b, j); if (d) return d; } return 0; });
  const F = [], on = new Uint8Array(n);
  for (const i of ord) {
    const dom = F.some((f) => {
      let lt = false;
      for (let j = 0; j < k; j++) { const a = v(f, j), b = v(i, j); if (a > b) return false; if (a < b) lt = true; }
      return lt;
    });
    if (!dom) { F.push(i); on[i] = 1; }
  }
  return on;
}
// escada da fronteira em 2D: pts = [x tela, y tela, valor do eixo horizontal]; liga em degraus
const escadaFronteira = (pts) => pts.slice().sort((a, b) => a[2] - b[2]).map((p, k, A) => (k ? `L${p[0].toFixed(1)},${A[k - 1][1].toFixed(1)} L` : "M") + `${p[0].toFixed(1)},${p[1].toFixed(1)}`).join(" ");
function paretoSVG() {
  if (S.ctx.wind.length >= 2 && S.res.some((r) => isFinite(r.Llk))) return pareto3D();
  const R = S.res, W = Math.max(420, Math.round(($("#results").clientWidth || 790) - 26)), H = 250, m = { l: 46, r: 12, t: 10, b: 34 };
  const hasL = R.some((r) => isFinite(r.Llk));
  const xs = R.map((r) => r.Ptot), ys = R.map((r) => (hasL ? r.Llk * 1e6 : r.Ve / 1000));
  const x0 = Math.min(...xs) * 0.95, x1 = Math.max(...xs) * 1.02, y0 = 0, y1 = Math.max(...ys) * 1.08 || 1;
  const X = (v) => m.l + ((v - x0) / (x1 - x0 || 1)) * (W - m.l - m.r), Y = (v) => H - m.b - ((v - y0) / (y1 - y0 || 1)) * (H - m.t - m.b);
  let s = `<svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" class="pareto" xmlns="http://www.w3.org/2000/svg">`;
  for (let k = 0; k <= 4; k++) {
    const yv = y0 + ((y1 - y0) * k) / 4, xv = x0 + ((x1 - x0) * k) / 4;
    s += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(yv)}" y2="${Y(yv)}" class="grid"/><text x="${m.l - 6}" y="${Y(yv) + 3}" text-anchor="end" class="ax">${fx(yv, hasL ? 2 : 0)}</text>`;
    s += `<text x="${X(xv)}" y="${H - m.b + 14}" text-anchor="middle" class="ax">${fx(xv, 2)}</text>`;
  }
  s += `<text x="${(W + m.l) / 2}" y="${H - 4}" text-anchor="middle" class="axl">${_t("perdas totais (W)")}</text>`;
  s += `<text x="12" y="${(H - m.b) / 2}" transform="rotate(-90 12 ${(H - m.b) / 2})" text-anchor="middle" class="axl">${hasL ? _t("dispersão (µH)") : "Ve (cm³)"}</text>`;
  // fronteira de Pareto: pontos destacados e ligados em escada; o resto da nuvem fica apagado
  const fr = fronteiraPareto([xs, ys]);
  S.front = new Set(R.filter((r, i) => fr[i]));
  const pt = (r, i, on) => `<circle data-i="${i}" cx="${X(xs[i]).toFixed(1)}" cy="${Y(ys[i]).toFixed(1)}" r="${on ? 4.2 : 2.8}" fill="${FAMC[r.core.fam] || "#555"}" fill-opacity="${on ? 0.95 : 0.25}"${on ? ' stroke="#fff" stroke-width="0.8"' : ""} class="pt"><title>${esc(r.core.n + " " + r.mat.n + " " + r.d.N.join(":") + " · " + fx(r.Ptot, 2) + " W" + (on ? " · fronteira de Pareto" : ""))}</title></circle>`;
  R.forEach((r, i) => { if (!fr[i]) s += pt(r, i, false); });
  s += `<path d="${escadaFronteira(R.map((r, i) => [X(xs[i]), Y(ys[i]), xs[i]]).filter((p, i) => fr[i]))}" fill="none" stroke="#111" stroke-opacity="0.55" stroke-width="1.2"/>`;
  R.forEach((r, i) => { if (fr[i]) s += pt(r, i, true); });
  s += `<circle id="psel" r="7" fill="none" stroke="#111" stroke-width="1.6" cx="-20" cy="-20"/>`;
  const fams = [...new Set(R.map((r) => r.core.fam))];
  fams.forEach((f, k) => { s += `<circle cx="${W - m.r - 10 - k * 48}" cy="${m.t + 6}" r="4" fill="${FAMC[f] || "#555"}"/><text x="${W - m.r - 3 - k * 48}" y="${m.t + 10}" class="ax">${f}</text>`; });
  s += "</svg>";
  const d = h("div", { html: s });
  d.querySelector("svg").addEventListener("click", (e) => { const i = e.target.getAttribute && e.target.getAttribute("data-i"); if (i !== null && i !== undefined && e.target.classList.contains("pt")) { S.cur = S.res[+i]; renderTable(); renderDetail(); updPareto(); } });
  d._X = X; d._Y = Y; d._ys = ys; d._xs = xs;
  S._par = d;
  setTimeout(updPareto, 0);
  return d;
}
// move o anel de seleção do Pareto para o projeto selecionado
function updPareto() {
  const d = S._par; if (!d) return;
  if (d._redraw) { d._redraw(); return; }
  if (!S.cur) return;
  const i = S.res.indexOf(S.cur), c = d.querySelector("#psel");
  if (i < 0 || !c) { c && c.setAttribute("cx", -20); return; }
  c.setAttribute("cx", d._X(d._xs[i])); c.setAttribute("cy", d._Y(d._ys[i]));
}

// nuvem 3D (acoplado): perdas × dispersão × volume ocupado. Canvas com projeção ortográfica;
// arrastar gira, clique abre o projeto, botões dão as três vistas planas
// nomes das vistas traduzidos ao mostrar o botão: _t("Perdas × dispersão") _t("Perdas × volume") _t("Volume × dispersão")
const VISTAS3D = { "3D": [0.6, 0.35], "Perdas × dispersão": [0, 0], "Perdas × volume": [0, Math.PI / 2], "Volume × dispersão": [Math.PI / 2, 0] };
// objetivos da fronteira de Pareto em cada vista (0 perdas, 1 dispersão, 2 volume): a 3D usa os três,
// as planas só os dois eixos visíveis (o 1º é o horizontal)
const EIXOS_VISTA = { "3D": [0, 1, 2], "Perdas × dispersão": [0, 1], "Perdas × volume": [0, 2], "Volume × dispersão": [2, 1] };
function pareto3D() {
  const R = S.res, W = Math.max(420, Math.round(($("#results").clientWidth || 790) - 26)), H = 380;
  if (!S.view3) S.view3 = VISTAS3D["3D"].slice();
  if (!EIXOS_VISTA[S.view3name]) S.view3name = "3D";
  const vol = volOcupado;
  const xs = R.map((r) => r.Ptot), ys = R.map((r) => r.Llk * 1e6), zs = R.map(vol);
  const rng = (a, lo, hi, zero) => {
    const f = a.filter(isFinite), mn = zero ? 0 : Math.min(...f) * lo, mx = Math.max(...f) * hi;
    return [mn, mx > mn ? mx : mn + 1];
  };
  const ax = [
    { nome: _t("perdas (W)"), r: rng(xs, 0.95, 1.02), d: 2 },
    { nome: _t("dispersão (µH)"), r: rng(ys, 1, 1.08, true), d: 2 },
    { nome: _t("volume ocupado (cm³)"), r: rng(zs, 0.9, 1.05), d: 1 },
  ];
  const nrm = (k, v) => (v - ax[k].r[0]) / (ax[k].r[1] - ax[k].r[0]) - 0.5;
  const P = R.map((r, i) => [nrm(0, xs[i]), isFinite(ys[i]) ? nrm(1, ys[i]) : -0.5, nrm(2, zs[i])]);
  // fronteira de Pareto da vista atual (calculada uma vez por vista)
  const vals = [xs, ys, zs], frCache = {};
  const frente = () => {
    const n = S.view3name;
    if (!frCache[n]) frCache[n] = fronteiraPareto(EIXOS_VISTA[n].map((k) => vals[k]));
    S.front = new Set(R.filter((r, i) => frCache[n][i]));
    return frCache[n];
  };
  const cv = h("canvas", { class: "pareto3d", style: `width:${W}px;height:${H}px;max-width:100%` });
  const dpr = window.devicePixelRatio || 1;
  cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
  const g = cv.getContext("2d");
  const tip = h("div", { class: "p3tip", hidden: true });
  let C = [W / 2 + 10, H / 2 - 6], scr = [];
  // projeção: yaw em torno do eixo vertical, pitch em torno do horizontal (pitch > 0 = visto de cima);
  // dep maior = mais longe.
  // Em 3D a escala é a mesma nos dois sentidos; nas vistas planas (S.view3flat) cada eixo da tela
  // é esticado para ocupar a área útil do card (as faces do cubo projetam em ±0,5)
  const mkProj = () => {
    const [yw, pt] = S.view3, cy = Math.cos(yw), sy = Math.sin(yw), cp = Math.cos(pt), sp = Math.sin(pt);
    let su, sv;
    if (S.view3flat) {
      const l = 175, r = W - 24, t = 28, b = H - 50;
      C = [(l + r) / 2, (t + b) / 2]; su = r - l; sv = b - t;
    } else { C = [W / 2 + 10, H / 2 - 6]; su = sv = Math.min(W, H) * 0.56; }
    return (p) => {
      const x1 = p[0] * cy + p[2] * sy, z1 = -p[0] * sy + p[2] * cy;
      return [C[0] + su * x1, C[1] - sv * (p[1] * cp + z1 * sp), z1 * cp - p[1] * sp];
    };
  };
  // as 12 arestas do cubo, com o eixo a que cada uma é paralela
  const E = [];
  for (const a of [-0.5, 0.5]) for (const b of [-0.5, 0.5]) {
    E.push([[-0.5, a, b], [0.5, a, b], 0]); E.push([[a, -0.5, b], [a, 0.5, b], 1]); E.push([[a, b, -0.5], [a, b, 0.5], 2]);
  }
  const draw = () => {
    const proj = mkProj();
    g.setTransform(dpr, 0, 0, dpr, 0, 0); g.clearRect(0, 0, W, H);
    g.strokeStyle = "#e1e6ee"; g.lineWidth = 1;
    E.forEach(([a, b]) => { const p = proj(a), q = proj(b); g.beginPath(); g.moveTo(p[0], p[1]); g.lineTo(q[0], q[1]); g.stroke(); });
    // eixos: para cada um, a aresta mais externa na tela (a de baixo para X/Z, a da esquerda para Y);
    // no canto em que dois eixos se encontram, o rótulo que cairia por cima de outro é omitido
    const placed = [];
    for (let k = 0; k < 3; k++) {
      const cand = E.filter((e) => e[2] === k).map(([a, b]) => {
        const p = proj(a), q = proj(b);
        return { a, p, q, mx: (p[0] + q[0]) / 2, my: (p[1] + q[1]) / 2, dep: (p[2] + q[2]) / 2 };
      });
      const sc = (c) => (k === 1 ? -c.mx : c.my) - c.dep;
      const e = cand.reduce((m, c) => (sc(c) > sc(m) ? c : m));
      if (Math.hypot(e.q[0] - e.p[0], e.q[1] - e.p[1]) < 30) continue; // visto de topo: sem escala
      let dx = e.mx - C[0], dy = e.my - C[1], L = Math.hypot(dx, dy);
      if (L < 1) { dx = 0; dy = 1; L = 1; }
      dx /= L; dy /= L;
      g.strokeStyle = "#9ca3af"; g.beginPath(); g.moveTo(e.p[0], e.p[1]); g.lineTo(e.q[0], e.q[1]); g.stroke();
      g.textAlign = dx > 0.35 ? "left" : dx < -0.35 ? "right" : "center"; g.textBaseline = "middle";
      g.font = '10px "IBM Plex Mono",monospace'; g.fillStyle = "#6b7079";
      let tw = 0;
      for (let t = 0; t <= 4; t++) {
        const f = t / 4, x = e.p[0] + (e.q[0] - e.p[0]) * f, y = e.p[1] + (e.q[1] - e.p[1]) * f;
        const lx = x + dx * 12, ly = y + dy * 12;
        if (placed.some((q) => Math.abs(q[0] - lx) < 30 && Math.abs(q[1] - ly) < 12)) continue;
        placed.push([lx, ly]);
        const txt = fx(ax[k].r[0] + (ax[k].r[1] - ax[k].r[0]) * f, ax[k].d);
        tw = Math.max(tw, g.measureText(txt).width);
        g.fillText(txt, lx, ly);
      }
      g.font = '11px "IBM Plex Sans",sans-serif'; g.fillStyle = "#4b5058";
      g.fillText(ax[k].nome, e.mx + dx * (20 + tw), e.my + dy * 30); // depois dos números do eixo
    }
    // pontos do mais distante para o mais próximo (os de trás mais apagados): primeiro a nuvem,
    // apagada; nas vistas planas a escada da fronteira; por cima, os pontos da fronteira de Pareto
    const fr = frente();
    scr = P.map((p, i) => { const q = proj(p); return { i, x: q[0], y: q[1], d: q[2] }; });
    const ord = scr.slice().sort((a, b) => b.d - a.d);
    ord.forEach(({ i, x, y, d }) => {
      if (fr[i]) return;
      g.globalAlpha = Math.max(0.08, Math.min(1, 0.28 * (0.8 - 0.4 * d)));
      g.fillStyle = FAMC[R[i].core.fam] || "#555";
      g.beginPath(); g.arc(x, y, 2.6, 0, 2 * Math.PI); g.fill();
    });
    g.globalAlpha = 1;
    if (S.view3flat) {
      const h0 = EIXOS_VISTA[S.view3name][0];
      g.strokeStyle = "rgba(17,17,17,.55)"; g.lineWidth = 1.2;
      g.stroke(new Path2D(escadaFronteira(scr.filter((q) => fr[q.i]).map((q) => [q.x, q.y, vals[h0][q.i]]))));
      g.lineWidth = 1;
    }
    g.strokeStyle = "#fff"; g.lineWidth = 0.8;
    ord.forEach(({ i, x, y, d }) => {
      if (!fr[i]) return;
      g.globalAlpha = Math.max(0.5, Math.min(1, 1.05 - 0.3 * d));
      g.fillStyle = FAMC[R[i].core.fam] || "#555";
      g.beginPath(); g.arc(x, y, 4.2, 0, 2 * Math.PI); g.fill(); g.stroke();
    });
    g.globalAlpha = 1; g.lineWidth = 1;
    const ci = S.cur ? R.indexOf(S.cur) : -1;
    if (ci >= 0) { const s = scr[ci]; g.strokeStyle = "#111"; g.lineWidth = 1.6; g.beginPath(); g.arc(s.x, s.y, 7, 0, 2 * Math.PI); g.stroke(); g.lineWidth = 1; }
    // legenda das famílias
    g.font = '10px "IBM Plex Mono",monospace'; g.textAlign = "left"; g.textBaseline = "middle";
    [...new Set(R.map((r) => r.core.fam))].forEach((f, k) => {
      const x = W - 50 - k * 48;
      g.fillStyle = FAMC[f] || "#555"; g.beginPath(); g.arc(x, 12, 4, 0, 2 * Math.PI); g.fill();
      g.fillStyle = "#6b7079"; g.fillText(f, x + 7, 12);
    });
  };
  // ponto mais próximo do cursor (até ~9 px), preferindo o da frente
  const pick = (ev) => {
    const b = cv.getBoundingClientRect(), x = ((ev.clientX - b.left) * W) / b.width, y = ((ev.clientY - b.top) * H) / b.height;
    let best = null, bd = 81;
    scr.forEach((s) => { const d2 = (s.x - x) ** 2 + (s.y - y) ** 2 + s.d * 4; if (d2 < bd) { bd = d2; best = s; } });
    return best;
  };
  let drag = null;
  cv.addEventListener("pointerdown", (ev) => { drag = { x: ev.clientX, y: ev.clientY, v: S.view3.slice(), moved: false }; cv.setPointerCapture(ev.pointerId); });
  cv.addEventListener("pointermove", (ev) => {
    if (drag) {
      const dx = ev.clientX - drag.x, dy = ev.clientY - drag.y;
      if (Math.abs(dx) + Math.abs(dy) > 3) drag.moved = true;
      if (drag.moved && !S.view3flat) { // só a vista 3D gira; as planas ficam fixas
        S.view3 = [drag.v[0] + dx * 0.01, Math.max(-Math.PI / 2, Math.min(Math.PI / 2, drag.v[1] + dy * 0.01))];
        tip.hidden = true; draw();
        return;
      }
    }
    const s = pick(ev);
    cv.style.cursor = s ? "pointer" : S.view3flat ? "default" : "grab";
    if (!s) { tip.hidden = true; return; }
    const r = R[s.i], b = cv.getBoundingClientRect();
    tip.textContent = _t("{0} {1} {2} · {3} W · {4} µH · {5} cm³", [r.core.n, r.mat.n, r.d.N.join(":"), fx(r.Ptot, 2), fx(r.Llk * 1e6, 2), fx(vol(r), 1)]);
    tip.style.left = (s.x * b.width) / W + 12 + "px"; tip.style.top = (s.y * b.height) / H - 8 + "px"; tip.hidden = false;
  });
  cv.addEventListener("pointerup", (ev) => {
    const was = drag; drag = null;
    if (was && (!was.moved || S.view3flat)) { const s = pick(ev); if (s) { S.cur = R[s.i]; renderTable(); renderDetail(); updPareto(); } }
  });
  cv.addEventListener("pointercancel", () => { drag = null; });
  cv.addEventListener("pointerleave", () => { tip.hidden = true; });
  const bts = h("div", { class: "p3views" },
    ...Object.entries(VISTAS3D).map(([n, v]) => h("button", { class: "sm", type: "button", onclick: () => { S.view3 = v.slice(); S.view3flat = n !== "3D"; S.view3name = n; draw(); if (S.soFronteira) renderTable(); } }, _t(n))));
  const d = h("div", { class: "p3wrap" }, bts, h("div", { class: "p3box" }, cv, tip));
  d._redraw = draw;
  S._par = d;
  draw();
  return d;
}

// ---------------- detalhe
// editor do projeto selecionado: dentro do card da tabela de projetos, logo abaixo dela;
// sem a tabela, fica no topo do detalhe
function fillEditor() {
  const eb = $("#edbox");
  if (!eb) return false;
  eb.innerHTML = "";
  if (S.cur && S.ctx) eb.append(detalhesProjeto(S.cur), editor(S.cur, true));
  return true;
}
// redesenha sem saltos: segura a altura atual do detalhe e do editor enquanto o conteúdo
// é refeito (a página não encolhe) e devolve a rolagem da janela para onde estava
function renderDetail() {
  const sy = window.scrollY, sx = window.scrollX;
  const hold = [$("#detail"), $("#edbox")].filter(Boolean);
  hold.forEach((el) => (el.style.minHeight = el.offsetHeight + "px"));
  try { desenhaDetalhe(); }
  finally {
    hold.forEach((el) => (el.style.minHeight = ""));
    window.scrollTo(sx, sy);
  }
}
// conteúdo do detalhe do projeto selecionado: alertas e os cards de corte, esquema, MMF e ocupação
function desenhaDetalhe() {
  const box = $("#detail");
  box.innerHTML = "";
  const R = S.cur;
  const be = $("#bExp"); if (be) be.disabled = !(R && R.pcs);
  const inTable = fillEditor();
  if (!R) return;
  const ctx = S.ctx, W = ctx.wind;
  // os números do projeto já estão na tabela; aqui só o que ela não mostra: inviabilidade e alertas
  if (!R.ok) box.append(h("div", { class: "bad" }, _t("Inviável: ") + R.reasons.join("; ")));
  if (R.pcs && R.flags.length) box.append(h("ul", { class: "flags" }, R.flags.map((f) => h("li", {}, f))));
  const grid = h("div", { class: "dg" });
  if (R.pcs) {
    grid.append(h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, _t("Corte da janela")), h("span", { class: "muted" }, _t(" — meia seção ampliada; à esquerda, o núcleo inteiro"))), h("div", { class: "imgc", html: drawSection(R) }), legendBox(R)));
    grid.append(h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, _t("Esquema elétrico")), h("span", { class: "muted" }, _t(" — pinos opcionais, preenchidos em cada enrolamento"))), h("div", { class: "imgc", html: diagramSVG(R) })));
    // um enrolamento só: não há comutação entre enrolamentos nem dispersão; o perfil mostra onde o campo
    //  (e a perda por proximidade) é maior
    const mmfTit = W.length > 1 ? [_t("Perfil de MMF na comutação"), _t(" — F(x)/(N1·I1); a área sob F² é a dispersão")] : [_t("Perfil de MMF"), _t(" — F(x)/(N1·I1); onde |F| é maior, maior a perda por proximidade")];
    grid.append(h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, mmfTit[0]), h("span", { class: "muted" }, mmfTit[1])), h("div", { class: "mmfbox" }), windTable(R), coreTable(R)));
    grid.append(h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, _t("Ocupação na placa")), h("span", { class: "muted" }, _t(" — contorno do componente montado (núcleo + carretel), sem os pinos"))), h("div", { class: "fpbox imgc" })));
    grid.append(h("div", { class: "card full" }, h("div", { class: "ch" }, h("b", {}, _t("Modelo em camadas"))), h("div", { class: "m2dbox" }, h("p", { class: "muted" }, _t("calculando…")))));
  }
  box.append(grid);
  const mb = grid.querySelector(".mmfbox");
  if (mb) mb.innerHTML = mmfSVG(R, mb.clientWidth);
  const fb = grid.querySelector(".fpbox");
  if (fb) fb.innerHTML = footprintSVG(R, fb.clientWidth);
  if (!inTable) grid.before(h("div", { class: "card" }, detalhesProjeto(R)), editor(R, false));
  if (R.pcs) box.append(cardDesenhos(R.core), sheet(R));
  // modelo 2D: dezenas a centenas de ms; preenche depois de desenhar (fica guardado em R.m2d)
  const m2 = grid.querySelector(".m2dbox");
  if (m2) setTimeout(() => { if (S.cur === R && m2.isConnected) { m2.innerHTML = ""; m2.append(...modelo2dCard(R));
    const ch = m2.closest(".card") && m2.closest(".card").querySelector(".ch"); if (ch && modelo2dCard.nota) { ch.title = modelo2dCard.nota; ch.classList.add("dica2d"); } } }, 0);
}
// card do modelo de campo 2D (modelo2d.js) do projeto R: compara com os modelos 1D da varredura.
//  Seções: entreferro, matriz de indutâncias e circuitos Γ, capacitâncias, perdas no cobre e temperaturas, cada uma com
//  uma linha de ajuda que diz o que é cada número
function modelo2dCard(R) {
  const ctx = S.ctx, W = ctx.wind, N = R.d.N;
  let m;
  try { m = MODELOS.modelo2d.calcular(R, ctx); } catch (e) { return [h("p", { class: "bad" }, _t("Modelo 2D falhou: {0}", [e.message]))]; }
  if (!m) return [h("p", { class: "muted" }, _t("sem enrolamentos para o modelo 2D"))];
  const v1 = R.v1d || R;
  const uH = (v) => fx(v * 1e6, 2), pct = (a, b) => (b > 0 ? (a / b - 1) * 100 : NaN);
  // diferença do valor 1D em relação ao 2D, com sinal
  const d1 = (a, b) => { const v = pct(a, b); return isFinite(v) ? `${v >= 0 ? "+" : ""}${fx(v, 0)}%` : "—"; };
  // linha rótulo / valor; a explicação (aj) fica no tooltip da linha
  const kv = (rows) => h("table", { class: "mt kv2 m2kv" }, h("tbody", {}, rows.map(([a, b, aj]) => h("tr", aj ? { title: aj } : {}, h("td", aj ? { class: "dica2d" } : {}, a), h("td", { class: "mono" }, b)))));
  // seção; os parágrafos de explicação (p.aj) saem do corpo e vão para o tooltip do título
  const sec = (tit, sub, ...cont) => {
    cont = cont.filter(Boolean);
    const aj = cont.filter((c) => c.tagName === "P" && c.classList.contains("aj")).map((c) => c.textContent);
    return h("div", { class: "m2s" }, h("h4", aj.length ? { title: aj.join("\n\n"), class: "dica2d" } : {}, tit, sub ? h("span", { class: "muted" }, " — " + sub) : null),
      ...cont.filter((c) => !(c.tagName === "P" && c.classList.contains("aj"))));
  };
  const col1 = [], col2 = [];

  // ---- entreferro e indutância própria
  const r1 = [[_t("Geometria da janela"), m.geo.estimada ? _t("estimada pelo carretel ({0} sem as medidas de geometria)", [R.core.n]) : _t("núcleo {0} (medidas do datasheet)", [R.core.n]), _t("medidas usadas para montar a janela no campo 2D")]];
  if (m.lg > 0) {
    r1.push([_t("Entreferro (2D)"), fx(m.lg * 1e3, 3) + " mm", _t("comprimento que dá L = {0} µH no campo 2D; é o que vai na folha de enrolamento", [fx(ctx.op.L * 1e6, 1)])]);
    r1.push([_t("Entreferro (1D)"), _t("{0} mm ({1})", [fx(m.lgEmp * 1e3, 3), d1(m.lgEmp, m.lg)]), _t("fórmula com espraiamento usada na busca")]);
    r1.push([_t("L com o entreferro 1D"), _t("{0} µH ({1} do alvo)", [uH(m.L11emp), d1(m.L11emp, ctx.op.L)]), _t("o que o 2D prevê se o núcleo for cortado com o entreferro da busca")]);
  }
  col1.push(sec(_t("Entreferro"), null, kv(r1)));

  // ---- matriz de indutâncias: L na diagonal, M e k fora dela
  if (W.length > 1) {
    const cab = (w, i) => h("th", {}, w.name, h("span", { class: "muted" }, ` (${N[i]} ${_t("esp.")})`));
    const cel = (i, j) => {
      if (i === j) return h("td", { class: "mono dia" }, "L " + uH(m.L[i][i]));
      const k = m.L[i][j] / Math.sqrt(m.L[i][i] * m.L[j][j]);
      return h("td", { class: "mono" }, "M " + uH(m.L[i][j]), h("div", { class: "aj" }, "k " + fx(k, 4)));
    };
    const mat = h("table", { class: "mt m2mat" }, h("thead", {}, h("tr", {}, h("th", {}, "µH"), ...W.map(cab))),
      h("tbody", {}, W.map((w, i) => h("tr", {}, h("th", {}, w.name), ...W.map((_, j) => cel(i, j))))));
    const r2 = [];
    if (isFinite(m.Llk)) r2.push([_t("Dispersão vista de {0}", [W[0].name]), _t("{0} µH (1D: {1} µH, {2})", [uH(m.Llk), uH(v1.Llk), d1(v1.Llk, m.Llk)]), _t("todos os secundários em curto, com as correntes da carga (a do modelo 1D)")]);
    col2.push(sec(_t("Matriz de indutâncias"), _t("campo 2D com o entreferro 2D"), mat,
      h("p", { class: "aj" }, _t("Diagonal: indutância própria L de cada enrolamento, com os outros em aberto. Fora da diagonal: indutância mútua M entre os dois e coeficiente de acoplamento k = M/√(Li·Lj); 1 − k mede a fração do fluxo que não enlaça o outro enrolamento.")),
      r2.length ? kv(r2) : null));
    // ---- circuitos Γ referidos ao 1º enrolamento
    (m.G || []).forEach((t) => {
      const wj = W[t.j];
      col2.push(sec(_t("Circuito Γ {0}–{1} (referido a {0})", [W[0].name, wj.name]), null,
        h("p", { class: "aj" }, _t("Circuito Γ (cantiléver): toda a dispersão no lado de {0}. Reproduz as três indutâncias medidas (L{0}, L{1} e M) sem escolher como dividir a dispersão entre os lados, o que no circuito T com a relação de espiras pode dar valores negativos.", [W[0].name, wj.name])),
        h("div", { class: "imgc", html: circuitoGSVG(W[0].name, wj.name, t) }),
        kv([
          [_t("Lσ"), uH(t.Ls) + " µH", _t("dispersão: o que se mede em {0} com {1} em curto (L{0} − M²/L{1})", [W[0].name, wj.name])],
          [_t("Lm'"), uH(t.Lm) + " µH", _t("magnetização: M²/L{0}; Lσ + Lm' = L{1}", [wj.name, W[0].name])],
          [_t("a"), _t("{0} (espiras: {1})", [fx(t.a, 4), fx(t.n, 4)]), _t("relação do transformador ideal, M/L{0}; difere da de espiras pelo fluxo de {0} que não enlaça {1}", [wj.name, W[0].name])],
        ])));
    });
  }

  // ---- capacitâncias
  const cp = m.cap;
  if (cp) {
    const pF = (c) => (isFinite(c) ? fx(c * 1e12, 1) + " pF" : "—");
    const r5 = W.map((w, i) => [_t("C própria de {0}", [w.name]), pF(cp.C[i]), W.length > 1 ? _t("vista nos terminais de {0}, com os outros enrolamentos em curto ligados ao início dele", [w.name]) : _t("vista nos terminais, com o núcleo flutuante")]);
    for (let i = 0; i < W.length; i++) for (let j = i + 1; j < W.length; j++)
      r5.push([_t("C entre {0} e {1}", [W[i].name, W[j].name]), cp.Cij[i][j] > 1e-16 ? pF(cp.Cij[i][j]) : _t("— (sem camadas vizinhas)"), _t("cada enrolamento em curto, como um nó: a capacitância de isolação entre os dois")]);
    if (W.length > 1) r5.push([_t("C equivalente vista de {0}", [W[0].name]), pF(cp.Ceq), _t("em operação: todos com a mesma tensão por espira e os inícios no mesmo potencial")]);
    col1.push(sec(_t("Capacitâncias"), _t("energia elétrica entre camadas"), kv(r5),
      h("p", { class: "aj" }, _t("Ewald (2026, cap. 5): energia nas camadas isolantes entre camadas de condutores vizinhas e entre a primeira e a última camada e o núcleo, que fica flutuante. Linhas de campo horizontais pelo esmalte, pelo ar e pela fita; potencial crescendo ao longo das espiras de cada camada, em zigue-zague. Supõe-se que todas as bobinas são enroladas no mesmo sentido, cada porção começando pela mesma aba do carretel; o sentido muda a capacitância. Permissividade 3,2 em toda isolação. Não entram a energia entre espiras da mesma camada nem a dos fios de ligação."))));
  }

  // ---- perdas no cobre
  const tp = h("table", { class: "mt m2tab" }, h("thead", {}, h("tr", {}, h("th", {}, _t("Enrolamento")), h("th", {}, _t("2D (W)")), h("th", {}, _t("1D (W)")), h("th", {}, _t("1D vs 2D")))),
    h("tbody", {}, [...W.map((w, i) => h("tr", {}, h("td", {}, w.name + (m.folha[i] ? _t(" (folha: fica o 1D)") : "")), h("td", { class: "mono" }, fx(m.Pw[i], 3)), h("td", { class: "mono" }, fx(v1.Pw[i], 3)), h("td", { class: "mono" }, d1(v1.Pw[i], m.Pw[i])))),
      h("tr", { class: "tot" }, h("td", {}, _t("Total")), h("td", { class: "mono" }, fx(m.Pcu, 3)), h("td", { class: "mono" }, fx(v1.Pcu, 3)), h("td", { class: "mono" }, d1(v1.Pcu, m.Pcu)))]));
  col1.push(sec(_t("Perdas no cobre"), null, tp, h("p", { class: "aj" }, _t("2D: efeito pelicular de Bessel e proximidade pelo campo médio quadrático de cada camada (no litz, também o campo do próprio feixe), com a resistividade na temperatura da camada. 1D: o Modelo de Fr da busca (Construção), na temperatura do 1D. A última coluna diz quanto o 1D difere do 2D."))));

  // ---- temperaturas pela rede térmica
  const t = m.term;
  if (t) {
    const nome = (i) => (i === 0 ? _t("núcleo (corpo)") : i === 1 ? _t("perna central") : t.nomes[i]);
    const r4 = [
      [_t("Temperatura máxima"), _t("{0} °C em {1}", [fx(t.Tmax, 1), nome(t.imax)]) + (t.ok ? "" : _t(" · não convergiu")), _t("nó mais quente da rede")],
      [_t("Elevação ΔT"), _t("{0} °C (1D: {1} °C)", [fx(t.dT, 1), fx(v1.dT, 1)]), _t("sobre o ambiente de {0} °C; o 1D é Rth(Ve)·Ptot", [fx(t.Tamb, 0)])],
      [_t("Perda no núcleo"), _t("{0} W a {1} °C (1D: {2} W a {3} °C)", [fx(m.Pcore, 3), fx(m.Tnuc, 0), fx(v1.Pcore, 3), fx(v1.T, 0)]), _t("equilíbrio eletrotérmico em {0} iterações", [m.iterTerm])],
    ];
    if (t.nucEstimado) r4.push([_t("Superfícies do núcleo"), _t("estimadas pelo Ve"), _t("núcleo fora da tabela de geometria")]);
    const linhas = t.T.map((T, i) => h("tr", { class: i === t.imax ? "quente" : "" }, h("td", {}, nome(i)), h("td", { class: "mono" }, fx(t.Q[i], 3)), h("td", { class: "mono" }, fx(T, 1)), h("td", { class: "mono" }, fx(T - t.Tamb, 1))));
    const tt = h("table", { class: "mt m2tab" }, h("thead", {}, h("tr", {}, h("th", {}, _t("Nó")), h("th", {}, _t("Perda (W)")), h("th", {}, "T (°C)"), h("th", {}, "ΔT (°C)"))), h("tbody", {}, linhas));
    col1.push(sec(_t("Temperaturas"), _t("rede térmica"), kv(r4), tt,
      h("p", { class: "aj" }, _t("Rede de resistências térmicas de Ewald (2026): um nó para o corpo do núcleo, um para a perna central e um por camada, cada um com a sua perda (a do núcleo dividida pelo volume). Condução entre camadas e pelo carretel; convecção natural e radiação nas superfícies. Perdas no cobre e no núcleo recalculadas nas temperaturas da rede até o equilíbrio. Ver Ajuda > Modelos e premissas."))));
  }
  // nota geral: vai para o tooltip do cabeçalho do card (renderDetail)
  modelo2dCard.nota = (_t("Modelo em camadas de Ewald (2026): campo da janela por série de cossenos em cada camada, com o entreferro como folha de corrente, composto em trechos retos e curvos dentro e fora da janela (Schlesinger et al., 2023). Entre parênteses e na coluna 1D, os modelos 1D da busca; o 2D usa o entreferro que ele próprio calcula."));
  return [col2.length ? h("div", { class: "m2g" }, h("div", {}, ...col1), h("div", {}, ...col2)) : h("div", {}, ...col1)];
}
// circuito Γ referido ao 1º enrolamento: Lσ em série, Lm' em derivação e transformador ideal a:1
function circuitoGSVG(n1, n2, t) {
  const v = (x) => fx(x * 1e6, 2) + " µH", e = esc;
  const caixa = (x, y, w, hh) => `<rect x="${x}" y="${y}" width="${w}" height="${hh}" rx="2" fill="#e6edf7" stroke="currentColor" stroke-width="1.3"/>`;
  const yT = 34, yB = 124, xm = 250;
  let s = `<svg class="tcirc" viewBox="0 0 500 150" xmlns="http://www.w3.org/2000/svg" font-family="IBM Plex Sans, sans-serif" font-size="12"><g stroke="currentColor" stroke-width="1.3" fill="none">`;
  s += `<path d="M24 ${yT}H80M180 ${yT}H332V${yT + 14}M24 ${yB}H332V${yB - 14}M${xm} ${yT}V58M${xm} 98V${yB}M368 ${yT + 14}V${yT}H432M368 ${yB - 14}V${yB}H432"/>`;
  s += `<path d="M346 ${yT + 12}V${yB - 12}M354 ${yT + 12}V${yB - 12}"/></g>`;
  s += caixa(80, yT - 8, 100, 16) + caixa(xm - 8, 58, 16, 40);
  // enrolamentos do transformador ideal: 4 espiras entre os terminais (yT + 14 a yB − 14)
  const dd = (yB - yT - 28) / 4;
  const bob = (x, dir) => { let p = ""; for (let k = 0; k < 4; k++) { const y0 = yT + 14 + dd * k; p += `M${x} ${y0}a${dd / 2} ${dd / 2} 0 0 ${dir} 0 ${dd}`; } return `<path d="${p}" fill="none" stroke="currentColor" stroke-width="1.3"/>`; };
  s += bob(332, 1) + bob(368, 0);
  s += `<circle cx="324" cy="${yT + 20}" r="2.6" fill="currentColor"/><circle cx="376" cy="${yT + 20}" r="2.6" fill="currentColor"/>`;
  [[24, yT], [24, yB], [432, yT], [432, yB]].forEach(([x, y]) => (s += `<circle cx="${x}" cy="${y}" r="3.4" fill="#fff" stroke="currentColor" stroke-width="1.3"/>`));
  s += `<g fill="currentColor" text-anchor="middle">`;
  s += `<text x="130" y="${yT - 14}">Lσ</text><text x="130" y="${yT + 24}" class="mono" font-size="11">${v(t.Ls)}</text>`;
  s += `<text x="${xm + 14}" y="76" text-anchor="start">Lm'</text><text x="${xm + 14}" y="91" text-anchor="start" class="mono" font-size="11">${v(t.Lm)}</text>`;
  s += `<text x="350" y="${yT - 14}">${fx(t.a, 3)} : 1</text>`;
  s += `<text x="16" y="${(yT + yB) / 2 + 4}" text-anchor="end">${e(n1)}</text><text x="444" y="${(yT + yB) / 2 + 4}" text-anchor="start">${e(n2)}</text>`;
  s += `<text x="350" y="${yB + 20}" font-size="11">${esc(_t("ideal"))}</text></g></svg>`;
  return s;
}
// ---------------- esquema elétrico: indutor / transformador com pontos, espiras, L e pinos
function pinos(i) { const w = S.wind[i] || {}; return { ini: (w.pIni || "").trim(), fim: (w.pFim || "").trim() }; }
// série cortada (P/2*): pinos livres extras do carretel para ligar as partes de cada enrolamento.
//  Devolve [{ w, pinos: ["P*1", …], esp: [espiras acumuladas até cada junção] }] e o texto de cada um
function pinosExtras(R) {
  const W = S.ctx.wind, out = [];
  W.forEach((wd, w) => {
    const idx = R.toks.map((t, i) => (t.w === w ? i : -1)).filter((i) => i >= 0);
    if (idx.length < 2 || !R.toks[idx[0]].x) return;
    let cum = 0;
    const esp = idx.slice(0, -1).map((i) => (cum += R.toks[i].T));
    const pinos = esp.map((_, j) => `${wd.name}*${j + 1}`);
    out.push({ w, pinos, esp, txt: _t("{0}: {1} pino(s) livre(s) extra(s) no carretel ({2}) para ligar em série as {3} partes cortadas", [wd.name, pinos.length, pinos.join(", "), idx.length]) });
  });
  return out;
}
// esquema elétrico: o 1º enrolamento à esquerda, os demais à direita, com pontos de início, espiras e pinos
function diagramSVG(R) {
  const ctx = S.ctx, W = ctx.wind, N = R.d.N, nW = W.length;
  const Wd = 560, top = 34, hp = nW > 1 ? Math.max(110, Math.min(220, 70 * (nW - 1) + 22 * (nW - 2))) : 110;
  const right = W.slice(1).map((w, k) => k + 1);
  const hs = nW > 1 ? (hp - 22 * (right.length - 1)) / right.length : 0;
  // pinos extras: lista quebrada em linhas que cabem na largura (fonte mono de 10,5 px ≈ 6,4 px por caractere)
  const extras = pinosExtras(R), nEx = extras.length, linEx = [];
  if (nEx) {
    const maxC = Math.floor((Wd - 20) / 6.4);
    let cur = _t("Pinos livres extras (tracejado):");
    extras.map((e) => e.pinos.join(", ")).forEach((p, k, a) => { const t = p + (k < a.length - 1 ? ";" : ""); if ((cur + " " + t).length > maxC) { linEx.push(cur); cur = t; } else cur += " " + t; });
    linEx.push(cur, _t("fim de uma parte e início da seguinte"));
  }
  const H = top + hp + 34 + linEx.length * 15;
  const xL = nW > 1 ? 210 : 250, xR = 350, xc1 = nW > 1 ? 272 : 290, xc2 = xc1 + 8;
  let s = `<svg class="diag" viewBox="0 0 ${Wd} ${H}" xmlns="http://www.w3.org/2000/svg">`;
  const coil = (x, y0, y1, dir, col) => {
    const nb = Math.max(3, Math.min(6, Math.round((y1 - y0) / 18))), r = (y1 - y0) / (2 * nb), pts = [];
    for (let k = 0; k < nb; k++) { const yc = y0 + r + 2 * k * r; for (let j = 0; j <= 12; j++) { const th = -Math.PI / 2 + (Math.PI * j) / 12; pts.push(`${(x + dir * r * Math.cos(th)).toFixed(2)},${(yc + r * Math.sin(th)).toFixed(2)}`); } }
    return `<polyline points="${pts.join(" ")}" fill="none" stroke="${col}" stroke-width="2.2"/>`;
  };
  const term = (x, y, lab, anchor) => {
    let t = `<circle cx="${x}" cy="${y}" r="3.6" fill="#ffffff" stroke="#1c2127" stroke-width="1.4"/>`;
    if (lab) t += `<text class="dpin" x="${anchor === "end" ? x - 8 : x + 8}" y="${y + 4}" text-anchor="${anchor}">${esc(_t("pino {0}", [lab]))}</text>`;
    return t;
  };
  const wind = (i, x, y0, y1, dir, xt) => {
    const col = COLORS[i % COLORS.length], p = pinos(i);
    let t = coil(x, y0, y1, dir, col);
    // série cortada: cada junção entre partes sai num pino livre extra (derivação na bobina)
    const ex = extras.find((e) => e.w === i);
    if (ex) ex.esp.forEach((n, j) => {
      const y = y0 + ((y1 - y0) * n) / N[i];
      t += `<line x1="${x}" y1="${y}" x2="${xt}" y2="${y}" stroke="#1c2127" stroke-width="1.2" stroke-dasharray="4 3"/>` + term(xt, y, ex.pinos[j], xt < x ? "end" : "start");
    });
    t += `<line x1="${x}" y1="${y0}" x2="${xt}" y2="${y0}" stroke="#1c2127" stroke-width="1.4"/><line x1="${x}" y1="${y1}" x2="${xt}" y2="${y1}" stroke="#1c2127" stroke-width="1.4"/>`;
    const anc = xt < x ? "end" : "start";
    t += term(xt, y0, p.ini, anc) + term(xt, y1, p.fim, anc);
    if (nW > 1) t += `<circle cx="${x - dir * 12}" cy="${y0 + 8}" r="3.4" fill="#1c2127"/>`;
    const lx = x + (dir > 0 ? -1 : 1) * 30, la = dir > 0 ? "end" : "start";
    if (ex) {
      // com derivações: nome e espiras numa linha só, no maior trecho entre elas (fora das linhas)
      const ys = [y0, ...ex.esp.map((n) => y0 + ((y1 - y0) * n) / N[i]), y1];
      let k = 0;
      for (let j = 1; j < ys.length - 1; j++) if (ys[j + 1] - ys[j] > ys[k + 1] - ys[k]) k = j;
      t += `<text class="dt1" x="${lx}" y="${(ys[k] + ys[k + 1]) / 2 + 5}" text-anchor="${la}" fill="${col}">${esc(W[i].name)} · ${_t("{0} esp.", [N[i]])}</text>`;
      return t;
    }
    const ym = (y0 + y1) / 2;
    t += `<text class="dt1" x="${lx}" y="${ym - 4}" text-anchor="${la}" fill="${col}">${esc(W[i].name)}</text><text class="dt2" x="${lx}" y="${ym + 12}" text-anchor="${la}">${_t("{0} esp.", [N[i]])}</text>`;
    return t;
  };
  // núcleo
  s += `<line x1="${xc1}" y1="${top - 8}" x2="${xc1}" y2="${top + hp + 8}" stroke="#1c2127" stroke-width="1.6"/><line x1="${xc2}" y1="${top - 8}" x2="${xc2}" y2="${top + hp + 8}" stroke="#1c2127" stroke-width="1.6"/>`;
  s += wind(0, xL, top, top + hp, 1, nW > 1 ? 90 : 130);
  right.forEach((i, k) => { const y0 = top + k * (hs + 22); s += wind(i, xR, y0, y0 + hs, -1, 470); });
  s += `<text class="dt2" x="${(xc1 + xc2) / 2}" y="${top + hp + 26}" text-anchor="middle">${esc(R.core.n)} · ${esc(R.mat.n)} · L(${esc(W[0].name)}) = ${fx((MODELOS.nucleo.semEntreferro(ctx) ? R.ce.gap.AL * R.d.N[0] * R.d.N[0] * 1e-9 : ctx.op.L) * 1e6, 1)} µH${R.ce.gap ? ` · AL ${fx(R.ce.gap.AL, 0)} ${_t("nH/esp²")}` : ""}</text>`;
  if (nW > 1) s += `<text class="dpin" x="${(xc1 + xc2) / 2}" y="${top - 16}" text-anchor="middle">${_t("• = início do enrolamento (mesmo sentido)")}</text>`;
  linEx.forEach((l, k) => (s += `<text class="dpin" x="${Wd / 2}" y="${top + hp + 46 + 15 * k}" text-anchor="middle">${esc(l)}</text>`));
  s += "</svg>";
  return s;
}
// legenda do corte: cada passo de bobinagem com espiras, fio e camadas
function legendBox(R) {
  const W = S.ctx.wind;
  return h("div", { class: "leg" }, R.toks.map((t, i) => {
    const pc = R.pcs[i];
    return h("div", {}, h("span", { class: "dot", style: `background:${COLORS[t.w % COLORS.length]}` }),
      h("b", {}, `${i + 1}. ${MODELOS.arranjos.rotuloPorcao(t, W)}`), _t(" {0} esp. · {1} · {2} camada(s) [{3}], máx. {4}/camada", [t.T, pc.wire.label, pc.layers.length, pc.layers.join("+"), pc.tpl]));
  }));
}
// tabela por enrolamento: espiras, fio, corrente, J, Rcc, Fr e perda no cobre
function windTable(R) {
  const W = S.ctx.wind;
  const t = h("table", { class: "mt" }, h("thead", {}, h("tr", {}, [_t("Enrolamento"), "N", _t("Fio"), "Irms A", "J A/mm²", _t("Rcc mΩ"), "Fr", "Pcu mW"].map((x) => h("th", {}, x)))));
  const tb = h("tbody");
  W.forEach((w, i) => {
    tb.append(h("tr", {}, h("td", {}, h("span", { class: "dot", style: `background:${COLORS[i % COLORS.length]}` }), w.name),
      h("td", { class: "mono" }, R.d.N[i]), h("td", {}, R.d.wires[i].label), h("td", { class: "mono" }, fx(R.ws.sp[i].Irms, 3)),
      h("td", { class: "mono" }, fx(R.J[i], 2)), h("td", { class: "mono" }, fx(R.Rdc[i] * 1e3, 0)), h("td", { class: "mono" }, fx(R.Fr[i], 2)), h("td", { class: "mono" }, fx(R.Pw[i] * 1e3, 0))));
  });
  t.append(tb);
  return t;
}
// tabela de grandezas do núcleo e do cobre (ΔB, Bsat, Pv, entreferro, δ, espira junto ao carretel)
function coreTable(R) {
  const c = R.ce, ctx = S.ctx;
  const rows = [
    [_t("ΔB (pico a pico)"), fx(c.dB, 3) + " T"],
    [_t("Bsat do material (quente)"), fx(R.mat.Bsat, 2) + " T"], [_t("Modelo de perdas"), c.lossModel],
    [_t("Perda volumétrica"), fx(c.Pv / 1e3, 0) + _t(" kW/m³")],
    [_t("Entreferro sem / com espraiamento"), fx(c.gap.lg0 * 1e3, 2) + " / " + fx(c.gap.lg * 1e3, 2) + " mm"], [_t("Fator de espraiamento"), fx(c.gap.F, 3)],
    ...(R.v1d && R.lg > 0 ? [[_t("Entreferro pelo modelo 2D"), fx(R.lg * 1e3, 3) + " mm"]] : []),
    [_t("Profundidade pelicular δ"), fx(ctx.delta1 * 1e3, 3) + " mm"],
    [_t("Espira junto ao carretel"), (() => {
      const Cm = MODELOS.comprimento, g = Cm.tubo(R.core), M0 = Cm.espiraInterna(R.core) * 1e3;
      return fx(M0, 1) + " mm (" + (g.forma === "redondo" ? _t("tubo Ø{0}", [fx(g.A, 2)]) : g.forma === "retangular" ? _t("tubo {0} × {1}", [fx(g.A, 2), fx(g.B, 2)]) : g.forma === "oblongo" ? _t("tubo oblongo {0} × {1}", [fx(g.A, 2), fx(g.B, 2)]) : _t("de lN − π·h")) + _t("), +2π por mm de altura");
    })()],
  ];
  return h("table", { class: "mt kv2" }, h("tbody", {}, rows.map(([a, b]) => h("tr", {}, h("td", {}, a), h("td", { class: "mono" }, b)))));
}

// ---------------- desenho
function drawSection(R) {
  const C = S.ctx.cons, core = R.core;
  const b = core.b, hh = core.h, lg = R.ce.gap.ok ? MODELOS.avaliador.entreferro(R) * 1e3 : 0;
  const tw = 0.6, tf = 0.8, clr = 0.5;
  const Wr = hh + tw + clr, Wa = b + 2 * tf;
  const cl = Math.max(2.5, core.shape === "round" ? Math.sqrt((4 * core.Ae) / Math.PI) / 2 : Math.sqrt(core.Ae) / 2);
  const ow = cl * 0.75, yk = cl * 0.7;
  // --- vista completa (miniatura), deitada como a meia seção: axial na horizontal, radial na vertical
  //  as coordenadas continuam (x = radial, y = axial); T e rect fazem a troca de eixos na tela
  const fullW = 2 * (ow + Wr + cl), fullH = Wa + 2 * yk;
  const VW = 860, VHmax = 330;
  const sT = Math.min(200 / fullH, (VHmax - 60) / fullW);
  // meia seção ampliada (escala calculada aqui para achar a altura útil do desenho)
  const zx0 = 230, zW = VW - zx0 - 10, legC = 2.4, legO = 1.8, yz = 1.4;
  const za = Wa + 2 * yz, zr_ = legC + Wr + legO;
  const sZ = Math.min(zW / za, (VHmax - 50) / zr_);
  // altura do SVG = maior das duas vistas (com legenda); cada vista centrada verticalmente nela
  const ex = pinosExtras(R), hEx = ex.length * 14;
  const hT = fullW * sT + 18, hZ = zr_ * sZ + 22, VH = Math.ceil(Math.max(hT, hZ) + 16) + hEx;
  const ox = 10 + (200 - fullH * sT) / 2, oy = (VH - hEx - hT) / 2;
  let s = `<svg viewBox="0 0 ${VW} ${VH}" class="sect" xmlns="http://www.w3.org/2000/svg">
  <defs><pattern id="hat" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="5" stroke="#7a7f87" stroke-width="1.2"/></pattern>
  <pattern id="mg" width="4" height="4" patternUnits="userSpaceOnUse" patternTransform="rotate(-45)"><line x1="0" y1="0" x2="0" y2="4" stroke="#9fb2cc" stroke-width="1"/></pattern></defs>`;
  const T = (x, y) => [ox + y * sT, oy + x * sT];
  const rect = (x, y, w, hgt, cls, extra = "") => { const [a, c] = T(x, y); return `<rect x="${a.toFixed(2)}" y="${c.toFixed(2)}" width="${(hgt * sT).toFixed(2)}" height="${(w * sT).toFixed(2)}" class="${cls}" ${extra}/>`; };
  s += rect(0, 0, fullW, fullH, "core");
  const winL = ow, winR = ow + Wr + 2 * cl;
  s += rect(winL, yk, Wr, Wa, "win") + rect(winR, yk, Wr, Wa, "win");
  if (lg > 0) s += rect(ow + Wr, yk + Wa / 2 - lg / 2, 2 * cl, lg, "gap");
  // bandas de enrolamento
  R.toks.forEach((t, i) => {
    const p = R.st.pos[i], col = COLORS[t.w % COLORS.length];
    const x0 = p.x0 * 1e3 + tw, bl = p.bl * 1e3;
    s += rect(ow + Wr - x0 - bl, yk + tf + C.margin * 1e3, bl, b - 2 * C.margin * 1e3, "", `fill="${col}" fill-opacity="0.8"`);
    s += rect(winR + x0, yk + tf + C.margin * 1e3, bl, b - 2 * C.margin * 1e3, "", `fill="${col}" fill-opacity="0.8"`);
  });
  const [lx, ly] = T(fullW, fullH / 2);
  s += `<text x="${lx}" y="${ly + 14}" text-anchor="middle" class="ax">${esc(core.n)}${lg > 0 ? " · gap " + fx(lg, 2) + " mm" : ""}</text>`;
  // --- meia seção ampliada, deitada: eixo axial na horizontal, radial na vertical (perna central embaixo)
  const zox = zx0 + (zW - za * sZ) / 2, zoy = (VH - hEx - hZ) / 2;
  const Z = (ax, rd) => [zox + ax * sZ, zoy + (zr_ - rd) * sZ];
  const zr = (ax, rd, da, dr, cls, extra = "") => { const [a, c] = Z(ax, rd + dr); return `<rect x="${a.toFixed(2)}" y="${c.toFixed(2)}" width="${Math.max(0.3, da * sZ).toFixed(2)}" height="${Math.max(0.3, dr * sZ).toFixed(2)}" class="${cls}" ${extra}/>`; };
  s += zr(0, 0, za, zr_, "core");
  s += zr(yz, legC, Wa, Wr, "win");
  if (lg > 0) { s += zr(yz + Wa / 2 - lg / 2, 0, lg, legC, "gap"); const [a, c] = Z(yz + Wa / 2, legC / 2); s += `<text x="${a + lg * sZ / 2 + 4}" y="${c + 3}" class="gapt" fill="#fff">gap ${fx(lg, 2)} mm</text>`; }
  s += zr(yz, legC, Wa, tw, "bob") + zr(yz, legC + tw, tf, Wr - tw - clr * 0.3, "bob") + zr(yz + Wa - tf, legC + tw, tf, Wr - tw - clr * 0.3, "bob");
  const X0 = legC + tw, Y0 = yz + tf, mg = C.margin * 1e3, beff = b - 2 * mg;
  if (mg > 0) s += zr(Y0, X0, mg, hh, "", `fill="url(#mg)"`) + zr(Y0 + b - mg, X0, mg, hh, "", `fill="url(#mg)"`);
  { const [a, c] = Z(Y0, X0 + hh); const [a2] = Z(Y0 + b, 0); s += `<line x1="${a}" x2="${a2}" y1="${c}" y2="${c}" stroke="#b91c1c" stroke-dasharray="4 3" stroke-width="1"/>`; }
  const tape = C.ntape * C.ttape * 1e3;
  R.toks.forEach((t, i) => {
    const pc = R.pcs[i], p = R.st.pos[i], w = pc.wire, col = COLORS[t.w % COLORS.length];
    const px = X0 + p.x0 * 1e3;
    pc.info.forEach((L) => {
      const xc = px + (L.x0 + L.rad / 2) * 1e3 * C.bulge;
      if (w.kind === "foil") { s += zr(Y0 + mg, xc - (w.t * 1e3) / 2, beff, w.t * 1e3, "", `fill="${col}"`); return; }
      const n = L.turns, wax = w.wax * 1e3;
      const pitch = C.fill === "full" ? wax / C.kpack : beff / n;
      for (let j = 0; j < n; j++) {
        const yc = Y0 + mg + pitch * (j + 0.5);
        for (let k = 0; k < w.npar; k++) {
          const yy = yc + (k - (w.npar - 1) / 2) * w.dout * 1e3;
          const [a, c] = Z(yy, xc), ro = (w.dout * 1e3 * sZ) / 2, ri = (w.dcu * 1e3 * sZ) / 2;
          if (w.kind === "litz") s += `<circle cx="${a.toFixed(2)}" cy="${c.toFixed(2)}" r="${ro.toFixed(2)}" fill="${col}" fill-opacity="0.35" stroke="${col}" stroke-width="0.8"/><circle cx="${a.toFixed(2)}" cy="${c.toFixed(2)}" r="${(ro * 0.55).toFixed(2)}" fill="none" stroke="${col}" stroke-dasharray="1.2 1.2" stroke-width="0.8"/>`;
          else s += `<circle cx="${a.toFixed(2)}" cy="${c.toFixed(2)}" r="${ro.toFixed(2)}" fill="${w.kind === "tiw" ? "#bcd3f2" : "#e6ecf5"}" stroke="#7c6a4a" stroke-width="0.3"/><circle cx="${a.toFixed(2)}" cy="${c.toFixed(2)}" r="${ri.toFixed(2)}" fill="${col}"/>`;
        }
      }
    });
    const [la, lc] = Z(yz * 0.5, px + (p.bl * 1e3) / 2);
    s += `<text x="${la}" y="${lc + 4}" text-anchor="middle" class="pl" fill="#fff">${i + 1}</text>`;
    s += zr(yz * 0.15, px, yz * 0.12, p.bl * 1e3, "", `fill="${col}"`);
    if (i < R.toks.length - 1 && tape > 0) s += zr(Y0, px + p.bl * 1e3, b, tape, "tape");
  });
  const outT = C.nout * C.ttape * 1e3;
  if (outT > 0) s += zr(Y0, X0 + R.build * 1e3 - outT, b, outT, "tape");
  { const [a, c] = Z(za / 2, 0); s += `<text x="${a}" y="${c + 16}" text-anchor="middle" class="ax">${_t("largura útil {0} mm · altura útil {1} mm (tracejado) · ocupada {2} mm · perna central embaixo", [fx(b, 1), fx(hh, 2), fx(R.build * 1e3, 2)])}</text>`; }
  ex.forEach((e, k) => { s += `<text x="${VW / 2}" y="${VH - hEx + 10 + 14 * k}" text-anchor="middle" class="ax">${esc(e.txt)}</text>`; });
  s += "</svg>";
  return s;
}
// perfil de força magnetomotriz ao longo da altura da janela (por A·esp do 1º enrolamento);
// as áreas coloridas mostram a contribuição de cada porção
function mmfSVG(R, Wc) {
  const C = S.ctx.cons, W = Math.max(360, Math.round(Wc || 520)), H = 170, m = { l: 40, r: 10, t: 8, b: 26 };
  const pts = [];
  const tape = C.ntape * C.ttape;
  R.toks.forEach((t, i) => {
    const pc = R.pcs[i], p = R.st.pos[i];
    pc.info.forEach((L) => {
      const x0 = p.x0 + L.x0 * C.bulge, xr = x0 + L.rad * C.bulge, gap = (L.rad - L.hcu) / 2 * C.bulge;
      pts.push([x0, L.F1, t.w], [x0 + gap, L.F1, t.w], [xr - gap, L.F2, t.w], [xr, L.F2, t.w]);
    });
    if (i < R.toks.length - 1 && tape > 0) { const xe = p.x0 + p.bl; pts.push([xe + tape, pc.FbEnd, -1]); }
  });
  if (!pts.length) return "";
  const N1 = R.d.N[0];
  const xs = pts.map((p) => p[0]), ys = pts.map((p) => p[1] / N1);
  const x1 = Math.max(R.build, ...xs), y0 = Math.min(0, ...ys), y1 = Math.max(0.05, ...ys);
  const X = (v) => m.l + (v / x1) * (W - m.l - m.r), Y = (v) => H - m.b - ((v - y0) / (y1 - y0)) * (H - m.t - m.b);
  let s = `<svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" class="mmf" xmlns="http://www.w3.org/2000/svg">`;
  [y0, 0, y1].forEach((v) => { s += `<line x1="${m.l}" x2="${W - m.r}" y1="${Y(v)}" y2="${Y(v)}" class="grid"/><text x="${m.l - 5}" y="${Y(v) + 3}" text-anchor="end" class="ax">${fx(v, 2)}</text>`; });
  for (let k = 0; k <= 4; k++) { const v = (x1 * k) / 4; s += `<text x="${X(v)}" y="${H - m.b + 13}" text-anchor="middle" class="ax">${fx(v * 1e3, 2)}</text>`; }
  s += `<text x="${(W + m.l) / 2}" y="${H - 2}" text-anchor="middle" class="axl">${_t("posição radial a partir do carretel (mm)")}</text>`;
  // áreas por porção
  let seg = [];
  const flush = () => { if (seg.length > 1) { const w = seg[0][2]; const d = `M${X(seg[0][0])},${Y(0)} ` + seg.map((p) => `L${X(p[0]).toFixed(1)},${Y(p[1] / N1).toFixed(1)}`).join(" ") + ` L${X(seg[seg.length - 1][0])},${Y(0)} Z`; s += `<path d="${d}" fill="${w >= 0 ? COLORS[w % COLORS.length] : "#999"}" fill-opacity="0.25"/>`; } seg = []; };
  pts.forEach((p) => { if (seg.length && seg[seg.length - 1][2] !== p[2]) { const last = seg[seg.length - 1]; flush(); seg.push([last[0], last[1], p[2]]); } seg.push(p); });
  flush();
  s += `<polyline fill="none" stroke="#111" stroke-width="1.4" points="${pts.map((p) => X(p[0]).toFixed(1) + "," + Y(p[1] / N1).toFixed(1)).join(" ")}"/>`;
  s += "</svg>";
  return s;
}

// ---------------- ocupação na placa: vista de cima (XY) e lateral (XZ) com cotas, mesma escala
function footprintSVG(R, Wc) {
  const fp = R.fp, core = R.core, X = fp.x, Y = fp.y, Z = fp.z;
  const W = Math.max(380, Math.min(640, Math.round(Wc || 520)));
  const pcb = 1.6, pin = 3.5;                  // placa e pinos só ilustrativos (mm)
  const m = { l: 44, r: 46, t: 30 }, gapV = 80, dimGap = 22;
  const hMax = Math.max(Y, Z);
  const s = Math.min((W - m.l - m.r - gapV) / (2 * X), 190 / hMax);
  const yBot = m.t + hMax * s;                 // base comum das duas vistas (face da placa)
  const yDim = yBot + Math.max(dimGap, (pcb + pin) * s + 10);
  const H = Math.round(yDim + 42);
  // as duas vistas (com o vão entre elas) centradas na largura disponível
  const xa = m.l + Math.max(0, (W - m.l - m.r - (2 * X * s + gapV)) / 2), xb = xa + X * s + gapV;
  const f1 = (v) => fx(v, 1);
  const tick = (x, y) => `<line x1="${x - 3.5}" y1="${y + 3.5}" x2="${x + 3.5}" y2="${y - 3.5}" stroke="#1c2127" stroke-width="1.1"/>`;
  // cota horizontal de x0 a x1 na altura y, com linhas de chamada desde yObj
  const dimH = (x0, x1, y, yObj, txt) =>
    `<line x1="${x0}" y1="${yObj + 2}" x2="${x0}" y2="${y + 5}" stroke="#8a93a3" stroke-width="0.7"/><line x1="${x1}" y1="${yObj + 2}" x2="${x1}" y2="${y + 5}" stroke="#8a93a3" stroke-width="0.7"/>` +
    `<line x1="${x0}" y1="${y}" x2="${x1}" y2="${y}" stroke="#1c2127" stroke-width="0.9"/>${tick(x0, y)}${tick(x1, y)}` +
    `<text x="${(x0 + x1) / 2}" y="${y + 14}" text-anchor="middle" class="fpd">${txt}</text>`;
  // cota vertical de y0 a y1 na posição x, com linhas de chamada desde xObj; lado = -1 (esq.) ou 1 (dir.)
  const dimV = (y0, y1, x, xObj, txt, lado) =>
    `<line x1="${xObj - 2 * lado}" y1="${y0}" x2="${x + 5 * lado}" y2="${y0}" stroke="#8a93a3" stroke-width="0.7"/><line x1="${xObj - 2 * lado}" y1="${y1}" x2="${x + 5 * lado}" y2="${y1}" stroke="#8a93a3" stroke-width="0.7"/>` +
    `<line x1="${x}" y1="${y0}" x2="${x}" y2="${y1}" stroke="#1c2127" stroke-width="0.9"/>${tick(x, y0)}${tick(x, y1)}` +
    `<text x="${x + (lado < 0 ? -4 : 13)}" y="${(y0 + y1) / 2}" text-anchor="middle" class="fpd" transform="rotate(-90 ${x + (lado < 0 ? -4 : 13)} ${(y0 + y1) / 2})">${txt}</text>`;
  let s0 = `<svg viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" class="fp" xmlns="http://www.w3.org/2000/svg">`;
  s0 += `<defs><pattern id="fpH" width="5" height="5" patternUnits="userSpaceOnUse" patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="5" stroke="#9fb7a0" stroke-width="1"/></pattern></defs>`;
  // ---- vista de cima (XY)
  const yTop = yBot - Y * s, cx = xa + (X * s) / 2, cy = yBot - (Y * s) / 2;
  s0 += `<text x="${cx}" y="${m.t - 14}" text-anchor="middle" class="axl">${_t("vista de cima (XY)")}</text>`;
  s0 += `<rect x="${xa}" y="${yTop}" width="${X * s}" height="${Y * s}" fill="#dfe6f0" stroke="#5b6b84" stroke-width="1.2" rx="1.5"/>`;
  s0 += `<line x1="${cx - 6}" y1="${cy}" x2="${cx + 6}" y2="${cy}" stroke="#1c2127" stroke-width="0.6"/><line x1="${cx}" y1="${cy - 6}" x2="${cx}" y2="${cy + 6}" stroke="#1c2127" stroke-width="0.6"/>`;
  s0 += dimH(xa, xa + X * s, yDim, yBot, `X ${f1(X)} mm`);
  s0 += dimV(yTop, yBot, xa - 18, xa, `Y ${f1(Y)} mm`, -1);
  // ---- vista lateral (XZ)
  const zTop = yBot - Z * s, cx2 = xb + (X * s) / 2;
  s0 += `<text x="${cx2}" y="${m.t - 14}" text-anchor="middle" class="axl">${_t("vista lateral (XZ)")}</text>`;
  s0 += `<rect x="${xb - 10}" y="${yBot}" width="${X * s + 20}" height="${pcb * s}" fill="url(#fpH)" stroke="#6f8f70" stroke-width="0.8"/>`;
  const np = Math.max(2, Math.min(8, Math.round(X / 5)));
  for (let k = 0; k < np; k++) { const px = xb + ((k + 0.5) * X * s) / np; s0 += `<line x1="${px}" y1="${yBot}" x2="${px}" y2="${yBot + (pcb + pin) * s}" stroke="#7c6a4a" stroke-width="1.2"/>`; }
  s0 += `<rect x="${xb}" y="${zTop}" width="${X * s}" height="${Z * s}" fill="#dfe6f0" stroke="#5b6b84" stroke-width="1.2" rx="1.5"/>`;
  s0 += `<line x1="${cx2}" y1="${zTop - 4}" x2="${cx2}" y2="${yBot + 4}" stroke="#1c2127" stroke-width="0.5" stroke-dasharray="6 2 1 2"/>`;
  s0 += `<text x="${xb + X * s + 14}" y="${yBot + pcb * s + 4}" class="ax">${_t("placa")}</text>`;
  s0 += dimH(xb, xb + X * s, yDim, yBot + (pcb + pin) * s, `X ${f1(X)} mm`);
  s0 += dimV(zTop, yBot, xb + X * s + 18, xb + X * s, `Z ${f1(Z)} mm`, 1);
  // resumo
  const est = [fp.estimado ? _t("X e Y estimados pelo Ve") : "", fp.zEstimado ? _t("Z estimado pelo Ve") : ""].filter(Boolean).join(" · ");
  s0 += `<text x="${W / 2}" y="${H - 6}" text-anchor="middle" class="ax">${_t("área {0} cm² · volume ocupado {1} cm³", [fx(fp.area / 100, 2), fx(fp.volume / 1000, 1)])}${est ? " · " + est : ""}${_t(" · pinos e placa ilustrativos")}</text>`;
  s0 += "</svg>";
  return s0;
}

// ---------------- editor manual
function editor(R, embedded) {
  const ctx = S.ctx, d = R.d, W = ctx.wind;
  const upd = () => { S.cur = MODELOS.avaliador.avaliar({ ...d, wires: d.wires.slice(), N: d.N.slice() }, ctx); if (ctx.opt.m2d && S.cur.pcs) MODELOS.modelo2d.aplicar(S.cur, ctx); S.cur._edited = true; renderDetail(); };
  const coreS = h("select", { onchange: (e) => { d.ci = +e.target.value; upd(); } }, CORES.map((c, i) => h("option", { value: i, selected: i === d.ci }, c.n)));
  const matS = h("select", { onchange: (e) => { d.mi = +e.target.value; upd(); } }, MATS.map((m, i) => h("option", { value: i, selected: i === d.mi }, m.n)));
  const arrI = h("input", { type: "text", class: "wide", value: MODELOS.arranjos.rotulo(d.arr, W), onchange: (e) => { const a = MODELOS.arranjos.interpretar(e.target.value, W); if (a) { d.arr = a; upd(); } else e.target.classList.add("err"); } });
  const rows = W.map((w, i) => {
    const wr = d.wires[i];
    const p = { kind: wr.kind, awg: wr.kind === "round" ? wr.awg : 26, tiw: wr.kind === "tiw" ? wr.nome : (WIRES.tiw[0] || {}).nome, litz: wr.kind === "litz" ? wr.nome : (WIRES.litz[0] || {}).nome, foil: (WIRES.foil.find((r) => Math.abs(r.d - (wr.t || 0.1e-3)) < 1e-7) || WIRES.foil[0] || {}).nome, npar: wr.npar || 1, t: (wr.t || 0.1e-3) * 1e3 };
    const rebuild = () => {
      const q = p.kind === "round" ? { awg: +p.awg } : p.kind === "tiw" ? { nome: p.tiw } : p.kind === "litz" ? { nome: p.litz } : { t: (WIRES.foil.find((r) => r.nome === p.foil) || WIRES.foil[0] || { d: p.t * 1e-3 }).d };
      d.wires[i] = MODELOS.fio.criar(p.kind, { ...q, npar: +p.npar }, ctx.cons); upd();
    };
    const pick = (key, list, lab) => h("label", { class: "mini" }, lab, h("select", { onchange: (e) => { p[key] = e.target.value; rebuild(); } }, list.map((o) => h("option", { value: o[0], selected: String(o[0]) === String(p[key]) }, o[1]))));
    const ctl = p.kind === "round" ? pick("awg", WIRES.round.map((r) => [r.awg, r.nome]), _t("fio"))
      : p.kind === "tiw" ? pick("tiw", WIRES.tiw.map((r) => [r.nome, r.nome]), _t("fio"))
        : p.kind === "litz" ? pick("litz", WIRES.litz.map((r) => [r.nome, r.nome + " (" + _t("{0} fios", [r.n]) + ")"]), _t("cordão"))
          : pick("foil", WIRES.foil.map((r) => [r.nome, r.nome]), _t("folha"));
    const n = h("input", { type: "number", class: "n3", value: d.N[i], step: 1, onchange: (e) => { d.N[i] = Math.max(1, Math.round(+e.target.value)); upd(); } });
    return h("tr", {}, h("td", {}, h("span", { class: "dot", style: `background:${COLORS[i % COLORS.length]}` }), w.name), h("td", {}, n),
      h("td", {}, sel(p, "kind", { round: _t("esmaltado"), tiw: "TIW", litz: "litz", foil: _t("folha") }, rebuild)),
      h("td", {}, ctl),
      h("td", {}, p.kind !== "foil" ? h("label", { class: "mini" }, _t("paralelo"), num(p, "npar", { step: 1, cls: "n3", on: rebuild })) : ""));
  });
  return h("div", { class: embedded ? "ed edin" : "card ed" }, h("div", { class: "ch" }, h("b", {}, _t("Editar este projeto")), h("span", { class: "muted" }, _t(" — qualquer mudança recalcula na hora (usa as entradas atuais de construção e metas)"))),
    h("div", { class: "row" }, field(_t("Núcleo"), coreS, ""), field(_t("Material"), matS, "")), h("div", { class: "row" }, h("label", { class: "fld arrf" }, h("span", { class: "fl" }, _t("Arranjo (do carretel para fora)")), arrI)),
    h("table", { class: "mt" }, h("thead", {}, h("tr", {}, [_t("Enrolamento"), "N", _t("Tipo"), "", ""].map((x) => h("th", {}, x)))), h("tbody", {}, rows)));
}

// pinos de um passo: início no 1º passo do enrolamento, fim no último
//  ramo em paralelo (P‖2): todos os ramos nos mesmos pinos de início e fim do enrolamento;
//  série cortada (P/2*): a parte j termina num pino livre "P*j", onde começa a parte j+1
function pinosPasso(R, i) {
  const t = R.toks[i], idx = R.toks.map((x, j) => (x.w === t.w ? j : -1)).filter((j) => j >= 0);
  const p = pinos(t.w), j = idx.indexOf(i), first = t.p > 1 || j === 0, last = t.p > 1 || j === idx.length - 1;
  const livre = (n) => `${S.ctx.wind[t.w].name}*${n}`;
  const a = first ? p.ini : t.x ? livre(j) : "", b = last ? p.fim : t.x ? livre(j + 1) : "";
  const txt = [a ? _t("início no pino {0}", [a]) : "", b ? _t("fim no pino {0}", [b]) : ""].filter(Boolean).join(", ");
  return { a, b, txt, cell: a || b ? `${a || "…"} – ${b || "…"}` : "" };
}
// ---------------- figura das cotas da tabela de núcleos (formulário de acrescentar), conforme a perna
// sem núcleo: só os nomes das cotas (formulário); com núcleo: nome e valor de cada cota
// semPlaca: sem a vista "na placa" (o detalhe do projeto já tem o card Ocupação na placa)
function figNucleo(shape, core, semPlaca) {
  const v = (nome, x, d = 1) => (core && isFinite(x) && x > 0 ? `${nome} ${fx(x, d)}` : nome);
  const ln = (x1, y1, x2, y2, ex = "") => `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="#1c2127" ${/stroke-width/.test(ex) ? "" : 'stroke-width="0.9" '}${ex}/>`;
  const tx = (x, y, t, a = "middle", cl = "fpd") => `<text x="${x}" y="${y}" text-anchor="${a}" class="${cl}">${t}</text>`;
  const dH = (x0, x1, y, t, abaixo = false) => ln(x0, y, x1, y) + ln(x0, y - 4, x0, y + 4) + ln(x1, y - 4, x1, y + 4) + tx((x0 + x1) / 2, abaixo ? y + 13 : y - 5, t);
  const dV = (y0, y1, x, t, lado = 1) => ln(x, y0, x, y1) + ln(x - 4, y0, x + 4, y0) + ln(x - 4, y1, x + 4, y1) + tx(x + 6 * lado, (y0 + y1) / 2 + 4, t, lado > 0 ? "start" : "end");
  const ext = 'stroke-dasharray="2 2" stroke-width="0.6"';
  const nucleo = 'fill="#c9ced6" stroke="#5b6b84" stroke-width="1.1"', corpo = 'fill="#dfe6f0" stroke="#5b6b84" stroke-width="1"';
  const cobre = 'fill="#e8b66a" fill-opacity="0.45" stroke="#b07a2a" stroke-dasharray="4 3"';
  let s = `<svg viewBox="0 0 ${semPlaca ? 660 : 940} 222" class="figc"${semPlaca ? ' style="max-width:660px"' : ""} xmlns="http://www.w3.org/2000/svg">`;
  // ---- corte do núcleo com o carretel: perna central no meio, janelas dos dois lados
  const X0 = 20, X1 = 250, Y0 = 36, Y1 = 176, t = 22;           // contorno e espessura de perna/culatra
  const cl = 135 - 24, cr = 135 + 24;                            // perna central
  s += tx(135, 16, _t("corte do núcleo e carretel"), "middle", "axl");
  s += `<rect x="${X0}" y="${Y0}" width="${X1 - X0}" height="${Y1 - Y0}" ${nucleo}/>`;
  s += `<rect x="${X0 + t}" y="${Y0 + t}" width="${cl - X0 - t}" height="${Y1 - Y0 - 2 * t}" fill="#fff" stroke="#5b6b84"/>`;
  s += `<rect x="${cr}" y="${Y0 + t}" width="${X1 - t - cr}" height="${Y1 - Y0 - 2 * t}" fill="#fff" stroke="#5b6b84"/>`;
  // carretel nas duas janelas: tubo encostado na perna, abas em cima e embaixo, enrolamento entre elas
  const wy0 = Y0 + t + 3, wy1 = Y1 - t - 3, tw = 4, ab = 4, hw = 40;
  [[cl - tw, -1], [cr, 1]].forEach(([xt, sg]) => {
    const xa = sg > 0 ? cr : cl - tw - hw - 2;
    s += `<rect x="${xt}" y="${wy0}" width="${tw}" height="${wy1 - wy0}" ${corpo}/>`;
    s += `<rect x="${xa}" y="${wy0}" width="${tw + hw + 2}" height="${ab}" ${corpo}/><rect x="${xa}" y="${wy1 - ab}" width="${tw + hw + 2}" height="${ab}" ${corpo}/>`;
    s += `<rect x="${sg > 0 ? cr + tw : cl - tw - hw}" y="${wy0 + ab}" width="${hw}" height="${wy1 - wy0 - 2 * ab}" ${cobre}/>`;
  });
  // le: caminho magnético médio (pela perna central, culatras e pernas externas)
  const lm = 'fill="none" stroke="#c2410c" stroke-width="1.1" stroke-dasharray="6 3"';
  s += `<rect x="${X0 + t / 2}" y="${Y0 + t / 2}" width="${135 - X0 - t / 2}" height="${Y1 - Y0 - t}" ${lm}/><rect x="135" y="${Y0 + t / 2}" width="${X1 - t / 2 - 135}" height="${Y1 - Y0 - t}" ${lm}/>`;
  s += `<text x="${X0}" y="${Y0 - 5}" class="fpd" style="fill:#c2410c">${v("le", core && core.le)}</text>`;
  // cotas do carretel na janela direita: b ao longo da perna, h radial
  const bx0 = cr + tw, bx1 = cr + tw + hw, by0 = wy0 + ab, by1 = wy1 - ab;
  s += ln(bx1, by0, X1 + 10, by0, ext) + ln(bx1, by1, X1 + 10, by1, ext) + dV(by0, by1, X1 + 8, v("b", core && core.b, 2));
  s += ln(bx0, by1, bx0, Y1 + 16, ext) + ln(bx1, by1, bx1, Y1 + 16, ext) + dH(bx0, bx1, Y1 + 12, v("h", core && core.h, 2), true);
  // ---- vista do eixo: tubo (medida externa), enrolamento a h dele e lN no meio da altura
  const cx = 490, cy = 104, hh = 24;
  const [w, hg, r] = shape === "rect" ? [92, 60, 0] : shape === "oval" ? [100, 60, 30] : [72, 72, 36];
  const rr = (o, ex) => `<rect x="${cx - w / 2 - o}" y="${cy - hg / 2 - o}" width="${w + 2 * o}" height="${hg + 2 * o}" rx="${Math.max(0, r + o)}" ${ex}/>`;
  s += tx(cx, 16, _t("vista do eixo"), "middle", "axl");
  s += rr(hh, cobre) + rr(hh / 2, 'fill="none" stroke="#b07a2a" stroke-width="1" stroke-dasharray="1 3"');
  s += rr(0, corpo) + rr(-4, nucleo);
  s += core && core.Ae > 0 ? tx(cx, cy - 2, "Ae") + tx(cx, cy + 10, fx(core.Ae, 1) + " mm²") : tx(cx, cy + 4, "Ae");
  const yA = cy + hg / 2 + hh + 16, xB = cx - w / 2 - hh - 14;
  s += ln(cx - w / 2, cy + 10, cx - w / 2, yA + 4, ext) + ln(cx + w / 2, cy + 10, cx + w / 2, yA + 4, ext) + dH(cx - w / 2, cx + w / 2, yA, v(shape === "round" ? _t("tubo A (Ø)") : _t("tubo A"), core && core.tA, 2), true);
  if (shape !== "round") s += ln(cx - 14, cy - hg / 2, xB - 4, cy - hg / 2, ext) + ln(cx - 14, cy + hg / 2, xB - 4, cy + hg / 2, ext) + dV(cy - hg / 2, cy + hg / 2, xB, v(_t("tubo B"), core && core.tB, 2), -1);
  s += dH(cx + w / 2, cx + w / 2 + hh, cy - hg / 2 - hh - 6, v("h", core && core.h, 2)) + ln(cx + w / 2, cy - hg / 2 - hh - 10, cx + w / 2, cy - hg / 2, ext);
  const k = r ? (r + hh / 2) * 0.29 : 0, xl = cx + w / 2 + hh / 2 - k, yl = cy + hg / 2 + hh / 2 - k;
  s += ln(xl, yl, xl + 26, yl + 22, 'stroke-width="0.7"') + tx(xl + 29, yl + 30, v("lN", core && core.MLT), "start");
  if (semPlaca) return s + tx(650, 216, _t("dimensões em mm"), "end", "axl") + "</svg>";
  // ---- na placa: vista de cima (X × Y) e lateral (Z)
  s += tx(760, 16, _t("na placa"), "middle", "axl");
  s += `<rect x="678" y="58" width="104" height="80" rx="2" ${corpo}/>` + dH(678, 782, 152, v(_t("placa X"), core && core.Lx), true) + dV(58, 138, 670, v(_t("placa Y"), core && core.Ly), -1);
  s += tx(930, 216, _t("dimensões em mm"), "end", "axl");
  s += `<rect x="810" y="78" width="30" height="60" rx="2" ${corpo}/>` + ln(800, 138, 870, 138, 'stroke="#6f8f70" stroke-width="2"') + dV(78, 138, 850, v(_t("altura Z"), core && core.Lz));
  return s + "</svg>";
}

// ---------------- geometria do núcleo para o modelo em camadas e a rede térmica (colunas C a cov de nucleos.js):
//  corte pelo meio (A, B, D, E, F) e vista de cima de uma metade (C, F2, G), fora de escala.
//  fam: E, EFD, ETD, PQ, RM ou ATQ; g: medidas (mm) para mostrar junto das letras (opcional)
function figGeometria(fam, g) {
  const v = (nome, k, d = 2) => (g && isFinite(g[k]) && g[k] > 0 ? `${nome} ${fx(g[k], d)}` : nome);
  const v2 = (k) => (g && isFinite(g[k]) && g[k] > 0 ? `2${k} ${fx(2 * g[k], 2)}` : "2" + k);   // B e D são metades
  const ln = (x1, y1, x2, y2, ex = "") => `<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="#1c2127" ${/stroke-width/.test(ex) ? "" : 'stroke-width="0.9" '}${ex}/>`;
  const tx = (x, y, t, a = "middle", cl = "fpd") => `<text x="${x}" y="${y}" text-anchor="${a}" class="${cl}">${t}</text>`;
  const dH = (x0, x1, y, t, abaixo = false) => ln(x0, y, x1, y) + ln(x0, y - 4, x0, y + 4) + ln(x1, y - 4, x1, y + 4) + tx((x0 + x1) / 2, abaixo ? y + 13 : y - 5, t);
  const dV = (y0, y1, x, t, lado = 1) => ln(x, y0, x, y1) + ln(x - 4, y0, x + 4, y0) + ln(x - 4, y1, x + 4, y1) + tx(x + 6 * lado, (y0 + y1) / 2 + 4, t, lado > 0 ? "start" : "end");
  const ext = 'stroke-dasharray="2 2" stroke-width="0.6"';
  const nucleo = 'fill="#c9ced6" stroke="#5b6b84" stroke-width="1.1"', vazio = 'fill="#fff" stroke="#5b6b84" stroke-width="1"';
  const fE = fam === "E" || fam === "EFD" || fam === "ETD", aberta = fam === "PQ" || fam === "RM" || fam === "ATQ";
  let s = `<svg viewBox="0 0 710 286" class="figc" style="max-width:710px" xmlns="http://www.w3.org/2000/svg">`;
  // ---- corte pelo meio do par (plano das pernas): contorno A × 2B, janelas 2D de altura entre E e F
  const cx = 172, X0 = cx - 105, X1 = cx + 105, Y0 = 52, Y1 = 192, e2 = 78, f2 = 26, wy0 = Y0 + 25, wy1 = Y1 - 25;
  s += tx(cx, 16, _t("corte pelo meio do par"), "middle", "axl");
  s += `<rect x="${X0}" y="${Y0}" width="${X1 - X0}" height="${Y1 - Y0}" ${nucleo}/>`;
  s += `<rect x="${cx - e2}" y="${wy0}" width="${e2 - f2}" height="${wy1 - wy0}" ${vazio}/><rect x="${cx + f2}" y="${wy0}" width="${e2 - f2}" height="${wy1 - wy0}" ${vazio}/>`;
  s += ln(cx - e2, wy0, cx - e2, 30, ext) + ln(cx + e2, wy0, cx + e2, 30, ext) + dH(cx - e2, cx + e2, 34, v("E", "E"));
  s += dH(cx - f2, cx + f2, (wy0 + wy1) / 2 - 14, v("F", "F"));
  s += ln(X1, Y0, X1 + 22, Y0, ext) + ln(X1, Y1, X1 + 22, Y1, ext) + dV(Y0, Y1, X1 + 18, v2("B"));
  s += ln(cx - e2, wy0, X0 - 14, wy0, ext) + ln(cx - e2, wy1, X0 - 14, wy1, ext) + dV(wy0, wy1, X0 - 10, v2("D"), -1);
  s += ln(X0, Y1, X0, Y1 + 20, ext) + ln(X1, Y1, X1, Y1 + 20, ext) + dH(X0, X1, Y1 + 16, v("A", "A"), true);
  // ---- vista de cima de uma metade: contorno A × C, janela e perna central
  const qx = 530, qy = 122, qa = 105, qc = fE ? 48 : 66;          // meia largura e meia profundidade
  s += tx(qx, 16, _t("vista de cima (uma metade)"), "middle", "axl");
  // F2 (espessura da perna, EFD e ATQ): cota fora do contorno, à esquerda, com linhas de chamada
  const cotaF2 = (t2) => ln(qx - f2, qy - t2, qx - qa - 14, qy - t2, ext) + ln(qx - f2, qy + t2, qx - qa - 14, qy + t2, ext) + dV(qy - t2, qy + t2, qx - qa - 10, v("F2", "F2"), -1);
  if (fam === "RM") {
    // RM: quadrado girado 45° e cortado na largura A, com cantos chanfrados (contorno do datasheet)
    const ch = 40;
    s += `<polygon points="${[[-qa + ch, -qc], [qa - ch, -qc], [qa, -qc + ch], [qa, qc - ch], [qa - ch, qc], [-qa + ch, qc], [-qa, qc - ch], [-qa, -qc + ch]].map(([x, y]) => `${qx + x},${qy + y}`).join(" ")}" ${nucleo}/>`;
  } else s += `<rect x="${qx - qa}" y="${qy - qc}" width="${2 * qa}" height="${2 * qc}" ${nucleo}/>`;
  if (fE) {
    // E, EFD, ETD: janelas abertas na frente e atrás, entre E e F
    s += `<rect x="${qx - e2}" y="${qy - qc}" width="${e2 - f2}" height="${2 * qc}" ${vazio}/><rect x="${qx + f2}" y="${qy - qc}" width="${e2 - f2}" height="${2 * qc}" ${vazio}/>`;
    if (fam === "ETD") s += `<rect x="${qx - f2}" y="${qy - qc}" width="${2 * f2}" height="${2 * qc}" ${vazio}/><circle cx="${qx}" cy="${qy}" r="${f2}" ${nucleo}/>`;
    if (fam === "EFD") {
      const t2 = 16;
      s += `<rect x="${qx - f2}" y="${qy - qc}" width="${2 * f2}" height="${2 * qc}" ${vazio}/><rect x="${qx - f2}" y="${qy - t2}" width="${2 * f2}" height="${2 * t2}" ${nucleo}/>`;
      s += cotaF2(t2);
    }
  } else {
    // PQ, RM, ATQ: janela redonda de Ø E, aberta para fora nas duas aberturas G (frente e atrás)
    const gg = 34;
    s += `<rect x="${qx - gg}" y="${qy - qc}" width="${2 * gg}" height="${2 * qc}" fill="#fff"/><circle cx="${qx}" cy="${qy}" r="${e2 - 18}" fill="#fff"/>`;
    s += ln(qx - gg, qy - qc, qx - gg, qy - qc - 14, ext) + ln(qx + gg, qy - qc, qx + gg, qy - qc - 14, ext) + dH(qx - gg, qx + gg, qy - qc - 10, v("G", "G"));
    if (fam === "ATQ") {
      const t2 = 16;
      s += `<rect x="${qx - f2}" y="${qy - t2}" width="${2 * f2}" height="${2 * t2}" rx="${t2}" ${nucleo}/>` + cotaF2(t2);
    } else s += `<circle cx="${qx}" cy="${qy}" r="${f2}" ${nucleo}/>`;
    s += ln(qx - (e2 - 18), qy, qx - (e2 - 18), qy + qc + 14, ext) + ln(qx + (e2 - 18), qy, qx + (e2 - 18), qy + qc + 14, ext) + dH(qx - (e2 - 18), qx + (e2 - 18), qy + qc + 10, "Ø " + v("E", "E"), true);
  }
  s += tx(qx, qy + 4, "F");
  const xC = fam === "RM" ? qx + qa - 40 : qx + qa;   // RM: linha de chamada a partir do topo chanfrado
  s += ln(xC, qy - qc, qx + qa + 22, qy - qc, ext) + ln(xC, qy + qc, qx + qa + 22, qy + qc, ext) + dV(qy - qc, qy + qc, qx + qa + 18, v("C", "C"));
  // ---- superfícies da rede térmica
  const f3 = (k, d) => (g && isFinite(g[k]) && g[k] > 0 ? " = " + fx(g[k], d) + (k === "cov" ? "" : " mm²") : "");
  s += tx(20, 240, "St" + f3("St", 0) + ": " + _t("área do topo do par (a da base é igual)"), "start");
  s += tx(20, 256, "Sv" + f3("Sv", 0) + ": " + _t("faces laterais expostas, sem as aberturas da janela"), "start");
  s += tx(20, 272, "cov" + f3("cov", 3) + ": " + _t("fração do contorno do enrolamento coberta pelas pernas externas"), "start");
  s += tx(700, 230, _t("fora de escala"), "end", "axl");
  return s + "</svg>";
}

// ---------------- desenhos do datasheet: núcleo e carretel lado a lado (img/nucleos, gerados por
//  ferramentas/imagens_datasheets.py)
// fila com os desenhos do datasheet; semImagem() é chamada se o núcleo não tem nenhum
function desenhosDatasheet(core, semImagem) {
  const base = "img/nucleos/" + core.n.replace(/[^A-Za-z0-9.]+/g, "_").replace(/^_+|_+$/g, "");
  const fila = h("div", { class: "dsimg" });
  let faltam = 2;
  ["nucleo", "carretel"].forEach((t) => {   // parte do nome do arquivo (não traduzir)
    const im = h("img", { src: `${base}_${t}.png`, alt: t === "nucleo" ? _t("núcleo") : _t("carretel"), loading: "lazy" });
    im.onerror = () => { im.remove(); if (--faltam === 0 && semImagem) semImagem(); };
    fila.append(im);
  });
  return fila;
}
// cotas do núcleo (figura com os valores) e, quando houver, os desenhos do datasheet
function cardDesenhos(core) {
  return h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, _t("Núcleo e carretel"))),
    h("div", { class: "figw", html: figNucleo(core.shape, core, true) }), figGeoBox(core), desenhosDatasheet(core));
}
// figura e fonte da geometria do núcleo (tabela de núcleos ou informada); sem ela, a nota de estimativa
function figGeoBox(core) {
  const g = geometriaNucleo(core);
  if (!g) return h("p", { class: "muted" }, _t("Sem geometria do núcleo: janela e perna estimadas pelo carretel e superfícies pelo Ve (modelo em camadas e rede térmica)."));
  return h("div", {}, h("div", { class: "sub" }, _t("Geometria do núcleo ({0})", [g.fam]) + " — " + (g.informada ? _t("informada no núcleo") : _t("tabela de núcleos"))),
    h("div", { class: "figw", html: figGeometria(g.fam, g) }));
}

// ---------------- folha de bobinagem
function sheet(R) {
  const ctx = S.ctx, W = ctx.wind, C = ctx.cons;
  const L = [];
  L.push(_t("FOLHA DE BOBINAGEM — {0} ({1})", [R.core.n, R.mat.n]));
  if (MODELOS.nucleo.semEntreferro(ctx)) L.push(_t("Núcleo sem entreferro: AL ≈ {0} nH/esp² (µr do material), L(enr. {1}) ≈ {2} µH.", [fx(R.ce.gap.AL, 0), W[0].name, fx(R.ce.gap.AL * R.d.N[0] * R.d.N[0] * 1e-3, 0)]));
  else if (R.v1d) L.push(_t("L(enr. {0}) = {1} µH → AL ≈ {2} nH/esp²; entreferro estimado {3} mm na perna central pelo modelo de campo 2D (1D com espraiamento: {4} mm; sem espraiamento: {5} mm). Ajustar medindo L a 10 kHz.", [W[0].name, fx(ctx.op.L * 1e6, 1), fx(R.ce.gap.AL, 0), fx(R.lg * 1e3, 2), fx(R.ce.gap.lg * 1e3, 2), fx(R.ce.gap.lg0 * 1e3, 2)]));
  else L.push(_t("L(enr. {0}) = {1} µH → AL ≈ {2} nH/esp²; entreferro estimado {3} mm na perna central (sem espraiamento: {4} mm). Ajustar medindo L a 10 kHz.", [W[0].name, fx(ctx.op.L * 1e6, 1), fx(R.ce.gap.AL, 0), fx(R.ce.gap.lg * 1e3, 2), fx(R.ce.gap.lg0 * 1e3, 2)]));
  L.push(_t("Espiras {0}. Carretel: largura útil {1} mm, margem {2} mm/lado, altura útil {3} mm.", [W.map((w, i) => w.name + " " + R.d.N[i]).join(", "), fx(R.core.b, 1), fx(C.margin * 1e3, 1), fx(R.core.h, 2)]));
  L.push("");
  R.toks.forEach((t, i) => {
    const pc = R.pcs[i], w = W[t.w];
    const how = (pc.wire.npar > 1 ? _t(" ({0} fios juntos{1})", [pc.wire.npar, pc.wire.npar === 2 ? ", bifilar" : ""]) : "");
    const pp = pinosPasso(R, i);
    const j = R.toks.slice(0, i + 1).filter((x) => x.w === t.w).length, n = R.toks.filter((x) => x.w === t.w).length;
    L.push(_t("{0}) {1}{2}: {3} esp. de {4}{5} em {6} camada(s) [{7}]{8}{9}.", [i + 1, w.name, t.p > 1 ? _t(" (ramo {0}/{1} em paralelo)", [j, n]) : t.x ? _t(" (parte {0}/{1}, cortada)", [j, n]) : t.k > 1 ? _t(" (parte {0}/{1})", [j, n]) : "", t.T, pc.wire.label, how, pc.layers.length, pc.layers.join(" + "), C.fill === "even" && pc.layers.some((x) => x < pc.tpl) ? _t(", espiras distribuídas na largura") : "", pp.txt ? "; " + pp.txt : ""]));
    if (i < R.toks.length - 1 && C.ntape > 0) L.push(_t("   fita: {0}× {1} mm", [C.ntape, fx(C.ttape * 1e3, 2)]));
  });
  if (C.nout > 0) L.push(_t("Acabamento: {0}× fita {1} mm.", [C.nout, fx(C.ttape * 1e3, 2)]));
  L.push("");
  L.push(_t("Estimativas: Pcu {0} W, Pnúcleo {1} W, ΔT ≈ {2} °C, dispersão {3}, Bpk {4} T.", [fx(R.Pcu, 2), fx(R.Pcore, 2), fx(R.dT, 0), isFinite(R.Llk) ? fx(R.Llk * 1e6, 2) + " µH (" + fx(R.LlkPct, 2) + "%)" : "—", fx(R.ce.Bpk, 3)]));
  const serie = R.toks.some((t) => !(t.p > 1) && R.toks.filter((x) => x.w === t.w).length > 1);
  if (serie || !R.toks.some((t) => t.p > 1)) L.push(_t("Partes do mesmo enrolamento ligadas em série, no mesmo sentido; conferir as polaridades no esquema."));
  const ex = pinosExtras(R);
  if (ex.length) {
    L.push(_t("PINOS EXTRAS (série cortada): cada parte termina num pino livre do carretel, onde começa a parte seguinte, no mesmo sentido."));
    ex.forEach((e) => L.push("   " + e.txt + "."));
  }
  if (R.toks.some((t) => t.p > 1)) L.push(_t("Ramos em paralelo: mesmas espiras e mesmo sentido, todos do pino de início ao pino de fim do enrolamento."));
  const txt = L.join("\n");
  const pre = h("pre", { class: "sheet" }, txt);
  return h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, _t("Folha de bobinagem")),
    h("button", { class: "sm", onclick: (e) => { navigator.clipboard.writeText(txt).then(() => (e.target.textContent = _t("copiado ✓")), () => (e.target.textContent = _t("não foi possível copiar"))); } }, _t("copiar"))), pre);
}

// ---------------- tabelas: dados dos arquivos + itens acrescentados aqui (salvos neste navegador)
const ADD_KEYS = { cores: "magd_add_cores", mats: "magd_add_mats", fios: "magd_add_fios" };
// núcleos, materiais e fios acrescentados na aba Tabelas (sem a marca user)
function extrasAtuais() {
  return {
    cores: CORES.filter((c) => c.user).map(({ user, ...c }) => c),
    mats: MATS.filter((m) => m.user).map(({ user, ...m }) => m),
    fios: ["round", "tiw", "litz", "foil"].flatMap((t) => WIRES[t].filter((r) => r.user).map(({ user, ...r }) => ({ ...r, tipo: t }))),
  };
}
// grava no navegador os núcleos, materiais e fios acrescentados na aba Tabelas
function salvaExtras() {
  const e = extrasAtuais();
  store.set(ADD_KEYS.cores, e.cores); store.set(ADD_KEYS.mats, e.mats); store.set(ADD_KEYS.fios, e.fios);
}
// acrescenta às tabelas os itens de um projeto aberto que ainda não existem aqui (pelo nome)
function incorporaExtras(x) {
  Projeto.incorporaExtras(x);
  salvaExtras();
}
// baixa um arquivo de texto com o nome e o conteúdo dados
function baixaTexto(nome, txt) {
  const a = h("a", { href: URL.createObjectURL(new Blob([txt], { type: "text/javascript" })), download: nome });
  document.body.append(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500);
}
const g6 = (v) => (isFinite(v) ? String(+(+v).toPrecision(6)) : "");
// um material no formato de materiais.js
function materialJS(m) {
  const num = (v) => g6(v) || "null", L = ["  {", `    nome: ${JSON.stringify(m.n)}, fonte: ${JSON.stringify(m.src || "")}, Bsat: ${num(m.Bsat)}, mur: ${num(m.mu)},`];
  if (m.obs) L.push(`    obs: ${JSON.stringify(m.obs)},`);
  if (m.nota) L.push(`    nota: ${JSON.stringify(m.nota)},`);
  if (m.curvas) {
    L.push("    curvas: {", `      tref: ${num(m.curvas.tref)},`, "      pv: [", ...m.curvas.pv.map((p) => `        [${p.map(num).join(", ")}],`), "      ],",
      `      temp: [${(m.curvas.temp || []).map((t) => `[${t.map(num).join(", ")}]`).join(", ")}],`, "    },");
  } else L.push(`    steinmetz: { Pv100: ${num(m.P100)}, alfa: ${num(m.a)}, beta: ${num(m.bt)} },`);
  L.push("  },");
  return L.join("\n");
}
// pares/trios de números colados (um por linha, separados por ; tab ou espaço; vírgula decimal aceita)
function lerPontos(txt, k) {
  return String(txt || "").split(/\r?\n/).map((ln) => ln.trim()).filter((ln) => ln && !/^(#|\/\/)/.test(ln))
    .map((ln) => ln.split(/[;\t]|\s+/).filter(Boolean).map(Tabelas.num)).filter((r) => r.length >= k && r.slice(0, k).every(Number.isFinite)).map((r) => r.slice(0, k));
}
// gera o arquivo de tabela (nucleos.js, materiais.js ou fios.js) com os itens atuais, para substituir o de js/dados
function exportaTabela(tipo) {
  const hoje = new Date().toLocaleDateString("pt-BR");
  if (tipo === "cores") baixaTexto("nucleos.js", `// Tabela de núcleos (núcleo + carretel) — gerada pelo app em ${hoje}\n// Colunas: nome; família; Ae (mm²); le (mm); Ve (mm³); lN (mm); b (mm); h (mm); perna (round/rect/oval); placa X (mm); placa Y (mm); altura Z (mm); tubo A (mm); tubo B (mm); fonte; geometria do núcleo: C; D; E; F; F2; G; A; B (mm); Sv; St (mm²); cov (formato completo no cabeçalho do nucleos.js original)\nvar TABELA_NUCLEOS = \`\n# nome; família; Ae; le; Ve; lN; b; h; perna; placa X; placa Y; altura Z; tubo A; tubo B; fonte; C; D; E; F; F2; G; A; B; Sv; St; cov\n` +
    CORES.map((c) => [c.n, c.fam, g6(c.Ae), g6(c.le), g6(c.Ve), g6(c.MLT), g6(c.b), g6(c.h), c.shape, g6(c.Lx), g6(c.Ly), g6(c.Lz), g6(c.tA), g6(c.tB), c.src || "",
      ...(c.geo ? GEO_CHAVES.map((k) => g6(c.geo[k])) : [])].join("; ")).join("\n") + "\n`;\n");
  if (tipo === "mats") baixaTexto("materiais.js", `// Banco de materiais de ferrite — gerado pelo app em ${hoje}\n` +
    "// Campos: nome; fonte; Bsat (T, 100 °C); mur (µr); obs; nota; curvas { tref (°C); pv [f kHz, B mT pico, Pv kW/m³]; temp [T °C, Pv/Pv(tref)] }\n" +
    "// ou, sem curvas, steinmetz { Pv100 (kW/m³ a 100 kHz, 200 mT); alfa; beta }. Formato completo no cabeçalho do materiais.js original.\n" +
    "var MATERIAIS = [\n" + MATS.map(materialJS).join("\n") + "\n];\n");
  if (tipo === "fios") baixaTexto("fios.js", `// Tabela de fios — gerada pelo app em ${hoje}\n// Colunas: tipo (esmaltado/tiw/litz/foil); nome; AWG; cobre/espessura (mm); Ø externo (mm); fios (litz)\nvar TABELA_FIOS = \`\n# tipo; nome; AWG; cobre/espessura; Ø externo; fios\n` +
    [["round", _t("esmaltado")], ["tiw", "tiw"], ["litz", "litz"], ["foil", "foil"]].flatMap(([k, t]) => WIRES[k].map((r) => [t, r.nome, g6(r.awg), g6(r.d * 1e3), g6(r.dout * 1e3), k === "litz" ? r.n : ""].join("; "))).join("\n") + "\n`;\n");
}
// aba Tabelas: lista núcleos, materiais e fios, com formulário para acrescentar itens e botão para baixar o arquivo
const dbSel = {};   // linha aberta em cada tabela da aba Tabelas
function renderDB() {
  const box = $("#db");
  box.innerHTML = "";
  const n1 = (v) => (isFinite(v) ? fx(v, v >= 100 ? 0 : v >= 10 ? 1 : 2) : "—");
  const mm = (v) => (isFinite(v) ? fx(v * 1e3, 3) : "—");
  // medida da geometria do núcleo (tabela ou informada) para a tabela de núcleos
  const geoCel = (o, k, d = 2) => { const g = geometriaNucleo(o), x = g && g[k]; return x > 0 ? fx(x, d) : "—"; };
  const refresh = () => { document.querySelectorAll("dialog[open]").forEach((d) => d.close()); salvaExtras(); renderDB(); renderInputs(); autosave(); };
  // tabela + formulário de inclusão
  const bloco = (title, note, tipo, cols, rows, onDel, form, detalhe) => {
    const t = h("table", { class: "mt dbt" }, h("thead", {}, h("tr", {}, ...cols.map((c) => h("th", { title: c[2] || "" }, c[1])), h("th"))));
    const tb = h("tbody");
    const det = h("div", { class: "dbdet" });
    const abre = (o, tr) => { tb.querySelectorAll("tr.sel").forEach((x) => x.classList.remove("sel")); tr.classList.add("sel"); det.innerHTML = ""; det.append(detalhe(o)); dbSel[tipo] = o; };
    rows.forEach((o) => tb.append(h("tr", { class: (o.user ? "usr " : "") + (detalhe ? "clk" : ""), onclick: detalhe ? (e) => { if (!e.target.closest("button")) abre(o, e.currentTarget); } : null }, ...cols.map(([k, , , f]) => h("td", { class: typeof o[k] === "number" ? "mono" : "" }, f ? f(o[k], o) : o[k] ?? "")),
      h("td", {}, o.user ? h("button", { class: "x", title: _t("remover este item"), onclick: () => { if (confirm(_t("Remover {0}?", [o.n || o.nome]))) { onDel(o); refresh(); } } }, "×") : ""))));
    t.append(tb);
    if (detalhe && dbSel[tipo] && rows.includes(dbSel[tipo])) abre(dbSel[tipo], tb.children[rows.indexOf(dbSel[tipo])]);
    // formulário de inclusão num popup, aberto pelo botão ao lado de "baixar arquivo"
    const dlg = h("dialog", { class: "dlg" }, h("div", { class: "ch" }, h("b", {}, form.dataset.tit),
      h("button", { class: "x", title: _t("fechar"), onclick: () => dlg.close() }, "×")), form);
    return h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, title), h("span", { class: "muted" }, " " + note),
      h("button", { class: "sm", onclick: () => dlg.showModal() }, _t("acrescentar")),
      h("button", { class: "sm", title: _t("Baixa o arquivo da tabela com os itens acrescentados aqui, para substituir o da pasta js/dados"), onclick: () => exportaTabela(tipo) }, _t("baixar arquivo"))),
      h("div", { class: "tblw" }, t), det, dlg);
  };
  const campo = (lab, el) => h("label", { class: "fld ff" }, h("span", { class: "fl" }, lab), el);
  const inp = (ph, cls = "n4", type = "number") => h("input", { type, step: "any", placeholder: ph, class: cls });
  const msg = () => h("span", { class: "muted fmsg" });
  // ---- núcleos
  const fc = {
    n: inp("ex.: PQ35/35", "wide", "text"), fam: inp("PQ", "wide", "text"), Ae: inp("mm²"), le: inp("mm"), Ve: inp("mm³"), MLT: inp("mm"), b: inp("mm"), h: inp("mm"), Lx: inp("mm"), Ly: inp("mm"), Lz: inp("mm"), tA: inp("mm"), tB: inp("mm"), src: inp(_t("fabricante"), "wide", "text"),
    gfam: h("select", {}, h("option", { value: "" }, _t("— (estimar)")), ...GEOMETRIA_FAMILIAS.map((f) => h("option", { value: f }, f))),
    ...Object.fromEntries(["C", "D", "E", "F", "F2", "G", "A", "B"].map((k) => [k, inp("mm")])), Sv: inp("mm²"), St: inp("mm²"), cov: inp("0–1"),
    shape: h("select", {}, h("option", { value: "round" }, _t("redonda")), h("option", { value: "rect" }, _t("retangular")), h("option", { value: "oval" }, _t("oblonga")))
  };
  const mc = msg();
  const addCore = () => {
    const v = (k) => Tabelas.num(fc[k].value), nome = fc.n.value.trim();
    const c = { n: nome, fam: fc.fam.value.trim() || nome.replace(/[\d\/\s.,-].*$/, "") || "?", Ae: v("Ae"), le: v("le"), Ve: v("Ve"), MLT: v("MLT"), b: v("b"), h: v("h"), shape: fc.shape.value, Lx: v("Lx"), Ly: v("Ly"), Lz: v("Lz"), tA: v("tA"), tB: v("tB"), src: fc.src.value.trim(), user: true };
    // com geometria, a família do núcleo é a da geometria (como na coluna 2 de nucleos.js)
    if (fc.gfam.value) {
      c.fam = fc.gfam.value;
      c.geo = { fam: c.fam };
      GEO_CHAVES.forEach((k) => { if (v(k) > 0) c.geo[k] = v(k); });
    }
    if (!(c.Ve > 0) && c.Ae > 0 && c.le > 0) c.Ve = c.Ae * c.le;
    if (!nome || CORES.some((x) => x.n === nome)) { mc.textContent = _t("Informe um nome que ainda não exista na tabela."); return; }
    if (!(c.Ae > 0 && c.le > 0 && c.MLT > 0 && c.b > 0 && c.h > 0)) { mc.textContent = _t("Ae, le, lN, b e h são obrigatórios."); return; }
    if (c.geo && !completarGeometria(c.geo)) { mc.textContent = _t("Geometria incompleta: informe D, E e F (E > F); C (E, EFD, ETD, PQ), G (PQ, RM, ATQ) e F2 (EFD)."); return; }
    CORES.push(c); S.coreSel.add(c.n); refresh(); status(_t("Núcleo {0} acrescentado.", [c.n]));
  };
  const figC = h("div", { class: "figw", html: figNucleo(fc.shape.value) });
  fc.shape.addEventListener("change", () => (figC.innerHTML = figNucleo(fc.shape.value)));
  const figG = h("div", { class: "figw", hidden: true });
  fc.gfam.addEventListener("change", () => { if (fc.gfam.value) fc.fam.value = fc.gfam.value; figG.hidden = !fc.gfam.value; figG.innerHTML = fc.gfam.value ? figGeometria(fc.gfam.value) : ""; geoCampos.hidden = !fc.gfam.value; });
  const geoCampos = h("div", { class: "addg", hidden: true }, ...["C", "D", "E", "F", "F2", "G", "A", "B"].map((k) => campo(k + " mm", fc[k])),
    campo("Sv mm²", fc.Sv), campo("St mm²", fc.St), campo("cov", fc.cov));
  const formCore = h("div", { class: "addf", "data-tit": _t("Acrescentar núcleo") }, figC,
    h("div", { class: "addg" }, campo(_t("Nome"), fc.n), campo(_t("Família"), fc.fam), campo("Ae mm²", fc.Ae), campo(_t("le mm"), fc.le), campo("Ve mm³", fc.Ve),
      campo("lN mm", fc.MLT), campo(_t("b mm"), fc.b), campo(_t("h mm"), fc.h), campo(_t("Perna"), fc.shape), campo(_t("placa X mm"), fc.Lx), campo(_t("placa Y mm"), fc.Ly), campo(_t("altura Z mm"), fc.Lz), campo(_t("tubo A mm"), fc.tA), campo(_t("tubo B mm"), fc.tB), campo(_t("Fonte"), fc.src), campo(_t("Geometria"), fc.gfam)),
    figG, geoCampos,
    h("div", { class: "row" }, h("button", { class: "sm", onclick: addCore }, _t("acrescentar")), mc,
      h("span", { class: "muted" }, _t("b = largura útil do carretel (axial), h = altura útil (radial), lN = comprimento médio de espira, placa X × Y = contorno do componente montado na placa. Sem Ve, usa Ae·le; sem placa X/Y, estima a área pelo Ve. Geometria (opcional): medidas do núcleo para o modelo em camadas e a rede térmica; Sv, St e cov vazios saem de A, B, C, D, E (ou G) e F."))));
  box.append(bloco(_t("Núcleos (núcleo + carretel)"), _t("{0} conjuntos", [CORES.length]), "cores",
    [["n", _t("Núcleo")], ["fam", _t("Família")], ["Ae", "Ae mm²", "", n1], ["le", _t("le mm"), "", n1], ["Ve", "Ve mm³", "", n1], ["MLT", "lN mm", _t("comprimento médio de espira"), n1], ["b", _t("b mm"), _t("largura útil (axial)"), n1], ["h", _t("h mm"), _t("altura útil (radial)"), n1], ["shape", _t("perna"), "", (v) => (v === "rect" ? _t("retangular") : v === "oval" ? _t("oblonga") : _t("redonda"))], ["Lx", _t("placa X mm"), _t("contorno na placa (núcleo + carretel)"), n1], ["Ly", _t("placa Y mm"), _t("contorno na placa (núcleo + carretel)"), n1], ["Lz", _t("altura Z mm"), _t("altura acima da placa, sem os pinos"), n1], ["tA", _t("tubo A mm"), _t("tubo do carretel: diâmetro (perna redonda) ou medida externa na direção X"), n1], ["tB", _t("tubo B mm"), _t("tubo do carretel: medida externa na direção Y (perna retangular ou oblonga)"), n1], ["geo", _t("geometria"), _t("família da geometria do núcleo usada pelo modelo em camadas e pela rede térmica (colunas C a cov; * = informada no núcleo acrescentado; — = estimada pelo carretel e pelo Ve). Clique no núcleo para ver as medidas"), (v, o) => { const g = geometriaNucleo(o); return g ? g.fam + (g.informada ? " *" : "") : "—"; }], ["gC", "C mm", _t("profundidade do núcleo"), (v, o) => geoCel(o, "C")], ["gD", "D mm", _t("metade da altura da janela (a janela do par tem 2D)"), (v, o) => geoCel(o, "D")], ["gE", "E mm", _t("distância entre as faces internas das pernas externas"), (v, o) => geoCel(o, "E")], ["gF", "F mm", _t("perna central: diâmetro ou largura"), (v, o) => geoCel(o, "F")], ["gF2", "F2 mm", _t("EFD: espessura da perna central; ATQ: eixo menor da perna oblonga"), (v, o) => geoCel(o, "F2")], ["gG", "G mm", _t("abertura entre as pernas externas (PQ, RM, ATQ)"), (v, o) => geoCel(o, "G")], ["gA", "A mm", _t("largura externa do núcleo"), (v, o) => geoCel(o, "A")], ["gB", "B mm", _t("altura externa de uma metade (o par tem 2B)"), (v, o) => geoCel(o, "B")], ["gSv", "Sv mm²", _t("faces laterais expostas, sem as aberturas da janela"), (v, o) => geoCel(o, "Sv", 0)], ["gSt", "St mm²", _t("área do topo do par (a da base é igual)"), (v, o) => geoCel(o, "St", 0)], ["gcov", "cov", _t("fração do contorno do enrolamento coberta pelas pernas externas"), (v, o) => geoCel(o, "cov", 3)], ["src", _t("Fonte")]],
    CORES, (o) => { CORES.splice(CORES.indexOf(o), 1); S.coreSel.delete(o.n); }, formCore,
    (o) => h("div", {}, h("div", { class: "sub" }, o.n), h("div", { class: "figw", html: figNucleo(o.shape, o) }), figGeoBox(o), desenhosDatasheet(o))));
  // ---- materiais
  const fm = {
    n: inp("ex.: N49", "wide", "text"), src: inp("TDK", "wide", "text"), Bsat: inp("T"), mu: inp("µr"), tref: inp("°C"), P100: inp("kW/m³"), a: inp("α"), bt: inp("β"),
    pv: h("textarea", { rows: 4, placeholder: _t("f kHz; B mT; Pv kW/m³") }), temp: h("textarea", { rows: 4, placeholder: _t("T °C; Pv/Pv(tref)") }),
  };
  fm.tref.value = 100;
  const mm2 = msg();
  const addMat = () => {
    const v = (k) => Tabelas.num(fm[k].value), nome = fm.n.value.trim(), pv = lerPontos(fm.pv.value, 3);
    if (!nome || MATS.some((x) => x.n === nome)) { mm2.textContent = _t("Informe um nome que ainda não exista na tabela."); return; }
    if (!(v("Bsat") > 0 && v("mu") > 0)) { mm2.textContent = _t("Informe Bsat e µr."); return; }
    if (pv.length && !Tabelas.curvasValidas(pv)) { mm2.textContent = _t("Curvas Pv×B: pelo menos 2 frequências, cada uma com pelo menos 2 valores de B."); return; }
    const m = Tabelas.material({
      nome, fonte: fm.src.value.trim(), Bsat: v("Bsat"), mur: v("mu"),
      ...(pv.length ? { curvas: { tref: v("tref") || 100, pv, temp: lerPontos(fm.temp.value, 2) } } : { steinmetz: { Pv100: v("P100"), alfa: v("a"), beta: v("bt") } }),
    });
    if (!m) { mm2.textContent = _t("Sem curvas Pv×B, informe Pv100, α e β."); return; }
    MATS.push({ ...m, user: true }); refresh(); status(_t("Material {0} acrescentado.", [m.n]));
  };
  const formMat = h("div", { class: "addf", "data-tit": _t("Acrescentar material") },
    h("div", { class: "addg" }, campo(_t("Nome"), fm.n), campo(_t("Fonte"), fm.src), campo("Bsat T", fm.Bsat), campo("µr", fm.mu), campo("Tref °C", fm.tref), campo("Pv100 kW/m³", fm.P100), campo("α", fm.a), campo("β", fm.bt)),
    h("div", { class: "addg addc" }, campo(_t("Curvas Pv×B"), fm.pv), campo(_t("Curva Pv×T"), fm.temp)),
    h("div", { class: "row" }, h("button", { class: "sm", onclick: addMat }, _t("acrescentar")), mm2));
  const RES = new WeakMap(), res = (m) => { let r = RES.get(m); if (!r) RES.set(m, (r = MODELOS.perdasNucleo.resumo(m))); return r; };
  const faixa = (a, b) => (isFinite(a) ? `${fx(a, 0)}–${fx(b, 0)}` : "—");
  box.append(bloco(_t("Materiais"), "", "mats",
    [["n", _t("Material")], ["src", _t("Fonte")], ["Bsat", "Bsat T", "a 100 °C", n1], ["mu", "µr", "", n1],
    ["_m", _t("Modelo"), _t("curvas de datasheet ou Steinmetz de 1 ponto"), (v, o) => (res(o).curvas ? _t("curvas") : "Steinmetz")],
    ["_f", "f kHz", _t("faixa de frequência das curvas Pv×B"), (v, o) => faixa(res(o).fmin, res(o).fmax)],
    ["_B", "B mT", _t("faixa de indução (pico) das curvas Pv×B"), (v, o) => faixa(res(o).Bmin, res(o).Bmax)],
    ["_p", _t("pontos"), _t("pontos das curvas Pv×B"), (v, o) => (res(o).curvas ? String(res(o).np) : "—")],
    ["_t", "Tref °C", _t("temperatura das curvas Pv×B"), (v, o) => (res(o).curvas ? fx(res(o).tref, 0) : "—")],
    ["_c", "Pv×T", _t("correção de temperatura pela curva Pv×T"), (v, o) => (res(o).corrT ? _t("sim") : "—")],
    ["_v", "Pv100 kW/m³", _t("perda senoidal a 100 kHz e 200 mT (das curvas, na Tref)"), (v, o) => n1(res(o).Pv100)],
    ["_a", "α", _t("expoente da frequência a 100 kHz e 200 mT"), (v, o) => n1(res(o).alfa)],
    ["_b", "β", _t("expoente da indução a 100 kHz e 200 mT"), (v, o) => n1(res(o).beta)],
    ["nota", _t("Observações"), "", (v, o) => h("span", { title: o.obs || "" }, v || "")]],
    MATS, (o) => { MATS.splice(MATS.indexOf(o), 1); S.matSel.delete(o.n); }, formMat));
  // ---- fios
  const TIPO = { round: _t("esmaltado"), tiw: "TIW", litz: "litz", foil: _t("folha de cobre") };
  const ff = { tipo: h("select", {}, ...Object.entries(TIPO).map(([k, t]) => h("option", { value: k }, t))), nome: inp(_t("ex.: 60/38"), "wide", "text"), awg: inp("AWG"), d: inp("mm"), dout: inp("mm"), n: inp("nº") };
  const mf = msg();
  const addFio = () => {
    const v = (k) => Tabelas.num(ff[k].value), t = ff.tipo.value;
    let d = v("d"), awg = v("awg");
    if (!(d > 0) && awg > 0) d = MODELOS.fio.diametroAWG(awg) * 1e3;
    const o = { tipo: t, nome: ff.nome.value.trim() || (t === "round" ? "AWG" + awg : t === "foil" ? _t("Folha {0} mm", [d.toFixed(2)]) : ""), awg, d: d * 1e-3, dout: t === "foil" ? 0 : v("dout") * 1e-3, n: t === "litz" ? Math.round(v("n")) : 1, user: true };
    if (!o.nome || ["round", "tiw", "litz", "foil"].some((k) => WIRES[k].some((r) => r.nome === o.nome))) { mf.textContent = _t("Informe um nome que ainda não exista na tabela."); return; }
    if (!(o.d > 0) || (t !== "foil" && !(o.dout >= o.d))) { mf.textContent = t === "foil" ? _t("Informe a espessura da folha.") : _t("Informe o diâmetro do cobre (ou o AWG) e um diâmetro externo maior que o do cobre."); return; }
    if (t === "litz" && !(o.n > 0)) { mf.textContent = _t("Litz: informe o número de fios elementares."); return; }
    WIRES[t].push(o);
    if (t === "foil" && !S.opt.foils.includes(d)) S.opt.foils.push(d);
    if (t === "litz" && !S.opt.litzSel.includes(o.nome)) S.opt.litzSel.push(o.nome);
    refresh(); status(_t("Fio {0} acrescentado.", [o.nome]));
  };
  const formFio = h("div", { class: "addf", "data-tit": _t("Acrescentar fio") },
    h("div", { class: "addg" }, campo(_t("Tipo"), ff.tipo), campo(_t("Nome"), ff.nome), campo("AWG", ff.awg), campo(_t("cobre / espessura mm"), ff.d), campo(_t("diâmetro externo mm (exceto folha)"), ff.dout), campo(_t("Fios (litz)"), ff.n)),
    h("div", { class: "row" }, h("button", { class: "sm", onclick: addFio }, _t("acrescentar")), mf, h("span", { class: "muted" }, _t("Folha: informe a espessura de cobre; a largura é definida pelo carretel. Litz: informe o AWG e os diâmetros do elemento e do cordão."))));
  const fio = [...WIRES.round.map((r) => ({ ...r, tipo: _t("esmaltado"), _k: "round" })), ...WIRES.tiw.map((r) => ({ ...r, tipo: "TIW", _k: "tiw" })), ...WIRES.litz.map((r) => ({ ...r, tipo: "litz", _k: "litz" })), ...WIRES.foil.map((r) => ({ ...r, tipo: _t("folha de cobre"), _k: "foil" }))];
  box.append(bloco(_t("Fios"), _t("Esmaltados e TIW: o otimizador combina até \"Paralelo máx.\" lado a lado. Litz: cordões comerciais (até 2 em paralelo)."), _t("fios"),
    [["tipo", _t("Tipo")], ["nome", _t("Nome")], ["awg", "AWG", "", (v) => (isFinite(v) ? v : "")], ["d", _t("cobre/espessura mm"), _t("diâmetro do fio ou espessura da folha"), mm], ["dout", _t("diâmetro externo mm"), _t("não se aplica à folha"), (v, o) => (o._k === "foil" ? "" : mm(v))], ["n", _t("fios"), "", (v, o) => (o._k === "litz" ? v : "")]],
    fio, (o) => { const L = WIRES[o._k], i = L.findIndex((r) => r.nome === o.nome && r.user); if (i >= 0) L.splice(i, 1); S.opt.litzSel = S.opt.litzSel.filter((x) => x !== o.nome); if (o._k === "foil") S.opt.foils = S.opt.foils.filter((x) => Math.abs(x - o.d * 1e3) >= 1e-6); }, formFio));
  box.append(h("div", { class: "muted" }, _t("Itens acrescentados aqui (linhas destacadas) ficam salvos neste navegador e podem ser removidos no ×. Para levar a outro computador, use \"baixar arquivo\" e substitua o arquivo em js/dados.")));
}

// ---------------- abas e início
// índice da aba Ajuda: um link por título (h2 e h3) do bloco da língua em uso; marca o tópico visível
function indiceAjuda() {
  const pane = $("#p-help"), bloco = pane && pane.querySelector("[data-lang]:not([hidden])");
  if (!bloco) return;
  const nav = h("nav", { class: "aj-indice" }), links = [];
  let fixo = 0; // depois de um clique, o link clicado fica marcado até a rolagem suave terminar
  bloco.querySelectorAll("h2, h3").forEach((t, i) => {
    t.id = t.id || "aj-" + i;
    const a = h("a", { href: "#" + t.id, class: t.tagName === "H3" ? "aj-sub" : "" }, t.textContent);
    a.addEventListener("click", (e) => {
      e.preventDefault();
      t.scrollIntoView({ behavior: "smooth", block: "start" });
      links.forEach((l) => l[1].classList.toggle("on", l[1] === a));
      fixo = Date.now() + 1000;
    });
    nav.append(a);
    links.push([t, a]);
  });
  pane.prepend(nav);
  const marca = () => {
    if (pane.hidden || Date.now() < fixo) return;
    const lim = (parseFloat(getComputedStyle(document.documentElement).getPropertyValue("--topo")) || 96) + 40;
    let at = links[0];
    for (const l of links) if (l[0].getBoundingClientRect().top <= lim) at = l;
    links.forEach((l) => l[1].classList.toggle("on", l === at));
  };
  window.addEventListener("scroll", marca, { passive: true });
  marca();
}

function tab(id) {
  document.querySelectorAll(".tabs button").forEach((b) => b.classList.toggle("on", b.dataset.t === id));
  document.querySelectorAll(".pane").forEach((p) => (p.hidden = p.id !== "p-" + id));
  if (id === "db") renderDB();
  if (id === "ident") renderPrevia();
  if (id === "help") window.dispatchEvent(new Event("scroll"));
}

// redesenha os gráficos com a largura real do contêiner (o texto mantém o mesmo tamanho)
let _rsT = null, _rsW = 0;
window.addEventListener("resize", () => {
  clearTimeout(_rsT);
  _rsT = setTimeout(() => {
    const w = ($("#results") || {}).clientWidth || 0;
    if (Math.abs(w - _rsW) < 8) return; _rsW = w;
    if (S.res && S.res.length) { const sc = window.scrollY; renderResults(); window.scrollTo(0, sc); }
    if (S.cur && S.cur.pcs) {
      const mb = document.querySelector(".mmfbox"); if (mb) mb.innerHTML = mmfSVG(S.cur, mb.clientWidth);
      const fb = document.querySelector(".fpbox"); if (fb) fb.innerHTML = footprintSVG(S.cur, fb.clientWidth);
    }
  }, 150);
});

