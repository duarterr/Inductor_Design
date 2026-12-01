// ===================================================================
//  Identidade visual GEDRE (fixa: logo, cores, instituição), identificação do projeto
//  e aba "Relatório"
// ===================================================================
const IDENT = Object.freeze({
  org: "GEDRE – Inteligência em Iluminação",
  unit: "Universidade Federal de Santa Maria · Centro de Tecnologia · Prédio 10, sala 440",
  contact: "gedre@gedre.ufsm.br · (55) 3220-9492 · ufsm.br/gedre",
  c1: "#243e74", c2: "#5b8fd9",
  // logo GEDRE (branco, fundo transparente): PNG para a tela; JPEG + máscara alfa (zlib) para o PDF
  logo: GEDRE_LOGO.logo, logoJpg: GEDRE_LOGO.logoJpg, logoW: GEDRE_LOGO.logoW, logoH: GEDRE_LOGO.logoH, logoA: GEDRE_LOGO.logoA, logoAz: true, logoBox: false,
});
// identidade em uso (o relatório lê daqui)
function identity() { return IDENT; }
// cor "#rrggbb" → [r, g, b] de 0 a 255
function hex2rgb(c) { const v = pdfColor(c) || [0, 0, 0]; return v.map((t) => Math.round(t * 255)); }
// [r, g, b] de 0 a 255 → "#rrggbb"
function rgb2hex(a) { return "#" + a.map((v) => Math.max(0, Math.min(255, Math.round(v))).toString(16).padStart(2, "0")).join(""); }
// mistura as cores a e b: t = 0 dá a, t = 1 dá b
function mixHex(a, b, t) { const A = hex2rgb(a), B = hex2rgb(b); return rgb2hex(A.map((v, i) => v + (B[i] - v) * t)); }
// luminância relativa (0 = preto, 1 = branco), para decidir texto claro ou escuro sobre a cor
function lum(c) { const [r, g, b] = hex2rgb(c).map((v) => { v /= 255; return v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); }); return 0.2126 * r + 0.7152 * g + 0.0722 * b; }
// cores da interface derivadas das cores GEDRE + logo e nome no cabeçalho
function applyTheme() {
  const I = IDENT, r = document.documentElement.style;
  const light = lum(I.c2) > 0.45;
  r.setProperty("--bg", mixHex(I.c1, "#ffffff", 0.94));
  r.setProperty("--line", mixHex(I.c1, "#ffffff", 0.84));
  r.setProperty("--brand", I.c1);
  r.setProperty("--brand2", mixHex(I.c1, "#ffffff", 0.1));
  r.setProperty("--brand3", mixHex(I.c1, "#ffffff", 0.22));
  r.setProperty("--accf", I.c2);
  r.setProperty("--acc", light ? mixHex(I.c2, "#000000", 0.38) : I.c2);
  r.setProperty("--acc2", light ? mixHex(I.c2, "#000000", 0.52) : mixHex(I.c2, "#000000", 0.25));
  r.setProperty("--acc-ink", light ? "#1c2127" : "#ffffff");
  r.setProperty("--sel", mixHex(I.c2, "#ffffff", 0.88));
  const lb = $("#logoBox"), li = $("#logoImg");
  if (lb) { lb.hidden = !I.logo; lb.classList.toggle("plate", !!I.logoBox); if (I.logo) li.src = I.logo; }
  const on = $("#orgName");
  if (on) on.textContent = I.org || "";
}

// ---------------- identificação do projeto (coluna de entradas)
function defInfo() { return { projetista: "Equipe GEDRE", email: "gedre@gedre.ufsm.br", nome: "", cliente: "", codigo: "", rev: "A", obs: "" }; }
// campo de texto (ou área de texto, com opts.area) ligado a obj[key]; opts.on é chamado a cada edição
function txt(obj, key, opts = {}) {
  const tag = opts.area ? "textarea" : "input";
  const e = h(tag, {
    type: opts.area ? null : opts.type || "text", class: opts.cls || "wide", value: opts.area ? null : obj[key] ?? "", placeholder: opts.ph || "", rows: opts.area ? opts.rows || 2 : null,
    oninput: (ev) => { obj[key] = ev.target.value; opts.on && opts.on(); }
  });
  if (opts.area) e.value = obj[key] ?? "";
  return e;
}
// card "Identificação do projeto" da coluna de entradas (dados que saem só no relatório)
function infoSection() {
  if (!S.info) S.info = defInfo();
  const I = S.info;
  const f = (lab, el) => h("label", { class: "fld ff" }, h("span", { class: "fl" }, lab), el);
  return section(_t("Identificação do projeto"), true,
    f(_t("Nome do projeto"), txt(I, "nome", { ph: _t("ex.: Trafo flyback 100 W") })),
    h("div", { class: "g2" },
      f(_t("Projetista"), txt(I, "projetista", { ph: "nome" })),
      f(_t("E-mail / contato"), txt(I, "email", { ph: "e-mail" })),
      f(_t("Cliente / aplicação"), txt(I, "cliente", { ph: _t("ex.: driver LED 100 W") })),
      f(_t("Código do item"), txt(I, "codigo", { ph: "ex.: TR-0012" })),
      f(_t("Revisão"), txt(I, "rev", { ph: "A" }))),
    h("label", { class: "fld ff" }, h("span", { class: "fl" }, _t("Observações")), txt(I, "obs", { area: true, ph: _t("Aparecem no relatório") })),
    h("div", { class: "muted" }, _t("Campos vazios saem em branco no PDF, para preencher à mão.")));
}

// ---------------- aba "Relatório": o PDF real do projeto selecionado, ocupando a tela, e o botão de exportar
let _pvUrl = null;
function renderPrevia() {
  window.scrollTo(0, 0);
  const box = $("#ident");
  box.innerHTML = "";
  if (_pvUrl) { URL.revokeObjectURL(_pvUrl); _pvUrl = null; }
  const R = S.cur;
  if (!R || !R.pcs) {
    box.append(h("div", { class: "empty" }, _t("Nenhum projeto selecionado. Clique em Calcular na aba Projeto e escolha um projeto: aqui aparece o relatório de produção completo dele.")));
    return;
  }
  let rel;
  try { rel = montaRelatorio(R); }
  catch (e) { box.append(h("div", { class: "flags" }, _t("Não foi possível montar o relatório: ") + e.message)); return; }
  _pvUrl = URL.createObjectURL(new Blob([rel.bytes], { type: "application/pdf" }));
  const fr = h("iframe", { class: "pvframe", src: _pvUrl + "#zoom=100", title: _t("Relatório") });
  box.append(
    h("div", { class: "pvbar" },
      h("b", {}, `${R.core.n} · ${R.mat.n} · ${R.d.N.join(":")}`),
      h("span", { class: "muted" }, _t(" — {0} página{1} · {2}", [rel.pages, rel.pages > 1 ? "s" : "", rel.fname])),
      R.ok ? null : h("span", { class: "warn" }, _t(" · projeto inviável: ") + R.reasons.join("; ")),
      h("button", { class: "bp", id: "bExp", onclick: exportPDF, title: _t("Exporta o relatório de produção (PDF) do projeto selecionado: corte, sequência de bobinagem, comprimentos de fio, materiais e ensaios") }, _t("Exportar PDF"))),
    fr);
  ajustaPrevia();
}
// o quadro da prévia vai até o fim da janela (o relatório inteiro num só viewport, com rolagem própria)
function ajustaPrevia() {
  const fr = document.querySelector("#ident .pvframe");
  if (!fr || fr.offsetParent === null) return;
  fr.style.height = Math.max(320, window.innerHeight - fr.getBoundingClientRect().top - 14) + "px";
}
window.addEventListener("resize", ajustaPrevia);
