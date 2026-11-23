// ===================================================================
//  Identidade visual (logo, cores, instituição) e dados do projeto
// ===================================================================
const DEF_IDENT = {
  org: "GEDRE – Inteligência em Iluminação",
  unit: "Universidade Federal de Santa Maria · Centro de Tecnologia · Prédio 10, sala 440",
  contact: "gedre@gedre.ufsm.br · (55) 3220-9492 · ufsm.br/gedre",
  c1: "#243e74", c2: "#5b8fd9",
  projetista: "", email: "",
  // logo GEDRE (branco, fundo transparente): PNG para a tela; JPEG + máscara alfa (zlib) para o PDF
  logo: GEDRE_LOGO.logo, logoJpg: GEDRE_LOGO.logoJpg, logoW: GEDRE_LOGO.logoW, logoH: GEDRE_LOGO.logoH, logoA: GEDRE_LOGO.logoA, logoAz: true, logoBox: false,
};
let IDENT = { ...DEF_IDENT, ...(store.get("magd_ident2") || {}) };
function identity() { return IDENT; }
function setIdent(o) { IDENT = { ...DEF_IDENT, ...IDENT, ...o }; store.set("magd_ident2", IDENT); applyTheme(); }
function hex2rgb(c) { const v = pdfColor(c) || [0, 0, 0]; return v.map((t) => Math.round(t * 255)); }
function rgb2hex(a) { return "#" + a.map((v) => Math.max(0, Math.min(255, Math.round(v))).toString(16).padStart(2, "0")).join(""); }
function mixHex(a, b, t) { const A = hex2rgb(a), B = hex2rgb(b); return rgb2hex(A.map((v, i) => v + (B[i] - v) * t)); }
function lum(c) { const [r, g, b] = hex2rgb(c).map((v) => { v /= 255; return v <= 0.03928 ? v / 12.92 : Math.pow((v + 0.055) / 1.055, 2.4); }); return 0.2126 * r + 0.7152 * g + 0.0722 * b; }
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
// lê a imagem do logo: versão PNG pequena para a tela e JPEG (fundo branco) para o PDF
function loadLogo(file, done) {
  const rd = new FileReader();
  rd.onload = () => {
    const img = new Image();
    img.onload = () => {
      const w0 = img.naturalWidth || 600, h0 = img.naturalHeight || 200;
      const cv = (maxW, maxH, bg) => {
        const k = Math.min(1, maxW / w0, maxH / h0), c = document.createElement("canvas");
        c.width = Math.max(1, Math.round(w0 * k)); c.height = Math.max(1, Math.round(h0 * k));
        const g = c.getContext("2d");
        if (bg) { g.fillStyle = bg; g.fillRect(0, 0, c.width, c.height); }
        g.drawImage(img, 0, 0, c.width, c.height);
        return c;
      };
      const ui = cv(480, 160, null), pd = cv(600, 240, null);
      const g = pd.getContext("2d"), id = g.getImageData(0, 0, pd.width, pd.height), d = id.data;
      const A = new Uint8Array(pd.width * pd.height);
      let transp = false;
      for (let i = 0, j = 0; i < d.length; i += 4, j++) { A[j] = d[i + 3]; if (d[i + 3] < 250) transp = true; if (d[i + 3] === 0) { d[i] = d[i + 1] = d[i + 2] = 255; } d[i + 3] = 255; }
      g.putImageData(id, 0, 0);
      const jpg = pd.toDataURL("image/jpeg", 0.92);
      const fin = (b64, z) => { setIdent({ logo: ui.toDataURL("image/png"), logoJpg: jpg, logoW: pd.width, logoH: pd.height, logoA: transp ? b64 : null, logoAz: z, logoBox: true }); done && done(true); };
      const b64of = (u8) => { let s = ""; for (let i = 0; i < u8.length; i += 0x8000) s += String.fromCharCode.apply(null, u8.subarray(i, i + 0x8000)); return btoa(s); };
      if (transp && typeof CompressionStream !== "undefined") {
        new Response(new Blob([A]).stream().pipeThrough(new CompressionStream("deflate"))).arrayBuffer()
          .then((ab) => fin(b64of(new Uint8Array(ab)), true), () => fin(b64of(A), false));
      } else fin(transp ? b64of(A) : null, false);
    };
    img.onerror = () => done && done(false);
    img.src = rd.result;
  };
  rd.readAsDataURL(file);
}
function defInfo() { return { projetista: IDENT.projetista || "", email: IDENT.email || "", nome: "", cliente: "", codigo: "", rev: "A", obs: "" }; }
function txt(obj, key, opts = {}) {
  const tag = opts.area ? "textarea" : "input";
  const e = h(tag, { type: opts.area ? null : opts.type || "text", class: opts.cls || "wide", value: opts.area ? null : obj[key] ?? "", placeholder: opts.ph || "", rows: opts.area ? opts.rows || 2 : null,
    oninput: (ev) => { obj[key] = ev.target.value; opts.on && opts.on(); } });
  if (opts.area) e.value = obj[key] ?? "";
  return e;
}
function infoSection() {
  if (!S.info) S.info = defInfo();
  const I = S.info;
  const f = (lab, el) => h("label", { class: "fld ff" }, h("span", { class: "fl" }, lab), el);
  return section("Identificação do projeto (vai para o relatório)", true,
    f("Nome do projeto", txt(I, "nome", { ph: "ex.: Trafo flyback 100 W" })),
    h("div", { class: "g2" },
      f("Projetista", txt(I, "projetista", { ph: "nome" })),
      f("E-mail / contato", txt(I, "email", { ph: "e-mail" })),
      f("Cliente / aplicação", txt(I, "cliente", { ph: "ex.: driver LED 100 W" })),
      f("Código do item", txt(I, "codigo", { ph: "ex.: TR-0012" })),
      f("Revisão", txt(I, "rev", { ph: "A" }))),
    h("label", { class: "fld ff" }, h("span", { class: "fl" }, "Observações"), txt(I, "obs", { area: true, ph: "aparecem no relatório, abaixo do carimbo" })),
    h("div", { class: "muted" }, "Campos vazios saem em branco no PDF, para preencher à mão."));
}
function renderIdent() {
  const box = $("#ident");
  box.innerHTML = "";
  const I = { ...IDENT };
  const save = () => setIdent(I);
  const f = (lab, el, tip) => h("label", { class: "fld ff", title: tip || "" }, h("span", { class: "fl" }, lab), el);
  const prev = h("div", { class: "pv" });
  const drawPrev = () => {
    const J = IDENT;
    prev.innerHTML = "";
    prev.append(h("div", { class: "pvband", style: `background:${J.c1};border-bottom:4px solid ${J.c2}` },
      J.logo ? h("span", { class: "pvlogo" + (J.logoBox ? " plate" : "") }, h("img", { src: J.logo, alt: "" })) : h("span", { class: "pvlogo empty plate" }, "logo"),
      h("div", {}, h("div", { class: "pvt" }, "Relatório de produção – Transformador / Indutor"), h("div", { class: "pvo", style: `color:${mixHex(J.c2, "#ffffff", 0.25)}` }, J.org || "")),
),
      h("div", { class: "pvh", style: `border-left:5px solid ${J.c2};color:${J.c1}` }, "1. Núcleo, entreferro e ponto de operação"),
      h("div", { class: "pvf", style: `border-top:2px solid ${J.c2}` }, h("b", { style: `color:${J.c1}` }, [J.org, J.unit].filter(Boolean).join(" · ")), h("div", {}, J.contact || "")));
  };
  const upd = () => { save(); drawPrev(); };
  const fileIn = h("input", { type: "file", accept: "image/png,image/jpeg,image/svg+xml,image/webp", hidden: true,
    onchange: (e) => { const fl = e.target.files[0]; if (fl) loadLogo(fl, (ok) => { status(ok ? "Logo carregado." : "Não foi possível ler a imagem."); renderIdent(); }); e.target.value = ""; } });
  const logoCard = h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, "Logo")),
    h("div", { class: "logoed", style: IDENT.logoBox ? "" : `background:${IDENT.c1}` }, IDENT.logo ? h("img", { src: IDENT.logo, alt: "logo" }) : h("div", { class: "muted" }, "Nenhum logo carregado.")),
    h("div", { class: "row" },
      h("label", { class: "sm" }, IDENT.logo ? "trocar imagem…" : "carregar imagem…", fileIn),
      IDENT.logo ? h("button", { class: "sm", onclick: () => { setIdent({ logo: null, logoJpg: null, logoW: 0, logoH: 0, logoA: null }); renderIdent(); } }, "remover") : null,
      IDENT.logo !== GEDRE_LOGO.logo ? h("button", { class: "sm", onclick: () => { setIdent({ ...GEDRE_LOGO, logoAz: true, logoBox: false }); renderIdent(); } }, "logo GEDRE padrão") : null),
    h("label", { class: "chk" }, h("input", { type: "checkbox", checked: !!IDENT.logoBox, onchange: (e) => { setIdent({ logoBox: e.target.checked }); renderIdent(); } }), "placa branca atrás do logo (para logos escuros)"),
    h("div", { class: "muted" }, "PNG, JPG ou SVG; a transparência é mantida no PDF. Fica salvo neste navegador e vai junto no .json ao salvar o projeto."));
  const colorIn = (k) => h("input", { type: "color", value: I[k], oninput: (e) => { I[k] = e.target.value; upd(); } });
  box.append(
    h("div", { class: "idg" },
      h("div", {},
        h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, "Instituição")),
          f("Nome", txt(I, "org", { on: upd })), f("Unidade / endereço", txt(I, "unit", { on: upd })), f("Contato", txt(I, "contact", { on: upd }))),
        logoCard,
        h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, "Cores")),
          h("div", { class: "row" }, f("Principal (faixas, títulos)", colorIn("c1")), f("Destaque (filetes, botão)", colorIn("c2"))),
          h("button", { class: "sm", onclick: () => { setIdent({ c1: DEF_IDENT.c1, c2: DEF_IDENT.c2 }); renderIdent(); } }, "restaurar cores padrão")),
        h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, "Projetista padrão"), h("span", { class: "muted" }, " — preenche a identificação de projetos novos")),
          h("div", { class: "row" }, f("Nome", txt(I, "projetista", { on: save })), f("E-mail", txt(I, "email", { on: save }))),
          h("button", { class: "sm", onclick: () => { if (!S.info) S.info = defInfo(); S.info.projetista = I.projetista; S.info.email = I.email; autosave(); renderInputs(); status("Projetista aplicado ao projeto atual."); } }, "aplicar ao projeto atual"))),
      h("div", {}, h("div", { class: "card" }, h("div", { class: "ch" }, h("b", {}, "Prévia do relatório"), h("span", { class: "muted" }, " — cabeçalho, título de seção e rodapé")), prev))));
  drawPrev();
}
