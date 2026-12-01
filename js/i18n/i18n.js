// ===================================================================
//  Idiomas da interface e do relatório
//
//  O texto em português fica no próprio código, dentro de _t("..."), e é a chave da
//  tradução. Cada língua é um arquivo js/i18n/<código>.js com um dicionário
//  { "texto em português": "tradução" }; o que faltar no dicionário sai em português.
//
//  Variáveis no meio do texto: _t("{n} projetos viáveis", { n: 12 }) ou, por posição,
//  _t("Núcleo {0} acrescentado.", [nome]). A tradução usa as mesmas marcas {n}/{0}.
//
//  Para acrescentar uma língua:
//    1. copie js/i18n/en.js para js/i18n/<código>.js e troque I18N.dic.en por I18N.dic.<código>
//    2. traduza os valores (as chaves, em português, ficam como estão)
//    3. acrescente a língua em I18N.linguas, abaixo, e o <script> dela no index.html
//  ferramentas/i18n_conferir.py lista as chaves que faltam ou sobram em cada língua.
//
//  Textos longos com marcação (aba Modelos e premissas) ficam no index.html, um bloco
//  por língua: <div data-lang="pt">…</div><div data-lang="en">…</div>.
// ===================================================================
const I18N = {
  // código → { nome no seletor, separador decimal, código para o atributo lang da página }
  linguas: {
    pt: { nome: "Português", dec: ",", html: "pt-BR" },
    en: { nome: "English", dec: ".", html: "en" },
  },
  dic: {},          // preenchido por js/i18n/<código>.js
  lang: "pt",
  _rev: null,       // tradução → português (para achar a dica de um rótulo já traduzido)

  // texto traduzido; vars: objeto ({nome}) ou lista ({0}, {1}…)
  t(s, vars) {
    if (s === undefined || s === null) return "";
    const d = this.lang !== "pt" && this.dic[this.lang];
    let r = (d && d[s]) || s;
    if (vars) r = r.replace(/\{(\w+)\}/g, (m, k) => (vars[k] !== undefined ? vars[k] : m));
    return r;
  },
  // português original de um texto mostrado (o próprio texto se não for tradução)
  orig(s) {
    if (this.lang === "pt" || !this.dic[this.lang]) return s;
    if (!this._rev || this._rev.lang !== this.lang) {
      const m = new Map();
      Object.entries(this.dic[this.lang]).forEach(([pt, tr]) => { if (!m.has(tr)) m.set(tr, pt); });
      this._rev = { lang: this.lang, m };
    }
    return this._rev.m.get(s) || s;
  },
  dec() { return (this.linguas[this.lang] || this.linguas.pt).dec; },
  locale() { return (this.linguas[this.lang] || this.linguas.pt).html; },
  // escolhe a língua (guarda no navegador) e ajusta a página estática
  usa(l) {
    this.lang = this.linguas[l] ? l : "pt";
    try { localStorage.setItem("magd_lang", this.lang); } catch (e) {}
    this.estatico();
  },
  inicial() {
    let l = null;
    try { l = localStorage.getItem("magd_lang"); } catch (e) {}
    this.lang = this.linguas[l] ? l : "pt";
  },
  // textos fixos do index.html: data-i18n (texto) e data-i18n-title (tooltip) guardam o
  //  português na 1ª passada; blocos data-lang aparecem só na língua escolhida
  estatico(root = document) {
    document.documentElement.lang = (this.linguas[this.lang] || this.linguas.pt).html;
    root.querySelectorAll("[data-i18n]").forEach((el) => {
      if (!el.dataset.pt) el.dataset.pt = el.textContent.trim();
      el.textContent = this.t(el.dataset.pt);
    });
    root.querySelectorAll("[data-i18n-title]").forEach((el) => {
      if (!el.dataset.ptTitle) el.dataset.ptTitle = el.getAttribute("title") || "";
      el.title = this.t(el.dataset.ptTitle);
    });
    // em cada grupo de blocos irmãos, mostra o da língua escolhida (ou o português, se faltar)
    root.querySelectorAll("[data-lang]").forEach((el) => {
      const tem = el.parentElement.querySelector(`:scope > [data-lang="${this.lang}"]`);
      el.hidden = el.dataset.lang !== (tem ? this.lang : "pt");
    });
  },
};
I18N.inicial();
const _t = (s, vars) => I18N.t(s, vars);
