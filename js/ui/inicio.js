// ===================================================================
//  Inicialização da página: aplica a identidade visual, recupera as entradas salvas
//  neste navegador, liga os botões da aba Projeto e as abas e desenha a tela inicial.
// ===================================================================
window.addEventListener("DOMContentLoaded", () => {
  // língua: textos fixos da página e seletor; trocar salva as entradas e recarrega a página
  //  (todos os textos, inclusive os montados no carregamento, saem na língua nova)
  I18N.estatico();
  document.title = _t("Projeto de transformadores e indutores") + " — GEDRE";
  const sl = $("#lang");
  Object.entries(I18N.linguas).forEach(([k, v]) => sl.append(h("option", { value: k, selected: k === I18N.lang }, v.nome)));
  sl.addEventListener("change", () => { store.set("magd_state", snapshot()); I18N.usa(sl.value); location.reload(); });
  // altura real do cabeçalho fixo (muda com o zoom e a largura): posição das partes que ficam presas
  const topo = () => document.documentElement.style.setProperty("--topo", $(".topbar").offsetHeight + "px");
  topo(); window.addEventListener("resize", topo);
  // caixas numéricas sem setas (CSS) e sem a rolagem do mouse mudando o valor da caixa em foco
  document.addEventListener("wheel", (e) => { if (e.target.matches && e.target.matches("input[type=number]:focus")) e.target.blur(); }, { passive: true });
  applyTheme();
  applySnap(store.get("magd_state"));
  $("#bSave").addEventListener("click", saveFile);
  $("#bEx").addEventListener("click", menuExemplos);
  $("#fOpen").addEventListener("change", (e) => { if (e.target.files[0]) openFile(e.target.files[0]); e.target.value = ""; });
  $("#bNew").addEventListener("click", resetAll);
  // qualquer edição na coluna de entradas é salva automaticamente (com atraso, ver autosave)
  document.addEventListener("input", (e) => { if (e.target.closest("#inputs")) autosave(); });
  document.addEventListener("change", (e) => { if (e.target.closest("#inputs")) autosave(); });
  $("#bOpt").addEventListener("click", runOpt);
  document.querySelectorAll(".tabs button").forEach((b) => b.addEventListener("click", () => tab(b.dataset.t)));
  indiceAjuda();
  // fim da aba Sobre: versão e data do código (js/versao.js, atualizado a cada commit)
  if (typeof VERSAO !== "undefined") {
    const d = new Date(VERSAO.data + "T12:00:00");
    $("#versao").textContent = _t("Versão") + " " + VERSAO.numero + " · " + (isNaN(d) ? VERSAO.data : d.toLocaleDateString(I18N.locale(), { day: "numeric", month: "short", year: "numeric" }));
  }
  // histórico de versões (js/changelog.js), depois das referências
  if (typeof CHANGELOG !== "undefined") {
    const dt = (s) => { const d = new Date(s + "T12:00:00"); return isNaN(d) ? s : d.toLocaleDateString(I18N.locale(), { day: "numeric", month: "short", year: "numeric" }); };
    $("#changelog").append(...CHANGELOG.map((e) => h("li", {}, h("b", {}, e.v), h("span", { class: "muted" }, " · " + dt(e.data) + " — "), e[I18N.lang] || e.pt)));
  }
  renderInputs(); renderResults();
  // aberta por outra página com #carregar: espera a mensagem "carregar" (ver js/api/api.js)
  if (location.hash === "#carregar") status(_t("Aguardando o projeto da janela que abriu esta página…"));
});
