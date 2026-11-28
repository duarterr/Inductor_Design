// ===================================================================
//  Inicialização da página: aplica a identidade visual, recupera as entradas salvas
//  neste navegador, liga os botões do cabeçalho e as abas e desenha a tela inicial.
// ===================================================================
window.addEventListener("DOMContentLoaded", () => {
  applyTheme();
  applySnap(store.get("magd_state"));
  $("#bSave").addEventListener("click", saveFile);
  $("#fOpen").addEventListener("change", (e) => { if (e.target.files[0]) openFile(e.target.files[0]); e.target.value = ""; });
  $("#bNew").addEventListener("click", resetAll);
  // qualquer edição na coluna de entradas é salva automaticamente (com atraso, ver autosave)
  document.addEventListener("input", (e) => { if (e.target.closest("#inputs")) autosave(); });
  document.addEventListener("change", (e) => { if (e.target.closest("#inputs")) autosave(); });
  $("#bOpt").addEventListener("click", runOpt);
  $("#bExp").addEventListener("click", exportPDF);
  // sem projeto selecionado ainda, não há o que exportar
  $("#bExp").disabled = true;
  document.querySelectorAll(".tabs button").forEach((b) => b.addEventListener("click", () => tab(b.dataset.t)));
  renderInputs(); renderResults(); renderWaveWorkspace();
});
