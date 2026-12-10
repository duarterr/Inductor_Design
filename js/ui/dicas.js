// ============================================================================
//  Dicas (tooltips) da página inteira.
//  Cada controle sem "title" recebe a dica pelo texto do seu rótulo, do cabeçalho
//  da coluna ou do placeholder. Chave "aba|texto" vale só naquela aba.
// ============================================================================
const DICAS = {
  // cabeçalho e abas
  "Novo": _t("Volta às entradas iniciais. Núcleos, materiais e fios acrescentados continuam salvos."),
  "Calcular": _t("Varre núcleos, materiais, espiras, arranjos e fios e lista os projetos viáveis, do melhor (maior nota) para o pior."),
  "Cancelar": _t("Interrompe a busca em andamento e mantém os resultados do cálculo anterior."),
  "Projeto": _t("Entradas, resultados e detalhe do projeto escolhido."),
  "Tabelas": _t("Núcleos, materiais e fios usados no cálculo. Aqui também se acrescentam itens novos."),
  "Ajuda": _t("Como fazer um projeto, exemplos, conceitos, modelos e premissas e a API."),
  "Sobre": _t("O que a ferramenta faz, autoria e referências."),
  "Relatório": _t("O relatório de produção (PDF) do projeto selecionado, completo, como sai no Exportar PDF."),

  // seções
  "Identificação do projeto": _t("Dados de registro. Só aparecem no PDF; não afetam o cálculo."),
  "Operação (pior caso)": _t("Ponto de operação usado no cálculo: frequência, indutância, temperatura e nº de harmônicos."),
  "Enrolamentos": _t("Um bloco por enrolamento. O 1º é a referência de L, fluxo e MMF."),
  "Metas e limites": _t("Restrições que descartam projetos (B, J, ΔT, entreferro) e o alvo de dispersão."),
  "Construção": _t("Fitas, margens e fatores de empacotamento do carretel."),
  "Otimização": _t("Como a busca anda: tolerâncias das relações de espiras, candidatos por enrolamento, arranjos de intercalação e pesos da nota."),
  "Núcleos, materiais e fios": _t("O que o otimizador pode usar: núcleos, materiais de ferrite e fios (faixa de AWG, paralelo, litz e folhas)."),

  // identificação
  "Nome do projeto": _t("Título do relatório e nome sugerido ao salvar o .json e o PDF."),
  "Projetista": _t("Quem projetou (vai para o carimbo do relatório)."),
  "E-mail / contato": _t("Contato do projetista, impresso no carimbo do relatório."),
  "Cliente / aplicação": _t("Para quem ou para qual circuito é o componente."),
  "Código do item": _t("Código interno do componente (entra no nome do PDF)."),
  "Revisão": _t("Letra ou número da revisão (entra no nome do PDF)."),
  "Observações": _t("Texto livre impresso no relatório."),

  // operação
  "fs": _t("Frequência de comutação. Define as harmônicas de corrente e a perda no núcleo."),
  "T cobre": _t("Temperatura do cobre para a resistividade e a profundidade pelicular."),
  "T núcleo": _t("Temperatura do núcleo usada nas perdas (separada da do cobre). Só corrige as perdas nos materiais que têm curva Pv×T de datasheet; nos demais, não há correção de temperatura."),
  "Harmônicos": _t("Nº de harmônicas da corrente usadas no cálculo de Dowell (mais = mais preciso e mais lento)."),

  // enrolamentos
  "Nome": _t("Nome do enrolamento, usado nos arranjos de intercalação e no relatório."),
  "Espiras": _t("Número de espiras: vale só como relação entre os enrolamentos e aceita frações (ex.: 36 : 10 : 2,5). O cálculo acha as espiras, sempre inteiras, com a relação dentro da tolerância."),
  "Ipk": _t("Corrente de pico do enrolamento (A)."),
  "Irms": _t("Corrente eficaz do enrolamento (A). Com a forma escolhida ao lado, define a condução; use “Visualizar” para ver um período completo de fsw."),
  "esmaltado": _t("Permite fio esmaltado redondo (tabela fios.js), sozinho ou em paralelo."),
  "TIW": _t("Permite fio de isolação tripla (TIW), para isolação reforçada sem fita de margem."),
  "litz": _t("Permite fio litz comercial (cordões marcados em Otimização)."),
  "folha": _t("Permite folha de cobre, com as espessuras listadas em Otimização."),
  "+ enrolamento": _t("Acrescenta um enrolamento. Corrente baixa (menos de 10% dos ampère-espiras do 1º) é tratada como enrolamento de sinal."),

  // metas
  "B pico máx.": _t("Densidade de fluxo de pico máxima no núcleo (T). Define o N mínimo."),
  "J máx.": _t("Densidade de corrente eficaz máxima no cobre (A/mm²). Define a seção mínima de cada fio."),
  "ΔT máx.": _t("Elevação de temperatura máxima estimada (°C), pela resistência térmica do núcleo."),
  "Dispersão alvo": _t("Dispersão desejada, em % de L. Penaliza a nota; descarta só se \"Exigir\" estiver marcado."),
  "Entreferro máx.": _t("Entreferro máximo aceito na perna central (mm). Entreferros grandes aumentam o espraiamento e a perda no cobre próximo."),
  "Exigir dispersão ≤ alvo (senão só penaliza)": _t("Marcado: projetos acima do alvo de dispersão são descartados. Desmarcado: só pioram a nota."),

  // construção
  "Fita entre enr.": _t("Nº de camadas de fita entre enrolamentos diferentes."),
  "Espessura fita": _t("Espessura de uma camada de fita (mm)."),
  "Fita externa": _t("Nº de camadas de fita por fora do último enrolamento."),
  "Isol. folha": _t("Espessura do isolante entre voltas de folha (mm)."),
  "Camadas": _t("Como as espiras se distribuem: igualmente entre as camadas, ou camadas cheias e a última parcial."),
  "Modelo de Fr": _t("Modelo do fator de resistência CA com condução simultânea (transformador). \"Dowell por porção\" é a referência. No flyback (fluxo pela corrente, 2+ enrolamentos) as perdas usam a condução alternada e este seletor não se aplica."),

  // otimização
  "AWG mín.": _t("Fio mais grosso permitido (AWG menor = mais grosso)."),
  "AWG máx.": _t("Fio mais fino permitido (AWG maior = mais fino)."),
  "Paralelo máx.": _t("Quantos fios esmaltados ou TIW iguais podem ir lado a lado no mesmo enrolamento."),
  "Espessuras (mm)": _t("Espessuras de folha de cobre testadas, separadas por vírgula."),
  "todos": _t("Marca todos os itens desta lista."),
  "nenhum": _t("Desmarca todos os itens desta lista."),
  "filtrar (núcleo, material, arranjo, fio)…": _t("Mostra só as linhas que contêm o texto digitado."),

  // tabela de resultados
  "proj|#": _t("Posição pela ordenação atual."),
  "proj|Núcleo": _t("Conjunto núcleo + carretel."),
  "Mat.": _t("Material de ferrite."),
  "Espiras": _t("Espiras de cada enrolamento, na ordem da lista de enrolamentos."),
  "proj|Arranjo": _t("Ordem das porções do carretel para fora. P/2 = metade das espiras de P naquela porção."),
  "proj|Fios": _t("Fio de cada enrolamento de potência (enrolamentos de sinal omitidos)."),
  "Bpk T": _t("Densidade de fluxo de pico no núcleo."),
  "lg mm": _t("Entreferro estimado na perna central, com espraiamento."),
  "Pcu W": _t("Perda no cobre (CC + CA por Dowell), todos os enrolamentos."),
  "Pnúc W": _t("Perda no núcleo pela iGSE. Materiais com curvas Pv×B de datasheet usam a perda interpolada das curvas; os demais usam o Steinmetz de um ponto da tabela."),
  "Ptot W": _t("Perda total = cobre + núcleo."),
  "ΔT °C": _t("Elevação de temperatura estimada = Ptot × Rth do núcleo."),
  "Llk µH": _t("Indutância de dispersão vista do 1º enrolamento."),


  // tabela de enrolamentos e editor
  "Enrolamento": _t("Nome do enrolamento."),
  "Fio": _t("Fio escolhido (nº em paralelo × bitola, litz ou folha)."),
  "Irms A": _t("Corrente eficaz calculada da forma de onda."),
  "J A/mm²": _t("Densidade de corrente eficaz no cobre."),
  "Rcc mΩ": _t("Resistência CC do enrolamento, na temperatura do cobre."),
  "Fr": _t("Fator de resistência CA/CC ponderado pelas harmônicas (Dowell)."),
  "Pcu mW": _t("Perda no cobre deste enrolamento."),
  "Tipo": _t("Tipo de condutor: esmaltado, TIW, litz ou folha."),
  "Núcleo": _t("Conjunto núcleo + carretel."),
  "Material": _t("Material de ferrite."),
  "Arranjo (do carretel para fora)": _t("Ordem das porções. Ex.: P/2 S P/2 = sanduíche. Use os nomes dos enrolamentos."),
  "fio": _t("Bitola do fio (tabela fios.js)."),
  "cordão": _t("Cordão litz (tabela fios.js)."),
  "paralelo": _t("Quantos fios iguais lado a lado."),
  "t mm": _t("Espessura da folha (mm)."),
  "copiar": _t("Copia a folha de bobinagem como texto."),

  // aba tabelas
  "db|Nome": _t("Nome do item. Não pode repetir um existente."),
  "db|Núcleo": _t("Nome do conjunto núcleo + carretel."),
  "Família": _t("Agrupa os núcleos no seletor (PQ, RM, E, EFD…)."),
  "Ae mm²": _t("Área efetiva da seção do núcleo."),
  "le mm": _t("Comprimento efetivo do caminho magnético."),
  "Ve mm³": _t("Volume efetivo do núcleo (sem valor, usa Ae·le)."),
  "lN mm": _t("Comprimento médio de espira do carretel (MLT)."),
  "b mm": _t("Largura útil do carretel, entre as abas (direção axial)."),
  "h mm": _t("Altura útil de bobinagem (direção radial)."),
  "Perna": _t("Formato da perna central: redonda (PQ, RM, ETD), retangular (E, EFD) ou oblonga (ATQ: retângulo com as pontas arredondadas)."),
  "perna": _t("Formato da perna central."),
  "placa X mm": _t("Contorno do componente montado (núcleo + carretel) visto de cima, numa direção. Vazio: área estimada pelo Ve."),
  "placa Y mm": _t("Contorno do componente montado (núcleo + carretel) visto de cima, na outra direção."),
  "altura Z mm": _t("Altura do componente acima da placa, sem os pinos. Vazio: estimada pelo Ve."),
  "tubo A mm": _t("Tubo do carretel, medida externa: diâmetro (perna redonda) ou medida na direção X (perna retangular ou oblonga). Define o comprimento da 1ª espira."),
  "tubo B mm": _t("Tubo do carretel, medida externa na direção Y (só perna retangular ou oblonga)."),
  "Pv100 kW/m³": _t("Perda volumétrica senoidal a 100 kHz, 200 mT de pico e ~100 °C. Só é usada (com α e β) no material sem curvas Pv×B."),
  "Fonte do material": _t("Fabricante ou origem dos dados de material."),
  "α": _t("Expoente de frequência de Steinmetz (só sem curvas Pv×B)."),
  "β": _t("Expoente de indução de Steinmetz (só sem curvas Pv×B)."),
  "Tref °C": _t("Temperatura em que as curvas Pv×B foram lidas no datasheet (quase sempre 100 °C)."),
  "Curvas Pv×B": _t("Pontos das curvas senoidais do datasheet, um por linha: f (kHz); B de pico (mT); Pv (kW/m³). Pelo menos 2 frequências, cada uma com pelo menos 2 valores de B. Com curvas, Pv100, α e β não são usados."),
  "Curva Pv×T": _t("Opcional: um ponto por linha, T (°C); Pv(T)/Pv(Tref). Sem ela, não há correção de temperatura."),
  "Bsat T": _t("Indução de saturação a 100 °C."),
  "µr": _t("Permeabilidade relativa inicial."),
  "AWG": _t("Bitola AWG (no litz, do fio elementar)."),
  "Ø cobre mm": _t("Diâmetro do cobre (no litz, do fio elementar). Sem valor, é calculado pelo AWG."),
  "Ø externo mm": _t("Diâmetro externo com isolação (no litz, do cordão)."),
  "Fios (litz)": _t("Número de fios elementares do cordão litz."),
  "fios": _t("Número de fios elementares (só litz)."),
  "db|Tipo": _t("Esmaltado, TIW ou litz."),
  "acrescentar": _t("Acrescenta o item à tabela; fica salvo neste navegador."),


  // subtítulos (coluna de entradas)
  "proj|Núcleos": _t("Conjuntos núcleo + carretel testados. Clique numa família (EFD, PQ…) para marcar ou desmarcar todos dela."),
  "proj|Materiais": _t("Materiais de ferrite testados em cada núcleo."),
  "Esmaltados e TIW": _t("Fios redondos da tabela fios.js dentro da faixa de AWG, combinados lado a lado até o paralelo máximo. Só entram nos enrolamentos com o tipo marcado."),
  "Litz comerciais (tabela fios.js)": _t("Cordões litz que o otimizador pode usar (até 2 em paralelo), só nos enrolamentos com \"litz\" marcado."),
  "Arranjos": _t("Ordens de intercalação testadas, do carretel para fora. P/2 = metade das espiras de P naquela porção. Desmarque as que não quiser testar."),
  "Incluir arranjos ligados nos pinos do carretel (P/2*, P‖2)": _t("Além dos arranjos de fio contínuo, testa as mesmas divisões em série com as partes cortadas e ligadas nos pinos do carretel (P/2*: mesmo resultado elétrico, montagem mais fácil) e os sanduíches de ramos em paralelo ligados no mesmo par de pinos (P‖2 S P‖2: cada ramo tem N espiras e leva metade da corrente)."),

  // títulos dos cards de resultado e detalhe
  "Perdas × dispersão": _t("Cada ponto é um projeto viável: perda total × dispersão (sem secundário, × volume do núcleo). A cor é a família do núcleo; clique num ponto para abrir o projeto."),
  "Perdas × volume": _t("Com um enrolamento, não há dispersão entre enrolamentos. O gráfico mostra perda total × volume do núcleo. A cor é a família do núcleo; clique num ponto para abrir o projeto."),
  "Editar este projeto": _t("Ajuste núcleo, material, arranjo, espiras e fios do projeto selecionado; tudo é recalculado na hora com as entradas atuais."),
  "Corte da janela": _t("À direita, meia seção da janela em escala, com as camadas de cada porção e as fitas; à esquerda, o núcleo inteiro com o entreferro."),
  "Esquema elétrico": _t("Enrolamentos com o ponto de início (mesmo sentido de bobinagem), as espiras e os pinos informados."),
  "Perfil de MMF": _t("Força magnetomotriz ao longo da altura da janela, por ampère-espira do enrolamento. Onde |F| é maior, o campo nas camadas é maior e as perdas por proximidade também."),
  "Perfil de MMF na comutação": _t("Força magnetomotriz ao longo da altura da janela no instante da comutação, por ampère-espira do 1º enrolamento. A área sob F² dá a dispersão; onde |F| é maior, as perdas por proximidade são maiores."),
  "Ocupação na placa": _t("Contorno do componente montado: vista de cima (área ocupada na placa) e vista lateral (altura acima da placa), com cotas."),
  "Folha de bobinagem": _t("Instruções de bobinagem em texto, passo a passo, para copiar e entregar a quem vai montar."),

  // aba tabelas: títulos e formulários
  "Núcleos (núcleo + carretel)": _t("Conjuntos núcleo + carretel disponíveis (arquivo js/dados/nucleos.js). As linhas destacadas foram acrescentadas aqui."),
  "db|Materiais": _t("Materiais de ferrite disponíveis (arquivo js/dados/materiais.js), com os parâmetros de Steinmetz."),
  "db|Fios": _t("Fios esmaltados, TIW e litz disponíveis (arquivo js/dados/fios.js)."),
  "Acrescentar núcleo": _t("Inclui um conjunto núcleo + carretel; fica salvo neste navegador. Use \"baixar arquivo\" para levar a outro computador."),
  "Acrescentar material": _t("Inclui um material de ferrite; fica salvo neste navegador."),
  "Acrescentar fio": _t("Inclui um fio; fica salvo neste navegador. Litz novo já entra marcado em \"Litz comerciais\"."),
};

// texto que identifica um elemento para procurar a dica em DICAS (rótulo do campo, texto do botão,
// cabeçalho da coluna da tabela, placeholder…)
function _rotulo(el) {
  const t = (s) => (s || "").replace(/\s+/g, " ").replace(/[:\s]+$/, "").trim();
  // títulos de card e subtítulos: só o texto próprio (sem os botões ao lado)
  if (el.matches(".ch b")) return t(el.textContent);
  if (el.classList.contains("sub")) return t([...el.childNodes].filter((n) => n.nodeType === 3).map((n) => n.textContent).join(""));
  if (el.classList.contains("kpi")) { const k = el.querySelector(".kt"); return k ? "kpi|" + t(k.textContent) : ""; }
  if (["BUTTON", "SUMMARY", "TH"].includes(el.tagName) || el.classList.contains("tg")) return t(el.textContent);
  if (el.tagName === "LABEL" && el.classList.contains("chk")) return t(el.textContent);
  const lab = el.closest("label");
  if (lab) {
    const fl = lab.querySelector(".fl");
    if (fl) return t(fl.textContent);
    const own = ([...lab.childNodes].find((n) => n.nodeType === 3 && n.textContent.trim()) || {}).textContent || "";
    if (t(own)) return t(own);
  }
  const td = el.closest("td");
  if (td) { const tb = td.closest("table"), th = tb && tb.querySelectorAll("thead th")[td.cellIndex]; if (th && t(th.textContent)) return t(th.textContent); }
  return t(el.placeholder || "");
}
// dica de um chip de núcleo, material ou arranjo, montada a partir dos dados do item
function _dicaChip(el) {
  const n = el.textContent.trim();
  const c = (typeof CORES !== "undefined" ? CORES : []).find((x) => x.n === n);
  if (c) return _t("{0}: Ae {1} mm², le {2} mm, Ve {3} mm³, b×h {4}×{5} mm, lN {6} mm", [c.n, fx(c.Ae, 1), fx(c.le, 1), fx(c.Ve, 0), fx(c.b, 2), fx(c.h, 2), fx(c.MLT, 1)]);
  const m = (typeof MATS !== "undefined" ? MATS : []).find((x) => x.n === n);
  if (m) {
    const r = MODELOS.perdasNucleo.resumo(m);
    return _t("{0} ({1}): Bsat {2} T, µr {3}; ", [m.n, m.src || "?", fx(m.Bsat, 2), fx(m.mu, 0)]) + (r.curvas
      ? _t("curvas de datasheet {0}–{1} kHz, {2}–{3} mT a {4} °C{5}; a 100 kHz/200 mT: Pv {6} kW/m³, α {7}, β {8}", [fx(r.fmin, 0), fx(r.fmax, 0), fx(r.Bmin, 0), fx(r.Bmax, 0), fx(r.tref, 0), r.corrT ? " + Pv×T" : "", fx(r.Pv100, 0), fx(r.alfa, 2), fx(r.beta, 2)])
      : _t("Steinmetz de 1 ponto: Pv100 {0} kW/m³, α {1}, β {2}", [fx(m.P100, 0), fx(m.a, 2), fx(m.bt, 2)]));
  }
  if (n.includes("·")) return _t("Arranjo do carretel para fora. P/2 = metade das espiras de P nessa porção; * = partes cortadas e ligadas nos pinos; ‖2 = um de 2 ramos em paralelo. Desmarque para não testar.");
  return "";
}
// percorre a página e põe o tooltip (title) em cada controle que ainda não tem um
function aplicaDicas(root) {
  // 1º os controles; depois os títulos (.sub, cabeçalho de card), para o tooltip de um título
  //  não esconder o dos botões dentro dele
  const sel = "input,select,textarea,button,summary,th,.tg,.chip,.kpi,label.chk";
  const R = root || document;
  [...R.querySelectorAll(sel), ...R.querySelectorAll(".sub,.ch b")].forEach((el) => {
    if (el.title || el.closest("[title]:not([title=''])")) return;
    if (el.type === "file" || el.type === "hidden") return;
    let d = "";
    if (el.classList.contains("chip")) d = _dicaChip(el);
    if (!d && el.tagName === "BUTTON" && el.classList.contains("lk") && typeof CORES !== "undefined" && CORES.some((c) => c.fam === el.textContent.trim()))
      d = _t("Marca ou desmarca todos os núcleos {0}.", [el.textContent.trim()]);
    if (!d) {
      // o rótulo mostrado pode estar traduzido: as chaves de DICAS são o texto em português
      const k0 = _rotulo(el), k = k0.startsWith("kpi|") ? "kpi|" + I18N.orig(k0.slice(4)) : I18N.orig(k0);
      const pane = (el.closest(".pane") || {}).id || "";
      d = DICAS[pane.replace("p-", "") + "|" + k] || DICAS[k] || "";
    }
    // num campo com rótulo, o tooltip vai no rótulo inteiro (texto + caixa + unidade)
    if (d) (el.closest("label.fld") || el).title = d;
  });
}
// a tela é redesenhada com frequência: observa as mudanças no DOM e reaplica as dicas
// (com um pequeno atraso, para juntar várias mudanças numa só passada)
let _dicaT = null;
new MutationObserver(() => { clearTimeout(_dicaT); _dicaT = setTimeout(() => aplicaDicas(), 60); })
  .observe(document.documentElement, { childList: true, subtree: true });
