// ============================================================================
//  Dicas (tooltips) da página inteira.
//  Cada controle sem "title" recebe a dica pelo texto do seu rótulo, do cabeçalho
//  da coluna ou do placeholder. Chave "aba|texto" vale só naquela aba.
// ============================================================================
const DICAS = {
  // cabeçalho e abas
  "Novo": "Volta às entradas iniciais. Núcleos, materiais e fios acrescentados continuam salvos.",
  "Calcular": "Varre núcleos, materiais, espiras, arranjos e fios e lista os projetos viáveis, do melhor (maior nota) para o pior.",
  "Cancelar": "Interrompe a busca em andamento e mantém os resultados do cálculo anterior.",
  "Projeto": "Entradas, resultados e detalhe do projeto escolhido.",
  "Tabelas": "Núcleos, materiais e fios usados no cálculo. Aqui também se acrescentam itens novos.",
  "Modelos e premissas": "Como perdas, dispersão, entreferro e nota são calculados.",
  "Prévia do relatório": "O relatório de produção (PDF) do projeto selecionado, completo, como sai no Exportar PDF.",

  // seções
  "Identificação do projeto": "Dados de registro. Só aparecem no PDF; não afetam o cálculo.",
  "Operação (pior caso)": "Ponto de operação usado no cálculo: frequência, indutância, temperatura e nº de harmônicos.",
  "Enrolamentos": "Um bloco por enrolamento. O 1º é a referência de L, fluxo e MMF.",
  "Metas e limites": "Restrições que descartam projetos (B, J, ΔT, entreferro) e o alvo de dispersão.",
  "Construção": "Fitas, margens e fatores de empacotamento do carretel.",
  "Otimização": "Como a busca anda: tolerâncias das relações de espiras, candidatos por enrolamento, arranjos de intercalação e pesos da nota.",
  "Núcleos, materiais e fios": "O que o otimizador pode usar: núcleos, materiais de ferrite e fios (faixa de AWG, paralelo, litz e folhas).",

  // identificação
  "Nome do projeto": "Título do relatório e nome sugerido ao salvar o .json e o PDF.",
  "Projetista": "Quem projetou (vai para o carimbo do relatório).",
  "E-mail / contato": "Contato do projetista, impresso no carimbo do relatório.",
  "Cliente / aplicação": "Para quem ou para qual circuito é o componente.",
  "Código do item": "Código interno do componente (entra no nome do PDF).",
  "Revisão": "Letra ou número da revisão (entra no nome do PDF).",
  "Observações": "Texto livre impresso no relatório.",

  // operação
  "fs": "Frequência de comutação. Define as harmônicas de corrente e a perda no núcleo.",
  "T cobre": "Temperatura do cobre para a resistividade e a profundidade pelicular.",
  "T núcleo": "Temperatura do núcleo usada nas perdas (separada da do cobre). Só corrige as perdas nos materiais que têm curva Pv×T de datasheet; nos demais, não há correção de temperatura.",
  "Harmônicos": "Nº de harmônicas da corrente usadas no cálculo de Dowell (mais = mais preciso e mais lento).",

  // enrolamentos
  "Nome": "Nome do enrolamento, usado nos arranjos de intercalação e no relatório.",
  "Espiras": "Número de espiras: vale só como relação entre os enrolamentos (o cálculo acha as espiras).",
  "Ipk": "Corrente de pico do enrolamento (A).",
  "Irms": "Corrente eficaz do enrolamento (A). Com a forma escolhida ao lado, define a condução; use “Visualizar” para ver um período completo de fsw.",
  "esmaltado": "Permite fio esmaltado redondo (tabela fios.js), sozinho ou em paralelo.",
  "TIW": "Permite fio de isolação tripla (TIW), para isolação reforçada sem fita de margem.",
  "litz": "Permite fio litz comercial (cordões marcados em Otimização).",
  "folha": "Permite folha de cobre, com as espessuras listadas em Otimização.",
  "+ enrolamento": "Acrescenta um enrolamento. Corrente baixa (menos de 10% dos ampère-espiras do 1º) é tratada como enrolamento de sinal.",

  // metas
  "B pico máx.": "Densidade de fluxo de pico máxima no núcleo (T). Define o N mínimo.",
  "J máx.": "Densidade de corrente eficaz máxima no cobre (A/mm²). Define a seção mínima de cada fio.",
  "ΔT máx.": "Elevação de temperatura máxima estimada (°C), pela resistência térmica do núcleo.",
  "Dispersão alvo": "Dispersão desejada, em % de L. Penaliza a nota; descarta só se \"Exigir\" estiver marcado.",
  "Entreferro máx.": "Entreferro máximo aceito na perna central (mm). Entreferros grandes aumentam o espraiamento e a perda no cobre próximo.",
  "Exigir dispersão ≤ alvo (senão só penaliza)": "Marcado: projetos acima do alvo de dispersão são descartados. Desmarcado: só pioram a nota.",

  // construção
  "Fita entre enr.": "Nº de camadas de fita entre enrolamentos diferentes.",
  "Espessura fita": "Espessura de uma camada de fita (mm).",
  "Fita externa": "Nº de camadas de fita por fora do último enrolamento.",
  "Isol. folha": "Espessura do isolante entre voltas de folha (mm).",
  "Camadas": "Como as espiras se distribuem: igualmente entre as camadas, ou camadas cheias e a última parcial.",
  "Modelo de Fr": "Modelo do fator de resistência CA com condução simultânea (transformador). \"Dowell por porção\" é a referência. No flyback (fluxo pela corrente, 2+ enrolamentos) as perdas usam a condução alternada e este seletor não se aplica.",

  // otimização
  "AWG mín.": "Fio mais grosso permitido (AWG menor = mais grosso).",
  "AWG máx.": "Fio mais fino permitido (AWG maior = mais fino).",
  "Paralelo máx.": "Quantos fios esmaltados ou TIW iguais podem ir lado a lado no mesmo enrolamento.",
  "Espessuras (mm)": "Espessuras de folha de cobre testadas, separadas por vírgula.",
  "todos": "Marca todos os itens desta lista.",
  "nenhum": "Desmarca todos os itens desta lista.",
  "filtrar (núcleo, material, arranjo, fio)…": "Mostra só as linhas que contêm o texto digitado.",

  // tabela de resultados
  "proj|#": "Posição pela ordenação atual.",
  "proj|Núcleo": "Conjunto núcleo + carretel.",
  "Mat.": "Material de ferrite.",
  "Espiras": "Espiras de cada enrolamento, na ordem da lista de enrolamentos.",
  "proj|Arranjo": "Ordem das porções do carretel para fora. P/2 = metade das espiras de P naquela porção.",
  "proj|Fios": "Fio de cada enrolamento de potência (enrolamentos de sinal omitidos).",
  "Bpk T": "Densidade de fluxo de pico no núcleo.",
  "lg mm": "Entreferro estimado na perna central, com espraiamento.",
  "Pcu W": "Perda no cobre (CC + CA por Dowell), todos os enrolamentos.",
  "Pnúc W": "Perda no núcleo pela iGSE. Materiais com curvas Pv×B de datasheet usam a perda interpolada das curvas; os demais usam o Steinmetz de um ponto da tabela.",
  "Ptot W": "Perda total = cobre + núcleo.",
  "ΔT °C": "Elevação de temperatura estimada = Ptot × Rth do núcleo.",
  "Llk µH": "Indutância de dispersão vista do 1º enrolamento.",


  // tabela de enrolamentos e editor
  "Enrolamento": "Nome do enrolamento.",
  "Fio": "Fio escolhido (nº em paralelo × bitola, litz ou folha).",
  "Irms A": "Corrente eficaz calculada da forma de onda.",
  "J A/mm²": "Densidade de corrente eficaz no cobre.",
  "Rcc mΩ": "Resistência CC do enrolamento, na temperatura do cobre.",
  "Fr": "Fator de resistência CA/CC ponderado pelas harmônicas (Dowell).",
  "Pcu mW": "Perda no cobre deste enrolamento.",
  "Tipo": "Tipo de condutor: esmaltado, TIW, litz ou folha.",
  "Núcleo": "Conjunto núcleo + carretel.",
  "Material": "Material de ferrite.",
  "Arranjo (do carretel para fora)": "Ordem das porções. Ex.: P/2 S P/2 = sanduíche. Use os nomes dos enrolamentos.",
  "fio": "Bitola do fio (tabela fios.js).",
  "cordão": "Cordão litz (tabela fios.js).",
  "paralelo": "Quantos fios iguais lado a lado.",
  "t mm": "Espessura da folha (mm).",
  "copiar": "Copia a folha de bobinagem como texto.",

  // aba tabelas
  "db|Nome": "Nome do item. Não pode repetir um existente.",
  "db|Núcleo": "Nome do conjunto núcleo + carretel.",
  "Família": "Agrupa os núcleos no seletor (PQ, RM, E, EFD…).",
  "Ae mm²": "Área efetiva da seção do núcleo.",
  "Amin mm²": "Área mínima da seção (informativa).",
  "le mm": "Comprimento efetivo do caminho magnético.",
  "Ve mm³": "Volume efetivo do núcleo (sem valor, usa Ae·le).",
  "AN mm²": "Área de enrolamento do carretel (sem valor, usa b·h).",
  "lN mm": "Comprimento médio de espira do carretel (MLT).",
  "b mm": "Largura útil do carretel, entre as abas (direção axial).",
  "h mm": "Altura útil de bobinagem (direção radial).",
  "Perna": "Formato da perna central: redonda (PQ, RM, ETD) ou retangular (E, EFD).",
  "perna": "Formato da perna central.",
  "placa X mm": "Contorno do componente montado (núcleo + carretel) visto de cima, numa direção. Vazio: área estimada pelo Ve.",
  "placa Y mm": "Contorno do componente montado (núcleo + carretel) visto de cima, na outra direção.",
  "altura Z mm": "Altura do componente acima da placa, sem os pinos. Vazio: estimada pelo Ve.",
  "tubo A mm": "Tubo do carretel, medida externa: diâmetro (perna redonda) ou largura (perna retangular). Define o comprimento da 1ª espira.",
  "tubo B mm": "Profundidade externa do tubo do carretel (só perna retangular).",
  "Pv100 kW/m³": "Perda volumétrica senoidal a 100 kHz, 200 mT de pico e ~100 °C. Só é usada (com α e β) no material sem curvas Pv×B.",
  "Fonte do material": "Fabricante ou origem dos dados de material.",
  "α": "Expoente de frequência de Steinmetz (só sem curvas Pv×B).",
  "β": "Expoente de indução de Steinmetz (só sem curvas Pv×B).",
  "Tref °C": "Temperatura em que as curvas Pv×B foram lidas no datasheet (quase sempre 100 °C).",
  "Curvas Pv×B": "Pontos das curvas senoidais do datasheet, um por linha: f (kHz); B de pico (mT); Pv (kW/m³). Pelo menos 2 frequências, cada uma com pelo menos 2 valores de B. Com curvas, Pv100, α e β não são usados.",
  "Curva Pv×T": "Opcional: um ponto por linha, T (°C); Pv(T)/Pv(Tref). Sem ela, não há correção de temperatura.",
  "Bsat T": "Indução de saturação a 100 °C.",
  "µr": "Permeabilidade relativa inicial.",
  "AWG": "Bitola AWG (no litz, do fio elementar).",
  "Ø cobre mm": "Diâmetro do cobre (no litz, do fio elementar). Sem valor, é calculado pelo AWG.",
  "Ø externo mm": "Diâmetro externo com isolação (no litz, do cordão).",
  "Fios (litz)": "Número de fios elementares do cordão litz.",
  "fios": "Número de fios elementares (só litz).",
  "db|Tipo": "Esmaltado, TIW ou litz.",
  "acrescentar": "Acrescenta o item à tabela; fica salvo neste navegador.",


  // subtítulos (coluna de entradas)
  "proj|Núcleos": "Conjuntos núcleo + carretel testados. Clique numa família (EFD, PQ…) para marcar ou desmarcar todos dela.",
  "proj|Materiais": "Materiais de ferrite testados em cada núcleo.",
  "Esmaltados e TIW": "Fios redondos da tabela fios.js dentro da faixa de AWG, combinados lado a lado até o paralelo máximo. Só entram nos enrolamentos com o tipo marcado.",
  "Litz comerciais (tabela fios.js)": "Cordões litz que o otimizador pode usar (até 2 em paralelo), só nos enrolamentos com \"litz\" marcado.",
  "Arranjos": "Ordens de intercalação testadas, do carretel para fora. P/2 = metade das espiras de P naquela porção. Desmarque as que não quiser testar.",

  // títulos dos cards de resultado e detalhe
  "Perdas × dispersão": "Cada ponto é um projeto viável: perda total × dispersão (sem secundário, × volume do núcleo). A cor é a família do núcleo; clique num ponto para abrir o projeto.",
  "Perdas × volume": "Com um enrolamento, não há dispersão entre enrolamentos. O gráfico mostra perda total × volume do núcleo. A cor é a família do núcleo; clique num ponto para abrir o projeto.",
  "Editar este projeto": "Ajuste núcleo, material, arranjo, espiras e fios do projeto selecionado; tudo é recalculado na hora com as entradas atuais.",
  "Corte da janela": "À direita, meia seção da janela em escala, com as camadas de cada porção e as fitas; à esquerda, o núcleo inteiro com o entreferro.",
  "Esquema elétrico": "Enrolamentos com o ponto de início (mesmo sentido de bobinagem), as espiras e os pinos informados.",
  "Perfil de MMF na comutação": "Força magnetomotriz ao longo da altura da janela no instante da comutação, por ampère-espira do 1º enrolamento. A área sob F² dá a dispersão; onde |F| é maior, as perdas por proximidade são maiores.",
  "Ocupação na placa": "Contorno do componente montado: vista de cima (área ocupada na placa) e vista lateral (altura acima da placa), com cotas.",
  "Folha de bobinagem": "Instruções de bobinagem em texto, passo a passo, para copiar e entregar a quem vai montar.",

  // aba tabelas: títulos e formulários
  "Núcleos (núcleo + carretel)": "Conjuntos núcleo + carretel disponíveis (arquivo js/dados/nucleos.js). As linhas destacadas foram acrescentadas aqui.",
  "db|Materiais": "Materiais de ferrite disponíveis (arquivo js/dados/materiais.js), com os parâmetros de Steinmetz.",
  "db|Fios": "Fios esmaltados, TIW e litz disponíveis (arquivo js/dados/fios.js).",
  "Acrescentar núcleo": "Inclui um conjunto núcleo + carretel; fica salvo neste navegador. Use \"baixar arquivo\" para levar a outro computador.",
  "Acrescentar material": "Inclui um material de ferrite; fica salvo neste navegador.",
  "Acrescentar fio": "Inclui um fio; fica salvo neste navegador. Litz novo já entra marcado em \"Litz comerciais\".",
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
  if (c) return `${c.n}: Ae ${fx(c.Ae, 1)} mm², le ${fx(c.le, 1)} mm, Ve ${fx(c.Ve, 0)} mm³, AN ${fx(c.AN, 1)} mm², b×h ${fx(c.b, 2)}×${fx(c.h, 2)} mm, lN ${fx(c.MLT, 1)} mm`;
  const m = (typeof MATS !== "undefined" ? MATS : []).find((x) => x.n === n);
  if (m) {
    const r = MODELOS.perdasNucleo.resumo(m);
    return `${m.n} (${m.src || "?"}): Bsat ${fx(m.Bsat, 2)} T, µr ${fx(m.mu, 0)}; ` + (r.curvas
      ? `curvas de datasheet ${fx(r.fmin, 0)}–${fx(r.fmax, 0)} kHz, ${fx(r.Bmin, 0)}–${fx(r.Bmax, 0)} mT a ${fx(r.tref, 0)} °C${r.corrT ? " + Pv×T" : ""}; a 100 kHz/200 mT: Pv ${fx(r.Pv100, 0)} kW/m³, α ${fx(r.alfa, 2)}, β ${fx(r.beta, 2)}`
      : `Steinmetz de 1 ponto: Pv100 ${fx(m.P100, 0)} kW/m³, α ${fx(m.a, 2)}, β ${fx(m.bt, 2)}`);
  }
  if (n.includes("·")) return "Arranjo do carretel para fora. P/2 = metade das espiras de P nessa porção. Desmarque para não testar.";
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
      d = `Marca ou desmarca todos os núcleos ${el.textContent.trim()}.`;
    if (!d) {
      const k = _rotulo(el), pane = (el.closest(".pane") || {}).id || "";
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
