// ============================================================================
//  Dicas (tooltips) da página inteira.
//  Cada controle sem "title" recebe a dica pelo texto do seu rótulo, do cabeçalho
//  da coluna ou do placeholder. Chave "aba|texto" vale só naquela aba.
// ============================================================================
const DICAS = {
  // cabeçalho e abas
  "Novo": "Volta às entradas iniciais. Núcleos, materiais e fios acrescentados continuam salvos.",
  "Calcular": "Varre núcleos, materiais, espiras, arranjos e fios e lista os projetos viáveis, do melhor (menor nota) para o pior.",
  "Projeto": "Entradas, resultados e detalhe do projeto escolhido.",
  "Tabelas": "Núcleos, materiais e fios usados no cálculo. Aqui também se acrescentam itens novos.",
  "Modelos e premissas": "Como perdas, dispersão, entreferro e nota são calculados.",
  "Identidade e relatório": "Logo, cores, instituição e projetista padrão usados no PDF.",

  // seções
  "Identificação do projeto (vai para o relatório)": "Dados de registro. Só aparecem no PDF; não afetam o cálculo.",
  "Operação (pior caso)": "Ponto de operação usado no cálculo: frequência, indutância, temperatura e nº de harmônicos.",
  "Enrolamentos": "Um bloco por enrolamento. O 1º é a referência de L, fluxo e MMF.",
  "Metas e limites": "Restrições que descartam projetos (B, J, ΔT, entreferro) e o alvo de dispersão.",
  "Construção": "Fitas, margens e fatores de empacotamento do carretel.",
  "Otimização": "Faixas varridas no cálculo: espiras, fios, arranjos, núcleos, materiais e pesos da nota.",

  // identificação
  "Nome do projeto": "Título do relatório e nome sugerido ao salvar o .json e o PDF.",
  "Projetista": "Quem projetou. O padrão vem da aba Identidade e relatório.",
  "E-mail / contato": "Contato do projetista, impresso no carimbo do relatório.",
  "Cliente / aplicação": "Para quem ou para qual circuito é o componente.",
  "Código do item": "Código interno do componente (entra no nome do PDF).",
  "Revisão": "Letra ou número da revisão (entra no nome do PDF).",
  "Observações": "Texto livre impresso no relatório, abaixo do carimbo.",

  // operação
  "fs": "Frequência de comutação. Define as harmônicas de corrente e a perda no núcleo.",
  "T cobre": "Temperatura do cobre para a resistividade e a profundidade pelicular.",
  "Harmônicos": "Nº de harmônicas da corrente usadas no cálculo de Dowell (mais = mais preciso e mais lento).",

  // enrolamentos
  "N": "Número de espiras. Com \"achar as espiras\" ligado, vale só como relação entre os enrolamentos.",
  "Ipk": "Corrente de pico do enrolamento (A).",
  "Irms": "Corrente eficaz do enrolamento (A). A forma de onda (pulso ou contínua) é deduzida de Ipk e Irms.",
  "esmaltado": "Permite fio esmaltado redondo (tabela fios.js), sozinho ou em paralelo.",
  "TIW": "Permite fio de isolação tripla (TIW), para isolação reforçada sem fita de margem.",
  "litz": "Permite fio litz comercial (cordões marcados em Otimização).",
  "folha": "Permite folha de cobre, com as espessuras listadas em Otimização.",
  "+ enrolamento": "Acrescenta um enrolamento. Corrente baixa (menos de 10% dos ampère-espiras do 1º) é tratada como enrolamento de sinal.",

  // metas
  "B pico máx.": "Densidade de fluxo de pico máxima no núcleo (T). Define o N mínimo.",
  "J máx.": "Densidade de corrente eficaz máxima no cobre (A/mm²). Define a seção mínima de cada fio.",
  "ΔT máx.": "Elevação de temperatura máxima estimada (°C), pela resistência térmica do núcleo.",
  "Dispersão alvo": "Dispersão desejada, em % de L. Penaliza a nota; descarta só se \"exigir\" estiver marcado.",
  "Entreferro máx.": "Entreferro máximo aceito na perna central (mm). Entreferros grandes aumentam o espraiamento e a perda no cobre próximo.",
  "exigir dispersão ≤ alvo (senão só penaliza)": "Marcado: projetos acima do alvo de dispersão são descartados. Desmarcado: só pioram a nota.",

  // construção
  "Fita entre enr.": "Nº de camadas de fita entre enrolamentos diferentes.",
  "Espessura fita": "Espessura de uma camada de fita (mm).",
  "Fita externa": "Nº de camadas de fita por fora do último enrolamento.",
  "Isol. folha": "Espessura do isolante entre voltas de folha (mm).",
  "Camadas": "Como as espiras se distribuem: igualmente entre as camadas, ou camadas cheias e a última parcial.",
  "Modelo de Fr": "Modelo do fator de resistência CA. \"Dowell por porção\" é a referência; o 1D com equilíbrio é otimista no flyback.",

  // otimização
  "achar as espiras: de N mín. (Bmax) até encher a janela, mantendo as relações entre enrolamentos": "Ligado: o cálculo varre N1 em cada núcleo. Desligado: usa exatamente os N digitados.",
  "AWG mín.": "Fio mais grosso permitido (AWG menor = mais grosso).",
  "AWG máx.": "Fio mais fino permitido (AWG maior = mais fino).",
  "Paralelo máx.": "Quantos fios esmaltados ou TIW iguais podem ir lado a lado no mesmo enrolamento.",
  "Folhas (mm)": "Espessuras de folha de cobre testadas, separadas por vírgula.",
  "todos": "Marca todos os núcleos.",
  "nenhum": "Desmarca todos os núcleos.",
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
  "Pnúc W": "Perda no núcleo pela iGSE com os parâmetros de Steinmetz do material.",
  "Ptot W": "Perda total = cobre + núcleo.",
  "ΔT °C": "Elevação de temperatura estimada = Ptot × Rth do núcleo.",
  "Llk µH": "Indutância de dispersão vista do 1º enrolamento.",

  // KPIs do detalhe
  "kpi|Perdas": "Perda total, separada em cobre e núcleo.",
  "kpi|ΔT est.": "Elevação de temperatura estimada e a resistência térmica usada.",
  "kpi|Bpk": "Densidade de fluxo de pico e excursão ΔB no ciclo.",
  "kpi|Entreferro": "Entreferro estimado na perna central e o AL resultante. Ajuste final medindo L.",
  "kpi|Dispersão": "Indutância de dispersão vista do 1º enrolamento e em % de L.",
  "kpi|Ocupação": "Altura radial ocupada pelos enrolamentos e fitas, contra a altura útil do carretel.",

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
  "Pv100 kW/m³": "Perda volumétrica a 100 kHz, 200 mT de pico e ~100 °C (datasheet).",
  "α": "Expoente de frequência de Steinmetz.",
  "β": "Expoente de indução de Steinmetz.",
  "Bsat T": "Indução de saturação a 100 °C.",
  "µr": "Permeabilidade relativa inicial.",
  "AWG": "Bitola AWG (no litz, do fio elementar).",
  "Ø cobre mm": "Diâmetro do cobre (no litz, do fio elementar). Sem valor, é calculado pelo AWG.",
  "Ø externo mm": "Diâmetro externo com isolação (no litz, do cordão).",
  "Fios (litz)": "Número de fios elementares do cordão litz.",
  "fios": "Número de fios elementares (só litz).",
  "Usar": "Se o otimizador pode usar este fio.",
  "usar": "Se o otimizador pode usar este fio.",
  "db|Tipo": "Esmaltado, TIW ou litz.",
  "acrescentar": "Acrescenta o item à tabela; fica salvo neste navegador.",

  // aba identidade
  "ident|Nome": "Nome impresso no rodapé do relatório.",
  "Unidade / endereço": "Segunda linha do rodapé do relatório.",
  "Contato": "Terceira linha do rodapé do relatório.",
  "Principal (faixas, títulos)": "Cor da faixa do cabeçalho e dos títulos.",
  "Destaque (filetes, botão)": "Cor dos filetes e do botão Calcular.",
  "remover": "Remove o logo.",
  "logo GEDRE padrão": "Volta ao logo do GEDRE.",
  "restaurar cores padrão": "Volta às cores padrão.",
  "ident|E-mail": "E-mail padrão do projetista.",
  "aplicar ao projeto atual": "Copia o projetista padrão para a identificação do projeto aberto.",
  "placa branca atrás do logo (para logos escuros)": "Desenha um fundo branco atrás do logo no cabeçalho e no PDF.",
};

function _rotulo(el) {
  const t = (s) => (s || "").replace(/\s+/g, " ").replace(/[:\s]+$/, "").trim();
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
function _dicaChip(el) {
  const n = el.textContent.trim();
  const c = (typeof CORES !== "undefined" ? CORES : []).find((x) => x.n === n);
  if (c) return `${c.n}: Ae ${fx(c.Ae, 1)} mm², le ${fx(c.le, 1)} mm, Ve ${fx(c.Ve, 0)} mm³, AN ${fx(c.AN, 1)} mm², b×h ${fx(c.b, 2)}×${fx(c.h, 2)} mm, lN ${fx(c.MLT, 1)} mm`;
  const m = (typeof MATS !== "undefined" ? MATS : []).find((x) => x.n === n);
  if (m) return `${m.n}: Pv100 ${fx(m.P100, 0)} kW/m³, α ${fx(m.a, 2)}, β ${fx(m.bt, 2)}, Bsat ${fx(m.Bsat, 2)} T, µr ${fx(m.mu, 0)}`;
  if (n.includes("·")) return "Arranjo do carretel para fora. P/2 = metade das espiras de P nessa porção. Desmarque para não testar.";
  return "";
}
function aplicaDicas(root) {
  const sel = "input,select,textarea,button,summary,th,.tg,.chip,.kpi,label.chk";
  (root || document).querySelectorAll(sel).forEach((el) => {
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
    if (d) el.title = d;
  });
}
let _dicaT = null;
new MutationObserver(() => { clearTimeout(_dicaT); _dicaT = setTimeout(() => aplicaDicas(), 60); })
  .observe(document.documentElement, { childList: true, subtree: true });
