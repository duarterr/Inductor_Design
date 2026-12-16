# Projeto de transformadores e indutores

Ferramenta web local (HTML + JavaScript, sem servidor e sem instalação) para projetar indutores e transformadores de alta frequência com núcleo de ferrite. Para cada núcleo e material selecionados, ela encontra o número de espiras, o arranjo de intercalação e os fios de cada enrolamento, descarta o que viola os limites e classifica os projetos viáveis por perdas, dispersão, facilidade de fabricação e tamanho. O projeto escolhido sai em um relatório de produção em PDF.

**Escopo:** núcleos de ferrite com carretel e enrolamentos em camadas concêntricas (fio esmaltado, TIW, litz ou folha), um entreferro no centro da perna central e um ponto de operação. Toroides, núcleos de pó, planares, carretéis de várias câmaras e enrolamento aleatório ficam de fora. O que é bom, incerto e ruim nos resultados de indutores, indutores acoplados/flyback e transformadores: Ajuda do app, seção *Quanto confiar nos resultados*.

GEDRE – Inteligência em Iluminação · UFSM / Centro de Tecnologia.

## Como usar

1. Abra `index.html` em um navegador (Chrome, Edge ou Firefox). Funciona direto do disco (`file://`); não precisa de servidor.
2. Na aba **Projeto**, preencha as entradas (coluna da esquerda) e clique em **Calcular**.
3. Escolha um projeto na tabela de resultados (ou no gráfico de Pareto) para ver o detalhe: corte do carretel, perfil de MMF, tabela de enrolamentos e núcleo.
4. A aba **Relatório** mostra o relatório de produção (PDF) do projeto selecionado; o botão **Exportar PDF**, nela, baixa o arquivo.
5. A aba **Ajuda** explica como fazer um projeto do zero (indutor, indutor acoplado/flyback, transformador), os conceitos usados e a API.

As entradas ficam salvas no navegador. Para guardar ou trocar de projeto, use **Salvar** / **Abrir** (arquivo `.json`, que inclui as entradas, o banco de núcleos e materiais e, se houver um projeto selecionado, o `magnetico` dele). Ao abrir um `.json` com `magnetico`, esse projeto é calculado sem busca e aparece como único resultado, selecionado, pronto para o relatório. **Novo** volta às entradas iniciais; **Exemplos** carrega um indutor (1 enrolamento), um flyback ou um transformador prontos para calcular. O projeto selecionado pode ser ajustado à mão em **Editar este projeto**, logo abaixo da tabela de resultados.

A única dependência externa é a fonte IBM Plex (Google Fonts); sem internet, o navegador usa a fonte padrão e tudo continua funcionando.

## Entradas

- **Operação (pior caso):** frequência de comutação, indutância do enrolamento 1, temperatura ambiente (a única temperatura de entrada) e número de harmônicos considerados.
- **Enrolamentos:** para cada enrolamento, Ipk e Irms; o cálculo assume uma aproximação triangular e deduz pulso/CCM pela razão entre eles. O botão “onda” mostra a curva assumida ao longo de um período completo de fsw, com eixo em µs. Ipk e Irms não identificam sozinhos a forma real nem o modo do conversor. Também podem ser informados os pinos de início e fim. Com dois ou mais enrolamentos, os N informados servem só como relação de espiras alvo; a ferramenta encontra as espiras. Para indutor de um enrolamento não é preciso informar N. Nos transformadores não há distinção entre secundário e auxiliar.
- **Metas e limites:** B pico máximo, densidade de corrente máxima, ΔT máximo, dispersão alvo (pode ser exigida ou só penalizada) e entreferro máximo.
- **Construção:** margem lateral, fitas (entre enrolamentos, por camada, externa), fator de empacotamento, abaulamento, isolação de folha, número de camadas e modelo de Fr.
- **Otimização:** tolerâncias e faixas da busca. As espiras são sempre varridas, uma a uma, de N mínimo (Bmax) até o limite do entreferro máximo ou da janela cheia; tolerâncias das relações de espiras (principais e auxiliares), faixa de AWG e lista de AWGs disponíveis (ex.: `22-29, 34, 37`; vazia = toda a faixa), fios em paralelo, candidatos por enrolamento, espessuras de folha e pesos da nota (perdas, dispersão, fabricação, volume, área na placa).

## O que é calculado

- **Correntes:** forma de onda triangular deduzida de Ipk e Irms (pulso DCM/BCM ou ondulação CCM) e espectro por série de Fourier.
- **Cobre:** Dowell camada a camada em cada harmônico (por porção ou 1D com equilíbrio de ampère-espiras), com tratamento de litz e folha e resistividade corrigida pela temperatura.
- **Dispersão:** modelo 1D pela energia do campo entre camadas.
- **Modelo de campo 2D (projeto selecionado):** modelo em camadas da tese de Ewald (ETH Zürich, 2026, cap. 3 e 4): a janela é uma pilha de camadas, com o campo de cada uma pela parte média mais uma série de cossenos e o entreferro como folha de corrente; composição quase-3D (Schlesinger et al., 2023). Dá o entreferro para a L alvo, a matriz de indutâncias, os circuitos Γ (cantiléver: dispersão em curto, M²/Lj e relação a = M/Lj, sem dispersão negativa), a dispersão e as capacitâncias (cap. 5: energia elétrica entre camadas vizinhas e com o núcleo flutuante; própria de cada enrolamento, entre enrolamentos e equivalente; validadas nos protótipos ETD 59 da tese, −7% e +1%); perdas no cobre por Bessel com o campo médio quadrático de cada camada (no litz, mais o campo interno do feixe), incluindo o espraiamento do entreferro. Cerca de 1 ms por projeto. Validado contra uma solução de referência que resolve cada espira (matriz L dentro de 1,4%, perdas em litz −6% e −11%) e contra a fórmula 1D da dispersão. Campo *Modelo* em Otimização (`opt.modelo`): *Somente 1D* (`"1d"`); *1D + refino 2D* (`"1d2d"`, padrão), em que depois da busca 1D os melhores são reavaliados (quantos: `opt.n2d`, padrão 50); *Somente 2D* (`"2d"`), em que a própria busca avalia cada combinação de fios × material com o 2D e a rede térmica (o 1D só escolhe os fios candidatos de cada enrolamento e corta ΔT acima do dobro do limite; dezenas de minutos com todos os núcleos). Nos reavaliados, perdas no cobre e no núcleo, ΔT, dispersão e entreferro passam a ser os do 2D, os limites são conferidos de novo e esses projetos ficam no topo, reordenados pela nota 2D; a tabela marca o entreferro 2D com ²ᴰ e a folha de bobinagem o usa. Também no card do detalhe e em `avaliar(…, { modelo2d: true })`.
- **Rede térmica (projetos com o modelo 2D):** rede de resistências térmicas da tese de Ewald (ETH Zürich, 2026, cap. 7): nós no corpo do núcleo, na perna central e em cada camada, com as perdas 2D por camada; condução entre camadas e pelo carretel, convecção natural e radiação nas superfícies; ambiente pela entrada *T ambiente* (`op.Tamb`, padrão 25 °C). Reproduz as temperaturas de uma solução de referência em seis casos com diferença de 0 a 0,3 K (`ferramentas/validar_termico.html`).
- **Equilíbrio eletrotérmico:** só a temperatura ambiente é dada. Na busca, cada combinação resolve T = Tamb + Rth·(Pcu(T) + Pnúcleo(T)) por ponto fixo; cada viável é recalculado por inteiro na sua temperatura até ela mudar menos de 0,5 °C; no 2D, cada camada usa a resistividade da sua temperatura na rede térmica e o núcleo a perda na temperatura dele. A busca fica cerca de 20% mais lenta. A documentação (aba Ajuda) traz o fluxograma da otimização e do cálculo.
- **Núcleo:** Bpk; perdas pela iGSE. Materiais com curvas Pv×B de datasheet (no banco `materiais.js`) usam a perda interpolada das curvas (α e β locais) com correção de temperatura pela curva Pv×T; os demais usam o Steinmetz de um ponto. Entreferro com espraiamento e elevação de temperatura aproximada. T do núcleo e T do cobre saem do equilíbrio eletrotérmico com a temperatura ambiente.
- **Classificação:** nota ponderada adimensional de 0 a 1, maior é melhor, com pesos de 0 a 1 normalizados para somar 1: perdas, dispersão, fabricação, volume do componente montado e área ocupada na placa.

Os modelos, premissas e limites conhecidos estão descritos em detalhe na aba **Ajuda** da própria ferramenta (seção Modelos e premissas).

## Tabelas (editáveis)

As tabelas ficam em arquivos separados na pasta `js/dados/`. Núcleos e fios são texto, uma linha por item (separador `;`, aceita colar do Excel, decimal com ponto ou vírgula, `#` comenta a linha); os materiais são um banco com um registro por material. Também podem ser editadas e exportadas pela aba **Tabelas**.

| Arquivo | Conteúdo |
|---|---|
| `nucleos.js` | Conjuntos núcleo + carretel: Ae, le, Ve, lN (MLT), largura b e altura h úteis do carretel, formato da perna, contorno na placa (placa X × Y) , altura Z acima da placa, medidas externas do tubo do carretel (tubo A × B) e a geometria do núcleo para o modelo em camadas e a rede térmica: janela e perna central (C, D, E, F, F2, G), largura e altura externas (A, B), áreas lateral e de topo (Sv, St) e fração do enrolamento coberta pelas pernas externas (cov). Dados de datasheet TDK e Ouge; b, h e o contorno lidos dos desenhos dos núcleos e carretéis. A figura das medidas aparece na aba Tabelas e no card "Núcleo e carretel". |
| `materiais.js` | Banco de ferrites, um registro por material com tudo o que o cálculo usa: fabricante, Bsat, µr, origem dos dados e as curvas do datasheet (pontos f, B, Pv das curvas Pv×B, temperatura delas e curva Pv×T). Material sem curvas leva o Steinmetz de um ponto (Pv100, α, β). |

| `fios.js` | Fios comerciais: esmaltado (paralelado à mão), TIW e litz. Quais o otimizador usa se escolhe no app, no card "Núcleos, materiais e fios" (faixa de AWG, paralelo e litz). |

`datasheets/` guarda os datasheets usados para preencher as tabelas. `img/nucleos/` tem os desenhos do núcleo e do carretel recortados desses PDFs, mostrados no detalhe do projeto; para gerar de novo (depois de acrescentar um núcleo e o PDF dele), rode `python ferramentas/imagens_datasheets.py` na raiz (precisa de PyMuPDF e Pillow).

## Idiomas

Português e inglês, escolhidos no seletor do cabeçalho (fica salvo no navegador; trocar recarrega a página, mantendo as entradas). A interface, as dicas, a folha de bobinagem e o relatório PDF saem na língua escolhida, com o separador decimal dela.

- O texto em português fica no código, dentro de `_t("...")`, e é a chave da tradução (variáveis como `{0}`). Cada língua é um dicionário em `js/i18n/<código>.js`; o que faltar sai em português.
- Textos fixos do `index.html` usam `data-i18n` (texto) e `data-i18n-title` (tooltip); as abas Ajuda e Sobre têm um bloco `data-lang` por língua.
- `python ferramentas/i18n_conferir.py` lista as traduções que faltam ou sobram em cada língua.
- Nova língua: copie `js/i18n/en.js`, traduza os valores, acrescente-a em `I18N.linguas` (`js/i18n/i18n.js`) e o `<script>` dela no `index.html`.

## Relatório de produção (PDF)

Gerado no próprio navegador, sem bibliotecas. Traz os dados do projeto e do projetista (identificação do projeto, na coluna de entradas), núcleo, material e entreferro, sequência de bobinagem com fios, espiras, camadas, fitas e pinos, comprimento de fio de cada enrolamento, lista de materiais e valores esperados para conferência. É um registro do projeto, não um documento de aprovação.

## API

Outro programa pode usar o mesmo motor sem a tela: enviar as entradas e receber os resultados em JSON. Um otimizador de conversor, por exemplo, muda f, L e as correntes a cada passo e pede o melhor magnético (ou avalia um magnético já escolhido) para somar as perdas dele às do conversor.

**Entradas:** o mesmo formato do `.json` do botão **Salvar** (ver `template_projeto.json`); o que faltar vem dos valores padrão da página. `opt.awgs` é a lista de AWGs de esmaltado disponíveis, inteiros (ex.: `[22, 23, 24, 25, 26, 27, 28, 29, 34, 37]`; também aceita o texto `"22-29, 34, 37"`): vazia ou ausente = toda a faixa `awgMin`–`awgMax`; com lista, a busca usa só os AWGs dela que estão na tabela de fios e dentro de `awgMin`–`awgMax`. Litz, TIW (além da faixa de diâmetro) e folha não mudam. Em `avaliar`/`carregar`, um esmaltado fora da lista só gera um alerta. `opt.ligExt` (padrão `true`) inclui na busca, além dos de fio contínuo, os arranjos ligados nos pinos do carretel; `false` testa só os de fio contínuo. São eles: partes cortadas (`P/2* S P/2*`) e ramos em paralelo no mesmo par de pinos (`P‖2 S P‖2`, também escrito `P//2`); o mesmo vale para `magnetico.arranjo`. Para uma busca rápida dentro de um laço, restrinja `coreSel`, `matSel`, os arranjos (`arrOff`) e os candidatos por enrolamento (`opt.K`).

**Duas operações:**

- `otimizar(entradas, { max })`: varredura completa, como o botão Calcular. Devolve `{ ok, viaveis, proximos, combinacoes, descartes, modelo2d, tempo_s, projetos }`, com os `max` melhores projetos (padrão 20; 0 = todos). Sem projeto viável, devolve os mais próximos (que só violam ΔT ou a dispersão exigida) com `proximos: true`. `opt.modelo` escolhe o modelo da busca: `"1d2d"` (padrão) reavalia os `opt.n2d` melhores (padrão 50) com o modelo 2D e a rede térmica e os reordena (`modelo2d: { reavaliados, sairam }`); `"2d"` avalia toda combinação com o 2D (bem mais lento); `"1d"` só os modelos 1D.
- `avaliar(entradas, magnetico)`: um projeto dado, sem busca (milissegundos; fora de `opt.modelo: "1d"`, com os valores do modelo 2D). `magnetico = { nucleo, material, N: [N1, N2, …], arranjo: "P/2 S P/2", fios: [...] }`, com cada fio `{ tipo: "round", awg, npar }`, `{ tipo: "tiw" | "litz", nome, npar }` ou `{ tipo: "foil", t_mm }`. Devolve `{ ok, projeto }`; `projeto.viavel` e `projeto.motivos` dizem se atende os limites. Com `avaliar(entradas, magnetico, { modelo2d: true })`, o projeto traz também `modelo2d` (modelo de campo 2D: entreferro para a L alvo, matriz de indutâncias, circuitos Γ (`circuitos_gama`), dispersão, perdas no cobre por enrolamento, capacitâncias (`capacitancia`, pF) e `geometria_estimada`; cerca de 1 ms).
- `catalogo()`: núcleos, materiais, fios (esmaltados, TIW, litz, folhas) e formas de onda disponíveis, com os dados de cada um (Ae, le, Ve, b, h, placa, tubo, geometria do núcleo `geometria: { familia, C … cov }`, Bsat, µr, se o material tem curvas de datasheet…) e as seleções padrão. Os nomes são os que `coreSel`, `matSel`, `opt.litzSel`, `opt.foils` e `magnetico.fios` aceitam: filtre o catálogo e passe a seleção nas entradas antes de otimizar. Com `entradas.extras`, inclui os itens acrescentados (um núcleo de `extras` pode trazer a geometria em `geo`, no formato de `extras._doc_cores` do `template_projeto.json`).
- `carregar` (só por mensagem, e só de quem abriu a página: `window.opener` ou o iframe pai): `postMessage({ magapi: "carregar", id, entradas, magnetico })` mostra o projeto na tela, como o **Abrir**: aplica as entradas, calcula o magnético sem busca e o deixa selecionado, com o detalhe e o relatório de produção prontos. Resposta `{ magapi_resposta: id, ok, erro?, projeto? }`. Abra a página com `#carregar` (`window.open(url + "#carregar")`), espere `{ magapi_pronto }` e envie a mensagem.

Cada projeto devolvido traz o `magnetico` (que pode voltar em `avaliar`), `viavel`, `motivos`, `alertas`, `nota`, `Bpk_T`, `dB_T`, `entreferro_mm`, `AL_nH`, `modelo` (`"2D"` ou `"1D"`), `valores_1d`, `Pcu_W`, `Pnucleo_W`, `Ptot_W`, `dT_C`, `T_operacao_C`, `Llk_uH`, `Llk_pct`, `ocupacao`, `volume_cm3`, `area_placa_cm2`, `placa_mm`, `fabricacao` e, por enrolamento, fio, Irms, J, perdas, Rdc, Fr, camadas e comprimento de fio. Erros voltam como `{ ok: false, erro }`.

**Onde chamar:** na própria página publicada, https://duarterr.github.io/Inductor_Design/, no navegador de quem chama. Não há nada para instalar nem servidor para rodar.

- **Console da página:** `await MagAPI.otimizar(entradas, opcoes)` e `MagAPI.avaliar(entradas, magnetico)`.
- **De outra página (JavaScript):** abra a ferramenta num iframe oculto e converse por mensagens. Ao carregar, ela avisa quem a abriu com `{ magapi_pronto: 1 }`; cada pedido `postMessage({ magapi: "otimizar" | "avaliar" | "catalogo", id, entradas, opcoes, magnetico })` volta como `{ magapi_resposta: id, ... }`. O exemplo completo está na aba **Ajuda**.
- **De Python** (ou outra linguagem que controle um navegador), com Playwright (`pip install playwright` e `playwright install chromium`):

```python
import json
from playwright.sync_api import sync_playwright

entradas = json.load(open("meu_projeto.json", encoding="utf-8"))   # do botão Salvar
with sync_playwright() as p:
    navegador = p.chromium.launch()            # sem janela
    pagina = navegador.new_page()
    pagina.goto("https://duarterr.github.io/Inductor_Design/")
    pagina.wait_for_function("window.MagAPI")
    cat = pagina.evaluate("MagAPI.catalogo()")  # escolhe núcleos e materiais
    entradas["coreSel"] = [c["nome"] for c in cat["nucleos"] if c["familia"] in ("RM", "PQ")]
    entradas["matSel"] = [m["nome"] for m in cat["materiais"] if m["curvas_datasheet"]]
    for f in (50, 65, 80):                     # kHz, a cada passo do conversor
        entradas["op"]["f"] = f
        r = pagina.evaluate("([e, o]) => MagAPI.otimizar(e, o)", [entradas, {"max": 1}])
        print(f, r["projetos"][0]["Ptot_W"] if r["ok"] and r["projetos"] else r)
    navegador.close()
```

## Versão

O fim da aba **Sobre** mostra a versão e a data do código, de `js/versao.js`. O gancho `ferramentas/hooks/pre-commit` reescreve esse arquivo a cada commit (versão `MAIOR.MENOR.N`, com N = total de commits). Ative-o uma vez em cada clone:

```
git config core.hooksPath ferramentas/hooks
```

Para mudar `MAIOR.MENOR`, troque `base` em `js/versao.js`.

## Estrutura

```
index.html                página principal
css/estilo.css            estilo (tons de azul GEDRE)
js/dados/                 fontes de dados
  nucleos.js                tabela de núcleos + carretéis
  materiais.js              banco de materiais de ferrite (dados e curvas de perda)
  fios.js                   tabela de fios
  
  tabelas.js                leitura das tabelas e dos itens acrescentados na aba Tabelas
js/calculo/               cálculo: uma classe por modelo (ver abaixo)
js/api/                   sem tela, usados pela interface e pela API
  projeto.js                entradas (.json) → contexto do motor; valores padrão
  api.js                    MagAPI: otimizar e avaliar a partir das entradas (ver seção API)
js/i18n/                  idiomas: i18n.js (função _t, seletor) e um dicionário por língua (en.js)
js/ui/                    interface
  interface.js              entradas, resultados, desenhos e editor das tabelas
  identidade.js             identidade visual GEDRE (fixa), identificação do projeto e aba Relatório
  dicas.js                  dicas (tooltips) das entradas
  logo_gedre.js             logotipo GEDRE (embutido)
  inicio.js                 inicialização da página
js/relatorio/             relatório de produção
  relatorio.js              montagem do relatório
  pdf.js                    gerador de PDF próprio
img/nucleos/              desenhos do núcleo e do carretel (recortados dos datasheets)
ferramentas/              imagens_datasheets.py: gera img/nucleos a partir de datasheets/; i18n_conferir.py: confere as traduções; validar_modelo2d.html: compara o modelo em camadas com valores de referência (abra no navegador); validar_termico.html: compara a rede térmica com uma solução de referência em seis casos; validar_capacitancia.html: compara as capacitâncias com os protótipos da tese de Ewald; hooks/pre-commit: atualiza js/versao.js (versão e data na aba Sobre) a cada commit
```

### Módulos de cálculo (`js/calculo/`)

Cada parte do cálculo é uma classe num arquivo próprio (a leitura das tabelas fica em `js/dados/tabelas.js`, classe estática `Tabelas`). Os módulos nunca se chamam diretamente: passam sempre pelo registro `MODELOS` (em `modelos.js`, carregado por último). Para melhorar um modelo, edite a classe dele; para testar um modelo alternativo, escreva outra classe com os mesmos métodos e troque a linha correspondente em `modelos.js` (ou, no console do navegador, `MODELOS.perdasNucleo = new OutraClasse()`).

| Arquivo | Classe (`MODELOS.…`) | Responsabilidade |
|---|---|---|
| `cobre.js` | `Cobre` (`cobre`) | constante µ0, resistividade com a temperatura, profundidade pelicular |
| `fio.js` | `ConstrutorFio` (`fio`) | geometria de esmaltado, TIW, litz e folha; fios candidatos de cada enrolamento |
| `formaOnda.js` | `EstimadorFormaOnda` (`formaOnda`) | forma de onda a partir de Ipk/Irms, espectro de Fourier, correntes para outro N, referência de fluxo |
| `perdasCobre.js` | `PerdasCobreDowell` (`perdasCobre`) | Dowell camada a camada por harmônico |
| `dispersao.js` | `EstimadorDispersao` (`dispersao`) | indutância de dispersão 1D |
| `comprimentoFio.js` | `EstimadorComprimentoFio` (`comprimento`) | espira pela geometria do tubo do carretel (redondo, retangular ou oblongo) em cada raio; comprimento de fio por camada/passo/enrolamento, fita |
| `bobinagem.js` | `Bobinagem` (`bobinagem`) | espiras em camadas, cálculo de cada porção, empilhamento na janela |
| `perdasNucleo.js` | `PerdasNucleoIGSE` (`perdasNucleo`) | perdas no núcleo pela iGSE |
| `entreferro.js` | `EstimadorEntreferro` (`entreferro`) | entreferro com espraiamento |
| `nucleo.js` | `AvaliadorNucleo` (`nucleo`) | Bpk, ΔB, N mínimo; junta perdas e entreferro |
| `termico.js` | `EstimadorTermico` (`termico`) | Rth e ΔT; contexto numa temperatura e equilíbrio eletrotérmico pela Rth |
| `volume.js` | `EstimadorVolume` (`volume`) | volume do componente montado (critério de volume da nota) |
| `footprint.js` | `EstimadorFootprint` (`footprint`) | ocupação na placa X × Y × Z (tabela ou estimativa pelo Ve) |
| `fabricacao.js` | `IndiceFabricacao` (`fabricacao`) | índice de fabricabilidade |
| `arranjos.js` | `Arranjos` (`arranjos`) | arranjos de intercalação e divisão das espiras |
| `avaliador.js` | `AvaliadorProjeto` (`avaliador`) | projeto completo, restrições e alertas |
| `otimizador.js` | `Otimizador` (`otimizador`) | varredura núcleo × espiras × arranjo × fio e poda de Pareto |
| `classificacao.js` | `Classificador` (`classificador`) | nota ponderada e ordenação |
| `camadas.js` | `ModeloCamadas` (`camadas`) | modelo em camadas de Ewald (2026): campo na janela por camadas, entreferro como folha de corrente, energia, matriz de indutâncias, entreferro para a L alvo e perdas no cobre por camada |
| `redeTermica.js` | `RedeTermica` (`redeTermica`) | rede térmica de Ewald (2026): convecção natural, radiação, condução entre camadas e pelo carretel; temperaturas por nó |
| `modelo2d.js` | `Modelo2D` (`modelo2d`) | aplica o modelo em camadas e a rede térmica a um projeto, em equilíbrio eletrotérmico, e reclassifica os melhores da busca (geometria da janela das colunas C a cov de `js/dados/nucleos.js`, blocos por camada, fasores das correntes) |

## Limitações

Avaliação completa, por tipo de magnético, na Ajuda do app (seção *Quanto confiar nos resultados*). Em resumo:


- Um ponto de operação por vez: use o pior caso de perdas e coloque como Ipk do enrolamento 1 o pico que deve respeitar o Bmax.
- A busca não modela perdas por espraiamento do entreferro nas camadas próximas (só alerta acima de 1,5 mm); o modelo de campo 2D as inclui nos melhores reclassificados e no projeto selecionado; em *1D + refino 2D*, o refino segue em lotes de `opt.n2d` até nenhum projeto só com o 1D ter nota maior que o melhor do 2D (teto de 200 lotes), e em todos os modos os candidatos saem da busca 1D. Em núcleo sem as colunas de geometria (acrescentado sem elas), a janela do modelo 2D é estimada pelo carretel.
- Não verifica normas de isolação e distâncias de escoamento; isso fica a cargo das entradas de margem, fita e TIW.
- A elevação de temperatura da busca é uma estimativa empírica pelo Ve, útil só para comparar projetos; nos reclassificados com o modelo 2D vem da rede térmica.
- Modelo 2D e rede térmica, a investigar (lista completa na Ajuda, *Limitações a investigar*):
    - rede térmica: a condutividade da camada pela fração de cobre é escolha desta ferramenta (a tese usa resistências entre camadas pela analogia com a capacitância, seç. 7.4.2);
  - folha: perdas pelo Dowell 1D e condutividade térmica sem validação;
  - geometria aproximada de RM (medida no desenho) e ATQ (contorno retangular); núcleo acrescentado sem as medidas: janela pelo carretel e superfícies pelo Ve;
  - modelo em camadas: a corrente é espalhada na camada (cada espira não é resolvida), e perto do entreferro as perdas podem sair baixas; folha ainda pelo Dowell 1D;
  - no 1D, cobre e núcleo ficam na mesma temperatura (a da Rth pelo Ve); só o 2D separa camadas e núcleo;
  - sem ponto quente dentro da camada; núcleo isolado no ar parado (sem placa, gabinete nem ventilação);
  - polarização CC nas perdas do núcleo sem modelo; um só entreferro, no centro da perna central.
- Confira b e h do carretel que você vai usar e corrija `js/dados/nucleos.js` se necessário.

## Autoria e referências

Ferramenta desenvolvida pelo Prof. Renan Duarte para o GEDRE – Inteligência em Iluminação (UFSM). Os modelos e as referências usadas (dissertação de mestrado de João Renato Camara Amado, UFSM, 2025, para a dispersão; Carsten; Keogh e Cohen; Dowell; iGSE e Steinmetz; McLyman; Hurley e Wölfle; ASTM B258; IEC 60028; datasheets TDK) estão listados na aba **Sobre**.

**Créditos:** o modelo de campo 2D, a rede térmica e o modelo de capacitância seguem a tese de EWALD, Thomas Gabriel. **A unified analytical multi-physics modelling framework for gapped inductors**. 2026. Tese (Doutorado em Ciências) – ETH Zürich, Zurique, 2026. DOI: 10.3929/ethz-c-000797423; a soma dos trechos dentro e fora da janela segue Schlesinger, Ewald e Biela (2023).

**Aviso:** ferramenta experimental, ainda em testes e validação. Confira todo projeto antes de usá-lo. Perdas, elevação de temperatura e dispersão vêm de modelos simplificados e servem de referência para comparar núcleos, materiais, fios e arranjos entre si; os valores absolutos muito provavelmente não vão coincidir com o comportamento em bancada.

**Uso de inteligência artificial:** em atenção às orientações da CAPES e do CNPq, declara-se que boa parte do código e da documentação foi produzida com o auxílio do assistente de IA Claude (Anthropic), por meio do Claude Code. A definição dos modelos e dos dados, a orientação do trabalho e a responsabilidade pelo conteúdo são do autor.
