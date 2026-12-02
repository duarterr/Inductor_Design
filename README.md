# Projeto de transformadores e indutores

Ferramenta web local (HTML + JavaScript, sem servidor e sem instalação) para projetar indutores e transformadores de alta frequência com núcleo de ferrite. Para cada núcleo e material selecionados, ela encontra o número de espiras, o arranjo de intercalação e os fios de cada enrolamento, descarta o que viola os limites e classifica os projetos viáveis por perdas, dispersão, facilidade de fabricação e tamanho. O projeto escolhido sai em um relatório de produção em PDF.

GEDRE – Inteligência em Iluminação · UFSM / Centro de Tecnologia.

## Como usar

1. Abra `index.html` em um navegador (Chrome, Edge ou Firefox). Funciona direto do disco (`file://`); não precisa de servidor.
2. Na aba **Projeto**, preencha as entradas (coluna da esquerda) e clique em **Calcular**.
3. Escolha um projeto na tabela de resultados (ou no gráfico de Pareto) para ver o detalhe: corte do carretel, perfil de MMF, tabela de enrolamentos e núcleo.
4. A aba **Relatório** mostra o relatório de produção (PDF) do projeto selecionado; o botão **Exportar PDF**, nela, baixa o arquivo.

As entradas ficam salvas no navegador. Para guardar ou trocar de projeto, use **Salvar** / **Abrir** (arquivo `.json`, que inclui as entradas e o banco de núcleos e materiais). **Novo** volta às entradas iniciais. O projeto selecionado pode ser ajustado à mão em **Editar este projeto**, logo abaixo da tabela de resultados.

A única dependência externa é a fonte IBM Plex (Google Fonts); sem internet, o navegador usa a fonte padrão e tudo continua funcionando.

## Entradas

- **Operação (pior caso):** frequência de comutação, indutância do enrolamento 1, temperaturas do cobre e do núcleo e número de harmônicos considerados.
- **Enrolamentos:** para cada enrolamento, Ipk e Irms; o cálculo assume uma aproximação triangular e deduz pulso/CCM pela razão entre eles. O botão “onda” mostra a curva assumida ao longo de um período completo de fsw, com eixo em µs. Ipk e Irms não identificam sozinhos a forma real nem o modo do conversor. Também podem ser informados os pinos de início e fim. Com dois ou mais enrolamentos, os N informados servem só como relação de espiras alvo; a ferramenta encontra as espiras. Para indutor de um enrolamento não é preciso informar N. Nos transformadores não há distinção entre secundário e auxiliar.
- **Metas e limites:** B pico máximo, densidade de corrente máxima, ΔT máximo, dispersão alvo (pode ser exigida ou só penalizada) e entreferro máximo.
- **Construção:** margem lateral, fitas (entre enrolamentos, por camada, externa), fator de empacotamento, abaulamento, isolação de folha, número de camadas e modelo de Fr.
- **Otimização:** tolerâncias e faixas da busca. As espiras são sempre varridas, uma a uma, de N mínimo (Bmax) até o limite do entreferro máximo ou da janela cheia; tolerâncias das relações de espiras (principais e auxiliares), faixa de AWG, fios em paralelo, candidatos por enrolamento, espessuras de folha e pesos da nota (perdas, dispersão, fabricação, volume, área na placa).

## O que é calculado

- **Correntes:** forma de onda triangular deduzida de Ipk e Irms (pulso DCM/BCM ou ondulação CCM) e espectro por série de Fourier.
- **Cobre:** Dowell camada a camada em cada harmônico (por porção ou 1D com equilíbrio de ampère-espiras), com tratamento de litz e folha e resistividade corrigida pela temperatura.
- **Dispersão:** modelo 1D pela energia do campo entre camadas.
- **Núcleo:** Bpk; perdas pela iGSE. Materiais com curvas Pv×B de datasheet (no banco `materiais.js`) usam a perda interpolada das curvas (α e β locais) com correção de temperatura pela curva Pv×T; os demais usam o Steinmetz de um ponto. Entreferro com espraiamento e elevação de temperatura aproximada. T do núcleo e T do cobre são entradas separadas.
- **Classificação:** nota ponderada adimensional de 0 a 1, maior é melhor, com pesos de 0 a 1 normalizados para somar 1: perdas, dispersão, fabricação, volume do componente montado e área ocupada na placa.

Os modelos, premissas e limites conhecidos estão descritos em detalhe na aba **Modelos e premissas** da própria ferramenta.

## Tabelas (editáveis)

As tabelas ficam em arquivos separados na pasta `js/dados/`. Núcleos e fios são texto, uma linha por item (separador `;`, aceita colar do Excel, decimal com ponto ou vírgula, `#` comenta a linha); os materiais são um banco com um registro por material. Também podem ser editadas e exportadas pela aba **Tabelas**.

| Arquivo | Conteúdo |
|---|---|
| `nucleos.js` | Conjuntos núcleo + carretel: Ae, le, Ve, lN (MLT), largura b e altura h úteis do carretel, formato da perna, contorno na placa (placa X × Y) , altura Z acima da placa e medidas externas do tubo do carretel (tubo A × B). Dados de datasheet TDK e Ouge; b, h e o contorno lidos dos desenhos dos núcleos e carretéis. |
| `materiais.js` | Banco de ferrites, um registro por material com tudo o que o cálculo usa: fabricante, Bsat, µr, origem dos dados e as curvas do datasheet (pontos f, B, Pv das curvas Pv×B, temperatura delas e curva Pv×T). Material sem curvas leva o Steinmetz de um ponto (Pv100, α, β). |
| `fios.js` | Fios comerciais: esmaltado (paralelado à mão), TIW e litz. Quais o otimizador usa se escolhe no app, no card "Núcleos, materiais e fios" (faixa de AWG, paralelo e litz). |

`datasheets/` guarda os datasheets usados para preencher as tabelas. `img/nucleos/` tem os desenhos do núcleo e do carretel recortados desses PDFs, mostrados no detalhe do projeto; para gerar de novo (depois de acrescentar um núcleo e o PDF dele), rode `python ferramentas/imagens_datasheets.py` na raiz (precisa de PyMuPDF e Pillow).

## Idiomas

Português e inglês, escolhidos no seletor do cabeçalho (fica salvo no navegador; trocar recarrega a página, mantendo as entradas). A interface, as dicas, a folha de bobinagem e o relatório PDF saem na língua escolhida, com o separador decimal dela.

- O texto em português fica no código, dentro de `_t("...")`, e é a chave da tradução (variáveis como `{0}`). Cada língua é um dicionário em `js/i18n/<código>.js`; o que faltar sai em português.
- Textos fixos do `index.html` usam `data-i18n` (texto) e `data-i18n-title` (tooltip); a aba Modelos e premissas tem um bloco `data-lang` por língua.
- `python ferramentas/i18n_conferir.py` lista as traduções que faltam ou sobram em cada língua.
- Nova língua: copie `js/i18n/en.js`, traduza os valores, acrescente-a em `I18N.linguas` (`js/i18n/i18n.js`) e o `<script>` dela no `index.html`.

## Relatório de produção (PDF)

Gerado no próprio navegador, sem bibliotecas. Traz os dados do projeto e do projetista (identificação do projeto, na coluna de entradas), núcleo, material e entreferro, sequência de bobinagem com fios, espiras, camadas, fitas e pinos, comprimento de fio de cada enrolamento, lista de materiais e valores esperados para conferência. É um registro do projeto, não um documento de aprovação.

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
ferramentas/              imagens_datasheets.py: gera img/nucleos a partir de datasheets/; i18n_conferir.py: confere as traduções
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
| `termico.js` | `EstimadorTermico` (`termico`) | Rth e ΔT |
| `volume.js` | `EstimadorVolume` (`volume`) | volume do componente montado (critério de volume da nota) |
| `footprint.js` | `EstimadorFootprint` (`footprint`) | ocupação na placa X × Y × Z (tabela ou estimativa pelo Ve) |
| `fabricacao.js` | `IndiceFabricacao` (`fabricacao`) | índice de fabricabilidade |
| `arranjos.js` | `Arranjos` (`arranjos`) | arranjos de intercalação e divisão das espiras |
| `avaliador.js` | `AvaliadorProjeto` (`avaliador`) | projeto completo, restrições e alertas |
| `otimizador.js` | `Otimizador` (`otimizador`) | varredura núcleo × espiras × arranjo × fio e poda de Pareto |
| `classificacao.js` | `Classificador` (`classificador`) | nota ponderada e ordenação |

## Limitações

- Um ponto de operação por vez: use o pior caso de perdas e coloque como Ipk do enrolamento 1 o pico que deve respeitar o Bmax.
- Não modela perdas por espraiamento do entreferro nas camadas próximas (só alerta acima de 1,5 mm).
- Não verifica normas de isolação e distâncias de escoamento; isso fica a cargo das entradas de margem, fita e TIW.
- A elevação de temperatura é uma estimativa por convecção natural, útil só para comparar projetos.
- Confira b e h do carretel que você vai usar e corrija `js/dados/nucleos.js` se necessário.

## Autoria e referências

Ferramenta desenvolvida pelo Prof. Renan Duarte para o GEDRE – Inteligência em Iluminação (UFSM). Os modelos e as referências usadas (dissertação de mestrado de João Renato Camara Amado, UFSM, 2025, para a dispersão; Carsten; Keogh e Cohen; Dowell; iGSE e Steinmetz; McLyman; Hurley e Wölfle; ASTM B258; IEC 60028; datasheets TDK) estão listados na aba **Modelos e premissas**.
