# Mudanças desta rodada (versão 1.0.27, ainda sem commit)

## 1. Rede térmica (modelo novo de temperatura)

**O que mudou.** Nos projetos avaliados com o modelo 2D, o ΔT não vem mais da fórmula empírica pelo Ve
(`Rth ≈ 53·Ve^−0,54`). Ele sai de uma rede de resistências térmicas, a da tese de Ewald (ETH Zürich, 2026,
cap. 7), a mesma que o framework de Joshua Rauber Neusser usa:

- um nó para o corpo do núcleo, um para a perna central e um por camada do enrolamento;
- cada camada recebe a perda que o modelo 2D calculou para ela; a perda no núcleo é dividida entre
  perna e corpo pelo volume;
- condução entre camadas e pelo tubo do carretel até a perna central;
- convecção natural (Churchill e Chu e placas horizontais) e radiação nas superfícies do núcleo e do
  enrolamento; a parte do enrolamento coberta pelo núcleo troca calor com ele pela fresta de ar;
- entrada nova **T ambiente** (padrão 25 °C); o ΔT é a elevação do nó mais quente sobre ela.

Arquivo novo: `js/calculo/redeTermica.js`. O modelo 2D (`js/calculo/modelo2d.js`) monta a rede e usa
o resultado.

**Validação.** Com as mesmas perdas e geometria, a rede reproduz as temperaturas do `solve_thermal` do
framework nó a nó em seis casos:

| Caso | Esta ferramenta | Framework | Maior diferença |
|---|---|---|---|
| E20/10/6 (exemplo 1) | 61,13 °C | 61,13 °C | 0,00 K |
| PQ32/20, 3 enrolamentos (exemplo 2) | 70,62 °C | 70,34 °C | 0,29 K |
| ETD39 | 60,12 °C | 60,12 °C | 0,00 K |
| E32/16/9 | 83,38 °C | 83,38 °C | 0,00 K |
| PQ26/20 | 55,09 °C | 54,90 °C | 0,20 K |
| E20 com perdas altas | 142,29 °C | 142,29 °C | 0,00 K |

O exemplo 1 montado dentro da ferramenta (com as camadas e o carretel dela) dá 60,5 °C contra 61,1 °C.
A comparação pode ser refeita abrindo `ferramentas/validar_termico.html` no navegador.

**Database de núcleos.** A tabela de geometria (`js/dados/geometria.js`) ganhou cinco colunas, tiradas
do framework:

- **A** e **B**: largura e meia altura externas do núcleo;
- **Sv** e **St**: áreas lateral e de topo;
- **cov**: fração da superfície do enrolamento coberta pelo núcleo.

Todos os núcleos que já estavam na tabela (E13–E65, EFD15–30, ETD29–59, PQ20/20–PQ65/60) têm esses
valores. Para incluir um núcleo novo: C, D, E, F, F2, G e mais esses cinco. Os núcleos fora da tabela
(RM, ATQ, E30, E36, E42, E55/28/25, E70, acrescentados) usam superfícies estimadas pelo Ve, e o card
avisa. O framework não tem RM, então para eles ainda falta definir a forma e o cov.

**Figura.** A aba Ajuda (Modelos e premissas → Rede térmica) tem um desenho da rede, em português e
inglês.

## 2. Card "Modelo de campo 2D" refeito

- Ocupa a largura inteira do detalhe, em duas colunas; cada número tem uma linha de ajuda embaixo
  dizendo o que é.
- **Esquerda:**
  - **Entreferro:** o do 2D (o que vai na folha de bobinagem), o do 1D, e a indutância que sairia
    cortando o núcleo com o entreferro do 1D.
  - **Perdas no cobre:** tabela por enrolamento com 2D, 1D, diferença e total.
  - **Temperaturas:** máxima, ΔT comparado com o 1D, e tabela com todos os nós (perda, T, ΔT); o mais
    quente fica destacado.
- **Direita:**
  - **Matriz de indutâncias:** L na diagonal; M e o coeficiente de acoplamento k fora dela; número de
    espiras no cabeçalho.
  - **Circuito T** de cada secundário, desenhado (Lσ do primário, Lm, Lσ' do secundário e transformador
    ideal N1:N2), com Lm, as duas dispersões e a dispersão com aquele secundário em curto.
  - Uma nota explica a **dispersão negativa** (o −1,75 µH do PQ26 de exemplo): a divisão entre Lm e as
    dispersões depende da relação de espiras usada para referir os valores, então um valor negativo não
    é erro. O que se mede é a dispersão em curto, que é sempre positiva.

## 3. Modelo da busca: três opções (Otimização)

O checkbox "Reclassificar os melhores com o modelo 2D" virou o campo **Modelo**:

| Opção | O que faz | Tempo |
|---|---|---|
| **Somente 1D** | perdas, ΔT, dispersão e entreferro pelos modelos 1D | rápido |
| **1D + refino 2D** (padrão) | busca 1D; os **Projetos no 2D** melhores (padrão 50) são reavaliados com o 2D e a rede térmica e reordenados | uns 5 s a mais |
| **Somente 2D** | todos os projetos guardados da busca são reavaliados com o 2D | minutos (0,05–0,2 s por projeto) |

- O campo "Projetos no 2D" só fica ativo em "1D + refino 2D".
- Em todos os modos, os candidatos saem da busca 1D. Um projeto que o 1D descartou (por exemplo, por
  ΔT ou perdas acima do limite) nunca chega ao 2D. Avaliar *todas* as combinações com o 2D levaria
  horas (cerca de 56 mil viáveis no exemplo padrão).
- Na API e no arquivo do projeto: `opt.modelo` = `"1d"`, `"1d2d"` ou `"2d"`. Arquivos antigos com
  `opt.m2d: false` abrem como `"1d"`.

**Projetos guardados (sua pergunta sobre o limite de 6000).** A busca sempre guardou só os 6000 de maior
nota mais a fronteira de Pareto. No exemplo padrão, isso fazia sumir 2 dos 28 núcleos (E30/15/7 e
EFD30/15/9) e 4 dos 30 pares núcleo × material, que nunca chegariam ao 2D. Agora a lista guardada também
inclui os **20 melhores de cada núcleo × material**: no exemplo padrão ficam 6392 projetos e os 28
núcleos aparecem. A API no modo `"2d"` usa a mesma regra.

**Correção:** a mensagem de status descontava duas vezes os projetos que saíam no refino 2D quando havia
6000 viáveis ou menos (dizia 18 viáveis quando eram 24).

## 4. Por que não há opção 2D no "Modelo de Fr" (Construção)

O modelo 2D leva cerca de 0,1 s por projeto, lento demais para a varredura, que testa dezenas de
milhares de combinações. Por isso a busca usa o Modelo de Fr 1D, e o 2D entra depois, no campo Modelo
da Otimização.

## 5. Documentação, créditos e limitações

- **Ajuda (pt e en):** seção "Rede térmica" com a validação, parágrafo de **Créditos** a Joshua Rauber
  Neusser (licença BSD 3-Clause) e a lista **"Limitações a investigar"**; o item de ΔT diz de onde vem
  o valor em cada modo; o texto do modelo 2D e da API explica as três opções.
- **Referências (ABNT), aba Sobre:**
  - [19] NEUSSER, Joshua Rauber. **Framework de modelagem de magnéticos** (power_magnetics). Versão
    0.6.0. [S. l.]: Joshua Rauber Neusser, 2026. Software. Licença BSD 3-Clause.
  - [20] EWALD, Thomas Gabriel. **A unified analytical multi-physics modelling framework for gapped
    inductors**. 2026. Tese (Doutorado em Ciências) – ETH Zürich, Zurique, 2026. DOI:
    10.3929/ethz-c-000797423.
- **README, changelog 1.0.27, `template_projeto.json`:** atualizados.
- **TODO:** a lista de limitações foi acrescentada no fim do arquivo.

### Limitações a investigar

- **Fio maciço (esmaltado) e TIW:** o framework só aceita litz, então não há caso de validação. Nas
  perdas 2D, o desconto do campo próprio do condutor é extensão nossa. Na rede térmica, a condutividade
  da camada usa a fração de cobre; a tese (seç. 7.4.2) usa outro método, não implementado.
- **Folha:** perdas pelo Dowell 1D; condutividade térmica sem validação.
- **Núcleos sem medidas IEC** (RM, ATQ, E30, E36, E42, E55/28/25, E70): janela estimada pelo carretel,
  superfícies pelo Ve.
- **Sem acoplamento eletrotérmico:** as perdas usam T cobre e T núcleo das entradas; a temperatura
  calculada não volta para elas.
- **Sem ponto quente dentro da camada** (seç. 7.6 da tese).
- **Montagem:** núcleo isolado no ar parado, sem placa, gabinete nem ventilação; fitas e margem como
  material do carretel.
- **Polarização CC nas perdas do núcleo:** sem modelo (dados MagNet só a fluxo baixo).
- **Entreferro:** um só, no centro da perna central.

## 6. Arquivos

- **Novos:**
  - `js/calculo/redeTermica.js`
  - `ferramentas/validar_termico.html`
  - `changes.md` (este arquivo)
- **Alterados nesta rodada:**
  - `js/calculo/modelo2d.js`, `campo2d.js`, `modelos.js`, `avaliador.js`, `classificacao.js`
  - `js/dados/geometria.js`
  - `js/api/projeto.js`, `api.js`
  - `js/ui/interface.js`, `css/estilo.css`, `js/i18n/en.js`
  - `index.html`, `README.md`, `js/changelog.js`, `template_projeto.json`, `TODO`

## 7. Testes feitos

- Rede térmica contra o framework: seis casos, maior diferença 0,29 K.
- Página completa nos três modos, sem erros de JavaScript:
  - Somente 1D: nenhum projeto com 2D.
  - 1D + refino 2D: 50 projetos com 2D.
  - Somente 2D (busca restrita a dois núcleos): todos os 30 reavaliados, 6 saíram.
- API nos três modos e com um arquivo antigo (`m2d: false` → 1D).
- Traduções: 800 de 800, nenhuma faltando.
- `template_projeto.json`: JSON válido.
