# Projeto de transformadores e indutores

Ferramenta web local (HTML + JavaScript, sem servidor e sem instalação) para projetar indutores e transformadores de alta frequência com núcleo de ferrite — em especial os transformadores de flyback dos drivers de LED do GEDRE. Para cada núcleo e material selecionados, ela encontra o número de espiras, o arranjo de intercalação e os fios de cada enrolamento, descarta o que viola os limites e classifica os projetos viáveis por perdas, dispersão, facilidade de fabricação e tamanho. O projeto escolhido sai em um relatório de produção em PDF.

GEDRE – Inteligência em Iluminação · UFSM / Centro de Tecnologia.

## Como usar

1. Abra `Projeto_Magneticos.html` em um navegador (Chrome, Edge ou Firefox). Funciona direto do disco (`file://`); não precisa de servidor.
2. Na aba **Projeto**, preencha as entradas (coluna da esquerda) e clique em **Calcular**.
3. Escolha um projeto na tabela de resultados (ou no gráfico de Pareto) para ver o detalhe: corte do carretel, perfil de MMF, tabela de enrolamentos e núcleo.
4. **Exportar PDF** gera o relatório de produção do projeto selecionado.

As entradas ficam salvas no navegador. Para guardar ou trocar de projeto, use **Salvar** / **Abrir** (arquivo `.json`, que inclui as entradas e o banco de núcleos e materiais). **Novo** volta às entradas iniciais. **Avaliar manual** monta um projeto com o primeiro núcleo/arranjo selecionado para ajustar à mão.

A única dependência externa é a fonte IBM Plex (Google Fonts); sem internet, o navegador usa a fonte padrão e tudo continua funcionando.

## Entradas

- **Operação (pior caso):** frequência de comutação, indutância do enrolamento 1, temperatura do cobre e número de harmônicos considerados.
- **Enrolamentos:** para cada enrolamento, apenas Ipk e Irms (a forma de onda é deduzida da razão entre os dois) e, opcionalmente, os pinos de início e fim. Com dois ou mais enrolamentos, os N informados servem só como relação de espiras alvo; a ferramenta encontra as espiras. Para indutor de um enrolamento não é preciso informar N. Nos transformadores não há distinção entre secundário e auxiliar.
- **Metas e limites:** B pico máximo, densidade de corrente máxima, ΔT máximo, dispersão alvo (pode ser exigida ou só penalizada) e entreferro máximo.
- **Construção:** margem lateral, fitas (entre enrolamentos, por camada, externa), fator de empacotamento, abaulamento, isolação de folha, número de camadas e modelo de Fr.
- **Otimização:** varredura de espiras (de N mínimo por Bmax até encher a janela), tolerâncias das relações de espiras, faixa de AWG, fios em paralelo, candidatos por enrolamento, espessuras de folha e pesos da nota (perdas, dispersão, fabricação, tamanho).

## O que é calculado

- **Correntes:** forma de onda triangular deduzida de Ipk e Irms (pulso DCM/BCM ou ondulação CCM) e espectro por série de Fourier.
- **Cobre:** Dowell camada a camada em cada harmônico (por porção ou 1D com equilíbrio de ampère-espiras), com tratamento de litz e folha e resistividade corrigida pela temperatura.
- **Dispersão:** modelo 1D pela energia do campo entre camadas.
- **Núcleo:** Bpk, perdas pela iGSE (Steinmetz ancorado em 100 kHz / 200 mT), entreferro com espraiamento e elevação de temperatura aproximada.
- **Classificação:** nota ponderada adimensional, menor é melhor.

Os modelos, premissas e limites conhecidos estão descritos em detalhe na aba **Modelos e premissas** da própria ferramenta.

## Tabelas (editáveis)

As tabelas ficam em arquivos separados, em texto, uma linha por item (separador `;`, aceita colar do Excel, decimal com ponto ou vírgula, `#` comenta a linha). Também podem ser editadas e exportadas pela aba **Tabelas**.

| Arquivo | Conteúdo |
|---|---|
| `nucleos.js` | Conjuntos núcleo + carretel: Ae, Amin, le, Ve, AN, lN (MLT), largura b e altura h úteis do carretel, formato da perna. Dados de datasheet TDK; b e h lidos dos desenhos dos carretéis. |
| `materiais.js` | Ferrites (N87, N97, N95, PC40, PC95, 3C95, 3C90, 3F3): Pv a 100 kHz / 200 mT, α, β, Bsat e µr. Valores típicos, melhores perto de 100 kHz. |
| `fios.js` | Fios comerciais: esmaltado (paralelado à mão), TIW e litz. A coluna `usar` define o que o otimizador pode escolher; por padrão, litz só de AWG38. |

`datasheets_TDK/` guarda os datasheets usados para preencher a tabela de núcleos.

## Relatório de produção (PDF)

Gerado no próprio navegador, sem bibliotecas. Traz os dados do projeto e do projetista (aba **Identidade e relatório**), núcleo, material e entreferro, sequência de bobinagem com fios, espiras, camadas, fitas e pinos, comprimento de fio de cada enrolamento, lista de materiais e valores esperados para conferência. É um registro do projeto, não um documento de aprovação.

## Estrutura

```
Projeto_Magneticos.html   página principal
css/estilo.css            estilo (tons de azul GEDRE)
nucleos.js                tabela de núcleos + carretéis
materiais.js              tabela de materiais de ferrite
fios.js                   tabela de fios
js/motor.js               cálculo: correntes, perdas, dispersão, núcleo, otimização
js/interface.js           entradas, resultados, desenhos e editor das tabelas
js/relatorio.js           montagem do relatório de produção
js/pdf.js                 gerador de PDF próprio
js/identidade.js          identidade visual e dados do projetista
js/logo_gedre.js          logotipo GEDRE (embutido)
js/dicas.js               dicas (tooltips) das entradas
js/inicio.js              inicialização da página
datasheets_TDK/           datasheets dos núcleos TDK
```

## Limitações

- Um ponto de operação por vez: use o pior caso de perdas e coloque como Ipk do enrolamento 1 o pico que deve respeitar o Bmax.
- Não modela perdas por espraiamento do entreferro nas camadas próximas (só alerta acima de 1,5 mm).
- Não verifica normas de isolação e distâncias de escoamento; isso fica a cargo das entradas de margem, fita e TIW.
- A elevação de temperatura é uma estimativa por convecção natural, útil só para comparar projetos.
- Confira b e h do carretel que você vai usar e corrija `nucleos.js` se necessário.
