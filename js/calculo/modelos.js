// ===================================================================
//  Registro dos modelos de cálculo
//  Cada parte do cálculo é uma classe em seu próprio arquivo (js/calculo/).
//  Os módulos se chamam sempre por MODELOS.<nome>, então, para testar um modelo
//  novo, basta escrever outra classe com os mesmos métodos e trocar aqui
//  (ou em tempo de execução: MODELOS.perdasNucleo = new MinhaPerdaNucleo()).
// ===================================================================
const MODELOS = {
  cobre: new Cobre(),                         // cobre.js         resistividade, profundidade pelicular
  fio: new ConstrutorFio(),                   // fio.js           geometria dos fios, candidatos
  formaOnda: new EstimadorFormaOnda(),        // formaOnda.js     forma de onda, espectro, correntes por N
  perdasCobre: new PerdasCobreDowell(),       // perdasCobre.js   Dowell camada a camada
  dispersao: new EstimadorDispersao(),        // dispersao.js     indutância de dispersão 1D
  comprimento: new EstimadorComprimentoFio(), // comprimentoFio.js espira média, comprimento de fio e fita
  bobinagem: new Bobinagem(),                 // bobinagem.js     camadas, porções, empilhamento
  perdasNucleo: new PerdasNucleoIGSE(),       // perdasNucleo.js  iGSE
  entreferro: new EstimadorEntreferro(),      // entreferro.js    entreferro com espraiamento
  nucleo: new AvaliadorNucleo(),              // nucleo.js        Bpk, ΔB, perdas e entreferro juntos
  termico: new EstimadorTermico(),            // termico.js       Rth e ΔT
  volume: new EstimadorVolume(),              // volume.js        critério de tamanho
  footprint: new EstimadorFootprint(),        // footprint.js     área ocupada na placa
  fabricacao: new IndiceFabricacao(),         // fabricacao.js    índice de fabricabilidade
  arranjos: new Arranjos(),                   // arranjos.js      intercalação
  avaliador: new AvaliadorProjeto(),          // avaliador.js     projeto completo + restrições
  otimizador: new Otimizador(),               // otimizador.js    varredura e poda
  classificador: new Classificador(),         // classificacao.js nota ponderada
  camadas: new ModeloCamadas(),              // camadas.js       modelo em camadas de Ewald: campo, L, perdas 2D
  capacitancia: new ModeloCapacitancia(),    // capacitancia.js  energia elétrica entre camadas (Ewald, cap. 5): C própria e entre enrolamentos
  modelo2d: new Modelo2D(),                   // modelo2d.js      modelo 2D aplicado aos melhores e ao selecionado
  redeTermica: new RedeTermica(),             // redeTermica.js   rede térmica (convecção, radiação, condução)
};
