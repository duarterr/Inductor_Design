// ===================================================================
//  Volume do componente: critério "volume" da classificação
//  Caixa do componente montado (placa X × placa Y × altura Z, de footprint.js; sem as medidas na
//  tabela, estimadas pelo Ve), a mesma do gráfico. O Ve sozinho ordena mal núcleos de formatos
//  diferentes (ATQ e EFD ocupam bem menos que um E de Ve menor).
// ===================================================================
class EstimadorVolume {
  // volume (mm³) usado para comparar tamanhos; R = resultado da avaliação, com R.fp já calculado
  volume(core, R) { return R && R.fp ? R.fp.volume : MODELOS.footprint.dimensoes(core).volume; }
}
