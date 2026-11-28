// ===================================================================
//  Volume do componente: critério "tamanho" da classificação
//  Hoje: volume efetivo do núcleo (Ve, mm³, da tabela).
// ===================================================================
class EstimadorVolume {
  // volume (mm³) usado para comparar tamanhos; R = resultado da avaliação (pode ser útil para
  //  modelos que considerem a bobina)
  volume(core, R) { return core.Ve; }
}
