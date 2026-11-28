// ===================================================================
//  Elevação de temperatura: ΔT ≈ Rth·Ptot, Rth ≈ 53·Ve^−0,54 (Ve em cm³)
//  Convecção natural; serve só para comparar projetos.
// ===================================================================
class EstimadorTermico {
  // resistência térmica (°C/W)
  rth(core) { return 53 * Math.pow(core.Ve / 1000, -0.54); }
  // elevação (°C) para perdas totais P (W)
  elevacao(core, P) { return this.rth(core) * P; }
}
