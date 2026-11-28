// ===================================================================
//  Constantes físicas e propriedades do cobre
//  Unidades internas SI (m, A, H, T, Hz, W)
// ===================================================================
const MU0 = 4e-7 * Math.PI;

class Cobre {
  // valores do cobre recozido (IEC 60028)
  constructor() {
    this.rho20 = 1.72e-8; // Ω·m a 20 °C
    this.alfa = 0.00393;  // coeficiente de temperatura (1/°C)
  }
  // resistividade na temperatura T (°C)
  resistividade(T) { return this.rho20 * (1 + this.alfa * (T - 20)); }
  // fator para levar uma resistência calculada em T de volta a 20 °C
  fator20(T) { return 1 / (1 + this.alfa * (T - 20)); }
  // profundidade pelicular δ (m) na frequência f
  profundidadePelicular(rho, f) { return Math.sqrt(rho / (Math.PI * f * MU0)); }
}
