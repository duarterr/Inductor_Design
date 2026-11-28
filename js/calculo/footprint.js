// ===================================================================
//  Ocupação na placa (footprint): contorno do componente montado (núcleo + carretel)
//  X × Y visto de cima e altura Z acima da placa, sem os pinos.
//  Da tabela de núcleos (colunas placa X, placa Y, altura Z, em mm). Sem esses valores,
//  estima pelo volume efetivo: área ≈ kA·Ve^(2/3) e Z ≈ kZ·Ve^(1/3), com kA e kZ
//  ajustados nos núcleos da tabela que têm os valores.
// ===================================================================
class EstimadorFootprint {
  // coeficientes usados quando nenhum núcleo da tabela tem as medidas de placa
  constructor() { this.kPadrao = { A: 2.6, Z: 1.2 }; this._cache = null; }
  // coeficientes médios entre os núcleos com dados na tabela (recalculados se a tabela muda)
  _k(cores) {
    if (this._cache && this._cache.n === cores.length) return this._cache;
    const media = (L, d) => (L.length ? L.reduce((a, b) => a + b, 0) / L.length : d);
    const kA = media(cores.filter((c) => c.Lx > 0 && c.Ly > 0 && c.Ve > 0).map((c) => (c.Lx * c.Ly) / Math.pow(c.Ve, 2 / 3)), this.kPadrao.A);
    const kZ = media(cores.filter((c) => c.Lz > 0 && c.Ve > 0).map((c) => c.Lz / Math.pow(c.Ve, 1 / 3)), this.kPadrao.Z);
    this._cache = { n: cores.length, A: kA, Z: kZ };
    return this._cache;
  }
  // { x, y, z (mm), area (mm²), volume (mm³), estimado, zEstimado }
  dimensoes(core, cores) {
    const k = this._k(cores || [core]);
    let x = core.Lx, y = core.Ly, estimado = false, zEstimado = false;
    if (!(x > 0 && y > 0)) { x = y = Math.sqrt(k.A * Math.pow(core.Ve, 2 / 3)); estimado = true; }
    let z = core.Lz;
    if (!(z > 0)) { z = k.Z * Math.pow(core.Ve, 1 / 3); zEstimado = true; }
    return { x, y, z, area: x * y, volume: x * y * z, estimado, zEstimado };
  }
  // só a área (mm²), usada na classificação
  area(core, cores) { return this.dimensoes(core, cores).area; }
}
