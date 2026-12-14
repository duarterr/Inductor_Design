// ===================================================================
//  Perdas no núcleo
//  1) Com curvas Pv×B do datasheet (mat.curvas, de materiais.js): interpola a perda
//     senoidal no ponto de operação em log-log — o que dá α e β locais, variando com
//     f e B — e a iGSE adapta para a onda triangular/trapezoidal; a curva Pv×T corrige
//     a temperatura. É o modelo mais preciso e trata todos os materiais igual.
//  2) Sem mapa (ou com pontos de menos): iGSE de Steinmetz de 1 ponto, ancorado em
//     100 kHz / 200 mT (Pv100, α, β da tabela de materiais).
//  iGSE: Pv = ki·ΔB^β·f^α·(D1^(1−α)+D2^(1−α)), com D1/D2 as frações de subida/descida
//  do fluxo e ki = k/((2π)^(α−1)·∫|cosθ|^α dθ·2^(β−α)).
// ===================================================================
class PerdasNucleoIGSE {
  constructor() {
    this._cos = new Map();   // cache da integral de |cos|^α, que só depende de α
  }
  // ∫₀^2π |cos θ|^α dθ (memorizado por α)
  intCos(a) {
    let v = this._cos.get(a);
    if (v === undefined) {
      const M = 400; let s = 0;
      for (let i = 0; i < M; i++) s += Math.pow(Math.abs(Math.cos((2 * Math.PI * (i + 0.5)) / M)), a);
      v = (s * 2 * Math.PI) / M;
      this._cos.set(a, v);
    }
    return v;
  }

  // ---------- mapa de perdas (curvas de datasheet) ----------
  // prepara as curvas de um material (mat.curvas, de materiais.js) em unidades SI (Hz, T, W/m³),
  //  agrupadas por frequência; memorizado fora do objeto, para não ir junto ao salvar
  _prep(map) {
    if (!this._si) this._si = new WeakMap();
    let si = this._si.get(map);
    if (si) return si;
    si = this._grade(map.pv);
    const temp = (map.temp || []).map(([T, rel]) => ({ T, rel })).filter((t) => Number.isFinite(t.T) && t.rel > 0).sort((a, b) => a.T - b.T);
    si = { freqs: si, tref: map.tref || 100, temp };
    // medidas por temperatura (pvT): uma grade por temperatura, interpoladas entre si
    if (Array.isArray(map.pvT) && map.pvT.length) {
      si.tabs = map.pvT.map(([T, pv]) => ({ T: +T, freqs: this._grade(pv) })).filter((t) => t.freqs.length >= 2).sort((a, b) => a.T - b.T);
      if (!si.tabs.length) delete si.tabs;
    }
    this._si.set(map, si);
    return si;
  }
  // pontos [f kHz, B mT, Pv kW/m³] → [{ f, B[], Pv[] }] em SI, por frequência, cada uma com ≥2 B
  _grade(pv) {
    const byF = new Map();
    (pv || []).forEach(([pf, pB, pP]) => {
      if (!(pf > 0 && pB > 0 && pP > 0)) return;
      const f = pf * 1e3, B = pB / 1e3, Pv = pP * 1e3;   // kHz→Hz, mT→T, kW/m³→W/m³
      if (!byF.has(f)) byF.set(f, []);
      byF.get(f).push({ B, Pv });
    });
    // cada frequência precisa de ≥2 pontos de B (ordenados) para dar a inclinação β
    const freqs = [];
    [...byF.keys()].sort((a, b) => a - b).forEach((f) => {
      const pts = byF.get(f).sort((a, b) => a.B - b.B);
      if (pts.length >= 2) freqs.push({ f, B: pts.map((p) => p.B), Pv: pts.map((p) => p.Pv) });
    });
    return freqs;
  }
  // interpolação linear em log-log; devolve o valor e a inclinação local (d log y / d log x)
  _loglog(xs, ys, x) {
    const n = xs.length;
    let i = 0;
    while (i < n - 2 && x > xs[i + 1]) i++;     // segmento [i, i+1]; extrapola pelo segmento da ponta
    const lx0 = Math.log(xs[i]), lx1 = Math.log(xs[i + 1]);
    const ly0 = Math.log(ys[i]), ly1 = Math.log(ys[i + 1]);
    const slope = (ly1 - ly0) / (lx1 - lx0);
    return { y: Math.exp(ly0 + slope * (Math.log(x) - lx0)), slope };
  }
  // perda senoidal (W/m³) e α/β locais no ponto (f, B) a partir das curvas; null se o mapa não serve.
  //  Com medidas por temperatura (pvT), interpola entre as duas temperaturas vizinhas de T (log Pv,
  //  α e β lineares em T); fora da faixa medida, fica na temperatura mais próxima
  _evalSin(map, f, B, T) {
    const si = this._prep(map);
    if (si.tabs && Number.isFinite(T)) {
      const tb = si.tabs;
      let i = 0;
      while (i < tb.length - 2 && T > tb[i + 1].T) i++;
      if (tb.length === 1 || T <= tb[0].T) return this._evalGrade(tb[0].freqs, f, B);
      if (T >= tb[tb.length - 1].T) return this._evalGrade(tb[tb.length - 1].freqs, f, B);
      const a = this._evalGrade(tb[i].freqs, f, B), b = this._evalGrade(tb[i + 1].freqs, f, B);
      if (!a || !b) return a || b;
      const u = (T - tb[i].T) / (tb[i + 1].T - tb[i].T);
      return { Pv: Math.exp((1 - u) * Math.log(a.Pv) + u * Math.log(b.Pv)), alpha: (1 - u) * a.alpha + u * b.alpha, beta: (1 - u) * a.beta + u * b.beta };
    }
    return this._evalGrade(si.freqs, f, B);
  }
  _evalGrade(freqs, f, B) {
    if (freqs.length < 2) return null;          // precisa de ≥2 frequências para a inclinação α
    const Pf = [], beta = [], fs = [];
    freqs.forEach((g) => { const r = this._loglog(g.B, g.Pv, B); fs.push(g.f); Pf.push(r.y); beta.push(r.slope); });
    const rF = this._loglog(fs, Pf, f);          // interpola Pv(f) e dá α
    const rB = this._loglog(fs, beta, f);        // β no f alvo, interpolado entre as frequências
    return { Pv: rF.y, alpha: rF.slope, beta: Math.max(rB.y, 1e-3) };
  }
  // fator de temperatura relativo ao tref (1 em tref); 1 quando não há curva Pv×T
  _tempRel(map, T) {
    const si = this._prep(map);
    if (si.tabs || si.temp.length < 2 || !Number.isFinite(T)) return 1;   // pvT já inclui a temperatura
    const Ts = si.temp.map((t) => t.T), R = si.temp.map((t) => t.rel);
    const at = (x) => { let i = 0; while (i < Ts.length - 2 && x > Ts[i + 1]) i++; const t = (x - Ts[i]) / (Ts[i + 1] - Ts[i]); return R[i] + t * (R[i + 1] - R[i]); };
    const ref = at(si.tref);
    return ref > 0 ? Math.max(0.1, at(T) / ref) : 1;
  }
  // mapa utilizável para este material e ponto de operação?
  _temMapa(mat, f, B) {
    const map = mat.curvas;
    return map && this._evalSin(map, f, Math.max(B, 1e-4)) ? map : null;
  }
  // resumo de um material para as tabelas: modelo, faixa das curvas e Pv/α/β a 100 kHz e 200 mT
  //  (das curvas, quando há; senão, os do Steinmetz de 1 ponto)
  resumo(mat) {
    const map = this._temMapa(mat, 1e5, 0.2);
    if (!map) return { curvas: false, Pv100: mat.P100, alfa: mat.a, beta: mat.bt };
    const si = this._prep(map), Bs = si.freqs.flatMap((g) => g.B), s = this._evalSin(map, 1e5, 0.2);
    return {
      curvas: true, tref: si.tref, corrT: si.temp.length >= 2, nf: si.freqs.length, np: Bs.length,
      fmin: si.freqs[0].f / 1e3, fmax: si.freqs[si.freqs.length - 1].f / 1e3, Bmin: Math.min(...Bs) * 1e3, Bmax: Math.max(...Bs) * 1e3,
      Pv100: s.Pv / 1e3, alfa: s.alpha, beta: s.beta,
    };
  }

  // ---------- rótulo do modelo usado (mostrado no relatório) ----------
  modelo(mat, Bpk, f, Tcore) {
    const map = this._temMapa(mat, f, Math.max(Bpk, 1e-4));
    if (map) {
      const si = this._prep(map);
      if (si.tabs) return _t("medidas MagNet por temperatura ({0}) + iGSE", [mat.src || "?"]);
      return _t("curvas de datasheet ({0}) + iGSE", [mat.src || "?"]) + (si.temp.length >= 2 ? "" : _t(" · sem correção de temperatura"));
    }
    return _t("iGSE Steinmetz de tabela (1 ponto)");
  }

  // ---------- perda volumétrica (W/m³) ----------
  //  dB = excursão real ΔB do projeto; D1/D2 = frações de subida/descida; Bpk = pico;
  //  Tcore = temperatura do núcleo; waveform = forma do fluxo ("tri" ou "sen")
  //  fator de forma da iGSE: (1/T)∫|dB/dt|^α dt / (ΔB·f)^α. Triangular: D1^(1−α) + D2^(1−α);
  //  senoidal (B = ΔB/2·sen): π^α·∫|cos|^α/(2π), o que devolve a perda senoidal do datasheet em ΔB/2
  fatorForma(a, D1, D2, waveform) {
    if (waveform === "sen") return (Math.pow(Math.PI, a) * this.intCos(a)) / (2 * Math.PI);
    return Math.pow(Math.max(D1, 1e-3), 1 - a) + Math.pow(Math.max(D2, 1e-3), 1 - a);
  }
  volumetrica(mat, dB, f, D1, D2, Bpk, Tcore, waveform) {
    if (dB <= 0) return 0;
    const map = this._temMapa(mat, f, dB);
    if (map) {
      // perda senoidal e α/β locais na amplitude ΔB/2 (a que a senoide do datasheet teria com a
      //  mesma excursão); k·f^α·ΔB^β = Pv(ΔB/2)·2^β
      const sin = this._evalSin(map, f, dB / 2, Tcore);
      const a = Math.min(3, Math.max(1, sin.alpha)), b = Math.min(3.2, Math.max(2, sin.beta));
      const norm = Math.pow(2 * Math.PI, a - 1) * this.intCos(a) * Math.pow(2, b - a);
      const shape = this.fatorForma(a, D1, D2, waveform);
      return ((sin.Pv * Math.pow(2, b)) / norm) * shape * this._tempRel(map, Tcore);
    }
    // fallback: Steinmetz de 1 ponto (ancorado em 100 kHz / 200 mT), sem correção de temperatura
    const a = mat.a, b = mat.bt;
    const k = (mat.P100 * 1e3) / (Math.pow(1e5, a) * Math.pow(0.2, b));
    const ki = k / (Math.pow(2 * Math.PI, a - 1) * this.intCos(a) * Math.pow(2, b - a));
    return ki * Math.pow(dB, b) * Math.pow(f, a) * this.fatorForma(a, D1, D2, waveform);
  }

  // perda total (W) no volume efetivo do núcleo
  total(core, Pv) { return Pv * core.Ve * 1e-9; }
}
