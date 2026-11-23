// ===================================================================
//  Motor de cálculo — projeto de transformadores e indutores (flyback / indutor)
//  Unidades internas SI (m, A, H, T, Hz, W)
// ===================================================================
const MU0 = 4e-7 * Math.PI;

// ---------- tabelas externas (nucleos.js, materiais.js, fios.js na raiz da pasta)
function lerTabela(txt) {
  const out = [];
  String(txt || "").split(/\r?\n/).forEach((ln) => {
    const t = ln.trim();
    if (!t || t.startsWith("#") || t.startsWith("//")) return;
    out.push(t.split(/\t|;/).map((c) => c.trim()));
  });
  return out;
}
const numBR = (v) => { if (v === undefined || v === null || String(v).trim() === "") return NaN; return parseFloat(String(v).replace(",", ".")); };
function carregaNucleos() {
  return lerTabela(typeof TABELA_NUCLEOS !== "undefined" ? TABELA_NUCLEOS : "").map((r) => ({
    n: r[0], fam: r[1] || "", Ae: numBR(r[2]), Amin: numBR(r[3]), le: numBR(r[4]), Ve: numBR(r[5]), AN: numBR(r[6]), MLT: numBR(r[7]),
    b: numBR(r[8]), h: numBR(r[9]), shape: /^rect/i.test(r[10] || "") ? "rect" : "round", src: r[11] || "", obs: r[12] || "",
  })).filter((c) => c.n && c.Ae > 0 && c.le > 0 && c.Ve > 0 && c.b > 0 && c.h > 0 && c.MLT > 0);
}
function carregaMateriais() {
  return lerTabela(typeof TABELA_MATERIAIS !== "undefined" ? TABELA_MATERIAIS : "").map((r) => ({
    n: r[0], P100: numBR(r[1]), a: numBR(r[2]), bt: numBR(r[3]), Bsat: numBR(r[4]), mu: numBR(r[5]), src: r[6] || "",
  })).filter((m) => m.n && m.P100 > 0 && m.a > 0 && m.bt > 0);
}
function carregaFios() {
  const W = { round: [], tiw: [], litz: [] };
  lerTabela(typeof TABELA_FIOS !== "undefined" ? TABELA_FIOS : "").forEach((r) => {
    const tipo = (r[0] || "").toLowerCase();
    const o = { nome: r[1], awg: numBR(r[2]), d: numBR(r[3]) * 1e-3, dout: numBR(r[4]) * 1e-3, n: Math.round(numBR(r[5])) || 1, usar: numBR(r[6]) !== 0, src: r[7] || "" };
    if (!o.nome || !(o.d > 0) || !(o.dout >= o.d)) return;
    if (tipo.startsWith("esm")) W.round.push(o);
    else if (tipo === "tiw") W.tiw.push(o);
    else if (tipo === "litz") W.litz.push(o);
  });
  return W;
}
// itens acrescentados pela aba Tabelas (ficam salvos neste navegador)
function extrasApp(k) { try { const v = localStorage.getItem(k); const a = v ? JSON.parse(v) : []; return Array.isArray(a) ? a : []; } catch (e) { return []; } }
const DEF_CORES = carregaNucleos().concat(extrasApp("magd_add_cores").map((c) => ({ ...c, user: true })));
const DEF_MATS = carregaMateriais().concat(extrasApp("magd_add_mats").map((m) => ({ ...m, user: true })));
const WIRES = carregaFios();
extrasApp("magd_add_fios").forEach((o) => { const L = WIRES[o.tipo]; if (L) L.push({ ...o, user: true }); });

// ---------- fios (da tabela; fora dela, fórmula AWG + esmalte grau 2 aproximado)
const dAWG = (a) => 0.127e-3 * Math.pow(92, (36 - a) / 39);
const enamel = (d) => 0.02e-3 + 0.045 * d;
const fmm = (d) => (d * 1e3).toFixed(2).replace(".", ",");

// round: p.awg · tiw: p.nome (ou p.d em m) · litz: p.nome (ou p.strands + p.awg) · foil: p.t
function mkWire(kind, p, C) {
  const w = { kind, awg: p.awg, npar: Math.max(1, Math.round(p.npar || 1)), strands: p.strands || 1, t: p.t || 0 };
  if (kind === "round" || kind === "tiw") {
    let row = null, d, dout;
    if (kind === "round") {
      row = WIRES.round.find((r) => r.awg === +p.awg);
      d = row ? row.d : dAWG(p.awg); dout = row ? row.dout : d + enamel(d);
      w.label = (w.npar > 1 ? w.npar + "×" : "") + "AWG" + p.awg;
    } else {
      row = p.nome ? WIRES.tiw.find((r) => r.nome === p.nome) : null;
      if (!row && p.d) row = WIRES.tiw.reduce((b, r) => (!b || Math.abs(r.d - p.d) < Math.abs(b.d - p.d) ? r : b), null);
      d = row ? row.d : p.d || 0.4e-3; dout = row ? row.dout : d + 0.2e-3;
      w.awg = Math.round(36 - (39 * Math.log(d / 0.127e-3)) / Math.log(92));
      w.label = (w.npar > 1 ? w.npar + "×" : "") + "TIW " + fmm(d);
    }
    w.nome = row ? row.nome : w.label;
    w.dcu = d;
    w.dout = dout;
    w.wax = w.npar * w.dout;
    w.rad = w.dout;
    w.Acu = (w.npar * Math.PI * d * d) / 4;
    w.heq = d * Math.sqrt(Math.PI / 4);
    w.waxcu = w.npar * d;
    w.ksub = 1;
  } else if (kind === "litz") {
    const row = p.nome ? WIRES.litz.find((r) => r.nome === p.nome) : WIRES.litz.find((r) => r.n === +p.strands && r.awg === +p.awg);
    const n = row ? row.n : Math.max(1, Math.round(p.strands || 20)), awg = row ? row.awg : p.awg || 38;
    const ds = row ? row.d : dAWG(awg);
    const db = row ? row.dout : 1.25 * Math.sqrt(n) * (ds + enamel(ds)) + 0.1e-3;
    w.strands = n; w.awg = awg; w.nome = row ? row.nome : `${n}/${awg}`;
    w.dcu = ds;
    w.dout = db;
    w.wax = w.npar * db;
    w.rad = db;
    w.Acu = (w.npar * n * Math.PI * ds * ds) / 4;
    w.ksub = Math.max(1, Math.round(Math.sqrt(n)));
    w.heq = ds * Math.sqrt(Math.PI / 4);
    w.waxcu = w.npar * (n / w.ksub) * ds;
    w.label = (w.npar > 1 ? w.npar + "×" : "") + "Litz " + w.nome;
  } else {
    // folha
    w.dcu = p.t;
    w.rad = p.t + C.tfoil;
    w.dout = w.rad;
    w.ksub = 1;
    w.heq = p.t;
    w.label = "Folha " + (p.t * 1e3).toFixed(2) + " mm";
  }
  return w;
}

// ---------- forma de onda deduzida de Ipk e Irms
//  Irms/Ipk ≤ 1/√3 → pulso triangular partindo de zero (DCM/BCM), condução d = 3·(Irms/Ipk)²
//  Irms/Ipk > 1/√3 → ondulação triangular sobre nível contínuo (CCM), simétrica
function waveFromPkRms(Ipk, Irms) {
  Ipk = Math.max(0, +Ipk || 0);
  Irms = Math.max(0, Math.min(+Irms || 0, Ipk));
  if (Ipk <= 0 || Irms <= 0) return { mode: "zero", Ipk: 0, Irms: 0, d: 0, Idc: 0, dI: 0 };
  const r = Irms / Ipk;
  if (r <= 1 / Math.sqrt(3)) { const d = 3 * r * r; return { mode: "pulse", Ipk, Irms, d, Idc: (Ipk * d) / 2, dI: Ipk }; }
  const x = (2 * Ipk - Math.sqrt(Math.max(0, 4 * Ipk * Ipk - (16 / 3) * (Ipk * Ipk - Irms * Irms)))) / (8 / 3);
  return { mode: "ccm", Ipk, Irms, d: 1, Idc: Ipk - x, dI: 2 * x };
}
function spectrum(wd, NH) {
  const wv = waveFromPkRms(wd.ipk, wd.irms);
  const Ih = new Float64Array(NH + 1);
  if (wv.mode === "zero") return { Idc: 0, Ih, Irms: 0, Ipk: 0, wv };
  const M = 2048, f = new Float64Array(M);
  for (let i = 0; i < M; i++) {
    const t = (i + 0.5) / M;
    if (wv.mode === "pulse") f[i] = t < wv.d ? (wv.Ipk * t) / wv.d : 0;
    else { const lo = wv.Ipk - wv.dI; f[i] = lo + wv.dI * (t < 0.5 ? 2 * t : 2 * (1 - t)); }
  }
  let s1 = 0, s2 = 0;
  for (let i = 0; i < M; i++) { s1 += f[i]; s2 += f[i] * f[i]; }
  const Idc = s1 / M, Irms = Math.sqrt(s2 / M);
  let sh = 0;
  for (let n = 1; n <= NH; n++) {
    let a = 0, b = 0;
    for (let i = 0; i < M; i++) { const th = (2 * Math.PI * n * (i + 0.5)) / M; a += f[i] * Math.cos(th); b += f[i] * Math.sin(th); }
    a *= 2 / M; b *= 2 / M;
    Ih[n] = Math.sqrt((a * a + b * b) / 2);
    sh += Ih[n] * Ih[n];
  }
  const res = Math.max(0, Irms * Irms - Idc * Idc - sh);
  Ih[NH] = Math.sqrt(Ih[NH] * Ih[NH] + res);
  return { Idc, Ih, Irms, Ipk: wv.Ipk, wv };
}
function scaleSpec(sp, k) {
  const Ih = new Float64Array(sp.Ih.length);
  for (let n = 0; n < Ih.length; n++) Ih[n] = sp.Ih[n] * k;
  return { Idc: sp.Idc * k, Ih, Irms: sp.Irms * k, Ipk: sp.Ipk * k };
}

// ---------- Dowell
function g12(D) {
  D = Math.min(Math.max(D, 1e-3), 25);
  const c2 = Math.cosh(2 * D) - Math.cos(2 * D);
  return [D, (Math.sinh(2 * D) + Math.sin(2 * D)) / c2, (Math.sinh(D) * Math.cos(D) + Math.cosh(D) * Math.sin(D)) / c2];
}
// fator de perdas de uma camada cujo MMF entra com a·ΔF e sai com (a+1)·ΔF
const frLayer = (g, a) => g[0] * (g[1] * (a * a + (a + 1) * (a + 1)) - 4 * g[2] * a * (a + 1));

// ---------- distribuição das espiras de uma porção em camadas
function portionLayout(w, T, beff, C) {
  if (w.kind === "foil") return { tpl: 1, layers: new Array(T).fill(1), Acu: w.t * beff };
  const tpl = Math.floor((C.kpack * beff) / w.wax);
  if (tpl < 1) return null;
  const L = Math.ceil(T / tpl), layers = [];
  if (C.fill === "full") {
    let r = T;
    for (let i = 0; i < L; i++) { const t = Math.min(tpl, r); layers.push(t); r -= t; }
  } else {
    const base = Math.floor(T / L), r = T % L;
    for (let i = 0; i < L; i++) layers.push(base + (i < r ? 1 : 0));
  }
  return { tpl, layers, Acu: w.Acu };
}

// ---------- cálculo de uma porção (perdas por metro de MLT, altura, integral de dispersão)
//  Fb  = MMF (modo de equilíbrio de ampère-espiras, por A do primário) na entrada da porção
//  s   = MMF por espira deste enrolamento (por A do primário)
function portionCalc(w, T, beff, Fb, s, sp, C, ctx, detail) {
  const lay = portionLayout(w, T, beff, C);
  if (!lay) return null;
  const Acu = lay.Acu, NH = sp.Ih.length - 1, rho = ctx.rho, d1 = ctx.delta1;
  const cache = new Map();
  let cLoss = 0, cum = 0, I2 = 0, build = 0, F = Fb, pdc = 0;
  const L = lay.layers.length, info = detail ? [] : null;
  for (let li = 0; li < L; li++) {
    const tl = lay.layers[li];
    let G = cache.get(tl);
    if (!G) {
      const eta = w.kind === "foil" ? 1 : Math.min(1, (tl * w.waxcu) / beff);
      G = [];
      for (let n = 1; n <= NH; n++) G[n] = sp.Ih[n] > 0 ? g12(((w.heq / d1) * Math.sqrt(n)) * Math.sqrt(eta)) : null;
      cache.set(tl, G);
    }
    const dF = tl * s;
    const a0 = C.mode === "bal" && Math.abs(dF) > 1e-12 ? F / dF : cum / tl;
    const ks = w.ksub;
    let ac = 0, frw = 0, iac2 = 0;
    for (let n = 1; n <= NH; n++) {
      if (!G[n]) continue;
      let fr = 0;
      for (let j = 0; j < ks; j++) fr += frLayer(G[n], ks * a0 + j);
      fr /= ks;
      const i2 = sp.Ih[n] * sp.Ih[n];
      ac += i2 * fr; iac2 += i2;
    }
    const Rl = (rho * tl) / Acu; // Ω por metro de MLT
    const pl = Rl * (sp.Idc * sp.Idc + ac);
    cLoss += pl; pdc += Rl * sp.Irms * sp.Irms;
    // dispersão — perfil de MMF com equilíbrio de ampère-espiras
    const F1 = F, F2 = F + dF;
    const hcu = Math.min(w.rad, (tl * Acu) / beff);
    I2 += (hcu * (F1 * F1 + F1 * F2 + F2 * F2)) / 3 + ((w.rad - hcu) * (F1 * F1 + F2 * F2)) / 2;
    if (detail) info.push({ turns: tl, x0: build, rad: w.rad, hcu, F1, F2, fr: iac2 > 0 ? ac / iac2 : 1, a0, pl });
    build += w.rad;
    if (li < L - 1 && C.til > 0) { I2 += C.til * F2 * F2; build += C.til; }
    F = F2; cum += tl;
  }
  return { cLoss, build, I2, FbEnd: F, layers: lay.layers, tpl: lay.tpl, Acu, wire: w, info, pdc };
}

// ---------- divisão das espiras pelas porções do arranjo
function splitTurns(arr, N) {
  const out = arr.map((t) => ({ w: t.w, k: t.k, T: 0 }));
  for (let w = 0; w < N.length; w++) {
    const idx = [];
    out.forEach((t, i) => { if (t.w === w) idx.push(i); });
    if (!idx.length) return null;
    let rem = N[w];
    idx.forEach((i, j) => {
      if (j === idx.length - 1) out[i].T = rem;
      else { const T = Math.max(1, Math.round(N[w] / out[i].k)); out[i].T = T; rem -= T; }
    });
    if (out[idx[idx.length - 1]].T < 1) return null;
  }
  return out;
}

// ---------- núcleo: iGSE, entreferro, fluxo
function intCos(a) {
  const M = 400; let s = 0;
  for (let i = 0; i < M; i++) s += Math.pow(Math.abs(Math.cos((2 * Math.PI * (i + 0.5)) / M)), a);
  return (s * 2 * Math.PI) / M;
}
function igse(mat, dB, f, D1, D2) {
  if (dB <= 0) return 0;
  const a = mat.a, b = mat.bt;
  const k = (mat.P100 * 1e3) / (Math.pow(1e5, a) * Math.pow(0.2, b));
  const ki = k / (Math.pow(2 * Math.PI, a - 1) * intCos(a) * Math.pow(2, b - a));
  return ki * Math.pow(dB, b) * Math.pow(f, a) * (Math.pow(Math.max(D1, 1e-3), 1 - a) + Math.pow(Math.max(D2, 1e-3), 1 - a));
}
function gapCalc(core, mat, N, L) {
  const Ae = core.Ae * 1e-6, le = core.le * 1e-3, G = (core.b + 1.0) * 1e-3;
  const lg0 = (MU0 * N * N * Ae) / L - le / mat.mu;
  if (lg0 <= 0) return { lg0, lg: lg0, F: 1, AL: (L / N / N) * 1e9, ok: false };
  let lg = lg0, F = 1;
  for (let i = 0; i < 20; i++) {
    F = 1 + (lg / Math.sqrt(Ae)) * Math.log((2 * G) / lg);
    lg = (F * MU0 * N * N * Ae) / L - le / mat.mu;
    if (lg <= 0) { lg = lg0; break; }
  }
  return { lg0, lg, F, AL: (L / N / N) * 1e9, ok: true };
}
// fluxo a partir do enrolamento 1; tempos de subida/descida para a iGSE
function magRef(wind, spec) {
  const w0 = spec[0].wv;
  if (w0.mode === "pulse") {
    let d2 = 0;
    spec.forEach((s, i) => { if (i > 0 && wind[i].role === "S" && s.wv.mode === "pulse") d2 = Math.max(d2, s.wv.d); });
    if (!d2) d2 = 1 - w0.d;
    d2 = Math.max(0.01, Math.min(d2, 1 - w0.d));
    return { Ipk: w0.Ipk, dI: w0.Ipk, D1: w0.d, D2: d2, mode: "pulse" };
  }
  if (w0.mode === "ccm") return { Ipk: w0.Ipk, dI: w0.dI, D1: 0.5, D2: 0.5, mode: "ccm" };
  return { Ipk: 0, dI: 0, D1: 0.5, D2: 0.5, mode: "zero" };
}
function coreEval(core, mat, N1, ctx) {
  const Ae = core.Ae * 1e-6, L = ctx.op.L, m = ctx.mag;
  const Bpk = (L * m.Ipk) / (N1 * Ae), dB = (L * m.dI) / (N1 * Ae);
  const Pv = igse(mat, dB, ctx.op.f, m.D1, m.D2);
  const Pcore = Pv * core.Ve * 1e-9;
  const gap = gapCalc(core, mat, N1, L);
  return { Bpk, dB, Pv, Pcore, gap };
}
const Rth = (core) => 53 * Math.pow(core.Ve / 1000, -0.54);

// ---------- correntes e pesos de MMF para um conjunto de espiras
function windingSet(ctx, N) {
  const W = ctx.wind.length, N0 = ctx.wind.map((w) => w.N);
  const sp = ctx.spec.map((s, i) => {
    if (i === 0) return s;
    const k = ((N0[i] / N0[0]) / (N[i] / N[0])) || 1;
    return scaleSpec(s, k);
  });
  // MMF por espira (por A do primário) no instante de comutação
  let sum = 0;
  for (let i = 1; i < W; i++) if (ctx.wind[i].role !== "P") sum += N[i] * sp[i].Ipk;
  const s = new Array(W).fill(0);
  s[0] = 1;
  for (let i = 1; i < W; i++) s[i] = sum > 0 ? (-N[0] * sp[i].Ipk) / sum : 0;
  const hasSec = sum > 0 && ctx.wind.some((w) => w.role === "S");
  return { sp, s, hasSec };
}

// ---------- empilhamento: posições, MLT, perdas no cobre e dispersão
function stackEval(core, toks, pcs, C, W) {
  const h = core.h * 1e-3, MLTin = core.MLT * 1e-3 - Math.PI * h, tape = C.ntape * C.ttape;
  let x = 0, LI = 0;
  const Pw = new Array(W).fill(0), pos = [];
  for (let i = 0; i < toks.length; i++) {
    const pc = pcs[i], bl = pc.build * C.bulge, M = MLTin + 2 * Math.PI * (x + bl / 2);
    Pw[toks[i].w] += pc.cLoss * M;
    LI += pc.I2 * M;
    pos.push({ x0: x, bl, M });
    x += bl;
    if (i < toks.length - 1 && tape > 0) {
      LI += tape * pc.FbEnd * pc.FbEnd * (MLTin + 2 * Math.PI * (x + tape / 2));
      x += tape;
    }
  }
  x += C.nout * C.ttape;
  return { Pw, LI, build: x, pos, hav: h };
}

// ---------- índice de fabricabilidade (0 = trivial)
//  Soma de penalidades empíricas; cada parcela fica em why[] para o tooltip.
function manufIndex(d, pcs, toks, lg, fillRatio, W, why) {
  let m = 0;
  const add = (v, t) => { if (v > 1e-9) { m += v; why && why.push(`${t}: +${v.toFixed(2).replace(".", ",")}`); } };
  d.wires.forEach((w, k) => {
    add((w.npar - 1) * 0.4, `fios em paralelo (${w.npar}×) no enr. ${k + 1}`);
    if (w.kind === "litz") add(0.8, `litz no enr. ${k + 1}`);
    if (w.kind === "foil") add(1.2, `folha no enr. ${k + 1}`);
    if (w.kind === "tiw") add(0.3, `TIW no enr. ${k + 1}`);
  });
  add(0.15 * (toks.length - W), `${toks.length - W} porção(ões) extra de intercalação`);
  let layers = 0, part = 0;
  pcs.forEach((pc) => {
    layers += pc.layers.length;
    const last = pc.layers[pc.layers.length - 1];
    if (pc.layers.length > 1 && last < 0.6 * pc.tpl) part++;
  });
  add(0.2 * part, `${part} porção(ões) terminando em camada parcial (< 60%)`);
  add(0.05 * layers, `${layers} camadas no total`);
  if (lg > 1.5e-3) add(((lg - 1.5e-3) / 1e-3) * 0.5, `entreferro ${(lg * 1e3).toFixed(2)} mm > 1,5 mm`);
  if (fillRatio > 0.95) add(0.3, `janela > 95% cheia`);
  return m;
}

// ---------- avaliação completa de um projeto
//  d = { ci, mi, N:[], arr:[{w,k}], wires:[wire por enrolamento] }
function computeAll(d, ctx) {
  const core = ctx.cores[d.ci], mat = ctx.mats[d.mi], C = ctx.cons, T = ctx.tgt, W = ctx.wind.length;
  const b = core.b * 1e-3, beff = b - 2 * C.margin;
  const ws = windingSet(ctx, d.N);
  const toks = splitTurns(d.arr, d.N);
  const R = { d, core, mat, ok: true, reasons: [], flags: [], ws };
  if (!toks) { R.ok = false; R.reasons.push("arranjo inválido"); return R; }
  if (beff <= 0) { R.ok = false; R.reasons.push("margem maior que o carretel"); return R; }
  let Fb = 0;
  const pcs = [];
  for (let i = 0; i < toks.length; i++) {
    const w = toks[i].w;
    const pc = portionCalc(d.wires[w], toks[i].T, beff, Fb, ws.s[w], ws.sp[w], C, ctx, true);
    if (!pc) { R.ok = false; R.reasons.push(`${ctx.wind[w].name}: fio mais largo que o carretel`); return R; }
    pcs.push(pc); Fb = pc.FbEnd;
  }
  const st = stackEval(core, toks, pcs, C, W);
  const ce = coreEval(core, mat, d.N[0], ctx);
  R.toks = toks; R.pcs = pcs; R.st = st; R.ce = ce;
  R.Pw = st.Pw; R.Pcu = st.Pw.reduce((a, b) => a + b, 0);
  R.Pcore = ce.Pcore; R.Ptot = R.Pcu + R.Pcore;
  R.Rth = Rth(core); R.dT = R.Rth * R.Ptot;
  R.Llk = ws.hasSec ? (MU0 / (b + 1e-3)) * st.LI : NaN;
  R.LlkPct = (R.Llk / ctx.op.L) * 100;
  R.build = st.build; R.fill = st.build / (core.h * 1e-3);
  R.J = d.wires.map((w, i) => {
    const pc = pcs.find((p, k) => toks[k].w === i);
    return ws.sp[i].Irms / (pc ? pc.Acu : w.Acu) / 1e6;
  });
  // resistências equivalentes por enrolamento
  R.Rdc = new Array(W).fill(0); R.Fr = new Array(W).fill(1);
  pcs.forEach((pc, i) => { R.Rdc[toks[i].w] += ((ctx.rho * pc.layers.reduce((a, b) => a + b, 0)) / pc.Acu) * st.pos[i].M; });
  for (let i = 0; i < W; i++) { const I = ws.sp[i].Irms; R.Fr[i] = I > 0 && R.Rdc[i] > 0 ? R.Pw[i] / (R.Rdc[i] * I * I) : 1; }
  // restrições
  if (ce.Bpk > T.Bmax * 1.0005) { R.ok = false; R.reasons.push(`Bpk ${ce.Bpk.toFixed(3)} T > ${T.Bmax} T`); }
  if (!ce.gap.ok) { R.ok = false; R.reasons.push("L exige AL acima do núcleo sem entreferro"); }
  else if (ce.gap.lg > T.gapMax * 1e-3) { R.ok = false; R.reasons.push(`entreferro ${(ce.gap.lg * 1e3).toFixed(2)} mm > ${T.gapMax} mm`); }
  if (R.fill > 1.0001) { R.ok = false; R.reasons.push(`não cabe: altura ${(st.build * 1e3).toFixed(2)} de ${core.h} mm`); }
  R.J.forEach((j, i) => { if (j > T.J * 1.0005) { R.ok = false; R.reasons.push(`${ctx.wind[i].name}: J = ${j.toFixed(1)} A/mm²`); } });
  if (R.dT > T.dT) { R.ok = false; R.reasons.push(`ΔT ≈ ${R.dT.toFixed(0)} °C > ${T.dT} °C`); }
  if (T.LlkReq && ws.hasSec && R.LlkPct > T.Llk) { R.ok = false; R.reasons.push(`dispersão ${R.LlkPct.toFixed(2)}% > ${T.Llk}%`); }
  // alertas
  if (ws.hasSec && R.LlkPct > T.Llk) R.flags.push(`dispersão ${R.LlkPct.toFixed(2)}% acima do alvo (${T.Llk}%)`);
  if (ce.gap.ok && ce.gap.lg > 1.5e-3) R.flags.push("entreferro > 1,5 mm: espraiamento aquece as camadas próximas — afaste a 1ª camada ou distribua o entreferro");
  pcs.forEach((pc, i) => {
    const w = ctx.wind[toks[i].w];
    if (pc.layers.length > 1 && C.fill === "full" && pc.layers[pc.layers.length - 1] < 0.6 * pc.tpl) R.flags.push(`${w.name}: última camada parcial (${pc.layers[pc.layers.length - 1]}/${pc.tpl}) — espaçar as espiras`);
    if (pc.wire.kind !== "foil" && pc.wire.dcu > 2.2 * ctx.delta1) R.flags.push(`${w.name}: fio Ø${(pc.wire.dcu * 1e3).toFixed(2)} mm > 2,2·δ (${(ctx.delta1 * 1e3).toFixed(3)} mm)`);
  });
  if (R.fill > 0.95 && R.fill <= 1) R.flags.push(`ocupação ${(R.fill * 100).toFixed(0)}% da altura — pouca folga para abaulamento e fita`);
  if (ws.hasSec && !d.wires.some((w) => w.kind === "tiw") && C.margin <= 0) R.flags.push("sem fio triplo isolado nem margem: confirme a isolação P–S exigida");
  const dev = d.N.map((n, i) => (i === 0 ? 0 : (d.N[0] / n) / (ctx.wind[0].N / ctx.wind[i].N) - 1));
  R.ratioDev = dev;
  dev.forEach((e, i) => { if (Math.abs(e) > 0.005) R.flags.push(`${ctx.wind[i].name}: relação N1/N desvia ${(e * 100).toFixed(1)}% da original`); });
  R.manufWhy = [];
  R.manuf = manufIndex(d, pcs, toks, ce.gap.lg, R.fill, W, R.manufWhy);
  return R;
}

// ---------- arranjos automáticos
function arrLabel(arr, wind) { return arr.map((t) => wind[t.w].name + (t.k > 1 ? "/" + t.k : "")).join(" · "); }
function autoArrs(wind) {
  const P = 0;
  const S = [], A = [];
  wind.forEach((w, i) => { if (i > 0) (w.role === "S" ? S : A).push(i); });
  const t = (w, k = 1) => ({ w, k }), Sg = (k) => S.map((i) => t(i, k)), Ag = A.map((i) => t(i));
  const L = [];
  if (S.length) {
    L.push([t(P), ...Sg(1), ...Ag]);
    L.push([t(P, 2), ...Sg(1), t(P, 2), ...Ag]);
    L.push([t(P, 2), ...Sg(1), ...Ag, t(P, 2)]);
    L.push([t(P, 2), ...Ag, ...Sg(1), t(P, 2)]);
    L.push([...Sg(2), t(P), ...Sg(2), ...Ag]);
    L.push([t(P, 2), ...Sg(2), t(P, 2), ...Sg(2), ...Ag]);
    L.push([...Sg(3), t(P, 2), ...Sg(3), t(P, 2), ...Sg(3), ...Ag]);
    L.push([t(P), ...Ag, ...Sg(1)]);
  } else {
    L.push([t(P), ...Ag]);
    if (A.length) L.push([t(P, 2), ...Ag, t(P, 2)]);
  }
  const seen = new Set(), out = [];
  L.forEach((a) => { const k = JSON.stringify(a); if (!seen.has(k)) { seen.add(k); out.push({ arr: a, label: arrLabel(a, wind) }); } });
  return out;
}
function parseArr(str, wind) {
  const toks = str.split(/[\s|,;·–-]+/).filter(Boolean), arr = [];
  for (const tk of toks) {
    const m = tk.match(/^(.+?)(?:\/(\d+))?$/);
    if (!m) return null;
    const i = wind.findIndex((w) => w.name.toLowerCase() === m[1].toLowerCase());
    if (i < 0) return null;
    arr.push({ w: i, k: m[2] ? +m[2] : 1 });
  }
  for (let i = 0; i < wind.length; i++) if (!arr.some((t) => t.w === i)) return null;
  return arr.length ? arr : null;
}

// ---------- opções de fio por enrolamento
function wireOpts(wd, Irms, ctx) {
  const O = ctx.opt, C = ctx.cons, list = [], Areq = Irms / (ctx.tgt.J * 1e6);
  const add = (w) => { if (w.kind === "foil" || w.Acu >= Areq * 0.9995) list.push(w); };
  const dmin = dAWG(O.awgMax) * 0.98, dmax = dAWG(O.awgMin) * 1.02;
  for (let np = 1; np <= O.npMax; np++) {
    if (wd.allow.E) WIRES.round.forEach((r) => { if (r.usar && r.awg >= O.awgMin && r.awg <= O.awgMax) add(mkWire("round", { awg: r.awg, npar: np }, C)); });
    if (wd.allow.T) WIRES.tiw.forEach((r) => { if (r.usar && r.d >= dmin && r.d <= dmax) add(mkWire("tiw", { nome: r.nome, npar: np }, C)); });
  }
  if (wd.allow.L) WIRES.litz.forEach((r) => { if ((O.litzSel || []).includes(r.nome)) for (let np = 1; np <= 2; np++) add(mkWire("litz", { nome: r.nome, npar: np }, C)); });
  if (wd.allow.F) O.foils.forEach((t) => add(mkWire("foil", { t }, C)));
  return list;
}

// ---------- otimizador
async function optimize(ctx, onProgress) {
  const W = ctx.wind.length, O = ctx.opt, C = ctx.cons, T = ctx.tgt;
  const N0 = ctx.wind.map((w) => w.N);
  const arrs = ctx.arrs;
  const coreIdx = ctx.selCores, matIdx = ctx.selMats;
  const out = [], why = {}, near = [];
  const bump = (k) => (why[k] = (why[k] || 0) + 1);
  let groups = 0;
  for (let ci0 = 0; ci0 < coreIdx.length; ci0++) {
    const ci = coreIdx[ci0], core = ctx.cores[ci];
    const Ae = core.Ae * 1e-6, b = core.b * 1e-3, beff = b - 2 * C.margin, hav = core.h * 1e-3;
    if (beff <= 0) { bump("margem"); continue; }
    // faixa de N1
    let Nlist = [];
    if (O.sweep) {
      // mínimo: Bpk ≤ Bmax; máximo: janela cheia com o fio de menor seção que atende J em cada enrolamento
      const Nmin = Math.max(1, Math.ceil((ctx.op.L * ctx.mag.Ipk) / (T.Bmax * Ae)));
      let foot = 0;
      for (let i = 0; i < W; i++) {
        const ops = wireOpts(ctx.wind[i], ctx.spec[i].Irms, ctx);
        let fp = Infinity;
        ops.forEach((w) => { const f = w.kind === "foil" ? (w.rad * beff) : (w.wax * w.rad) / C.kpack; if (f < fp) fp = f; });
        foot += (N0[i] / N0[0]) * fp;
      }
      const Nmax = isFinite(foot) && foot > 0 ? Math.floor((beff * hav) / (foot * Math.max(1, C.bulge))) : Nmin;
      const ratioOK = (n1) => {
        for (let i = 1; i < W; i++) {
          const n = Math.max(1, Math.round((n1 * N0[i]) / N0[0]));
          const tol = ctx.wind[i].role === "A" ? O.tolA : O.tolS;
          if (Math.abs((n1 / n) / (N0[0] / N0[i]) - 1) > tol / 100 + 1e-9) return false;
        }
        return true;
      };
      const all = [];
      for (let n = Nmin; n <= Math.max(Nmin, Nmax); n++) if (ratioOK(n)) all.push(n);
      if (!all.length) { bump(Nmax < Nmin ? "janela pequena" : "relação de espiras"); continue; }
      const k = Math.max(2, O.span);
      if (all.length <= k) Nlist = all;
      else { const set = new Set(); for (let j = 0; j < k; j++) set.add(all[Math.round((j * (all.length - 1)) / (k - 1))]); Nlist = [...set]; }
    } else Nlist = [N0[0]];
    for (const N1 of Nlist) {
      const N = [N1];
      let okN = true;
      for (let i = 1; i < W; i++) {
        const n = Math.max(1, Math.round((N1 * N0[i]) / N0[0]));
        const dev = Math.abs((N1 / n) / (N0[0] / N0[i]) - 1);
        const tol = ctx.wind[i].role === "A" ? O.tolA : O.tolS;
        if (O.sweep && dev > tol / 100 + 1e-9) okN = false;
        N.push(O.sweep ? n : N0[i]);
      }
      if (!okN) { bump("relação de espiras"); continue; }
      const ws = windingSet(ctx, N);
      // núcleo por material
      const ces = matIdx.map((mi) => {
        const ce = coreEval(core, ctx.mats[mi], N1, ctx);
        let bad = null;
        if (ce.Bpk > T.Bmax * 1.0005) bad = "Bpk";
        else if (!ce.gap.ok) bad = "AL insuficiente";
        else if (ce.gap.lg > T.gapMax * 1e-3) bad = "entreferro";
        return { mi, ce, bad };
      });
      const okMats = ces.filter((c) => !c.bad);
      if (!okMats.length) { ces.forEach((c) => bump(c.bad)); continue; }
      const opts0 = ctx.wind.map((wd, i) => wireOpts(wd, ws.sp[i].Irms, ctx));
      for (const A of arrs) {
        groups++;
        const toks = splitTurns(A.arr, N);
        if (!toks) { bump("arranjo"); continue; }
        // Fb na entrada de cada porção (independe do fio)
        const Fst = [];
        let Fb = 0;
        toks.forEach((t) => { Fst.push(Fb); Fb += t.T * ws.s[t.w]; });
        // por enrolamento: avaliar opções e podar (Pareto perda × altura)
        const cand = [];
        let dead = false;
        for (let w = 0; w < W; w++) {
          const ti = [];
          toks.forEach((t, i) => { if (t.w === w) ti.push(i); });
          const L = [];
          for (const wire of opts0[w]) {
            let loss = 0, bld = 0, ok = true;
            const pcs = {};
            for (const i of ti) {
              const pc = portionCalc(wire, toks[i].T, beff, Fst[i], ws.s[w], ws.sp[w], C, ctx, false);
              if (!pc) { ok = false; break; }
              if (ws.sp[w].Irms / pc.Acu / 1e6 > T.J * 1.0005) { ok = false; break; }
              pcs[i] = pc; loss += pc.cLoss * core.MLT * 1e-3; bld += pc.build;
            }
            if (ok && bld * C.bulge < hav) L.push({ wire, pcs, loss, bld });
          }
          if (!L.length) { dead = true; bump("fio não cabe / J"); break; }
          if (ctx.wind[w].role === "A") {
            const L1 = L.filter((o) => o.wire.npar === 1 && o.wire.kind !== "foil");
            const LL = (L1.length ? L1 : L).sort((a, b) => a.bld - b.bld || a.loss - b.loss);
            cand.push(LL.slice(0, 1));
            continue;
          }
          L.sort((a, b) => a.loss - b.loss);
          const P = [];
          let best = Infinity;
          for (const o of L) if (o.bld < best - 1e-9) { P.push(o); best = o.bld; }
          const K = ctx.wind[w].role === "A" ? 2 : O.K;
          let sel = P;
          if (P.length > K) { sel = []; for (let j = 0; j < K; j++) sel.push(P[Math.round((j * (P.length - 1)) / (K - 1))]); }
          cand.push(sel);
        }
        if (dead) continue;
        // combinações
        const local = [];
        const idx = new Array(W).fill(0);
        const pcsArr = new Array(toks.length);
        const rec = (w) => {
          if (w === W) {
            for (let i = 0; i < toks.length; i++) pcsArr[i] = cand[toks[i].w][idx[toks[i].w]].pcs[i];
            const st = stackEval(core, toks, pcsArr, C, W);
            if (st.build > hav * 1.0001) { bump("altura da janela"); return; }
            const Pcu = st.Pw.reduce((a, b) => a + b, 0);
            const Llk = ws.hasSec ? (MU0 / (b + 1e-3)) * st.LI : 0;
            for (const cm of okMats) {
              const Ptot = Pcu + cm.ce.Pcore, dT = Rth(core) * Ptot;
              const LlkPct = (Llk / ctx.op.L) * 100;
              const vio = (dT > T.dT ? dT / T.dT : 1) * (T.LlkReq && ws.hasSec && LlkPct > T.Llk ? LlkPct / T.Llk : 1);
              if (vio > 1) {
                bump(dT > T.dT ? "ΔT" : "dispersão");
                if (near.length < 4000) near.push({ ci, mi: cm.mi, N: N.slice(), arr: A.arr, wires: idx.map((j, w) => cand[w][j].wire), Ptot, Llk, vio });
                continue;
              }
              local.push({ ci, mi: cm.mi, N: N.slice(), arr: A.arr, wsel: idx.slice(), cand, Ptot, Llk, build: st.build });
            }
            return;
          }
          for (let j = 0; j < cand[w].length; j++) { idx[w] = j; rec(w + 1); }
        };
        rec(0);
        // Pareto (Ptot × Llk) dentro do grupo
        local.sort((a, b) => a.Ptot - b.Ptot);
        let bl = Infinity, kept = 0;
        for (const r of local) {
          if (r.Llk < bl - 1e-12 || kept === 0) {
            out.push({ ci: r.ci, mi: r.mi, N: r.N, arr: r.arr, wires: r.wsel.map((j, w) => r.cand[w][j].wire), Ptot: r.Ptot, Llk: r.Llk });
            bl = r.Llk; kept++;
            if (kept >= 4) break;
          }
        }
      }
    }
    if (onProgress) await onProgress((ci0 + 1) / coreIdx.length, core.n, out.length);
  }
  near.sort((a, b) => a.vio - b.vio || a.Ptot - b.Ptot);
  return { list: out, why, groups, near: near.slice(0, 300) };
}

function rankResults(list, ctx, keepBad) {
  if (!list.length) return [];
  const R = list.map((d) => computeAll(d, ctx)).filter((r) => r.ok || keepBad);
  if (!R.length) return [];
  const Pmin = Math.min(...R.map((r) => r.Ptot));
  const hasL = R.some((r) => isFinite(r.Llk) && r.Llk > 0);
  const Lmin = hasL ? Math.min(...R.filter((r) => r.Llk > 0).map((r) => r.Llk)) : 1;
  const Mmin = Math.min(...R.map((r) => r.manuf));
  const Vmin = Math.min(...R.map((r) => r.core.Ve));
  const w = ctx.weights;
  R.forEach((r) => {
    const sp = { P: w.P * (r.Ptot / Pmin), L: hasL ? w.L * (r.Llk / Lmin) : 0, M: w.M * ((1 + r.manuf) / (1 + Mmin)), V: w.V * (r.core.Ve / Vmin) };
    r.scoreParts = sp; r.scoreMin = w.P + (hasL ? w.L : 0) + w.M + w.V;
    r.score = sp.P + sp.L + sp.M + sp.V;
  });
  R.sort((a, b) => a.score - b.score);
  return R;
}

if (typeof module !== "undefined" && module.exports) module.exports = { magRef, waveFromPkRms, DEF_CORES, DEF_MATS, WIRES, mkWire, spectrum, computeAll, optimize, rankResults, autoArrs, parseArr, arrLabel, dAWG, MU0, windingSet };
