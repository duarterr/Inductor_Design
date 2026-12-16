// ===================================================================
//  Leitura das tabelas editáveis (nucleos.js, fios.js) e do banco de materiais (materiais.js), em js/dados
//  + itens acrescentados pela aba Tabelas (salvos neste navegador)
// ===================================================================
class Tabelas {
  // texto com uma linha por item, separador ";" ou tabulação, "#" ou "//" comenta a linha
  static ler(txt) {
    const out = [];
    String(txt || "").split(/\r?\n/).forEach((ln) => {
      const t = ln.trim();
      if (!t || t.startsWith("#") || t.startsWith("//")) return;
      out.push(t.split(/\t|;/).map((c) => c.trim()));
    });
    return out;
  }
  // número com decimal em ponto ou vírgula; vazio → NaN
  static num(v) {
    if (v === undefined || v === null || String(v).trim() === "") return NaN;
    return parseFloat(String(v).replace(",", "."));
  }
  static nucleos() {
    const n = Tabelas.num;
    return Tabelas.ler(typeof TABELA_NUCLEOS !== "undefined" ? TABELA_NUCLEOS : "").map((r) => ({
      n: r[0], fam: r[1] || "", Ae: n(r[2]), le: n(r[3]), Ve: n(r[4]), MLT: n(r[5]),
      b: n(r[6]), h: n(r[7]), shape: /^rect/i.test(r[8] || "") ? "rect" : /^(oval|obl)/i.test(r[8] || "") ? "oval" : "round", Lx: n(r[9]), Ly: n(r[10]), Lz: n(r[11]), tA: n(r[12]), tB: n(r[13]), src: r[14] || "",
      ...(n(r[16]) > 0 ? { geo: { fam: r[1] || "", ...Object.fromEntries(GEO_CHAVES.map((k, i) => [k, n(r[15 + i])]).filter(([, v]) => v > 0)) } } : {}),
    })).filter((c) => c.n && c.Ae > 0 && c.le > 0 && c.Ve > 0 && c.b > 0 && c.h > 0 && c.MLT > 0);
  }
  // banco de materiais (MATERIAIS, em materiais.js)
  static materiais() {
    return (typeof MATERIAIS !== "undefined" ? MATERIAIS : []).map(Tabelas.material).filter(Boolean);
  }
  // registro de materiais.js (ou um material já no formato interno, como os salvos pela aba Tabelas)
  //  → { n, src, Bsat, mu, obs, nota, curvas?, P100, a, bt }; null se não dá para calcular perdas com ele
  static material(r) {
    if (!r) return null;
    const n = Tabelas.num, st = r.steinmetz || {}, c = r.curvas;
    const m = {
      n: String(r.nome ?? r.n ?? "").trim(), src: r.fonte ?? r.src ?? "", Bsat: n(r.Bsat), mu: n(r.mur ?? r.mu), obs: r.obs || "", nota: r.nota || "",
      P100: n(st.Pv100 ?? r.P100), a: n(st.alfa ?? r.a), bt: n(st.beta ?? r.bt),
    };
    if (c && Tabelas.curvasValidas(c.pv)) {
      m.curvas = { tref: n(c.tref) || 100, pv: c.pv.map((p) => p.map(Number)), temp: (c.temp || []).map((p) => p.map(Number)) };
    }
    return m.n && (m.curvas || (m.P100 > 0 && m.a > 0 && m.bt > 0)) ? m : null;
  }
  // pontos [f, B, Pv] com pelo menos 2 frequências de pelo menos 2 valores de B cada
  static curvasValidas(pv) {
    if (!Array.isArray(pv)) return false;
    const porF = new Map();
    pv.forEach((p) => { if (Array.isArray(p) && p[0] > 0 && p[1] > 0 && p[2] > 0) porF.set(+p[0], (porF.get(+p[0]) || 0) + 1); });
    return [...porF.values()].filter((k) => k >= 2).length >= 2;
  }
  static fios() {
    const n = Tabelas.num, W = { round: [], tiw: [], litz: [], foil: [] };
    Tabelas.ler(typeof TABELA_FIOS !== "undefined" ? TABELA_FIOS : "").forEach((r) => {
      const tipo = (r[0] || "").toLowerCase();
      const o = { nome: r[1], awg: n(r[2]), d: n(r[3]) * 1e-3, dout: n(r[4]) * 1e-3, n: Math.round(n(r[5])) || 1, src: r[6] || "" };
      if (!o.nome || !(o.d > 0) || (tipo !== "foil" && !(o.dout >= o.d))) return;
      if (tipo.startsWith("esm")) W.round.push(o);
      else if (tipo === "tiw") W.tiw.push(o);
      else if (tipo === "litz") W.litz.push(o);
      else if (tipo === "foil") W.foil.push(o);
    });
    return W;
  }
  // itens acrescentados pela aba Tabelas
  static extras(k) {
    try { const v = localStorage.getItem(k); const a = v ? JSON.parse(v) : []; return Array.isArray(a) ? a : []; } catch (e) { return []; }
  }
}

// ---- geometria do núcleo (colunas C a cov de nucleos.js, ou geo de um núcleo acrescentado) ----
// medidas, na ordem das colunas
const GEO_CHAVES = ["C", "D", "E", "F", "F2", "G", "A", "B", "Sv", "St", "cov"];
// famílias cuja janela e perna central o modelo em camadas sabe montar
const GEOMETRIA_FAMILIAS = ["E", "EFD", "ETD", "PQ", "RM", "ATQ"];
// geometria completa (mm, mm²): St, Sv e cov que faltarem saem das fórmulas do cabeçalho de nucleos.js
//  (contorno retangular A × C). null se a família não é conhecida ou falta medida da janela ou da perna
function completarGeometria(g0) {
  const fam = g0 && g0.fam;
  if (!GEOMETRIA_FAMILIAS.includes(fam)) return null;
  const n = (v) => (v === "" || v === null || v === undefined || !isFinite(+v) || +v <= 0 ? null : +v);
  const g = { fam };
  GEO_CHAVES.forEach((k) => (g[k] = n(g0[k])));
  const aberta = fam === "PQ" || fam === "RM" || fam === "ATQ";
  if (!(g.D && g.E && g.F && g.E > g.F)) return null;
  if (fam !== "RM" && fam !== "ATQ" && !g.C) return null;
  if (aberta && !g.G) return null;
  if (fam === "EFD" && !g.F2) return null;
  if (g.A && g.C && !g.St) g.St = g.A * g.C;
  if (g.A && g.B && g.C && !g.Sv) g.Sv = 2 * 2 * g.B * (g.A + g.C) - 2 * (aberta ? g.G : g.E) * 2 * g.D;
  if (!g.cov) g.cov = aberta ? 1 - (2 * Math.asin(Math.min(1, g.G / g.E))) / Math.PI : g.C ? (2 * g.C) / (2 * (g.F + g.C) + Math.PI * (g.E - g.F)) : null;
  return g;
}
// geometria de um núcleo (informada = núcleo acrescentado na aba Tabelas); null se não tem
function geometriaNucleo(core) {
  const g = core && core.geo && completarGeometria(core.geo);
  return g ? { ...g, informada: !!core.user } : null;
}

// bancos de dados usados por todo o programa
const DEF_CORES = Tabelas.nucleos().concat(Tabelas.extras("magd_add_cores").map((c) => ({ ...c, user: true })));
const DEF_MATS = Tabelas.materiais().concat(Tabelas.extras("magd_add_mats").map(Tabelas.material).filter(Boolean).map((m) => ({ ...m, user: true })));
const WIRES = Tabelas.fios();
Tabelas.extras("magd_add_fios").forEach((o) => { const L = WIRES[o.tipo]; if (L) L.push({ ...o, user: true }); });
