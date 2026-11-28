// ===================================================================
//  Arranjos de intercalação: lista automática, leitura de arranjos digitados
//  e divisão das espiras pelas porções
//  Arranjo = [{ w: índice do enrolamento, k: fração (P/2 → k = 2) }], do carretel para fora
// ===================================================================
class Arranjos {
  // texto do arranjo, ex.: "P/2 · S · P/2"
  rotulo(arr, wind) { return arr.map((t) => wind[t.w].name + (t.k > 1 ? "/" + t.k : "")).join(" · "); }

  // arranjos testados por padrão: P S, sanduíches (P/2 S P/2, S/2 P S/2…), intercalações mais finas;
  //  os enrolamentos auxiliares (A) ficam numa ponta. Sem secundário, só P (e P/2 A P/2 com auxiliar).
  automaticos(wind) {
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
    L.forEach((a) => { const k = JSON.stringify(a); if (!seen.has(k)) { seen.add(k); out.push({ arr: a, label: this.rotulo(a, wind) }); } });
    return out;
  }

  // "P/2 S Aux P/2" → arranjo; null se inválido ou se faltar algum enrolamento
  interpretar(str, wind) {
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

  // espiras de cada porção: N/k em cada uma, o resto na última porção do enrolamento
  dividirEspiras(arr, N) {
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
}
