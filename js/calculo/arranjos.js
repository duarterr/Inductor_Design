// ===================================================================
//  Arranjos de intercalação: lista automática, leitura de arranjos digitados
//  e divisão das espiras pelas porções
//  Arranjo = [{ w: índice do enrolamento, k: fração (P/2 → k = 2), p?, x? }], do carretel para fora
//   k  = série: a porção leva N/k espiras; as porções do enrolamento ficam em série
//   x  = série ligada nos terminais (P/2*): cada parte é cortada e termina num pino do carretel,
//        em vez de o fio passar contínuo de uma porção para a outra (eletricamente igual)
//   p  = ramos em paralelo (P‖2, também P//2): o enrolamento vira p enrolamentos de N espiras cada,
//        em porções separadas, ligados em paralelo no mesmo par de pinos; cada um leva ~I/p
//  Um enrolamento é dividido em série (k, com ou sem x) ou em paralelo (p), não nos dois.
// ===================================================================
class Arranjos {
  // texto de uma porção, ex.: "P/2", "P/2*", "P‖2"
  rotuloPorcao(t, wind) { return wind[t.w].name + (t.k > 1 ? "/" + t.k : "") + (t.p > 1 ? "‖" + t.p : "") + (t.x ? "*" : ""); }
  // texto do arranjo, ex.: "P/2 · S · P/2"
  rotulo(arr, wind) { return arr.map((t) => this.rotuloPorcao(t, wind)).join(" · "); }
  // porção no formato canônico (só leva p e x quando valem)
  porcao(w, k = 1, p = 1, x = false) { const t = { w, k }; if (p > 1) t.p = p; if (x) t.x = true; return t; }

  // arranjos testados por padrão: P S, sanduíches (P/2 S P/2, S/2 P S/2…), intercalações mais finas;
  //  os enrolamentos auxiliares (A) ficam numa ponta. Sem secundário, só P (e P/2 A P/2 com auxiliar).
  //  ext = incluir também os ligados nos terminais do carretel: cada arranjo com série dividida
  //  ganha a versão cortada (P/2* S P/2*) e entram os sanduíches de ramos em paralelo (P‖2 S P‖2,
  //  S‖2 P S‖2). Ramos vizinhos (P‖2 P‖2 S) não entram: a corrente não se divide entre eles.
  automaticos(wind, ext = false) {
    const P = 0;
    const S = [], A = [];
    wind.forEach((w, i) => { if (i > 0) (w.role === "S" ? S : A).push(i); });
    const t = (w, k = 1) => this.porcao(w, k), Sg = (k) => S.map((i) => t(i, k)), Ag = A.map((i) => t(i));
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
    if (ext) {
      L.slice().forEach((a) => {
        const n = this.contagem(a, wind.length);
        if (n.some((c) => c > 1)) L.push(a.map((q) => (n[q.w] > 1 ? this.porcao(q.w, q.k, 1, true) : q)));
      });
      if (S.length) {
        const pr = (w) => this.porcao(w, 1, 2), Sp = S.map(pr);
        L.push([pr(P), ...Sg(1), pr(P), ...Ag]);
        L.push([...Sp, t(P), ...Sp, ...Ag]);
      }
    }
    const seen = new Set(), out = [];
    L.forEach((a) => { const k = JSON.stringify(a); if (!seen.has(k)) { seen.add(k); out.push({ arr: a, label: this.rotulo(a, wind) }); } });
    return out;
  }

  // nº de porções de cada enrolamento
  contagem(arr, W) { const n = new Array(W).fill(0); arr.forEach((t) => n[t.w]++); return n; }
  // ramos em paralelo de cada enrolamento (1 = não dividido em paralelo)
  ramos(arr, W) { const p = new Array(W).fill(1); arr.forEach((t) => { if (t.p > 1) p[t.w] = t.p; }); return p; }
  // enrolamentos com as porções ligadas pelos pinos (série cortada ou ramos em paralelo)
  ligadoNosPinos(arr, w) { return arr.some((t) => t.w === w && (t.x || t.p > 1)); }
  // chave do arranjo sem as marcas de ligação nos terminais: série cortada e contínua dão o mesmo
  //  resultado elétrico (o otimizador calcula uma vez e copia)
  chaveEletrica(arr) { return arr.map((t) => t.w + "/" + t.k + "‖" + (t.p || 1)).join(" "); }

  // "P/2 S Aux P/2" → arranjo; null se inválido ou se faltar algum enrolamento
  //  P/2* = parte cortada, ligada nos pinos; P‖2 ou P//2 = um de 2 ramos em paralelo
  interpretar(str, wind) {
    const toks = str.split(/[\s|,;·–-]+/).filter(Boolean), arr = [];
    for (const tk of toks) {
      const m = tk.match(/^(.+?)(?:\/(\d+))?(?:(?:‖|\/\/)(\d+))?(\*)?$/);
      if (!m) return null;
      const i = wind.findIndex((w) => w.name.toLowerCase() === m[1].toLowerCase());
      if (i < 0) return null;
      const k = m[2] ? +m[2] : 1, p = m[3] ? +m[3] : 1;
      if (k < 1 || p < 1 || (k > 1 && p > 1) || (p > 1 && m[4])) return null;
      arr.push(this.porcao(i, k, p, !!m[4]));
    }
    for (let i = 0; i < wind.length; i++) {
      const ti = arr.filter((t) => t.w === i);
      if (!ti.length) return null;
      // paralelo: todas as porções do enrolamento são ramos, e são exatamente p
      const p = ti[0].p || 1;
      if (ti.some((t) => (t.p || 1) !== p) || (p > 1 && ti.length !== p)) return null;
      // série cortada vale para o enrolamento todo (marca em todas as partes)
      if (ti.some((t) => t.x)) ti.forEach((t) => (t.x = true));
      if (ti.length === 1) delete ti[0].x;
    }
    return arr.length ? arr : null;
  }

  // espiras de cada porção: N/k em cada uma, o resto na última porção do enrolamento;
  //  ramos em paralelo levam N espiras cada
  dividirEspiras(arr, N) {
    const out = arr.map((t) => { const o = { w: t.w, k: t.k, T: 0 }; if (t.p > 1) o.p = t.p; if (t.x) o.x = true; return o; });
    for (let w = 0; w < N.length; w++) {
      const idx = [];
      out.forEach((t, i) => { if (t.w === w) idx.push(i); });
      if (!idx.length) return null;
      if (out[idx[0]].p > 1) { idx.forEach((i) => (out[i].T = N[w])); continue; }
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
