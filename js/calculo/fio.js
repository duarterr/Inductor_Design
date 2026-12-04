// ===================================================================
//  Fios: geometria de cada tipo (esmaltado, TIW, litz, folha) e candidatos do otimizador
//  Dados da tabela fios.js; fora dela, fórmula AWG + esmalte grau 2 aproximado.
// ===================================================================
class ConstrutorFio {
  // diâmetro do cobre (m) pelo AWG
  diametroAWG(a) { return 0.127e-3 * Math.pow(92, (36 - a) / 39); }
  // espessura aproximada do esmalte grau 2 (soma no diâmetro, m)
  esmalte(d) { return 0.02e-3 + 0.045 * d; }

  // round: p.awg · tiw: p.nome (ou p.d em m) · litz: p.nome (ou p.strands + p.awg) · foil: p.t
  //  C (construção) só é usado na folha (isolação entre voltas)
  criar(kind, p, C) {
    const w = { kind, awg: p.awg, npar: Math.max(1, Math.round(p.npar || 1)), strands: p.strands || 1, t: p.t || 0 };
    if (kind === "round" || kind === "tiw") {
      let row = null, d, dout;
      if (kind === "round") {
        row = WIRES.round.find((r) => r.awg === +p.awg);
        d = row ? row.d : this.diametroAWG(p.awg); dout = row ? row.dout : d + this.esmalte(d);
        w.label = (w.npar > 1 ? w.npar + "×" : "") + "AWG" + p.awg;
      } else {
        row = p.nome ? WIRES.tiw.find((r) => r.nome === p.nome) : null;
        if (!row && p.d) row = WIRES.tiw.reduce((b, r) => (!b || Math.abs(r.d - p.d) < Math.abs(b.d - p.d) ? r : b), null);
        d = row ? row.d : p.d || 0.4e-3; dout = row ? row.dout : d + 0.2e-3;
        w.awg = Math.round(36 - (39 * Math.log(d / 0.127e-3)) / Math.log(92));
        w.label = (w.npar > 1 ? w.npar + "×" : "") + "TIW " + (d * 1e3).toFixed(2).replace(".", I18N.dec());
      }
      w.nome = row ? row.nome : w.label;
      w.dcu = d;
      w.dout = dout;
      w.wax = w.npar * w.dout;          // largura axial ocupada por uma espira
      w.rad = w.dout;                   // altura radial de uma camada
      w.Acu = (w.npar * Math.PI * d * d) / 4;
      w.heq = d * Math.sqrt(Math.PI / 4); // altura equivalente (fio quadrado) para Dowell
      w.waxcu = w.npar * d;
      w.ksub = 1;                       // subcamadas de Dowell por camada
    } else if (kind === "litz") {
      const row = p.nome ? WIRES.litz.find((r) => r.nome === p.nome) : WIRES.litz.find((r) => r.n === +p.strands && r.awg === +p.awg);
      const n = row ? row.n : Math.max(1, Math.round(p.strands || 20)), awg = row ? row.awg : p.awg || 38;
      const ds = row ? row.d : this.diametroAWG(awg);
      const db = row ? row.dout : 1.25 * Math.sqrt(n) * (ds + this.esmalte(ds)) + 0.1e-3;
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
      const row = WIRES.foil.find((r) => Math.abs(r.d - p.t) < 1e-8);
      w.nome = row ? row.nome : "Folha " + (p.t * 1e3).toFixed(2) + " mm";
      w.label = w.nome;
    }
    return w;
  }

  // AWGs de esmaltado que a busca pode usar: os da tabela de fios dentro da faixa AWG mín.–máx. e, se
  //  houver lista de AWGs disponíveis (opt.awgs, não vazia), só os que também estão nela (interseção)
  awgsPermitidos(O) {
    const lista = Array.isArray(O.awgs) && O.awgs.length ? new Set(O.awgs.map(Number)) : null;
    return WIRES.round.map((r) => r.awg).filter((a) => isFinite(a) && a >= O.awgMin && a <= O.awgMax && (!lista || lista.has(a)));
  }
  // fios que o otimizador pode usar num enrolamento (atendem J; folha sempre entra)
  candidatos(wd, Irms, ctx) {
    const O = ctx.opt, C = ctx.cons, list = [], Areq = Irms / (ctx.tgt.J * 1e6);
    const add = (w) => { if (w.kind === "foil" || w.Acu >= Areq * 0.9995) list.push(w); };
    const awgs = this.awgsPermitidos(O), awgOk = new Set(awgs), temLista = Array.isArray(O.awgs) && O.awgs.length > 0;
    // TIW: na faixa de diâmetro do esmaltado permitido. Com lista, vai do menor ao maior AWG que sobra
    //  dela (a lista não abre buracos no TIW, que não tem AWG); sem lista, AWG mín.–máx. como antes
    const aMin = temLista && awgs.length ? Math.min(...awgs) : O.awgMin, aMax = temLista && awgs.length ? Math.max(...awgs) : O.awgMax;
    const dmin = this.diametroAWG(aMax) * 0.98, dmax = this.diametroAWG(aMin) * 1.02;
    for (let np = 1; np <= O.npMax; np++) {
      if (wd.allow.E) WIRES.round.forEach((r) => { if (awgOk.has(r.awg)) add(this.criar("round", { awg: r.awg, npar: np }, C)); });
      if (wd.allow.T) WIRES.tiw.forEach((r) => { if (r.d >= dmin && r.d <= dmax) add(this.criar("tiw", { nome: r.nome, npar: np }, C)); });
    }
    if (wd.allow.L) WIRES.litz.forEach((r) => { if ((O.litzSel || []).includes(r.nome)) for (let np = 1; np <= 2; np++) add(this.criar("litz", { nome: r.nome, npar: np }, C)); });
    if (wd.allow.F) O.foils.forEach((t) => add(this.criar("foil", { t }, C)));
    return list;
  }
}
