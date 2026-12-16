// ---------- relatório de produção
// exportar: monta e baixa o PDF do projeto selecionado
function exportPDF() {
  const R = S.cur;
  if (!R || !R.pcs) { status(_t("Calcule e escolha um projeto antes de exportar.")); return; }
  if (!R.ok && !confirm(_t("Este projeto está marcado como inviável (") + R.reasons.join("; ") + _t("). Exportar assim mesmo?"))) return;
  const { bytes, fname } = montaRelatorio(R);
  const url = URL.createObjectURL(new Blob([bytes], { type: "application/pdf" }));
  const a = document.createElement("a");
  a.href = url; a.download = fname; document.body.append(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 4000);
  status(_t("Relatório exportado: {0}", [fname]));
}
// monta o PDF do projeto R (usado no exportar e na prévia): { bytes, fname, pages }
function montaRelatorio(R) {
  const ctx = S.ctx, W = ctx.wind, C = ctx.cons, core = R.core, T = ctx.tgt;
  const pdf = new PdfDoc(), M = 14, CW = 210 - 2 * M, YMAX = 297 - 15;
  const pname = ((S.info && S.info.nome) || "").trim();
  const date = new Date().toLocaleDateString(I18N.locale());
  const beff = core.b * 1e-3 - 2 * C.margin;
  const lens = MODELOS.comprimento.porPasso(R, C);
  const kT = MODELOS.cobre.fator20(isFinite(R.T) ? R.T : ctx.op.T); // Rdc está na temperatura de operação do 1D
  const ID = identity(), INF = S.info || {};
  const BR = ID.c1, ACC = ID.c2, INK = "#1c2127", MUT = "#626a78", LINE = mixHex(BR, "#ffffff", 0.82);
  const HEAD = mixHex(BR, "#ffffff", 0.88), HTXT = lum(ACC) > 0.55 ? mixHex(ACC, "#000000", 0.35) : ACC;
  const logo = ID.logoJpg ? pdf.addJpeg(ID.logoJpg, ID.logoW, ID.logoH, ID.logoA, ID.logoAz) : null;
  const code = (INF.codigo || "").trim(), rev = (INF.rev || "").trim();
  let y = 0;
  // página nova com a faixa do cabeçalho (logo, título e instituição)
  const newPage = () => {
    pdf.page();
    pdf.rect(0, 0, 210, 20, { fill: BR });
    pdf.rect(0, 20, 210, 1.2, { fill: ACC });
    let tx = M;
    if (logo) {
      const lh = 12, lw = Math.min(36, lh * ID.logoW / ID.logoH);
      if (ID.logoBox) pdf.rect(M - 1.5, 4 - 1.5, lw + 3, lh + 3, { fill: "#ffffff" });
      pdf.image(logo, M, 4, lw, lh);
      tx = M + lw + 6;
    }
    const ttl = _t("Relatório de produção – Transformador / Indutor");
    let ts = 13;
    while (ts > 8.5 && tx + pdf.tw(ttl, ts, true) > 210 - M) ts -= 0.25;
    pdf.text(tx, 9, ttl, { size: ts, bold: true, color: "#ffffff" });
    pdf.text(tx, 14.6, ID.org || "", { size: 8.5, color: mixHex(ACC, "#ffffff", 0.45) });
    y = 27;
  };
  // garante h mm livres na página; senão começa outra
  const need = (h) => { if (y + h > YMAX) newPage(); };
  // título de seção, com filete de destaque
  const h2 = (t) => { need(26); y += 2; pdf.rect(M, y, 1.4, 5.6, { fill: ACC }); pdf.text(M + 3.4, y + 4.3, t, { size: 11, bold: true, color: BR }); pdf.line(M, y + 6.6, M + CW, y + 6.6, { stroke: mixHex(BR, "#ffffff", 0.7), lw: 0.25 }); y += 10; };
  // parágrafo com quebra de linha automática
  const para = (t, o = {}) => { const sz = o.size || 8.5; pdf.wrap(t, CW, sz, o.bold).forEach((l) => { need(sz * 0.45); pdf.text(M, y + sz * 0.35, l, { size: sz, color: o.color || INK, bold: o.bold }); y += sz * 0.45; }); y += 1; };
  // tabela: cols = [{t, w, al}], rows = [[...]]; células podem ser {v, bold, color, fill}
  const table = (cols, rows, o = {}) => {
    const sz = o.size || 8, lh = sz * 0.41, pad = 1.0, dc = o.dotCol || 0;
    const xs = []; let xx = M; cols.forEach((c) => { xs.push(xx); xx += c.w; });
    const head = () => {
      const hl = cols.map((c) => pdf.wrap(c.t, c.w - 2 * pad, sz, true));
      const hh = Math.max(...hl.map((l) => l.length)) * lh + 2 * pad;
      need(hh + lh + 2 * pad);
      pdf.rect(M, y, CW, hh, { fill: HEAD });
      hl.forEach((ls, j) => ls.forEach((l, k) => pdf.text(cols[j].al === "r" ? xs[j] + cols[j].w - pad : cols[j].al === "c" ? xs[j] + cols[j].w / 2 : xs[j] + pad, y + pad + (k + 0.8) * lh, l, { size: sz, bold: true, color: BR, align: cols[j].al === "r" ? "right" : cols[j].al === "c" ? "center" : "left" })));
      y += hh;
    };
    head();
    rows.forEach((r) => {
      const cells = r.map((c) => (c !== null && typeof c === "object" ? c : { v: c }));
      const ls = cells.map((c, j) => pdf.wrap(c.v === undefined || c.v === null ? "" : String(c.v), cols[j].w - 2 * pad - (r._dot && j === dc ? 3.4 : 0), sz, !!c.bold));
      const rh = Math.max(o.minH || 0, Math.max(...ls.map((l) => l.length)) * lh + 2 * pad);
      if (y + rh > YMAX) { newPage(); head(); }
      cells.forEach((c, j) => { if (c.fill) pdf.rect(xs[j], y, cols[j].w, rh, { fill: c.fill }); });
      ls.forEach((l, j) => l.forEach((t, k) => {
        const al = cols[j].al, x = al === "r" ? xs[j] + cols[j].w - pad : al === "c" ? xs[j] + cols[j].w / 2 : xs[j] + pad + (r._dot && j === dc ? 3.4 : 0);
        pdf.text(x, y + pad + (k + 0.8) * lh, t, { size: sz, bold: !!cells[j].bold, color: cells[j].color || INK, align: al === "r" ? "right" : al === "c" ? "center" : "left" });
      }));
      if (r._dot) pdf.circle(xs[dc] + pad + 1.1, y + pad + 0.55 * lh, 1.1, { fill: r._dot });
      pdf.line(M, y + rh, M + CW, y + rh, { stroke: LINE, lw: 0.15 });
      y += rh;
    });
    y += 3;
  };
  // pares rótulo/valor em duas colunas; valor que não cabe ao lado do rótulo quebra em linhas
  //  (alinhadas à direita; abaixo do rótulo quando sobra pouco espaço ao lado dele)
  const kv = (pairs) => {
    const half = Math.ceil(pairs.length / 2), cw = CW / 2, sz = 8.3, lh = 4.4, lhv = 3.6, vmin = 7.2;
    const lay = pairs.map(([a, b]) => {
      b = String(b);
      const wv = cw - 4 - pdf.tw(a, sz) - 2;
      let vs = sz;
      while (vs > vmin && pdf.tw(b, vs, true) > wv) vs -= 0.2;
      if (pdf.tw(b, vs, true) <= wv) return { a, ls: [b], vs, abaixo: false, n: 1 };
      const abaixo = wv < cw * 0.45, ls = pdf.wrap(b, abaixo ? cw - 4 : wv, vmin, true);
      return { a, ls, vs: vmin, abaixo, n: ls.length + (abaixo ? 1 : 0) };
    });
    const alt = (p) => lh + (p.n - 1) * lhv, col = [lay.slice(0, half), lay.slice(half)];
    need(Math.max(...col.map((ps) => ps.reduce((s, p) => s + alt(p), 0))) + 2);
    let ymax = y;
    col.forEach((ps, c) => {
      const x = M + c * cw;
      let yy = y;
      ps.forEach((p) => {
        pdf.text(x, yy + 3.2, p.a, { size: sz, color: MUT });
        p.ls.forEach((l, k) => pdf.text(x + cw - 4, yy + 3.2 + (p.abaixo ? k + 1 : k) * lhv, l, { size: p.vs, bold: true, align: "right" }));
        yy += alt(p);
        pdf.line(x, yy, x + cw - 4, yy, { stroke: mixHex(BR, "#ffffff", 0.9), lw: 0.12 });
      });
      ymax = Math.max(ymax, yy);
    });
    y = ymax + 4;
  };

  // ---------------- página 1
  newPage();
  // carimbo: campos vazios ficam em branco para preencher à mão
  const cells = [
    [_t("Projeto"), pname], [_t("Cliente / aplicação"), INF.cliente], [_t("Código do item"), code], [_t("Revisão"), rev],
    [_t("Projetista"), INF.projetista], [_t("E-mail / contato"), INF.email], [_t("Emissão"), date], [_t("Núcleo / espiras"), `${core.n} · ${R.d.N.join(":")}`],
  ];
  const cw4 = [CW * 0.3, CW * 0.3, CW * 0.22, CW * 0.18], rh4 = 10.5;
  pdf.rect(M, y, CW, rh4 * 2, { stroke: mixHex(BR, "#ffffff", 0.45), lw: 0.35 });
  cells.forEach(([lab, val], i) => {
    const r = Math.floor(i / 4), c = i % 4, x = M + cw4.slice(0, c).reduce((a, b) => a + b, 0), yy = y + r * rh4;
    if (c > 0) pdf.line(x, yy, x, yy + rh4, { stroke: mixHex(BR, "#ffffff", 0.7), lw: 0.2 });
    if (r > 0 && c === 0) pdf.line(M, yy, M + CW, yy, { stroke: mixHex(BR, "#ffffff", 0.7), lw: 0.2 });
    pdf.text(x + 1.8, yy + 3.4, lab.toUpperCase(), { size: 6.3, color: MUT });
    const v = String(val || "").trim();
    if (v) {
      let vs = 9.5, t = v;
      while (vs > 6.5 && pdf.tw(t, vs, true) > cw4[c] - 3.6) vs -= 0.25;
      while (t.length > 1 && pdf.tw(t, vs, true) > cw4[c] - 3.6) t = t.slice(0, -2) + "…";
      pdf.text(x + 1.8, yy + 8.3, t, { size: vs, bold: true, color: INK });
    }
  });
  y += rh4 * 2 + 3;
  if ((INF.obs || "").trim()) para(_t("Observações: ") + INF.obs.trim(), { size: 8.2 });
  if (!R.ok) para(_t("ATENÇÃO: projeto inviável pelos critérios de projeto — ") + R.reasons.join("; ") + ".", { color: "#b91c1c", bold: true });

  // modelo em camadas do projeto (guardado em R.m2d; calculado aqui se ainda não foi)
  let m2 = null;
  try { m2 = R.pcs ? MODELOS.modelo2d.calcular(R, ctx) : null; } catch (e) { m2 = null; }
  h2(_t("1. Núcleo, entreferro e ponto de operação"));
  const g = R.ce.gap;
  kv([
    [_t("Núcleo / material"), `${core.n} / ${R.mat.n}`],
    [_t("Indutância (enr. {0})", [W[0].name]), MODELOS.nucleo.semEntreferro(ctx) ? _t("≈ {0} µH (núcleo sem entreferro)", [fx(g.AL * R.d.N[0] * R.d.N[0] * 1e-3, 0)]) : _t("{0} µH a 10 kHz", [fx(ctx.op.L * 1e6, 1)])],
    [_t("AL resultante"), `${fx(g.AL, 0)} ${_t("nH/esp²")}`],
    [_t("Entreferro (perna central)"), _t("{0} mm (sem espraiamento {1})", [fx(g.lg * 1e3, 2), fx(g.lg0 * 1e3, 2)])],
    ["Ae · le · Ve", _t("{0} mm² · {1} mm · {2} mm³", [fx(core.Ae, 0), fx(core.le, 1), fx(core.Ve, 0)])],
    [_t("Carretel útil (larg. × alt.)"), _t("{0} × {1} mm, margem {2} mm", [fx(core.b, 1), fx(core.h, 2), fx(C.margin * 1e3, 1)])],
    [_t("Frequência / T ambiente / T de operação"), _t("{0} kHz / {1} / {2} °C", [fx(ctx.op.f / 1e3, 1), fx(ctx.op.Tamb, 0), fx(ctx.op.Tamb + R.dT, 0)])],
    [_t("Modelo de perdas no núcleo"), R.ce.lossModel],
    ["Bpk / ΔB", _t("{0} T / {1} T (limite {2} T)", [fx(R.ce.Bpk, 3), fx(R.ce.dB, 3), fx(T.Bmax, 2)])],
    [_t("Perdas: cobre + núcleo"), `${fx(R.Pcu, 2)} + ${fx(R.Pcore, 2)} = ${fx(R.Ptot, 2)} W`],
    [_t("Elevação de temperatura"), _t("{0} °C (estimada)", [fx(R.dT, 0)])],
    [_t("Dispersão estimada"), isFinite(R.Llk) ? _t("{0} µH ({1}% de L)", [fx(R.Llk * 1e6, 2), fx(R.LlkPct, 2)]) : "—"],
  ].concat(m2 && m2.cap ? [[W.length > 1 ? _t("Capacitância equivalente (2D)") : _t("Capacitância (modelo 2D)"), _t("{0} pF (detalhes na seção 8)", [fx((W.length > 1 ? m2.cap.Ceq : m2.cap.C[0]) * 1e12, 1)])]] : []).concat([
    [_t("Altura ocupada"), _t("{0} de {1} mm ({2}%)", [fx(R.build * 1e3, 2), fx(core.h, 2), fx(R.fill * 100, 0)])],
    [_t("Ocupação (X × Y × Z)"), _t("{0} × {1} × {2} mm, {3} cm²{4}", [fx(R.fp.x, 1), fx(R.fp.y, 1), fx(R.fp.z, 1), fx(R.Afp / 100, 1), R.fp.estimado || R.fp.zEstimado ? " (estimada)" : ""])],
  ]).concat(ctx.opt.awgs && ctx.opt.awgs.length ? [[_t("AWGs disponíveis (busca)"), formataAWGs(ctx.opt.awgs)]] : []));

  h2(_t("2. Corte da janela"));
  need(75);
  const hs = svgToPdf(pdf, drawSection(R), M, y, CW);
  y += hs + 2;
  R.toks.forEach((t, i) => {
    const pc = R.pcs[i];
    const ls = pdf.wrap(_t("{0}. {1}: {2} esp. de {3}{4} em {5} camada(s) [{6}], máx. {7}/camada", [i + 1, partName(R, i), t.T, pc.wire.label, pc.wire.npar > 1 ? _t(" ({0} fios juntos)", [pc.wire.npar]) : "", pc.layers.length, pc.layers.join(" + "), pc.tpl]), CW - 4, 8);
    need(ls.length * 3.6 + 0.6);
    pdf.circle(M + 1.3, y + 1.7, 1.2, { fill: COLORS[t.w % COLORS.length] });
    ls.forEach((l, k) => pdf.text(M + 4, y + 2.8 + k * 3.6, l, { size: 8 }));
    y += ls.length * 3.6 + 0.6;
  });
  y += 2;

  h2(_t("3. Enrolamentos"));
  table([
    { t: _t("Enrolamento"), w: 26 }, { t: "N", w: 12, al: "r" }, { t: _t("Fio"), w: 40 }, { t: "Irms (A)", w: 18, al: "r" }, { t: "J (A/mm²)", w: 18, al: "r" },
    { t: _t("Rcc a 20 °C (mΩ)"), w: 24, al: "r" }, { t: _t("Fr (CA/CC)"), w: 18, al: "r" }, { t: "Pcu (mW)", w: CW - 156, al: "r" },
  ], W.map((w, i) => { const r = [{ v: w.name, bold: true }, R.d.N[i], R.d.wires[i].label, fx(R.ws.sp[i].Irms, 3), fx(R.J[i], 2), fx(R.Rdc[i] * kT * 1e3, 0), fx(R.Fr[i], 2), fx(R.Pw[i] * 1e3, 0)]; r._dot = COLORS[i % COLORS.length]; return r; }));

  // ---------------- página 2: produção
  newPage();
  h2(_t("4. Esquema elétrico"));
  { const svg = diagramSVG(R), vb = svg.match(/viewBox="0 0 ([\d.]+) ([\d.]+)"/), wd = 100, hd = vb ? (wd * +vb[2]) / +vb[1] : 40; need(hd + 4); svgToPdf(pdf, svg, M + (CW - wd) / 2, y, wd); y += hd + 3; }
  h2(_t("5. Sequência de bobinagem (do carretel para fora)"));
  table([
    { t: _t("Passo"), w: 10, al: "c" }, { t: _t("Enrolamento"), w: 27 }, { t: _t("Fio (fios juntos)"), w: 26 }, { t: _t("Espiras"), w: 12, al: "r" }, { t: _t("Espiras por camada"), w: 22 },
    { t: _t("Pinos (início – fim)"), w: 18, al: "c" }, { t: _t("Espira média (mm)"), w: 16, al: "r" }, { t: _t("Compr. por fio (m)"), w: 16, al: "r" }, { t: _t("Depois do passo"), w: CW - 147 },
  ], R.toks.map((t, i) => {
    const pc = R.pcs[i], L = lens[i];
    const lay = pc.layers.join(" + ") + (C.fill === "even" && pc.layers.some((x) => x < pc.tpl) ? _t(" (espaçadas)") : "");
    const after = i < R.toks.length - 1 ? (C.ntape > 0 ? _t("fita {0} × {1} mm", [C.ntape, fx(C.ttape * 1e3, 2)]) : "—") : C.nout > 0 ? _t("fita {0} × {1} mm (acabamento)", [C.nout, fx(C.ttape * 1e3, 2)]) : "—";
    const r = [{ v: String(i + 1), bold: true }, { v: partName(R, i), bold: true }, pc.wire.label, t.T, lay, pinosPasso(R, i).cell || "—", fx(L.Mavg * 1e3, 1), fx(L.len, 2), after];
    r._dot = COLORS[t.w % COLORS.length];
    return r;
  }), { size: 7.8, dotCol: 1 });
  para(_t("Comece cada enrolamento pelo início (ponto • no esquema; pino de início, se informado) e mantenha o mesmo sentido de bobinagem em todos os passos. Partes do mesmo enrolamento ficam em série, no mesmo sentido: podem ser feitas com um único pedaço contínuo (some os comprimentos) ou terminadas em pinos e ligadas na placa. Fios em paralelo (n×) são enrolados juntos, lado a lado, sem cruzar. “Espaçadas”: camada incompleta, com as espiras distribuídas por toda a largura."), { size: 8, color: "#2e3a4f" });
  const ex = pinosExtras(R);
  if (ex.length) para(_t("PINOS EXTRAS (série cortada): cada parte termina num pino livre do carretel, onde começa a parte seguinte, no mesmo sentido.") + " " + ex.map((e) => e.txt).join("; ") + ".", { size: 8, color: "#2e3a4f" });
  if (R.toks.some((t) => t.p > 1)) para(_t("Ramos em paralelo: mesmas espiras e mesmo sentido, todos do pino de início ao pino de fim do enrolamento."), { size: 8, color: "#2e3a4f" });

  h2(_t("6. Materiais"));
  const mats = new Map();
  R.toks.forEach((t, i) => {
    const pc = R.pcs[i], ws = wireSpec(pc.wire, beff), L = lens[i];
    const cut = (L.len + 2 * EXP_CFG.lead) * (1 + EXP_CFG.folga);
    const m = mats.get(ws.key) || { name: ws.name, unit: ws.unit, wound: 0, cut: 0, pieces: [] };
    m.wound += L.len * ws.per; m.cut += cut * ws.per;
    m.pieces.push(_t("{0} × {1} m (passo {2})", [ws.per, fx(cut, 2), i + 1]));
    mats.set(ws.key, m);
  });
  const tapeLen = MODELOS.comprimento.fita(R, C);
  const mrows = [
    [{ v: _t("Núcleo"), bold: true }, _t("{0}, material {1} — 1 par; entreferro na perna central ≈ {2} mm (ou AL ≈ {3} nH/esp²)", [core.n, R.mat.n, fx(g.lg * 1e3, 2), fx(g.AL, 0)]), _t("1 par")],
    [{ v: _t("Carretel"), bold: true }, _t("Carretel {0} — largura útil {1} mm, altura útil {2} mm", [core.n, fx(core.b, 1), fx(core.h, 2)]), "1"],
  ];
  mats.forEach((m) => mrows.push([{ v: _t("Fio"), bold: true }, _t("{0} — enrolado {1} m; pedaços: {2}", [m.name, fx(m.wound, 2), m.pieces.join("; ")]), { v: `${fx(m.cut, 2)} m`, bold: true }]));
  if (C.ntape + C.nout > 0) mrows.push([{ v: _t("Fita"), bold: true }, _t("Fita isolante (poliéster), largura {0} mm, {1} mm de espessura — {2} volta(s) entre passos e {3} de acabamento", [fx(core.b, 1), fx(C.ttape * 1e3, 2), C.ntape, C.nout]), { v: `${fx(tapeLen * 1.2 * 1e3, 0)} mm`, bold: true }]);
  table([{ t: _t("Item"), w: 20 }, { t: _t("Especificação"), w: CW - 48 }, { t: _t("Separar"), w: 28, al: "r" }], mrows);
  para(_t("Comprimentos calculados camada a camada: cada espira contorna o tubo do carretel (medidas do datasheet) à altura do centro da sua camada, então as camadas internas são mais curtas que as externas. \"Separar\" inclui {0} mm de terminal em cada ponta e {1}% de folga; a fita inclui 20% de sobreposição.", [fx(EXP_CFG.lead * 1e3, 0), fx(EXP_CFG.folga * 100, 0)]), { size: 7.8, color: MUT });

  secoesExtras(R, ctx, m2, { pdf, M, CW, newPage, h2, para, table, kv, need, sety: (v) => (y = v), gety: () => y, MUT });
  if (R.flags.length) { h2(_t("Observações do cálculo")); para([...new Set(R.flags)].join(" · "), { size: 7.8 }); }
  // rodapé
  const n = pdf.pages.length;
  pdf.pages.forEach((p, i) => {
    pdf.cur = p;
    pdf.rect(M, 285.6, CW, 0.5, { fill: ACC });
    pdf.text(M, 289.6, [ID.org, ID.unit].filter(Boolean).join(" · "), { size: 6.8, color: BR, bold: true });
    pdf.text(M, 293, ID.contact || "", { size: 6.5, color: MUT });
    pdf.text(210 - M, 289.6, _t("página {0} de {1}", [i + 1, n]), { size: 7.5, bold: true, color: BR, align: "right" });
    if (code || rev) pdf.text(210 - M, 293, `${code}${rev ? " rev. " + rev : ""}`, { size: 6.5, color: MUT, align: "right" });
  });

  // nome do arquivo: Producao_<código>_<projeto>_rev<rev>_<núcleo>_<espiras>.pdf
  const bytes = pdf.save();
  const fname = _t("Producao_{0}{1}_{2}_{3}.pdf", [((code ? code + "_" : "") + (pname || "trafo")).replace(/[^\w\-]+/g, "_"), rev ? "_rev" + rev.replace(/[^\w\-]+/g, "") : "", core.n.replace(/[^\w\-]+/g, "-"), R.d.N.join("-")]);
  return { bytes, fname, pages: n };
}

// seções 7 a 9 do relatório (depois da produção): correntes, modelo em camadas e geometria do núcleo.
//  o = funções de desenho do montaRelatorio (h2, para, table, kv, need) e acesso à posição y
function secoesExtras(R, ctx, m, o) {
  const W = ctx.wind, N = R.d.N, { pdf, M, CW, h2, para, table, kv, need, MUT } = o;
  const uH = (v) => (isFinite(v) ? fx(v * 1e6, 2) : "—"), pF = (c) => (isFinite(c) ? fx(c * 1e12, 1) : "—");
  const nota = (t) => para(t, { size: 7.6, color: MUT });
  const v1 = R.v1d || R;
  o.newPage();

  // ---- 7. correntes de cada enrolamento (forma deduzida de Ipk e Irms)
  h2(_t("7. Correntes"));
  table([
    { t: _t("Enrolamento"), w: 26 }, { t: "N", w: 12, al: "r" }, { t: _t("Forma"), w: 38 }, { t: "Ipk (A)", w: 20, al: "r" }, { t: "Irms (A)", w: 20, al: "r" },
    { t: _t("Icc (A)"), w: 20, al: "r" }, { t: _t("Condução (%)"), w: 22, al: "r" }, { t: "J (A/mm²)", w: CW - 158, al: "r" },
  ], W.map((w, i) => {
    const sp = R.ws.sp[i], wv = sp.wv || {};
    const r = [{ v: w.name, bold: true }, N[i], (FORMAS_CORRENTE[w.forma] || w.forma || "—"), fx(sp.Ipk, 3), fx(sp.Irms, 3), isFinite(sp.Idc) ? fx(sp.Idc, 3) : "—", isFinite(wv.d) ? fx(wv.d * 100, 0) : "—", fx(R.J[i], 2)];
    r._dot = COLORS[i % COLORS.length];
    return r;
  }));
  nota(_t("Forma de onda deduzida de Ipk e Irms de cada enrolamento, em {0} kHz; as perdas no cobre somam os {1} primeiros harmônicos.", [fx(ctx.op.f / 1e3, 1), ctx.spec[0].Ih.length - 1]));

  // ---- 8. modelo em camadas
  if (m) {
    h2(_t("8. Modelo em camadas (2D)"));
    const r1 = [[_t("Geometria da janela"), m.geo.estimada ? _t("estimada pelo carretel") : _t("medidas do datasheet")]];
    if (m.lg > 0) {
      r1.push([_t("Entreferro (2D)"), fx(m.lg * 1e3, 3) + " mm"], [_t("Entreferro (1D, busca)"), fx(m.lgEmp * 1e3, 3) + " mm"]);
      r1.push([_t("L com o entreferro 1D"), _t("{0} µH (alvo {1} µH)", [uH(m.L11emp), fx(ctx.op.L * 1e6, 1)])]);
    }
    if (isFinite(m.Llk)) r1.push([_t("Dispersão vista de {0}", [W[0].name]), _t("{0} µH (1D: {1} µH)", [uH(m.Llk), uH(v1.Llk)])]);
    // um enrolamento: L e C própria cabem nos pares; as matrizes só com dois ou mais
    if (W.length === 1) {
      r1.push([_t("Indutância (2D)"), uH(m.L[0][0]) + " µH"]);
      if (m.cap) r1.push([_t("Capacitância própria"), pF(m.cap.C[0]) + " pF"]);
    }
    kv(r1);
    if (W.length === 1 && m.cap) nota(_t("Capacitância vista nos terminais, com o núcleo flutuante: energia elétrica entre camadas vizinhas e com o núcleo (Ewald, cap. 5)."));

    // matriz de indutâncias: L na diagonal, M e k fora dela
    const wc = (CW - 26) / W.length;
    if (W.length > 1) table([{ t: _t("Matriz de indutâncias (µH)"), w: 26 }, ...W.map((w, i) => ({ t: `${w.name} (${N[i]} ${_t("esp.")})`, w: wc, al: "r" }))],
      W.map((w, i) => [{ v: w.name, bold: true }, ...W.map((_, j) => {
        if (i === j) return { v: "L " + uH(m.L[i][i]), bold: true };
        const k = m.L[i][j] / Math.sqrt(m.L[i][i] * m.L[j][j]);
        return "M " + uH(m.L[i][j]) + " · k " + fx(k, 4);
      })]), { size: 7.8 });
    if (W.length > 1) nota(_t("Diagonal: indutância própria de cada enrolamento, com os outros em aberto. Fora dela: indutância mútua M e acoplamento k = M/√(Li·Lj)."));

    if ((m.G || []).length) {
      table([{ t: _t("Circuito Γ (referido a {0})", [W[0].name]), w: 46 }, { t: "Lσ (µH)", w: 30, al: "r" }, { t: "Lm' (µH)", w: 30, al: "r" }, { t: _t("a (ideal)"), w: 30, al: "r" }, { t: _t("relação de espiras"), w: CW - 136, al: "r" }],
        m.G.map((t) => [{ v: `${W[0].name}–${W[t.j].name}`, bold: true }, uH(t.Ls), uH(t.Lm), fx(t.a, 4), fx(t.n, 4)]), { size: 7.8 });
      nota(_t("Circuito Γ (cantiléver): Lσ em série do lado de {0} (o que se mede com o outro em curto), Lm' = M²/L do outro em derivação e transformador ideal a:1, com a = M/L do outro.", [W[0].name]));
    }

    // capacitâncias: própria na diagonal, entre enrolamentos fora dela
    const cp = m.cap;
    if (cp && W.length > 1) {
      table([{ t: _t("Capacitâncias (pF)"), w: 26 }, ...W.map((w) => ({ t: w.name, w: wc, al: "r" }))],
        W.map((w, i) => [{ v: w.name, bold: true }, ...W.map((_, j) => (i === j ? { v: _t("própria {0}", [pF(cp.C[i])]), bold: true } : cp.Cij[i][j] > 1e-16 ? pF(cp.Cij[i][j]) : "—"))]), { size: 7.8 });
      nota(_t("Capacitância equivalente vista de {0}: {1} pF (todos com a mesma tensão por espira, inícios no mesmo potencial). ", [W[0].name, pF(cp.Ceq)])
        + _t("Própria: vista nos terminais do enrolamento, com os outros em curto ligados ao início dele. Fora da diagonal: entre dois enrolamentos, cada um em curto. Energia elétrica entre camadas vizinhas e com o núcleo flutuante (Ewald, cap. 5); supõe todas as bobinas enroladas no mesmo sentido."));
    }

    // perdas no cobre por enrolamento
    const d1 = (a, b) => (b > 0 && isFinite(a) ? `${a / b - 1 >= 0 ? "+" : ""}${fx((a / b - 1) * 100, 0)}%` : "—");
    table([{ t: _t("Perdas no cobre"), w: 46 }, { t: _t("2D (W)"), w: 30, al: "r" }, { t: _t("1D (W)"), w: 30, al: "r" }, { t: _t("1D vs 2D"), w: CW - 106, al: "r" }],
      [...W.map((w, i) => { const r = [{ v: w.name + (m.folha[i] ? _t(" (folha: fica o 1D)") : ""), bold: true }, fx(m.Pw[i], 3), fx(v1.Pw[i], 3), d1(v1.Pw[i], m.Pw[i])]; r._dot = COLORS[i % COLORS.length]; return r; }),
        [{ v: _t("Total"), bold: true }, { v: fx(m.Pcu, 3), bold: true }, { v: fx(v1.Pcu, 3), bold: true }, d1(v1.Pcu, m.Pcu)]], { size: 7.8 });

    // temperaturas pela rede térmica
    const t = m.term;
    if (t) {
      const nome = (i) => (i === 0 ? _t("núcleo (corpo)") : i === 1 ? _t("perna central") : t.nomes[i]);
      kv([
        [_t("Temperatura máxima"), _t("{0} °C em {1}", [fx(t.Tmax, 1), nome(t.imax)]) + (t.ok ? "" : _t(" · não convergiu"))],
        [_t("Elevação ΔT"), _t("{0} °C (1D: {1} °C)", [fx(t.dT, 1), fx(v1.dT, 1)])],
        [_t("Perda no núcleo"), _t("{0} W a {1} °C", [fx(m.Pcore, 3), fx(m.Tnuc, 0)])],
        [_t("Superfícies do núcleo"), t.nucEstimado ? _t("estimadas pelo Ve") : _t("tabela de geometria")],
      ]);
      table([{ t: _t("Nó da rede térmica"), w: 70 }, { t: _t("Perda (W)"), w: 36, al: "r" }, { t: "T (°C)", w: 36, al: "r" }, { t: "ΔT (°C)", w: CW - 142, al: "r" }],
        t.T.map((T, i) => [{ v: nome(i), bold: i === t.imax }, fx(t.Q[i], 3), { v: fx(T, 1), bold: i === t.imax }, fx(T - t.Tamb, 1)]), { size: 7.6 });
      nota(_t("Rede térmica de Ewald (2026): nós do corpo do núcleo, da perna central e de cada camada; condução pelo cobre e pelo carretel, convecção natural e radiação; perdas recalculadas na temperatura de cada nó até o equilíbrio. Ambiente {0} °C.", [fx(t.Tamb, 0)]));
    }
  }

  // ---- 9. geometria do núcleo usada pelos modelos
  const g = geometriaNucleo(R.core), svg = g ? figGeometria(g.fam, g) : "", vb = svg.match(/viewBox="0 0 ([\d.]+) ([\d.]+)"/), hd = vb ? (CW * +vb[2]) / +vb[1] : 70;
  if (g) need(hd + 24);   // título junto com a figura
  h2(_t("{0}. Geometria do núcleo", [m ? 9 : 8]));
  if (g) {
    need(hd + 4);
    const y0 = o.gety();
    svgToPdf(pdf, svg, M, y0, CW);
    o.sety(y0 + hd + 2);
    nota(_t("{0}, família {1}, {2}. Medidas em mm; a figura não está em escala.", [R.core.n, g.fam, g.informada ? _t("medidas informadas no núcleo") : _t("medidas da tabela de núcleos")]));
  } else nota(_t("Sem geometria do núcleo: janela e perna estimadas pelo carretel e superfícies pelo Ve (modelo em camadas e rede térmica)."));
}
