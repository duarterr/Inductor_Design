// ===================================================================
//  Gerador de PDF próprio (sem bibliotecas): páginas A4 com texto, retângulos, linhas,
//  círculos, polígonos e imagens JPEG; e a conversão dos desenhos SVG da tela em PDF vetorial.
//  Coordenadas em mm a partir do canto superior esquerdo da página.
// ===================================================================
// largura dos caracteres (em milésimos do tamanho da fonte) da Helvetica (F1) e Helvetica-Bold (F2),
// do espaço (32) ao ÿ (255), para medir texto e quebrar linhas
const PDF_W = { F1: [278,278,355,556,556,889,667,191,333,333,389,584,278,333,278,278,556,556,556,556,556,556,556,556,556,556,278,278,584,584,584,556,1015,667,667,722,722,667,611,778,722,278,500,667,556,833,722,778,667,778,722,667,611,722,667,944,667,667,611,278,278,278,469,556,333,556,556,500,556,556,278,556,556,222,222,500,222,833,556,556,556,556,333,500,278,556,500,722,500,500,500,334,260,334,584,556,556,278,222,556,333,1000,556,556,333,1000,667,333,1000,278,611,278,278,222,222,333,333,350,556,1000,333,1000,500,333,944,278,500,667,278,333,556,556,556,556,260,556,333,737,370,556,584,333,737,333,400,584,556,556,333,556,537,278,333,556,365,556,834,834,834,611,667,667,667,667,667,667,1000,722,667,667,667,667,278,278,278,278,722,722,778,778,778,778,778,584,778,722,722,722,722,667,667,611,556,556,556,556,556,556,889,500,556,556,556,556,278,278,278,278,556,556,556,556,556,556,556,584,611,556,556,556,556,500,556,500], F2: [278,333,474,556,556,889,722,238,333,333,389,584,278,333,278,278,556,556,556,556,556,556,556,556,556,556,333,333,584,584,584,611,975,722,722,722,722,667,611,778,722,278,556,722,611,833,722,778,667,778,722,667,611,722,667,944,667,667,611,333,278,333,584,556,333,556,611,556,611,556,333,611,611,278,278,556,278,889,611,611,611,611,389,556,333,611,556,778,556,556,500,389,280,389,584,556,556,278,278,556,500,1000,556,556,333,1000,667,333,1000,278,611,278,278,278,278,500,500,350,556,1000,333,1000,556,333,944,278,500,667,278,333,556,556,556,556,280,556,333,737,370,556,584,333,737,333,400,584,556,556,333,611,556,278,333,556,365,556,834,834,834,611,722,722,722,722,722,722,1000,722,667,667,667,667,278,278,278,278,722,722,778,778,778,778,778,584,778,722,722,722,722,667,667,611,556,556,556,556,556,556,889,556,556,556,556,556,278,278,278,278,611,611,611,611,611,611,611,584,611,611,611,611,611,556,611,556] };

// ===================================================================
//  Exportar: relatório de produção em PDF (gerado no próprio navegador, sem bibliotecas)
// ===================================================================
const WINANSI_X = { "€": 128, "‚": 130, "ƒ": 131, "„": 132, "…": 133, "†": 134, "‡": 135, "ˆ": 136, "‰": 137, "Š": 138, "‹": 139, "Œ": 140, "Ž": 142, "‘": 145, "’": 146, "“": 147, "”": 148, "•": 149, "–": 150, "—": 151, "˜": 152, "™": 153, "š": 154, "›": 155, "œ": 156, "ž": 158, "Ÿ": 159 };
// símbolos sem glifo nas fontes padrão: substituídos por texto equivalente
const PDF_SUB = { "≈": "~", "≥": ">=", "≤": "<=", "→": "->", "←": "<-", "−": "-", "√": "raiz ", "η": "eta", "μ": "µ", "ρ": "rho", "π": "pi", "✓": "ok", "′": "'", "″": "\"", " ": " ", " ": " ", " ": " ", "₁": "1", "₂": "2" };
const PDF_GREEK = { "Δ": "Delta ", "δ": "delta ", "Ω": "ohm", "Γ": "Gama", "σ": "sigma", "κ": "kappa", "ε": "eps" };
// texto → bytes WinAnsi (o que não tem glifo vira substituto ou "?")
function pdfEnc(s) {
  let out = "";
  for (const ch of String(s).normalize("NFC")) {
    const c = ch.codePointAt(0);
    if ((c >= 32 && c <= 126) || (c >= 160 && c <= 255)) out += String.fromCharCode(c);
    else if (WINANSI_X[ch]) out += String.fromCharCode(WINANSI_X[ch]);
    else if (PDF_GREEK[ch]) out += PDF_GREEK[ch];
    else if (PDF_SUB[ch] !== undefined) out += pdfEnc(PDF_SUB[ch]);
    else if (c === 10 || c === 9) out += " ";
    else out += "?";
  }
  return out;
}
// cor CSS (#rgb, #rrggbb, white, black, none) → [r, g, b] de 0 a 1 (null = sem cor)
function pdfColor(c) {
  if (!c) return null;
  c = String(c).trim().toLowerCase();
  const named = { white: "#ffffff", black: "#000000", none: null };
  if (c in named) c = named[c];
  if (!c) return null;
  let m = c.match(/^#([0-9a-f]{3})$/);
  if (m) c = "#" + m[1].split("").map((x) => x + x).join("");
  m = c.match(/^#([0-9a-f]{2})([0-9a-f]{2})([0-9a-f]{2})$/);
  if (!m) return [0, 0, 0];
  return [parseInt(m[1], 16) / 255, parseInt(m[2], 16) / 255, parseInt(m[3], 16) / 255];
}
// documento PDF montado em memória; save() devolve os bytes do arquivo
class PdfDoc {
  // k = pontos PDF por mm; H e Wd = altura e largura da página A4 em mm
  constructor() { this.pages = []; this.gs = new Map(); this.imgs = []; this.H = 297; this.Wd = 210; this.k = 72 / 25.4; }
  // JPEG (dataURL) → XObject; devolve o nome
  addJpeg(dataURL, wpx, hpx, alphaB64, alphaZ) {
    const bin = atob(String(dataURL).split(",")[1] || "");
    this.imgs.push({ bin, w: wpx, h: hpx, a: alphaB64 ? atob(alphaB64) : null, az: !!alphaZ });
    return "Im" + this.imgs.length;
  }
  // desenha a imagem name (de addJpeg) no retângulo x, y, w, h (mm)
  image(name, x, y, w, h) { this.o(`q ${(w * this.k).toFixed(2)} 0 0 ${(h * this.k).toFixed(2)} ${this.X(x)} ${this.Y(y + h)} cm /${name} Do Q`); }
  // começa uma página nova; os desenhos seguintes vão para ela
  page() { this.cur = { ops: [] }; this.pages.push(this.cur); return this.cur; }
  // acrescenta um operador PDF à página atual
  o(s) { this.cur.ops.push(s); }
  // mm → pontos PDF (x da esquerda; y invertido, pois o PDF mede de baixo para cima)
  X(x) { return (x * this.k).toFixed(2); }
  Y(y) { return ((this.H - y) * this.k).toFixed(2); }
  // operador de cor de preenchimento (rg) ou de traço (RG)
  col(c, op) { const v = pdfColor(c); return v ? `${v.map((t) => t.toFixed(3)).join(" ")} ${op}` : ""; }
  // transparência: registra um estado gráfico com a opacidade a e devolve o operador para usá-lo
  alpha(a) {
    if (a === undefined || a >= 0.999) return "";
    const n = "GA" + Math.round(a * 100);
    this.gs.set(n, Math.round(a * 100) / 100);
    return `/${n} gs`;
  }
  // pinta um caminho com preenchimento (o.fill), traço (o.stroke, o.lw em mm, o.dash) e opacidade (o.alpha)
  paint(o, pathOps) {
    const f = o.fill ? pdfColor(o.fill) : null, s = o.stroke ? pdfColor(o.stroke) : null;
    if (!f && !s) return;
    let p = "q " + this.alpha(o.alpha) + " ";
    if (f) p += this.col(o.fill, "rg") + " ";
    if (s) p += this.col(o.stroke, "RG") + " " + ((o.lw || 0.2) * this.k).toFixed(3) + " w " + (o.dash ? `[${o.dash.map((d) => (d * this.k).toFixed(2)).join(" ")}] 0 d ` : "");
    p += pathOps + " " + (f && s ? "B" : f ? "f" : "S") + " Q";
    this.o(p);
  }
  // formas básicas (mm); o = { fill, stroke, lw, dash, alpha, close }
  rect(x, y, w, h, o = {}) { this.paint(o, `${this.X(x)} ${this.Y(y + h)} ${(w * this.k).toFixed(2)} ${(h * this.k).toFixed(2)} re`); }
  line(x1, y1, x2, y2, o = {}) { this.paint({ stroke: o.stroke || "#000", lw: o.lw, dash: o.dash, alpha: o.alpha }, `${this.X(x1)} ${this.Y(y1)} m ${this.X(x2)} ${this.Y(y2)} l`); }
  poly(pts, o = {}) {
    if (pts.length < 2) return;
    let d = `${this.X(pts[0][0])} ${this.Y(pts[0][1])} m `;
    for (let i = 1; i < pts.length; i++) d += `${this.X(pts[i][0])} ${this.Y(pts[i][1])} l `;
    if (o.close) d += "h";
    this.paint(o, d);
  }
  // círculo aproximado por quatro curvas de Bézier
  circle(cx, cy, r, o = {}) {
    const K = 0.5523 * r, X = (v) => this.X(v), Y = (v) => this.Y(v);
    const d = `${X(cx + r)} ${Y(cy)} m ${X(cx + r)} ${Y(cy + K)} ${X(cx + K)} ${Y(cy + r)} ${X(cx)} ${Y(cy + r)} c ` +
      `${X(cx - K)} ${Y(cy + r)} ${X(cx - r)} ${Y(cy + K)} ${X(cx - r)} ${Y(cy)} c ` +
      `${X(cx - r)} ${Y(cy - K)} ${X(cx - K)} ${Y(cy - r)} ${X(cx)} ${Y(cy - r)} c ` +
      `${X(cx + K)} ${Y(cy - r)} ${X(cx + r)} ${Y(cy - K)} ${X(cx + r)} ${Y(cy)} c h`;
    this.paint(o, d);
  }
  // largura (mm) do texto s no tamanho size
  tw(s, size = 9, bold = false) {
    const W = bold ? PDF_W.F2 : PDF_W.F1, e = pdfEnc(s);
    let t = 0;
    for (let i = 0; i < e.length; i++) { const c = e.charCodeAt(i); t += c >= 32 && c <= 255 ? W[c - 32] : 556; }
    return (t / 1000) * size / this.k;
  }
  // escreve s na linha de base y; o = { size, bold, mono, color, alpha, align: left|center|right }
  text(x, y, s, o = {}) {
    const size = o.size || 9, bold = !!o.bold, e = pdfEnc(s);
    if (o.align === "center") x -= this.tw(s, size, bold) / 2;
    else if (o.align === "right") x -= this.tw(s, size, bold);
    let str = "";
    for (let i = 0; i < e.length; i++) {
      const c = e.charCodeAt(i), ch = e[i];
      str += ch === "(" || ch === ")" || ch === "\\" ? "\\" + ch : c > 126 ? "\\" + c.toString(8).padStart(3, "0") : ch;
    }
    this.o(`q ${this.alpha(o.alpha)} ${this.col(o.color || "#1c2127", "rg")} BT /${bold ? "F2" : o.mono ? "F3" : "F1"} ${size.toFixed(2)} Tf ${this.X(x)} ${this.Y(y)} Td (${str}) Tj ET Q`);
  }
  // quebra s em linhas que cabem em width (mm); respeita as quebras de linha do texto
  wrap(s, width, size = 9, bold = false) {
    const out = [];
    String(s).split("\n").forEach((par) => {
      // palavra mais larga que a linha (número longo, nome de fio): partida em pedaços que cabem
      const words = [];
      par.split(/\s+/).filter((w) => w.length).forEach((w) => {
        if (this.tw(w, size, bold) <= width) { words.push(w); return; }
        let pd = "";
        for (const ch of w) { if (pd && this.tw(pd + ch, size, bold) > width) { words.push(pd); pd = ""; } pd += ch; }
        if (pd) words.push(pd);
      });
      let line = "";
      words.forEach((w) => {
        const t = line ? line + " " + w : w;
        if (this.tw(t, size, bold) <= width || !line) line = t;
        else { out.push(line); line = w; }
      });
      out.push(line);
    });
    return out;
  }
  // monta o arquivo: catálogo, fontes, imagens, páginas e a tabela de referências (xref)
  save() {
    const objs = [];
    const add = (s) => { objs.push(s); return objs.length; };
    add("<< /Type /Catalog /Pages 2 0 R >>");
    add(null); // Pages, preenchido depois
    const f1 = add("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>");
    const f2 = add("<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>");
    const f3 = add("<< /Type /Font /Subtype /Type1 /BaseFont /Courier /Encoding /WinAnsiEncoding >>");
    let gs = "";
    this.gs.forEach((a, n) => (gs += `/${n} << /ca ${a} /CA ${a} >> `));
    let xo = "";
    this.imgs.forEach((im, i) => {
      const sm = im.a ? add(`<< /Type /XObject /Subtype /Image /Width ${im.w} /Height ${im.h} /ColorSpace /DeviceGray /BitsPerComponent 8 ${im.az ? "/Filter /FlateDecode " : ""}/Length ${im.a.length} >>\nstream\n${im.a}\nendstream`) : 0;
      const id = add(`<< /Type /XObject /Subtype /Image /Width ${im.w} /Height ${im.h} /ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter /DCTDecode ${sm ? `/SMask ${sm} 0 R ` : ""}/Length ${im.bin.length} >>\nstream\n${im.bin}\nendstream`);
      xo += `/Im${i + 1} ${id} 0 R `;
    });
    const res = add(`<< /Font << /F1 ${f1} 0 R /F2 ${f2} 0 R /F3 ${f3} 0 R >> /ExtGState << ${gs}>> /XObject << ${xo}>> >>`);
    const kids = [];
    this.pages.forEach((p) => {
      const body = p.ops.join("\n");
      const c = add(`<< /Length ${body.length} >>\nstream\n${body}\nendstream`);
      kids.push(add(`<< /Type /Page /Parent 2 0 R /MediaBox [0 0 595.28 841.89] /Resources ${res} 0 R /Contents ${c} 0 R >>`));
    });
    objs[1] = `<< /Type /Pages /Kids [${kids.map((k) => k + " 0 R").join(" ")}] /Count ${kids.length} >>`;
    let out = "%PDF-1.4\n%\xe2\xe3\xcf\xd3\n";
    const off = [];
    objs.forEach((o, i) => { off.push(out.length); out += `${i + 1} 0 obj\n${o}\nendobj\n`; });
    const xref = out.length;
    out += `xref\n0 ${objs.length + 1}\n0000000000 65535 f \n` + off.map((o) => String(o).padStart(10, "0") + " 00000 n \n").join("");
    out += `trailer\n<< /Size ${objs.length + 1} /Root 1 0 R /Info << /Producer (Projeto de transformadores e indutores - GEDRE) >> >>\nstartxref\n${xref}\n%%EOF`;
    const b = new Uint8Array(out.length);
    for (let i = 0; i < out.length; i++) b[i] = out.charCodeAt(i) & 255;
    return b;
  }
}

// ---------- SVG da tela → PDF vetorial
const SVG_CLS = {
  core: { fill: "#8d9299" }, win: { fill: "#ffffff" }, gap: { fill: "#ffffff", stroke: "#dc2626", sw: 0.6 }, bob: { fill: "#dfe6f0" },
  tape: { fill: "#7fb3d5", fo: 0.85 }, grid: { stroke: "#e6eaf0", sw: 1 }, ax: { fill: "#6b7079", size: 10 }, axl: { fill: "#4b5058", size: 11 },
  gapt: { fill: "#b91c1c", size: 9 }, pl: { size: 11, bold: true },
  dt1: { size: 13, bold: true }, dt2: { fill: "#2e3a4f", size: 11.5 }, dpin: { fill: "#2e3a4f", size: 10.5 },
};
// desenha um SVG da tela no PDF a partir de x0, y0 (mm), com largura wmm; devolve a altura ocupada (mm).
// Entende rect, line, polyline, polygon, path simples, circle e text.
function svgToPdf(pdf, svgStr, x0, y0, wmm) {
  const doc = new DOMParser().parseFromString(svgStr, "image/svg+xml");
  const svg = doc.documentElement;
  const vb = svg.getAttribute("viewBox").split(/[\s,]+/).map(Number);
  const s = wmm / vb[2];
  const P = (x, y) => [x0 + (x - vb[0]) * s, y0 + (y - vb[1]) * s];
  const N = (el, a, d = 0) => { const v = parseFloat(el.getAttribute(a)); return isFinite(v) ? v : d; };
  const walk = (el) => {
    for (const e of Array.from(el.children)) {
      const tag = e.tagName.toLowerCase();
      if (tag === "defs") continue;
      if (tag === "g") { walk(e); continue; }
      const cls = SVG_CLS[e.getAttribute("class")] || {};
      const fa = e.getAttribute("fill");
      let fill = cls.fill !== undefined ? cls.fill : fa === null ? (tag === "line" ? null : "#000000") : fa === "none" ? null : fa.startsWith("url(") ? "#d5dfec" : fa;
      const fo = e.getAttribute("fill-opacity") !== null ? +e.getAttribute("fill-opacity") : cls.fo || 1;
      const stroke = cls.stroke || (e.getAttribute("stroke") && e.getAttribute("stroke") !== "none" ? e.getAttribute("stroke") : null);
      const lw = (cls.sw || N(e, "stroke-width", 1)) * s;
      const da = e.getAttribute("stroke-dasharray");
      const dash = da ? da.split(/[\s,]+/).map((v) => +v * s) : null;
      const o = { fill, stroke, lw, dash, alpha: fo };
      if (tag === "rect") { const [a, b] = P(N(e, "x"), N(e, "y")); pdf.rect(a, b, N(e, "width") * s, N(e, "height") * s, o); }
      else if (tag === "circle") { const [a, b] = P(N(e, "cx"), N(e, "cy")); pdf.circle(a, b, N(e, "r") * s, o); }
      else if (tag === "line") { const [a, b] = P(N(e, "x1"), N(e, "y1")), [c, d] = P(N(e, "x2"), N(e, "y2")); pdf.line(a, b, c, d, { stroke: stroke || "#000", lw, dash }); }
      else if (tag === "polyline" || tag === "polygon") {
        const v = (e.getAttribute("points") || "").trim().split(/[\s,]+/).map(Number), pts = [];
        for (let i = 0; i + 1 < v.length; i += 2) pts.push(P(v[i], v[i + 1]));
        pdf.poly(pts, { ...o, close: tag === "polygon" });
      } else if (tag === "path") {
        const toks = (e.getAttribute("d") || "").match(/[MLZmlz]|-?[\d.]+(?:e-?\d+)?/g) || [];
        let pts = [], i = 0, close = false;
        while (i < toks.length) {
          const t = toks[i];
          if (t === "M" || t === "L") { pts.push(P(+toks[i + 1], +toks[i + 2])); i += 3; }
          else if (t === "Z" || t === "z") { close = true; i++; }
          else if (/^-?[\d.]/.test(t)) { pts.push(P(+toks[i], +toks[i + 1])); i += 2; }
          else i++;
        }
        pdf.poly(pts, { ...o, close });
      } else if (tag === "text") {
        const [a, b] = P(N(e, "x"), N(e, "y"));
        const anc = e.getAttribute("text-anchor");
        const sizePt = (cls.size || 10) * s * pdf.k;
        pdf.text(a, b, e.textContent, { size: sizePt, bold: !!cls.bold, color: fill || "#000", align: anc === "middle" ? "center" : anc === "end" ? "right" : "left" });
      }
    }
  };
  walk(svg);
  return (vb[3] * s);
}

// ---------- materiais do relatório (comprimentos: MODELOS.comprimento, em js/calculo/comprimentoFio.js)
const EXP_CFG = { lead: 0.05, folga: 0.10 };   // terminal por ponta (m) e folga sobre o comprimento
// descrição de um fio para a lista de materiais do relatório (chave para agrupar, nome, quantos fios por passo)
function wireSpec(w, beff) {
  if (w.kind === "round") return { key: `r${w.awg}`, name: _t("Fio esmaltado AWG {0} (Ø cobre {1} mm)", [w.awg, fx(w.dcu * 1e3, 3)]), per: w.npar, unit: _t("fio") };
  if (w.kind === "tiw") return { key: `t${w.nome}`, name: _t("Fio triplo isolado (TIW) Ø cobre {0} mm, Ø externo {1} mm", [fx(w.dcu * 1e3, 2), fx(w.dout * 1e3, 3)]), per: w.npar, unit: _t("fio") };
  if (w.kind === "litz") return { key: `l${w.nome}`, name: _t("Fio litz {0} ({1} × AWG {2}, Ø {3} mm)", [w.nome, w.strands, w.awg, fx(w.dout * 1e3, 2)]), per: w.npar, unit: _t("cordão") };
  return { key: `f${w.t}`, name: _t("Folha de cobre {0} mm × {1} mm", [fx(w.t * 1e3, 2), fx(beff * 1e3, 1)]), per: 1, unit: _t("tira") };
}
// nome de um passo de bobinagem: "P" ou, quando o enrolamento é dividido, "P (parte 1/2)"
function partName(R, i) {
  const t = R.toks[i], W = S.ctx.wind;
  const n = R.toks.filter((x) => x.w === t.w).length;
  if (n < 2) return W[t.w].name;
  const j = R.toks.slice(0, i + 1).filter((x) => x.w === t.w).length;
  if (t.p > 1) return _t("{0} (ramo {1}/{2} em paralelo)", [W[t.w].name, j, n]);
  return t.x ? _t("{0} (parte {1}/{2}, cortada)", [W[t.w].name, j, n]) : _t("{0} (parte {1}/{2})", [W[t.w].name, j, n]);
}
