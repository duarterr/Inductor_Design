# Gera img/nucleos/<núcleo>_nucleo.png e _carretel.png a partir dos PDFs da pasta datasheets.
#  TDK: desenhos vetoriais (até as cotas são traços); agrupa os traços da página e recorta o maior
#       grupo. Núcleo = página com "Magnetic characteristics"; carretel = a 1ª página seguinte com
#       desenho. PDFs antigos (PQ20/20) trazem o desenho como imagem embutida.
#  Ouge ATQ: figura do núcleo no cabeçalho da tabela; carretel pela área de desenho da página.
#  Uso: python ferramentas/imagens_datasheets.py   (na raiz do projeto)
import re, os, sys, pymupdf
from PIL import Image, ImageOps, ImageDraw
RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DS, OUT = os.path.join(RAIZ, "datasheets"), os.path.join(RAIZ, "img", "nucleos")
DPI = 130

def slug(n): return re.sub(r"[^A-Za-z0-9.]+", "_", n).strip("_")

def nucleos():
    txt = open(os.path.join(RAIZ, "js", "dados", "nucleos.js"), encoding="utf-8").read()
    corpo = txt.split("var TABELA_NUCLEOS = `")[1].split("`")[0]
    return [l.split(";")[0].strip() for l in corpo.splitlines() if l.strip() and not l.startswith("#")]

def pdf_tdk(nome):
    m = re.match(r"^(EFD|ETD|PQ|RM|E)(\d+)(?:/(\d+))?(?:/(\d+))?(?:\s+[HV])?$", nome)
    if not m: return None
    partes = [m.group(1).lower()] + [g for g in m.groups()[1:] if g]
    for f in os.listdir(DS):
        if f.lower() == ("tdk_" + "_".join(partes) + ".pdf"): return os.path.join(DS, f)
    return None

def _junta(itens, tol):
    # itens [rect, n]: junta os que ficam a menos de tol um do outro
    gs = []
    for r, n in itens:
        g = [pymupdf.Rect(r), n]
        junta = True
        while junta:
            junta = False
            for o in gs:
                if o[0].intersects(g[0] + (-tol, -tol, tol, tol)):
                    g = [g[0] | o[0], g[1] + o[1]]; gs.remove(o); junta = True; break
        gs.append(g)
    return gs

def grupos(pg, xmin=0.0, tol=25):
    # traços vetoriais agrupados: 1º os que se tocam (glifos, contornos), depois as vistas próximas;
    #  sem cabeçalho/rodapé, linhas longas e traços soltos (linhas de tabela)
    W, H = pg.rect.width, pg.rect.height
    rs = []
    for d in pg.get_drawings():
        r = pymupdf.Rect(d["rect"])
        if r.y1 < 0.1 * H or r.y0 > 0.9 * H: continue
        if r.width > 0.45 * W or r.height > 0.6 * H or r.x0 < xmin * W: continue
        rs.append([r, 1])
    gs = [g for g in _junta(rs, 3) if g[1] >= 4]
    return sorted(_junta(gs, tol), key=lambda g: -g[1])

def maior_imagem(pg):
    ims = [x for x in pg.get_images(full=True) if not (x[2] > 3 * x[3])]   # sem faixas de logotipo
    if not ims: return None
    x = max(ims, key=lambda x: x[2] * x[3])
    return pymupdf.Rect(pg.get_image_bbox(x))

def completa(pg, reg):
    # junta à região os traços soltos que a tocam (contornos longos, linhas de cota)
    W, H = pg.rect.width, pg.rect.height
    rs = [pymupdf.Rect(d["rect"]) for d in pg.get_drawings()]
    rs = [r for r in rs if 0.1 * H < r.y0 and r.y1 < 0.9 * H and r.width < 0.45 * W and r.height < 0.6 * H]
    for b in pg.get_text("rawdict")["blocks"]:          # cotas em texto (fontes sem Unicode também)
        for l in b.get("lines", []):
            for sp in l["spans"]:
                r = pymupdf.Rect(sp["bbox"])
                if 0.1 * H < r.y0 and r.y1 < 0.9 * H and r.width < 0.25 * W: rs.append(r)
    mudou = True
    while mudou:
        mudou = False
        g = reg + (-3, -3, 3, 3)
        for r in rs:
            if r.intersects(g) and not (r in reg):
                reg = reg | r; mudou = True
    return reg

def desenho(pg, nucleo=False):
    # núcleo: o desenho fica na coluna da direita (texto e tabela à esquerda)
    gs = grupos(pg, 0.4, 45) if nucleo else grupos(pg, 0.0, 60)
    if gs and gs[0][1] >= (20 if nucleo else 40): return completa(pg, gs[0][0]) + (-6, -6, 6, 6)
    r = maior_imagem(pg)
    return r if r and r.width > 120 else None

def salva(pg, reg, arq, apaga=()):
    # renderiza a região, pinta de branco os retângulos de apaga (pt na página) e apara a margem branca
    pix = pg.get_pixmap(dpi=DPI, clip=reg)
    im = Image.frombytes("RGB", (pix.width, pix.height), pix.samples)
    k = DPI / 72
    for a in apaga:
        ImageDraw.Draw(im).rectangle([(a[0] - reg.x0) * k, (a[1] - reg.y0) * k, (a[2] - reg.x0) * k, (a[3] - reg.y0) * k], fill="white")
    cx = ImageOps.invert(im.convert("L")).point(lambda v: 255 if v > 40 else 0).getbbox()
    if cx: im = im.crop((max(0, cx[0] - 6), max(0, cx[1] - 6), min(im.width, cx[2] + 6), min(im.height, cx[3] + 6)))
    im.convert("L").save(arq, optimize=True)

# carretéis com região fixa: página (1 = primeira), região (pt) e, opcional, retângulos a apagar (pt)
#  EFD: a vista de cima e as cotas de fora ficam separadas da vista de frente e saíam cortadas
#  RM: só as vistas de cima e de lado da 1ª versão do carretel, sem tabela de pinos, furação da
#      placa, outras versões e grampo
CARRETEL_REG = {
    "RM4": (5, (92, 383, 232, 622)),
    "RM5": (5, (48, 398, 212, 632), [(205, 390, 240, 525)]),
    "RM6": (5, (48, 422, 215, 660)),
    "RM7": (5, (46, 355, 210, 612)),
    "RM8": (5, (58, 400, 228, 665)),
    "RM10": (5, (100, 420, 268, 661)),
    "RM12": (5, (50, 365, 214, 606), [(50, 362, 93, 382)]),
    "RM14": (5, (52, 385, 240, 626)),
    "EFD15/8/5": (3, (46, 469, 215, 790)),
    "EFD20/10/7": (4, (44, 432, 220, 748)),
    "EFD25/13/9": (3, (46, 434, 240, 766)),
    "EFD30/15/9": (3, (46, 442, 234, 768)),
}

def tdk(nome, pdf, esc=None):
    d = pymupdf.open(pdf)
    ini = next((i for i, pg in enumerate(d) if "Magnetic characteristics" in pg.get_text()), None)
    if ini is None: return []
    feitos = []
    r = desenho(d[ini], True)
    if r: salva(d[ini], r, os.path.join(OUT, f"{slug(nome)}_nucleo.png")); feitos.append("nucleo")
    ori = nome[-1] if re.search(r"\s[HV]$", nome) else None      # carretel horizontal ou vertical
    if nome in CARRETEL_REG:
        p, reg, *apaga = CARRETEL_REG[nome]
        salva(d[p - 1], pymupdf.Rect(reg), os.path.join(OUT, f"{slug(nome)}_carretel.png"), apaga[0] if apaga else ())
        return feitos + [f"carretel p{p} (região fixa)"]
    for i in range(ini + 1, len(d)):
        t = d[i].get_text()
        if ori == "H" and "axis vertical" in t: continue
        if ori == "V" and "axis vertical" not in t: continue
        if re.search(r"^\s*(Cautions and warnings|Important notes)\s*$", t, re.M): break
        r = desenho(d[i])
        if r: salva(d[i], r, os.path.join(OUT, f"{slug(nome)}_carretel.png")); feitos.append(f"carretel p{i+1}"); break
    return feitos

ATQ_FIG = {"ATQ23.7": 2, "ATQ24/14": 1, "ATQ24/18": 2, "ATQ25/16": 2}
ATQ_PAG = {"2301": 4, "2304": 5, "2307": 7, "2310": 8, "2516": 10, "2521": 12, "2522": 13}

def atq_nucleo(fig, arq):
    # célula da figura (Fig 1/2/3) no cabeçalho da tabela da página 1 do ATQ CORE.pdf
    pg = pymupdf.open(os.path.join(DS, "ATQ CORE.pdf"))[0]
    W, H = pg.rect.width, pg.rect.height
    x0, x1 = [(0.018, 0.271), (0.277, 0.584), (0.591, 0.899)][fig - 1]
    salva(pg, pymupdf.Rect(x0 * W, 0.083 * H, x1 * W, 0.193 * H), arq)

def atq_carretel(pagina, arq, pdf="ATQ Bobbin.pdf"):
    # área de desenho da página (entre a caixa "Item" e o carimbo), renderizada
    pg = pymupdf.open(os.path.join(DS, pdf))[pagina - 1]
    W, H = pg.rect.width, pg.rect.height
    salva(pg, pymupdf.Rect(0.04 * W, 0.06 * H, 0.96 * W, 0.745 * H), arq)

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    so = sys.argv[1:]
    for n in nucleos():
        if so and n not in so: continue
        if n.startswith("ATQ"):
            base = n.split(" ")[0]; cod = re.search(r"\((\d+)", n).group(1)
            fig = ATQ_FIG.get(base, ATQ_FIG.get(base.split("/")[0]))
            atq_nucleo(fig, os.path.join(OUT, f"{slug(n)}_nucleo.png"))
            atq_carretel(ATQ_PAG[cod], os.path.join(OUT, f"{slug(n)}_carretel.png"))
            print(n, "ATQ ok"); continue
        pdf = pdf_tdk(n)
        if not pdf: print(n, "sem PDF"); continue
        print(n, tdk(n, pdf))
