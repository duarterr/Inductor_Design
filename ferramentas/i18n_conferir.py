# Confere as traduções: lista, para cada língua em js/i18n/<código>.js, as chaves _t("...") do
#  código que faltam no dicionário e as do dicionário que não aparecem mais no código.
#  Uso: python ferramentas/i18n_conferir.py   (na raiz do projeto)
#  Texto novo na interface: escreva em português dentro de _t("...") (variáveis como {0}, {1} ou
#  {nome}, ver js/i18n/i18n.js), rode este script e acrescente as traduções que faltam.
import re, os, sys, glob

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STR = r'"((?:[^"\\\n]|\\.)*)"'

def chaves_codigo():
    usos = {}
    for f in glob.glob(os.path.join(RAIZ, "js", "**", "*.js"), recursive=True):
        if os.sep + "i18n" + os.sep in f: continue
        src = open(f, encoding="utf-8").read()
        for m in re.finditer(r"\b_t\(\s*" + STR, src):
            usos.setdefault(m.group(1), []).append(f"{os.path.relpath(f, RAIZ)}:{src.count(chr(10), 0, m.start()) + 1}")
    # textos fixos do index.html (data-i18n: texto do elemento; data-i18n-title: tooltip)
    html = open(os.path.join(RAIZ, "index.html"), encoding="utf-8").read()
    for m in re.finditer(r"<(\w+)[^>]*\sdata-i18n(?=[\s>])[^>]*>([^<]*)<", html):
        usos.setdefault(m.group(2).strip(), []).append("index.html")
    for m in re.finditer(r"<[^>]*\sdata-i18n-title[^>]*>", html):
        t = re.search(r'title="([^"]*)"', m.group(0))
        if t: usos.setdefault(t.group(1), []).append("index.html")
    return usos

def chaves_lingua(arq):
    src = open(arq, encoding="utf-8").read()
    return {m.group(1) for m in re.finditer(r"^\s*" + STR + r"\s*:", src, re.M)}

if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    usos = chaves_codigo()
    print(f"{len(usos)} textos em _t() no código")
    erro = False
    for arq in sorted(glob.glob(os.path.join(RAIZ, "js", "i18n", "*.js"))):
        if arq.endswith("i18n.js"): continue
        lang = os.path.basename(arq)[:-3]
        tem = chaves_lingua(arq)
        falta = [k for k in usos if k not in tem]
        sobra = sorted(tem - set(usos))
        print(f"\n[{lang}] {len(tem)} traduções · faltam {len(falta)} · sobram {len(sobra)}")
        for k in falta: print(f"  FALTA  {k}    ({usos[k][0]})"); erro = True
        for k in sobra: print(f"  SOBRA  {k}")
    sys.exit(1 if erro else 0)
