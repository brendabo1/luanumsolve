"""Gera o relatorio explicativo em PDF: docs/relatorio-testes.pdf.

Uso (na raiz do repositorio, depois de validation/report.py):  python validation/report_pdf.py
So biblioteca padrao + lualatex. Converte docs/relatorio-testes.md (o subconjunto de Markdown que report.py
escreve) para LaTeX e insere, em cada cenario, os trechos de codigo realmente executados (gen_cases.py,
referencias, testes, report.py), extraidos na hora segundo explicacoes.TRECHOS. O apendice traz os scripts
de execucao e a saida da ultima suite de testes. O .tex intermediario fica em build/relatorio/.
"""
import datetime
import os
import re
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import explicacoes as EXP  # noqa: E402

MD = os.path.join(ROOT, "docs", "relatorio-testes.md")
PDF = os.path.join(ROOT, "docs", "relatorio-testes.pdf")
WORK = os.path.join(ROOT, "build", "relatorio")
RUNTESTS = os.path.join(HERE, "results", "run_tests.txt")

LANG = {".py": "Python", ".lua": "{[5.0]Lua}", ".m": "Matlab", ".sh": "bash", ".tex": "{[LaTeX]TeX}"}


# ------------------------------------------------------------------ texto -> LaTeX
def esc(s):
    s = s.replace("\\", "\x01")
    for a, b in (("{", r"\{"), ("}", r"\}"), ("$", r"\$"), ("&", r"\&"), ("#", r"\#"), ("_", r"\_"),
                 ("%", r"\%"), ("^", r"\textasciicircum{}"), ("~", r"\textasciitilde{}")):
        s = s.replace(a, b)
    return s.replace("\x01", r"\textbackslash{}")


def esc_code(s):
    s = esc(s)
    for ch in ("/", ".", ",", "=", r"\_"):
        s = s.replace(ch, ch + r"\allowbreak{}")
    return s


def inline(text):
    codes = []

    def keep(mt):
        codes.append(mt.group(1))
        return f"\x00{len(codes) - 1}\x00"

    t = re.sub(r"`([^`]+)`", keep, text)
    t = re.sub(r'"([^"]*)"', r"“\1”", t)   # aspas tipograficas
    t = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r"\1", t)   # links: so o texto
    t = esc(t)
    t = re.sub(r"\*\*(.+?)\*\*", r"\\textbf{\1}", t)
    t = t.replace("✅", r"\ok{}").replace("❌", r"\falha{}")
    t = re.sub(r"\x00(\d+)\x00", lambda mt: r"\texttt{" + esc_code(codes[int(mt.group(1))]) + "}", t)
    return t


def table(rows):
    cells = [[c.strip().replace("\x02", "|") for c in r.replace(r"\|", "\x02").strip().strip("|").split("|")]
             for r in rows]
    head, body = cells[0], [r for r in cells[2:]]
    n = len(head)
    width = [max(11, min(45, max(len(r[i]) if i < len(r) else 0 for r in [head] + body))) for i in range(n)]
    tot = sum(width)
    spec = "".join(r">{\raggedright\arraybackslash}p{%.3f\linewidth}" % (0.97 * w / tot - 0.024) for w in width)
    out = [r"{\footnotesize", r"\begin{longtable}{@{}" + spec + "@{}}", r"\toprule",
           " & ".join(r"\textbf{" + inline(h) + "}" for h in head) + r" \\", r"\midrule", r"\endhead"]
    for r in body:
        r = (r + [""] * n)[:n]
        out.append(" & ".join(inline(c) for c in r) + r" \\")
    out += [r"\bottomrule", r"\end{longtable}}", ""]
    return out


# ------------------------------------------------------------------ trechos de codigo
SHOWN = {}


def extract(path, start, stop):
    full = os.path.join(ROOT, path)
    with open(full, encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    i = next((k for k, l in enumerate(lines) if re.search(start, l)), None)
    if i is None:
        raise SystemExit(f"report_pdf: trecho nao encontrado: {path} /{start}/")
    if stop is None:
        j = len(lines)
    elif isinstance(stop, int):
        j = min(len(lines), i + stop)
    else:
        j = next((k for k in range(i + 1, len(lines)) if re.search(stop, lines[k])), len(lines))
    while j > i + 1 and not lines[j - 1].strip():
        j -= 1
    # linha longa sem espacos (ex.: uma linha da matriz 50x50) nao quebra no listings: corta so na exibicao
    shown = [l if len(l) <= 110 or " " in l.strip() else l[:92] + " …" for l in lines[i:j]]
    return i + 1, j, "\n".join(shown)


def listing(path, start, stop, caption, where):
    key = (path, start)
    a, b, code = extract(path, start, stop)
    if key in SHOWN:
        return [r"\noindent\textit{Trecho de \texttt{" + esc_code(path) + "}" + f" (linhas {a}--{b}) já mostrado em "
                + SHOWN[key] + ".}", ""]
    SHOWN[key] = where
    lang = LANG.get(os.path.splitext(path)[1], "")
    title = r"\texttt{" + esc_code(path) + f"}}, linhas {a}--{b}"
    if caption:
        title += ". " + inline(caption)
    return [r"\needspace{7\baselineskip}", r"\begin{lstlisting}[language=" + lang + f",firstnumber={a},title={{" + title + "}]",
            code, r"\end{lstlisting}", ""]


def excerpts(ct):
    out = []
    items = EXP.TRECHOS.get(ct, [])
    if items:
        out += [r"\medskip\noindent\textbf{Código executado.}\par", ""]
        for path, start, stop, cap in items:
            out += listing(path, start, stop, cap, ct)
    return out


# ------------------------------------------------------------------ Markdown -> LaTeX
def convert(md):
    out, para, items, quote, trows = [], [], [], [], []
    ct = None
    state = {"inserted": set()}

    def flush():
        nonlocal para, items, quote, trows
        if para:
            text = " ".join(para)
            out.extend([inline(text), ""])
            if ct and text.startswith("**Como foi feito.**") and ct not in state["inserted"]:
                state["inserted"].add(ct)
                out.extend(excerpts(ct))
        if items:
            out.append(r"\begin{itemize}")
            out.extend(r"\item " + inline(t) for t in items)
            out.extend([r"\end{itemize}", ""])
        if quote:
            out.extend([r"\begin{quote}\small", inline(" ".join(quote)), r"\end{quote}", ""])
        if trows:
            out.extend(table(trows))
        para, items, quote, trows = [], [], [], []

    for line in md.splitlines():
        s = line.rstrip()
        if s.startswith("|"):
            if not trows:
                flush()
            trows.append(s)
            continue
        if trows:
            flush()
        h = re.match(r"^(#{1,4}) (.*)$", s)
        if h:
            flush()
            level, title = len(h.group(1)), h.group(2)
            if level == 1:
                continue
            cmd = {2: "section", 3: "subsection", 4: "subsubsection"}[level]
            m = re.match(r"^(CT-\d\d)\. ", title)
            if level == 4 and m:
                ct = m.group(1)
            elif level <= 3:
                ct = None
            out.extend([f"\\{cmd}{{{inline(title)}}}", ""])
            continue
        if not s.strip():
            flush()
            continue
        if s.startswith("- "):
            if para or quote:
                flush()
            items.append(s[2:])
        elif s.startswith("  ") and items:
            items[-1] += " " + s.strip()
        elif s.startswith("> "):
            if para or items:
                flush()
            quote.append(s[2:])
        else:
            if items:
                flush()
            para.append(s.strip())
    flush()
    return out


PREAMBLE = r"""\documentclass[a4paper,11pt]{article}
\usepackage{fontspec}
\directlua{luaotfload.add_fallback("simbolos", {"Segoe UI Symbol:mode=node;"})}
\setmainfont{DejaVu Sans}[Scale=0.92,RawFeature={fallback=simbolos}]
\setmonofont{DejaVu Sans Mono}[Scale=0.84,RawFeature={fallback=simbolos}]
\usepackage[brazilian,shorthands=off]{babel}
\usepackage[a4paper,margin=2.2cm]{geometry}
\usepackage{xcolor,longtable,booktabs,array,listings,enumitem,needspace}
\usepackage[hidelinks]{hyperref}
\definecolor{okc}{RGB}{0,120,60}\definecolor{badc}{RGB}{190,30,30}\definecolor{codebg}{RGB}{247,247,247}
\newcommand{\ok}{\textcolor{okc}{\textbf{✓}}}
\newcommand{\falha}{\textcolor{badc}{\textbf{✗}}}
\setlength{\parindent}{0pt}\setlength{\parskip}{0.55em}
\setlist{itemsep=0.15em,topsep=0.3em}
\setcounter{secnumdepth}{2}\setcounter{tocdepth}{2}
\sloppy
\lstset{basicstyle=\ttfamily\footnotesize,breaklines=true,breakatwhitespace=false,columns=fullflexible,
  keepspaces=true,numbers=left,numberstyle=\tiny\color{gray},numbersep=6pt,frame=single,rulecolor=\color{gray!50},
  backgroundcolor=\color{codebg},xleftmargin=1.6em,framexleftmargin=1.4em,showstringspaces=false,
  commentstyle=\color{gray!80!black}\itshape,keywordstyle=\color{blue!50!black}\bfseries,
  stringstyle=\color{green!35!black},upquote=true,tabsize=4,
  postbreak=\mbox{\textcolor{gray}{$\hookrightarrow$}\space},
  literate={✅}{{\ok}}1 {❌}{{\falha}}1 {…}{{\ldots}}1}
\renewcommand{\lstlistingname}{Trecho}
"""


def main():
    with open(MD, encoding="utf-8") as fh:
        md = fh.read()
    version = re.search(r"luanumsolve ([\d.]+)", md)
    body = convert(md)
    doc = [PREAMBLE, r"\begin{document}",
           r"\begin{titlepage}\centering\vspace*{5cm}",
           r"{\LARGE\bfseries Relatório de testes do \texttt{luanumsolve}\par}\vspace{1em}",
           r"{\large Plano executável com 37 cenários: por que, como, critério, resultado e código\par}\vspace{2em}",
           f"{{\\large Versão {version.group(1) if version else '?'} --- "
           f"{datetime.date.today().strftime('%d/%m/%Y')}\\par}}\\vfill",
           r"{\small Gerado por \texttt{validation/report\_pdf.py} a partir de \texttt{docs/relatorio-testes.md} "
           r"e do código em \texttt{validation/} e \texttt{tests/}. Os trechos de código são extraídos dos "
           r"arquivos no momento da geração.\par}",
           r"\end{titlepage}", r"\tableofcontents", r"\clearpage"]
    doc += body
    doc += [r"\appendix", r"\section{Scripts executados}", "",
            "Esta seção traz os scripts que conduzem a validação e o código comum a todos os sistemas lineares: "
            "gabarito exato, execução pelo pacote, referências e métricas. Os trechos específicos de cada "
            "cenário estão na seção do cenário.", ""]
    for path, start, stop, cap in EXP.TRECHOS_EXECUCAO:
        doc += listing(path, start, stop, cap, "apêndice")
    if os.path.exists(RUNTESTS):
        with open(RUNTESTS, encoding="utf-8", errors="replace") as fh:
            log = fh.read().rstrip()
        doc += [r"\section{Saída da última execução da suíte}", "",
                r"Conteúdo de \texttt{validation/results/run\_tests.txt}, gravado pela etapa 5 do "
                r"\texttt{run\_all.sh}.", "",
                r"\begin{lstlisting}[numbers=none,title={\texttt{sh run\_tests.sh}}]", log, r"\end{lstlisting}", ""]
    doc.append(r"\end{document}")

    os.makedirs(WORK, exist_ok=True)
    tex = os.path.join(WORK, "relatorio-testes.tex")
    with open(tex, "w", encoding="utf-8") as fh:
        fh.write("\n".join(doc) + "\n")
    for _ in range(2):   # sumario e longtable precisam de duas passadas
        p = subprocess.run(["lualatex", "-interaction=nonstopmode", "-halt-on-error", "relatorio-testes.tex"],
                           cwd=WORK, capture_output=True, text=True, encoding="utf-8", errors="replace")
        if p.returncode != 0:
            tail = "\n".join(p.stdout.splitlines()[-25:])
            raise SystemExit(f"report_pdf: lualatex falhou (veja {WORK}/relatorio-testes.log)\n{tail}")
    shutil.copyfile(os.path.join(WORK, "relatorio-testes.pdf"), PDF)
    print(f"relatorio em PDF: {os.path.relpath(PDF, ROOT)}")


if __name__ == "__main__":
    main()
