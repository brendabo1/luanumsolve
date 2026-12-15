"""Gera os dados dos graficos e as tabelas condensadas dos Resultados do artigo do TCC.

Uso (na raiz do repositorio):  python validation/article_data.py
Reaproveita as metricas de report.py (mesmos resultados de validation/results/*.json), sem executar a
parte que reescreve o relatorio. Saida: docs/tcc/tabelas/fig_*.dat, tab_correcao_erro.tex e
tab_complexos_resumo.tex. Nada e copiado a mao.
"""
import os
import statistics

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
src = os.path.join(root, "validation", "report.py")
code = open(src, encoding="utf-8").read()
code = code[:code.index("\nfindings()\nwrite_markdown()")]
g = {"__name__": "report", "__file__": src}
exec(compile(code, src, "exec"), g)
m, digits, tsci, NEW, BYID, COMPILE = (g[k] for k in ("m", "digits", "tsci", "NEW", "BYID", "COMPILE"))
OUT = g["TAB"]
HEAD = "% Gerado por validation/article_data.py a partir de validation/results. Nao editar.\n"


def save(name, body):
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(HEAD + body)


# Correcao: erro direto nos tres sistemas pequenos
rows = [("CT01-alfa", "sysAlfa", "(1,\\ 2)"), ("CT01-beta", "sysBeta", "(1/9,\\ 4/3,\\ 22/9)"),
        ("CT01-malhas", "malhas", "(25/11,\\ 15/11)")]
save("tab_correcao_erro.tex", "\\begin{tabular}{@{}llccc@{}}\n\\toprule\n"
     "Sistema & Solução exata & \\code{luanumsolve} & Octave & NumPy \\\\\n\\midrule\n"
     + "\n".join(f"\\textit{{{n}}} & ${x}$ & " + " & ".join(tsci(m(c, t, 'fwd')) for t in ("pkg", "oct", "py"))
                 + " \\\\" for c, n, x in rows) + "\n\\bottomrule\n\\end{tabular}\n")

# Hilbert: erro x ordem (erro nulo desenhado em 1e-16, rotulado como 0 no eixo)
for name, var, tool in (("sem", "off", "pkg"), ("com", "auto", "pkg"), ("octave", "off", "oct")):
    pts = [(n, m(f"CT08-hilbert-{n:02d}-{var}", tool, "fwd")) for n in range(4, 13)]
    save(f"fig_hilbert_{name}.dat", "n erro\n" + "\n".join(f"{n} {max(e, 1e-16):.3e}" for n, e in pts) + "\n")

# Algarismos corretos no pior caso de cada familia
fam = dict(g["families"]())
get = lambda ids, t: min(digits(m(i, t, "fwd")) for i in ids if m(i, t, "fwd") is not None)  # noqa: E731
new = lambda ids, t: min(digits(NEW[i][t]) for i in ids if NEW.get(i, {}).get(t) is not None)  # noqa: E731
rand = [i for f, ids in fam.items() if f.startswith("Aleat") for i in ids]
hil = next(ids for f, ids in fam.items() if f.startswith("Hilbert") and "autom" in f)
van = next(ids for f, ids in fam.items() if f.startswith("Vander"))
inv = [c["id"] for c in g["cases_of"]("CT-33") if c["id"].startswith("CT33-hilbert")]
cho = [f"CT34-hilbert-{n:02d}" for n in (4, 6, 8, 10)]
sets = [("al", rand, get), ("va", van, get), ("hi", hil, get), ("in", inv, new), ("ch", cho, new)]
save("fig_algarismos.dat", "f pkg oct py\n" + "\n".join(
    f"{k} " + " ".join(f"{fn(ids, t):.1f}" for t in ("pkg", "oct", "py")) for k, ids, fn in sets) + "\n")
med = {t: [statistics.median(digits(m(i, t, "fwd")) for i in ids) for f, ids in fam.items()
           if f.startswith("Aleat")] for t in ("pkg", "oct", "py")}
print("medianas das aleatorias por ordem:", {t: [round(v, 1) for v in vs] for t, vs in med.items()})
print("ordens: Vandermonde", [BYID[i]["n"] for i in van], "inversa", [BYID[i]["n"] for i in inv])

# Compilacao: as quinze rodadas de cada documento e a mediana
docs = [("minimo", 4), ("com_pacote", 3), ("grande", 2), ("lista", 1)]
save("fig_compila_pontos.dat", "t y\n" + "\n".join(f"{t:.3f} {y}" for d, y in docs for t in COMPILE[d]) + "\n")
save("fig_compila_mediana.dat", "t y\n" + "\n".join(f"{statistics.median(COMPILE[d]):.3f} {y}" for d, y in docs) + "\n")
base = COMPILE["minimo"]
print("medianas:", {d: (round(statistics.median(COMPILE[d]), 3),
                        round(100 * (statistics.median(COMPILE[d]) / statistics.median(base) - 1), 1)) for d, _ in docs},
      "variacao do minimo: %.1f%%" % (100 * (max(base) / min(base) - 1)))

# Complexos mal condicionados: recorte
lines = []
for cid, lab in (("CT18-hilbertc-08-lu", "Hilbert 8"), ("CT18-hilbertc-13-lu", "Hilbert 13"),
                 ("CT18-hilbertc-14-lu", "Hilbert 14"), ("CT18-vanderc-12", "Vandermonde 12")):
    a = g["ill_metrics"](BYID[cid])
    lines.append(f"{lab} & {tsci(a['pkg']['fwd'])} & {g['code_tt'](a['pkg']['code'])}"
                 f"{'$^*$' if a['pkg']['warn'] else ''} & {tsci(a['oct']['fwd'])} & {tsci(a['py']['fwd'])} \\\\")
    print(cid, {t: a[t].get("code") for t in ("pkg", "oct", "py")}, a["pkg"]["fwd"])
save("tab_complexos_resumo.tex", "\\begin{tabular}{@{}lcccc@{}}\n\\toprule\nSistema, $n$ & \\code{luanumsolve} & Código & Octave & "
     "NumPy \\\\\n\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")
print("diagnostico:", g["AGREE_DIAG"], "de", g["TOTAL_DIAG"])
