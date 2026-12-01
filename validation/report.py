#!/usr/bin/env python3
"""Junta os resultados da validacao, aplica os criterios de docs/plano-testes.md e gera:
  docs/relatorio-testes.md      relatorio completo (veredito por cenario, metricas, comparacoes)
  docs/tcc/tabelas/*.tex        tabelas do artigo do TCC (incluidas por \\input)

Uso (na raiz do repositorio): python validation/report.py
So usa a biblioteca padrao. Le validation/cases.json e validation/results/*.json (+ run_tests.txt e
compile.json, se existirem). Metricas dos sistemas reais sao calculadas em aritmetica racional exata.
"""
import json
import math
import os
import re
import statistics
from fractions import Fraction
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import explicacoes as EXP  # noqa: E402  textos do relatorio

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VAL = os.path.join(ROOT, "validation")
RES = os.path.join(VAL, "results")
U = 2.0 ** -53                      # unidade de arredondamento
DOC = os.path.join(ROOT, "docs", "relatorio-testes.md")
TAB = os.path.join(ROOT, "docs", "tcc", "tabelas")


def load(name):
    path = os.path.join(RES, name)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    if isinstance(d.get("results"), list):          # Octave grava lista de structs com "id"
        d["results"] = {r["id"]: r for r in d["results"]}
    return d


CASES = json.load(open(os.path.join(VAL, "cases.json"), encoding="utf-8"))["cases"]
BYID = {c["id"]: c for c in CASES}
PKG = load("luanumsolve.json")
OCT = load("octave.json")
PY = load("python.json")
COLAB = load("python_colab.json")
COMPILE = load("compile.json")
RUNTESTS = None
if os.path.exists(os.path.join(RES, "run_tests.txt")):
    RUNTESTS = open(os.path.join(RES, "run_tests.txt"), encoding="utf-8", errors="replace").read()


def res(tool, cid):
    if tool is None:
        return None
    return tool["results"].get(cid)


# ------------------------------------------------------------------ metricas exatas

def fr(t):
    t = t.strip()
    try:
        return Fraction(int(t))
    except ValueError:
        return Fraction(float(t))


def parse_mat(text):
    return [[fr(t) for t in row.split(",")] for row in text.split(";")]


def parse_vec(text):
    return [fr(t) for t in text.split(",")]


def fnum(v):
    """Texto de numero de uma ferramenta -> float (None se ausente)."""
    if v is None or v == [] or v == "":
        return None
    if isinstance(v, list):
        return complex(float(v[0]) if v[0] is not None else math.nan, float(v[1]) if v[1] is not None else math.nan)
    return float(v)


def xvec(r):
    if not r or not r.get("x"):
        return None
    xs = [fnum(v) for v in r["x"]]
    return None if any(v is None for v in xs) else xs


def linear_metrics(c, x):
    """eta (normwise, exato) e erro direto relativo contra a solucao exata do sistema armazenado."""
    if x is None:
        return None
    A, b = parse_mat(c["A"]), parse_vec(c["b"])
    if any(isinstance(v, complex) or not math.isfinite(v) for v in x):
        return None
    xf = [Fraction(v) for v in x]
    n = len(A)
    r = [b[i] - sum(A[i][j] * xf[j] for j in range(n)) for i in range(n)]
    anorm = max(sum(abs(v) for v in row) for row in A)
    den = anorm * max(abs(v) for v in xf) + max(abs(v) for v in b)
    eta = float(max(abs(v) for v in r) / den) if den else 0.0
    fwd = None
    if c.get("x_exact"):
        xe = [Fraction(t) for t in c["x_exact"]]
        nx = max(abs(v) for v in xe)
        fwd = float(max(abs(xf[i] - xe[i]) for i in range(n)) / nx) if nx else float(max(abs(v) for v in xf))
    return {"eta": eta, "fwd": fwd}


def digits(fwd):
    if fwd is None:
        return None
    return 16.0 if fwd == 0 else min(16.0, max(0.0, -math.log10(fwd)))


# ------------------------------------------------------------------ formatacao

def sci(v, nd=2):
    """Markdown: 1.2e-16."""
    if v is None:
        return "—"
    if isinstance(v, str):
        return v
    if v == 0:
        return "0"
    if 1e-3 <= abs(v) < 1e5:
        return f"{v:.{nd + 1}g}"
    return f"{v:.{nd - 1}e}".replace("e-0", "e-").replace("e+0", "e")


def tsci(v, nd=2):
    """LaTeX com virgula decimal: $1{,}2 \\times 10^{-16}$."""
    if v is None:
        return "---"
    if v == 0:
        return "$0$"
    if 1e-3 <= abs(v) < 1e5:
        s = f"{v:.{nd + 1}g}"
        if "e" not in s:
            return "$" + s.replace(".", "{,}") + "$"
    m, e = f"{v:.{nd - 1}e}".split("e")
    m = m.replace(".", "{,}")
    return f"${m} \\times 10^{{{int(e)}}}$"


def tnum(v, nd=3):
    if v is None:
        return "---"
    s = f"{v:.{nd}g}"
    return s.replace(".", "{,}")


def code_tt(c):
    return "\\code{" + (c or "---") + "}"


# ------------------------------------------------------------------ vereditos

VERDICTS = {}      # ct -> dict(status, detail, rows)
FINDINGS = []      # achados para o relatorio


def verdict(ct, rows, info=False, known_ok=False, note=""):
    """rows: lista de (caso, passou: bool|None, detalhe). None = informativo."""
    judged = [r for r in rows if r[1] is not None]
    fails = [r for r in judged if not r[1]]
    if info or not judged:
        status = "informativo"
    elif not fails:
        status = "aprovado"
    elif known_ok and all(BYID.get(r[0], {}).get("known") for r in fails):
        status = "aprovado (falha conhecida)"
    else:
        status = "reprovado"
    VERDICTS[ct] = {"status": status, "rows": rows, "note": note,
                    "summary": f"{len(judged) - len(fails)}/{len(judged)} casos" if judged else "—"}


def cases_of(ct):
    return [c for c in CASES if c["ct"] == ct]


def tool_code(tool, cid):
    r = res(tool, cid)
    return r.get("code") if r else None


# G1 / G2 / G3 ---------------------------------------------------------------
METRICS = {}   # cid -> {tool: metrics}
for c in CASES:
    if c["kind"] != "linear":
        continue
    METRICS[c["id"]] = {}
    for name, tool in (("pkg", PKG), ("oct", OCT), ("py", PY)):
        r = res(tool, c["id"])
        METRICS[c["id"]][name] = linear_metrics(c, xvec(r)) if r else None
    rp = res(PY, c["id"])
    if rp and rp.get("gesvx"):
        x = xvec(rp["gesvx"])
        METRICS[c["id"]]["gesvx"] = linear_metrics(c, x)


def m(cid, tool, key):
    v = METRICS.get(cid, {}).get(tool)
    return v.get(key) if v else None


def ct01():
    rows = []
    for c in cases_of("CT-01"):
        r, n = res(PKG, c["id"]), c["n"]
        eta, fwd = m(c["id"], "pkg", "eta"), m(c["id"], "pkg", "fwd")
        ok = r["code"] == "ok" and eta is not None and eta <= 10 * n * U and fwd is not None and fwd <= 4 * U
        rows.append((c["id"], ok, f"code={r['code']}, eta={sci(eta)}, erro={sci(fwd)}"))
    verdict("CT-01", rows)


def c_exa(c, fwd, refined):
    n, kinf = c["n"], c.get("kappainf") or math.inf
    if fwd is None:
        return False
    if refined and kinf * U < 0.1:
        return fwd <= 10 * U or fwd <= 10 * n * kinf * U
    return fwd <= 10 * n * kinf * U


def ct02():
    rows = []
    for c in cases_of("CT-02"):
        r, n, cid = res(PKG, c["id"]), c["n"], c["id"]
        eta, fwd = m(cid, "pkg", "eta"), m(cid, "pkg", "fwd")
        refs = [v for v in (m(cid, "oct", "fwd"), m(cid, "py", "fwd")) if v is not None]
        cref = fwd is not None and (fwd <= 10 * n * U or (refs and fwd <= 10 * max(refs)))
        ok = r["code"] == "ok" and eta <= 10 * n * U and c_exa(c, fwd, int(r.get("refine_steps") or 0) > 0) and cref
        rows.append((cid, ok, f"eta={sci(eta)}, erro={sci(fwd)}, Octave={sci(m(cid, 'oct', 'fwd'))}, "
                              f"NumPy={sci(m(cid, 'py', 'fwd'))}, kappa1={sci(c['kappa1'])}"))
    verdict("CT-02", rows)


def from_runtests(ct):
    if not RUNTESTS:
        return None, "run_tests.txt ausente"
    mt = re.search(rf"^\s*{ct}: (ok|FALHOU) \((.*)\)$", RUNTESTS, re.M)
    if not mt:
        return None, "linha nao encontrada em run_tests.txt"
    return mt.group(1) == "ok", mt.group(2)


def ct_from_tests(ct, label):
    ok, detail = from_runtests(ct)
    verdict(ct, [(label, ok, detail)])


def ct04():
    rows = []
    for c in cases_of("CT-04"):
        r = res(PKG, c["id"])
        fwd = m(c["id"], "pkg", "fwd")
        ok = r["code"] == "ok" and fwd is not None and fwd <= U and r.get("swaps") == "1"  # corretamente arredondada
        naive = res(PY, c["id"]) or {}
        rows.append((c["id"], ok, f"x={r['x']}, erro={sci(fwd)}, trocas={r.get('swaps')}, sem pivotamento={naive.get('naive_x')}"))
    verdict("CT-04", rows)


def ct05():
    rows = []
    for c in cases_of("CT-05"):
        r = res(PKG, c["id"])
        others = [tool_code(OCT, c["id"]), tool_code(PY, c["id"])]
        ok = r["code"] == "singular" and "coluna" in (r.get("status") or "") and all(
            o in ("singular", "illcond") for o in others if o)
        rows.append((c["id"], ok, f"code={r['code']} ({r.get('status')}); Octave={others[0]}, SciPy={others[1]}"))
    verdict("CT-05", rows)


def ct06():
    rows = []
    base = res(PKG, "CT06-base")
    for c in cases_of("CT-06"):
        r, cid = res(PKG, c["id"]), c["id"]
        eta, fwd = m(cid, "pkg", "eta"), m(cid, "pkg", "fwd")
        ok = r["code"] == "ok" and eta is not None and eta <= 10 * c["n"] * U and fwd is not None and fwd <= 1e-14
        rows.append((cid, ok, f"eta={sci(eta)}, erro={sci(fwd)} (Octave {sci(m(cid, 'oct', 'fwd'))}, "
                              f"NumPy {sci(m(cid, 'py', 'fwd'))}), rcond={sci(fnum(r.get('rcond')))}"))
    verdict("CT-06", rows)


def ct07():
    rows = []
    for c in cases_of("CT-07"):
        r, cid, n = res(PKG, c["id"]), c["id"], c["n"]
        g = fnum(r.get("growth"))
        go = fnum((res(OCT, cid) or {}).get("growth"))
        ok = g == 2.0 ** (n - 1) and (go is None or go == g)
        rows.append((cid, ok, f"crescimento={sci(g)} (2^{n - 1}={sci(2.0 ** (n - 1))}, Octave {sci(go)}), "
                              f"erro={sci(m(cid, 'pkg', 'fwd'))}"))
    verdict("CT-07", rows, note="Entradas inteiras: com crescimento < 2^53 a eliminacao e exata; o caso documenta o "
                                "crescimento, nao um erro.")


def rcond_quality(c, r):
    rc = fnum(r.get("rcond"))
    k1 = c.get("kappa1")
    if rc is None or not k1:
        return None
    return rc * k1


def ct08_09(ct):
    rows = []
    for c in cases_of(ct):
        r, cid = res(PKG, c["id"]), c["id"]
        k1, n = c.get("kappa1") or math.inf, c["n"]
        fwd = m(cid, "pkg", "fwd")
        refined = c["opts"].get("refine", "auto") != "off" and (r.get("refine_steps") or "0") != "0"
        must_flag = k1 * U >= 0.1
        code_ok = r["code"] in c["expect"]
        warned = bool(r.get("warning"))
        diag_ok = (r["code"] != "ok" or warned) if must_flag else (r["code"] == "ok")
        exa_ok = True if r["code"] == "singular" else c_exa(c, fwd, refined)
        q = rcond_quality(c, r)
        q_ok = True if q is None else abs(math.log10(q)) <= 1
        ok = code_ok and diag_ok and exa_ok and q_ok
        why = []
        if not code_ok:
            why.append(f"codigo esperado {c['expect']}")
        if not diag_ok:
            why.append(f"C-DIAG: kappa1*u={k1 * U:.2g} exige aviso")
        if not exa_ok:
            why.append("C-EXA")
        if not q_ok:
            why.append("rcond fora de 10x")
        rows.append((cid, ok, f"code={r['code']}{' + aviso' if warned else ''}, kappa1={sci(k1)}, rcond*kappa1={sci(q)}, erro={sci(fwd)} "
                              f"(Octave {sci(m(cid, 'oct', 'fwd'))}, NumPy {sci(m(cid, 'py', 'fwd'))})"
                              + (" — " + "; ".join(why) if why else "")))
    verdict(ct, rows)


def ct10():
    c = BYID["CT10-quase-singular"]
    r = res(PKG, c["id"])
    warned = bool(r.get("warning"))
    ok = r["code"] in c["expect"] or (r["code"] == "ok" and warned)  # C-DIAG: illcond/singular ou ok com aviso
    verdict("CT-10", [(c["id"], ok, f"code={r['code']}{' + aviso' if warned else ' (sem aviso)'}, x={r['x']}, rcond={sci(fnum(r.get('rcond')))}, "
                                    f"kappa1={sci(c['kappa1'])}, erro vs sistema armazenado={sci(m(c['id'], 'pkg', 'fwd'))}; "
                                    f"Octave={tool_code(OCT, c['id'])}, SciPy={tool_code(PY, c['id'])}")])


# G4 -------------------------------------------------------------------------
def ct11():
    rows = []
    for c in cases_of("CT-11"):
        r, cid = res(PKG, c["id"]), c["id"]
        k = int(r["iterations"])
        refs = [int(t["iterations"]) for t in (res(OCT, cid), res(PY, cid)) if t and t.get("iterations") is not None]
        ok = r["code"] == "ok" and refs and all(ref <= k <= ref + 3 for ref in refs)
        rows.append((cid, ok, f"iteracoes={k}, referencia Octave/Python={refs}, omega={sci(fnum(r.get('omega')), 5)}"))
    verdict("CT-11", rows, note="Jacobi testa o residuo do iterado anterior na propria varredura (igual a referencia). "
                                "GS/SOR/SSOR usam o residuo parcial da varredura e confirmam com o residuo verdadeiro, "
                                "o que pode atrasar a parada em ate 3 iteracoes (janela de confirmacao).")


def ct12():
    rows = []
    for c in cases_of("CT-12"):
        r, cid = res(PKG, c["id"]), c["id"]
        ro = res(OCT, cid) or {}
        rho = fnum(ro.get("rho_method"))
        expect = "ok" if rho is not None and rho < 1 else "diverged"
        ok = r["code"] in c["expect"] and r["code"] == expect
        rows.append((cid, ok, f"code={r['code']} em {r.get('iterations')} iteracoes, rho(G)={sci(rho, 4)} (Octave)"))
    verdict("CT-12", rows)


def ct13():
    rows = []
    for n in (20, 50):
        a, o = res(PKG, f"CT13-poisson-{n}-auto"), res(PKG, f"CT13-poisson-{n}-otimo")
        wopt = 2 / (1 + math.sin(math.pi / (n + 1)))
        wa = fnum(a.get("omega"))
        ref = [int(t["iterations"]) for t in (res(OCT, f"CT13-poisson-{n}-otimo"), res(PY, f"CT13-poisson-{n}-otimo"))
               if t and t.get("iterations") is not None]
        best = min(ref + [int(o["iterations"])])
        ok = a["code"] == "ok" and abs(wa - wopt) <= 0.01 and int(a["iterations"]) <= 1.2 * best
        rows.append((f"CT13-poisson-{n}", ok, f"omega auto={wa:.5f}, otimo={wopt:.5f}, iteracoes auto={a['iterations']}, "
                                              f"com omega otimo={o['iterations']} (referencias {ref})"))
    verdict("CT-13", rows)


def simple_codes(ct):
    rows = []
    for c in cases_of(ct):
        r = res(PKG, c["id"])
        ok = r["code"] in c["expect"]
        rows.append((c["id"], ok, f"code={r['code']} — {r.get('status')}"))
    return rows


def ct14():
    verdict("CT-14", simple_codes("CT-14"))


# G5 -------------------------------------------------------------------------
def ct15():
    rows = []
    for c in cases_of("CT-15"):
        r, cid = res(PKG, c["id"]), c["id"]
        x, root, tol = fnum(r["x"][0]), float(c["root"]), float(c["tol"])
        err = abs(x - root)
        nominal = math.ceil(math.log2((float(c["b"]) - float(c["a"])) / tol))
        k = int(r["iterations"])
        ok = r["code"] == "ok" and err <= 2 * tol * max(1, abs(root)) and abs(k - nominal) <= 2
        p = res(PY, cid) or {}
        o = res(OCT, cid) or {}
        rows.append((cid, ok, f"raiz={x!r}, erro={sci(err)}, iteracoes={k} (teorico {nominal}; scipy bisect "
                              f"{(p.get('bisect') or {}).get('iterations')}, brentq {(p.get('brentq') or {}).get('iterations')}, "
                              f"fzero {(o.get('fzero') or {}).get('iterations')})"))
    verdict("CT-15", rows)


def ct16():
    rows = []
    for c in cases_of("CT-16"):
        r, cid = res(PKG, c["id"]), c["id"]
        z = fnum(r["x"][0])
        root = complex(float(c["root"][0]), float(c["root"][1]))
        tol = float(c["tol"])
        err = abs(z - root)
        refs = []
        for tool, key in ((OCT, "roots"), (PY, "roots")):
            rr = res(tool, cid)
            if rr and rr.get(key):
                refs.append(min(abs(z - fnum(v)) for v in rr[key]))
        ok = r["code"] == "ok" and err <= tol * (1 + abs(root)) and all(d <= 1e-12 for d in refs)
        rows.append((cid, ok, f"z={z}, erro={sci(err)}, iteracoes={r['iterations']}, distancia a roots()={[sci(d) for d in refs]}"))
    verdict("CT-16", rows, note="A ordem de convergencia empirica nao e medida: o pacote nao expoe o historico do Newton.")


def ct17():
    rows = []
    for c in cases_of("CT-17"):
        r = res(PKG, c["id"])
        ok = r["code"] in c["expect"]
        if ok and r["code"] == "ok" and c.get("root"):
            z = fnum(r["x"][0])
            ok = abs(z - complex(float(c["root"][0]), float(c["root"][1]))) <= 1e-9
        detail = f"code={r['code']} — {r.get('status')}"
        if c.get("known"):
            detail += f" [falha conhecida: {c['known']}]"
        rows.append((c["id"], ok, detail))
    verdict("CT-17", rows)


# G6 -------------------------------------------------------------------------
def cerr(x, ref):
    """Erro direto relativo (norma infinito) de um vetor complexo contra a referencia."""
    if not x:
        return None
    nr = max(abs(v) for v in ref)
    return max(abs(x[i] - ref[i]) for i in range(len(ref))) / nr


def ill_metrics(c):
    """Metricas de um caso complexo mal condicionado para pacote, Octave, NumPy e zgesvx."""
    ref = [complex(float(a), float(b)) for a, b in c["x_float"]]
    out = {}
    for name, tool in (("pkg", PKG), ("oct", OCT), ("py", PY)):
        r = res(tool, c["id"]) or {}
        x = [fnum(v) for v in r["x"]] if r.get("x") else None
        out[name] = {"code": r.get("code"), "rcond": fnum(r.get("rcond")), "fwd": cerr(x, ref),
                     "warn": bool(r.get("warning"))}
    g = (res(PY, c["id"]) or {}).get("gesvx") or {}
    xg = [fnum(v) for v in g["x"]] if g.get("x") else None
    out["gesvx"] = {"code": g.get("code"), "fwd": cerr(xg, ref)}
    return out


def ct18_ill(c):
    """Complexo mal condicionado: mesmos criterios do CT-08, com kappa da matriz equilibrada.
    O pacote fatora D_r A D_c (D_A D no Cholesky); o rcond se refere a ela, como no zgesvx do LAPACK."""
    M = ill_metrics(c)
    p = M["pkg"]
    r = res(PKG, c["id"])
    ke, n = c["kappa1_eq"], c["n"]
    must_flag = ke * U >= 0.1
    code_ok = p["code"] in c["expect"]
    diag_ok = (p["code"] != "ok" or p["warn"]) if must_flag else p["code"] == "ok"
    refined = (r.get("refine_steps") or "0") != "0"
    cc = dict(c, kappainf=c["kappainf"])
    exa_ok = p["code"] in ("singular", "notspd") or c_exa(cc, p["fwd"], refined)
    q = p["rcond"] * ke if p["rcond"] else None
    q_ok = q is None or abs(math.log10(q)) <= 1
    refs = [M[t]["fwd"] for t in ("oct", "py") if M[t]["fwd"] is not None]
    ref_ok = p["fwd"] is None or p["code"] != "ok" or p["fwd"] <= 10 * n * U or (refs and p["fwd"] <= 10 * max(refs))
    why = []
    if not code_ok:
        why.append(f"codigo esperado {c['expect']}")
    if not diag_ok:
        why.append(f"C-DIAG: kappa_eq*u={ke * U:.2g}")
    if not exa_ok:
        why.append("C-EXA")
    if not q_ok:
        why.append("rcond fora de 10x")
    if not ref_ok:
        why.append("C-REF")
    ok = code_ok and diag_ok and exa_ok and q_ok and ref_ok
    detail = (f"code={p['code']}{' + aviso' if p['warn'] else ''}, kappa1={sci(c['kappa1'])}, "
              f"kappa1(eq)={sci(ke)}, rcond*kappa1(eq)={sci(q)}, erro={sci(p['fwd'])} "
              f"(Octave {sci(M['oct']['fwd'])} [{M['oct']['code']}], NumPy {sci(M['py']['fwd'])} [{M['py']['code']}]"
              + (f", zgesvx {sci(M['gesvx']['fwd'])}" if M["gesvx"]["code"] else "") + ")"
              + (" — " + "; ".join(why) if why else ""))
    return c["id"], ok, detail


def ct18_19(ct):
    rows = []
    for c in cases_of(ct):
        r, cid = res(PKG, c["id"]), c["id"]
        if c.get("ill"):
            rows.append(ct18_ill(c))
            continue
        x = [fnum(v) for v in r["x"]] if r.get("x") else None
        if x is None:
            rows.append((cid, False, f"code={r['code']}"))
            continue
        if c.get("x_float"):
            ref = [complex(float(a), float(b)) for a, b in c["x_float"]]
            label = "exata"
        else:
            ref = [fnum(v) for v in res(PY, cid)["x"]]
            label = "NumPy"
        nr = max(abs(v) for v in ref)
        err = max(abs(x[i] - ref[i]) for i in range(len(x))) / nr
        diffs = []
        for tool in (OCT, PY):
            t = res(tool, cid)
            if t and t.get("x"):
                diffs.append(max(abs(x[i] - fnum(t["x"][i])) for i in range(len(x))) / nr)
        ok = r["code"] == "ok" and err <= 10 * c["n"] * 10 * U and all(d <= 1e-13 for d in diffs)
        extra = ""
        if ct == "CT-19":
            ok = ok and all(v.imag == 0 for v in x)
            prop_ok, prop_detail = from_runtests("CT-19")
            if prop_ok is not None:
                rows.append(("test_properties.lua (bit a bit)", prop_ok, prop_detail))
            extra = ", partes imaginarias nulas" if all(v.imag == 0 for v in x) else ", parte imaginaria NAO nula"
        rows.append((cid, ok, f"erro relativo vs referencia {label}={sci(err)}; diferenca para Octave/NumPy="
                              f"{[sci(d) for d in diffs]}{extra}"))
    verdict(ct, rows)


# G7 -------------------------------------------------------------------------
def ct21_22_24():
    if RUNTESTS:
        chain = re.search(r"CHAIN-TESTS: (\d+) ok, (\d+) falhas", RUNTESTS)
        bridge = re.search(r"test_bridge: (\d+) passaram, (\d+) falharam", RUNTESTS)
        amb = re.search(r"TEX-TESTS: (\d+) ok, (\d+) falhas", RUNTESTS)
        cok = bool(chain and chain.group(2) == "0")
        verdict("CT-21", [("test_chaining.tex", cok, chain.group(0) if chain else "sem resultado")])
        bok = bool(bridge and bridge.group(2) == "0")
        verdict("CT-22", [("test_chaining.tex", cok, chain.group(0) if chain else "sem resultado"),
                          ("test_bridge.lua", bok, bridge.group(0) if bridge else "sem resultado")])
        verdict("CT-24", [("test_ambiente.tex", bool(amb and amb.group(2) == "0"), amb.group(0) if amb else "sem resultado")])
    else:
        for ct in ("CT-21", "CT-22", "CT-24"):
            verdict(ct, [("run_tests.txt", None, "ausente: rode sh run_tests.sh")])


def ct23():
    rows = []
    for c in cases_of("CT-23"):
        r = res(PKG, c["id"])
        st = r.get("status") or ""
        located = bool(re.search(r"[Ll]inha|coluna|elemento", st))
        ok = r["code"] in c["expect"] and located and "Erro interno" not in st
        rows.append((c["id"], ok, f"{c['A']!r} | {c['b']!r} -> code={r['code']}: {st}"))
    verdict("CT-23", rows)


# G9 -------------------------------------------------------------------------
# Impacto na escrita: so importa quanto o pacote acrescenta a compilacao do documento.
COMPILE_DOCS = [  # (documento, cenario, conteudo, acrescimo maximo)
    ("lista", "CT-28", "20 sistemas (n de 2 a 10), Gauss, LU, Jacobi e GS, com exibição", 0.10),
    ("com_pacote", "CT-29", "4 sistemas (2×2 e 3×3), um encadeado", 0.10),
    ("grande", "CT-30", "1 sistema 50×50 (maior previsto)", 0.10),
]


def ct28_30():
    rows = []
    base_t = (COMPILE or {}).get("minimo") or []
    if not base_t:
        for _, ct, _, _ in COMPILE_DOCS:
            verdict(ct, [("compile.json", None, "ausente: rode sh validation/run_all.sh")])
        return rows
    base = statistics.median(base_t)
    rows.append(("minimo", "sem o pacote (referência)", base, min(base_t), max(base_t), None))
    failed = (COMPILE or {}).get("failed") or []
    for doc, ct, desc, lim in COMPILE_DOCS:
        t = (COMPILE or {}).get(doc) or []
        if doc in failed:
            verdict(ct, [(doc, False, f"{doc}.tex nao compilou: o tempo medido nao vale (ver build/validation/{doc}.log)")])
            continue
        if not t:
            verdict(ct, [(doc, None, "sem medicao")])
            continue
        med = statistics.median(t)
        extra = (med - base) / base
        rows.append((doc, desc, med, min(t), max(t), extra))
        verdict(ct, [(doc, extra <= lim, f"{desc}: mediana {med:.2f} s contra {base:.2f} s sem o pacote "
                                         f"(acrescimo {100 * extra:+.1f} %, limite {100 * lim:.0f} %)")],
                note="Mediana de 15 compilacoes intercaladas com lualatex, apos aquecimento (tempo de parede), contra o documento minimo sem o pacote.")
    return rows


# G10 e recursos da versao 1.0 (CT-31 a CT-37) ------------------------------------
NEW = {}   # cid -> metricas por ferramenta, usadas na tabela tab_recursos


def rel_err_frac(v, exact):
    """|v - exact| / |exact| em fracoes (v: double; exact: Fraction)."""
    if v is None or not math.isfinite(v):
        return None
    if exact == 0:
        return abs(v)
    return float(abs(Fraction(v) - exact) / abs(exact))


def ct31():
    rows = []
    for c in cases_of("CT-31"):
        r = res(PKG, c["id"])
        rank, ra, free = r.get("rank"), r.get("rank_aug"), r.get("free")
        rank = int(fnum(rank)) if rank is not None else None
        ra = int(fnum(ra)) if ra is not None else None
        free = int(fnum(free)) if free is not None else None
        ok = (r["code"] == "singular" and r.get("class") == c["class"] and rank == c["rank"] and ra == c["rank_aug"]
              and free == c["free"])
        refs = {}
        for name, tool in (("Octave", OCT), ("NumPy", PY)):
            t = res(tool, c["id"]) or {}
            refs[name] = t.get("class") == c["class"] and int(t.get("rank", -1)) == c["rank"]
        NEW[c["id"]] = {"pkg": ok, "oct": refs["Octave"], "py": refs["NumPy"]}
        how = "exata (Bareiss)" if r.get("rank_exact") else "numérica"
        rows.append((c["id"], ok, f"classe={r.get('class')}, posto={rank}/{ra}, livres={free} ({how}); esperado "
                                  f"{c['class']}, posto {c['rank']}/{c['rank_aug']}; Octave "
                                  f"{'concorda' if refs['Octave'] else 'DIVERGE'}, NumPy "
                                  f"{'concorda' if refs['NumPy'] else 'DIVERGE'}"))
    verdict("CT-31", rows)


def ct32():
    rows = []
    for c in cases_of("CT-32"):
        r, n = res(PKG, c["id"]), c["n"]
        exact = Fraction(c["det_exact"])
        d = fnum(r.get("det"))
        err = rel_err_frac(d, exact)
        eo = rel_err_frac(fnum((res(OCT, c["id"]) or {}).get("det")), exact)
        ep = rel_err_frac(fnum((res(PY, c["id"]) or {}).get("det")), exact)
        refs = [v for v in (eo, ep) if v is not None]
        exact_pkg = bool(r.get("det_exact"))
        bound = max(10 * n * (c.get("kappainf") or 1) * U, 10 * max(refs) if refs else 0)
        ok = r["code"] == "ok" and err is not None and ((exact_pkg and err == 0) or (not exact_pkg and err <= bound))
        NEW[c["id"]] = {"pkg": err, "oct": eo, "py": ep, "exact": exact_pkg}
        rows.append((c["id"], ok, f"det={d!r} ({'exato' if exact_pkg else 'pela LU'}), erro relativo={sci(err)} "
                                  f"(Octave {sci(eo)}, NumPy {sci(ep)}), kappa_inf={sci(c.get('kappainf'))}"))
    verdict("CT-32", rows)


def mat_err(X, ref):
    if not X:
        return None
    nr = max(abs(v) for row in ref for v in row)
    return max(abs(fnum(X[i][j]) - ref[i][j]) for i in range(len(ref)) for j in range(len(ref))) / nr


def ct33():
    rows = []
    for c in cases_of("CT-33"):
        r = res(PKG, c["id"])
        o, p = res(OCT, c["id"]) or {}, res(PY, c["id"]) or {}
        if not c.get("inv_float"):
            ok = r["code"] == "singular" and o.get("code") == "singular" and p.get("code") == "singular"
            rows.append((c["id"], ok, f"code={r['code']} ({r.get('status')}); Octave={o.get('code')}, "
                                      f"NumPy={p.get('code')}"))
            continue
        ref = [[float(v) for v in row] for row in c["inv_float"]]
        n = c["n"]
        err, eo, ep = mat_err(r.get("inverse"), ref), mat_err(o.get("inverse"), ref), mat_err(p.get("inverse"), ref)
        refs = [v for v in (eo, ep) if v is not None]
        exa = err is not None and err <= 10 * n * c["kappainf"] * U
        cref = err is not None and (err <= 10 * n * U or (refs and err <= 10 * max(refs)))
        ok = r["code"] == "ok" and exa and cref
        NEW[c["id"]] = {"pkg": err, "oct": eo, "py": ep}
        rows.append((c["id"], ok, f"erro relativo={sci(err)} (Octave {sci(eo)}, NumPy {sci(ep)}), "
                                  f"‖AX−I‖={sci(fnum(r.get('residual')))}, kappa_inf={sci(c['kappainf'])}"))
    verdict("CT-33", rows)


def ct34():
    rows = []
    for c in cases_of("CT-34"):
        r, cid, n = res(PKG, c["id"]), c["id"], c["n"]
        o, p = res(OCT, cid) or {}, res(PY, cid) or {}
        if "notspd" in c["expect"] and c["expect"] == ["notspd"]:
            ok = r["code"] == "notspd" and o.get("code") == "notspd" and p.get("code") == "notspd"
            rows.append((cid, ok, f"code={r['code']} ({r.get('status')}); Octave={o.get('code')}, NumPy={p.get('code')}"))
            continue
        eta, fwd = m(cid, "pkg", "eta"), m(cid, "pkg", "fwd")
        refs = [v for v in (m(cid, "oct", "fwd"), m(cid, "py", "fwd")) if v is not None]
        if r["code"] != "ok":
            ok = r["code"] in c["expect"]
        else:
            refined = int(fnum(r.get("refine_steps")) or 0) > 0
            cref = fwd is not None and (fwd <= 10 * n * U or (refs and fwd <= 10 * max(refs)))
            ok = r["code"] in c["expect"] and eta <= 10 * n * U and c_exa(c, fwd, refined) and cref
        NEW[cid] = {"pkg": fwd, "oct": m(cid, "oct", "fwd"), "py": m(cid, "py", "fwd")}
        rows.append((cid, ok, f"code={r['code']}, eta={sci(eta)}, erro={sci(fwd)} (Octave chol "
                              f"{sci(m(cid, 'oct', 'fwd'))}, SciPy cho_solve {sci(m(cid, 'py', 'fwd'))}), "
                              f"kappa1={sci(c['kappa1'])}"))
    verdict("CT-34", rows)


def vec_err_dec(x, xref):
    """Erro relativo (norma infinito) de x (doubles, reais ou complexos) contra referencia em texto decimal."""
    from decimal import Decimal
    if not x:
        return None
    if isinstance(xref[0], list):
        ref = [complex(float(a), float(b)) for a, b in xref]
        refd = [(Decimal(a), Decimal(b)) for a, b in xref]
        num = max(float(((Decimal(x[i].real) - refd[i][0]) ** 2 + (Decimal(x[i].imag) - refd[i][1]) ** 2).sqrt())
                  for i in range(len(ref)))
        return num / max(abs(v) for v in ref)
    refd = [Decimal(v) for v in xref]
    return float(max(abs(Decimal(x[i]) - refd[i]) for i in range(len(refd))) / max(abs(v) for v in refd))


def ct35():
    rows = []
    for c in cases_of("CT-35"):
        r, n = res(PKG, c["id"]), c["n"]
        errs = {}
        for name, tool in (("pkg", PKG), ("oct", OCT), ("py", PY)):
            t = res(tool, c["id"]) or {}
            errs[name] = vec_err_dec(xvec(t), c["x_ref"])
        refs = [v for v in (errs["oct"], errs["py"]) if v is not None]
        err = errs["pkg"]
        ok = (r["code"] == "ok" and err is not None and err <= 10 * n * c["kappainf"] * U
              and (err <= 10 * n * U or (refs and err <= 10 * max(refs))))
        NEW[c["id"]] = errs
        rows.append((c["id"], ok, f"erro relativo contra o sistema pretendido={sci(err)} (Octave {sci(errs['oct'])}, "
                                  f"NumPy {sci(errs['py'])}), kappa_inf={sci(c['kappainf'])}"))
    verdict("CT-35", rows)


def ct36():
    rows = []
    pairs = {}
    for c in cases_of("CT-36"):
        pairs.setdefault(c["pair"], {})[c["mode"]] = c
    for pair, d in pairs.items():
        a, e = d["auto"], d["explicita"]
        ra, re_ = res(PKG, a["id"]), res(PKG, e["id"])
        roots = [complex(float(x), float(y)) for x, y in a["roots_ref"]]
        za, ze = fnum(ra["x"][0]) if ra.get("x") else None, fnum(re_["x"][0]) if re_.get("x") else None
        tol = float(a["tol"])
        if za is None or ze is None:
            rows.append((pair, False, f"auto={ra['code']}, informada={re_['code']}"))
            continue
        root = min(roots, key=lambda z: abs(z - za))
        err = abs(za - root)
        ka, ke = int(fnum(ra["iterations"])), int(fnum(re_["iterations"]))
        dist = abs(za - ze) / (1 + abs(root))
        refd = []
        for tool in (OCT, PY):
            t = res(tool, a["id"]) or {}
            if t.get("roots"):
                refd.append(min(abs(za - fnum(v)) for v in t["roots"]))
        ok = (ra["code"] == "ok" and re_["code"] == "ok" and err <= tol * (1 + abs(root)) and abs(ka - ke) <= 1
              and dist <= 1e-14 and all(x <= 1e-12 for x in refd))
        NEW[pair] = {"pkg": err, "same_iter": ka == ke}
        rows.append((pair, ok, f"{a['f']} a partir de {a['z0']}: raiz={za}, erro={sci(err)}; iteracoes automatica="
                               f"{ka}, informada={ke}; diferenca entre as duas={sci(dist)}"
                               + (f"; distancia a roots()={[sci(x) for x in refd]}" if refd else "")))
    verdict("CT-36", rows)


def ct37():
    rows = []
    for c in cases_of("CT-37"):
        r, cid, n = res(PKG, c["id"]), c["id"], c["n"]
        x = [fnum(v) for v in r["x"]] if r.get("x") else None
        errs = {"pkg": vec_err_dec(x, c["x_ref"])}
        for name, tool in (("oct", OCT), ("py", PY)):
            t = res(tool, cid) or {}
            xt = [fnum(v) for v in t["x"]] if t.get("x") else None
            if xt and not isinstance(xt[0], complex):
                xt = [complex(v, 0) for v in xt]
            errs[name] = vec_err_dec(xt, c["x_ref"])
        refs = [v for v in (errs["oct"], errs["py"]) if v is not None]
        err = errs["pkg"]
        lim = 4 * U if c.get("polar_read") else 10 * n * 100 * U
        ok = r["code"] == "ok" and err is not None and (err <= lim or (refs and err <= 10 * max(refs)))
        NEW[cid] = errs
        rows.append((cid, ok, f"{c['note']}: erro relativo contra o valor exato={sci(err)} (Octave {sci(errs['oct'])}, "
                              f"NumPy {sci(errs['py'])})"))
    verdict("CT-37", rows)


# ------------------------------------------------------------------ execucao dos vereditos
ct01(); ct02()
ct_from_tests("CT-03", "test_properties.lua")
ct04(); ct05(); ct06(); ct07()
ct08_09("CT-08"); ct08_09("CT-09"); ct10()
ct11(); ct12(); ct13(); ct14()
ct15(); ct16(); ct17()
ct18_19("CT-18"); ct18_19("CT-19")
ct_from_tests("CT-20", "test_properties.lua")
ct21_22_24(); ct23()
for ct in ("CT-25", "CT-26"):
    ct_from_tests(ct, "test_properties.lua")
# CT-27: denso == esparso e, desde o caminho complexo completo, real == complexo (Im = 0)
_rows27 = []
for _ct, _label in (("CT-27", "denso x esparso"), ("CT-27c", "real x complexo (iterativos)")):
    _ok, _detail = from_runtests(_ct)
    _rows27.append((_label, _ok, _detail))
verdict("CT-27", _rows27)
COMPILE_ROWS = ct28_30()
ct31(); ct32(); ct33(); ct34(); ct35(); ct36(); ct37()

GROUPS = [
    ("G1", "Correção dos métodos diretos", ["CT-01", "CT-02", "CT-03", "CT-34"]),
    ("G2", "Robustez e pivotamento", ["CT-04", "CT-05", "CT-06", "CT-07"]),
    ("G3", "Condicionamento e refinamento", ["CT-08", "CT-09", "CT-10"]),
    ("G4", "Métodos iterativos", ["CT-11", "CT-12", "CT-13", "CT-14"]),
    ("G5", "Equações escalares", ["CT-15", "CT-16", "CT-17", "CT-36"]),
    ("G6", "Sistemas complexos", ["CT-18", "CT-19", "CT-37"]),
    ("G7", "Encadeamento e integração com o TeX", ["CT-20", "CT-21", "CT-22", "CT-23", "CT-24", "CT-35"]),
    ("G8", "Propriedades", ["CT-25", "CT-26", "CT-27"]),
    ("G9", "Impacto na compilação", ["CT-28", "CT-29", "CT-30"]),
    ("G10", "Classificação, determinante e inversa", ["CT-31", "CT-32", "CT-33"]),
]
SHORT = {"G1": "Correção", "G2": "Robustez", "G3": "Condicionamento", "G4": "Iterativos", "G5": "Equações",
         "G6": "Complexos", "G7": "Encadeamento e \\TeX{}", "G8": "Propriedades", "G9": "Compilação",
         "G10": "Classificação, det. e inversa"}
TITLES = {
    "CT-01": "Sistemas pequenos com solução racional", "CT-02": "Aleatórios inteiros n = 5 a 50",
    "CT-03": "Vários lados direitos; Gauss ≡ LU", "CT-04": "Pivô nulo e pivô 1e-20",
    "CT-05": "Singular exato e posto deficiente", "CT-06": "Escalas extremas de linhas e colunas",
    "CT-07": "Crescimento de Wilkinson", "CT-08": "Hilbert n = 2 a 13, com e sem refino",
    "CT-09": "Vandermonde n = 4 a 10", "CT-10": "Quase singular (κ ≈ 4e15)",
    "CT-11": "Tridiagonal n = 20: Jacobi, GS, SOR, SSOR", "CT-12": "Burden & Faires: convergência oposta",
    "CT-13": "Poisson 1D: ω automático × ótimo", "CT-14": "Códigos de parada",
    "CT-15": "Bisseção", "CT-16": "Newton complexo", "CT-17": "Falhas das equações",
    "CT-18": "Sistemas complexos", "CT-19": "Real pelo caminho complexo", "CT-20": "Ida e volta do valor cru",
    "CT-21": "Encadeamento no documento", "CT-22": "Valor indisponível ou desatualizado",
    "CT-23": "Entradas inválidas", "CT-24": "babel brazilian + hyperref + siunitx",
    "CT-25": "Escala por 2^k (bit a bit)", "CT-26": "Permutação de linhas", "CT-27": "Iterativo denso ≡ esparso",
    "CT-28": "Lista de exercícios (20 sistemas)", "CT-29": "Documento típico (4 sistemas)", "CT-30": "Maior sistema previsto (n = 50)",
    "CT-31": "Classificação pelo posto", "CT-32": "Determinante", "CT-33": "Matriz inversa",
    "CT-34": "Cholesky real", "CT-35": "Frações e expressões nas matrizes", "CT-36": "Newton com derivada automática",
    "CT-37": "Forma polar",
}


# ------------------------------------------------------------------ concordancia de diagnostico (G1-G3)
def diagnosis_agreement():
    total = agree = 0
    diverg = []
    for c in CASES:
        if c["kind"] != "linear" or c["ct"] not in ("CT-01", "CT-02", "CT-04", "CT-05", "CT-06", "CT-07", "CT-08",
                                                     "CT-09", "CT-10") or not c["id"].endswith(("", )):
            continue
        if c["ct"] == "CT-08" and c["id"].endswith("-off"):
            continue      # mesmo sistema da variante -auto
        p, o = tool_code(PKG, c["id"]), tool_code(OCT, c["id"])
        if o is None:
            continue
        total += 1
        same = (p == "ok") == (o == "ok")
        agree += same
        if not same or p != o:
            diverg.append((c["id"], p, o, tool_code(PY, c["id"])))
    return total, agree, diverg


TOTAL_DIAG, AGREE_DIAG, DIVERG = diagnosis_agreement()


# ------------------------------------------------------------------ relatorio Markdown
def write_markdown():
    L = []
    env_pkg, env_oct, env_py = PKG["env"], (OCT or {}).get("env", {}), (PY or {}).get("env", {})
    passed = sum(1 for v in VERDICTS.values() if v["status"].startswith("aprovado"))
    failed = [k for k, v in VERDICTS.items() if v["status"] == "reprovado"]
    L.append("# Relatório de testes do `luanumsolve`\n")
    L.append("Gerado por `validation/report.py` a partir de `validation/results/`. Plano e critérios: "
             "[`plano-testes.md`](plano-testes.md). **Não edite à mão**: rode `sh validation/run_all.sh`.\n")
    L.append("## Ambiente\n")
    L.append(f"- luanumsolve {env_pkg.get('version')} (LuaTeX {env_pkg.get('luatex')}, {env_pkg.get('lua')})")
    if env_oct:
        L.append(f"- GNU Octave {env_oct.get('octave')} ({env_oct.get('blas', '').split(' (')[0]})")
    if env_py:
        L.append(f"- Python {env_py.get('python')}, NumPy {env_py.get('numpy')}, SciPy {env_py.get('scipy')}, "
                 f"mpmath {env_py.get('mpmath')} ({env_py.get('platform')})")
    if COLAB:
        L.append(f"- Colab: Python {COLAB['env'].get('python')}, NumPy {COLAB['env'].get('numpy')}, "
                 f"SciPy {COLAB['env'].get('scipy')}")
    L.append(f"- Banco de casos: {len(CASES)} casos (semente fixa), gabarito em aritmética racional exata.\n")
    L.append("## Resumo\n")
    L.append(f"**{passed} de {len(VERDICTS)} cenários aprovados**"
             + (f"; reprovados: {', '.join(failed)}." if failed else ".")
             + f" Concordância de diagnóstico com o Octave (ok × não ok) em G1–G3: "
               f"**{AGREE_DIAG}/{TOTAL_DIAG}** ({100 * AGREE_DIAG / max(TOTAL_DIAG, 1):.0f} %).\n")
    L.append("| Grupo | Cenário | Descrição | Casos | Veredito |")
    L.append("|---|---|---|---|---|")
    for g, gname, cts in GROUPS:
        for ct in cts:
            v = VERDICTS.get(ct, {"status": "não executado", "summary": "—"})
            L.append(f"| {g} | {ct} | {TITLES[ct]} | {v['summary']} | {v['status']} |")
    L.append("")
    L.append("## Achados\n")
    for f in FINDINGS:
        L.append(f"- {f}")
    L.append("")
    L.append("## Como ler este relatório\n")
    L.append(EXP.COMO_LER)
    L.append("## Detalhe por cenário\n")
    L.append("Cada cenário traz por que existe, como foi feito, o critério de aprovação, os resultados caso a "
             "caso e como lê-los.\n")
    for g, gname, cts in GROUPS:
        L.append(f"### {g}. {gname}\n")
        if g in EXP.GRUPOS:
            L.append(EXP.GRUPOS[g] + "\n")
        for ct in cts:
            v = VERDICTS.get(ct)
            if not v:
                continue
            L.append(f"#### {ct}. {TITLES[ct]}: {v['status']} ({v['summary']})\n")
            e = EXP.CENARIOS.get(ct, {})
            for key, label in (("porque", "Por que"), ("como", "Como foi feito"), ("criterio", "Critério")):
                if e.get(key):
                    L.append(f"**{label}.** {e[key]}\n")
            if v["note"]:
                L.append(f"> {v['note']}\n")
            L.append("**Resultados.**\n")
            for case, ok, detail in v["rows"]:
                mark = "—" if ok is None else ("✅" if ok else "❌")
                L.append(f"- {mark} `{case}`: {detail}")
            L.append("")
            if e.get("leitura") and e["leitura"] != "—":
                L.append(f"**Como ler.** {e['leitura']}\n")
            fails = [r[0] for r in v["rows"] if r[1] is False]
            if v["status"] == "reprovado":
                L.append(f"**Conclusão.** Reprovado em {len(fails)} caso(s): {', '.join(f'`{c}`' for c in fails)}. "
                         "Ver Achados.\n")
            elif v["status"].startswith("aprovado"):
                L.append("**Conclusão.** Todos os casos julgados atendem ao critério"
                         + (" (a falha conhecida está registrada e não reprova o cenário)." if "conhecida" in v["status"]
                            else ".") + "\n")
    L.append("## Comparação de precisão (G1–G3)\n")
    L.append("Algarismos corretos = −log₁₀(erro direto relativo) contra a solução exata do sistema armazenado "
             "(16 = exato).\n")
    L.append("| Família | Casos | luanumsolve (mín / mediana) | Octave (mín / mediana) | NumPy (mín / mediana) | LAPACK dgesvx (mín / mediana) |")
    L.append("|---|---|---|---|---|---|")
    for fam, ids in families():
        cols = []
        for tool in ("pkg", "oct", "py", "gesvx"):
            ds = [digits(m(i, tool, "fwd")) for i in ids if m(i, tool, "fwd") is not None]
            cols.append(f"{min(ds):.1f} / {statistics.median(ds):.1f}" if ds else "—")
        L.append(f"| {fam} | {len(ids)} | " + " | ".join(cols) + " |")
    L.append("")
    if DIVERG:
        L.append("Casos em que os códigos diferem (luanumsolve / Octave / SciPy):\n")
        for cid, p, o, py in DIVERG:
            L.append(f"- `{cid}`: {p} / {o} / {py}")
        L.append("")
    L.append("## Impacto na compilação (CT-28 a CT-30)\n")
    L.append("| Documento | Conteúdo | Mediana (s) | Faixa (s) | Acréscimo |")
    L.append("|---|---|---|---|---|")
    for doc, desc, med, lo, hi, extra in COMPILE_ROWS:
        L.append(f"| `{doc}.tex` | {desc} | {med:.2f} | {lo:.2f}–{hi:.2f} | "
                 + ("—" if extra is None else f"{100 * extra:+.1f} %") + " |")
    L.append("\nUma compilação de aquecimento e 15 rodadas intercaladas dos 4 documentos com `lualatex` (tempo de "
             "parede). O tempo de uma chamada isolada "
             "não é métrica do pacote: o que importa para quem escreve é o acréscimo na compilação.\n")
    os.makedirs(os.path.dirname(DOC), exist_ok=True)
    with open(DOC, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")


def families():
    fams = []
    for n in (5, 10, 20, 50):
        fams.append((f"Aleatória inteira n = {n}", [c["id"] for c in cases_of("CT-02") if c["n"] == n]))
    fams.append(("Hilbert n = 2–11 (sem refino)", [c["id"] for c in cases_of("CT-08")
                                                    if c["id"].endswith("-off") and c["n"] <= 11]))
    fams.append(("Hilbert n = 2–11 (refino automático)", [c["id"] for c in cases_of("CT-08")
                                                          if c["id"].endswith("-auto") and c["n"] <= 11]))
    fams.append(("Vandermonde n = 4–10", [c["id"] for c in cases_of("CT-09")]))
    fams.append(("Escalas extremas", [c["id"] for c in cases_of("CT-06")]))
    return fams


# ------------------------------------------------------------------ tabelas LaTeX
def write_tables():
    os.makedirs(TAB, exist_ok=True)
    head = "% Gerado por validation/report.py. Nao editar.\n"

    def save(name, body):
        with open(os.path.join(TAB, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(head + body)

    # Correcao (CT-01)
    names = {"CT01-alfa": "\\textit{sysAlfa}", "CT01-beta": "\\textit{sysBeta}", "CT01-malhas": "\\textit{malhas}"}
    lines = []
    for cid, label in names.items():
        r = res(PKG, cid)
        sol = ",\\ ".join(tnum(float(v), 12) for v in r["x"])
        lines.append(f"{label} & $({sol})$ & {tsci(m(cid, 'pkg', 'eta'))} & {tsci(m(cid, 'pkg', 'fwd'))} & "
                     f"{tsci(m(cid, 'oct', 'fwd'))} & {tsci(m(cid, 'py', 'fwd'))} & {tsci(fnum(r['rcond']))} \\\\")
    save("tab_correcao.tex", "\\begin{tabular}{lcccccc}\n\\toprule\n"
         "Sistema & Solução (12 algarismos) & $\\eta$ & Erro & Erro Octave & Erro NumPy & rcond \\\\\n\\midrule\n"
         + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

    # Pivotamento (CT-04, CT-05)
    rows = [("CT04-pivo-nulo", "$\\begin{pmatrix}0&1\\\\1&0\\end{pmatrix}$", "$(2,\\ 3)$"),
            ("CT04-pivo-1e-20", "$\\begin{pmatrix}10^{-20}&1\\\\1&1\\end{pmatrix}$", "$(1,\\ 2)$"),
            ("CT05-singular-2x2", "$\\begin{pmatrix}1&2\\\\2&4\\end{pmatrix}$", "$(1,\\ 2)$")]
    lines = []
    for cid, A, b in rows:
        r = res(PKG, cid)
        naive = (res(PY, cid) or {}).get("naive_x", "---") if cid.startswith("CT04") else "---"
        if cid.startswith("CT04") and naive is None:
            naive = "falha"
        nv = naive if isinstance(naive, str) else "$(" + ",\\ ".join(tnum(float(v), 6) for v in naive) + ")$"
        x = "$(" + ",\\ ".join(tnum(float(v), 6) for v in r["x"]) + ")$" if r.get("x") else "---"
        lines.append(f"{A} & {b} & {nv} & {x} & {code_tt(r['code'])} & {code_tt(tool_code(OCT, cid))} \\\\")
    save("tab_pivot.tex", "\\begin{tabular}{@{}cccccc@{}}\n\\toprule\n"
         "$A$ & $b$ & Sem pivot. & \\code{luanumsolve} & Código & Octave \\\\\n\\midrule\n"
         + "\n\\addlinespace[4pt]\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

    # Hilbert (CT-08)
    lines = []
    for n in range(2, 14):
        off, auto = res(PKG, f"CT08-hilbert-{n:02d}-off"), res(PKG, f"CT08-hilbert-{n:02d}-auto")
        c = BYID[f"CT08-hilbert-{n:02d}-off"]
        o = res(OCT, f"CT08-hilbert-{n:02d}-off") or {}
        if n not in (4, 6, 8, 10, 11, 12, 13):
            continue
        lines.append(f"{n} & {tsci(c['kappa1'])} & {tsci(fnum(off.get('rcond')))} & {tsci(fnum(o.get('rcond')))} & "
                     f"{tsci(m(c['id'], 'pkg', 'fwd'))} & {tsci(m(f'CT08-hilbert-{n:02d}-auto', 'pkg', 'fwd'))} & "
                     f"{tsci(m(c['id'], 'oct', 'fwd'))} & {auto.get('refine_steps') or '---'} & {code_tt(auto['code'])} \\\\")
    save("tab_hilbert.tex", "\\begin{tabular}{@{}ccccccccc@{}}\n\\toprule\n"
         "$n$ & $\\kappa_1$ exato & rcond & rcond Oct. & Erro s/ ref. & Erro c/ ref. & Erro Oct. & Pas. & Código \\\\\n"
         "\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

    # Complexos mal condicionados (CT-18)
    lines = []
    for n in (4, 8, 12, 13, 14, 15, 16):
        lu, ch = BYID[f"CT18-hilbertc-{n:02d}-lu"], BYID[f"CT18-hilbertc-{n:02d}-cholesky"]
        a, b = ill_metrics(lu), ill_metrics(ch)
        lines.append(f"Hilbert compl. {n} & {tsci(lu['kappa1'])} & {tsci(lu['kappa1_eq'])} & "
                     f"{tsci(a['pkg']['fwd'])} & {code_tt(a['pkg']['code'])}{'$^*$' if a['pkg']['warn'] else ''} & "
                     f"{tsci(b['pkg']['fwd'])} & {code_tt(b['pkg']['code'])}{'$^*$' if b['pkg']['warn'] else ''} & "
                     f"{tsci(a['oct']['fwd'])} & {tsci(a['py']['fwd'])} \\\\")
    for n in (8, 10, 12):
        c = BYID[f"CT18-vanderc-{n:02d}"]
        a = ill_metrics(c)
        lines.append(f"Vandermonde compl. {n} & {tsci(c['kappa1'])} & {tsci(c['kappa1_eq'])} & "
                     f"{tsci(a['pkg']['fwd'])} & {code_tt(a['pkg']['code'])}{'$^*$' if a['pkg']['warn'] else ''} & "
                     f"--- & --- & {tsci(a['oct']['fwd'])} & {tsci(a['py']['fwd'])} \\\\")
    c = BYID["CT18-quase-singular"]
    a = ill_metrics(c)
    lines.append(f"Quase singular 2 & {tsci(c['kappa1'])} & {tsci(c['kappa1_eq'])} & "
                 f"{tsci(a['pkg']['fwd'])} & {code_tt(a['pkg']['code'])}{'$^*$' if a['pkg']['warn'] else ''} & "
                 f"--- & --- & {tsci(a['oct']['fwd'])} & {tsci(a['py']['fwd'])} \\\\")
    save("tab_complexos.tex", "\\begin{tabular}{@{}lcccccccc@{}}\n\\toprule\n"
         "Sistema, $n$ & $\\kappa_1$ & $\\kappa_1$ equil. & Erro LU & Código & Erro Chol. & Código & "
         "Erro Oct. & Erro NumPy \\\\\n\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

    # Comparacao agregada
    lines = []
    short = {"Aleatória inteira n = ": "Aleatória $n={}$", "Hilbert n = 2–11 (sem refino)": "Hilbert, sem refino",
             "Hilbert n = 2–11 (refino automático)": "Hilbert, com refino", "Vandermonde n = 4–10": "Vandermonde",
             "Escalas extremas": "Escalas extremas"}
    for fam, ids in families():
        label = fam
        if fam.startswith("Aleatória inteira n = "):
            label = short["Aleatória inteira n = "].format(fam.split("= ")[1])
        else:
            label = short.get(fam, fam)
        cols = []
        for tool in ("pkg", "oct", "py"):
            ds = [digits(m(i, tool, "fwd")) for i in ids if m(i, tool, "fwd") is not None]
            cols.append((f"{min(ds):.1f} / {statistics.median(ds):.1f}").replace(".", "{,}") if ds else "---")
        lines.append(f"{label} & {len(ids)} & " + " & ".join(cols) + " \\\\")
    save("tab_comparacao.tex", "\\begin{tabular}{@{}lcccc@{}}\n\\toprule\n"
         "Família & Casos & \\code{luanumsolve} & Octave & NumPy \\\\\n\\midrule\n"
         + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

    # Iterativos (CT-11)
    lines = []
    for cid, label in (("CT11-jacobi", "Jacobi"), ("CT11-gauss-seidel", "Gauss-Seidel"), ("CT11-sor", "SOR"),
                       ("CT11-ssor", "SSOR")):
        r = res(PKG, cid)
        o, p = res(OCT, cid) or {}, res(PY, cid) or {}
        lines.append(f"{label} & {r['iterations']} & {o.get('iterations', '---')} & {p.get('iterations', '---')} & "
                     f"{tnum(fnum(o.get('rho_method')), 3)} \\\\")
    w = fnum(res(PKG, "CT11-sor")["omega"])
    save("tab_iterativos.tex", "\\begin{tabular}{@{}lcccc@{}}\n\\toprule\n"
         "Método & \\code{luanumsolve} & Ref. Octave & Ref. Python & $\\rho(G)$ \\\\\n\\midrule\n"
         + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n"
         + f"% omega (SOR/SSOR) = {w!r}\n")

    # Equacoes (CT-15, CT-16)
    lines = []
    for c in cases_of("CT-15"):
        r, p, o = res(PKG, c["id"]), res(PY, c["id"]) or {}, res(OCT, c["id"]) or {}
        err = abs(fnum(r["x"][0]) - float(c["root"]))
        f = c["f"].replace("*", "").replace("exp(x)", "e^{x}").replace("cos(x)", "\\cos x")
        lines.append(f"${f} = 0$ & {tsci(err)} & {r['iterations']} & {(p.get('bisect') or {}).get('iterations', '---')} & "
                     f"{(p.get('brentq') or {}).get('iterations', '---')} & {(o.get('fzero') or {}).get('iterations', '---')} \\\\")
    save("tab_equacoes.tex", "\\begin{tabular}{@{}lccccc@{}}\n\\toprule\n"
         "Equação & Erro & Bisseção & \\code{bisect} & \\code{brentq} & \\code{fzero} \\\\\n\\midrule\n"
         + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

    # Impacto na compilacao
    short = {"minimo": "Sem o pacote", "lista": "Lista: 20 sistemas, $n \\le 10$",
             "com_pacote": "Típico: 4 sistemas", "grande": "Um sistema $50 \\times 50$"}
    lines = []
    for doc, desc, med, lo, hi, extra in COMPILE_ROWS:
        pct = "---" if extra is None else f"{100 * extra:+.1f}".replace(".", "{,}") + "\\%"
        lines.append(f"{short[doc]} & {tnum(med, 3)} & {pct} \\\\")
    save("tab_compilacao.tex", "\\begin{tabular}{@{}lcc@{}}\n\\toprule\n"
         "Documento & Mediana (s) & Acréscimo \\\\\n\\midrule\n"
         + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")

    # Recursos da versao 1.0 (CT-31 a CT-37): acertos ou algarismos corretos (minimo)
    def dig_min(ids, tool):
        ds = [digits(NEW[i][tool]) for i in ids if NEW.get(i, {}).get(tool) is not None]
        return (f"{min(ds):.1f}".replace(".", "{,}")) if ds else "---"

    def hits(ids, tool):
        vals = [NEW[i][tool] for i in ids if i in NEW]
        return f"{sum(1 for v in vals if v)}/{len(vals)}"

    ids = lambda ct, pre="": [c["id"] for c in cases_of(ct) if c["id"].startswith(pre)]  # noqa: E731
    pairs36 = sorted({c["pair"] for c in cases_of("CT-36")})
    exact32 = [i for i in ids("CT-32", "CT32-inteira") if NEW.get(i, {}).get("exact")]
    lines = [
        f"Classificação (posto) & {len(ids('CT-31'))} & {hits(ids('CT-31'), 'pkg')} & {hits(ids('CT-31'), 'oct')} & "
        f"{hits(ids('CT-31'), 'py')} \\\\",
        f"Determinante, inteiros$^\\dagger$ & {len(ids('CT-32', 'CT32-inteira'))} & "
        f"{dig_min(ids('CT-32', 'CT32-inteira'), 'pkg')} & {dig_min(ids('CT-32', 'CT32-inteira'), 'oct')} & "
        f"{dig_min(ids('CT-32', 'CT32-inteira'), 'py')} \\\\",
        f"Determinante, decimais & {len(ids('CT-32', 'CT32-decimal'))} & {dig_min(ids('CT-32', 'CT32-decimal'), 'pkg')} & "
        f"{dig_min(ids('CT-32', 'CT32-decimal'), 'oct')} & {dig_min(ids('CT-32', 'CT32-decimal'), 'py')} \\\\",
        f"Inversa, aleatórias & {len(ids('CT-33', 'CT33-aleatoria'))} & {dig_min(ids('CT-33', 'CT33-aleatoria'), 'pkg')} & "
        f"{dig_min(ids('CT-33', 'CT33-aleatoria'), 'oct')} & {dig_min(ids('CT-33', 'CT33-aleatoria'), 'py')} \\\\",
        f"Inversa, Hilbert $n = 4$--$10$ & {len(ids('CT-33', 'CT33-hilbert'))} & "
        f"{dig_min(ids('CT-33', 'CT33-hilbert'), 'pkg')} & {dig_min(ids('CT-33', 'CT33-hilbert'), 'oct')} & "
        f"{dig_min(ids('CT-33', 'CT33-hilbert'), 'py')} \\\\",
        f"Cholesky, aleatórias SPD & {len(ids('CT-34', 'CT34-spd'))} & {dig_min(ids('CT-34', 'CT34-spd'), 'pkg')} & "
        f"{dig_min(ids('CT-34', 'CT34-spd'), 'oct')} & {dig_min(ids('CT-34', 'CT34-spd'), 'py')} \\\\",
        f"Cholesky, Hilbert $n = 4$--$10$ & 4 & "
        f"{dig_min([f'CT34-hilbert-{n:02d}' for n in (4, 6, 8, 10)], 'pkg')} & "
        f"{dig_min([f'CT34-hilbert-{n:02d}' for n in (4, 6, 8, 10)], 'oct')} & "
        f"{dig_min([f'CT34-hilbert-{n:02d}' for n in (4, 6, 8, 10)], 'py')} \\\\",
        f"Frações e expressões & {len(ids('CT-35'))} & {dig_min(ids('CT-35'), 'pkg')} & {dig_min(ids('CT-35'), 'oct')} & "
        f"{dig_min(ids('CT-35'), 'py')} \\\\",
        f"Forma polar & {len(ids('CT-37'))} & {dig_min(ids('CT-37'), 'pkg')} & {dig_min(ids('CT-37'), 'oct')} & "
        f"{dig_min(ids('CT-37'), 'py')} \\\\",
        f"Newton, derivada automática$^\\ddagger$ & {len(pairs36)} & {hits(pairs36, 'same_iter')} & --- & --- \\\\",
    ]
    save("tab_recursos.tex", "\\begin{tabular}{@{}lcccc@{}}\n\\toprule\n"
         "Recurso & Casos & \\code{luanumsolve} & Octave & NumPy \\\\\n\\midrule\n"
         + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n"
         + f"% inteiros com determinante exato (Bareiss) no pacote: {len(exact32)} de "
           f"{len(ids('CT-32', 'CT32-inteira'))}\n")

    # Resumo da suite
    lines = []
    for g, gname, cts in GROUPS:
        ap = sum(1 for ct in cts if VERDICTS.get(ct, {}).get("status", "").startswith("aprovado"))
        inf = sum(1 for ct in cts if VERDICTS.get(ct, {}).get("status") == "informativo")
        rep = [ct for ct in cts if VERDICTS.get(ct, {}).get("status") == "reprovado"]
        lines.append(f"{g} & {SHORT[g]} & {len(cts)} & {ap} & {', '.join(rep) if rep else '---'} \\\\")
    save("tab_resumo.tex", "\\begin{tabular}{@{}llccl@{}}\n\\toprule\n"
         "Grupo & Aspecto & Cen. & Aprov. & Reprovados \\\\\n\\midrule\n"
         + "\n".join(lines) + "\n\\bottomrule\n\\end{tabular}\n")


# ------------------------------------------------------------------ achados automaticos
def findings():
    c10 = res(PKG, "CT10-quase-singular")
    if c10 and c10["code"] == "ok" and c10.get("warning"):
        FINDINGS.append(
            "**Aviso de sensibilidade (CT-08, CT-10).** Entre `ok` e `illcond` há uma faixa em que a resposta é a "
            "solução exata do sistema armazenado, mas pequenos arredondamentos nos dados mudam muito o resultado. "
            "Octave, SciPy e LAPACK não dizem nada nessa faixa (só avisam quando rcond < eps). O luanumsolve mantém o "
            "código `ok`, para não quebrar cálculos encadeados, e emite um aviso no log quando o κ estimado passa de "
            "0,01/u (o estimador pode subestimar κ em até 10 vezes, então isso cobre κ·u ≥ 0,1). No CT-10, "
            f"x = (1,2; 0,8) e o aviso diz: \"{c10['warning']}\". Hilbert 11 recebe o mesmo aviso; Hilbert 10 não.")
    elif c10 and c10["code"] == "ok":
        FINDINGS.append(
            "**CT-10, aviso de sensibilidade.** Em `[[1,1],[1,1+1e-15]]` (κ₁ ≈ 3,6·10¹⁵, κ·u ≈ 0,4) o pacote devolve "
            "`ok` com x = (1,2; 0,8). Essa é a solução **exata do sistema armazenado** (1e-15 não é representável em "
            "double), mas difere da intenção do usuário, (1; 1). Octave, SciPy e LAPACK `dgesvx` fazem o mesmo, porque "
            "só avisam quando rcond < eps. O critério C-DIAG (aviso quando κ·u ≥ 0,1) não é atendido. Decisão "
            "pendente: emitir aviso (código `ok` com aviso, ou `illcond`) para rcond < 10·eps·n, ou adotar o limiar "
            "do LAPACK no critério.")
    h11 = res(PKG, "CT08-hilbert-11-auto")
    if h11 and h11["code"] == "ok" and not h11.get("warning") and BYID["CT08-hilbert-11-auto"]["kappa1"] * U >= 0.1:
        FINDINGS.append(
            f"**CT-08, Hilbert 11.** κ₁·u ≈ 0,14 e o código é `ok`. Com refino automático o erro é "
            f"{sci(m('CT08-hilbert-11-auto', 'pkg', 'fwd'))}; sem refino, {sci(m('CT08-hilbert-11-off', 'pkg', 'fwd'))} "
            f"(Octave {sci(m('CT08-hilbert-11-off', 'oct', 'fwd'))}, também sem aviso). É o mesmo limiar do CT-10: "
            "pelo critério C-DIAG deveria haver aviso.")
    FINDINGS.append(
        "**Equilíbrio (CT-06).** Com linhas escaladas por 10^±150 ou colunas até 10^-18, Octave e SciPy avisam "
        "\"matriz singular\" (rcond da matriz original ~10^-300) e o luanumsolve, que equilibra por potências de 2, "
        "resolve com ~16 algarismos corretos e código `ok`. São as únicas divergências de diagnóstico além de Hilbert 13 "
        "(`singular` × `illcond`).")
    FINDINGS.append(
        "**Refino com resíduo compensado (CT-08, CT-09).** Em Vandermonde e Hilbert o refino automático com resíduo "
        "Dot2 recupera a solução até o arredondamento, enquanto `A\\b` do Octave, `numpy.linalg.solve` e até o "
        "`dgesvx` do LAPACK (cujo refino usa resíduo na precisão de trabalho) ficam limitados por κ·u.")
    if RUNTESTS is not None and "tolerancia abaixo de 4*eps" in (RUNTESTS or ""):
        pass
    FINDINGS.append(
        "**CT-14, opção `warnings=false`.** O aviso \"tolerancia abaixo de 4*eps foi ajustada\" "
        "(`luanumsolve_bridge.lua`, `solve_real`) é emitido mesmo com `warnings=false`; os demais avisos respeitam "
        "a opção.")
    s30 = VERDICTS.get("CT-30")
    if s30 and s30["status"] == "reprovado":
        FINDINGS.append("**CT-30, custo do maior sistema.** " + s30["rows"][0][2] + " (limite 10 %).")
    FINDINGS.append(
        "**Referências iterativas.** O critério puro de erro retroativo (η ≤ tol) declara convergência numa iteração "
        "divergente quando ‖x‖ explode (η → ‖Ax‖/(‖A‖‖x‖)). O pacote evita isso vigiando o crescimento do resíduo; "
        "as referências em Octave/Python usam a mesma salvaguarda.")


findings()
write_markdown()
write_tables()
print(f"relatorio: {sum(1 for v in VERDICTS.values() if v['status'].startswith('aprovado'))}/{len(VERDICTS)} "
      f"cenarios aprovados; reprovados: {[k for k, v in VERDICTS.items() if v['status'] == 'reprovado']}")
print(f"  {os.path.relpath(DOC, ROOT)} e {os.path.relpath(TAB, ROOT)}/*.tex")
