#!/usr/bin/env python3
"""Gera o banco de casos da validacao (docs/plano-testes.md, grupos G1 a G7 e G10, CT-31 a CT-37).

Uso (na raiz do repositorio): python validation/gen_cases.py

So usa a biblioteca padrao. A "verdade" de cada sistema linear real e calculada em
aritmetica racional exata (fractions.Fraction) sobre os valores double que o solver
de fato le: cada entrada do texto e convertida com Fraction(float(token)), de modo que
a solucao de referencia e a solucao exata do sistema armazenado, sem erro de arredondamento.

Saidas (em validation/):
  cases.json  lido por ref_python.py, ref_octave.m e report.py
  cases.lua   lido por run_luanumsolve.lua (texlua nao tem leitor de JSON)
"""
import json
import math
import os
import random
from decimal import Decimal, getcontext
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
SEED = 20261127
getcontext().prec = 60

# ------------------------------------------------------------------ aritmetica exata


def frac(tok):
    """Valor exato do double que o solver le a partir do texto `tok`."""
    tok = tok.strip()
    try:
        return Fraction(int(tok))
    except ValueError:
        return Fraction(float(tok))


def parse_matrix(text):
    return [[frac(t) for t in row.split(",")] for row in text.split(";")]


def parse_vector(text):
    return [frac(t) for t in text.split(",")]


def lu_exact(A):
    """LU exata com pivo nao nulo. Devolve (LU, perm) ou None se singular."""
    n = len(A)
    M = [row[:] for row in A]
    perm = list(range(n))
    for k in range(n):
        p = next((i for i in range(k, n) if M[i][k] != 0), None)
        if p is None:
            return None
        if p != k:
            M[k], M[p] = M[p], M[k]
            perm[k], perm[p] = perm[p], perm[k]
        pivot = M[k][k]
        for i in range(k + 1, n):
            if M[i][k] != 0:
                m = M[i][k] / pivot
                M[i][k] = m
                row_i, row_k = M[i], M[k]
                for j in range(k + 1, n):
                    if row_k[j] != 0:
                        row_i[j] -= m * row_k[j]
    return M, perm


def lu_exact_solve(F, b):
    M, perm = F
    n = len(M)
    y = [b[perm[i]] for i in range(n)]
    for i in range(n):
        s = y[i]
        for j in range(i):
            if M[i][j] != 0:
                s -= M[i][j] * y[j]
        y[i] = s
    for i in range(n - 1, -1, -1):
        s = y[i]
        for j in range(i + 1, n):
            if M[i][j] != 0:
                s -= M[i][j] * y[j]
        y[i] = s / M[i][i]
    return y


def rank_exact(A):
    M = [row[:] for row in A]
    rows, cols, r = len(M), len(M[0]), 0
    for c in range(cols):
        p = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        for i in range(r + 1, rows):
            if M[i][c] != 0:
                m = M[i][c] / M[r][c]
                for j in range(c, cols):
                    M[i][j] -= m * M[r][j]
        r += 1
    return r


def norm1(A):
    n = len(A)
    return max(sum(abs(A[i][j]) for i in range(n)) for j in range(n))


def norminf(A):
    return max(sum(abs(v) for v in row) for row in A)


def exact_info(A, b):
    """x exato, kappa_1, kappa_inf e posto (x = None se singular)."""
    n = len(A)
    F = lu_exact(A)
    if F is None:
        return None, math.inf, math.inf, rank_exact(A)
    x = lu_exact_solve(F, b)
    cols = []
    for j in range(n):
        e = [Fraction(0)] * n
        e[j] = Fraction(1)
        cols.append(lu_exact_solve(F, e))
    inv = [[cols[j][i] for j in range(n)] for i in range(n)]
    k1 = float(norm1(A) * norm1(inv))
    kinf = float(norminf(A) * norminf(inv))
    return x, k1, kinf, n


# ------------------------------------------------------------------ formatacao


def num(v):
    """Texto de um numero: inteiro sem ponto; double com repr (ida e volta exata)."""
    if isinstance(v, int):
        return str(v)
    if isinstance(v, Fraction) and v.denominator == 1 and abs(v.numerator) < 2**53:
        return str(v.numerator)
    f = float(v)
    if f == int(f) and abs(f) < 2**53:
        return str(int(f))
    return repr(f)


def mat_text(A):
    return ";".join(",".join(num(v) for v in row) for row in A)


def vec_text(v):
    return ",".join(num(x) for x in v)


def matvec(A, x):
    return [sum(A[i][j] * x[j] for j in range(len(x))) for i in range(len(A))]


CASES = []


def add_linear(cid, ct, A_text, b_text, method="Gauss", opts=None, expect=("ok",), known=None, note=""):
    A, b = parse_matrix(A_text), parse_vector(b_text)
    x, k1, kinf, rank = exact_info(A, b)
    CASES.append({
        "id": cid, "ct": ct, "kind": "linear", "method": method, "A": A_text, "b": b_text,
        "n": len(A), "opts": opts or {}, "expect": list(expect),
        "x_exact": [str(v) for v in x] if x else None,          # fracoes exatas "p/q"
        "x_float": [repr(float(v)) for v in x] if x else None,  # arredondadas para double
        "kappa1": k1, "kappainf": kinf, "rank": rank, "known": known, "note": note,
    })


def add_iter(cid, ct, A_text, b_text, method, tol="1e-10", limit="10000", omega=None, x0=None,
             expect=("ok",), note=""):
    A, b = parse_matrix(A_text), parse_vector(b_text)
    x, k1, kinf, rank = exact_info(A, b)
    opts = {}
    if omega is not None:
        opts["omega"] = omega
    if x0 is not None:
        opts["x0"] = x0
    CASES.append({
        "id": cid, "ct": ct, "kind": "iterative", "method": method, "A": A_text, "b": b_text,
        "n": len(A), "tol": tol, "limit": limit, "opts": opts, "expect": list(expect),
        "x_float": [repr(float(v)) for v in x] if x else None, "kappa1": k1, "note": note,
    })


# ------------------------------------------------------------------ G1: correcao


def g1():
    add_linear("CT01-alfa", "CT-01", "1,2;3,4", "5,11", note="sysAlfa (TCC)")
    add_linear("CT01-beta", "CT-01", "2,1,1;1,3,2;1,0,2", "4,9,5", note="sysBeta (TCC)")
    add_linear("CT01-malhas", "CT-01", "8,-6;-6,10", "10,0", note="malhas (TCC)")
    add_linear("CT01-n1", "CT-01", "5", "10", note="n = 1")
    add_linear("CT01-ident", "CT-01", "1,0,0,0;0,1,0,0;0,0,1,0;0,0,0,1", "1,2,3,4", note="identidade")
    add_linear("CT01-triang", "CT-01", "2,-1,3,1;0,4,1,-2;0,0,-3,5;0,0,0,7", "7,10,-1,14", note="triangular superior")
    rng = random.Random(SEED)
    for n in (5, 10, 20, 50):
        for k in range(10):
            while True:
                A = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(n)]
                if lu_exact([[Fraction(v) for v in r] for r in A]) is not None:
                    break
            x = [rng.randint(-9, 9) for _ in range(n)]
            b = matvec(A, x)
            add_linear(f"CT02-n{n}-{k + 1:02d}", "CT-02", mat_text(A), vec_text(b), note=f"aleatoria inteira n={n}")


# ------------------------------------------------------------------ G2: robustez


def g2():
    add_linear("CT04-pivo-nulo", "CT-04", "0,1;1,0", "2,3", note="pivo nulo")
    add_linear("CT04-pivo-1e-20", "CT-04", "1e-20,1;1,1", "1,2", note="pivo 1e-20")
    add_linear("CT05-singular-2x2", "CT-05", "1,2;2,4", "1,2", expect=("singular",), note="singular exato")
    add_linear("CT05-posto2-4x4", "CT-05", "1,2,3,4;2,4,6,8;1,0,1,0;2,2,4,4", "10,20,2,12",
               expect=("singular",), note="posto 2")
    base = [[4, 1, 0], [1, 4, 1], [0, 1, 4]]
    xb = [1, 2, 3]
    bb = matvec(base, xb)
    add_linear("CT06-base", "CT-06", mat_text(base), vec_text(bb), note="sem escala (referencia)")
    s = [1e150, 1.0, 1e-150]
    A = [[float(base[i][j]) * s[i] for j in range(3)] for i in range(3)]
    b = [float(bb[i]) * s[i] for i in range(3)]
    add_linear("CT06-linhas", "CT-06", mat_text(A), vec_text(b), note="linhas x 1e150, 1, 1e-150")
    c = [1.0, 1e-9, 1e-18]
    A = [[float(base[i][j]) * c[j] for j in range(3)] for i in range(3)]
    add_linear("CT06-colunas", "CT-06", mat_text(A), vec_text(bb), note="colunas x 1, 1e-9, 1e-18")
    rng = random.Random(SEED + 1)
    for n in (10, 30, 50):
        A = [[1 if i == j else (-1 if i > j else 0) for j in range(n)] for i in range(n)]
        for i in range(n):
            A[i][n - 1] = 1
        x = [rng.randint(-9, 9) for _ in range(n)]
        add_linear(f"CT07-wilkinson-{n}", "CT-07", mat_text(A), vec_text(matvec(A, x)),
                   known="crescimento 2^(n-1) com pivotamento parcial", note=f"Wilkinson n={n}")


# ------------------------------------------------------------------ G3: condicionamento


def hilbert_int(n):
    L = 1
    for k in range(1, 2 * n):
        L = L * k // math.gcd(L, k)
    return [[L // (i + j + 1) for j in range(n)] for i in range(n)]


def g3():
    for n in range(2, 14):
        A = hilbert_int(n)
        b = matvec(A, [1] * n)
        expect = ("ok",) if n <= 11 else (("illcond", "singular") if n == 12 else ("singular", "illcond"))
        for refine in ("off", "auto"):
            add_linear(f"CT08-hilbert-{n:02d}-{refine}", "CT-08", mat_text(A), vec_text(b),
                       opts={"refine": refine}, expect=expect, note=f"Hilbert inteira n={n}, refine={refine}")
    for n in range(4, 11):
        A = [[(i + 1) ** j for j in range(n)] for i in range(n)]
        b = matvec(A, [1] * n)
        add_linear(f"CT09-vander-{n:02d}", "CT-09", mat_text(A), vec_text(b), note=f"Vandermonde nos 1..{n}",
                   expect=("ok", "illcond"))
    add_linear("CT10-quase-singular", "CT-10", "1,1;1,1.000000000000001", "2,2.000000000000001",
               expect=("illcond", "singular"), note="det ~ 1e-15")


# ------------------------------------------------------------------ G4: iterativos


def tridiag(n, d, o):
    return [[d if i == j else (o if abs(i - j) == 1 else 0) for j in range(n)] for i in range(n)]


def g4():
    n = 20
    A = tridiag(n, 4, -1)
    b = vec_text(matvec(A, [1] * n))
    rho = 0.5 * math.cos(math.pi / (n + 1))          # rho(J) exato de tridiag(-1,4,-1)
    w = repr(2 / (1 + math.sqrt(1 - rho * rho)))
    for m, om in (("Jacobi", None), ("Gauss-Seidel", None), ("SOR", w), ("SSOR", w)):
        add_iter(f"CT11-{m.lower()}", "CT-11", mat_text(A), b, m, omega=om,
                 note="tridiag(-1,4,-1), n=20" + (f", omega={float(w):.4f}" if om else ""))
    A1, A2 = "1,2,-2;1,1,1;2,2,1", "2,-1,1;2,2,2;-1,-1,2"
    b1 = vec_text(matvec(parse_matrix(A1), [1, 1, 1]))
    b2 = vec_text(matvec(parse_matrix(A2), [1, 1, 1]))
    add_iter("CT12-A1-jacobi", "CT-12", A1, b1, "Jacobi", expect=("ok",), note="Burden: rho(J)=0")
    add_iter("CT12-A1-gs", "CT-12", A1, b1, "Gauss-Seidel", expect=("diverged",), note="Burden: rho(GS)=2")
    add_iter("CT12-A2-jacobi", "CT-12", A2, b2, "Jacobi", expect=("diverged",), note="Burden: rho(J)=sqrt(5)/2")
    add_iter("CT12-A2-gs", "CT-12", A2, b2, "Gauss-Seidel", expect=("ok",), note="Burden: rho(GS)=1/2")
    for n in (20, 50):
        A = tridiag(n, 2, -1)
        b = vec_text(matvec(A, [1] * n))
        add_iter(f"CT13-poisson-{n}-auto", "CT-13", mat_text(A), b, "SOR", omega="auto",
                 note=f"Poisson 1D n={n}, omega automatico")
        wopt = repr(2 / (1 + math.sin(math.pi / (n + 1))))
        add_iter(f"CT13-poisson-{n}-otimo", "CT-13", mat_text(A), b, "SOR", omega=wopt,
                 note=f"Poisson 1D n={n}, omega otimo teorico {float(wopt):.4f}")
    A = mat_text(tridiag(20, 4, -1))
    b = vec_text(matvec(tridiag(20, 4, -1), [1] * 20))
    add_iter("CT14-limit", "CT-14", A, b, "Jacobi", limit="5", expect=("limit",), note="limite de 5 iteracoes")
    P = mat_text(tridiag(10, 2, -1))
    add_iter("CT14-tol-inatingivel", "CT-14", P, vec_text(matvec(tridiag(10, 2, -1), [1] * 10)),
             "Gauss-Seidel", tol="1e-30", limit="20000", expect=("ok", "stagnated"),
             note="tolerancia 1e-30 (ajustada para 4 eps)")
    add_iter("CT14-diagonal-nula", "CT-14", "0,1,0;4,0,1;0,1,3", "2,7,11", "Jacobi", expect=("ok",),
             note="diagonal nula resolvida por permutacao")
    add_iter("CT14-coluna-nula", "CT-14", "0,1;0,1", "1,1", "Jacobi", expect=("singular", "zerodiag"),
             note="coluna nula: sem permutacao possivel")
    add_iter("CT14-badomega", "CT-14", A, b, "SOR", omega="2.5", expect=("input", "badomega"),
             note="omega fora de (0,2)")
    add_iter("CT14-x0-tamanho", "CT-14", A, b, "Jacobi", x0="1,2", expect=("dimension",),
             note="chute inicial com 2 componentes")


# ------------------------------------------------------------------ G5: equacoes

def dcos(x):
    s, t, k = Decimal(0), Decimal(1), 0
    while abs(t) > Decimal(10) ** -55:
        s += t
        k += 2
        t = -t * x * x / (k * (k - 1))
    return s


def dsin(x):
    s, t, k = Decimal(0), x, 1
    while abs(t) > Decimal(10) ** -55:
        s += t
        k += 2
        t = -t * x * x / (k * (k - 1))
    return s


def dnewton(f, df, x0):
    x = Decimal(x0)
    for _ in range(200):
        dx = f(x) / df(x)
        x -= dx
        if abs(dx) < Decimal(10) ** -50:
            break
    return x


def g5():
    sqrt2 = Decimal(2).sqrt()
    dottie = dnewton(lambda x: dcos(x) - x, lambda x: -dsin(x) - 1, "0.7")
    r3 = dnewton(lambda x: x.exp() - 3 * x, lambda x: x.exp() - 3, "0.6")
    cubic = dnewton(lambda x: x ** 3 - 2 * x + 2, lambda x: 3 * x * x - 2, "-1.8")
    eqs = [
        ("CT15-raiz2", "x^2-2", "x**2-2", "@(x) x.^2-2", "1", "2", sqrt2),
        ("CT15-dottie", "cos(x)-x", "math.cos(x)-x", "@(x) cos(x)-x", "0", "1", dottie),
        ("CT15-exp3x", "exp(x)-3*x", "math.exp(x)-3*x", "@(x) exp(x)-3*x", "0", "1", r3),
    ]
    for cid, fp, fpy, foc, a, b, root in eqs:
        CASES.append({"id": cid, "ct": "CT-15", "kind": "bisection", "f": fp, "f_py": fpy, "f_oct": foc,
                      "a": a, "b": b, "tol": "1e-12", "limit": "10000", "expect": ["ok"],
                      "root": repr(float(root)), "note": fp + f" em [{a},{b}]"})
    h = Decimal(3).sqrt() / 2
    newt = [
        ("CT16-z2p1", "z^2+1", "2z", "1+i", [0.0, 1.0], [1, 0, 1], "z^2+1 a partir de 1+i"),
        ("CT16-z3m1-a", "z^3-1", "3z^2", "1.2", [1.0, 0.0], [1, 0, 0, -1], "z^3-1 a partir de 1,2"),
        ("CT16-z3m1-b", "z^3-1", "3z^2", "-1+i", [-0.5, float(h)], [1, 0, 0, -1], "z^3-1 a partir de -1+i"),
        ("CT16-z3m1-c", "z^3-1", "3z^2", "-1-i", [-0.5, -float(h)], [1, 0, 0, -1], "z^3-1 a partir de -1-i"),
    ]
    for cid, f, df, z0, root, poly, note in newt:
        CASES.append({"id": cid, "ct": "CT-16", "kind": "newton", "f": f, "df": df, "z0": z0, "tol": "1e-12",
                      "limit": "100", "expect": ["ok"], "root": [repr(root[0]), repr(root[1])], "poly": poly,
                      "note": note})
    fails = [
        ("CT17-sem-troca", "bisection", {"f": "x^2+1", "a": "0", "b": "1"}, ["input"], None, "sem troca de sinal"),
        ("CT17-polo", "bisection", {"f": "1/(x-0.3)", "a": "0", "b": "1"}, ["nonfinite", "stagnated", "limit"], None,
         "polo em 0,3: nunca ok"),
        ("CT17-derivada-nula", "newton", {"f": "z^2+1", "df": "2z", "z0": "0"}, ["singular"], None, "derivada nula"),
        ("CT17-ciclo", "newton", {"f": "z^3-2z+2", "df": "3z^2-2", "z0": "0"}, ["ok", "limit", "stagnated"],
         [repr(float(cubic)), "0.0"], "ciclo 0->1->0 do Newton puro; amortecimento pode escapar para a raiz real"),
        ("CT17-exp-underflow", "newton", {"f": "exp(z)", "df": "exp(z)", "z0": "0", "limit": "5000"},
         ["diverged"], None, "exp(z) nao tem raiz: o Newton chega ao plato de underflow (z ~ -746)"),
    ]
    for cid, kind, args, expect, root, note in fails:
        c = {"id": cid, "ct": "CT-17", "kind": kind, "tol": "1e-12", "limit": "100", "expect": expect, "note": note,
             "root": root}
        c.update(args)
        CASES.append(c)


# ------------------------------------------------------------------ G6: sistemas complexos


class GQ:
    """Racional gaussiano exato a + b i."""

    def __init__(self, re, im=0):
        self.re, self.im = Fraction(re), Fraction(im)

    def __add__(s, o): return GQ(s.re + o.re, s.im + o.im)
    def __sub__(s, o): return GQ(s.re - o.re, s.im - o.im)
    def __mul__(s, o): return GQ(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)

    def __truediv__(s, o):
        d = o.re * o.re + o.im * o.im
        return GQ((s.re * o.re + s.im * o.im) / d, (s.im * o.re - s.re * o.im) / d)

    def iszero(s): return s.re == 0 and s.im == 0


def gq_solve(A, b):
    n = len(A)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for k in range(n):
        p = next(i for i in range(k, n) if not M[i][k].iszero())
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            m = M[i][k] / M[k][k]
            for j in range(k, n + 1):
                M[i][j] = M[i][j] - m * M[k][j]
    x = [None] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n]
        for j in range(i + 1, n):
            s = s - M[i][j] * x[j]
        x[i] = s / M[i][i]
    return x


def ctext(re, im, style):
    """Texto de um complexo inteiro para cada ferramenta."""
    if style == "py":
        return f"complex({re},{im})"
    if im == 0:
        return str(re)
    sign = "+" if im > 0 else "-"
    mag = abs(im)
    unit = "i" if mag == 1 else f"{mag}*i"
    return f"{re}{sign}{unit}" if re != 0 else (f"{'-' if im < 0 else ''}{unit}")


def gq_solve_many(A, rhs):
    """Eliminacao exata (racionais gaussianos) com varios lados direitos de uma vez."""
    n, m = len(A), len(rhs)
    M = [A[i][:] + [r[i] for r in rhs] for i in range(n)]
    for k in range(n):
        p = next((i for i in range(k, n) if not M[i][k].iszero()), None)
        if p is None:
            return None
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            if M[i][k].iszero():
                continue
            f = M[i][k] / M[k][k]
            for j in range(k, n + m):
                M[i][j] = M[i][j] - f * M[k][j]
    out = []
    for c in range(m):
        x = [None] * n
        for i in range(n - 1, -1, -1):
            s_ = M[i][n + c]
            for j in range(i + 1, n):
                s_ = s_ - M[i][j] * x[j]
            x[i] = s_ / M[i][i]
        out.append(x)
    return out


def gq_abs(z):
    return math.hypot(float(z.re), float(z.im))


def gq_abs2(z):
    return z.re * z.re + z.im * z.im


def pow2_floor_sq(m2):
    """Maior potencia de 2 p com p <= sqrt(m2) (m2 exato: sem arredondamento na fronteira)."""
    p = Fraction(2) ** (int(math.floor(math.log2(float(m2)) / 2)) if m2 > 0 else 0)
    while p * p > m2:
        p /= 2
    while 4 * p * p <= m2:
        p *= 2
    return p


def ftext(z, style):
    """Texto de um complexo em double (repr: ida e volta exata) para cada ferramenta."""
    re, im = float(z.re), float(z.im)
    if style == "py":
        return f"complex({re!r},{im!r})"
    if im == 0:
        return repr(re)
    sign = "+" if im > 0 else "-"
    return f"{re!r}{sign}{abs(im)!r}*i"


def add_complex_ill(cid, A, x_true, method, note):
    """Sistema complexo mal condicionado. A e x_true em GQ; A arredondada para double e b = A x_true
    arredondado; o gabarito e a solucao EXATA do sistema armazenado (os doubles), com kappa_1 e kappa_inf exatos."""
    n = len(A)
    Af = [[GQ(Fraction(float(v.re)), Fraction(float(v.im))) for v in row] for row in A]
    bf = []
    for i in range(n):
        acc = GQ(0)
        for j in range(n):
            acc = acc + Af[i][j] * x_true[j]
        bf.append(GQ(Fraction(float(acc.re)), Fraction(float(acc.im))))
    eye = [[GQ(1 if i == j else 0) for i in range(n)] for j in range(n)]
    sol = gq_solve_many(Af, [bf] + eye)
    x = sol[0]
    inv_cols = sol[1:]
    n1 = max(sum(gq_abs(Af[i][j]) for i in range(n)) for j in range(n))
    ni = max(sum(gq_abs(v) for v in row) for row in Af)
    k1 = n1 * max(sum(gq_abs(inv_cols[j][i]) for i in range(n)) for j in range(n))
    kinf = ni * max(sum(gq_abs(inv_cols[j][i]) for j in range(n)) for i in range(n))
    # kappa_1 da matriz equilibrada D_r A D_c (potencias de 2, como no pacote e no zgesvx do LAPACK):
    # e o condicionamento do sistema que o pacote de fato fatora, e e a ele que o rcond se refere.
    if method == "Cholesky":   # equilibrio simetrico D^-1 A D^-1, d_i = potencia de 2 <= sqrt(a_ii)
        dr = [pow2_floor_sq(Af[i][i].re) if Af[i][i].re > 0 else Fraction(1) for i in range(n)]
        dc = dr
    else:
        dr = [pow2_floor_sq(max(gq_abs2(v) for v in row)) for row in Af]
        dc = [pow2_floor_sq(max(gq_abs2(Af[i][j]) / (dr[i] * dr[i]) for i in range(n))) for j in range(n)]
    ne = max(sum(gq_abs(Af[i][j]) / float(dr[i] * dc[j]) for i in range(n)) for j in range(n))
    nie = max(sum(gq_abs(inv_cols[j][i]) * float(dc[i] * dr[j]) for i in range(n)) for j in range(n))
    k1e = ne * nie
    ku = k1e * 2.0 ** -53
    if ku < 0.1:
        expect = ["ok"]
    elif ku < 1:
        expect = ["ok", "illcond", "singular"]
    else:
        expect = ["illcond", "singular"]
    if method == "Cholesky" and ku >= 0.1:
        expect.append("notspd")
    case = {"id": cid, "ct": "CT-18", "kind": "complex", "method": method, "n": n, "expect": expect,
            "ill": True, "kappa1": k1, "kappainf": kinf, "kappa1_eq": k1e, "note": note,
            "x_float": [[repr(float(v.re)), repr(float(v.im))] for v in x]}
    for style, key in (("pkg", ""), ("py", "_py")):
        case["A" + key] = ";".join(",".join(ftext(v, style) for v in row) for row in Af)
        case["b" + key] = ",".join(ftext(v, style) for v in bf)
    CASES.append(case)


def g6_ill():
    """Complexos mal condicionados (analogos do CT-08/CT-09/CT-10)."""
    # Hilbert complexa: Cauchy hermitiana 1/(x_j + conj(x_k)), x_j = j - 1/2 + i j  ->  1/((j+k-1) + i(j-k)),
    # hermitiana definida positiva; kappa_1 de 16 (n = 2) a ~1e19 (n = 16).
    for n in range(2, 17):
        A = [[GQ(1) / GQ(j + k - 1, j - k) for k in range(1, n + 1)] for j in range(1, n + 1)]
        xt = [GQ(1, 1)] * n
        for method in ("LU", "Cholesky"):
            add_complex_ill(f"CT18-hilbertc-{n:02d}-{method.lower()}", A, xt, method,
                            f"Hilbert complexa (Cauchy hermitiana) n={n}, {method}")
    # Vandermonde complexa, nos k + i (entradas inteiras gaussianas exatas)
    for n in range(4, 13):
        A = [[GQ(1)] * n for _ in range(n)]
        for r in range(n):
            z, acc = GQ(r + 1, 1), GQ(1)
            for c in range(n):
                A[r][c] = acc
                acc = acc * z
        add_complex_ill(f"CT18-vanderc-{n:02d}", A, [GQ(1)] * n, "LU", f"Vandermonde complexa, nos k+i, n={n}")
    # quase singular: det = delta
    d = Fraction(float("1e-15"))
    A = [[GQ(1), GQ(0, 1)], [GQ(0, 1), GQ(-1 + d)]]
    add_complex_ill("CT18-quase-singular", A, [GQ(1), GQ(0, 1)], "LU", "[[1, i], [i, -1+1e-15]], det = 1e-15")


def g6():
    rng = random.Random(SEED + 2)
    systems = [("CT18-2x2", [[(4, 1), (1, 0)], [(1, 0), (5, -1)]], [(1, 1), (2, -1)])]
    for n in (4,):
        A = [[(rng.randint(-5, 5), rng.randint(-5, 5)) for _ in range(n)] for _ in range(n)]
        for i in range(n):
            A[i][i] = (A[i][i][0] + 20, A[i][i][1])
        x = [(rng.randint(-5, 5), rng.randint(-5, 5)) for _ in range(n)]
        systems.append((f"CT18-{n}x{n}", A, x))
    for cid, A, x in systems:
        n = len(A)
        Ag = [[GQ(*v) for v in row] for row in A]
        xg = [GQ(*v) for v in x]
        bg = [GQ(0)] * n
        for i in range(n):
            s = GQ(0)
            for j in range(n):
                s = s + Ag[i][j] * xg[j]
            bg[i] = s
        assert all(v.re.denominator == 1 and v.im.denominator == 1 for v in bg)
        b = [(int(v.re), int(v.im)) for v in bg]
        xs = gq_solve(Ag, bg)
        case = {"id": cid, "ct": "CT-18", "kind": "complex", "method": "LU", "n": n, "expect": ["ok"],
                "note": f"complexo {n}x{n} com solucao gaussiana inteira",
                "x_float": [[repr(float(v.re)), repr(float(v.im))] for v in xs]}
        for style, key in (("pkg", ""), ("py", "_py")):
            case["A" + key] = ";".join(",".join(ctext(r, i, style) for r, i in row) for row in A)
            case["b" + key] = ",".join(ctext(r, i, style) for r, i in b)
        CASES.append(case)
    CASES.append({"id": "CT18-exp", "ct": "CT-18", "kind": "complex", "method": "LU", "n": 2, "expect": ["ok"],
                  "A": "exp(i*pi/3),1;1,2", "b": "1,i", "A_py": "cmath.exp(1j*math.pi/3),1;1,2",
                  "b_py": "1,1j", "x_float": None, "note": "entrada com exp(i*pi/3) (referencia: NumPy/Octave)"})
    g6_ill()
    A = [[4, -1, 0], [-1, 4, -1], [0, -1, 4]]
    b = matvec(A, [1, 2, 3])
    CASES.append({"id": "CT19-real-via-complexo", "ct": "CT-19", "kind": "complex", "method": "LU", "n": 3,
                  "expect": ["ok"], "A": mat_text(A), "b": vec_text(b), "A_py": mat_text(A), "b_py": vec_text(b),
                  "x_float": [["1.0", "0.0"], ["2.0", "0.0"], ["3.0", "0.0"]],
                  "note": "matriz real pelo caminho complexo"})


# ------------------------------------------------------------------ G10 e recursos da versao 1.0 (CT-31 a CT-37)

PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899")


def det_exact(A):
    """Determinante exato (Fraction) por eliminacao em fracoes."""
    n = len(A)
    M = [row[:] for row in A]
    det = Fraction(1)
    for k in range(n):
        p = next((i for i in range(k, n) if M[i][k] != 0), None)
        if p is None:
            return Fraction(0)
        if p != k:
            M[k], M[p] = M[p], M[k]
            det = -det
        det *= M[k][k]
        for i in range(k + 1, n):
            if M[i][k] != 0:
                m = M[i][k] / M[k][k]
                for j in range(k, n):
                    M[i][j] -= m * M[k][j]
    return det


def inverse_exact(A):
    F = lu_exact(A)
    n = len(A)
    cols = []
    for j in range(n):
        e = [Fraction(0)] * n
        e[j] = Fraction(1)
        cols.append(lu_exact_solve(F, e))
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def ct31():
    """Classificacao pelo posto: sistemas singulares construidos com posto conhecido (A = B C, B n x r)."""
    rng = random.Random(SEED + 31)

    def build(n, r):
        while True:
            B = [[rng.randint(-4, 4) for _ in range(r)] for _ in range(n)]
            Cm = [[rng.randint(-4, 4) for _ in range(n)] for _ in range(r)]
            A = matmul(B, Cm)
            if rank_exact([[Fraction(v) for v in row] for row in A]) == r:
                return A

    def add(cid, n, A, b, scale, consistent, r, note):
        if scale == 1:
            A_text, b_text = mat_text(A), vec_text(b)
        else:   # decimais com uma casa: o sistema pretendido e singular, o armazenado em double quase nunca e
            A_text = ";".join(",".join(str(Decimal(v) / 10) for v in row) for row in A)
            b_text = ",".join(str(Decimal(v) / 10) for v in b)
        ra = r if consistent else r + 1
        CASES.append({"id": cid, "ct": "CT-31", "kind": "classify", "method": "Gauss", "A": A_text, "b": b_text,
                      "n": n, "expect": ["singular"], "rank": r, "rank_aug": ra,
                      "class": "indeterminado" if consistent else "impossível",
                      "free": n - r if consistent else None, "decimal": scale != 1, "note": note})

    for scale, sizes in ((1, (3, 5, 8, 12, 20)), (10, (3, 5, 8, 12))):
        for n in sizes:
            r = max(1, n - (1 if n <= 5 else 3))
            A = build(n, r)
            x = [rng.randint(-5, 5) for _ in range(n)]
            b = matvec(A, x)
            kind = "inteira" if scale == 1 else "decimal"
            add(f"CT31-{kind}-n{n:02d}-indet", n, A, b, scale, True, r,
                f"{kind}, n={n}, posto {r}, compativel ({n - r} variavel(is) livre(s))")
            while True:
                e = [rng.randint(-3, 3) for _ in range(n)]
                bi = [b[i] + e[i] for i in range(n)]
                aug = [[Fraction(v) for v in A[i]] + [Fraction(bi[i])] for i in range(n)]
                if rank_exact(aug) == r + 1:
                    break
            add(f"CT31-{kind}-n{n:02d}-imposs", n, A, bi, scale, False, r, f"{kind}, n={n}, posto {r}, incompativel")


def ct32():
    """Determinante: exato com entradas inteiras e em ponto flutuante com decimais."""
    rng = random.Random(SEED + 32)
    for n in (3, 5, 8, 10, 12):
        for k in range(2):
            while True:
                A = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(n)]
                d = det_exact([[Fraction(v) for v in row] for row in A])
                if d != 0:
                    break
            CASES.append({"id": f"CT32-inteira-n{n:02d}-{k + 1}", "ct": "CT-32", "kind": "det", "method": "Gauss",
                          "A": mat_text(A), "b": vec_text([sum(row) for row in A]), "n": n, "expect": ["ok"],
                          "det_exact": str(d), "det_float": repr(float(d)), "integer": True,
                          "kappainf": exact_info([[Fraction(v) for v in row] for row in A], [Fraction(1)] * n)[2],
                          "note": f"inteira em [-9,9], n={n}"})
    for n in (5, 10, 20):
        for k in range(2):
            A = [[Decimal(rng.randint(-999, 999)) / 100 for _ in range(n)] for _ in range(n)]
            A_text = ";".join(",".join(str(v) for v in row) for row in A)
            Af = parse_matrix(A_text)
            d = det_exact(Af)
            CASES.append({"id": f"CT32-decimal-n{n:02d}-{k + 1}", "ct": "CT-32", "kind": "det", "method": "Gauss",
                          "A": A_text, "b": ",".join(["1"] * n), "n": n, "expect": ["ok"],
                          "det_exact": str(d), "det_float": repr(float(d)), "integer": False,
                          "kappainf": exact_info(Af, [Fraction(1)] * n)[2],
                          "note": f"decimais com 2 casas em [-9,99; 9,99], n={n} (gabarito: o double armazenado)"})


def ct33():
    """Matriz inversa contra a inversa exata (fracoes) do sistema armazenado."""
    rng = random.Random(SEED + 33)
    mats = []
    for n in (5, 10, 20):
        for k in range(2):
            while True:
                A = [[rng.randint(-9, 9) for _ in range(n)] for _ in range(n)]
                if lu_exact([[Fraction(v) for v in r] for r in A]) is not None:
                    break
            mats.append((f"CT33-aleatoria-n{n:02d}-{k + 1}", A, f"aleatoria inteira n={n}"))
    for n in (4, 6, 8, 10):
        mats.append((f"CT33-hilbert-{n:02d}", hilbert_int(n), f"Hilbert inteira n={n}"))
    for cid, A, note in mats:
        Af = [[Fraction(v) for v in row] for row in A]
        inv = inverse_exact(Af)
        n = len(A)
        kinf = float(norminf(Af) * norminf(inv))
        CASES.append({"id": cid, "ct": "CT-33", "kind": "inverse", "A": mat_text(A), "n": n, "expect": ["ok"],
                      "inv_float": [[repr(float(v)) for v in row] for row in inv], "kappainf": kinf,
                      "kappa1": float(norm1(Af) * norm1(inv)), "note": note})
    CASES.append({"id": "CT33-singular", "ct": "CT-33", "kind": "inverse", "A": "1,2;2,4", "n": 2,
                  "expect": ["singular"], "inv_float": None, "note": "singular: sem inversa"})


def ct34():
    """Cholesky real: simetricas definidas positivas, Hilbert e matrizes que nao sao SPD."""
    rng = random.Random(SEED + 34)
    for n in (5, 10, 20):
        for k in range(2):
            B = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(n)]
            A = [[sum(B[r][i] * B[r][j] for r in range(n)) + (n if i == j else 0) for j in range(n)] for i in range(n)]
            x = [rng.randint(-9, 9) for _ in range(n)]
            add_linear(f"CT34-spd-n{n:02d}-{k + 1}", "CT-34", mat_text(A), vec_text(matvec(A, x)), method="Cholesky",
                       note=f"B^T B + nI, n={n}")
    for n in (4, 6, 8, 10, 12):
        A = hilbert_int(n)
        add_linear(f"CT34-hilbert-{n:02d}", "CT-34", mat_text(A), vec_text(matvec(A, [1] * n)), method="Cholesky",
                   expect=("ok",) if n <= 11 else ("illcond", "singular", "notspd"), note=f"Hilbert inteira n={n}")
    for cid, A, note in (("CT34-indefinida", "1,2;2,1", "simetrica indefinida"),
                         ("CT34-nao-simetrica", "1,2;3,4", "nao simetrica"),
                         ("CT34-semidefinida", "1,1;1,1", "simetrica semidefinida (singular)")):
        add_linear(cid, "CT-34", A, "1,2", method="Cholesky", expect=("notspd",), note=note)


# Fichas para entradas por expressao: (texto do pacote, valor pretendido em Decimal, expressao Python)
EXPR_TOKENS = [
    ("1/3", Decimal(1) / 3, "1/3"), ("2/7", Decimal(2) / 7, "2/7"), ("-5/6", Decimal(-5) / 6, "-5/6"),
    ("1/7", Decimal(1) / 7, "1/7"), ("3/11", Decimal(3) / 11, "3/11"),
    ("sqrt(2)", Decimal(2).sqrt(), "math.sqrt(2)"), ("sqrt(3)/2", Decimal(3).sqrt() / 2, "math.sqrt(3)/2"),
    ("pi/4", PI / 4, "math.pi/4"), ("cos(pi/3)", Decimal("0.5"), "math.cos(math.pi/3)"),
    ("exp(1)", Decimal(1).exp(), "math.exp(1)"), ("2*pi", 2 * PI, "2*math.pi"),
]


def dsolve(A, b):
    """Eliminacao com pivotamento parcial em Decimal (60 digitos)."""
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            m = M[i][k] / M[k][k]
            for j in range(k, n + 1):
                M[i][j] -= m * M[k][j]
    x = [Decimal(0)] * n
    for i in range(n - 1, -1, -1):
        s_ = M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))
        x[i] = s_ / M[i][i]
    return x


def ct35():
    """Frações e expressões nas matrizes reais, contra a solução do sistema pretendido (60 digitos)."""
    rng = random.Random(SEED + 35)
    for kind, toks, sizes in (("fracoes", EXPR_TOKENS[:5], (3, 5, 8)), ("expressoes", EXPR_TOKENS, (3, 4, 6))):
        for n in sizes:
            T = [[None] * n for _ in range(n)]
            for i in range(n):
                for j in range(n):
                    if i == j:
                        T[i][j] = (str(n + 4), Decimal(n + 4), str(n + 4))
                    else:
                        T[i][j] = rng.choice(toks)
            bt = [rng.choice(toks) for _ in range(n)]
            Ad = [[t[1] for t in row] for row in T]
            bd = [t[1] for t in bt]
            x = dsolve(Ad, bd)
            # kappa_inf do sistema pretendido (inversa em Decimal)
            inv_cols = [dsolve(Ad, [Decimal(1) if i == j else Decimal(0) for i in range(n)]) for j in range(n)]
            ninv = max(sum(abs(inv_cols[j][i]) for j in range(n)) for i in range(n))
            kinf = float(max(sum(abs(v) for v in row) for row in Ad) * ninv)
            CASES.append({"id": f"CT35-{kind}-n{n}", "ct": "CT-35", "kind": "expr", "method": "Gauss",
                          "A": ";".join(",".join(t[0] for t in row) for row in T), "b": ",".join(t[0] for t in bt),
                          "A_py": ";".join(",".join(t[2] for t in row) for row in T),
                          "b_py": ",".join(t[2] for t in bt), "n": n, "expect": ["ok"],
                          "x_ref": [str(v) for v in x], "kappainf": kinf,
                          "note": f"{kind} nas entradas, n={n} (gabarito: sistema pretendido, 60 digitos)"})


def ct36():
    """Newton com derivada automatica (sem a chave derivative) e com a derivada informada, lado a lado."""
    h = Decimal(3).sqrt() / 2
    y = (2 + Decimal(3).sqrt()).ln()          # sin(pi/2 +- i y) = cosh y = 2
    omega = dnewton(lambda x: x * x.exp() - 1, lambda x: (1 + x) * x.exp(), "0.5")
    dottie = dnewton(lambda x: dcos(x) - x, lambda x: -dsin(x) - 1, "0.7")
    eqs = [
        ("z2p1", "z^2+1", "2z", "1+i", [(0, 1), (0, -1)], [1, 0, 1]),
        ("z3m1", "z^3-1", "3z^2", "-1+i", [(1, 0), (-0.5, float(h)), (-0.5, -float(h))], [1, 0, 0, -1]),
        ("expz1", "exp(z)+1", "exp(z)", "1+3i", [(0, float(PI)), (0, -float(PI)), (0, 3 * float(PI))], None),
        ("lambert", "z*exp(z)-1", "(1+z)*exp(z)", "0.5", [(float(omega), 0)], None),
        ("dottie", "cos(z)-z", "-sin(z)-1", "0.7", [(float(dottie), 0)], None),
        ("asin2", "sin(z)-2", "cos(z)", "1+i", [(float(PI) / 2, float(y)), (float(PI) / 2, -float(y))], None),
    ]
    for name, f, df, z0, roots, poly in eqs:
        for mode, d in (("auto", ""), ("explicita", df)):
            CASES.append({"id": f"CT36-{name}-{mode}", "ct": "CT-36", "kind": "newton", "f": f, "df": d, "z0": z0,
                          "tol": "1e-12", "limit": "100", "expect": ["ok"], "pair": f"CT36-{name}",
                          "mode": mode, "roots_ref": [[repr(float(a)), repr(float(b_))] for a, b_ in roots],
                          "poly": poly, "note": f"{f} a partir de {z0}, derivada "
                          + ("automatica" if mode == "auto" else f"informada ({df})")})


def cdec(r, theta_deg):
    """r * (cos + i sin) do angulo em graus, em Decimal (60 digitos)."""
    t = Decimal(theta_deg) * PI / 180
    return (Decimal(r) * dcos(t), Decimal(r) * dsin(t))


def cmul_d(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def cdiv_d(a, b):
    d = b[0] * b[0] + b[1] * b[1]
    return ((a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d)


def csolve_d(A, b):
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: M[i][k][0] ** 2 + M[i][k][1] ** 2)
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            m = cdiv_d(M[i][k], M[k][k])
            for j in range(k, n + 1):
                t = cmul_d(m, M[k][j])
                M[i][j] = (M[i][j][0] - t[0], M[i][j][1] - t[1])
    x = [None] * n
    for i in range(n - 1, -1, -1):
        s_ = M[i][n]
        for j in range(i + 1, n):
            t = cmul_d(M[i][j], x[j])
            s_ = (s_[0] - t[0], s_[1] - t[1])
        x[i] = cdiv_d(s_, M[i][i])
    return x


def ct37():
    """Forma polar: leitura de r∠θ, cis e exp(i theta) e um circuito CA escrito em fasores."""
    reads = [("10∠30", "cmath.rect(10,math.radians(30))", "10*exp(1i*30*pi/180)", 10, 30),
             ("5∠-45", "cmath.rect(5,math.radians(-45))", "5*exp(-1i*45*pi/180)", 5, -45),
             ("2∠90", "cmath.rect(2,math.radians(90))", "2*exp(1i*90*pi/180)", 2, 90),
             ("1∠180", "cmath.rect(1,math.radians(180))", "exp(1i*pi)", 1, 180),
             ("3∠0.5", "cmath.rect(3,math.radians(0.5))", "3*exp(1i*0.5*pi/180)", 3, Decimal("0.5")),
             ("cis(pi/6)", "cmath.rect(1,math.pi/6)", "exp(1i*pi/6)", 1, 30),
             ("4*exp(i*pi/4)", "4*cmath.exp(1j*math.pi/4)", "4*exp(1i*pi/4)", 4, 45)]
    for k, (txt, py, oc, r, th) in enumerate(reads, 1):
        v = cdec(r, th)
        CASES.append({"id": f"CT37-leitura-{k}", "ct": "CT-37", "kind": "complex", "method": "Gauss", "n": 1,
                      "expect": ["ok"], "A": "1", "b": txt, "A_py": "1", "b_py": py, "A_oct": "1", "b_oct": oc,
                      "x_ref": [[str(v[0]), str(v[1])]], "kappainf": 1.0, "polar_read": True,
                      "note": f"leitura de {txt} (sistema 1x1: x = b)"})
    # Circuito CA de duas malhas: Z1 = 8∠20, Z2 = 7∠45, ramo comum Z3 = 5∠-60, fonte 10∠30 V na malha 1.
    Z = {"Z1": (8, 20), "Z2": (7, 45), "Z3": (5, -60)}
    zd = {k: cdec(*v) for k, v in Z.items()}
    add = lambda a, b: (a[0] + b[0], a[1] + b[1])       # noqa: E731
    neg = lambda a: (-a[0], -a[1])                      # noqa: E731
    A = [[add(zd["Z1"], zd["Z3"]), neg(zd["Z3"])], [neg(zd["Z3"]), add(zd["Z2"], zd["Z3"])]]
    b = [cdec(10, 30), (Decimal(0), Decimal(0))]
    x = csolve_d(A, b)
    CASES.append({"id": "CT37-circuito-2malhas", "ct": "CT-37", "kind": "complex", "method": "Gauss", "n": 2,
                  "expect": ["ok"], "A": "8∠20+5∠-60, -5∠-60; -5∠-60, 7∠45+5∠-60", "b": "10∠30, 0",
                  "A_py": "cmath.rect(8,math.radians(20))+cmath.rect(5,math.radians(-60)),-cmath.rect(5,math.radians(-60));"
                          "-cmath.rect(5,math.radians(-60)),cmath.rect(7,math.radians(45))+cmath.rect(5,math.radians(-60))",
                  "b_py": "cmath.rect(10,math.radians(30)),0",
                  "A_oct": "8*exp(1i*20*pi/180)+5*exp(-1i*60*pi/180), -5*exp(-1i*60*pi/180); "
                           "-5*exp(-1i*60*pi/180), 7*exp(1i*45*pi/180)+5*exp(-1i*60*pi/180)",
                  "b_oct": "10*exp(1i*30*pi/180), 0",
                  "x_ref": [[str(v[0]), str(v[1])] for v in x], "kappainf": None,
                  "note": "circuito CA de 2 malhas em fasores (Z1=8∠20, Z2=7∠45, Z3=5∠-60, fonte 10∠30 V)"})
    # 3x3 misturando forma retangular, polar e cis
    A_txt = "6+2i, 2∠-30, 0; 2∠-30, 5∠10, 1-i; 0, 1-i, 4*cis(pi/8)"
    A_py = ("complex(6,2),cmath.rect(2,math.radians(-30)),0;cmath.rect(2,math.radians(-30)),cmath.rect(5,math.radians(10)),"
            "complex(1,-1);0,complex(1,-1),4*cmath.rect(1,math.pi/8)")
    A_oct = ("6+2i, 2*exp(-1i*30*pi/180), 0; 2*exp(-1i*30*pi/180), 5*exp(1i*10*pi/180), 1-1i; "
             "0, 1-1i, 4*exp(1i*pi/8)")
    Ad = [[(Decimal(6), Decimal(2)), cdec(2, -30), (Decimal(0), Decimal(0))],
          [cdec(2, -30), cdec(5, 10), (Decimal(1), Decimal(-1))],
          [(Decimal(0), Decimal(0)), (Decimal(1), Decimal(-1)), cdec(4, Decimal("22.5"))]]
    bd = [cdec(12, 0), cdec(3, 90), cdec(5, -15)]
    x = csolve_d(Ad, bd)
    CASES.append({"id": "CT37-misto-3x3", "ct": "CT-37", "kind": "complex", "method": "Gauss", "n": 3, "expect": ["ok"],
                  "A": A_txt, "b": "12, 3∠90, 5∠-15", "A_py": A_py,
                  "b_py": "12,cmath.rect(3,math.radians(90)),cmath.rect(5,math.radians(-15))",
                  "A_oct": A_oct, "b_oct": "12, 3*exp(1i*90*pi/180), 5*exp(-1i*15*pi/180)",
                  "x_ref": [[str(v[0]), str(v[1])] for v in x], "kappainf": None,
                  "note": "3x3 com entradas retangulares, polares (∠) e cis"})


def g10():
    ct31(); ct32(); ct33(); ct34(); ct35(); ct36(); ct37()


# ------------------------------------------------------------------ entradas invalidas (CT-23)


def g7():
    bad = [
        ("CT23-ponto-e-virgula-duplo", "1,2;;3,4", "1,2", ["input"], "linha vazia"),
        ("CT23-linha-curta", "1,2;3", "1,2", ["dimension"], "linha com 1 elemento"),
        ("CT23-campo-texto", "1,abc;3,4", "1,2", ["input"], "campo nao numerico"),
        ("CT23-nao-quadrada", "1;2", "1", ["dimension", "input"], "matriz 2x1 (nao quadrada)"),
        ("CT23-virgula-decimal", "2,5", "5", ["dimension", "input"], "2,5 com virgula decimal (lido como 2 campos)"),
        ("CT23-hexadecimal", "0x10,1;1,1", "1,2", ["input"], "hexadecimal recusado"),
        ("CT23-nan", "nan,1;1,1", "1,2", ["input"], "NaN recusado"),
        ("CT23-rhs-curto", "1,2;3,4", "1", ["dimension"], "lado direito com 1 elemento"),
    ]
    for cid, A, b, expect, note in bad:
        CASES.append({"id": cid, "ct": "CT-23", "kind": "invalid", "method": "Gauss", "A": A, "b": b,
                      "expect": expect, "note": note})


# ------------------------------------------------------------------ saida


def to_lua(v, indent=""):
    if v is None:
        return "nil"
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        if isinstance(v, float) and math.isinf(v):
            return "math.huge"
        return repr(v)
    if isinstance(v, str):
        return "[==[" + v + "]==]"
    if isinstance(v, (list, tuple)):
        return "{" + ", ".join(to_lua(x) for x in v) + "}"
    if isinstance(v, dict):
        return "{" + ", ".join(f"[ {to_lua(k)} ] = {to_lua(x)}" for k, x in v.items()) + "}"
    raise TypeError(type(v))


def main():
    g1(); g2(); g3(); g4(); g5(); g6(); g7(); g10()
    meta = {"seed": SEED, "generator": "validation/gen_cases.py", "count": len(CASES)}
    clean = []
    for c in CASES:
        d = dict(c)
        for k in ("kappa1", "kappainf"):
            if k in d and isinstance(d[k], float) and math.isinf(d[k]):
                d[k] = None
        clean.append(d)
    with open(os.path.join(HERE, "cases.json"), "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"meta": meta, "cases": clean}, fh, indent=1)
    with open(os.path.join(HERE, "cases.lua"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("-- Gerado por validation/gen_cases.py. Nao editar.\nreturn {\n")
        for c in clean:
            fh.write("  " + to_lua(c) + ",\n")
        fh.write("}\n")
    print(f"{len(CASES)} casos gravados em validation/cases.json e cases.lua")


if __name__ == "__main__":
    main()
