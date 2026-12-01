#!/usr/bin/env python3
"""Referencia NumPy/SciPy (LAPACK) para o banco de casos da validacao.

Uso local (na raiz do repositorio):  python validation/ref_python.py
Uso no Google Colab:
  1. Envie este arquivo e validation/cases.json para a sessao (icone de pasta, "Upload").
  2. Numa celula:  !python ref_python.py --cases cases.json --out python_colab.json
  3. Baixe python_colab.json e coloque em validation/results/ antes de rodar validation/report.py.
     (O Colab ja tem numpy, scipy e mpmath.)

O que cada caso registra:
  linear    scipy.linalg.solve (dgesv + dgecon; aviso LinAlgWarning -> illcond), crescimento de scipy.linalg.lu,
            LAPACK dgesvx (equilibrio + rcond + refinamento: o analogo direto do nucleo do luanumsolve)
            e, no CT-04, a eliminacao de Gauss ingenua (sem pivotamento) para mostrar o erro que o pivo evita.
  iterative Jacobi/GS/SOR/SSOR de referencia com o MESMO criterio do pacote:
            eta(x_k) = ||b - A x_k||_inf / (||A||_inf ||x_k||_inf + ||b||_inf) <= tol, x0 = 0,
            uma iteracao do SSOR = varredura direta + reversa; raios espectrais por numpy.linalg.eigvals.
  bisection scipy.optimize.bisect e brentq (iteracoes e avaliacoes de f) e raiz em 50 digitos por mpmath.
  newton    numpy.roots no polinomio do caso.
  complex   numpy.linalg.solve complexo; nos mal condicionados, scipy.linalg.solve (assume_a="pos" no
            Cholesky), rcond de zgecon/zpocon e LAPACK zgesvx.
  classify  numpy.linalg.matrix_rank de A e de [A|b] (CT-31).
  det       numpy.linalg.det (CT-32).
  inverse   numpy.linalg.inv e rcond de dgecon (CT-33).
  expr      as expressoes do caso avaliadas pelo math do Python e resolvidas por scipy.linalg.solve (CT-35).
  Cholesky  (CT-34) scipy.linalg.cho_factor/cho_solve e dpocon; falha da fatoracao -> notspd.
"""
import argparse
import cmath  # noqa: F401  (usado nas expressoes dos casos complexos)
import json
import math
import os
import platform
import sys
import warnings

import numpy as np
import scipy
import scipy.linalg as sla
import scipy.optimize as sopt

try:
    import mpmath
except ImportError:  # opcional
    mpmath = None

HERE = os.path.dirname(os.path.abspath(__file__))
EPS = np.finfo(float).eps


def s(v):
    """Numero como texto com ida e volta exata (None se nao finito)."""
    if v is None:
        return None
    if isinstance(v, (complex, np.complexfloating)):
        return [s(v.real), s(v.imag)]
    v = float(v)
    return repr(v) if math.isfinite(v) else None


def mat(text):
    return np.array([[float(t) for t in row.split(",")] for row in text.split(";")])


def vec(text):
    return np.array([float(t) for t in text.split(",")])


def cmat(text):
    return np.array([[complex(eval(t, {"math": math, "cmath": cmath, "complex": complex})) for t in split_top(row)]
                     for row in text.split(";")])


def cvec(text):
    return np.array([complex(eval(t, {"math": math, "cmath": cmath, "complex": complex})) for t in split_top(text)])


def split_top(text):
    """Divide por virgulas fora de parenteses (complex(a,b) tem virgula interna)."""
    out, depth, cur = [], 0, ""
    for ch in text:
        if ch == "," and depth == 0:
            out.append(cur)
            cur = ""
            continue
        depth += ch == "("
        depth -= ch == ")"
        cur += ch
    out.append(cur)
    return out


# ------------------------------------------------------------------ sistemas lineares reais

def naive_gauss(A, b):
    A, b = A.copy(), b.copy()
    n = len(b)
    for k in range(n):
        if A[k, k] == 0:
            return None
        for i in range(k + 1, n):
            m = A[i, k] / A[k, k]
            A[i, k:] -= m * A[k, k:]
            b[i] -= m * b[k]
    x = np.zeros(n)
    for i in range(n - 1, -1, -1):
        x[i] = (b[i] - A[i, i + 1:] @ x[i + 1:]) / A[i, i]
    return x


def run_cholesky(A, b):
    """Referencia do CT-34: scipy.linalg.cho_factor/cho_solve (dpotrf/dpotrs) e rcond de dpocon."""
    out = {}
    if not np.array_equal(A, A.T):
        return {"code": "notspd", "x": None, "status": "nao simetrica"}
    try:
        cf = sla.cho_factor(A, lower=True)
        x = sla.cho_solve(cf, b)
        rc = sla.lapack.dpocon(cf[0], np.linalg.norm(A, 1), uplo="L")[0]
        out.update(code="illcond" if rc < EPS else "ok", x=[s(v) for v in x], rcond=s(rc))
    except (np.linalg.LinAlgError, sla.LinAlgError) as e:
        out.update(code="notspd", x=None, status=str(e))
    return out


def run_linear(c):
    A, b = mat(c["A"]), vec(c["b"])
    if c.get("method") == "Cholesky":
        return run_cholesky(A, b)
    out = {}
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            x = sla.solve(A, b)
            code = "illcond" if any(issubclass(x_.category, sla.LinAlgWarning) for x_ in w) else "ok"
            if not np.all(np.isfinite(x)):
                code = "singular"
            out.update(code=code, x=[s(v) for v in x])
        except (np.linalg.LinAlgError, sla.LinAlgError) as e:
            out.update(code="singular", x=None, status=str(e))
    try:
        P, L, U = sla.lu(A)
        out["growth"] = s(np.max(np.abs(U)) / np.max(np.abs(A)))
        lu, piv, info = sla.lapack.dgetrf(A)
        if info == 0:
            rc, _ = sla.lapack.dgecon(lu, np.linalg.norm(A, 1), norm="1")
            out["rcond"] = s(rc)
        else:
            out["rcond"] = "0"
    except Exception as e:  # pragma: no cover
        out["lu_error"] = str(e)
    try:
        res = sla.lapack.dgesvx(A, b.reshape(-1, 1), fact="E")
        # dgesvx devolve (..., x, rcond, ferr, berr, info): pegamos pelos ultimos campos
        x, rcond, ferr, berr, info = res[-5:]
        # info = 0: ok; info = n+1: rcond < eps (x calculado, com aviso); 0 < info <= n: pivo exatamente nulo
        solved = info == 0 or info == len(b) + 1
        out["gesvx"] = {"x": [s(v) for v in np.ravel(x)] if solved else None, "rcond": s(rcond),
                        "ferr": s(np.ravel(ferr)[0]), "berr": s(np.ravel(berr)[0]), "info": int(info),
                        "code": "ok" if info == 0 else ("illcond" if info == len(b) + 1 else "singular")}
    except Exception as e:
        out["gesvx"] = {"error": str(e)}
    if c["ct"] == "CT-04":
        xn = naive_gauss(A, b)
        out["naive_x"] = None if xn is None or not np.all(np.isfinite(xn)) else [s(v) for v in xn]
    return out


# ------------------------------------------------------------------ classificacao, determinante, inversa, expressoes

def run_classify(c):
    """CT-31: posto numerico por SVD (numpy.linalg.matrix_rank) de A e de [A|b]."""
    A, b = mat(c["A"]), vec(c["b"])
    ra = int(np.linalg.matrix_rank(A))
    rb = int(np.linalg.matrix_rank(np.column_stack([A, b])))
    n = len(b)
    cls = "impossível" if ra < rb else ("indeterminado" if ra < n else "determinado")
    return {"rank": ra, "rank_aug": rb, "class": cls, "free": n - ra if cls == "indeterminado" else None}


def run_det(c):
    """CT-32: numpy.linalg.det (LU do LAPACK, produto dos pivos)."""
    return {"det": s(np.linalg.det(mat(c["A"])))}


def run_inverse(c):
    """CT-33: numpy.linalg.inv (dgesv com a identidade)."""
    A = mat(c["A"])
    try:
        X = np.linalg.inv(A)
        rc = sla.lapack.dgecon(sla.lapack.dgetrf(A)[0], np.linalg.norm(A, 1), norm="1")[0]
        code = "illcond" if rc < EPS else "ok"
        return {"code": code, "inverse": [[s(v) for v in row] for row in X], "rcond": s(rc)}
    except np.linalg.LinAlgError as e:
        return {"code": "singular", "inverse": None, "status": str(e)}


def run_expr(c):
    """CT-35: as mesmas expressoes avaliadas em double pelo Python (math) e resolvidas por scipy.linalg.solve."""
    A = np.array([[float(eval(t, {"math": math})) for t in row.split(",")] for row in c["A_py"].split(";")])
    b = np.array([float(eval(t, {"math": math})) for t in c["b_py"].split(",")])
    x = sla.solve(A, b)
    return {"code": "ok", "x": [s(v) for v in x]}


# ------------------------------------------------------------------ iterativos de referencia

def eta(A, b, x, anorm, bnorm):
    r = np.max(np.abs(b - A @ x))
    xn = np.max(np.abs(x))
    den = anorm * xn + bnorm
    return r / den if den > 0 else math.inf


def iterate(A, b, method, omega, tol, limit):
    n = len(b)
    d = np.diag(A).copy()
    anorm, bnorm = np.max(np.sum(np.abs(A), axis=1)), np.max(np.abs(b))
    tol = max(tol, 4 * EPS)
    x = np.zeros(n)
    e0 = eta(A, b, x, anorm, bnorm)
    r0 = np.max(np.abs(b))
    if e0 <= tol:
        return "ok", 0, x

    def sweep(order):
        for i in order:
            sigma = A[i] @ x - A[i, i] * x[i]
            gs = (b[i] - sigma) / A[i, i]
            x[i] = (1 - omega) * x[i] + omega * gs

    for k in range(1, limit + 1):
        if method == "Jacobi":
            x = x + (b - A @ x) / d
        elif method in ("Gauss-Seidel", "SOR"):
            sweep(range(n))
        elif method == "SSOR":
            sweep(range(n))
            sweep(range(n - 1, -1, -1))
        # Divergencia pelo crescimento do RESIDUO (como o pacote): o erro retroativo sozinho nao serve,
        # porque com ||x|| enorme ele pode ficar pequeno mesmo com x sem sentido.
        with np.errstate(all="ignore"):
            r = np.max(np.abs(b - A @ x))
            e = eta(A, b, x, anorm, bnorm)
        if not np.all(np.isfinite(x)) or not math.isfinite(r) or r > 1e12 * r0:
            return "diverged", k, None
        if e <= tol:
            return "ok", k, x
    return "limit", limit, x


def spectral(A, method, omega):
    D = np.diag(np.diag(A))
    L, U = np.tril(A, -1), np.triu(A, 1)
    if method == "Jacobi":
        G = -np.linalg.solve(D, L + U)
    elif method in ("Gauss-Seidel", "SOR"):
        G = np.linalg.solve(D + omega * L, (1 - omega) * D - omega * U)
    else:  # SSOR
        F = np.linalg.solve(D + omega * L, (1 - omega) * D - omega * U)
        B = np.linalg.solve(D + omega * U, (1 - omega) * D - omega * L)
        G = B @ F
    return float(np.max(np.abs(np.linalg.eigvals(G))))


def run_iterative(c):
    if c["ct"] not in ("CT-11", "CT-12", "CT-13"):
        return {"skipped": "codigo de parada especifico do pacote (CT-14)"}
    A, b = mat(c["A"]), vec(c["b"])
    rho_j = spectral(A, "Jacobi", 1.0)
    om = c["opts"].get("omega")
    if c["method"] == "Gauss-Seidel":
        omega = 1.0
    elif om in (None, "auto"):
        omega = 1.0 if c["method"] == "Jacobi" else (2 / (1 + math.sqrt(1 - rho_j ** 2)) if rho_j < 1 else 1.0)
    else:
        omega = float(om)
    code, k, x = iterate(A, b, c["method"], omega, float(c["tol"]), int(c["limit"]))
    return {"code": code, "iterations": k, "omega": s(omega), "rho_jacobi": s(rho_j),
            "rho_method": s(spectral(A, c["method"], omega)), "x": None if x is None else [s(v) for v in x]}


# ------------------------------------------------------------------ equacoes

def run_bisection(c):
    if c["ct"] != "CT-15":
        return {"skipped": "falha esperada do pacote (CT-17)"}
    f = eval("lambda x: " + c["f_py"], {"math": math})
    a, b, tol = float(c["a"]), float(c["b"]), float(c["tol"])
    out = {}
    root, r = sopt.bisect(f, a, b, xtol=tol, rtol=4 * EPS, full_output=True)
    out["bisect"] = {"x": s(root), "iterations": r.iterations, "calls": r.function_calls}
    root, r = sopt.brentq(f, a, b, xtol=tol, rtol=4 * EPS, full_output=True)
    out["brentq"] = {"x": s(root), "iterations": r.iterations, "calls": r.function_calls}
    if mpmath:
        mpmath.mp.dps = 50
        g = eval("lambda x: " + c["f_py"].replace("math.", "mpmath."), {"mpmath": mpmath})
        out["mpmath_root"] = mpmath.nstr(mpmath.findroot(g, (a, b), solver="anderson"), 30)
    return out


def run_newton(c):
    if not c.get("poly"):
        return {"skipped": "sem polinomio de referencia"}
    return {"roots": [s(complex(z)) for z in np.roots(c["poly"])]}


def run_complex(c):
    A, b = cmat(c["A_py"]), cvec(c["b_py"])
    if not c.get("ill"):
        try:
            x = np.linalg.solve(A, b)
            return {"code": "ok", "x": [s(complex(v)) for v in x]}
        except np.linalg.LinAlgError as e:
            return {"code": "singular", "status": str(e)}
    # mal condicionados: diagnostico como no caso real (LinAlgWarning -> illcond), rcond de zgecon/zpocon
    # e zgesvx (equilibrio + rcond + refinamento: o analogo do nucleo do luanumsolve)
    chol = c["method"] == "Cholesky"
    out = {}
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            x = sla.solve(A, b, assume_a="pos" if chol else "gen")
            code = "illcond" if any(issubclass(x_.category, sla.LinAlgWarning) for x_ in w) else "ok"
            if not np.all(np.isfinite(x)):
                code = "singular"
            out.update(code=code, x=[s(complex(v)) for v in x])
        except (np.linalg.LinAlgError, sla.LinAlgError) as e:
            out.update(code="notspd" if chol else "singular", x=None, status=str(e))
    anorm = np.linalg.norm(A, 1)
    if chol:
        cf, info = sla.lapack.zpotrf(A, lower=1)
        out["rcond"] = s(sla.lapack.zpocon(cf, anorm, uplo="L")[0]) if info == 0 else "0"
    else:
        lu, piv, info = sla.lapack.zgetrf(A)
        out["rcond"] = s(sla.lapack.zgecon(lu, anorm, norm="1")[0]) if info == 0 else "0"
        try:
            res = sla.lapack.zgesvx(A, b.reshape(-1, 1), fact="E")
            xg, rc, ferr, berr, info = res[-5:]
            solved = info == 0 or info == len(b) + 1
            out["gesvx"] = {"x": [s(complex(v)) for v in np.ravel(xg)] if solved else None, "rcond": s(rc),
                            "info": int(info),
                            "code": "ok" if info == 0 else ("illcond" if info == len(b) + 1 else "singular")}
        except Exception as e:
            out["gesvx"] = {"error": str(e)}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cases", default=os.path.join(HERE, "cases.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "results", "python.json"))
    args = ap.parse_args()
    with open(args.cases, encoding="utf-8") as fh:
        cases = json.load(fh)["cases"]
    runners = {"linear": run_linear, "iterative": run_iterative, "bisection": run_bisection,
               "newton": run_newton, "complex": run_complex, "classify": run_classify, "det": run_det,
               "inverse": run_inverse, "expr": run_expr}
    results = {}
    for c in cases:
        if c["kind"] in runners:
            results[c["id"]] = runners[c["kind"]](c)
    env = {"tool": "python", "python": sys.version.split()[0], "numpy": np.__version__, "scipy": scipy.__version__,
           "mpmath": mpmath.__version__ if mpmath else None, "platform": platform.platform(),
           "colab": "google.colab" in sys.modules or os.path.exists("/content")}
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, "w", encoding="utf-8", newline="\n") as fh:
        json.dump({"env": env, "results": results}, fh, indent=1)
    print(f"python: {len(results)} casos gravados em {args.out}")


if __name__ == "__main__":
    main()
