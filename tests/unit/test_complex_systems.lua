-- Uso (na raiz do repositorio): texlua tests/unit/test_complex_systems.lua
-- Sistemas complexos (luanumsolve_complex_systems): metodos diretos e iterativos, diagnostico,
-- Cholesky, determinante, classificacao e inversa, direto e pela ponte (sem TeX).
package.path = "./src/lua/?.lua;./?.lua;" .. package.path
local X = require("luanumsolve_complex")
local api = require("luanumsolve_bridge")

local passed, failed = 0, 0
local function check(name, cond, detail)
  if cond then passed = passed + 1
  else failed = failed + 1; print("FALHOU: " .. name .. (detail and (" -> " .. tostring(detail)) or "")) end
end
local function close(a, b, tol) return math.abs(a - b) <= (tol or 1e-12) * math.max(1, math.abs(b)) end

local OPTS = {warnings = "false"}
-- sistemas complexos pela ponte: metodos e codigos
do
  local r = api.compute_complex_system("c1", "LU", "4+i,1;1,5-i", "5+i,6-i", "", "", "", OPTS)
  check("LU complexo", r.code == "ok" and close(r.solution[1].real, 1) and close(r.solution[2].real, 1), r.code)
  local j = api.compute_complex_system("c2", "jacobi", "4+i,1;1,5-i", "5+i,6-i", "", "", "", OPTS)
  check("Jacobi complexo", j.code == "ok" and close(j.solution[1].real, 1, 1e-8), j.code)
  local g = api.compute_complex_system("c3", "gauss-seidel", "4+i,1;1,5-i", "5+i,6-i", "", "", "", OPTS)
  check("GS complexo", g.code == "ok" and g.iterations <= j.iterations, g.code)
  local s = api.compute_complex_system("c4", "LU", "1,2;2,4", "5,6", "", "", "", OPTS)
  check("singular complexo -> singular", s.code == "singular", s.code)
  local z = api.compute_complex_system("c5", "jacobi", "0,1;1,0", "1,1", "", "", "", OPTS)
  check("diagonal complexa nula: linhas reordenadas", z.code == "ok" and z.permuted == true, z.code)
  local zs = api.compute_complex_system("c5b", "jacobi", "0,1;0,1", "1,1", "", "", "", OPTS)
  check("coluna complexa nula -> singular", zs.code == "singular" and zs.status:find("coluna 1", 1, true), zs.status)
  local d = api.compute_complex_system("c6", "LU", "1,2;3,4", "5", "", "", "", OPTS)
  check("vetor complexo curto -> dimension", d.code == "dimension", d.code)
  local x = api.compute_complex_system("c7", "SOR", "1,0;0,1", "1,1", "", "", "", OPTS)
  check("SOR complexo disponivel", x.code == "ok", x.code)
  local e = api.compute_complex_system("c8", "LU", "1,2;3,foo", "5,6", "", "", "", OPTS)
  check("expressao invalida na matriz -> input", e.code == "input", e.code)
end

-- modulos separados: equacoes e sistemas complexos recebem dados ja lidos (sem texto)
do
  local Q = require("luanumsolve_equations")
  local K = require("luanumsolve_complex_systems")
  local opts = {tolerance = 1e-12, limit = 200, mode = "relative"}
  local b = Q.bisection(function(x) return x * x - 2 end, 0, 2, opts)
  check("Q.bisection: convencao de retorno", b.code == "ok" and b.converged and close(b.x[1], math.sqrt(2), 1e-11)
    and type(b.message) == "string" and b.iterations > 0, b.message)
  local ok_sign = pcall(Q.bisection, function(x) return x * x + 1 end, 0, 1, opts)
  check("Q.bisection: sem troca de sinal levanta erro de entrada", not ok_sign)
  local n = Q.newton(function(z) return X.add(X.mul(z, z), X.complex(1)) end,
    function(z) return X.mul(X.complex(2), z) end, X.complex(1, 1), opts)
  check("Q.newton: raiz i", n.code == "ok" and close(n.x[1].imaginary, 1, 1e-12) and math.abs(n.x[1].real) < 1e-12, n.message)
  local A = {{X.complex(4, 1), X.complex(1)}, {X.complex(1), X.complex(5, -1)}}
  local rhs = {X.complex(5, 1), X.complex(6, -1)}
  local lu = K.solve("LU", A, rhs, opts)
  check("K.solve LU: x = (1, 1)", lu.code == "ok" and close(lu.x[1].real, 1) and close(lu.x[2].real, 1)
    and lu.residual < 1e-14 and lu.storage == "dense", lu.message)
  local gs = K.solve("Gauss-Seidel", A, rhs, opts)
  check("K.solve Gauss-Seidel converge", gs.code == "ok" and gs.converged and gs.iterations > 0, gs.message)
  local abs_err, rel_err = K.reference_error(lu.x, {X.complex(1), X.complex(1)})
  check("K.reference_error", abs_err < 1e-14 and rel_err < 1e-14)
end

-- diagnostico completo no caminho complexo (equilibrio, rcond, refinamento, illcond, aviso)
do
  local K = require("luanumsolve_complex_systems")
  local D = require("luanumsolve_direct_solvers")
  local function c(a, b) return X.complex(a, b or 0) end
  local function lcm_to(m)          -- mmc(1..m): torna a Hilbert inteira (entradas e b exatos)
    local function gcd(a, b) while b ~= 0 do a, b = b, a % b end return a end
    local l = 1
    for k = 2, m do l = l // gcd(l, k) * k end
    return l
  end
  local function hilbert_c(n)       -- (1+i) * Hilbert inteira: mesmo kappa da Hilbert real
    local L, A = lcm_to(2 * n - 1), {}
    for i = 1, n do A[i] = {} for j = 1, n do local h = L / (i + j - 1); A[i][j] = c(h, h) end end
    return A
  end
  local function hilbert_r(n)
    local A = {}
    for i = 1, n do A[i] = {} for j = 1, n do A[i][j] = 1 / (i + j - 1) end end
    return A
  end
  local function rhs_of(A)            -- b = A * (1, ..., 1)
    local b = {}
    for i = 1, #A do local s = c(0) for j = 1, #A do s = X.add(s, A[i][j]) end b[i] = s end
    return b
  end
  local function err_ones(x)
    local e = 0
    for i = 1, #x do e = math.max(e, X.magnitude(X.sub(x[i], c(1)))) end
    return e
  end
  -- rcond contra kappa_1 exato de uma 2x2 (sem equilibrio, para comparar com a matriz original)
  local A2 = {{c(2, 1), c(1, -1)}, {c(0, 3), c(4)}}
  local kappa = (math.sqrt(2) + 4) * (7 / math.sqrt(26))
  local F2 = K.lu_factor(A2, {equilibrate = "none"})
  check("rcond complexo: rcond*kappa1 em [1, 10]", F2.rcond * kappa >= 1 - 1e-12 and F2.rcond * kappa <= 10, F2.rcond * kappa)
  -- mesma estimativa da Hilbert real (kappa igual)
  for _, n in ipairs({6, 9}) do
    local rc, rr = K.lu_factor(hilbert_c(n)).rcond, D.lu_factor(hilbert_r(n)).rcond
    check("rcond (1+i)H" .. n .. " ~ rcond H" .. n, rc / rr > 1 / 3 and rc / rr < 3, rc / rr)
  end
  -- refinamento com residuo compensado
  local H10 = hilbert_c(10)
  local b10 = rhs_of(H10)
  local auto = K.solve("LU", H10, b10, {})
  local off = K.solve("LU", H10, b10, {refine = "off"})
  check("refino complexo: Hilbert 10 refinada", auto.refine_steps > 0 and err_ones(auto.x) < 1e-9, err_ones(auto.x))
  check("refino complexo melhora o erro", err_ones(auto.x) < err_ones(off.x) and off.refine_steps == 0,
    err_ones(auto.x) .. " x " .. err_ones(off.x))
  check("Hilbert 10 complexa sem aviso", auto.code == "ok" and auto.warning == nil, auto.warning)
  local h11 = K.solve("LU", hilbert_c(11), rhs_of(hilbert_c(11)), {})
  check("Hilbert 11 complexa: ok com aviso", h11.code == "ok" and h11.warning and h11.warning:find("sensível", 1, true), h11.warning)
  local h12 = K.solve("LU", hilbert_c(12), rhs_of(hilbert_c(12)), {})
  check("Hilbert 12 complexa: illcond", h12.code == "illcond" and h12.x ~= nil, h12.code)
  -- quase singular complexo (analogo do CT-10)
  local q = K.solve("Gauss", {{c(1, 1), c(1, 1)}, {c(1, 1), X.mul(c(1, 1), c(1.000000000000001))}},
    {c(2, 2), X.mul(c(1, 1), c(2.000000000000001))}, {})
  check("quase singular complexo: aviso de sensibilidade", q.code == "ok" and q.warning ~= nil, q.warning)
  -- equilibrio: linhas em escalas extremas
  local E3 = {{c(4e150, 1e150), c(1e150)}, {c(1), c(3, -1)}}
  local b3 = {X.add(E3[1][1], E3[1][2]), X.add(E3[2][1], E3[2][2])}
  local eq = K.solve("LU", E3, b3, {})
  local noeq = K.lu_factor(E3, {equilibrate = "none"})
  check("equilibrio complexo: escalas extremas resolvidas", eq.code == "ok" and err_ones(eq.x) < 1e-14 and eq.rcond > 0.01,
    eq.rcond)
  check("sem equilibrio a escala esconde o pivo", noeq == nil or noeq.rcond < 1e-100, noeq and noeq.rcond)
  -- singular e crescimento
  local s = K.solve("LU", {{c(1), c(0, 1)}, {c(0, 1), c(-1)}}, {c(1), c(1)}, {})
  check("singular complexo com coluna", s.code == "singular" and s.message:find("coluna 2", 1, true), s.message)
  check("crescimento e trocas no complexo", auto.growth ~= nil and auto.swaps ~= nil)
end

-- opcoes equilibrate e refine chegam ao caminho complexo pela ponte
do
  local o = {warnings = "false"}
  local r = api.compute_complex_system("cd1", "LU", "2+i,1-i;3i,4", "1,i", "", "", "", o)
  check("ponte: rcond publicado para complexo", r.code == "ok" and type(r.rcond) == "number" and r.rcond > 0, r.rcond)
  local off = api.compute_complex_system("cd2", "LU", "2+i,1-i;3i,4", "1,i", "", "", "", {warnings = "false", refine = "on"})
  check("ponte: refine=on aplica refinamento", off.refine_steps ~= nil and off.refine_steps >= 1, off.refine_steps)
  local ne = api.compute_complex_system("cd3", "LU", "1e150,1e150i;1,1", "1,2", "", "", "", {warnings = "false", equilibrate = "none"})
  local eq = api.compute_complex_system("cd4", "LU", "1e150,1e150i;1,1", "1,2", "", "", "", o)
  check("ponte: equilibrate=none chega ao caminho complexo", ne.code == "singular" and eq.code == "ok" and eq.rcond > 0.1,
    ne.code .. " x " .. eq.code)
end

-- iterativos complexos com o controle dos reais (I.iterate)
do
  local K = require("luanumsolve_complex_systems")
  local function c(a, b) return X.complex(a, b or 0) end
  local function tridiag(n, d, e)      -- d na diagonal, e nas vizinhas (complexos)
    local A = {}
    for i = 1, n do
      A[i] = {}
      for j = 1, n do A[i][j] = (i == j) and d or ((math.abs(i - j) == 1) and e or c(0)) end
    end
    return A
  end
  local function rhs_ones(A)
    local b = {}
    for i = 1, #A do local s = c(0) for j = 1, #A do s = X.add(s, A[i][j]) end b[i] = s end
    return b
  end
  local function err_ones(x)
    local e = 0
    for i = 1, #x do e = math.max(e, X.magnitude(X.sub(x[i], c(1)))) end
    return e
  end
  local A = tridiag(20, c(4, 1), c(-1, 0.5))
  local b = rhs_ones(A)
  local opts = {tolerance = 1e-12, limit = 5000, mode = "relative", omega = "auto"}
  for _, m in ipairs({"Jacobi", "Gauss-Seidel", "SOR", "SSOR"}) do
    local r = K.solve(m, A, b, opts)
    check(m .. " complexo converge", r.code == "ok" and r.converged and err_ones(r.x) < 1e-9 and r.iterations > 0,
      r.message .. " " .. tostring(r.x and err_ones(r.x)))
  end
  -- omega automatico: nao hermitiana -> 1 (Young nao se aplica); hermitiana -> Young
  local nh = K.solve("SOR", A, b, opts)
  check("SOR complexo nao hermitiano: omega auto = 1", nh.omega == 1 and nh.code == "ok", nh.omega)
  local H = {}
  for i = 1, 30 do
    H[i] = {}
    for j = 1, 30 do
      H[i][j] = (i == j) and c(2) or ((j == i + 1) and c(-0.8, 0.6) or ((j == i - 1) and c(-0.8, -0.6) or c(0)))
    end
  end
  local bh = rhs_ones(H)
  local sor = K.solve("SOR", H, bh, opts)
  local gs = K.solve("Gauss-Seidel", H, bh, opts)
  check("SOR hermitiano: omega automatico > 1 e menos iteracoes que GS",
    sor.code == "ok" and sor.omega > 1 and sor.omega < 2 and sor.iterations < gs.iterations,
    sor.omega .. " " .. sor.iterations .. "/" .. gs.iterations)
  -- |a_{i,i+1}| = 1 e diagonal 2: rho_J = cos(pi/(n+1)) e omega otimo = 2/(1+sin(pi/(n+1)))
  check("rho_jacobi hermitiano (Lanczos) = teorico", math.abs(sor.rho_jacobi - math.cos(math.pi / 31)) < 1e-6, sor.rho_jacobi)
  check("omega hermitiano = otimo de Young", math.abs(sor.omega - 2 / (1 + math.sin(math.pi / 31))) < 1e-4, sor.omega)
  local fixo = K.solve("SOR", A, b, {tolerance = 1e-12, limit = 5000, mode = "relative", omega = 1.2})
  check("SOR complexo com omega fixo", fixo.code == "ok" and fixo.omega == 1.2, fixo.omega)
  -- divergencia detectada (antes rodava ate o limite)
  local D = {{c(1, 1), c(3)}, {c(3, 1), c(1)}}
  local dv = K.solve("Jacobi", D, {c(1), c(1)}, {tolerance = 1e-10, limit = 100000, mode = "relative", omega = "auto"})
  check("divergencia complexa detectada", dv.code == "diverged" and dv.x == nil and dv.iterations < 1000, dv.code .. " " .. tostring(dv.iterations))
  -- limite de iteracoes com projecao
  local lim = K.solve("Jacobi", A, b, {tolerance = 1e-14, limit = 5, mode = "relative", omega = "auto"})
  check("limite complexo", lim.code == "limit" and lim.x ~= nil and lim.iterations == 5, lim.message)
  -- chute inicial: partindo da solucao, converge na primeira verificacao
  local ones = {}
  for i = 1, 20 do ones[i] = c(1) end
  local x0 = K.solve("Jacobi", A, b, {tolerance = 1e-12, limit = 5000, mode = "relative", omega = "auto", x0 = ones})
  check("chute inicial complexo usado", x0.code == "ok" and x0.iterations <= 1, x0.iterations)
  -- limite de tempo
  local big = tridiag(400, c(2.0001, 0.0001), c(-1, 0))
  local t = K.solve("Jacobi", big, rhs_ones(big), {tolerance = 1e-15, limit = 10000000, mode = "relative",
    omega = "auto", time_limit = 0.05})
  check("limite de tempo complexo", t.code == "timeout", t.code)
  -- diagonal nula reordenada
  local P = {{c(0), c(2, 1)}, {c(3), c(0)}}
  local pr = K.solve("Gauss-Seidel", P, {c(2, 1), c(3)}, {tolerance = 1e-12, limit = 100, mode = "relative", omega = "auto"})
  check("diagonal nula complexa reordenada", pr.code == "ok" and pr.permuted and err_ones(pr.x) < 1e-12, pr.message)
end

-- pela ponte: chute inicial complexo e limite de tempo chegam ao solver
do
  local o = {warnings = "false", x0 = "1, 1"}
  local r = api.compute_complex_system("ci1", "Jacobi", "4+i,-1;-1,4+i", "3+i,3+i", "", "", "", o)
  check("ponte: x0 complexo", r.code == "ok" and r.iterations <= 1, r.iterations)
  local bad = api.compute_complex_system("ci2", "Jacobi", "4+i,-1;-1,4+i", "3+i,3+i", "", "", "", {warnings = "false", x0 = "1"})
  check("ponte: x0 complexo curto -> dimension", bad.code == "dimension" and bad.status:find("Chute inicial", 1, true), bad.status)
  local s = api.compute_complex_system("ci3", "SSOR", "4+i,-1;-1,4+i", "3+i,3+i", "", "", "", {warnings = "false"})
  check("ponte: SSOR complexo", s.code == "ok" and s.method == "SSOR complexo" and s.omega ~= nil, s.method)
end

-- Cholesky complexo (A = L L^H, hermitiana definida positiva)
do
  local K = require("luanumsolve_complex_systems")
  local function c(a, b) return X.complex(a, b or 0) end
  local H = {{c(4), c(1, 1), c(0)}, {c(1, -1), c(4), c(0, 2)}, {c(0), c(0, -2), c(5)}}
  local b = {}
  for i = 1, 3 do local s = c(0) for j = 1, 3 do s = X.add(s, H[i][j]) end b[i] = s end
  local ch = K.solve("Cholesky", H, b, {})
  local lu = K.solve("LU", H, b, {})
  local e = 0
  for i = 1, 3 do e = math.max(e, X.magnitude(X.sub(ch.x[i], c(1)))) end
  check("Cholesky hermitiano resolve", ch.code == "ok" and e < 1e-15 and ch.storage == "dense", e)
  check("Cholesky e LU complexos: rcond na mesma ordem", ch.rcond / lu.rcond > 1 / 3 and ch.rcond / lu.rcond < 3, ch.rcond / lu.rcond)
  local nh = K.solve("Cholesky", {{c(4), c(1, 1)}, {c(1, 1), c(4)}}, {c(1), c(1)}, {})
  check("nao hermitiana -> notspd", nh.code == "notspd" and nh.x == nil, nh.code)
  local id = K.solve("Cholesky", {{c(1), c(0, 2)}, {c(0, -2), c(1)}}, {c(1), c(1)}, {})
  check("hermitiana indefinida -> notspd", id.code == "notspd", id.code)
  local dg = K.solve("Cholesky", {{c(1, 1), c(0)}, {c(0), c(1)}}, {c(1), c(1)}, {})
  check("diagonal complexa -> notspd (nao hermitiana)", dg.code == "notspd", dg.code)
  local S = {n = 3, A = H, b = b}
  local s1 = K.solve_system("Cholesky", S, {})
  local s2 = K.solve_system("Cholesky", S, {})
  local s3 = K.solve_system("LU", S, {})
  check("fator de Cholesky reaproveitado; LU tem o seu", s1.factor_reused == false and s2.factor_reused == true
    and s3.factor_reused == false)
end

-- determinante, classificacao e inversa complexos
do
  local abs = math.abs
  local K = require("luanumsolve_complex_systems")
  local function c(a, b) return X.complex(a, b or 0) end
  local A = {{c(1, 1), c(2)}, {c(0, 1), c(3, -1)}}
  local d = K.determinant(K.lu_factor(A))
  check("det complexo (1+i)(3-i) - 2i = 4", d.real == 4 and d.imaginary == 0, d.real .. "," .. d.imaginary)
  local d2 = K.determinant(K.lu_factor({{c(0, 1), c(0)}, {c(0), c(0, 1)}}))
  check("det de iI = -1", d2.real == -1 and d2.imaginary == 0)
  local dh = K.determinant(K.cholesky_factor({{c(2), c(0, 1)}, {c(0, -1), c(2)}}))
  check("det pelo Cholesky hermitiano = 3", abs(dh.real - 3) < 1e-15 and dh.imaginary == 0, dh.real)
  local dn, l10, arg = K.determinant(K.lu_factor({{c(0, 1e200), c(0)}, {c(0), c(1e200)}}))
  check("det complexo fora da faixa: nil, log10 e argumento", dn == nil and abs(l10 - 400) < 1e-9
    and abs(arg - math.pi / 2) < 1e-15, tostring(dn))

  local inv = K.inverse(K.lu_factor(A)).inverse
  check("inversa complexa = adj/det", abs(inv[1][1].real - 0.75) < 1e-15 and abs(inv[1][1].imaginary + 0.25) < 1e-15
    and abs(inv[2][2].real - 0.25) < 1e-15 and abs(inv[2][2].imaginary - 0.25) < 1e-15 and abs(inv[1][2].real + 0.5) < 1e-15)

  local function cls(M, b) return K.classify(M, b) end
  local S = {{c(1), c(2, 1)}, {c(1, 1), c(1, 3)}}                -- linha 2 = (1+i) linha 1
  local k1 = cls(S, {c(1), c(1, 1)})
  check("gaussianos: indeterminado exato", k1.class == "indeterminado" and k1.exact and k1.rank == 1 and k1.free == 1)
  local k2 = cls(S, {c(1), c(1)})
  check("gaussianos: impossivel exato", k2.class == "impossível" and k2.exact and k2.rank_aug == 2)
  local k3 = cls(A, {c(1), c(1)})
  check("gaussianos: determinado com det exato", k3.class == "determinado" and k3.det.real == 4 and k3.det.imaginary == 0)
  local h = {{c(0.5), c(1, 0.5)}, {c(0.5, 0.5), c(0.5, 1.5)}}
  check("nao inteiros: posto numerico", not cls(h, {c(0.5), c(0.5, 0.5)}).exact
    and cls(h, {c(0.5), c(0.5, 0.5)}).class == "indeterminado" and cls(h, {c(0.5), c(0.7)}).class == "impossível")
  local G = {{c(2 ^ 31, 2 ^ 31), c(1)}, {c(1), c(2 ^ 31, -2 ^ 31)}}
  check("gaussianos grandes caem no posto numerico", not cls(G, nil).exact and cls(G, nil).rank == 2)
  check("so o posto (b = nil)", cls(S, nil).rank == 1 and cls(S, nil).class == nil)
end

print(string.format("\n%d passaram, %d falharam", passed, failed))
os.exit(failed == 0 and 0 or 1)
