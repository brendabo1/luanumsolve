-- Uso (na raiz do repositorio): texlua tests/unit/test_properties.lua
-- Testes de propriedade com semente fixa (cenarios de validacao do grupo G8, CT-03 e CT-20).
-- Cada cenario imprime "CT-xx: ok (...)" ou "CT-xx: FALHOU (...)"; o relatorio de validacao le essas linhas.
package.path = "./src/lua/?.lua;./?.lua;" .. package.path
tex = {sprint = function() end}
local D = require("luanumsolve_direct_solvers")
local I = require("luanumsolve_iterative_solvers")
local api = require("luanumsolve_bridge")
local C = require("luanumsolve_utils")
local EPS = D.EPS
local abs, max = math.abs, math.max

local passed, failed = 0, 0
local function check(name, cond, detail)
  if cond then passed = passed + 1
  else failed = failed + 1; print("FALHOU: " .. name .. (detail and (" -> " .. tostring(detail)) or "")) end
  return cond
end
local function scenario(id, ok, detail)
  check(id, ok, detail)
  print(string.format("%s: %s (%s)", id, ok and "ok" or "FALHOU", detail))
end

math.randomseed(20261127)
local function random_matrix(n, dominant)
  local A = {}
  for i = 1, n do
    A[i] = {}
    local s = 0
    for j = 1, n do A[i][j] = math.random() * 2 - 1; s = s + abs(A[i][j]) end
    if dominant then A[i][i] = s + 1 end
  end
  return A
end
local function random_vector(n)
  local v = {}
  for i = 1, n do v[i] = math.random() * 2 - 1 end
  return v
end
local function same(x, y)
  if #x ~= #y then return false end
  for i = 1, #x do if x[i] ~= y[i] then return false end end
  return true
end
local function errinf(x, y) local e = 0; for i = 1, #x do e = max(e, abs(x[i] - y[i])) end; return e end

-- CT-03: varios lados direitos == resolucoes isoladas == LU, bit a bit
do
  local cases, bad = 200, 0
  for _ = 1, cases do
    local n = math.random(1, 30)
    local A = random_matrix(n)
    local B = {random_vector(n), random_vector(n), random_vector(n)}
    local g = D.gauss(A, B)
    if g.solutions then
      local F = D.lu_factor(A)
      for c = 1, 3 do
        local alone = D.gauss(A, B[c])
        local lu = D.lu_solve(F, B[c])
        if not (same(g.solutions[c], alone.x) and same(alone.x, lu.x)) then bad = bad + 1 end
      end
    end
  end
  scenario("CT-03", bad == 0, string.format("%d sistemas x 3 lados direitos, %d diferencas", cases, bad))
end

-- CT-20: ida e volta exata do valor cru (%.17g), incluindo subnormais e extremos
do
  local values, bad = {0.1, 1 / 3, -2.5e-17, 5e-324, 2.2250738585072014e-308, 1.7976931348623157e308,
    -1.7976931348623157e308, 4.9406564584124654e-324, 123456789012345678.0}, 0
  for _ = 1, 10000 do
    local e = math.random(-320, 300)
    values[#values + 1] = (math.random() * 2 - 1) * 10.0 ^ e
  end
  for _, v in ipairs(values) do
    local t = api.raw(v)
    if not t or C.parse_number(t) ~= v then bad = bad + 1 end -- o mesmo leitor que le a matriz
  end
  scenario("CT-20", bad == 0, string.format("%d valores, %d sem ida e volta exata", #values, bad))
end

-- CT-25: escalar A e b por 2^k nao muda x (equilibrio por potencias de 2)
do
  local cases, bad = 300, 0
  for _ = 1, cases do
    local n = math.random(1, 30)
    local A, b = random_matrix(n), random_vector(n)
    local k = math.random(-100, 100)
    local s = 2.0 ^ k
    local As, bs = {}, {}
    for i = 1, n do
      As[i] = {}
      for j = 1, n do As[i][j] = A[i][j] * s end
      bs[i] = b[i] * s
    end
    local r1, r2 = D.gauss(A, b), D.gauss(As, bs)
    if r1.x and not (r2.x and same(r1.x, r2.x)) then bad = bad + 1 end
  end
  scenario("CT-25", bad == 0, string.format("%d casos com fator 2^k, k em [-100,100], %d diferencas", cases, bad))
end

-- CT-26: permutar as linhas de [A|b] muda x no maximo dentro de 10 n kappa u
do
  local cases, bad, worst = 300, 0, 0
  for _ = 1, cases do
    local n = math.random(2, 30)
    local A, b = random_matrix(n), random_vector(n)
    local p = {}
    for i = 1, n do p[i] = i end
    for i = n, 2, -1 do local j = math.random(1, i); p[i], p[j] = p[j], p[i] end
    local Ap, bp = {}, {}
    for i = 1, n do Ap[i], bp[i] = A[p[i]], b[p[i]] end
    local r1, r2 = D.gauss(A, b, {refine = "off"}), D.gauss(Ap, bp, {refine = "off"})
    if r1.x and r2.x then
      local kappa = 1 / r1.rcond
      local rel = errinf(r1.x, r2.x) / max(C.norm_inf(r1.x), 1e-300)
      local ratio = rel / (10 * n * kappa * EPS / 2)
      worst = max(worst, ratio)
      if ratio > 1 then bad = bad + 1 end
    end
  end
  scenario("CT-26", bad == 0, string.format("%d casos, pior razao diferenca/(10 n kappa u) = %.2g", cases, worst))
end

-- CT-27: iterativo em matriz densa (CSR de densa) == esparsa (CSR de triplas), bit a bit
do
  local cases, bad = 50, 0
  local methods = {"jacobi", "gauss-seidel", "sor", "ssor"}
  for c = 1, cases do
    local n = math.random(2, 40)
    local A = random_matrix(n, true)
    for i = 1, n do for j = 1, n do if i ~= j and math.random() < 0.6 then A[i][j] = 0 end end end
    local b = random_vector(n)
    local rows, cols, vals = {}, {}, {}
    for i = 1, n do for j = 1, n do
      if A[i][j] ~= 0 then rows[#rows + 1], cols[#cols + 1], vals[#vals + 1] = i, j, A[i][j] end
    end end
    local m = methods[(c - 1) % 4 + 1]
    local opts = {method = m, omega = "auto", tolerance = 1e-12, limit = 5000, mode = "relative"}
    local d = I.solve(I.csr_from_dense(A), b, opts)
    local s = I.solve(I.csr_from_triples(rows, cols, vals, n), b, opts)
    if d.code ~= s.code or d.iterations ~= s.iterations or not same(d.x, s.x) then bad = bad + 1 end
  end
  scenario("CT-27", bad == 0, string.format("%d casos (Jacobi, GS, SOR, SSOR), %d diferencas", cases, bad))
end

-- CT-19: sistema real resolvido pelo caminho complexo == caminho real, bit a bit
-- (solucao, rcond, crescimento, trocas e passos de refino), inclusive com refinamento acionado
do
  local K = require("luanumsolve_complex_systems")
  local X = require("luanumsolve_complex")
  local bad, total = 0, 0
  for k = 1, 120 do
    local n = 2 + k % 9
    local A, b = {}, {}
    for i = 1, n do
      A[i] = {}
      for j = 1, n do A[i][j] = (k % 4 == 0) and 1 / (i + j - 1) or (math.random() * 2 - 1) end
      b[i] = math.random() * 2 - 1
    end
    local Ac, bc = {}, {}
    for i = 1, n do Ac[i] = {} for j = 1, n do Ac[i][j] = X.complex(A[i][j]) end bc[i] = X.complex(b[i]) end
    local r = D.gauss(A, b)
    local cpx = K.solve("Gauss", Ac, bc, {})
    total = total + 1
    local same_x = r.x ~= nil and cpx.x ~= nil
    if same_x then
      for i = 1, n do
        if cpx.x[i].real ~= r.x[i] or cpx.x[i].imaginary ~= 0 then same_x = false end
      end
    end
    if not (same_x and cpx.code == r.code and cpx.rcond == r.rcond and cpx.growth == r.growth
        and cpx.swaps == r.swaps and cpx.refine_steps == r.refine_steps) then bad = bad + 1 end
  end
  scenario("CT-19", bad == 0, string.format("%d sistemas reais pelo caminho complexo, %d diferencas", total, bad))
end

-- CT-27 (complexo): iterativos com Im = 0 pelo caminho complexo == caminho real, bit a bit
-- (codigo, iteracoes, omega, rho e solucao), inclusive omega automatico e diagonal reordenada
do
  local K = require("luanumsolve_complex_systems")
  local X = require("luanumsolve_complex")
  local bad, total = 0, 0
  for k = 1, 60 do
    local n = 3 + k % 10
    local A = random_matrix(n, k % 3 ~= 0)
    local b = random_vector(n)
    if k % 7 == 0 then A[1][1] = 0 end
    local Ac, bc = {}, {}
    for i = 1, n do Ac[i] = {} for j = 1, n do Ac[i][j] = X.complex(A[i][j]) end bc[i] = X.complex(b[i]) end
    for _, m in ipairs({"jacobi", "gauss-seidel", "sor", "ssor"}) do
      local opts = {method = m, omega = (k % 2 == 0) and "auto" or 1.25, tolerance = 1e-12, limit = 2000, mode = "relative"}
      local csr, rhs = I.csr_from_dense(A), b
      local fixed, perm = I.fix_diagonal(csr)
      local r
      if fixed then
        if perm then rhs = {} for j = 1, n do rhs[j] = b[perm[j]] end end
        r = I.solve(fixed, rhs, opts)
      else
        r = {code = "singular"}
      end
      local names = {jacobi = "Jacobi", ["gauss-seidel"] = "Gauss-Seidel", sor = "SOR", ssor = "SSOR"}
      local cpx = K.solve(names[m], Ac, bc, {omega = opts.omega, tolerance = 1e-12, limit = 2000, mode = "relative"})
      total = total + 1
      local same = r.code == cpx.code and r.iterations == cpx.iterations and r.omega == cpx.omega and r.rho == cpx.rho
        and r.rho_jacobi == cpx.rho_jacobi and (r.x == nil) == (cpx.x == nil)
      if same and r.x then
        for i = 1, n do if cpx.x[i].real ~= r.x[i] or cpx.x[i].imaginary ~= 0 then same = false end end
      end
      if not same then bad = bad + 1 end
    end
  end
  scenario("CT-27c", bad == 0, string.format("%d casos iterativos reais pelo caminho complexo, %d diferencas", total, bad))
end

-- CT-19 (Cholesky): Cholesky real == Cholesky complexo com Im = 0, bit a bit (solucao, rcond, refino)
do
  local K = require("luanumsolve_complex_systems")
  local X = require("luanumsolve_complex")
  local bad, total = 0, 0
  for k = 1, 80 do
    local n = 2 + k % 9
    local A, b = {}, {}
    if k % 4 == 0 then
      for i = 1, n do A[i] = {} for j = 1, n do A[i][j] = 1 / (i + j - 1) end end   -- Hilbert (refino acionado)
    else
      local B = random_matrix(n, false)
      for i = 1, n do
        A[i] = {}
        for j = 1, n do local s = 0 for q = 1, n do s = s + B[q][i] * B[q][j] end A[i][j] = s end
        A[i][i] = A[i][i] + 0.1
      end
    end
    for i = 1, n do b[i] = math.random() * 2 - 1 end
    local Ac, bc = {}, {}
    for i = 1, n do Ac[i] = {} for j = 1, n do Ac[i][j] = X.complex(A[i][j]) end bc[i] = X.complex(b[i]) end
    local F = D.cholesky_factor(A)
    local Fc = K.cholesky_factor(Ac)
    total = total + 1
    local same = (F == nil) == (Fc == nil)
    if same and F then
      local r, rc = D.lu_solve(F, b), K.lu_solve(Fc, bc)
      same = r.code == rc.code and F.rcond == Fc.rcond and r.refine_steps == rc.refine_steps
      for i = 1, n do if rc.x[i].real ~= r.x[i] or rc.x[i].imaginary ~= 0 then same = false end end
    end
    if not same then bad = bad + 1 end
  end
  scenario("CT-19c", bad == 0, string.format("%d sistemas SPD: Cholesky real x complexo, %d diferencas", total, bad))
end

-- CT-05c: classificacao e determinante exatos (Bareiss) contra a LU e contra posto construido
do
  local D = require("luanumsolve_direct_solvers")
  local bad, total = 0, 0
  for k = 1, 120 do
    local n = 2 + k % 7
    local A = {}
    for i = 1, n do A[i] = {} for j = 1, n do A[i][j] = math.random(-6, 6) + 0.0 end end
    total = total + 1
    local c = D.classify(A, nil)
    local F = D.lu_factor(A)
    if not c.exact then bad = bad + 1
    elseif F then
      local d = D.determinant(F)
      if c.rank ~= n or abs(d - c.det) > 1e-9 * math.max(1, abs(c.det)) then bad = bad + 1 end
    elseif c.det ~= 0 then bad = bad + 1 end
    -- posto construido: A = B C com B n x r, C r x n; b = A y (compativel) e b + e_1 (incompativel, se possivel)
    local r = 1 + k % n
    local B, Cm, M = {}, {}, {}
    for i = 1, n do B[i] = {} for q = 1, r do B[i][q] = math.random(-3, 3) end end
    for q = 1, r do Cm[q] = {} for j = 1, n do Cm[q][j] = math.random(-3, 3) end end
    for i = 1, n do M[i] = {} for j = 1, n do local s = 0 for q = 1, r do s = s + B[i][q] * Cm[q][j] end M[i][j] = s + 0.0 end end
    local y, b = {}, {}
    for j = 1, n do y[j] = math.random(-2, 2) end
    for i = 1, n do local s = 0 for j = 1, n do s = s + M[i][j] * y[j] end b[i] = s end
    local ce = D.classify(M, b)
    local cm = D.classify(M, nil)
    total = total + 1
    -- posto(B C) <= r; o exato tem de bater com o numerico em M/3 e b compativel nunca e impossivel
    local Ms, bs = {}, {}
    for i = 1, n do Ms[i] = {} for j = 1, n do Ms[i][j] = M[i][j] / 3 end bs[i] = b[i] / 3 end
    local cn = D.classify(Ms, bs)
    if not ce.exact or ce.rank > r or ce.rank ~= cm.rank or ce.class == "impossível"
        or cn.rank ~= ce.rank or cn.class ~= ce.class then bad = bad + 1 end
  end
  scenario("CT-05c", bad == 0, string.format("%d classificacoes (exata x LU, exata x numerica), %d diferencas", total, bad))
end

-- CT-19e: classificacao, determinante e inversa complexos com Im = 0 iguais aos reais (bit a bit);
-- e, em inteiros gaussianos de posto construido, posto exato = posto numerico e det exato ~ det da LU
do
  local K = require("luanumsolve_complex_systems")
  local D = require("luanumsolve_direct_solvers")
  local X = require("luanumsolve_complex")
  local c = X.complex
  local bad, total = 0, 0
  for k = 1, 120 do
    local n = 2 + k % 6
    local A, Ac, b, bc = {}, {}, {}, {}
    for i = 1, n do
      A[i], Ac[i] = {}, {}
      for j = 1, n do
        local v = math.random(-5, 5) + 0.0
        if k % 3 == 0 then v = v / 3 end
        A[i][j], Ac[i][j] = v, c(v)
      end
      b[i] = math.random(-3, 3) + 0.0; bc[i] = c(b[i])
    end
    if k % 2 == 0 then for j = 1, n do A[n][j] = 2 * A[1][j]; Ac[n][j] = c(A[n][j]) end end
    total = total + 1
    local r, z = D.classify(A, b), K.classify(Ac, bc)
    local same = r.rank == z.rank and r.rank_aug == z.rank_aug and r.class == z.class and r.exact == z.exact
    if r.det and (not z.det or z.det.real ~= r.det or z.det.imaginary ~= 0) then same = false end
    local F, Fc = D.lu_factor(A), K.lu_factor(Ac)
    if (F == nil) ~= (Fc == nil) then same = false
    elseif F then
      local dr, dz = D.determinant(F), K.determinant(Fc)
      if dz.real ~= dr or dz.imaginary ~= 0 then same = false end
      local ir, iz = D.inverse(F).inverse, K.inverse(Fc).inverse
      for i = 1, n do for j = 1, n do
        if iz[i][j].real ~= ir[i][j] or iz[i][j].imaginary ~= 0 then same = false end
      end end
    end
    if not same then bad = bad + 1 end
    -- gaussianos: A = B C (posto <= r), b = A y; exato x numerico (A/3) e det exato x LU
    local rr = 1 + k % n
    local B, Cm, M = {}, {}, {}
    for i = 1, n do B[i] = {} for q = 1, rr do B[i][q] = {math.random(-2, 2), math.random(-2, 2)} end end
    for q = 1, rr do Cm[q] = {} for j = 1, n do Cm[q][j] = {math.random(-2, 2), math.random(-2, 2)} end end
    for i = 1, n do
      M[i] = {}
      for j = 1, n do
        local sr, si = 0, 0
        for q = 1, rr do
          local x, y = B[i][q], Cm[q][j]
          sr, si = sr + x[1] * y[1] - x[2] * y[2], si + x[1] * y[2] + x[2] * y[1]
        end
        M[i][j] = c(sr + 0.0, si + 0.0)
      end
    end
    local y = {}
    for j = 1, n do y[j] = c(math.random(-2, 2), math.random(-2, 2)) end
    local bb = {}
    for i = 1, n do local s = c(0) for j = 1, n do s = X.add(s, X.mul(M[i][j], y[j])) end bb[i] = s end
    local ce = K.classify(M, bb)
    local Ms, bs = {}, {}
    for i = 1, n do Ms[i] = {} for j = 1, n do Ms[i][j] = X.div(M[i][j], c(3)) end bs[i] = X.div(bb[i], c(3)) end
    local cn = K.classify(Ms, bs)
    total = total + 1
    local ok = ce.exact and ce.rank <= rr and ce.class ~= "impossível" and cn.rank == ce.rank and cn.class == ce.class
    if ok and ce.rank == n then
      local det = K.determinant(K.lu_factor(M))
      ok = det and X.magnitude(X.sub(det, ce.det)) <= 1e-9 * math.max(1, X.magnitude(ce.det))
    end
    if not ok then bad = bad + 1 end
  end
  scenario("CT-19e", bad == 0, string.format("%d casos complexos (Im=0 x real; gaussianos exato x numerico), %d diferencas", total, bad))
end

print(string.format("\n%d passaram, %d falharam", passed, failed))
os.exit(failed == 0 and 0 or 1)
