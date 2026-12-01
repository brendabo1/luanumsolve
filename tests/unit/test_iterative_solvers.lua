-- Uso (na raiz do repositorio): texlua tests/unit/test_iterative_solvers.lua
package.path = "./src/lua/?.lua;./?.lua;" .. package.path
local I = require("luanumsolve_iterative_solvers")
local D = require("luanumsolve_direct_solvers")
local abs, max = math.abs, math.max

local passed, failed = 0, 0
local function check(name, cond, detail)
  if cond then passed = passed + 1
  else failed = failed + 1; print("FALHOU: " .. name .. (detail and (" -> " .. tostring(detail)) or "")) end
end

local function poisson(n)
  local A = {}
  for i = 1, n do A[i] = {}; for j = 1, n do A[i][j] = 0.0 end end
  for i = 1, n do
    A[i][i] = 2.0
    if i > 1 then A[i][i - 1] = -1.0 end
    if i < n then A[i][i + 1] = -1.0 end
  end
  return A
end
local function matvec(A, x)
  local b = {}
  for i = 1, #A do local s = 0.0; for j = 1, #A do s = s + A[i][j] * x[j] end; b[i] = s end
  return b
end
local function ones(n) local x = {}; for i = 1, n do x[i] = 1.0 end; return x end
local function errinf(x, y) local e = 0; for i = 1, #x do e = max(e, abs(x[i] - y[i])) end; return e end
local function run(A, b, method, extra)
  local csr = I.csr_from_dense(A)
  local o = {method = method, tolerance = 1e-10, limit = 100000, mode = "relative"}
  for k, v in pairs(extra or {}) do o[k] = v end
  return I.solve(csr, b, o)
end

math.randomseed(7)

-- 1. Poisson 1D n=40: todos convergem para a solucao conhecida
do
  local n = 40
  local A = poisson(n)
  local b = matvec(A, ones(n))
  for _, m in ipairs({"jacobi", "gauss-seidel", "sor", "ssor"}) do
    local r = run(A, b, m, {omega = "auto"})
    check("Poisson40 " .. m .. " converge", r.converged, r.message)
    check("Poisson40 " .. m .. " erro pequeno", r.x and errinf(r.x, ones(n)) < 1e-6)
  end
end

-- 2. SOR com omega automatico reduz muito as iteracoes (Poisson n=100)
do
  local n = 100
  local A = poisson(n)
  local b = matvec(A, ones(n))
  local gs = run(A, b, "gauss-seidel")
  local sor = run(A, b, "sor", {omega = "auto"})
  local ja = run(A, b, "jacobi")
  print(string.format("  Poisson100: Jacobi=%d it, GS=%d it, SOR(w=%.4f auto, rho_J=%.5f)=%d it",
    ja.iterations, gs.iterations, sor.omega, sor.rho_jacobi, sor.iterations))
  check("SOR auto >= 5x menos iteracoes que GS", sor.converged and sor.iterations * 5 <= gs.iterations)
  check("GS ~ metade das iteracoes de Jacobi", gs.iterations < ja.iterations)
end

-- 3. diagonal nula tratada por permutacao de linhas
do
  local A = {{0, 1, 0}, {4, 0, 1}, {0, 1, 3}}
  local x = {1.0, 2.0, 3.0}
  local b = matvec(A, x)
  local csr = I.csr_from_dense(A)
  local direct = I.solve(csr, b, {method = "jacobi", tolerance = 1e-10, limit = 100})
  check("diagonal nula sem permutacao e rejeitada", direct.code == "zerodiag")
  local fixed, perm = I.fix_diagonal(csr)
  check("fix_diagonal encontra permutacao", fixed ~= nil and perm ~= nil)
  local pb = {}
  for j = 1, 3 do pb[j] = b[perm[j]] end
  local r = I.solve(fixed, pb, {method = "gauss-seidel", tolerance = 1e-12, limit = 5000})
  check("GS resolve apos permutacao", r.converged and errinf(r.x, x) < 1e-8, r.message)
  local _, msg = I.fix_diagonal(I.csr_from_dense({{1, 1}, {0, 0}}))
  check("estruturalmente singular detectado", type(msg) == "string")
end

-- 4. divergencia detectada cedo (Jacobi em matriz nao dominante)
do
  local A = {{1, 2}, {3, 1}}
  local b = matvec(A, {1.0, 1.0})
  local r = run(A, b, "jacobi", {limit = 100000})
  check("Jacobi divergente abortado", r.code == "diverged" and r.iterations < 2000,
    r.code .. " it=" .. tostring(r.iterations))
end

-- 5. tolerancia abaixo de epsilon: clampada e nao entra em laco infinito
do
  local A = poisson(10)
  local b = matvec(A, ones(10))
  local r = run(A, b, "gauss-seidel", {tolerance = 1e-30, limit = 20000})
  check("tolerancia 1e-30 sinalizada como clampada", r.tolerance_clamped == true)
  check("termina com status coerente", r.code == "ok" or r.code == "stagnated" or r.code == "limit", r.code)
  print(string.format("  tol=1e-30 -> code=%s it=%d", r.code, r.iterations))
end

-- 6. x0 exato: zero iteracoes
do
  local A = poisson(8)
  local xt = {}
  for i = 1, 8 do xt[i] = i * 1.0 end
  local b = matvec(A, xt)
  local r = run(A, b, "jacobi", {x0 = xt})
  check("x0 exato -> 0 iteracoes (Jacobi)", r.converged and r.iterations == 0, r.iterations)
  local g = run(A, b, "gauss-seidel", {x0 = xt})
  check("x0 exato -> convergido (GS)", g.converged and g.iterations <= 1, g.iterations)
end

-- 7. omega invalido
do
  local A = poisson(5)
  local r = run(A, matvec(A, ones(5)), "sor", {omega = 2.5})
  check("omega fora de (0,2) rejeitado", r.code == "badomega")
end

-- 8. matriz dominante aleatoria: iterativos concordam com LU
do
  local n = 60
  local A = {}
  for i = 1, n do
    A[i] = {}
    local off = 0
    for j = 1, n do
      if j ~= i then A[i][j] = (math.random() * 2 - 1); off = off + abs(A[i][j]) else A[i][j] = 0 end
    end
    A[i][i] = off * 1.5 + 1
  end
  local xt = {}
  for i = 1, n do xt[i] = math.random() * 4 - 2 end
  local b = matvec(A, xt)
  local lu = D.gauss(A, b)
  for _, m in ipairs({"jacobi", "gauss-seidel", "sor", "ssor"}) do
    local r = run(A, b, m, {tolerance = 1e-13, omega = m == "sor" and 1.1 or nil})
    check("dominante " .. m, r.converged and errinf(r.x, lu.x) < 1e-10 and r.dominant == true, r.message)
  end
end

-- 9. triplas: duplicadas e desordenadas
do
  local csr = I.csr_from_triples({2, 1, 1, 2}, {2, 2, 1, 1}, {3.0, 1.0, 2.0, 1.0}, 2)
  check("triplas desordenadas ordenadas por coluna", csr and csr.idx[1] == 1 and csr.idx[2] == 2 and csr.val[2] == 1.0)
  local dup, msg = I.csr_from_triples({1, 1}, {1, 1}, {1.0, 2.0}, 2)
  check("coordenada duplicada detectada", dup == nil and msg:find("duplicada"))
end

-- 10. residuo do Jacobi e exato: bate com o residuo recomputado em cada passo (pequeno caso)
do
  local A = {{4, 1}, {2, 5}}
  local csr = I.csr_from_dense(A)
  local b = {1.0, 2.0}
  local r = I.solve(csr, b, {method = "jacobi", tolerance = 1e-14, limit = 1000})
  local direct = I.residual_inf(csr, b, r.x, true)
  check("Jacobi: residuo final consistente", r.converged and abs(direct - r.residual) <= 1e-18)
end

print(string.format("\n%d passaram, %d falharam", passed, failed))
os.exit(failed == 0 and 0 or 1)
