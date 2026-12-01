-- Reproduz os tempos citados no artigo (Resultados, subsecao Desempenho).
-- Uso (na raiz do repositorio): texlua bench/bench_artigo.lua
--
-- 1. Chamada completa ao \solveSystem (api.solve_system: leitura do texto, analise da matriz,
--    eliminacao de Gauss e diagnostico), matrizes densas com entradas aleatorias em [-1, 1].
--    n <= 20: media de 2000 repeticoes, melhor de 3 rodadas; n = 50: melhor de 5 execucoes.
--    O cache do ultimo sistema lido e limpo antes de cada chamada, para medir a leitura sempre.
-- 2. So a fatoracao: Cholesky (D.cholesky_factor) contra LU (D.lu_factor) em matrizes simetricas
--    definidas positivas (B^T B + n I), n = 20, 50, 100, melhor de 5; e a chamada completa com
--    method=cholesky contra method=lu em n = 50.
-- Os valores dependem do computador; os do artigo foram medidos num AMD Ryzen 5 2600 (Windows 11,
-- LuaTeX 1.25). O que se compara entre maquinas e a ordem de grandeza e a razao entre os metodos.
package.path = "./src/lua/?.lua;" .. package.path
tex = tex or {sprint = function() end}           -- a publicacao em macros nao interessa aqui
local api = require("luanumsolve_bridge")
local D = require("luanumsolve_direct_solvers")
local huge = math.huge
local OPTS = {warnings = "false"}

math.randomseed(20261201)
local function rnd() return 2 * math.random() - 1 end

local function dense_text(n)
  local rows, b = {}, {}
  for i = 1, n do
    local r = {}
    for j = 1, n do r[j] = string.format("%.6f", rnd()) end
    rows[i] = table.concat(r, ",")
    b[i] = string.format("%.6f", rnd())
  end
  return table.concat(rows, ";"), table.concat(b, ",")
end

local function spd(n)
  local B, A = {}, {}
  for i = 1, n do B[i] = {} for j = 1, n do B[i][j] = rnd() end end
  for i = 1, n do
    A[i] = {}
    for j = 1, n do
      local s = 0.0
      for k = 1, n do s = s + B[k][i] * B[k][j] end
      A[i][j] = s + (i == j and n or 0)
    end
  end
  return A
end

local function as_text(A)
  local rows, b = {}, {}
  for i = 1, #A do
    local r = {}
    for j = 1, #A do r[j] = string.format("%.17g", A[i][j]) end
    rows[i] = table.concat(r, ",")
    b[i] = "1"
  end
  return table.concat(rows, ";"), table.concat(b, ",")
end

-- melhor de `rounds` rodadas; em cada rodada, media de `reps` execucoes (segundos)
local function measure(f, reps, rounds)
  local best = huge
  for _ = 1, rounds do
    collectgarbage("collect")
    local t = os.clock()
    for _ = 1, reps do f() end
    t = (os.clock() - t) / reps
    if t < best then best = t end
  end
  return best
end

local function ms(t) return string.format("%8.3f ms", 1000 * t) end

print("== 1. Chamada completa ao \\solveSystem (Gauss), entradas aleatorias em [-1, 1] ==")
for _, n in ipairs({2, 10, 20, 50}) do
  local A, b = dense_text(n)
  local reps, rounds = 2000, 3
  if n > 20 then reps, rounds = 1, 5 end
  local t = measure(function()
    api.clear_cache()
    api.solve_system("bench", A, b, OPTS)
  end, reps, rounds)
  print(string.format("n = %3d  %s   (%s)", n, ms(t),
    n > 20 and "melhor de 5 execucoes" or "media de 2000, melhor de 3 rodadas"))
end

print("\n== 2. So a fatoracao, matrizes simetricas definidas positivas (melhor de 5) ==")
print(string.format("%5s %12s %12s %8s", "n", "Cholesky", "LU", "razao"))
for _, n in ipairs({20, 50, 100}) do
  local A = spd(n)
  local reps = n <= 20 and 200 or (n <= 50 and 20 or 5)
  local tc = measure(function() D.cholesky_factor(A, {}) end, reps, 5)
  local tl = measure(function() D.lu_factor(A, {}) end, reps, 5)
  print(string.format("%5d %12s %12s %8.2f", n, ms(tc), ms(tl), tc / tl))
end

print("\n== 3. Chamada completa, n = 50, matriz SPD: Cholesky contra LU (melhor de 5) ==")
do
  local A, b = as_text(spd(50))
  for _, m in ipairs({"cholesky", "lu"}) do
    local t = measure(function()
      api.clear_cache()
      api.solve_system("bench", A, b, {warnings = "false", method = m})
    end, 1, 5)
    print(string.format("%-9s %s", m, ms(t)))
  end
end
