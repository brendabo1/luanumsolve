-- Uso (na raiz do repositorio): texlua bench/bench_direct_solvers.lua
package.path = "./src/lua/?.lua;./?.lua;" .. package.path
local D = require("luanumsolve_direct_solvers")
local EPS = D.EPS
local abs, max, huge = math.abs, math.max, math.huge

local function finite(v) return v == v and v ~= huge and v ~= -huge end

------------------------------------------------ V0: logica atual do pacote (caminho denso)
local function v0_solve(A, b)
  local n = #A
  local rows, rhs = {}, {}
  for i = 1, n do
    local s = 0
    for j = 1, n do s = max(s, abs(A[i][j])) end
    local r = {}
    for j = 1, n do r[j] = A[i][j] / s end
    rows[i], rhs[i] = r, b[i] / s
  end
  local factor = {matrix = {}, permutation = {}}
  for row = 1, n do
    local target = {}
    for c = 1, n do target[c] = 0 end
    for idx, v in ipairs(rows[row]) do target[idx] = v end
    factor.matrix[row], factor.permutation[row] = target, row
  end
  local threshold = 10 * EPS * n
  for pivot = 1, n do
    local pr = pivot
    for row = pivot + 1, n do
      if abs(factor.matrix[row][pivot]) > abs(factor.matrix[pr][pivot]) then pr = row end
    end
    if abs(factor.matrix[pr][pivot]) <= threshold then return nil, "singular" end
    if pr ~= pivot then
      factor.matrix[pivot], factor.matrix[pr] = factor.matrix[pr], factor.matrix[pivot]
      factor.permutation[pivot], factor.permutation[pr] = factor.permutation[pr], factor.permutation[pivot]
    end
    local pd = factor.matrix[pivot]
    for row = pivot + 1, n do
      local t = factor.matrix[row]
      local m = t[pivot] / pd[pivot]
      t[pivot] = m
      for c = pivot + 1, n do
        t[c] = t[c] - m * pd[c]
        if not finite(t[c]) then return nil, "overflow" end
      end
    end
  end
  local x = {}
  for row = 1, n do
    local v = rhs[factor.permutation[row]]
    for c = 1, row - 1 do v = v - factor.matrix[row][c] * x[c] end
    x[row] = v
  end
  for row = n, 1, -1 do
    local v = x[row]
    for c = row + 1, n do v = v - factor.matrix[row][c] * x[c] end
    x[row] = v / factor.matrix[row][row]
  end
  return x
end

------------------------------------------------ V1: novo nucleo (sem rcond / com rcond+auto)
local function v1_solve(A, b)
  local F, err = D.lu_factor(A, {rcond = false})
  if not F then return nil, err.code end
  return D.lu_solve(F, b, {refine = "off"}).x
end
local function v1_full(A, b)
  local F, err = D.lu_factor(A)
  if not F then return nil, err.code end
  return D.lu_solve(F, b).x
end

------------------------------------------------ V2: array plano linha-principal com offsets
local function v2_solve(A, b)
  local n = #A
  local a, off, perm = {}, {}, {}
  for i = 1, n do
    local s = 0
    for j = 1, n do s = max(s, abs(A[i][j])) end
    off[i], perm[i] = (i - 1) * n, i
    for j = 1, n do a[(i - 1) * n + j] = A[i][j] / s end
  end
  local rhs = {}
  for i = 1, n do
    local s = 0
    for j = 1, n do s = max(s, abs(A[i][j])) end
    rhs[i] = b[i] / s
  end
  for k = 1, n do
    local p, best = k, abs(a[off[k] + k])
    for i = k + 1, n do local v = abs(a[off[i] + k]); if v > best then p, best = i, v end end
    if best <= 10 * EPS * n then return nil, "singular" end
    off[k], off[p] = off[p], off[k]; perm[k], perm[p] = perm[p], perm[k]
    local po = off[k]; local pk = a[po + k]
    for i = k + 1, n do
      local ro = off[i]
      local m = a[ro + k] / pk
      a[ro + k] = m
      if m ~= 0 then for j = k + 1, n do a[ro + j] = a[ro + j] - m * a[po + j] end end
    end
  end
  local x = {}
  for i = 1, n do
    local v = rhs[perm[i]]; local ro = off[i]
    for j = 1, i - 1 do v = v - a[ro + j] * x[j] end
    x[i] = v
  end
  for i = n, 1, -1 do
    local v = x[i]; local ro = off[i]
    for j = i + 1, n do v = v - a[ro + j] * x[j] end
    x[i] = v / a[ro + i]
  end
  return x
end

------------------------------------------------ V3: pivotamento completo (sem equilibrio)
local function v3_solve(A, b)
  local n = #A
  local M, rhs, cp = {}, {}, {}
  for i = 1, n do M[i] = {}; for j = 1, n do M[i][j] = A[i][j] end; rhs[i] = b[i]; cp[i] = i end
  for k = 1, n do
    local pi, pj, best = k, k, -1
    for i = k, n do for j = k, n do local v = abs(M[i][j]); if v > best then pi, pj, best = i, j, v end end end
    if best <= 10 * EPS * n then return nil, "singular" end
    M[k], M[pi] = M[pi], M[k]; rhs[k], rhs[pi] = rhs[pi], rhs[k]
    if pj ~= k then
      for i = 1, n do M[i][k], M[i][pj] = M[i][pj], M[i][k] end
      cp[k], cp[pj] = cp[pj], cp[k]
    end
    local prow, pk = M[k], M[k][k]
    for i = k + 1, n do
      local row = M[i]; local m = row[k] / pk
      if m ~= 0 then
        for j = k + 1, n do row[j] = row[j] - m * prow[j] end
        rhs[i] = rhs[i] - m * rhs[k]
      end
    end
  end
  local y = {}
  for i = n, 1, -1 do
    local v = rhs[i]
    for j = i + 1, n do v = v - M[i][j] * y[j] end
    y[i] = v / M[i][i]
  end
  local x = {}
  for k = 1, n do x[cp[k]] = y[k] end
  return x
end

------------------------------------------------ infraestrutura
math.randomseed(2026)
local function random_matrix(n)
  local A = {}
  for i = 1, n do A[i] = {}; for j = 1, n do A[i][j] = math.random() * 2 - 1 end end
  return A
end
local function matvec(A, x)
  local b = {}
  for i = 1, #A do local s = 0.0; for j = 1, #A do s = s + A[i][j] * x[j] end; b[i] = s end
  return b
end
local function ones(n) local x = {}; for i = 1, n do x[i] = 1.0 end; return x end
local function best_time(f, reps)
  local best = huge
  for _ = 1, reps do
    collectgarbage("collect")
    local t = os.clock(); f(); t = os.clock() - t
    if t < best then best = t end
  end
  return best
end

local variants = {
  {"V0 atual (finite/elem, ipairs, divisao)", v0_solve},
  {"V1 novo nucleo (sem rcond)", v1_solve},
  {"V1+ novo nucleo + rcond + refino auto", v1_full},
  {"V2 array plano + offsets", v2_solve},
  {"V3 pivotamento completo", v3_solve},
}

print("== Tempo (s), melhor de 3, matriz densa aleatoria ==")
print(string.format("%-42s %8s %8s %8s", "variante", "n=50", "n=100", "n=200"))
local data = {}
for _, n in ipairs({50, 100, 200}) do
  local A = random_matrix(n); data[n] = {A = A, b = matvec(A, ones(n))}
end
for _, v in ipairs(variants) do
  local cells = {}
  for _, n in ipairs({50, 100, 200}) do
    cells[#cells + 1] = string.format("%8.4f", best_time(function() v[2](data[n].A, data[n].b) end, 3))
  end
  print(string.format("%-42s %s", v[1], table.concat(cells, " ")))
end

print("\n== Matriz esparsa/banda (tridiagonal, n=200): efeito do atalho multiplicador==0 ==")
do
  local n = 200
  local A = {}
  for i = 1, n do A[i] = {}; for j = 1, n do A[i][j] = 0.0 end end
  for i = 1, n do
    A[i][i] = 4.0
    if i > 1 then A[i][i - 1] = -1.0 end
    if i < n then A[i][i + 1] = -1.0 end
  end
  local b = matvec(A, ones(n))
  for _, v in ipairs({variants[1], variants[2], variants[4]}) do
    print(string.format("%-42s %8.4f", v[1], best_time(function() v[2](A, b) end, 3)))
  end
end

print("\n== Varios lados direitos (n=100, 20 RHS): refatorar x reutilizar ==")
do
  local n, k = 100, 20
  local A = data[100].A
  local Bs = {}
  for j = 1, k do Bs[j] = matvec(A, ones(n)) end
  local t_refactor = best_time(function() for j = 1, k do v1_solve(A, Bs[j]) end end, 3)
  local t_reuse = best_time(function()
    local F = D.lu_factor(A, {rcond = false})
    for j = 1, k do D.lu_solve(F, Bs[j], {refine = "off"}) end
  end, 3)
  local t_gauss = best_time(function() D.gauss(A, Bs) end, 3)
  print(string.format("refatorar a cada RHS      : %8.4f s", t_refactor))
  print(string.format("LU reutilizada             : %8.4f s", t_reuse))
  print(string.format("Gauss [A|B] (20 colunas)   : %8.4f s", t_gauss))
end

print("\n== Acuracia: erro direto ||x - x*||_inf com x* = (1,...,1) ==")
local function hilbert_exact(n)
  local function gcd(a, b) while b ~= 0 do a, b = b, a % b end; return a end
  local l = 1
  for k = 1, 2 * n - 1 do l = l // gcd(l, k) * k end
  local A = {}
  for i = 1, n do A[i] = {}; for j = 1, n do A[i][j] = (l // (i + j - 1)) + 0.0 end end
  return A
end
local function wilkinson(n)
  local W = {}
  for i = 1, n do W[i] = {}; for j = 1, n do W[i][j] = (i == j or j == n) and 1.0 or (i > j and -1.0 or 0.0) end end
  return W
end
local function colscaled(n)
  local A = random_matrix(n)
  for i = 1, n do for j = 1, n do A[i][j] = A[i][j] * 10.0 ^ (-3 * (j % 7)) end end
  return A
end
local cases = {
  {"aleatoria n=100", random_matrix(100)},
  {"Hilbert exata n=8", hilbert_exact(8)},
  {"Hilbert exata n=10", hilbert_exact(10)},
  {"Wilkinson n=45 (crescimento 2^44)", wilkinson(45)},
  {"colunas em escalas 1e0..1e-18, n=40", colscaled(40)},
}
local names = {"V0", "V1", "V1+", "V3"}
local fns = {v0_solve, v1_solve, v1_full, v3_solve}
print(string.format("%-38s %9s %9s %9s %9s", "caso", names[1], names[2], names[3], names[4]))
for _, c in ipairs(cases) do
  local A = c[2]; local n = #A
  local xt = ones(n)
  local b = matvec(A, xt)
  local cells = {}
  for k, f in ipairs(fns) do
    local x, why = f(A, b)
    if x then
      local e = 0
      for i = 1, n do e = max(e, abs(x[i] - 1)) end
      cells[k] = string.format("%9.1e", e)
    else cells[k] = string.format("%9s", why:sub(1, 9)) end
  end
  print(string.format("%-38s %s", c[1], table.concat(cells, " ")))
end

print("\n== Erro retroativo normwise: ||b - A x||_inf / (||A||_inf ||x||_inf + ||b||_inf), residuo via Dot2 ==")
print(string.format("%-38s %9s %9s %9s %9s", "caso", names[1], names[2], names[3], names[4]))
for _, c in ipairs(cases) do
  local A = c[2]; local n = #A
  local b = matvec(A, ones(n))
  local anorm, bnorm = 0, 0
  for i = 1, n do
    local s = 0
    for j = 1, n do s = s + abs(A[i][j]) end
    anorm = max(anorm, s); bnorm = max(bnorm, abs(b[i]))
  end
  local cells = {}
  for k, f in ipairs(fns) do
    local x, why = f(A, b)
    if x then
      local r, xn = 0, 0
      for i = 1, n do
        r = max(r, abs(D.residual_dot2(A[i], x, b[i], n)))
        xn = max(xn, abs(x[i]))
      end
      cells[k] = string.format("%9.1e", r / (anorm * xn + bnorm))
    else cells[k] = string.format("%9s", why:sub(1, 9)) end
  end
  print(string.format("%-38s %s", c[1], table.concat(cells, " ")))
end
