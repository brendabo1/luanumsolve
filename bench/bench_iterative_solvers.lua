-- Uso (na raiz do repositorio): texlua bench/bench_iterative_solvers.lua
package.path = "./src/lua/?.lua;./?.lua;" .. package.path
local I = require("luanumsolve_iterative_solvers")
local C = require("luanumsolve_utils")
local EPS = C.EPS
local abs, max, huge = math.abs, math.max, math.huge

------------------------------------------------ logica ANTIGA (replica do pacote v2.2, caminho esparso)
local function old_prepare(csr, b)
  local n = csr.n
  local sys = {n = n, rows = {}, scaled_rhs = {}, diagonal = {}, rhs = b, scale = 0, norm_scaled = 0}
  for i = 1, n do
    local cols, orig, rs = {}, {}, 0
    for p = csr.ptr[i], csr.ptr[i + 1] - 1 do
      cols[#cols + 1], orig[#orig + 1] = csr.idx[p], csr.val[p]
      rs = max(rs, abs(csr.val[p]))
    end
    sys.rows[i] = {columns = cols, original = orig, scale = rs}
    sys.scale = max(sys.scale, rs)
  end
  sys.rhs_norm = 0
  for i = 1, n do sys.rhs_norm = max(sys.rhs_norm, abs(b[i])) end
  for i = 1, n do
    local d, rsum = sys.rows[i], 0
    local norm = {}
    for k, c in ipairs(d.columns) do
      norm[k] = d.original[k] / d.scale
      if c == i then sys.diagonal[i] = norm[k] end
      rsum = rsum + abs(d.original[k] / sys.scale)
    end
    d.values = norm
    sys.norm_scaled = max(sys.norm_scaled, rsum)
    sys.scaled_rhs[i] = b[i] / d.scale
  end
  return sys
end
local function finite(v) return v == v and v ~= huge and v ~= -huge end
local function row_sum(data, vec, omit, row, original)
  local sum = 0
  local values = original and data.original or data.values
  for index, value in ipairs(values) do
    local column = data.columns[index]
    if not omit or column ~= row then
      sum = sum + value * vec[column]
      if not finite(sum) then return nil end
    end
  end
  return sum
end
local function old_iterative(sys, tol, limit, seidel)
  local x, t = {}, {}
  for i = 1, sys.n do x[i], t[i] = 0, 0 end
  for it = 1, limit do
    local delta = 0
    for row, data in ipairs(sys.rows) do
      local s = row_sum(data, x, true, row, false)
      if s == nil then return x, it, false end   -- overflow: o original aborta aqui
      local v = (sys.scaled_rhs[row] - s) / sys.diagonal[row]
      if not finite(v) then return x, it, false end
      delta = max(delta, abs(v - x[row]))
      if seidel then x[row] = v else t[row] = v end
    end
    if not seidel then x, t = t, x end
    local rn = 0
    for row, data in ipairs(sys.rows) do
      local rs = row_sum(data, x, false, row, true)
      if rs == nil then return x, it, false end
      rn = max(rn, abs(sys.rhs[row] - rs))
    end
    local xn = 0
    for i = 1, sys.n do xn = max(xn, abs(x[i])) end
    local be = C.backward_error(sys.scale * sys.norm_scaled, xn, sys.rhs_norm, rn)
    if be and be <= tol and delta / max(1, xn) <= tol then return x, it, true end
  end
  return x, limit, false
end

------------------------------------------------ problemas
math.randomseed(99)
local function poisson_csr(n)
  local rows, cols, vals = {}, {}, {}
  for i = 1, n do
    rows[#rows + 1], cols[#cols + 1], vals[#vals + 1] = i, i, 2.0
    if i > 1 then rows[#rows + 1], cols[#cols + 1], vals[#vals + 1] = i, i - 1, -1.0 end
    if i < n then rows[#rows + 1], cols[#cols + 1], vals[#vals + 1] = i, i + 1, -1.0 end
  end
  return I.csr_from_triples(rows, cols, vals, n)
end
local function dominant_csr(n, per_row)
  local rows, cols, vals = {}, {}, {}
  for i = 1, n do
    local seen, off = {[i] = true}, 0
    for _ = 1, per_row do
      local j = math.random(1, n)
      if not seen[j] then
        seen[j] = true
        local v = math.random() * 2 - 1
        rows[#rows + 1], cols[#cols + 1], vals[#vals + 1] = i, j, v
        off = off + abs(v)
      end
    end
    rows[#rows + 1], cols[#cols + 1], vals[#vals + 1] = i, i, off * 1.2 + 1
  end
  return I.csr_from_triples(rows, cols, vals, n)
end
local function rhs_for(csr)
  local b = {}
  for i = 1, csr.n do
    local s = 0.0
    for p = csr.ptr[i], csr.ptr[i + 1] - 1 do s = s + csr.val[p] end
    b[i] = s
  end
  return b
end
local function timed(f)
  collectgarbage("collect")
  local t = os.clock(); local a, b, c = f(); return os.clock() - t, a, b, c
end

local TOL = 1e-10

print("== A) Dominante esparsa aleatoria, n=3000, ~6 nao nulos por linha, tol=1e-10 ==")
do
  local csr = dominant_csr(3000, 6)
  local b = rhs_for(csr)
  local sys = old_prepare(csr, b)
  for _, seidel in ipairs({false, true}) do
    local name = seidel and "Gauss-Seidel" or "Jacobi"
    local t0, _, it0, ok0 = timed(function() return old_iterative(sys, TOL, 10000, seidel) end)
    local t1, r = timed(function()
      return I.solve(csr, b, {method = seidel and "gauss-seidel" or "jacobi", tolerance = TOL, limit = 10000, mode = "relative"})
    end)
    print(string.format("%-13s antigo: %3d it %7.4f s | novo: %3d it %7.4f s | speedup %.1fx | ok=%s/%s",
      name, it0, t0, r.iterations, t1, t0 / t1, tostring(ok0), tostring(r.converged)))
  end
end

print("\n== B) Poisson 1D, n=200, tol=1e-10, limite padrao do pacote antigo (10000) ==")
do
  local csr = poisson_csr(200)
  local b = rhs_for(csr)
  local sys = old_prepare(csr, b)
  local t0, _, it0, ok0 = timed(function() return old_iterative(sys, TOL, 10000, true) end)
  print(string.format("GS antigo (limite 10000)     : %6d it  %7.3f s  convergiu=%s", it0, t0, tostring(ok0)))
  for _, spec in ipairs({
    {"GS novo (limite 10^6)", "gauss-seidel", nil},
    {"SOR omega=auto", "sor", "auto"},
    {"SSOR omega=auto", "ssor", "auto"},
  }) do
    local t, r = timed(function()
      return I.solve(csr, b, {method = spec[2], omega = spec[3], tolerance = TOL, limit = 1000000, mode = "relative"})
    end)
    print(string.format("%-27s: %6d it  %7.3f s  convergiu=%s  omega=%.4f", spec[1], r.iterations, t,
      tostring(r.converged), r.omega))
  end
end

print("\n== C) Custo do criterio de parada no Jacobi (n=3000, matriz A): matvecs por iteracao ==")
print("antigo: 1 varredura + 1 matvec completo por iteracao (2 passes sobre os nao nulos)")
print("novo  : 1 varredura (residuo exato do iterado antigo sai da propria varredura)")

print("\n== D) Divergencia: Jacobi em matriz nao dominante (n=500), limite 10^6 ==")
do
  local n = 500
  local rows, cols, vals = {}, {}, {}
  for i = 1, n do
    rows[#rows + 1], cols[#cols + 1], vals[#vals + 1] = i, i, 1.0
    local j = (i % n) + 1
    rows[#rows + 1], cols[#cols + 1], vals[#vals + 1] = i, j, 2.0
  end
  local csr = I.csr_from_triples(rows, cols, vals, n)
  local b = rhs_for(csr)
  local sys = old_prepare(csr, b)
  local t0, _, it0 = timed(function() return old_iterative(sys, TOL, 100000, false) end)
  local t1, r = timed(function()
    return I.solve(csr, b, {method = "jacobi", tolerance = TOL, limit = 1000000, mode = "relative"})
  end)
  print(string.format("antigo: %d it (parou so por overflow, %.3f s)   novo: %d it, code=%s (%.4f s)",
    it0, t0, r.iterations, r.code, t1))
end
