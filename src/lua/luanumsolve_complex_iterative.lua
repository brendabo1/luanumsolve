-- luanumsolve_complex_iterative.lua: Jacobi, Gauss-Seidel, SOR e SSOR para sistemas complexos.
-- Parte do pacote luanumsolve. Não depende do TeX: pode ser testado com `texlua`.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Usam o mesmo controle dos reais (I.iterate em luanumsolve_iterative_solvers): critério de parada,
-- divergência, estagnação, limite de tempo, chute inicial e reordenação de diagonal nula. A matriz
-- fica em CSR com as partes imaginárias em `vi`. Com Im = 0, o resultado é o mesmo, bit a bit, do
-- caminho real, inclusive o omega automático (propriedade CT-27c).
-- Retorno segue a convenção de luanumsolve_utils.

local C = require("luanumsolve_utils")
local I = require("luanumsolve_iterative_solvers")
local KI = {}
local EPS, finite = C.EPS, C.finite
local abs, max, sqrt = math.abs, math.max, math.sqrt
local cabs, cdivp, residual_dot2 = C.cabs, C.cdivp, C.residual_dot2

-- CSR complexo a partir de triplas {linha, coluna, complexo} (entradas nulas já omitidas).
-- Coordenada repetida é erro, como no caso real. Devolve a CSR ou nil, mensagem.
function KI.csr_from_triples(n, triples)
  local rows, cols, keys = {}, {}, {}
  for k, t in ipairs(triples) do rows[k], cols[k], keys[k] = t[1], t[2], k end
  local M, message = I.csr_from_triples(rows, cols, keys, n)
  if not M then return nil, message end
  local val, vi = {}, {}
  for q = 1, M.nnz do
    local z = triples[M.val[q]][3]
    val[q], vi[q] = z.real + 0.0, z.imaginary + 0.0
  end
  M.val, M.vi = val, vi
  return M
end

-- CSR complexo = CSR real (val = partes reais) + `vi` (partes imaginárias). Omite as entradas com
-- as duas partes nulas, como o caso real omite os zeros.
function KI.csr_from_dense(A)
  local n = #A
  local ptr, idx, val, vi, nnz = {1}, {}, {}, {}, 0
  for i = 1, n do
    for j = 1, n do
      local z = A[i][j]
      if z.real ~= 0 or z.imaginary ~= 0 then
        nnz = nnz + 1
        idx[nnz], val[nnz], vi[nnz] = j, z.real + 0.0, z.imaginary + 0.0
      end
    end
    ptr[i + 1] = nnz + 1
  end
  return {n = n, ptr = ptr, idx = idx, val = val, vi = vi, nnz = nnz}
end

-- Diagonal (partes), ||A||_inf e dominância diagonal estrita, como I.analyze.
function KI.analyze_csr(M)
  local n, ptr, idx, val, vi = M.n, M.ptr, M.idx, M.val, M.vi
  local dr, di, anorm, dominant = {}, {}, 0, true
  for i = 1, n do
    local d, ar, ai, off = 0.0, 0.0, 0.0, 0.0
    for p = ptr[i], ptr[i + 1] - 1 do
      local v = cabs(val[p], vi[p])
      if idx[p] == i then d, ar, ai = v, val[p], vi[p] else off = off + v end
    end
    dr[i], di[i] = ar, ai
    if d <= off then dominant = false end
    anorm = max(anorm, d + off)
  end
  return dr, di, anorm, dominant
end

local function is_real(M)
  for p = 1, M.nnz do if M.vi[p] ~= 0 then return false end end
  return true
end

-- A = A^H (até 1e-14 relativo)? Nesse caso os autovalores da matriz de Jacobi são reais e a
-- fórmula de Young para o omega ótimo se aplica.
local function is_hermitian(M)
  local n, ptr, idx, val, vi = M.n, M.ptr, M.idx, M.val, M.vi
  local at = {}
  for i = 1, n do
    at[i] = {}
    for p = ptr[i], ptr[i + 1] - 1 do at[i][idx[p]] = p end
  end
  for i = 1, n do
    for p = ptr[i], ptr[i + 1] - 1 do
      local j = idx[p]
      local q = at[j][i]
      local tr, ti = 0.0, 0.0
      if q then tr, ti = val[q], -vi[q] end          -- conj(a_ji)
      local d = cabs(val[p] - tr, vi[p] - ti)
      if d > 1e-14 * max(cabs(val[p], vi[p]), cabs(tr, ti)) then return false end
    end
  end
  return true
end

-- Raio espectral de B = D^-1 (L+U) para A hermitiana, por Lanczos (como I.estimate_rho_jacobi):
-- com A = A^H a diagonal é real e B é autoadjunta no produto interno <u,v>_D = Σ |d_i| conj(u_i) v_i,
-- então a tridiagonal de Lanczos é real e seus valores de Ritz extremos aproximam lambda_min e
-- lambda_max de B; rho = max(|lmin|, |lmax|). Mesma heurística do caso real para o omega de Young.
local function estimate_rho_hermitian(M, dr, steps)
  local n, ptr, idx, val, vi = M.n, M.ptr, M.idx, M.val, M.vi
  steps = math.min(steps or 40, n)
  local wt = {}
  for i = 1, n do wt[i] = abs(dr[i]) end
  local function dot(ur, ui, vr, vi_)        -- Re <u, v>_D
    local s = 0.0
    for i = 1, n do s = s + wt[i] * (ur[i] * vr[i] + ui[i] * vi_[i]) end
    return s
  end
  local function applyB(xr, xi, outr, outi)
    for i = 1, n do
      local sr, si = 0.0, 0.0
      for p = ptr[i], ptr[i + 1] - 1 do
        local j = idx[p]
        if j ~= i then
          sr = sr - (val[p] * xr[j] - vi[p] * xi[j])
          si = si - (val[p] * xi[j] + vi[p] * xr[j])
        end
      end
      outr[i], outi[i] = sr / dr[i], si / dr[i]
    end
  end
  local vr, vim, pr, pim, wr, wi = {}, {}, {}, {}, {}, {}
  for i = 1, n do vr[i], vim[i], pr[i], pim[i] = 1 + 0.5 * math.sin(i * 1.7), 0.0, 0.0, 0.0 end
  local nrm = sqrt(dot(vr, vim, vr, vim))
  for i = 1, n do vr[i], vim[i] = vr[i] / nrm, vim[i] / nrm end
  local alpha, beta, m, b_prev = {}, {}, 0, 0.0
  for j = 1, steps do
    applyB(vr, vim, wr, wi)
    local a = dot(wr, wi, vr, vim)
    if not finite(a) then return 0 end
    alpha[j], m = a, j
    for i = 1, n do
      wr[i] = wr[i] - a * vr[i] - b_prev * pr[i]
      wi[i] = wi[i] - a * vim[i] - b_prev * pim[i]
    end
    local bj = sqrt(dot(wr, wi, wr, wi))
    if j == steps or bj < 1e-12 then break end
    beta[j], b_prev = bj, bj
    for i = 1, n do pr[i], pim[i], vr[i], vim[i] = vr[i], vim[i], wr[i] / bj, wi[i] / bj end
  end
  if m == 0 then return 0 end
  local lmax = I.tridiag_extreme(alpha, beta, m, true)
  local lmin = I.tridiag_extreme(alpha, beta, m, false)
  return max(abs(lmax), abs(lmin))
end

-- Núcleo complexo para I.iterate: x é o par {r = {...}, i = {...}}.
local function kernel(M, dr, di, br, bi, anorm)
  local n, ptr, idx, val, vi = M.n, M.ptr, M.idx, M.val, M.vi
  local K = {n = n, anorm = anorm}
  function K.norm(x)
    local m = 0
    for i = 1, n do
      local v = cabs(x.r[i], x.i[i])
      if v > m or v ~= v then m = v end
    end
    return m
  end
  -- Mesma ordem de operações do caso real: s = Σ a x; r = b - s; x_novo = x + (w r) / d.
  function K.jacobi(x, xn, w)
    local rmax, xmax = 0, 0
    for i = 1, n do
      local sr, si = 0.0, 0.0
      for p = ptr[i], ptr[i + 1] - 1 do
        local j = idx[p]
        local ar, ai, xr, xi = val[p], vi[p], x.r[j], x.i[j]
        sr = sr + (ar * xr - ai * xi)
        si = si + (ar * xi + ai * xr)
      end
      local rr, ri = br[i] - sr, bi[i] - si
      local qr, qi = cdivp(w * rr, w * ri, dr[i], di[i])
      local xr, xi = x.r[i], x.i[i]
      xn.r[i], xn.i[i] = xr + qr, xi + qi
      local ra = cabs(rr, ri)
      if ra > rmax or ra ~= ra then rmax = ra end
      local xa = cabs(xr, xi)
      if xa > xmax or xa ~= xa then xmax = xa end
    end
    return rmax, xmax
  end
  function K.gs(x, first, last, step, w)
    local rmax, xmax = 0, 0
    for i = first, last, step do
      local sr, si = 0.0, 0.0
      for p = ptr[i], ptr[i + 1] - 1 do
        local j = idx[p]
        local ar, ai, xr, xi = val[p], vi[p], x.r[j], x.i[j]
        sr = sr + (ar * xr - ai * xi)
        si = si + (ar * xi + ai * xr)
      end
      local rr, ri = br[i] - sr, bi[i] - si
      local qr, qi = cdivp(w * rr, w * ri, dr[i], di[i])
      local xr, xi = x.r[i] + qr, x.i[i] + qi
      x.r[i], x.i[i] = xr, xi
      local ra = cabs(rr, ri)
      if ra > rmax or ra ~= ra then rmax = ra end
      local xa = cabs(xr, xi)
      if xa > xmax or xa ~= xa then xmax = xa end
    end
    return rmax, xmax
  end
  -- accurate: Dot2 sobre as partes (Re = br - Σ(ar xr) + Σ(ai xi); Im = bi - Σ(ai xr) - Σ(ar xi)).
  function K.residual(x, accurate)
    local rmax = 0
    for i = 1, n do
      local rr, ri
      if accurate then
        local rowr, rowi, xc, m = {}, {}, {}, 0
        for p = ptr[i], ptr[i + 1] - 1 do m = m + 1 end
        local k = 0
        for p = ptr[i], ptr[i + 1] - 1 do
          k = k + 1
          local j = idx[p]
          rowr[k], rowr[m + k] = val[p], -vi[p]
          rowi[k], rowi[m + k] = vi[p], val[p]
          xc[k], xc[m + k] = x.r[j], x.i[j]
        end
        rr = residual_dot2(rowr, xc, br[i], 2 * m)
        ri = residual_dot2(rowi, xc, bi[i], 2 * m)
      else
        local sr, si = 0.0, 0.0
        for p = ptr[i], ptr[i + 1] - 1 do
          local j = idx[p]
          local ar, ai, xr, xi = val[p], vi[p], x.r[j], x.i[j]
          sr = sr + (ar * xr - ai * xi)
          si = si + (ar * xi + ai * xr)
        end
        rr, ri = br[i] - sr, bi[i] - si
      end
      local r = cabs(rr, ri)
      if r > rmax or r ~= r then rmax = r end
    end
    return rmax
  end
  local bnorm = 0
  for i = 1, n do local v = cabs(br[i], bi[i]); if v > bnorm then bnorm = v end end
  K.bnorm = bnorm
  return K
end

local ITERATIVE_ID = {Jacobi = "jacobi", ["Gauss-Seidel"] = "gauss-seidel", SOR = "sor", SSOR = "ssor"}

-- Jacobi, Gauss-Seidel, SOR e SSOR complexos com o mesmo controle dos reais (I.iterate):
-- reordenação de diagonal nula, divergência, estagnação, limite de tempo, chute inicial, omega.
-- opts: method (nome canônico), omega, tolerance, limit, mode, time_limit, x0 (vetor complexo).
function KI.solve(name, M, b, opts)
  local method = ITERATIVE_ID[name]
  local n = M.n
  local fixed, permutation = I.fix_diagonal(M)
  if not fixed then return {code = "singular", message = permutation} end
  local out = {method = method}
  local br, bi = {}, {}
  for i = 1, n do
    local z = permutation and b[permutation[i]] or b[i]
    br[i], bi[i] = z.real, z.imaginary
  end
  if permutation then out.permuted = true end
  M = fixed
  local dr, di, anorm, dominant = KI.analyze_csr(M)
  out.dominant = dominant
  for i = 1, n do
    if cabs(dr[i], di[i]) <= 10 * EPS * anorm then
      out.code, out.message = "zerodiag", "Diagonal nula ou numericamente insignificante"
      return out
    end
  end
  -- omega automático: matriz real -> mesmo estimador do caso real (Lanczos); hermitiana -> Lanczos
  -- complexo + Young; demais complexas -> 1 (Young supõe autovalores reais de B; ali o omega de Young
  -- pode ser pior que o Gauss-Seidel). Um omega informado pelo usuário é sempre respeitado.
  local w = 1.0
  if method ~= "gauss-seidel" then
    if opts.omega == "auto" or opts.omega == nil then
      if is_real(M) then
        out.rho_jacobi = I.estimate_rho_jacobi(M, dr, 40)
        if method ~= "jacobi" then w = I.optimal_omega(out.rho_jacobi) end
      elseif is_hermitian(M) then
        out.rho_jacobi = estimate_rho_hermitian(M, dr, 40)
        if method ~= "jacobi" then w = I.optimal_omega(out.rho_jacobi) end
      end
    else
      w = opts.omega
    end
  end
  if not (w > 0 and w < 2) then
    out.code, out.message = "badomega", "omega deve estar em (0,2)"
    return out
  end
  out.omega = w
  local K = kernel(M, dr, di, br, bi, anorm)
  local x, xn = {r = {}, i = {}}, {r = {}, i = {}}
  for i = 1, n do
    local z = opts.x0 and opts.x0[i]
    x.r[i], x.i[i] = z and z.real or 0.0, z and z.imaginary or 0.0
    xn.r[i], xn.i[i] = 0.0, 0.0
  end
  local final = I.iterate(K, x, xn, w, {method = method, tolerance = opts.tolerance, limit = opts.limit,
    mode = opts.mode, time_limit = opts.time_limit}, out)
  if final then
    out.x = {}
    for i = 1, n do out.x[i] = {real = final.r[i], imaginary = final.i[i]} end
  end
  return out
end

return KI
