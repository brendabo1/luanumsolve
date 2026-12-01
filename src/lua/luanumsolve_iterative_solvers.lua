-- luanumsolve_iterative_solvers.lua: Jacobi, Gauss-Seidel, SOR e SSOR sobre matriz esparsa (CSR).
-- Parte do pacote luanumsolve. Não depende do TeX.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Formulação em forma de resíduo:   r_i = b_i - sum_j a_ij x_j ;  x_i <- x_i + w r_i / a_ii
--  * Jacobi: a varredura lê só o vetor antigo, logo r é EXATAMENTE o resíduo do iterado
--    antigo: o critério de parada custa zero matvec extra.
--  * Gauss-Seidel/SOR: atualização in loco; o resíduo "de varredura" serve de candidato e a
--    convergência só é declarada após um resíduo verdadeiro (1 matvec), com recuo após falha.
--  * Critério: erro retroativo normwise  ||r|| / (||A|| ||x|| + ||b||)  (ou resíduo absoluto).
--  * Detecção de divergência e de estagnação no limite de precisão; estimativa do raio
--    espectral pela razão do histórico do resíduo.
--  * Diagonal nula/insignificante: permutação de linhas por emparelhamento (transversal máximo).
--  * Retorno segue a convenção de luanumsolve_utils.

local C = require("luanumsolve_utils")
local I = {}

local EPS, huge, abs, max, exp, log, sqrt = C.EPS, math.huge, math.abs, math.max, math.exp, math.log, math.sqrt
local finite = C.finite

------------------------------------------------------------------ CSR

function I.csr_from_dense(A)
  local n = #A
  local ptr, idx, val, nnz = {1}, {}, {}, 0
  for i = 1, n do
    local row = A[i]
    for j = 1, n do
      local v = row[j]
      if v ~= 0 then nnz = nnz + 1; idx[nnz], val[nnz] = j, v + 0.0 end
    end
    ptr[i + 1] = nnz + 1
  end
  return {n = n, ptr = ptr, idx = idx, val = val, nnz = nnz}
end

-- Triplas (rows[k], cols[k], vals[k]); detecta coordenadas duplicadas.
function I.csr_from_triples(rows, cols, vals, n)
  local m = #rows
  local count = {}
  for i = 1, n + 1 do count[i] = 0 end
  for k = 1, m do count[rows[k] + 1] = count[rows[k] + 1] + 1 end
  local ptr = {1}
  for i = 1, n do ptr[i + 1] = ptr[i] + count[i + 1] end
  local fill, idx, val = {}, {}, {}
  for i = 1, n do fill[i] = ptr[i] end
  for k = 1, m do
    local r = rows[k]
    local p = fill[r]
    idx[p], val[p] = cols[k], vals[k]
    fill[r] = p + 1
  end
  for i = 1, n do
    local a, z = ptr[i], ptr[i + 1] - 1
    for p = a + 1, z do                       -- insercao (linhas esparsas sao curtas)
      local kj, kv, q = idx[p], val[p], p - 1
      while q >= a and idx[q] > kj do idx[q + 1], val[q + 1] = idx[q], val[q]; q = q - 1 end
      idx[q + 1], val[q + 1] = kj, kv
    end
    for p = a + 1, z do
      if idx[p] == idx[p - 1] then return nil, "Coordenada esparsa duplicada" end
    end
  end
  return {n = n, ptr = ptr, idx = idx, val = val, nnz = m}
end

function I.csr_to_dense(csr)
  local n, A = csr.n, {}
  for i = 1, n do
    local row = {}
    for j = 1, n do row[j] = 0.0 end
    for p = csr.ptr[i], csr.ptr[i + 1] - 1 do row[csr.idx[p]] = csr.val[p] end
    A[i] = row
  end
  return A
end

-- Propriedades baratas: diagonal, ||A||_inf, dominancia estrita por linhas.
function I.analyze(csr)
  local n, ptr, idx, val = csr.n, csr.ptr, csr.idx, csr.val
  local diag, anorm, dominant = {}, 0, true
  for i = 1, n do
    local d, off = 0.0, 0.0
    for p = ptr[i], ptr[i + 1] - 1 do
      local v = abs(val[p])
      if idx[p] == i then d = val[p] else off = off + v end
    end
    diag[i] = d
    if abs(d) <= off then dominant = false end
    anorm = max(anorm, abs(d) + off)
  end
  return {diag = diag, anorm = anorm, dominant = dominant}
end

------------------------------------------------------------------ diagonal nula

-- |a + bi| sem overflow (C.cabs); exato (= |a|) quando b = 0.
local cabs = C.cabs
I.cabs = cabs

-- Entradas elegiveis para a diagonal: nao nulas e nao despreziveis frente ao maximo da linha.
-- Devolve csr permutado (linhas reordenadas) e a permutacao, ou nil e mensagem.
-- Aceita CSR complexo: o campo opcional `vi` guarda as partes imaginarias (val = partes reais).
function I.fix_diagonal(csr)
  local n, ptr, idx, val, vi = csr.n, csr.ptr, csr.idx, csr.val, csr.vi
  local function mag(p) return vi and cabs(val[p], vi[p]) or abs(val[p]) end
  local rowmax = {}
  for i = 1, n do
    local m = 0
    for p = ptr[i], ptr[i + 1] - 1 do m = max(m, mag(p)) end
    rowmax[i] = m
  end
  local function eligible(i, p) return mag(p) > 1e-14 * rowmax[i] and (val[p] ~= 0 or (vi and vi[p] ~= 0)) end
  local bad = false
  for i = 1, n do
    local ok = false
    for p = ptr[i], ptr[i + 1] - 1 do
      if idx[p] == i and eligible(i, p) then ok = true; break end
    end
    if not ok then bad = true; break end
  end
  if not bad then return csr, nil end
  -- candidatos por coluna, ordenados por modulo decrescente
  local cand = {}
  for j = 1, n do cand[j] = {} end
  for i = 1, n do
    for p = ptr[i], ptr[i + 1] - 1 do
      if eligible(i, p) then local t = cand[idx[p]]; t[#t + 1] = {row = i, mag = mag(p) / rowmax[i]} end
    end
  end
  for j = 1, n do table.sort(cand[j], function(u, v) return u.mag > v.mag end) end
  local colrow, rowcol = {}, {}
  for j = 1, n do                              -- guloso: preserva a diagonal quando serve
    for _, c in ipairs(cand[j]) do
      if c.row == j then colrow[j], rowcol[j] = j, j; break end
    end
  end
  local function augment(j, seen)
    for _, c in ipairs(cand[j]) do
      local r = c.row
      if not seen[r] then
        seen[r] = true
        if rowcol[r] == nil or augment(rowcol[r], seen) then
          colrow[j], rowcol[r] = r, j
          return true
        end
      end
    end
    return false
  end
  for j = 1, n do
    if colrow[j] == nil and not augment(j, {}) then
      return nil, "Sistema estruturalmente singular: coluna " .. j .. " sem elemento utilizável para a diagonal"
    end
  end
  local nptr, nidx, nval, nvi, q = {1}, {}, {}, vi and {} or nil, 0
  for j = 1, n do
    local r = colrow[j]
    for p = ptr[r], ptr[r + 1] - 1 do
      q = q + 1; nidx[q], nval[q] = idx[p], val[p]
      if vi then nvi[q] = vi[p] end
    end
    nptr[j + 1] = q + 1
  end
  return {n = n, ptr = nptr, idx = nidx, val = nval, vi = nvi, nnz = csr.nnz}, colrow
end

------------------------------------------------------------------ nucleos de varredura

local function jacobi_sweep(csr, diag, b, x, xn, w)
  local ptr, idx, val = csr.ptr, csr.idx, csr.val
  local rmax, xmax = 0, 0
  for i = 1, csr.n do
    local s = 0.0
    for p = ptr[i], ptr[i + 1] - 1 do s = s + val[p] * x[idx[p]] end
    local r = b[i] - s
    local xi = x[i]
    xn[i] = xi + w * r / diag[i]
    if r < 0 then r = -r end
    if r > rmax or r ~= r then rmax = r end
    if xi < 0 then xi = -xi end
    if xi > xmax or xi ~= xi then xmax = xi end
  end
  return rmax, xmax
end

local function gs_sweep(csr, diag, b, x, first, last, step, w)
  local ptr, idx, val = csr.ptr, csr.idx, csr.val
  local rmax, xmax = 0, 0
  for i = first, last, step do
    local s = 0.0
    for p = ptr[i], ptr[i + 1] - 1 do s = s + val[p] * x[idx[p]] end
    local r = b[i] - s
    local xi = x[i] + w * r / diag[i]
    x[i] = xi
    if r < 0 then r = -r end
    if r > rmax or r ~= r then rmax = r end
    if xi < 0 then xi = -xi end
    if xi > xmax or xi ~= xi then xmax = xi end
  end
  return rmax, xmax
end

local function residual_inf(csr, b, x, accurate)
  local ptr, idx, val = csr.ptr, csr.idx, csr.val
  local rmax = 0
  for i = 1, csr.n do
    local r
    if accurate then
      local s, c = b[i], 0.0                   -- Dot2: TwoSum + TwoProduct de Dekker
      for p = ptr[i], ptr[i + 1] - 1 do
        local a, v = val[p], x[idx[p]]
        local pr = a * v
        local t = 134217729.0 * a; local ah = t - (t - a); local al = a - ah
        t = 134217729.0 * v;       local vh = t - (t - v); local vl = v - vh
        local e = al * vl - (((pr - ah * vh) - al * vh) - ah * vl)
        local np = -pr
        local ns = s + np
        local z = ns - s
        c = c + (((s - (ns - z)) + (np - z)) - e)
        s = ns
      end
      r = s + c
    else
      local s = 0.0
      for p = ptr[i], ptr[i + 1] - 1 do s = s + val[p] * x[idx[p]] end
      r = b[i] - s
    end
    if r < 0 then r = -r end
    if r > rmax or r ~= r then rmax = r end
  end
  return rmax
end
I.residual_inf = residual_inf

local function norm_inf(x, n)
  local m = 0
  for i = 1, n do
    local v = x[i]; if v < 0 then v = -v end
    if v > m or v ~= v then m = v end
  end
  return m
end

------------------------------------------------------------------ raio espectral de Jacobi / omega otimo

-- Raio espectral de B = D^-1 (L+U) por Lanczos no produto interno <u,v>_D = sum |d_i| u_i v_i,
-- no qual B e autoadjunto quando A e simetrica. Os valores de Ritz extremos (da tridiagonal T)
-- aproximam lambda_min e lambda_max com poucas iteracoes; rho = max(|lmin|, |lmax|).
-- Heuristica para A nao simetrica (nao ha garantia).
local function tridiag_extreme(alpha, beta, m, largest)
  local function count_less(x)                 -- sequencia de Sturm
    local c, q = 0, alpha[1] - x
    if q < 0 then c = c + 1 end
    for i = 2, m do
      if q == 0 then q = 1e-300 end
      q = alpha[i] - x - beta[i - 1] * beta[i - 1] / q
      if q < 0 then c = c + 1 end
    end
    return c
  end
  local lo, hi = huge, -huge
  for i = 1, m do
    local r = (i > 1 and abs(beta[i - 1]) or 0) + (i < m and abs(beta[i]) or 0)
    lo, hi = math.min(lo, alpha[i] - r), math.max(hi, alpha[i] + r)
  end
  local want = largest and m or 1              -- k-esimo autovalor: count_less(x) >= k
  for _ = 1, 100 do
    local mid = (lo + hi) / 2
    if count_less(mid) >= want then hi = mid else lo = mid end
    if hi - lo <= 1e-15 * max(1, abs(lo), abs(hi)) then break end
  end
  return (lo + hi) / 2
end

I.tridiag_extreme = tridiag_extreme

function I.estimate_rho_jacobi(csr, diag, steps)
  local n, ptr, idx, val = csr.n, csr.ptr, csr.idx, csr.val
  steps = math.min(steps or 40, n)
  local wt = {}
  for i = 1, n do wt[i] = abs(diag[i]) end
  local function dot(u, v)
    local s = 0.0
    for i = 1, n do s = s + wt[i] * u[i] * v[i] end
    return s
  end
  local function applyB(v, out)
    for i = 1, n do
      local s = 0.0
      for p = ptr[i], ptr[i + 1] - 1 do
        local j = idx[p]
        if j ~= i then s = s - val[p] * v[j] end
      end
      out[i] = s / diag[i]
    end
  end
  local v, prev, w = {}, {}, {}
  for i = 1, n do v[i] = 1 + 0.5 * math.sin(i * 1.7); prev[i] = 0.0 end
  local nrm = sqrt(dot(v, v))
  for i = 1, n do v[i] = v[i] / nrm end
  local alpha, beta, m, b_prev = {}, {}, 0, 0.0
  for j = 1, steps do
    applyB(v, w)
    local a = dot(w, v)
    if not finite(a) then return 0 end
    alpha[j], m = a, j
    for i = 1, n do w[i] = w[i] - a * v[i] - b_prev * prev[i] end
    local bj = sqrt(dot(w, w))
    if j == steps or bj < 1e-12 then break end
    beta[j], b_prev = bj, bj
    for i = 1, n do prev[i] = v[i]; v[i] = w[i] / bj end
  end
  if m == 0 then return 0 end
  local lmax = tridiag_extreme(alpha, beta, m, true)
  local lmin = tridiag_extreme(alpha, beta, m, false)
  return max(abs(lmax), abs(lmin))
end

function I.optimal_omega(rho)
  if not (rho > 0 and rho < 1) then return 1.0 end
  return math.min(1.99, 2 / (1 + sqrt(1 - rho * rho)))
end

------------------------------------------------------------------ solucionador

local W = 20 -- janela (iterações) da estimativa da taxa de convergência

-- Controle do laço, comum aos casos real e complexo (luanumsolve_complex_systems usa o mesmo):
-- critério de parada, confirmação pelo resíduo verdadeiro, divergência, estagnação, limite de
-- tempo e projeção no limite de iterações. A aritmética fica no "núcleo" K:
--   K.jacobi(x, xn, w)              -> rproxy, ||x||   (escreve xn a partir de x; x não muda)
--   K.gs(x, first, last, step, w)   -> rproxy, ||x||   (atualiza x in loco)
--   K.residual(x, accurate)         -> ||b - A x||_inf (accurate: produto escalar compensado)
--   K.norm(x)                       -> ||x||_inf
--   K.n, K.anorm, K.bnorm
-- x e xn são opacos para o controle (vetor real, ou par de vetores no caso complexo).

-- Uma iteração. Devolve o resíduo de varredura, ||x|| e, se a convergência já foi confirmada,
-- o número de iterações a registrar.
--  * Jacobi: a varredura lê só o vetor antigo; rproxy é o resíduo EXATO do iterado antigo.
--  * GS/SOR/SSOR: rproxy é só candidato; confirma com o resíduo verdadeiro (1 matvec) e, se falhar,
--    espera 3 iterações antes de tentar de novo.
local function sweep(S, k)
  local K, w = S.K, S.w
  local rproxy, xnorm
  if S.method == "jacobi" then
    rproxy, xnorm = K.jacobi(S.x, S.xn, w)
    if rproxy == rproxy and rproxy < huge and S.crit(rproxy, xnorm) <= S.tol then return rproxy, xnorm, k - 1 end
    S.x, S.xn = S.xn, S.x
    return rproxy, xnorm
  end
  rproxy, xnorm = K.gs(S.x, 1, K.n, 1, w)
  if S.method == "ssor" then rproxy, xnorm = K.gs(S.x, K.n, 1, -1, w) end
  if rproxy == rproxy and rproxy < huge and S.cooldown == 0 and S.crit(rproxy, xnorm) <= S.tol then
    if S.crit(K.residual(S.x, false), K.norm(S.x)) <= S.tol then return rproxy, xnorm, k end
    S.cooldown = 3
  elseif S.cooldown > 0 then
    S.cooldown = S.cooldown - 1
  end
  return rproxy, xnorm
end

-- Divergência, estagnação e tempo. Devolve código e mensagem para parar, ou nada para continuar.
local function stop_reason(S, k, rproxy, xnorm, out)
  if rproxy ~= rproxy or rproxy == huge or xnorm == huge or xnorm ~= xnorm then
    return "diverged", "Divergência: overflow durante a iteração"
  end
  local rh = S.history
  rh[k], S.rlast = rproxy, rproxy
  if rh[1] > 0 and rproxy > 1e12 * rh[1] then return "diverged", "Divergência: resíduo cresceu mais de 10^12 vezes" end
  if k > 3 * W and rh[k - W] > 0 and rproxy > 0 then
    local rho = (rproxy / rh[k - W]) ^ (1 / W)
    out.rho = rho
    S.bad = (rho >= 1 - 1e-9) and S.bad + 1 or 0
    if S.bad >= W then          -- taxa >= 1 de forma persistente (evita falso alarme em transientes)
      if S.crit(rproxy, xnorm) < 1e3 * EPS then
        return "stagnated", "Estagnou no limite de precisão numérica (tolerância inatingível)"
      end
      return "diverged", "Sem convergência: taxa estimada >= 1 (provável divergência)"
    end
  end
  if S.time_limit and S.time_limit > 0 and k % 8 == 0 and os.clock() - S.started > S.time_limit then
    return "timeout", "Tempo limite excedido"
  end
end

-- Mensagem do limite de iterações, com a projeção de quantas faltariam pela taxa observada.
local function limit_message(S, out)
  local message = "Não convergiu dentro do limite de iterações"
  if out.rho and out.rho < 1 and out.rho > 0 and S.rlast > 0 then
    local target = S.tol * (S.K.anorm * S.K.norm(S.x) + S.K.bnorm)
    if finite(target) and target > 0 and S.rlast > target then
      message = message .. string.format(" (projeção: ~%d iterações adicionais)",
        math.ceil(log(target / S.rlast) / log(out.rho)))
    end
  end
  return message
end

-- Laço iterativo genérico. x, xn: estado inicial (x = chute inicial). w: omega já validado.
-- opts: method, tolerance, limit, mode, time_limit. Preenche `out` (code, message, converged,
-- iterations, rho, residual, tolerance_clamped) e devolve o iterado final (ou nil se divergiu).
function I.iterate(K, x, xn, w, opts, out)
  local tol = opts.tolerance
  if tol < 4 * EPS then tol = 4 * EPS; out.tolerance_clamped = true end
  local anorm, bnorm = K.anorm, K.bnorm
  local function crit(r, xnorm)
    if opts.mode == "absolute" then return r end
    return C.backward_error(anorm, xnorm, bnorm, r) or huge
  end
  local S = {K = K, w = w, method = opts.method, tol = tol, crit = crit, x = x, xn = xn, history = {},
    rlast = huge, cooldown = 0, bad = 0, time_limit = opts.time_limit, started = os.clock()}
  local k, code, message, converged = 0, nil, nil, false
  while k < opts.limit do
    k = k + 1
    local rproxy, xnorm, done = sweep(S, k)
    if done then
      converged, code, message, out.iterations = true, "ok", "Convergência atingida", done
      break
    end
    code, message = stop_reason(S, k, rproxy, xnorm, out)
    if code then out.iterations = k; break end
  end
  if not code then
    code, message, out.iterations = "limit", limit_message(S, out), k
  end
  out.converged, out.code, out.message = converged, code, message
  if code == "diverged" then return nil end
  out.residual = K.residual(S.x, true)
  if code == "limit" and crit(out.residual, K.norm(S.x)) <= tol then
    -- o último iterado (não verificado no laço) já satisfaz o critério
    out.converged, out.code, out.message = true, "ok", "Convergência atingida"
  end
  return S.x
end

-- Gauss-Seidel usa sempre 1; "auto" estima rho de Jacobi por Lanczos e usa o omega ótimo de Young.
local function choose_omega(csr, diag, opts, out)
  local method = opts.method
  if method ~= "jacobi" and method ~= "sor" and method ~= "ssor" then return 1.0 end
  if opts.omega == "auto" then
    local rho_j = I.estimate_rho_jacobi(csr, diag, 40)
    out.rho_jacobi = rho_j
    return method == "jacobi" and 1.0 or I.optimal_omega(rho_j)
  end
  return opts.omega or 1.0
end
I.choose_omega = choose_omega

-- opts: method = "jacobi" | "gauss-seidel" | "sor" | "ssor"
--       omega (número ou "auto"), tolerance, limit, mode ("relative"|"absolute"),
--       x0 (vetor), time_limit (s, 0 = sem limite)
-- Retorno (convenção de luanumsolve_utils): code, message, x (exceto se divergiu), converged,
-- iterations, residual (Dot2), omega, rho, rho_jacobi, dominant, tolerance_clamped.
function I.solve(csr, b, opts)
  local n = csr.n
  local info = I.analyze(csr)
  local diag, anorm = info.diag, info.anorm
  local out = {dominant = info.dominant, method = opts.method}
  for i = 1, n do
    if abs(diag[i]) <= 10 * EPS * anorm then
      out.code, out.message = "zerodiag", "Diagonal nula ou numericamente insignificante"
      return out
    end
  end
  local w = choose_omega(csr, diag, opts, out)
  if not (w > 0 and w < 2) then
    out.code, out.message = "badomega", "omega deve estar em (0,2)"
    return out
  end
  out.omega = w
  local K = {n = n, anorm = anorm, bnorm = norm_inf(b, n),
    jacobi = function(x, xn, ww) return jacobi_sweep(csr, diag, b, x, xn, ww) end,
    gs = function(x, first, last, step, ww) return gs_sweep(csr, diag, b, x, first, last, step, ww) end,
    residual = function(x, accurate) return residual_inf(csr, b, x, accurate) end,
    norm = function(x) return norm_inf(x, n) end}
  local x, xn = {}, {}
  for i = 1, n do x[i] = opts.x0 and opts.x0[i] or 0.0; xn[i] = 0.0 end
  out.x = I.iterate(K, x, xn, w, opts, out)
  out.anorm, out.bnorm = anorm, K.bnorm
  return out
end

return I
