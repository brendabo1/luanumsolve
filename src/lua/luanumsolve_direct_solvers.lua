-- luanumsolve_direct_solvers.lua: métodos diretos reais para A x = b (Gauss e LU).
-- Parte do pacote luanumsolve. Não depende do TeX: pode ser testado com `texlua`.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Decisões de projeto:
--  * Um único núcleo `eliminate` (pivotamento parcial, matriz = tabela de linhas,
--    troca de linhas por ponteiro, multiplicador nulo pula o laço interno).
--  * Equilíbrio por potências de 2 (linhas e colunas): exato, sem erro de arredondamento.
--    A_e = Dr^-1 * A * Dc^-1.
--  * Limiar de singularidade relativo à escala da coluna (não absoluto).
--  * LU: estimativa de rcond (Hager/Higham, norma 1), fator de crescimento,
--    refinamento iterativo com resíduo Dot2 (precisão ~dupla), acionado conforme rcond.
--  * Gauss = lu_factor + lu_solve por coluna (mesmo diagnóstico); não guarda o fator.
--  * Retorno segue a convenção de luanumsolve_utils (code, message, x, indicadores).
--  * Espelho complexo: luanumsolve_complex_systems repete estas operações na mesma ordem, e com
--    Im = 0 dá o mesmo resultado bit a bit (propriedades CT-19, CT-19c e CT-19e em
--    tests/unit/test_properties.lua). Mudou aqui, mude lá.
--  * Classificação pelo posto e determinante exato: luanumsolve_rank (M.classify).

local C = require("luanumsolve_utils")
local R = require("luanumsolve_rank")
local M = {}

local abs, max, floor, huge, log = math.abs, math.max, math.floor, math.huge, math.log
local EPS, finite = C.EPS, C.finite

M.EPS = EPS
-- Faixa cinzenta entre "ok" e "illcond": kappa*u estimado >= 0,01. O estimador de Hager/Higham
-- pode subestimar kappa por ~10x, entao esse limiar cobre kappa*u >= 0,1 (criterio C-DIAG).
-- O codigo continua "ok" (a solucao e a do sistema armazenado); so se emite o aviso.
local U = EPS / 2
local SENSITIVE = 100 * U
M.SENSITIVE = SENSITIVE

function M.sensitivity_warning(rcond)
  local pct = U / rcond * 100
  return string.format("sistema sensível (número de condição estimado %.1e): erros de arredondamento "
    .. "nos dados podem alterar a solução em %s%% ou mais", 1 / rcond, pct >= 1 and string.format("%.0f", pct)
    or string.format("%.1g", pct))
end

------------------------------------------------------------------ utilidades

local pow2_floor = C.pow2_floor

local function fail(code, message, extra)
  local r = {ok = false, code = code, message = message}
  if extra then for k, v in pairs(extra) do r[k] = v end end
  return r
end

local function check_matrix(A)
  if type(A) ~= "table" or #A < 1 then return nil, "dimension", "matriz vazia" end
  local n = #A
  for i = 1, n do
    local row = A[i]
    if type(row) ~= "table" or #row ~= n then
      return nil, "dimension", "matriz não quadrada"
    end
    for j = 1, n do
      if not finite(row[j]) then return nil, "nonfinite", "entrada inválida na matriz" end
    end
  end
  return n
end

local function check_vector(b, n)
  if type(b) ~= "table" or #b ~= n then return nil, "dimension", "dimensão incompatível do vetor" end
  for i = 1, n do
    if not finite(b[i]) then return nil, "nonfinite", "entrada inválida no vetor" end
  end
  return true
end

------------------------------------------------------------------ equilibrio

-- Devolve dr, dc (potencias de 2) ou nil, mensagem.
local function scaling(A, n, mode)
  local dr, dc = {}, {}
  for i = 1, n do dr[i], dc[i] = 1.0, 1.0 end
  if mode == "none" then return dr, dc end
  for i = 1, n do
    local row, m = A[i], 0
    for j = 1, n do local v = abs(row[j]); if v > m then m = v end end
    if m == 0 then return nil, "linha " .. i .. " nula" end
    dr[i] = pow2_floor(m)
  end
  if mode == "both" then
    local cm = {}
    for j = 1, n do cm[j] = 0 end
    for i = 1, n do
      local row, r = A[i], dr[i]
      for j = 1, n do
        local v = abs(row[j]) / r
        if v > cm[j] then cm[j] = v end
      end
    end
    for j = 1, n do
      if cm[j] == 0 then return nil, "coluna " .. j .. " nula" end
      dc[j] = pow2_floor(cm[j])
    end
  end
  return dr, dc
end

-- Copia escalada com `extra` colunas livres no fim; devolve S, amax, anorm1.
local function scaled_copy(A, n, dr, dc, extra)
  local S, amax = {}, 0
  local colsum = {}
  for j = 1, n do colsum[j] = 0 end
  for i = 1, n do
    local row, r, t = A[i], dr[i], {}
    for j = 1, n do
      local v = row[j] / r / dc[j]
      t[j] = v
      local a = abs(v)
      if a > amax then amax = a end
      colsum[j] = colsum[j] + a
    end
    for j = n + 1, n + extra do t[j] = 0.0 end
    S[i] = t
  end
  local anorm1 = 0
  for j = 1, n do if colsum[j] > anorm1 then anorm1 = colsum[j] end end
  return S, amax, anorm1
end

------------------------------------------------------------------ nucleo

-- Eliminacao com pivotamento parcial sobre S (n linhas, `width` colunas).
-- Guarda os multiplicadores abaixo da diagonal (L unitaria implicita).
-- Devolve perm, swaps  ou  nil, code, message.
local function eliminate(S, n, width)
  local cmax = {}
  for k = 1, n do
    local m = 0
    for i = 1, n do local v = abs(S[i][k]); if v > m then m = v end end
    cmax[k] = m
  end
  local perm = {}
  for i = 1, n do perm[i] = i end
  local swaps = 0
  for k = 1, n do
    local p, best = k, abs(S[k][k])
    for i = k + 1, n do
      local v = abs(S[i][k])
      if v > best then p, best = i, v end
    end
    if best ~= best or best == huge then
      return nil, "nonfinite", "overflow na eliminação (coluna " .. k .. ")"
    end
    if best <= n * EPS * cmax[k] then
      return nil, "singular", "pivô numericamente nulo na coluna " .. k
    end
    if p ~= k then
      S[k], S[p] = S[p], S[k]
      perm[k], perm[p] = perm[p], perm[k]
      swaps = swaps + 1
    end
    local prow = S[k]
    local pk = prow[k]
    for i = k + 1, n do
      local row = S[i]
      local m = row[k] / pk
      row[k] = m
      if m ~= 0 then
        for j = k + 1, width do row[j] = row[j] - m * prow[j] end
      end
    end
  end
  return perm, swaps
end

local function growth_of(S, n, amax)
  local g = 0
  for i = 1, n do
    local row = S[i]
    for j = i, n do local v = abs(row[j]); if v > g then g = v end end
  end
  return g / amax
end

------------------------------------------------------------------ Gauss

-- B: vetor (lista de numeros) ou lista de vetores (varios lados direitos).
-- Mesmo nucleo da LU (lu_factor + lu_solve por coluna; o fator e descartado no fim). Assim o
-- Gauss tem o mesmo diagnostico da LU: rcond, crescimento, refinamento Dot2 e aviso illcond.
-- opts: equilibrate, refine ("auto" | "on" | "off"), refine_below, refine_steps.
function M.gauss(A, B, opts)
  opts = opts or {}
  local n, code, msg = check_matrix(A)
  if not n then return fail(code, msg) end
  local multi = type(B) == "table" and type(B[1]) == "table"
  local cols = multi and B or {B}
  for c = 1, #cols do
    local ok, ecode, emsg = check_vector(cols[c], n)
    if not ok then return fail(ecode, emsg) end
  end
  local F, failure = M.lu_factor(A, opts)
  if not F then return failure end
  local sols, out = {}, nil
  for c = 1, #cols do
    local s = M.lu_solve(F, cols[c], opts)
    if not s.x then return s end
    sols[c] = s.x
    if not out or (s.refine_steps or 0) > (out.refine_steps or 0) then out = s end
  end
  out.x, out.solutions = sols[1], sols
  return out
end

------------------------------------------------------------------ LU

-- Resolve no espaco escalado (A_e y = rhs), rhs na ordem original.
-- Cholesky no espaço escalado: L y = rhs, L^T x = y (L triangular inferior).
local function cholesky_solve(F, rhs)
  local L, n = F.L, F.n
  local y = {}
  for i = 1, n do
    local row, s = L[i], rhs[i]
    for k = 1, i - 1 do s = s - row[k] * y[k] end
    y[i] = s / row[i]
  end
  for i = n, 1, -1 do
    local s = y[i]
    for k = i + 1, n do s = s - L[k][i] * y[k] end
    y[i] = s / L[i][i]
  end
  return y
end

local function solve_scaled(F, rhs)
  if F.kind == "cholesky" then return cholesky_solve(F, rhs) end
  local S, perm, n = F.lu, F.perm, F.n
  local y = {}
  for i = 1, n do
    local row, s = S[i], rhs[perm[i]]
    for j = 1, i - 1 do s = s - row[j] * y[j] end
    y[i] = s
  end
  for i = n, 1, -1 do
    local row, s = S[i], y[i]
    for j = i + 1, n do s = s - row[j] * y[j] end
    y[i] = s / row[i]
  end
  return y
end

-- Resolve A_e^T x = rhs. Como P A_e = L U:  U^T L^T (P x) = rhs.
local function solve_scaled_t(F, rhs)
  if F.kind == "cholesky" then return cholesky_solve(F, rhs) end -- A_e simétrica
  local S, perm, n = F.lu, F.perm, F.n
  local w = {}
  for i = 1, n do                       -- U^T w1 = rhs (U^T e inferior)
    local s = rhs[i]
    for j = 1, i - 1 do s = s - S[j][i] * w[j] end
    w[i] = s / S[i][i]
  end
  for i = n, 1, -1 do                   -- L^T w2 = w1 (diagonal unitaria)
    local s = w[i]
    for j = i + 1, n do s = s - S[j][i] * w[j] end
    w[i] = s
  end
  local x = {}
  for i = 1, n do x[perm[i]] = w[i] end
  return x
end

-- Estimador de ||A_e^-1||_1 (Hager 1984 + teste alternado de Higham 1988).
local function inv_norm1(F)
  local n = F.n
  if n == 1 then
    if F.kind == "cholesky" then return 1 / (F.L[1][1] * F.L[1][1]) end
    return 1 / abs(F.lu[1][1])
  end
  local x = {}
  for i = 1, n do x[i] = 1 / n end
  local est, jlast = 0, 0
  for iter = 1, 5 do
    local y = solve_scaled(F, x)
    local g = 0
    for i = 1, n do g = g + abs(y[i]) end
    if iter > 1 and g <= est then break end
    est = g
    local xi = {}
    for i = 1, n do xi[i] = y[i] >= 0 and 1.0 or -1.0 end
    local z = solve_scaled_t(F, xi)
    local j, zmax, zx = 1, -1, 0
    for i = 1, n do
      local a = abs(z[i])
      if a > zmax then j, zmax = i, a end
      zx = zx + z[i] * x[i]
    end
    if zmax <= zx or (iter > 1 and j == jlast) then break end
    for i = 1, n do x[i] = 0.0 end
    x[j], jlast = 1.0, j
  end
  local alt, sign = {}, 1.0
  for i = 1, n do
    alt[i] = sign * (1 + (i - 1) / (n - 1))
    sign = -sign
  end
  local y, s = solve_scaled(F, alt), 0
  for i = 1, n do s = s + abs(y[i]) end
  return max(est, 2 * s / (3 * n))
end

function M.lu_factor(A, opts)
  opts = opts or {}
  local n, code, msg = check_matrix(A)
  if not n then return nil, fail(code, msg) end
  local dr, dc = scaling(A, n, opts.equilibrate or "both")
  if not dr then return nil, fail("singular", dc) end
  local S, amax, anorm1 = scaled_copy(A, n, dr, dc, 0)
  local perm, swaps, emsg = eliminate(S, n, n)
  if not perm then return nil, fail(swaps, emsg) end
  local F = {n = n, lu = S, perm = perm, swaps = swaps, dr = dr, dc = dc,
    A = A, growth = growth_of(S, n, amax), anorm1 = anorm1}
  if opts.rcond ~= false then
    local inv = inv_norm1(F)
    F.rcond = finite(inv) and inv > 0 and 1 / (anorm1 * inv) or 0
  end
  return F
end

------------------------------------------------------------------ Cholesky

-- A = L L^T para A simétrica definida positiva. Equilíbrio simétrico A_e = D^-1 A D^-1, com d_i potência
-- de 2 perto de sqrt(a_ii), que preserva a simetria. O fator é compatível com M.lu_solve (rcond,
-- refinamento, illcond e aviso). As operações espelham K.cholesky_factor (luanumsolve_complex_systems):
-- com partes imaginárias nulas, os dois dão o mesmo resultado bit a bit.
-- Matriz não simétrica ou não definida positiva: nil, out com code = "notspd".
function M.cholesky_factor(A, opts)
  opts = opts or {}
  local n, code, msg = check_matrix(A)
  if not n then return nil, fail(code, msg) end
  for i = 1, n do
    for j = i + 1, n do
      if abs(A[i][j] - A[j][i]) > 1e-14 * max(abs(A[i][j]), abs(A[j][i])) then
        return nil, fail("notspd", "a matriz não é simétrica (hermitiana): Cholesky exige A = A^H; use LU")
      end
    end
  end
  local d = {}
  for i = 1, n do
    if not (A[i][i] > 0) then
      return nil, fail("notspd", "elemento diagonal não positivo na linha " .. i
        .. ": a matriz não é definida positiva; use LU")
    end
    d[i] = (opts.equilibrate == "none") and 1.0 or pow2_floor(math.sqrt(A[i][i]))
  end
  local E, colsum = {}, {}
  for j = 1, n do colsum[j] = 0 end
  for i = 1, n do
    local row, t = A[i], {}
    for j = 1, n do
      local v = row[j] / d[i] / d[j]
      t[j] = v
      colsum[j] = colsum[j] + abs(v)
    end
    E[i] = t
  end
  local anorm1 = 0
  for j = 1, n do if colsum[j] > anorm1 then anorm1 = colsum[j] end end
  local L = {}
  for i = 1, n do L[i] = {} end
  for j = 1, n do
    local s, rj = E[j][j], L[j]
    for k = 1, j - 1 do s = s - rj[k] * rj[k] end
    if not (s > 0) or s ~= s then
      return nil, fail("notspd", "pivô não positivo na coluna " .. j .. ": a matriz não é definida positiva "
        .. "(pode ser indefinida ou singular); use LU")
    end
    local ljj = math.sqrt(s)
    rj[j] = ljj
    for i = j + 1, n do
      local ri, t = L[i], E[i][j]
      for k = 1, j - 1 do t = t - ri[k] * rj[k] end
      ri[j] = t / ljj
    end
  end
  local F = {kind = "cholesky", n = n, L = L, dr = d, dc = d, A = A, swaps = 0, anorm1 = anorm1}
  if opts.rcond ~= false then
    local inv = inv_norm1(F)
    F.rcond = finite(inv) and inv > 0 and 1 / (anorm1 * inv) or 0
  end
  return F
end

local residual_dot2 = C.residual_dot2
M.residual_dot2 = residual_dot2

local function refine(F, b, x, maxsteps)
  local n, A = F.n, F.A
  local steps, prev = 0, huge
  for s = 1, maxsteps do
    local re = {}
    for i = 1, n do re[i] = residual_dot2(A[i], x, b[i], n) / F.dr[i] end
    local d = solve_scaled(F, re)
    local xnew, dn, xn = {}, 0, 0
    for i = 1, n do
      local di = d[i] / F.dc[i]
      if not finite(di) then return x, steps end
      xnew[i] = x[i] + di
      dn, xn = max(dn, abs(di)), max(xn, abs(xnew[i]))
    end
    if dn > 0.5 * prev then break end -- nao contraiu: descarta a correcao
    x, steps, prev = xnew, s, dn
    if dn <= EPS * xn then break end
  end
  return x, steps
end

-- opts.refine: "auto" (rcond < refine_below), "on", "off".
function M.lu_solve(F, b, opts)
  opts = opts or {}
  local n = F.n
  local ok, code, msg = check_vector(b, n)
  if not ok then return fail(code, msg) end
  local rhs = {}
  for i = 1, n do rhs[i] = b[i] / F.dr[i] end
  local y = solve_scaled(F, rhs)
  local x = {}
  for i = 1, n do
    x[i] = y[i] / F.dc[i]
    if not finite(x[i]) then return fail("nonfinite", "overflow na substituição") end
  end
  local mode = opts.refine or "auto"
  local steps = 0
  if mode == "on" or (mode == "auto" and F.rcond and F.rcond < (opts.refine_below or 1e-3)) then
    x, steps = refine(F, b, x, opts.refine_steps or 3)
  end
  local status, message, warning = "ok", "Sucesso", nil
  if F.rcond and F.rcond < EPS then
    status, message = "illcond", "sistema muito mal condicionado: solução pode não ter dígitos corretos"
  elseif F.rcond and F.rcond < SENSITIVE then
    warning = M.sensitivity_warning(F.rcond)
  end
  local det, det_log10, det_sign = M.determinant(F)
  return {ok = status == "ok", code = status, message = message, x = x, n = n, warning = warning,
    swaps = F.swaps, growth = F.growth, rcond = F.rcond, refine_steps = steps,
    det = det, det_log10 = det_log10, det_sign = det_sign}
end

------------------------------------------------------------------ determinante, posto e inversa

-- Produto com expoente separado (m * 2^e), para não estourar nem zerar no meio do caminho.
local BIG = 2.0 ^ 512
local function product_state() return {m = 1.0, e = 0} end
local function product_mul(P, v)
  local m = P.m * v
  if m ~= 0 and finite(m) then
    while abs(m) >= BIG do m, P.e = m / BIG, P.e + 512 end
    while abs(m) < 1 / BIG do m, P.e = m * BIG, P.e - 512 end
  end
  P.m = m
end
-- Devolve valor (ou nil se não cabe em double), log10|valor| e sinal.
local function product_value(P)
  local m, e = P.m, P.e
  if m == 0 then return 0.0, nil, 0 end
  if not finite(m) then return nil, nil, nil end
  local log10 = math.log(abs(m), 10) + e * math.log(2, 10)
  local v = m
  while e > 0 and finite(v) do local k = math.min(e, 512); v, e = v * 2.0 ^ k, e - k end
  while e < 0 and v ~= 0 do local k = math.min(-e, 512); v, e = v / 2.0 ^ k, e + k end
  local sign = m > 0 and 1 or -1
  if not finite(v) or v == 0 or abs(math.log(abs(v), 10) - log10) > 1e-6 then return nil, log10, sign end
  return v, log10, sign
end

-- det(A) a partir de um fator de M.lu_factor ou M.cholesky_factor. A matriz equilibrada é
-- A_e = D_r^-1 A D_c^-1, logo det(A) = det(A_e) * prod(d_r) * prod(d_c) (potências de 2: exato).
-- LU: det(A_e) = (-1)^trocas * prod(u_kk). Cholesky: det(A_e) = prod(l_kk)^2.
-- Devolve det (ou nil se fora da faixa do double), log10|det| e sinal.
function M.determinant(F)
  if F.det_cache then return F.det_cache[1], F.det_cache[2], F.det_cache[3] end
  local P = product_state()
  for k = 1, F.n do
    if F.kind == "cholesky" then local l = F.L[k][k]; product_mul(P, l); product_mul(P, l)
    else product_mul(P, F.lu[k][k]) end
    product_mul(P, F.dr[k]); product_mul(P, F.dc[k])
  end
  if (F.swaps or 0) % 2 == 1 then P.m = -P.m end
  local det, log10, sign = product_value(P)
  F.det_cache = {det, log10, sign}
  return det, log10, sign
end

-- Classificação pelo posto e determinante exato: luanumsolve_rank (expostos aqui como antes).
M.classify, M.classification_text = R.classify, R.classification_text

-- Inversa a partir de um fator (LU ou Cholesky): resolve A x = e_j para cada coluna, com o mesmo
-- refinamento e diagnóstico de M.lu_solve. Devolve {code, message, inverse (linhas), rcond,
-- refine_steps (máximo), warning, det...} ou a falha de uma coluna.
function M.inverse(F, opts)
  local n = F.n
  local inv, worst = {}, nil
  for i = 1, n do inv[i] = {} end
  for j = 1, n do
    local e = {}
    for i = 1, n do e[i] = i == j and 1.0 or 0.0 end
    local s = M.lu_solve(F, e, opts)
    if not s.x then return s end
    for i = 1, n do inv[i][j] = s.x[i] end
    if not worst or (s.refine_steps or 0) > (worst.refine_steps or 0) then worst = s end
  end
  worst.x, worst.inverse = nil, inv
  return worst
end

-- Varios lados direitos reutilizando a mesma fatoracao.
function M.lu_solve_many(F, list, opts)
  local out = {}
  for k, b in ipairs(list) do out[k] = M.lu_solve(F, b, opts) end
  return out
end

return M
