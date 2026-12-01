-- luanumsolve_complex_systems.lua: sistemas lineares complexos (Gauss, LU, Cholesky, determinante,
-- inversa) e a interface que também despacha os iterativos.
-- Parte do pacote luanumsolve. Não depende do TeX: recebe a matriz já lida (tabelas de complexos).
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Cholesky (A = L L^H, A hermitiana definida positiva; com Im = 0, simétrica definida positiva real)
-- usa o mesmo diagnóstico da LU, com equilíbrio simétrico D^-1 A D^-1 (potências de 2). Matriz que
-- não é hermitiana ou não é definida positiva dá o código `notspd`. Também atende o método
-- "cholesky" dos sistemas reais (a ponte passa a matriz com partes imaginárias nulas).
--
-- Gauss e LU complexos têm o mesmo diagnóstico dos reais (luanumsolve_direct_solvers), no
-- estilo da rotina zgesvx do LAPACK:
--  * equilíbrio por potências de 2 (linhas e colunas), medido por |z| — exato;
--  * eliminação com pivotamento parcial e o mesmo limiar de pivô nulo (n·eps·máximo da coluna);
--  * rcond por Hager/Higham na versão complexa (sinal z/|z| e solução com A^H);
--  * fator de crescimento, `illcond` e aviso de sensibilidade com os limiares do caso real;
--  * refinamento iterativo com resíduo compensado (Dot2) sobre as partes real e imaginária.
-- Internamente as partes real e imaginária ficam em matrizes separadas (sem criar uma tabela por
-- operação). As contas são escritas de modo que, se todas as partes imaginárias forem zero, cada
-- operação coincide com a do caso real: um sistema real resolvido por aqui dá o mesmo resultado,
-- bit a bit, que o caminho real.
--
-- Os iterativos complexos ficam em luanumsolve_complex_iterative e a classificação pelo posto em
-- luanumsolve_rank; este módulo os reúne em K.solve_system.
--
-- Contrato de espelhamento com o caso real (luanumsolve_direct_solvers): com todas as partes
-- imaginárias nulas, fatoração, solução, rcond, refinamento, Cholesky, determinante, inversa e
-- classificação dão o mesmo resultado, bit a bit. Ao mudar um lado, mude o outro na mesma ordem de
-- operações; as propriedades CT-19, CT-19c, CT-19e e CT-27c (tests/unit/test_properties.lua) falham
-- se os dois se afastarem.
--
-- Retorno segue a convenção de luanumsolve_utils.

local C = require("luanumsolve_utils")
local D = require("luanumsolve_direct_solvers")
local R = require("luanumsolve_rank")
local KI = require("luanumsolve_complex_iterative")
local X = require("luanumsolve_complex")
local K = {}
local EPS, finite, raise = C.EPS, C.finite, C.raise
local abs, max, sqrt, huge = math.abs, math.max, math.sqrt, math.huge
local pow2_floor, residual_dot2 = C.pow2_floor, C.residual_dot2
local complex, magnitude, cadd, csub, cmul, cdiv = X.complex, X.magnitude, X.add, X.sub, X.mul, X.div

------------------------------------------------------------------ aritmética sobre pares (re, im)

-- |a + bi| sem overflow e divisão de Smith (C.cabs, C.cdivp): com Im = 0, as operações do real.
local cabs, cdivp = C.cabs, C.cdivp

------------------------------------------------------------------ equilíbrio e cópia escalada

-- dr, dc (potências de 2) a partir de |a_ij|; ou nil, mensagem. mode: "none" | "row" | "both".
local function scaling(Ar, Ai, n, mode)
  local dr, dc = {}, {}
  for i = 1, n do dr[i], dc[i] = 1.0, 1.0 end
  if mode == "none" then return dr, dc end
  for i = 1, n do
    local m = 0
    for j = 1, n do local v = cabs(Ar[i][j], Ai[i][j]); if v > m then m = v end end
    if m == 0 then return nil, "linha " .. i .. " nula" end
    dr[i] = pow2_floor(m)
  end
  if mode == "both" then
    local cm = {}
    for j = 1, n do cm[j] = 0 end
    for i = 1, n do
      for j = 1, n do
        local v = cabs(Ar[i][j], Ai[i][j]) / dr[i]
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

-- Cópia escalada (partes separadas); devolve SR, SI, amax e ||A_e||_1.
local function scaled_copy(Ar, Ai, n, dr, dc)
  local SR, SI, amax, colsum = {}, {}, 0, {}
  for j = 1, n do colsum[j] = 0 end
  for i = 1, n do
    local r, tr, ti = dr[i], {}, {}
    for j = 1, n do
      local vr, vi = Ar[i][j] / r / dc[j], Ai[i][j] / r / dc[j]
      tr[j], ti[j] = vr, vi
      local a = cabs(vr, vi)
      if a > amax then amax = a end
      colsum[j] = colsum[j] + a
    end
    SR[i], SI[i] = tr, ti
  end
  local anorm1 = 0
  for j = 1, n do if colsum[j] > anorm1 then anorm1 = colsum[j] end end
  return SR, SI, amax, anorm1
end

------------------------------------------------------------------ eliminação

-- Pivotamento parcial por |z|; multiplicadores guardados abaixo da diagonal (L unitária).
-- Devolve perm, swaps  ou  nil, code, message.
local function eliminate(SR, SI, n)
  local cmax = {}
  for k = 1, n do
    local m = 0
    for i = 1, n do local v = cabs(SR[i][k], SI[i][k]); if v > m then m = v end end
    cmax[k] = m
  end
  local perm, swaps = {}, 0
  for i = 1, n do perm[i] = i end
  for k = 1, n do
    local p, best = k, cabs(SR[k][k], SI[k][k])
    for i = k + 1, n do
      local v = cabs(SR[i][k], SI[i][k])
      if v > best then p, best = i, v end
    end
    if best ~= best or best == huge then
      return nil, "nonfinite", "overflow na eliminação (coluna " .. k .. ")"
    end
    if best <= n * EPS * cmax[k] then
      return nil, "singular", "pivô numericamente nulo na coluna " .. k
    end
    if p ~= k then
      SR[k], SR[p] = SR[p], SR[k]
      SI[k], SI[p] = SI[p], SI[k]
      perm[k], perm[p] = perm[p], perm[k]
      swaps = swaps + 1
    end
    local prr, pri = SR[k], SI[k]
    local pkr, pki = prr[k], pri[k]
    for i = k + 1, n do
      local rr, ri = SR[i], SI[i]
      local mr, mi = cdivp(rr[k], ri[k], pkr, pki)
      rr[k], ri[k] = mr, mi
      if mr ~= 0 or mi ~= 0 then
        for j = k + 1, n do
          local ur, ui = prr[j], pri[j]
          rr[j] = rr[j] - (mr * ur - mi * ui)
          ri[j] = ri[j] - (mr * ui + mi * ur)
        end
      end
    end
  end
  return perm, swaps
end

local function growth_of(SR, SI, n, amax)
  local g = 0
  for i = 1, n do
    for j = i, n do local v = cabs(SR[i][j], SI[i][j]); if v > g then g = v end end
  end
  return g / amax
end

------------------------------------------------------------------ substituições

-- Cholesky no espaço escalado: L y = rhs (L triangular inferior, diagonal real), L^H x = y.
local function cholesky_solve(F, br, bi)
  local LR, LI, n = F.LR, F.LI, F.n
  local yr, yi = {}, {}
  for i = 1, n do
    local rr, ri = LR[i], LI[i]
    local sr, si = br[i], bi[i]
    for k = 1, i - 1 do
      sr = sr - (rr[k] * yr[k] - ri[k] * yi[k])
      si = si - (rr[k] * yi[k] + ri[k] * yr[k])
    end
    yr[i], yi[i] = sr / rr[i], si / rr[i]
  end
  for i = n, 1, -1 do                    -- (L^H)_{ik} = conj(L_ki)
    local sr, si = yr[i], yi[i]
    for k = i + 1, n do
      local ar, ai = LR[k][i], LI[k][i]
      sr = sr - (ar * yr[k] + ai * yi[k])
      si = si - (ar * yi[k] - ai * yr[k])
    end
    yr[i], yi[i] = sr / LR[i][i], si / LR[i][i]
  end
  return yr, yi
end

-- A_e y = rhs (rhs na ordem original); devolve yr, yi.
local function solve_scaled(F, br, bi)
  if F.kind == "cholesky" then return cholesky_solve(F, br, bi) end
  local SR, SI, perm, n = F.SR, F.SI, F.perm, F.n
  local yr, yi = {}, {}
  for i = 1, n do
    local rr, ri = SR[i], SI[i]
    local sr, si = br[perm[i]], bi[perm[i]]
    for j = 1, i - 1 do
      sr = sr - (rr[j] * yr[j] - ri[j] * yi[j])
      si = si - (rr[j] * yi[j] + ri[j] * yr[j])
    end
    yr[i], yi[i] = sr, si
  end
  for i = n, 1, -1 do
    local rr, ri = SR[i], SI[i]
    local sr, si = yr[i], yi[i]
    for j = i + 1, n do
      sr = sr - (rr[j] * yr[j] - ri[j] * yi[j])
      si = si - (rr[j] * yi[j] + ri[j] * yr[j])
    end
    yr[i], yi[i] = cdivp(sr, si, rr[i], ri[i])
  end
  return yr, yi
end

-- A_e^H x = rhs. Como P A_e = L U:  U^H L^H (P x) = rhs.  conj(a)·w = (ar wr + ai wi) + i(ar wi - ai wr).
local function solve_scaled_h(F, br, bi)
  if F.kind == "cholesky" then return cholesky_solve(F, br, bi) end -- A_e = A_e^H
  local SR, SI, perm, n = F.SR, F.SI, F.perm, F.n
  local wr, wi = {}, {}
  for i = 1, n do                       -- U^H w1 = rhs
    local sr, si = br[i], bi[i]
    for j = 1, i - 1 do
      local ar, ai = SR[j][i], SI[j][i]
      sr = sr - (ar * wr[j] + ai * wi[j])
      si = si - (ar * wi[j] - ai * wr[j])
    end
    wr[i], wi[i] = cdivp(sr, si, SR[i][i], -SI[i][i])
  end
  for i = n, 1, -1 do                   -- L^H w2 = w1 (diagonal unitária)
    local sr, si = wr[i], wi[i]
    for j = i + 1, n do
      local ar, ai = SR[j][i], SI[j][i]
      sr = sr - (ar * wr[j] + ai * wi[j])
      si = si - (ar * wi[j] - ai * wr[j])
    end
    wr[i], wi[i] = sr, si
  end
  local xr, xi = {}, {}
  for i = 1, n do xr[perm[i]], xi[perm[i]] = wr[i], wi[i] end
  return xr, xi
end

------------------------------------------------------------------ condicionamento

local function zeros(n) local z = {} for i = 1, n do z[i] = 0.0 end return z end

-- Estimador de ||A_e^-1||_1 (Hager 1984 + teste alternado de Higham 1988), versão complexa:
-- o vetor de sinais é z/|z| (1 se z = 0), e o passo dual usa A^H (como a zlacn2 do LAPACK).
local function inv_norm1(F)
  local n = F.n
  if n == 1 then
    if F.kind == "cholesky" then return 1 / (F.LR[1][1] * F.LR[1][1]) end
    return 1 / cabs(F.SR[1][1], F.SI[1][1])
  end
  local x = {}
  for i = 1, n do x[i] = 1 / n end
  local est, jlast = 0, 0
  for iter = 1, 5 do
    local yr, yi = solve_scaled(F, x, zeros(n))
    local g = 0
    for i = 1, n do g = g + cabs(yr[i], yi[i]) end
    if iter > 1 and g <= est then break end
    est = g
    local sr, si = {}, {}
    for i = 1, n do
      local a = cabs(yr[i], yi[i])
      if a == 0 then sr[i], si[i] = 1.0, 0.0 else sr[i], si[i] = yr[i] / a, yi[i] / a end
    end
    local zr, zi = solve_scaled_h(F, sr, si)
    local j, zmax, zx = 1, -1, 0
    for i = 1, n do
      local a = cabs(zr[i], zi[i])
      if a > zmax then j, zmax = i, a end
      zx = zx + zr[i] * x[i]               -- Re(z^H x), com x real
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
  local yr, yi = solve_scaled(F, alt, zeros(n))
  local s = 0
  for i = 1, n do s = s + cabs(yr[i], yi[i]) end
  return max(est, 2 * s / (3 * n))
end

------------------------------------------------------------------ fatoração e solução

-- A: lista de linhas de complexos. opts: equilibrate ("none"|"row"|"both"), rcond (false desliga).
-- Devolve o fator F ou nil, out (convenção de retorno).
function K.lu_factor(A, opts)
  opts = opts or {}
  local n = #A
  local Ar, Ai = {}, {}
  for i = 1, n do
    Ar[i], Ai[i] = {}, {}
    for j = 1, n do Ar[i][j], Ai[i][j] = A[i][j].real, A[i][j].imaginary end
  end
  local dr, dc = scaling(Ar, Ai, n, opts.equilibrate or "both")
  if not dr then return nil, {code = "singular", message = dc} end
  local SR, SI, amax, anorm1 = scaled_copy(Ar, Ai, n, dr, dc)
  local perm, swaps, emsg = eliminate(SR, SI, n)
  if not perm then return nil, {code = swaps, message = emsg} end
  local F = {n = n, SR = SR, SI = SI, perm = perm, swaps = swaps, dr = dr, dc = dc, Ar = Ar, Ai = Ai,
    growth = growth_of(SR, SI, n, amax), anorm1 = anorm1}
  if opts.rcond ~= false then
    local inv = inv_norm1(F)
    F.rcond = finite(inv) and inv > 0 and 1 / (anorm1 * inv) or 0
  end
  return F
end

-- Hermitiana (até 1e-14 relativo), com diagonal real? Devolve nil ou a mensagem do problema.
local NOT_HERMITIAN = "a matriz não é simétrica (hermitiana): Cholesky exige A = A^H; use LU"
local function hermitian_problem(Ar, Ai, n)
  for i = 1, n do
    if abs(Ai[i][i]) > 1e-14 * abs(Ar[i][i]) then return NOT_HERMITIAN end
    for j = i + 1, n do
      local d = cabs(Ar[i][j] - Ar[j][i], Ai[i][j] + Ai[j][i])
      if d > 1e-14 * max(cabs(Ar[i][j], Ai[i][j]), cabs(Ar[j][i], Ai[j][i])) then return NOT_HERMITIAN end
    end
  end
end

local function not_spd(message) return nil, {code = "notspd", message = message} end

-- A: lista de linhas de complexos (hermitiana definida positiva). opts: equilibrate ("none" ou não),
-- rcond (false desliga). Devolve o fator (compatível com K.lu_solve) ou nil, out.
function K.cholesky_factor(A, opts)
  opts = opts or {}
  local n = #A
  local Ar, Ai = {}, {}
  for i = 1, n do
    Ar[i], Ai[i] = {}, {}
    for j = 1, n do Ar[i][j], Ai[i][j] = A[i][j].real, A[i][j].imaginary end
  end
  local problem = hermitian_problem(Ar, Ai, n)
  if problem then return not_spd(problem) end
  -- equilíbrio simétrico: A_e = D^-1 A D^-1, d_i potência de 2 perto de sqrt(a_ii) (preserva A = A^H)
  local d = {}
  for i = 1, n do
    if not (Ar[i][i] > 0) then
      return not_spd("elemento diagonal não positivo na linha " .. i .. ": a matriz não é definida positiva; use LU")
    end
    d[i] = (opts.equilibrate == "none") and 1.0 or pow2_floor(sqrt(Ar[i][i]))
  end
  local ER, EI, colsum = {}, {}, {}
  for j = 1, n do colsum[j] = 0 end
  for i = 1, n do
    ER[i], EI[i] = {}, {}
    for j = 1, n do
      local vr, vi = Ar[i][j] / d[i] / d[j], Ai[i][j] / d[i] / d[j]
      ER[i][j], EI[i][j] = vr, vi
      colsum[j] = colsum[j] + cabs(vr, vi)
    end
  end
  local anorm1 = 0
  for j = 1, n do if colsum[j] > anorm1 then anorm1 = colsum[j] end end
  -- fatoração (só a parte inferior de A_e): l_jj = sqrt(a_jj - Σ|l_jk|²); l_ij = (a_ij - Σ l_ik conj(l_jk)) / l_jj
  local LR, LI = {}, {}
  for i = 1, n do LR[i], LI[i] = {}, {} end
  for j = 1, n do
    local s = ER[j][j]
    local rj, ij = LR[j], LI[j]
    for k = 1, j - 1 do s = s - (rj[k] * rj[k] + ij[k] * ij[k]) end
    if not (s > 0) or s ~= s then
      return not_spd("pivô não positivo na coluna " .. j .. ": a matriz não é definida positiva "
        .. "(pode ser indefinida ou singular); use LU")
    end
    local ljj = sqrt(s)
    rj[j], ij[j] = ljj, 0.0
    for i = j + 1, n do
      local ri, ii = LR[i], LI[i]
      local sr, si = ER[i][j], EI[i][j]
      for k = 1, j - 1 do
        sr = sr - (ri[k] * rj[k] + ii[k] * ij[k])
        si = si - (ii[k] * rj[k] - ri[k] * ij[k])
      end
      ri[j], ii[j] = sr / ljj, si / ljj
    end
  end
  local F = {kind = "cholesky", n = n, LR = LR, LI = LI, dr = d, dc = d, Ar = Ar, Ai = Ai, swaps = 0,
    anorm1 = anorm1}
  if opts.rcond ~= false then
    local inv = inv_norm1(F)
    F.rcond = finite(inv) and inv > 0 and 1 / (anorm1 * inv) or 0
  end
  return F
end

-- Resíduo b - A x (partes real e imaginária) com Dot2 sobre 2n termos:
-- Re = br - (Σ ar xr - Σ ai xi),  Im = bi - (Σ ai xr + Σ ar xi).
local function residual_parts(F, br, bi, xr, xi)
  local n = F.n
  local xcat = {}
  for j = 1, n do xcat[j], xcat[n + j] = xr[j], xi[j] end
  local rr, ri = {}, {}
  for i = 1, n do
    local ar, ai = F.Ar[i], F.Ai[i]
    local rowr, rowi = {}, {}
    for j = 1, n do rowr[j], rowr[n + j], rowi[j], rowi[n + j] = ar[j], -ai[j], ai[j], ar[j] end
    rr[i] = residual_dot2(rowr, xcat, br[i], 2 * n)
    ri[i] = residual_dot2(rowi, xcat, bi[i], 2 * n)
  end
  return rr, ri
end

local function refine(F, br, bi, xr, xi, maxsteps)
  local n = F.n
  local steps, prev = 0, huge
  for s = 1, maxsteps do
    local rr, ri = residual_parts(F, br, bi, xr, xi)
    for i = 1, n do rr[i], ri[i] = rr[i] / F.dr[i], ri[i] / F.dr[i] end
    local dr_, di_ = solve_scaled(F, rr, ri)
    local nr, ni, dn, xn = {}, {}, 0, 0
    for i = 1, n do
      local cr, ci = dr_[i] / F.dc[i], di_[i] / F.dc[i]
      if not finite(cr) or not finite(ci) then return xr, xi, steps end
      nr[i], ni[i] = xr[i] + cr, xi[i] + ci
      dn, xn = max(dn, cabs(cr, ci)), max(xn, cabs(nr[i], ni[i]))
    end
    if dn > 0.5 * prev then break end -- não contraiu: descarta a correção
    xr, xi, steps, prev = nr, ni, s, dn
    if dn <= EPS * xn then break end
  end
  return xr, xi, steps
end

-- b: vetor de complexos. opts.refine: "auto" (rcond < refine_below), "on", "off".
function K.lu_solve(F, b, opts)
  opts = opts or {}
  local n = F.n
  local br, bi = {}, {}
  for i = 1, n do br[i], bi[i] = b[i].real, b[i].imaginary end
  local rr, ri = {}, {}
  for i = 1, n do rr[i], ri[i] = br[i] / F.dr[i], bi[i] / F.dr[i] end
  local yr, yi = solve_scaled(F, rr, ri)
  local xr, xi = {}, {}
  for i = 1, n do
    xr[i], xi[i] = yr[i] / F.dc[i], yi[i] / F.dc[i]
    if not finite(xr[i]) or not finite(xi[i]) then
      return {code = "nonfinite", message = "overflow na substituição"}
    end
  end
  local mode = opts.refine or "auto"
  local steps = 0
  if mode == "on" or (mode == "auto" and F.rcond and F.rcond < (opts.refine_below or 1e-3)) then
    xr, xi, steps = refine(F, br, bi, xr, xi, opts.refine_steps or 3)
  end
  local code, message, warning = "ok", "Sucesso", nil
  if F.rcond and F.rcond < EPS then
    code, message = "illcond", "sistema muito mal condicionado: solução pode não ter dígitos corretos"
  elseif F.rcond and F.rcond < D.SENSITIVE then
    warning = D.sensitivity_warning(F.rcond)
  end
  local x = {}
  for i = 1, n do x[i] = {real = xr[i], imaginary = xi[i]} end
  local det, det_log10, det_arg = K.determinant(F)
  return {code = code, message = message, x = x, iterations = 0, converged = true, warning = warning,
    swaps = F.swaps, growth = F.growth, rcond = F.rcond, refine_steps = steps,
    det = det, det_log10 = det_log10, det_arg = det_arg}
end

------------------------------------------------------------------ determinante, inversa e posto

-- Produto complexo com expoente separado (m * 2^e), como D.determinant. Com partes imaginárias
-- nulas, cada operação coincide com a do caso real (mesmo valor, bit a bit).
local BIG = 2.0 ^ 512
local function product_mul(P, vr, vi)
  local mr = P.mr * vr - P.mi * vi
  local mi = P.mr * vi + P.mi * vr
  local m = max(abs(mr), abs(mi))
  if m ~= 0 and finite(m) then
    while max(abs(mr), abs(mi)) >= BIG do mr, mi, P.e = mr / BIG, mi / BIG, P.e + 512 end
    while max(abs(mr), abs(mi)) < 1 / BIG do mr, mi, P.e = mr * BIG, mi * BIG, P.e - 512 end
  end
  P.mr, P.mi = mr, mi
end

-- det(A) a partir de um fator (LU ou Cholesky complexos): det(A_e) * prod(d_r) * prod(d_c).
-- Devolve o determinante complexo (ou nil se não cabe em double), log10|det| e o argumento (rad).
function K.determinant(F)
  if F.det_cache then return F.det_cache[1], F.det_cache[2], F.det_cache[3] end
  local P = {mr = 1.0, mi = 0.0, e = 0}
  for k = 1, F.n do
    if F.kind == "cholesky" then
      local l = F.LR[k][k]
      product_mul(P, l, 0.0); product_mul(P, l, 0.0)
    else
      product_mul(P, F.SR[k][k], F.SI[k][k])
    end
    product_mul(P, F.dr[k], 0.0); product_mul(P, F.dc[k], 0.0)
  end
  if (F.swaps or 0) % 2 == 1 then P.mr, P.mi = -P.mr, -P.mi end
  local det, log10
  local mr, mi, e = P.mr, P.mi, P.e
  if mr == 0 and mi == 0 then
    det = complex(0.0, 0.0)
  elseif finite(mr) and finite(mi) then
    log10 = math.log(cabs(mr, mi), 10) + e * math.log(2, 10)
    local vr, vi = mr, mi
    while e > 0 and finite(vr) and finite(vi) do local k = math.min(e, 512); vr, vi, e = vr * 2.0 ^ k, vi * 2.0 ^ k, e - k end
    while e < 0 do local k = math.min(-e, 512); vr, vi, e = vr / 2.0 ^ k, vi / 2.0 ^ k, e + k end
    local r = cabs(vr, vi)
    if finite(vr) and finite(vi) and r > 0 and abs(math.log(r, 10) - log10) <= 1e-6 then
      det = complex(vr, vi)
    end
  end
  local arg = (mr ~= 0 or mi ~= 0) and (math.atan2 or math.atan)(mi, mr) or nil
  F.det_cache = {det, log10, arg}
  return det, log10, arg
end

-- Inversa a partir de um fator complexo: resolve A x = e_j por coluna (refinamento e diagnóstico de
-- K.lu_solve). Devolve {code, ..., inverse (linhas de complexos)} ou a falha de uma coluna.
function K.inverse(F, opts)
  local n = F.n
  local inv, worst = {}, nil
  for i = 1, n do inv[i] = {} end
  for j = 1, n do
    local e = {}
    for i = 1, n do e[i] = complex(i == j and 1.0 or 0.0, 0.0) end
    local s = K.lu_solve(F, e, opts)
    if not s.x then return s end
    for i = 1, n do inv[i][j] = s.x[i] end
    if not worst or (s.refine_steps or 0) > (worst.refine_steps or 0) then worst = s end
  end
  worst.x, worst.inverse = nil, inv
  return worst
end

-- Classificação pelo posto (inteiros gaussianos ou posto numérico): luanumsolve_rank.
K.classify = R.classify_complex

------------------------------------------------------------------ análise e resíduo

-- ||A||_inf, ||b||_inf, não nulos e dominância diagonal estrita (por linhas).
local function analyze(A, b)
  local info = {anorm = 0, nnz = 0, dominant = true, rhs_norm = X.norm(b)}
  for row, coefficients in ipairs(A) do
    local diagonal, off, rsum = magnitude(coefficients[row]), 0, 0
    for column, value in ipairs(coefficients) do
      local m = magnitude(value)
      rsum = rsum + m
      if m ~= 0 then info.nnz = info.nnz + 1 end
      if column ~= row then off = off + m end
    end
    info.anorm = max(info.anorm, rsum)
    if diagonal <= off then info.dominant = false end
  end
  return info
end

-- ||b - A x||_inf na matriz original.
local function residual(A, b, x)
  local norm = 0
  for row, coefficients in ipairs(A) do
    local sum = complex(0)
    for column, value in ipairs(coefficients) do sum = cadd(sum, cmul(value, x[column])) end
    norm = max(norm, magnitude(csub(b[row], sum)))
  end
  return norm
end

------------------------------------------------------------------ sistemas (densos, esparsos, preparados)

K.csr_from_triples = KI.csr_from_triples

local function dense_from_csr(M)
  local A = {}
  for i = 1, M.n do
    local row = {}
    for j = 1, M.n do row[j] = complex(0) end
    for q = M.ptr[i], M.ptr[i + 1] - 1 do row[M.idx[q]] = complex(M.val[q], M.vi[q]) end
    A[i] = row
  end
  return A
end

-- ||A||_inf, não nulos e dominância diagonal estrita a partir da CSR (sem montar a matriz densa).
local function analyze_sparse(M, b)
  local _, _, anorm, dominant = KI.analyze_csr(M)
  return {anorm = anorm, nnz = M.nnz, dominant = dominant, rhs_norm = X.norm(b)}
end

-- Resolve o sistema S = {n, A (densa) e/ou csr, b}. S guarda o que for montado (CSR, matriz densa) e,
-- na LU, a fatoração, reaproveitada enquanto o equilíbrio não mudar (sistemas preparados).
-- name: "Gauss" | "LU" | "Jacobi" | "Gauss-Seidel" | "SOR" | "SSOR".
-- opts: tolerance, limit, mode, equilibrate, refine, omega, time_limit, x0, max_dimension, sample.
function K.solve_system(name, S, opts)
  local sample = opts.sample or function() end
  local out
  if name == "Gauss" or name == "LU" or name == "Cholesky" then
    if not S.A then
      if opts.max_dimension and S.n > opts.max_dimension then
        return {code = "dimension", message = "Método direto exige matriz densa: dimensão excede max-dimension"}
      end
      S.A = dense_from_csr(S.csr)
    end
    local key = name .. "/" .. (opts.equilibrate or "both")
    S.factors = S.factors or {}
    local F, reused = nil, false
    if name ~= "Gauss" and S.factors[key] then F, reused = S.factors[key], true end
    if not F then
      local failure
      local factor = name == "Cholesky" and K.cholesky_factor or K.lu_factor
      F, failure = factor(S.A, {equilibrate = opts.equilibrate or "both"})
      sample()
      if not F then return failure end
      if name ~= "Gauss" then S.factors[key] = F end
    end
    out = K.lu_solve(F, S.b, {refine = opts.refine})
    out.factor_reused, out.storage = reused, "dense"
  else
    S.csr = S.csr or KI.csr_from_dense(S.A)
    out = KI.solve(name, S.csr, S.b, opts)
    out.storage = "csr"
    sample()
  end
  local info = S.A and analyze(S.A, S.b) or analyze_sparse(S.csr, S.b)
  if out.x then
    out.residual = out.residual or residual(S.A, S.b, out.x)
    out.backward_error = C.backward_error(info.anorm, X.norm(out.x), info.rhs_norm, out.residual)
  end
  out.dominant, out.nnz, out.density = info.dominant, info.nnz, info.nnz / S.n ^ 2
  return out
end

-- A: lista de linhas de complexos; b: vetor. Mesmas opções de K.solve_system.
function K.solve(name, A, b, opts)
  return K.solve_system(name, {n = #A, A = A, b = b}, opts)
end

-- Erro absoluto max |x_i - ref_i| e relativo (dividido por ||ref||), para a solução de referência.
function K.reference_error(x, reference)
  local difference = 0
  for index, value in ipairs(x) do difference = max(difference, magnitude(csub(value, reference[index]))) end
  local reference_norm = X.norm(reference)
  local relative = reference_norm > 0 and finite(difference / reference_norm) and difference / reference_norm or nil
  return difference, relative
end

return K
