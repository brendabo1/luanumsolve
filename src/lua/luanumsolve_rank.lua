-- luanumsolve_rank.lua: classificação de A x = b pelo posto (teorema de Rouché-Capelli) e
-- determinante exato, para matrizes reais e complexas.
-- Parte do pacote luanumsolve. Não depende do TeX: pode ser testado com `texlua`.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Dois caminhos, nas duas versões (real e complexa), lado a lado para que se espelhem:
--  * exato: eliminação sem frações (Bareiss) quando todas as entradas são inteiras (inteiros
--    gaussianos no caso complexo). Inteiros em double, abaixo de 2^50; produtos acima de 2^52 vão
--    para pares de doubles (C.exact_dot4, C.exact_div, C.exact_cdiv). Não usa os inteiros de 64 bits
--    do Lua 5.3, para o pacote também carregar no LuaJIT;
--  * numérico: pivotamento completo sobre a matriz equilibrada (potências de 2).
-- Com Im = 0 a versão complexa dá o mesmo resultado da real (propriedade CT-19e). Expostos também
-- como D.classify, D.classification_text e K.classify.

local C = require("luanumsolve_utils")
local X = require("luanumsolve_complex")
local R = {}
local abs, floor = math.abs, math.floor
local EPS, pow2_floor, cabs, cdivp = C.EPS, C.pow2_floor, C.cabs, C.cdivp
local complex = X.complex
local EXACT, FAST = C.EXACT_LIMIT, 2.0 ^ 52

-- Inteiro exato em double (|v| < 2^50) ou nil.
local function as_integer(v)
  if type(v) ~= "number" or v ~= v or abs(v) >= EXACT or v % 1 ~= 0 then return nil end
  return v + 0.0
end

------------------------------------------------------------------ real

-- Escalonamento exato sem frações (Bareiss) de [A|b] com entradas inteiras. Cada eliminação
-- divide exatamente pelo pivô anterior; o último pivô de A (com o sinal das trocas) é det(A).
-- Devolve posto(A), posto([A|b]), det (inteiro em double; 0 se posto < n), ou nil se alguma entrada
-- não é inteira ou se um valor intermediário passaria de 2^50 (então a classificação é numérica).
local function exact_rank_real(A, b, n)
  local w = b and n + 1 or n
  local M = {}
  for i = 1, n do
    local row = {}
    for j = 1, n do row[j] = as_integer(A[i][j]); if not row[j] then return nil end end
    if b then row[w] = as_integer(b[i]); if not row[w] then return nil end end
    M[i] = row
  end
  local r, prev, sign, rank_a, last = 0, 1.0, 1, 0, 1.0
  for c = 1, w do
    local p
    for i = r + 1, n do if M[i][c] ~= 0 then p = i; break end end
    if p then
      r = r + 1
      if p ~= r then M[p], M[r] = M[r], M[p]; sign = -sign end
      local pr, pv = M[r], M[r][c]
      for i = r + 1, n do
        local row, f = M[i], M[i][c]
        for j = c + 1, w do
          local a, d = pv * row[j], f * pr[j]
          local q
          if abs(a) < FAST and abs(d) < FAST then -- caminho comum: tudo exato num double
            local num = a - d
            q = num / prev
            if q ~= floor(q) or q * prev ~= num then return nil end -- a divisão é sempre exata
          else -- produtos acima de 2^52: pares de doubles
            local ns, ne = C.exact_dot4(pv, row[j], -f, pr[j], 0.0, 0.0, 0.0, 0.0)
            q = ns and C.exact_div(ns, ne, prev)
            if not q then return nil end
          end
          row[j] = q
        end
        row[c] = 0
      end
      prev = pv
      if c <= n then rank_a, last = r, pv end
    end
  end
  local det = rank_a == n and sign * last or 0.0
  return rank_a, r, det
end

-- Posto numérico de [A|b] por eliminação com pivotamento completo sobre a matriz equilibrada
-- (linhas e colunas por potências de 2; b escalado à parte). Pivô <= n*eps*max|A_e| conta como nulo;
-- o sistema é impossível se sobra, nas linhas nulas, b' maior que n*eps vezes o maior |b| visto.
local function numeric_rank_real(A, b, n)
  local S, amax = {}, 0
  local dr = {}
  for i = 1, n do
    local m = 0
    for j = 1, n do local v = abs(A[i][j]); if v > m then m = v end end
    dr[i] = m > 0 and pow2_floor(m) or 1.0
  end
  local dc = {}
  for j = 1, n do
    local m = 0
    for i = 1, n do local v = abs(A[i][j]) / dr[i]; if v > m then m = v end end
    dc[j] = m > 0 and pow2_floor(m) or 1.0
  end
  local bmax = 0
  for i = 1, n do
    local row = {}
    for j = 1, n do row[j] = A[i][j] / dr[i] / dc[j]; if abs(row[j]) > amax then amax = abs(row[j]) end end
    row[n + 1] = b and b[i] / dr[i] or 0.0
    if abs(row[n + 1]) > bmax then bmax = abs(row[n + 1]) end
    S[i] = row
  end
  local tol = n * EPS * amax
  local rank = 0
  for k = 1, n do
    local p, q, best = k, k, 0
    for i = k, n do
      local row = S[i]
      for j = k, n do local v = abs(row[j]); if v > best then p, q, best = i, j, v end end
    end
    if best <= tol or best ~= best then break end
    rank = k
    S[k], S[p] = S[p], S[k]
    if q ~= k then for i = 1, n do S[i][k], S[i][q] = S[i][q], S[i][k] end end
    local pr, pv = S[k], S[k][k]
    for i = k + 1, n do
      local row = S[i]
      local f = row[k] / pv
      if f ~= 0 then
        for j = k, n + 1 do row[j] = row[j] - f * pr[j] end
        if abs(row[n + 1]) > bmax then bmax = abs(row[n + 1]) end
      end
    end
  end
  local rest = 0
  for i = rank + 1, n do local v = abs(S[i][n + 1]); if v > rest then rest = v end end
  local rank_aug = rank
  if b and rank < n and rest > n * EPS * bmax then rank_aug = rank + 1 end
  return rank, rank_aug
end

-- Classificação de A x = b pelo posto (teorema de Rouché-Capelli). b pode ser nil (só o posto de A).
-- Entradas inteiras (e n <= opts.exact_max, padrão 40): posto e determinante exatos. Demais: posto
-- numérico. Devolve {class = "determinado"|"indeterminado"|"impossível"|nil, rank, rank_aug,
-- free (variáveis livres), exact = true/false, det = determinante exato (inteiro) ou nil}.
function R.classify(A, b, opts)
  opts = opts or {}
  local n = #A
  local info = {}
  local ra, rb, det
  if n <= (opts.exact_max or 40) then ra, rb, det = exact_rank_real(A, b, n) end
  if ra then info.exact, info.det = true, det
  else ra, rb = numeric_rank_real(A, b, n); info.exact = false end
  info.rank, info.rank_aug = ra, b and rb or nil
  if b then
    if ra < rb then info.class = "impossível"
    elseif ra < n then info.class, info.free = "indeterminado", n - ra
    else info.class, info.free = "determinado", 0 end
  end
  return info
end

-- Frase da classificação, para a mensagem do resultado.
function R.classification_text(info, n)
  local kind = info.exact and "posto" or "posto numérico"
  if info.class == "impossível" then
    return string.format("sistema impossível (%s de A = %d < %s de [A|b] = %d)", kind, info.rank, kind, info.rank_aug)
  elseif info.class == "indeterminado" then
    return string.format("sistema indeterminado (%s de A = %s de [A|b] = %d < %d: %d variáve%s livre%s)",
      kind, kind, info.rank, n, info.free, info.free == 1 and "l" or "is", info.free == 1 and "" or "s")
  elseif info.class == "determinado" then
    return string.format("sistema determinado (%s = %d)", kind, n)
  end
  return string.format("%s de A = %d", kind, info.rank)
end

------------------------------------------------------------------ complexo

-- Escalonamento exato sem frações (Bareiss) de [A|b] sobre os inteiros gaussianos (a + bi com a, b
-- inteiros), em que a divisão de Bareiss continua exata. Devolve posto(A), posto([A|b]) e o
-- determinante {re, im} (inteiros em double), ou nil se alguma entrada não é inteira gaussiana ou se um
-- valor intermediário passaria de 2^50.
local function exact_rank_complex(A, b, n)
  local w = b and n + 1 or n
  local R, M = {}, {}
  for i = 1, n do
    local rr, ri = {}, {}
    for j = 1, w do
      local z = j <= n and A[i][j] or b[i]
      rr[j], ri[j] = as_integer(z.real), as_integer(z.imaginary)
      if not rr[j] or not ri[j] then return nil end
    end
    R[i], M[i] = rr, ri
  end
  local r, pr_, pi_, sign, rank_a, lr, li = 0, 1.0, 0.0, 1, 0, 1.0, 0.0
  for c = 1, w do
    local p
    for i = r + 1, n do if R[i][c] ~= 0 or M[i][c] ~= 0 then p = i; break end end
    if p then
      r = r + 1
      if p ~= r then R[p], R[r] = R[r], R[p]; M[p], M[r] = M[r], M[p]; sign = -sign end
      local Rr, Mr = R[r], M[r]
      local vr, vi = Rr[c], Mr[c]
      local den = pr_ * pr_ + pi_ * pi_ -- |pivô anterior|^2
      for i = r + 1, n do
        local Ri, Mi = R[i], M[i]
        local fr, fi = Ri[c], Mi[c]
        for j = c + 1, w do
          local ar, ai, br, bi = Ri[j], Mi[j], Rr[j], Mr[j]
          -- (v * a_ij - f * a_rj) / pivô anterior
          local qr, qi
          local nr, ni = (vr * ar - vi * ai) - (fr * br - fi * bi), (vr * ai + vi * ar) - (fr * bi + fi * br)
          local g = (abs(vr) + abs(vi)) * (abs(ar) + abs(ai)) + (abs(fr) + abs(fi)) * (abs(br) + abs(bi))
          if g < FAST and (abs(nr) + abs(ni)) * (abs(pr_) + abs(pi_)) < FAST and den < FAST then
            -- caminho comum: num * conj(prev) / |prev|^2, tudo exato num double
            local ur, ui = nr * pr_ + ni * pi_, ni * pr_ - nr * pi_
            qr, qi = ur / den, ui / den
            if qr ~= floor(qr) or qi ~= floor(qi) or qr * den ~= ur or qi * den ~= ui then
              return nil -- a divisão de Bareiss é sempre exata
            end
          else -- valores acima de 2^52: pares de doubles
            local nrs, nre = C.exact_dot4(vr, ar, -vi, ai, -fr, br, fi, bi)
            local nis, nie = C.exact_dot4(vr, ai, vi, ar, -fr, bi, -fi, br)
            if not nrs or not nis then return nil end
            qr, qi = C.exact_cdiv(nrs, nre, nis, nie, pr_, pi_)
            if not qr then return nil end
          end
          Ri[j], Mi[j] = qr, qi
        end
        Ri[c], Mi[c] = 0, 0
      end
      pr_, pi_ = vr, vi
      if c <= n then rank_a, lr, li = r, vr, vi end
    end
  end
  if rank_a == n then return rank_a, r, sign * lr, sign * li end
  return rank_a, r, 0.0, 0.0
end

-- Posto numérico de [A|b] (pares re/im) com pivotamento completo sobre a matriz equilibrada, como
-- o caso real: pivô <= n*eps*max|A_e| é nulo; impossível se sobra b' > n*eps*max|b| visto.
local function numeric_rank_complex(A, b, n)
  local SR, SI, amax, bmax = {}, {}, 0, 0
  local dr, dc = {}, {}
  for i = 1, n do
    local m = 0
    for j = 1, n do local v = cabs(A[i][j].real, A[i][j].imaginary); if v > m then m = v end end
    dr[i] = m > 0 and pow2_floor(m) or 1.0
  end
  for j = 1, n do
    local m = 0
    for i = 1, n do local v = cabs(A[i][j].real, A[i][j].imaginary) / dr[i]; if v > m then m = v end end
    dc[j] = m > 0 and pow2_floor(m) or 1.0
  end
  for i = 1, n do
    local tr, ti = {}, {}
    for j = 1, n do
      tr[j], ti[j] = A[i][j].real / dr[i] / dc[j], A[i][j].imaginary / dr[i] / dc[j]
      local a = cabs(tr[j], ti[j]); if a > amax then amax = a end
    end
    if b then tr[n + 1], ti[n + 1] = b[i].real / dr[i], b[i].imaginary / dr[i] else tr[n + 1], ti[n + 1] = 0.0, 0.0 end
    local a = cabs(tr[n + 1], ti[n + 1]); if a > bmax then bmax = a end
    SR[i], SI[i] = tr, ti
  end
  local tol, rank = n * EPS * amax, 0
  for k = 1, n do
    local p, q, best = k, k, 0
    for i = k, n do
      for j = k, n do local v = cabs(SR[i][j], SI[i][j]); if v > best then p, q, best = i, j, v end end
    end
    if best <= tol or best ~= best then break end
    rank = k
    SR[k], SR[p] = SR[p], SR[k]; SI[k], SI[p] = SI[p], SI[k]
    if q ~= k then
      for i = 1, n do
        SR[i][k], SR[i][q] = SR[i][q], SR[i][k]; SI[i][k], SI[i][q] = SI[i][q], SI[i][k]
      end
    end
    local rr, ri = SR[k], SI[k]
    for i = k + 1, n do
      local xr, xi = SR[i], SI[i]
      local fr, fi = cdivp(xr[k], xi[k], rr[k], ri[k])
      if fr ~= 0 or fi ~= 0 then
        for j = k, n + 1 do
          xr[j], xi[j] = xr[j] - (fr * rr[j] - fi * ri[j]), xi[j] - (fr * ri[j] + fi * rr[j])
        end
        local a = cabs(xr[n + 1], xi[n + 1]); if a > bmax then bmax = a end
      end
    end
  end
  local rest = 0
  for i = rank + 1, n do local v = cabs(SR[i][n + 1], SI[i][n + 1]); if v > rest then rest = v end end
  local rank_aug = rank
  if b and rank < n and rest > n * EPS * bmax then rank_aug = rank + 1 end
  return rank, rank_aug
end

-- Classificação de A x = b pelo posto (A, b complexos; b pode ser nil). Mesma saída de R.classify;
-- det exato (inteiros gaussianos) vem como complexo de inteiros, ou nil.
function R.classify_complex(A, b, opts)
  opts = opts or {}
  local n = #A
  local info = {}
  local ra, rb, dre, dim
  if n <= (opts.exact_max or 40) then ra, rb, dre, dim = exact_rank_complex(A, b, n) end
  if ra then
    info.exact = true
    if abs(dre) < 2.0 ^ 53 and abs(dim) < 2.0 ^ 53 then info.det = complex(dre + 0.0, dim + 0.0) end
  else
    ra, rb = numeric_rank_complex(A, b, n); info.exact = false
  end
  info.rank, info.rank_aug = ra, b and rb or nil
  if b then
    if ra < rb then info.class = "impossível"
    elseif ra < n then info.class, info.free = "indeterminado", n - ra
    else info.class, info.free = "determinado", 0 end
  end
  return info
end

return R
