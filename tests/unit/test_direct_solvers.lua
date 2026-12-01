-- Uso (na raiz do repositorio): texlua tests/unit/test_direct_solvers.lua
package.path = "./src/lua/?.lua;./?.lua;" .. package.path
local D = require("luanumsolve_direct_solvers")
local EPS = D.EPS
local abs, max = math.abs, math.max

local passed, failed = 0, 0
local function check(name, cond, detail)
  if cond then passed = passed + 1
  else failed = failed + 1; print("FALHOU: " .. name .. (detail and (" -> " .. tostring(detail)) or "")) end
end

local function matvec(A, x)
  local b = {}
  for i = 1, #A do local s = 0.0; for j = 1, #A do s = s + A[i][j] * x[j] end; b[i] = s end
  return b
end
local function errinf(x, y) local e = 0; for i = 1, #x do e = max(e, abs(x[i] - y[i])) end; return e end

math.randomseed(12345)
local function random_matrix(n)
  local A = {}
  for i = 1, n do A[i] = {}; for j = 1, n do A[i][j] = math.random() * 2 - 1 end end
  return A
end
local function ones(n) local x = {}; for i = 1, n do x[i] = 1.0 end; return x end
local function hilbert(n)
  local A = {}
  for i = 1, n do A[i] = {}; for j = 1, n do A[i][j] = 1 / (i + j - 1) end end
  return A
end

-- 1. casos pequenos e pivotamento obrigatorio
do
  local r = D.gauss({{2, 1}, {1, 3}}, {3, 5})
  check("2x2 gauss", r.ok and errinf(r.x, {0.8, 1.4}) < 1e-14)
  local F = D.lu_factor({{0, 1}, {1, 0}})
  local s = D.lu_solve(F, {2, 3})
  check("permutacao [[0,1],[1,0]]", s.ok and s.x[1] == 3 and s.x[2] == 2, s.message)
  local F1 = D.lu_factor({{4}})
  local s1 = D.lu_solve(F1, {2})
  check("n=1", s1.ok and s1.x[1] == 0.5 and F1.rcond == 1)
end

-- 1b. Gauss tem o mesmo diagnostico da LU (rcond, illcond, refinamento)
do
  local H, b = hilbert(10), {}
  for i = 1, 10 do local s = 0; for j = 1, 10 do s = s + H[i][j] end; b[i] = s end
  local g = D.gauss(H, b)
  local F = D.lu_factor(H)
  local l = D.lu_solve(F, b)
  check("Gauss calcula rcond", g.rcond and g.rcond == F.rcond, g.rcond)
  check("Gauss refina como a LU", g.refine_steps == l.refine_steps and errinf(g.x, l.x) == 0)
  local goff = D.gauss(H, b, {refine = "off"})
  check("Gauss refine=off nao refina", goff.refine_steps == 0)
  local H13, b13 = hilbert(12), {}
  for i = 1, 12 do b13[i] = 1 end
  local g13 = D.gauss(H13, b13)
  check("Gauss avisa illcond", g13.code == "illcond" and g13.x ~= nil, g13.code .. " rcond=" .. tostring(g13.rcond))
end

-- 2. falhas diagnosticadas
do
  local r = D.gauss({{1, 2}, {2, 4}}, {1, 2})
  check("singular exato (gauss)", not r.ok and r.code == "singular", r.code)
  local F, err = D.lu_factor({{1, 2}, {2, 4}})
  check("singular exato (lu)", F == nil and err.code == "singular")
  local _, e2 = D.lu_factor({{1, 2, 3}, {4, 5, 6}})
  check("nao quadrada", e2.code == "dimension")
  local _, e3 = D.lu_factor({{1, 0 / 0}, {0, 1}})
  check("NaN na entrada", e3.code == "nonfinite")
  local _, e4 = D.lu_factor({{1, 1}, {0, 0}})
  check("linha nula", e4.code == "singular")
  local r5 = D.gauss({{1, 0}, {0, 1}}, {1})
  check("vetor de dimensao errada", r5.code == "dimension")
  local r6 = D.gauss({{1e308, 1e308}, {1e308, -1e308}}, {1e308, 1e308})
  check("extremos de magnitude nao quebram", r6.ok, r6.message)
end

-- 3. Gauss e LU produzem EXATAMENTE os mesmos bits
do
  local equal = true
  for _, n in ipairs({3, 10, 40}) do
    local A = random_matrix(n)
    local b = matvec(A, ones(n))
    local g = D.gauss(A, b)
    local F = D.lu_factor(A)
    local l = D.lu_solve(F, b, {refine = "off"})
    for i = 1, n do if g.x[i] ~= l.x[i] then equal = false end end
  end
  check("Gauss == LU bit a bit (sem refinamento)", equal)
end

-- 4. falso 'singular' por escala de coluna (o limiar absoluto antigo falha aqui)
do
  local A = {{1, 1e-20}, {1, 2e-20}}
  local x = {1.0, 1e20}
  local b = matvec(A, x)
  local g = D.gauss(A, b)
  check("matriz mal escalada em coluna e resolvida", g.ok and abs(g.x[1] - 1) < 1e-12
    and abs(g.x[2] / 1e20 - 1) < 1e-12, g.message)
end

-- 5. varios lados direitos: Gauss multi-coluna == LU reaproveitado
do
  local n = 20
  local A = random_matrix(n)
  local Bs = {}
  for k = 1, 4 do Bs[k] = matvec(A, ones(n)); Bs[k][1] = Bs[k][1] + k end
  -- mesmas condicoes nos dois lados: com refine=auto o resultado dependeria do rcond da matriz
  -- sorteada, e o math.random do Lua da numeros diferentes em cada sistema operacional
  local g = D.gauss(A, Bs, {refine = "off"})
  local F = D.lu_factor(A)
  local many = D.lu_solve_many(F, Bs, {refine = "off"})
  local same = true
  for k = 1, 4 do for i = 1, n do if g.solutions[k][i] ~= many[k].x[i] then same = false end end end
  check("multiplos RHS identicos", same)
end

-- 6. estimativa de rcond vs. valor exato (inversa explicita por resolucoes)
do
  for _, n in ipairs({4, 6, 8}) do
    local A = hilbert(n)
    local F = D.lu_factor(A)
    -- ||A_e||_1 e ||A_e^-1||_1 exatos usando a propria LU (so valida a razao do estimador)
    local inv_norm = 0
    for j = 1, n do
      local e = {}
      for i = 1, n do e[i] = (i == j) and 1.0 or 0.0 end
      -- coluna j de A_e^-1 = Dc^-1... resolve no espaco escalado: usa lu_solve com A original
      -- e converte: A_e^-1 = Dc A^-1 Dr
      local col = D.lu_solve(F, (function() local t = {}; for i = 1, n do t[i] = e[i] * F.dr[i] end; return t end)(),
        {refine = "off"}).x
      local s = 0
      for i = 1, n do s = s + abs(col[i] * F.dc[i]) end
      if s > inv_norm then inv_norm = s end
    end
    local exact = 1 / (F.anorm1 * inv_norm)
    local ratio = F.rcond / exact
    check("rcond Hilbert n=" .. n .. " (razao " .. string.format("%.3g", ratio) .. ")",
      ratio >= 0.1 and ratio <= 1.0 + 1e-8)
  end
end

-- 7. refinamento em sistema mal condicionado com solucao EXATA conhecida:
--    Hilbert escalada por mmc(1..2n-1) tem entradas inteiras exatas; b = A*1 e exato.
do
  local n = 10
  local function gcd(a, b) while b ~= 0 do a, b = b, a % b end; return a end
  local l = 1
  for k = 1, 2 * n - 1 do l = l // gcd(l, k) * k end
  local A = {}
  for i = 1, n do A[i] = {}; for j = 1, n do A[i][j] = (l // (i + j - 1)) + 0.0 end end
  local xt = ones(n)
  local b = matvec(A, xt) -- somas de inteiros < 2^53: exato
  local F = D.lu_factor(A)
  local off = D.lu_solve(F, b, {refine = "off"})
  local on = D.lu_solve(F, b, {refine = "on"})
  local auto = D.lu_solve(F, b)
  local e_off, e_on = errinf(off.x, xt), errinf(on.x, xt)
  print(string.format("  Hilbert10 exata: rcond=%.2e  erro sem refino=%.2e  com refino=%.2e (passos=%d, auto=%d)",
    F.rcond, e_off, e_on, on.refine_steps, auto.refine_steps))
  check("refinamento reduz o erro >= 100x", e_on * 100 <= e_off)
  check("modo auto aciona o refinamento (rcond<1e-3)", auto.refine_steps > 0)
end

-- 8. Dot2 recupera cancelamento que o produto escalar ingenuo perde
do
  local row = {1e16, 1.0, -1e16}
  local x = {1.0, 1.0, 1.0}
  local naive = 0.0 - (row[1] * x[1] + row[2] * x[2] + row[3] * x[3])
  local comp = D.residual_dot2(row, x, 0.0, 3)
  check("Dot2: -(1e16+1-1e16) = -1", comp == -1.0 and naive ~= -1.0, comp)
end

-- 9. fator de crescimento (Wilkinson) e aviso de mal condicionamento
do
  local n = 30
  local W = {}
  for i = 1, n do
    W[i] = {}
    for j = 1, n do
      W[i][j] = (i == j or j == n) and 1.0 or (i > j and -1.0 or 0.0)
    end
  end
  local F = D.lu_factor(W)
  check("crescimento de Wilkinson detectado (2^(n-1))", F.growth > 1e8, F.growth)
  local H = D.lu_factor(hilbert(13))
  local ok13 = (H == nil) or (H.rcond < 1e-15)
  check("Hilbert 13 sinalizado (singular ou rcond < 1e-15)", ok13)
end

-- 10. faixa cinzenta: kappa*u entre ~0,01 e 1 -> code ok com aviso de sensibilidade
do
  local function rhs(A) local b = {} for i = 1, #A do local s = 0 for j = 1, #A do s = s + A[i][j] end b[i] = s end return b end
  local h10 = D.gauss(hilbert(10), rhs(hilbert(10)))
  check("Hilbert 10 sem aviso", h10.code == "ok" and h10.warning == nil, h10.warning)
  local h11 = D.gauss(hilbert(11), rhs(hilbert(11)))
  check("Hilbert 11: ok com aviso", h11.code == "ok" and type(h11.warning) == "string"
    and h11.warning:find("sistema sensível", 1, true) ~= nil, h11.warning)
  local q = D.lu_solve(D.lu_factor({{1, 1}, {1, 1.000000000000001}}), {2, 2.000000000000001})
  check("quase singular (CT-10): ok com aviso de ~40%", q.code == "ok" and q.warning and q.warning:find("40%", 1, true) ~= nil, q.warning)
  local w = D.gauss({{2, 1}, {1, 3}}, {1, 2})
  check("sistema bem condicionado sem aviso", w.warning == nil)
  local h12 = D.gauss(hilbert(12), rhs(hilbert(12)))
  check("illcond nao recebe o aviso de sensibilidade", h12.code ~= "ok" and h12.warning == nil, h12.code)
  check("texto do aviso abaixo de 1%", D.sensitivity_warning(5e-14):find("0.2%", 1, true) ~= nil, D.sensitivity_warning(5e-14))
end

-- 11. Cholesky real (A = L L^T, simetrica definida positiva)
do
  local A = {{4, 1, 0}, {1, 4, 1}, {0, 1, 4}}
  local F = D.cholesky_factor(A)
  local r = D.lu_solve(F, {5, 6, 5})
  check("Cholesky resolve SPD", F and r.code == "ok" and abs(r.x[1] - 1) < 1e-15 and abs(r.x[2] - 1) < 1e-15, r.message)
  local lu = D.lu_solve(D.lu_factor(A), {5, 6, 5})
  check("Cholesky e LU: mesmo rcond na ordem", F.rcond / lu.rcond > 1 / 3 and F.rcond / lu.rcond < 3, F.rcond / lu.rcond)
  check("Cholesky sem trocas nem crescimento", r.swaps == 0 and r.growth == nil)
  local n1 = D.lu_solve(D.cholesky_factor({{9}}), {3})
  check("Cholesky 1x1", n1.code == "ok" and n1.x[1] == 1 / 3 and n1.rcond == 1, n1.rcond)
  local function rhs(H) local b = {} for i = 1, #H do local s = 0 for j = 1, #H do s = s + H[i][j] end b[i] = s end return b end
  local h10 = D.lu_solve(D.cholesky_factor(hilbert(10)), rhs(hilbert(10)))
  local l10 = D.lu_solve(D.lu_factor(hilbert(10)), rhs(hilbert(10)))
  check("Cholesky Hilbert 10 refinado como a LU", h10.refine_steps > 0 and h10.code == "ok"
    and abs(h10.x[1] - l10.x[1]) < 1e-8, h10.refine_steps)
  local h11 = D.lu_solve(D.cholesky_factor(hilbert(11)), rhs(hilbert(11)))
  check("Cholesky Hilbert 11: ok com aviso de sensibilidade", h11.code == "ok" and h11.warning ~= nil, h11.code)
  -- nao SPD
  local _, ns = D.cholesky_factor({{1, 2}, {3, 4}})
  check("nao simetrica -> notspd", ns.code == "notspd" and ns.message:find("simétrica", 1, true), ns.message)
  local _, ind = D.cholesky_factor({{1, 2}, {2, 1}})
  check("indefinida -> notspd com coluna", ind.code == "notspd" and ind.message:find("coluna 2", 1, true), ind.message)
  local _, neg = D.cholesky_factor({{-1, 0}, {0, 1}})
  check("diagonal negativa -> notspd", neg.code == "notspd" and neg.message:find("linha 1", 1, true), neg.message)
  local _, sing = D.cholesky_factor({{1, 1}, {1, 1}})
  check("singular semidefinida -> notspd", sing.code == "notspd", sing.code)
  -- equilibrio simetrico: escalas extremas
  -- A = D [[4,2],[2,3]] D com D = diag(2^500, 1); x = (2^-500, 1) e b exatos em double
  local p = 2.0 ^ 500
  local E = {{4 * p * p, 2 * p}, {2 * p, 3}}
  local eq = D.lu_solve(D.cholesky_factor(E), {6 * p, 5})
  check("equilibrio simetrico em escalas extremas", eq.code == "ok" and abs(eq.x[1] * p - 1) < 1e-15
    and abs(eq.x[2] - 1) < 1e-15 and eq.rcond > 0.1, eq.rcond)
  local Fn = D.cholesky_factor(E, {equilibrate = "none"})
  check("sem equilibrio o rcond despenca", Fn == nil or Fn.rcond < 1e-100, Fn and Fn.rcond)
end

-- 12. determinante, classificacao pelo posto e inversa
do
  local function det(A) return D.determinant(D.lu_factor(A)) end
  check("det 2x2 com troca de linhas", det({{1, 2}, {3, 4}}) == -2, det({{1, 2}, {3, 4}}))
  check("det identidade e triangular", det({{1, 0}, {0, 1}}) == 1 and det({{2, 5, 1}, {0, 3, 7}, {0, 0, 4}}) == 24)
  check("det do Cholesky = det da LU", abs(D.determinant(D.cholesky_factor({{4, 1}, {1, 3}})) - 11) < 1e-14)
  local d, l10, sg = det({{1e200, 0}, {0, -1e200}})
  check("det fora da faixa: nil, log10 e sinal", d == nil and abs(l10 - 400) < 1e-9 and sg == -1, l10)
  local t = det({{1e-200, 0}, {0, 1e-200}})
  check("det abaixo da faixa nao vira zero em silencio", t == nil, t)

  local function cls(A, b) return D.classify(A, b) end
  local c = cls({{1, 2}, {2, 4}}, {3, 6})
  check("inteiros: indeterminado exato", c.class == "indeterminado" and c.rank == 1 and c.rank_aug == 1
    and c.free == 1 and c.exact and c.det == 0)
  c = cls({{1, 2}, {2, 4}}, {3, 7})
  check("inteiros: impossivel exato", c.class == "impossível" and c.rank == 1 and c.rank_aug == 2 and c.exact)
  c = cls({{1, 2}, {3, 4}}, {5, 11})
  check("inteiros: determinado com det exato", c.class == "determinado" and c.det == -2 and c.exact)
  c = cls({{0.5, 1}, {1, 2}}, {1.5, 3})
  check("nao inteiros: indeterminado numerico", c.class == "indeterminado" and not c.exact and c.rank == 1)
  c = cls({{0.5, 1}, {1, 2}}, {1.5, 3.1})
  check("nao inteiros: impossivel numerico", c.class == "impossível" and not c.exact and c.rank_aug == 2)
  c = cls({{0, 0}, {0, 0}}, {0, 0})
  check("matriz nula com b nulo: 2 variaveis livres", c.class == "indeterminado" and c.rank == 0 and c.free == 2)
  c = cls({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}, nil)
  check("so o posto de A (b = nil)", c.rank == 2 and c.class == nil and c.rank_aug == nil)
  -- posto 3 de um 5x5 inteiro (B C, B 5x3, C 3x5)
  local B = {{1, 2, 0}, {0, 1, 3}, {2, 0, 1}, {1, 1, 1}, {3, -1, 2}}
  local Cm = {{1, 0, 2, 1, -1}, {0, 1, 1, 2, 0}, {1, 1, 0, 0, 1}}
  local A5 = {}
  for i = 1, 5 do A5[i] = {} for j = 1, 5 do local s = 0 for k = 1, 3 do s = s + B[i][k] * Cm[k][j] end A5[i][j] = s end end
  check("posto exato 3 em 5x5", cls(A5, nil).rank == 3 and cls(A5, nil).exact)
  local A5s = {}
  for i = 1, 5 do A5s[i] = {} for j = 1, 5 do A5s[i][j] = A5[i][j] / 3 end end
  check("posto numerico 3 no mesmo 5x5 dividido por 3", cls(A5s, nil).rank == 3 and not cls(A5s, nil).exact)
  -- inteiros grandes: Bareiss estouraria 2^53 -> posto numerico
  local G = {{2 ^ 40, 1}, {1, 2 ^ 40}}
  local g = cls(G, {1, 1})
  check("inteiros grandes caem no posto numerico", not g.exact and g.class == "determinado", tostring(g.exact))
  check("exact_max limita o caminho exato", not D.classify({{1, 2}, {3, 4}}, nil, {exact_max = 1}).exact)
  check("texto da classificacao", D.classification_text(cls({{1, 2}, {2, 4}}, {3, 7}), 2)
    == "sistema impossível (posto de A = 1 < posto de [A|b] = 2)")

  local F = D.lu_factor({{4, 7}, {2, 6}})
  local inv = D.inverse(F)
  check("inversa 2x2", inv.code == "ok" and abs(inv.inverse[1][1] - 0.6) < 1e-15 and abs(inv.inverse[1][2] + 0.7) < 1e-15
    and abs(inv.inverse[2][1] + 0.2) < 1e-15 and abs(inv.inverse[2][2] - 0.4) < 1e-15)
  local H = hilbert(8)
  local Hi = D.inverse(D.lu_factor(H)).inverse
  local e = 0
  for i = 1, 8 do for j = 1, 8 do
    local s = 0 for k = 1, 8 do s = s + H[i][k] * Hi[k][j] end
    e = math.max(e, abs(s - (i == j and 1 or 0)))
  end end
  check("inversa de Hilbert 8: H H^-1 ~ I", e < 1e-6, e)
  local Ci = D.inverse(D.cholesky_factor({{4, 1}, {1, 3}})).inverse
  check("inversa pelo fator de Cholesky", abs(Ci[1][1] - 3 / 11) < 1e-15 and abs(Ci[1][2] + 1 / 11) < 1e-15)
end

print(string.format("\n%d passaram, %d falharam", passed, failed))
os.exit(failed == 0 and 0 or 1)
