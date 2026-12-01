-- Uso (na raiz do repositorio): texlua tests/unit/test_expressions.lua
-- Parser de expressoes, aritmetica complexa, bissecao, Newton complexo, derivada automatica
-- e forma polar na entrada. Os sistemas complexos estao em test_complex_systems.lua.
package.path = "./src/lua/?.lua;./?.lua;" .. package.path
local E = require("luanumsolve_expressions")
local X = require("luanumsolve_complex")
local api = require("luanumsolve_bridge")

local passed, failed = 0, 0
local function check(name, cond, detail)
  if cond then passed = passed + 1
  else failed = failed + 1; print("FALHOU: " .. name .. (detail and (" -> " .. tostring(detail)) or "")) end
end
local function close(a, b, tol) return math.abs(a - b) <= (tol or 1e-12) * math.max(1, math.abs(b)) end
local function real(text, x) return E.expression(text, false, x ~= nil, false)(x) end
local function cplx(text) return E.constant(text, true) end
local function fails(f, pattern)
  local ok, err = pcall(f)
  local msg = type(err) == "table" and err.message or tostring(err)
  return not ok and (pattern == nil or msg:find(pattern, 1, true) ~= nil), msg
end

-- 1. parser real: precedencia, associatividade, unarios, multiplicacao implicita
do
  check("precedencia", real("1+2*3") == 7)
  check("parenteses", real("(1+2)*3") == 9)
  check("^ associativo a direita", real("2^3^2") == 512)
  check("-2^2 = -4", real("-2^2") == -4)
  check("2^-1", real("2^-1") == 0.5)
  check("subtracao a esquerda", real("10-3-2") == 5)
  check("divisao a esquerda", real("8/4/2") == 1)
  check("implicita 2x", real("2x", 3) == 6)
  check("implicita 2pi", close(real("2pi"), 2 * math.pi))
  check("implicita 3(x+1)", real("3(x+1)", 2) == 9)
  check("implicita (x+1)x", real("(x+1)x", 2) == 6)
  check("implicita 2sin(x)", close(real("2sin(x)", 1), 2 * math.sin(1)))
  check("notacao cientifica", real("1.5e-3*2") == 3e-3)
  check("funcoes", close(real("sqrt(16)+exp(0)+log(e)"), 6))
  check("tanh pequeno", close(real("tanh(1e-8)"), 1e-8))
end

-- 2. parser: erros de entrada
do
  check("vazia", fails(function() real("") end, "vazia"))
  check("caractere proibido", fails(function() real("2$3") end, "Caractere"))
  check("nome desconhecido", fails(function() real("foo(1)") end, "Nome"))
  check("parentese aberto", fails(function() real("(1+2") end, "Sintaxe"))
  check("operando ausente", fails(function() real("1+*2") end, "Operando"))
  check("aninhamento", fails(function() real(string.rep("(", 70) .. "1" .. string.rep(")", 70)) end, "aninhada"))
  check("tokens demais", fails(function() real(string.rep("1+", 300) .. "1") end, "512"))
  check("divisao por zero", fails(function() real("1/0") end, "Divisão"))
  check("dominio real", fails(function() real("sqrt(-1)") end, "domínio"))
  check("variavel nao permitida em constante", fails(function() E.constant("x+1", false) end, "Nome"))
  check("polo de tan", fails(function() real("tan(pi/2)") end, "Polo"))
end

-- 3. aritmetica complexa
do
  local z = cplx("(1+2i)*(3-i)")
  check("produto complexo", z.real == 5 and z.imaginary == 5)
  local q = cplx("(1+2i)/(3-4i)")
  check("divisao complexa", close(q.real, -0.2) and close(q.imaginary, 0.4))
  local big = X.div(X.complex(1e300, 1e300), X.complex(1e300, 1e300))
  check("divisao com escala nao estoura", close(big.real, 1) and close(big.imaginary, 0, 1e-15))
  local s = cplx("sqrt(-4)")
  check("sqrt(-4) = 2i", s.real == 0 and s.imaginary == 2)
  local s2 = cplx("sqrt(-4-0.000001i)")
  check("ramo de sqrt abaixo do corte", s2.imaginary < 0)
  local p = cplx("i^2")
  check("i^2 = -1", p.real == -1 and p.imaginary == 0)
  local m = cplx("abs(3+4i)")
  check("abs complexo", m.real == 5)
  local c = cplx("conj(2-3i)")
  check("conj", c.real == 2 and c.imaginary == 3)
  local l = cplx("exp(i*pi)")
  check("exp(i pi) = -1", close(l.real, -1) and math.abs(l.imaginary) < 1e-15)
  check("log(0) recusa", fails(function() cplx("log(0)") end, "Logaritmo"))
end

-- 4. bissecao e Newton pela API: solucao e codigos
local OPTS = {warnings = "false"}
do
  local r = api.compute_real_equation("b1", "x^2=2", "0", "2", "", "", OPTS)
  check("bissecao converge", r.converged and close(r.solution[1], math.sqrt(2), 1e-9))
  check("bissecao code ok", r.code == "ok", r.code)
  local r2 = api.compute_real_equation("b2", "x^2-2", "0", "2", "1e-14", "5", OPTS)
  check("bissecao code limit", r2.code == "limit" and not r2.converged, r2.code)
  local r3 = api.compute_real_equation("b3", "x^2+1", "0", "2", "", "", OPTS)
  check("sem mudanca de sinal -> input", r3.code == "input", r3.code)
  local r4 = api.compute_real_equation("b4", "x", "1", "0", "", "", OPTS)
  check("intervalo invertido -> input", r4.code == "input", r4.code)
  local r5 = api.compute_real_equation("b5", "1/(x^2-2)", "1", "2", "1e-300", "2000", OPTS)
  check("polo -> stagnated", r5.code == "stagnated" and not r5.converged, r5.code .. " " .. tostring(r5.status))
  local r5b = api.compute_real_equation("b5b", "1/(x-0.3)", "0", "1", "1e-300", "2000", OPTS)
  check("polo atingido exatamente -> nonfinite", r5b.code == "nonfinite", r5b.code)
  local r6 = api.compute_real_equation("b6", "x^2=", "0", "2", "", "", OPTS)
  check("sintaxe -> input", r6.code == "input", r6.code)
  local r7 = api.compute_real_equation("b7", "x-1", "0", "2", "", "", OPTS)
  check("raiz no ponto medio exato", r7.code == "ok" and r7.solution[1] == 1, r7.code)

  local n = api.compute_complex_equation("n1", "z^2+1", "2z", "1+i", "", "", OPTS)
  check("Newton converge para i", n.code == "ok" and close(n.solution[1].imaginary, 1), n.code)
  local n2 = api.compute_complex_equation("n2", "z^2+1", "2z", "0", "", "", OPTS)
  check("derivada nula -> singular", n2.code == "singular", n2.code)
  local n3 = api.compute_complex_equation("n3", "z^2+1", "2z", "1+i", "1e-30", "2", OPTS)
  check("Newton code limit", n3.code == "limit", n3.code)
  local n4 = api.compute_complex_equation("n4", "exp(z)", "exp(z)", "0", "", "50", OPTS)
  check("Newton sem raiz -> limit", n4.code == "limit", n4.code)
end

-- forma polar na entrada: ∠ (graus), ° (graus -> radianos), deg, cis
do
  local function z(t) return E.constant(t, true) end
  local function near(a, re, im) return close(a.real, re, 1e-14) and close(a.imaginary, im, 1e-14) end
  local s3 = math.sqrt(3)
  check("10∠30", near(z("10∠30"), 5 * s3, 5))
  check("10∠30° = 10∠30", near(z("10∠30°"), 5 * s3, 5))
  check("cis(30deg) e cis(pi/6)", near(z("10*cis(30deg)"), 5 * s3, 5) and near(z("10*cis(pi/6)"), 5 * s3, 5))
  check("angulo negativo", near(z("10∠-30"), 5 * s3, -5))
  check("precedencia: 2+3∠90 = 2+3i", near(z("2+3∠90"), 2, 3))
  check("angulo em expressao", near(z("4∠(60+30)"), 0, 4))
  check("modulo em expressao", near(z("(1+1)∠0"), 2, 0))
  check("produto de polares soma angulos", near(z("(2∠30)*(3∠60)"), 0, 6))
  check("° fora do ∠ converte para radianos (real)", close(real("sin(30°)"), 0.5, 1e-15))
  check("deg (real)", close(real("cos(60deg)"), 0.5, 1e-15))
  check("∠ recusado em expressao real", fails(function() real("3∠30") end, "complexos"))
  check("∠ sem angulo", fails(function() z("3∠") end, "Operando"))
end

-- derivada automatica (E.dual) contra formulas fechadas
do
  local function c(a, b) return X.complex(a, b or 0) end
  local function cnear(a, b, tol)
    return X.magnitude(X.sub(a, b)) <= (tol or 1e-14) * math.max(1, X.magnitude(b))
  end
  local z = c(0.7, 0.4)
  local function d(text) local _, dv = E.dual(text, true, true)(z) return dv end
  check("d/dz z^3 = 3z^2", cnear(d("z^3"), X.mul(c(3), X.mul(z, z))))
  check("d/dz exp(z) = exp(z)", cnear(d("exp(z)"), X.exp(z)))
  check("d/dz sin(z) = cos(z)", cnear(d("sin(z)"), X.complex_functions.cos(z)))
  check("d/dz log(z) = 1/z", cnear(d("log(z)"), X.div(c(1), z)))
  check("d/dz sqrt(z) = 1/(2 sqrt z)", cnear(d("sqrt(z)"), X.div(c(1), X.mul(c(2), X.sqrt(z)))))
  check("regra do quociente: d/dz 1/(z^2+1)", cnear(d("1/(z^2+1)"),
    X.div(X.neg(X.mul(c(2), z)), X.pow(X.add(X.mul(z, z), c(1)), c(2)))))
  check("regra da cadeia: d/dz exp(z^2) = 2z exp(z^2)", cnear(d("exp(z^2)"), X.mul(X.mul(c(2), z), X.exp(X.mul(z, z)))))
  check("expoente variavel: d/dz 2^z = 2^z log 2", cnear(d("2^z"), X.mul(X.pow(c(2), z), c(math.log(2)))))
  check("equacao: d/dz (z^2 = 4) = 2z", cnear(d("z^2 = 4"), X.mul(c(2), z)))
  check("cis: d/dz cis(z) = i cis(z)", cnear(d("cis(z)"), X.mul(c(0, 1), X.complex_functions.cis(z))))
  check("forma polar: d/dz (3∠z) = 3 i (pi/180) e^{i z pi/180}", cnear(d("3∠z"),
    X.mul(c(0, 3 * math.pi / 180), X.exp(X.mul(c(0, math.pi / 180), z)))))
  check("constante: derivada nula", cnear(d("5+2i"), c(0)))
  local v = E.dual("z^3 - 2z + 5", true, false)(z)
  check("valor do dual = valor da expressao", cnear(v, E.expression("z^3 - 2z + 5", true, true, false)(z), 0))
  -- modo real
  local function dr(text, x) local _, dv = E.dual(text, false, true)(x) return dv end
  check("real: d/dx x^x = x^x (log x + 1)", close(dr("x^x", 1.5), 1.5 ^ 1.5 * (math.log(1.5) + 1), 1e-14))
  check("real: d/dx asin(x) = 1/sqrt(1-x^2)", close(dr("asin(x)", 0.3), 1 / math.sqrt(1 - 0.09), 1e-15))
  check("real: d/dx abs(x-2) = -1 em x = 1", dr("abs(x-2)", 1) == -1)
  check("real: d/dx sin(x°) = cos(x°) pi/180", close(dr("sin(x°)", 30), math.cos(math.pi / 6) * math.pi / 180, 1e-14))
  check("real: abs em 0 sem derivada", fails(function() dr("abs(x)", 0) end, ""))
  -- funcoes nao holomorfas recusadas antes do calculo
  for _, f in ipairs({"abs(z)", "re(z)+1", "im(z)", "z*conj(z)"}) do
    check("nao holomorfa recusada: " .. f, fails(function() E.dual(f, true, false) end, "não é derivável"))
  end
end

-- Newton com derivada automatica pela ponte
do
  local o = {warnings = "false"}
  for _, z0 in ipairs({"1+i", "-1+i", "-1-i"}) do
    local man = api.compute_complex_equation("nm", "z^3-1", "3z^2", z0, "", "", o)
    local aut = api.compute_complex_equation("na", "z^3-1", "", z0, "", "", o)
    check("Newton automatico = manual a partir de " .. z0, aut.code == "ok" and aut.iterations == man.iterations
      and X.magnitude(X.sub(aut.solution[1], man.solution[1])) < 1e-15, aut.iterations .. "/" .. man.iterations)
  end
  local r = api.compute_complex_equation("nl", "exp(z) = 2+i", "", "1", "", "", o)
  check("exp(z) = 2+i: raiz log(2+i)", r.code == "ok" and X.magnitude(X.sub(r.solution[1], X.log(X.complex(2, 1)))) < 1e-14)
  check("nome do metodo indica derivada automatica", r.method == "Newton complexo (derivada automática)", r.method)
  local bad = api.compute_complex_equation("nb", "abs(z)-1", "", "1", "", "", o)
  check("funcao nao holomorfa -> input", bad.code == "input" and bad.status:find("Informe f'(z)", 1, true), bad.status)
end

-- Newton: platô de underflow não é raiz (antes, exp(z) "convergia" em z ~ -746)
do
  local o = {warnings = "false"}
  local r = api.compute_complex_equation("uf1", "exp(z)", "exp(z)", "0", "", "", o)
  check("exp(z) a partir de 0: diverged, sem raiz", r.code == "diverged" and r.solution == nil
    and r.status:find("underflow", 1, true), r.code .. " " .. tostring(r.status))
  local r0 = api.compute_complex_equation("uf2", "exp(z)", "", "-800", "", "", o)
  check("exp(z) a partir de -800: diverged na estimativa inicial", r0.code == "diverged" and r0.iterations == 0, r0.code)
  local g = api.compute_complex_equation("uf3", "exp(-z^2)", "", "1", "", "", o)
  check("exp(-z^2) sem raiz: diverged", g.code == "diverged", g.code)
  local m0 = api.compute_complex_equation("uf4", "z^2", "2z", "0", "", "", o)
  check("raiz multipla exata (z^2 em 0) continua aceita", m0.code == "ok" and m0.iterations == 0, m0.code)
  local m1 = api.compute_complex_equation("uf5", "z^3", "", "1+i", "", "", o)
  check("raiz multipla por iteracao continua aceita", m1.code == "ok", m1.code)
  local e1 = api.compute_complex_equation("uf6", "exp(z) - 1", "", "2", "", "", o)
  check("exp(z) = 1: raiz 0 aceita", e1.code == "ok" and X.magnitude(e1.solution[1]) < 1e-14, e1.code)
end

print(string.format("\n%d passaram, %d falharam", passed, failed))
os.exit(failed == 0 and 0 or 1)
