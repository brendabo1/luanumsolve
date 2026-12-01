-- Uso (na raiz do repositorio): texlua tests/unit/test_bridge.lua
-- Testa a camada de publicacao (sem TeX real): valores crus para encadeamento,
-- limpeza de componentes antigos e recusa de \calcSolutionValue indisponivel.
package.path = "./src/lua/?.lua;./?.lua;" .. package.path

local printed = {}
tex = {sprint = function(a, b) printed[#printed + 1] = b or a end} -- captura o que iria para o TeX
local api = require("luanumsolve_bridge")
local C = require("luanumsolve_utils")
local E = require("luanumsolve_expressions")
local Q = require("luanumsolve_equations")

local passed, failed = 0, 0
local function check(name, cond, detail)
  if cond then passed = passed + 1
  else failed = failed + 1; print("FALHOU: " .. name .. (detail and (" -> " .. tostring(detail)) or "")) end
end

local OPTS = {warnings = "false"}
local function output() return table.concat(printed) end
local function macro(id, field) -- corpo de \lns@result@id@field no ultimo publish, ou nil
  local text = output()
  local body
  for b in text:gmatch("\\csname lns@result@" .. id:gsub("%p", "%%%0") .. "@" .. field .. "\\endcsname{([^}]*)}") do body = b end
  return body
end
local function undefined(id, field)
  return output():find("\\let\\csname lns@result@" .. id .. "@" .. field .. "\\endcsname\\lns@undefined", 1, true) ~= nil
end

-- 1. raw: ida e volta exata
do
  for _, v in ipairs({0.8, 1 / 3, -2.5e-17, 1e300, -0.0, 123456789012345678.0}) do
    local t = api.raw(v)
    check("raw ida e volta " .. tostring(v), C.parse_number(t) == v, t)
  end
  check("raw nao finito", api.raw(0 / 0) == nil and api.raw(math.huge) == nil)
  local z = {real = 1 / 3, imaginary = -2.5e-17}
  local t = api.raw(z)
  local back = E.constant(t, true)
  check("raw complexo ida e volta", back.real == z.real and back.imaginary == z.imaginary, t)
  check("raw complexo com parte imaginaria nula vira real", api.raw({real = 2, imaginary = 0}) == "2")
end

-- 2. publicacao de Sol<i>, Re, Im e Size
do
  printed = {}
  api.compute("m", "LU", "2,1;1,3", "3,5", "", "", "", OPTS)
  local x1 = macro("m", "Sol1")
  check("Sol1 publicado cru", x1 and C.parse_number(x1) == api.results.m.solution[1], x1)
  check("Sol1Re = Sol1", macro("m", "Sol1Re") == x1)
  check("Sol1Im = 0", macro("m", "Sol1Im") == "0")
  check("Size = 2", macro("m", "Size") == "2")
  -- forma entre parenteses (<campo>@P) so para negativos e complexos
  check("positivo sem @P", macro("m", "Sol1@P") == nil and undefined("m", "Sol1@P"))
  printed = {}
  api.compute("mn", "LU", "1,0;0,1", "-2.5,3", "", "", "", OPTS)
  check("negativo com @P", macro("mn", "Sol1@P") == "(-2.5)", macro("mn", "Sol1@P"))
  check("negativo: cru sem parenteses", macro("mn", "Sol1") == "-2.5")
  printed = {}
  api.compute_complex_system("mz", "Gauss", "1", "0.5-2i", "", "", "", OPTS)
  check("complexo com @P", macro("mz", "Sol1@P") == "(0.5-2i)", macro("mz", "Sol1@P"))
  check("parte imaginaria negativa com @P", macro("mz", "Sol1Im@P") == "(-2)")
  check("modulo positivo sem @P", macro("mz", "Sol1Abs@P") == nil)
  -- republicar com valor positivo apaga o @P antigo
  printed = {}
  api.compute("mn", "LU", "1,0;0,1", "2.5,3", "", "", "", OPTS)
  check("@P antigo apagado", undefined("mn", "Sol1@P"))
  check("needs_parentheses", require("luanumsolve_output").needs_parentheses("-1")
    and require("luanumsolve_output").needs_parentheses("1+2i")
    and not require("luanumsolve_output").needs_parentheses("1e-05"))
  printed = {}
  api.compute("m", "LU", "2,1;1,3", "3,5", "", "", "", OPTS) -- a secao 3 usa esta publicacao
end

-- 3. encadeamento: x1 de m como coeficiente de outro sistema, sem perda
do
  local x1 = macro("m", "Sol1")
  api.compute("ch", "Gauss", x1 .. ",1;1,1", "1,2", "", "", "", OPTS)
  local r = api.results.ch
  check("encadeamento resolve", r.code == "ok", r.status)
  local a = api.results.m.solution[1] -- 0.8: solucao exata de [a 1;1 1] x = [1;2] e x1 = -1/(a-1)
  check("encadeamento sem perda", r.solution and math.abs(r.solution[1] - (-1 / (a - 1))) < 1e-14)
end

-- 4. republicar com menos componentes limpa os antigos; falha limpa todos
do
  printed = {}
  api.compute("v", "LU", "1,0,0;0,1,0;0,0,1", "1,2,3", "", "", "", OPTS)
  check("3 componentes", macro("v", "Size") == "3")
  printed = {}
  api.compute("v", "LU", "1,0;0,1", "1,2", "", "", "", OPTS)
  check("sobra Sol3 removida", undefined("v", "Sol3") and undefined("v", "Sol3Re") and undefined("v", "Sol3Im"))
  check("Sol2 mantido", macro("v", "Sol2") == "2")
  printed = {}
  api.compute("v", "LU", "1,2;2,4", "1,2", "", "", "", OPTS)
  check("falha limpa todos", undefined("v", "Sol1") and undefined("v", "Sol2") and macro("v", "Size") == "0")
end

-- 5. \calcSolutionValue indisponivel dentro de outro calculo: erro de entrada citando a origem
do
  local na = "\\lns@na {v}{1}" -- o que \detokenize produz
  local r = api.compute("d", "LU", na .. ",1;1,1", "1,2", "", "", "", OPTS)
  check("indisponivel -> input", r.code == "input", r.code)
  check("mensagem cita origem e motivo", r.status:find("'v'", 1, true) and r.status:find("pivô", 1, true), r.status)
  local r2 = api.compute("d2", "LU", "1,0;0,1", "\\lns@na {nada}{1},2", "", "", "", OPTS)
  check("calculo inexistente", r2.code == "input" and r2.status:find("não registrado", 1, true), r2.status)
  local r3 = api.compute("d3", "LU", "1,0;0,1", "\\lns@na {m}{7},2", "", "", "", OPTS)
  check("indice fora do intervalo", r3.status:find("1..2", 1, true), r3.status)
  local r4 = api.compute_real_equation("d4", "x^2-2", "0", "\\lns@na {v}{1}", "", "", OPTS)
  check("equacao tambem recusa", r4.code == "input", r4.code)
  local r5 = api.compute("d5", "jacobi", "4,1;2,5", "1,2", "", "", "", {warnings = "false", x0 = "\\lns@na {v}{1},0"})
  check("chute inicial tambem recusa", r5.code == "input", r5.code)
  check("falha nao publica Sol", api.results.d.solution == nil)
end

-- 6. raiz de equacao e sistema complexo tambem publicam
do
  printed = {}
  api.compute_real_equation("r", "x^2=2", "0", "2", "", "", OPTS)
  local t = macro("r", "Sol1")
  check("raiz publicada", t and C.parse_number(t) == api.results.r.solution[1], t)
  printed = {}
  api.compute_complex_system("c", "LU", "4+i,1;1,5-i", "5+i,6-i", "", "", "", OPTS)
  local s = macro("c", "Sol1")
  local back = s and E.constant(s, true)
  check("complexo publicado como a+bi", back and back.real == api.results.c.solution[1].real
    and back.imaginary == api.results.c.solution[1].imaginary, s)
  check("parte imaginaria separada", C.parse_number(macro("c", "Sol1Im")) == api.results.c.solution[1].imaginary)
end

-- 7. codigos: so valores da lista unica, em todos os caminhos
do
  local r = api.compute("k1", "LU", "1,0;0,1", "1,1", "", "-1", "", OPTS)
  check("opcao invalida -> input", r.code == "input", r.code)
  local r2 = api.compute("k2", "qr", "1,0;0,1", "1,1", "", "", "", OPTS)
  check("metodo desconhecido -> input", r2.code == "input" and r2.status:find("Método"), r2.code)
  api.clear_result("k2")
  check("clear_result remove o resultado", api.results.k2 == nil)
  local bogus = api.compute("k3", "LU", "1,0;0,1", "1,1", "", "", "", OPTS)
  check("caso normal ok", bogus.code == "ok")
  local seen = {}
  for id, res in pairs(api.results) do
    if not C.CODES[res.code] then seen[#seen + 1] = id .. "=" .. tostring(res.code) end
  end
  check("todos os resultados publicados usam codigos da lista", #seen == 0, table.concat(seen, ", "))
  -- erro interno (texto com posicao) continua sendo `error`, nao `input`
  local saved = Q.bisection
  Q.bisection = function() error("falha simulada") end
  local r4 = api.compute_real_equation("k4", "x", "0", "1", "", "", OPTS)
  Q.bisection = saved
  check("bug interno -> error + Erro interno", r4.code == "error" and r4.status:find("Erro interno", 1, true), r4.status)
end

-- 8. separadores e mensagens de leitura (real, esparso e complexo)
do
  local r = api.compute("s1", "LU", "2,1;1,3;", "3,5", "", "", "", OPTS)
  check("';' final aceito", r.code == "ok", r.status)
  local r1b = api.compute("s1b", "LU", " 2,1 ; 1,3 ;  ", "3,5", "", "", "", OPTS)
  check("';' final com espacos aceito", r1b.code == "ok", r1b.status)
  local r2 = api.compute("s2", "LU", "2,1;;1,3", "3,5", "", "", "", OPTS)
  check("linha vazia no meio", r2.code == "input" and r2.status:find("Linha 2", 1, true)
    and r2.status:find("vazia", 1, true), r2.status)
  local r3 = api.compute("s3", "LU", "2,1;;", "3,5", "", "", "", OPTS)
  check("so um ';' final e aceito", r3.code == "input", r3.status)
  local r4 = api.compute("s4", "LU", "1,2;3", "1,2", "", "", "", OPTS)
  check("linha curta -> dimension com contagem", r4.code == "dimension"
    and r4.status:find("Linha 2 tem 1 elemento; esperado 2", 1, true), r4.status)
  local r5 = api.compute("s5", "LU", "1,0;0,1", "1", "", "", "", OPTS)
  check("vetor curto -> dimension", r5.code == "dimension"
    and r5.status:find("Vetor do lado direito tem 1 elemento; esperado 2", 1, true), r5.status)
  local r6 = api.compute("s6", "LU", "1,0;0,abc", "1,2", "", "", "", OPTS)
  check("campo invalido indica posicao", r6.code == "input" and r6.status:find("linha 2, coluna 2", 1, true)
    and r6.status:find("'abc'", 1, true), r6.status)
  local r7 = api.compute("s7", "LU", "1,0;0,1", "1,2", "1,x", "", "", OPTS)
  check("referencia invalida", r7.code == "input" and r7.status:find("referência", 1, true), r7.status)
  api.prepare("sp", "1,1,2;2,2,2;", "2,2", "", OPTS, "2")
  local r8 = api.compute_prepared("s8", "jacobi", "sp", "", "", OPTS)
  check("esparso com ';' final", r8.code == "ok", r8.status)
  api.prepare("sp2", "1,1,2;;2,2,2", "2,2", "", OPTS, "2")
  local r9 = api.compute_prepared("s9", "jacobi", "sp2", "", "", OPTS)
  check("esparso com tripla vazia", r9.code == "input" and r9.status:find("Tripla 2", 1, true), r9.status)
  local c1 = api.compute_complex_system("s10", "LU", "2,1;1,3;", "3,5", "", "", "", OPTS)
  check("complexo com ';' final", c1.code == "ok", c1.status)
  local c2 = api.compute_complex_system("s11", "LU", "1,2;3", "1,2", "", "", "", OPTS)
  check("complexo linha curta", c2.code == "dimension" and c2.status:find("Linha 2 tem 1", 1, true), c2.status)
  local c3 = api.compute_complex_system("s12", "LU", "1,2;;3,4", "1,2", "", "", "", OPTS)
  check("complexo linha vazia", c3.code == "input" and c3.status:find("vazia", 1, true), c3.status)
end

-- 9. zero-threshold: corta ruido so na exibicao
do
  -- solucao exata real (1/3, 1/7); o arredondamento deixa ~1e-17 na parte imaginaria
  api.compute_complex_system("z1", "LU", "1+2i,3;1,1-i", "(1+2i)/3+3/7,1/3+(1-i)/7", "", "", "", OPTS)
  local s = api.results.z1.solution
  check("ha ruido na parte imaginaria crua", s[1].imaginary ~= 0, s[1].imaginary)
  local shown = api.get_solution("z1", "list", "8", "")
  check("exibicao padrao sem ruido", shown == "x_{1}=0.33333333,\\quad x_{2}=0.14285714", shown)
  local raw_shown = api.get_solution("z1", "list", "8", "0")
  check("zero-threshold=0 mostra o ruido", raw_shown:find("\\mathrm{i}", 1, true) ~= nil, raw_shown)
  check("valor cru intocado", api.results.z1.solution[1].imaginary == s[1].imaginary)
  check("componente: parte imaginaria exibida 0", api.get_component("z1", "1", "8", "im", "") == "0")
  check("relativo a norma: valor pequeno legitimo preservado",
    api.get_solution("s1", "list", "8", "") == "x_{1}=0.8,\\quad x_{2}=1.4")
  local v = api.for_display({1e-20, 1e-6}, 1e-14)
  check("corte relativo ao maior componente", v[1] == 0 and v[2] == 1e-6)
  local v2 = api.for_display({1e-20}, 1e-14)
  check("componente unico nao some", v2[1] == 1e-20)
  check("sem -0 na exibicao", api.get_solution("b-zero", "matrix", "8", "") ~= "-0")
  check("solucao escalar exibida sem vetor", not api.get_solution("b-zero", "matrix", "8", ""):find("pmatrix", 1, true))
  api.compute("negz", "LU", "1,0;0,1", "1,-0.0", "", "", "", OPTS)
  check("-0 exibido como 0", api.get_solution("negz", "list", "8", "") == "x_{1}=1,\\quad x_{2}=0")
  local bad = api.get_solution("s1", "list", "8", "abc")
  check("zero-threshold invalido usa o padrao", bad == "x_{1}=0.8,\\quad x_{2}=1.4", bad)
end

-- aviso de sensibilidade: vai para o log com o identificador e respeita warnings=false
do
  local logged = {}
  texio = {write_nl = function(_, m) logged[#logged + 1] = m end}
  local r = api.compute("sens", "Gauss", "1,1;1,1.000000000000001", "2,2.000000000000001", "", "", "", {})
  check("quase singular: code ok com aviso no resultado", r.code == "ok" and r.warning ~= nil, r.code)
  local text = table.concat(logged, "\n")
  check("aviso de sensibilidade no log com o id", text:find("sens: sistema sensível", 1, true) ~= nil, text)
  logged = {}
  api.compute("sens2", "LU", "1,1;1,1.000000000000001", "2,2.000000000000001", "", "", "", OPTS)
  check("warnings=false silencia o aviso", #logged == 0, table.concat(logged, "\n"))
  logged = {}
  api.compute("calmo", "LU", "2,1;1,3", "1,2", "", "", "", {})
  check("sistema bem condicionado nao avisa", #logged == 0, table.concat(logged, "\n"))
  texio = nil
end

-- entrada e saida separadas da ponte; padroes vem de um so lugar (C.DEFAULTS)
do
  local In = require("luanumsolve_input")
  local O = require("luanumsolve_output")
  local blank = {tolerance = "", limit = "", precision = "", mode = "", omega = "", refine = "", zero = ""}
  local cfg = In.options(blank)
  check("opcoes vazias usam C.DEFAULTS", cfg and cfg.tolerance == C.DEFAULTS.tolerance and cfg.limit == C.DEFAULTS.limit
    and cfg.precision == C.DEFAULTS.precision and cfg.mode == "relative" and cfg.omega == "auto")
  local cfg2 = In.options({tolerance = "1e-6"}, "1e-3", "50")
  check("argumento do comando tem precedencia sobre a opcao", cfg2.tolerance == 1e-3 and cfg2.limit == 50)
  local bad, message = In.options({refine = "talvez"})
  check("opcao invalida -> mensagem", bad == nil and message:find("Refinamento", 1, true), message)
  check("metodo com e sem acento", In.method_name("Eliminação de Gauss") == "Gauss" and In.method_name("fatoracao LU") == "LU"
    and In.method_name("gauss  seidel") == "Gauss-Seidel" and In.method_name("Cholesky") == "Cholesky"
    and In.method_name("qr") == nil)
  local s, err = In.system("2,1;1,3", "3,5", "", In.options({}))
  check("In.system le sistema denso", s and s.n == 2 and s.dense[2][2] == 3 and s.rhs[1] == 3, err)
  local _, err2, dim2, code2 = In.system("2,1;1", "3,5", "", In.options({}))
  check("In.system: linha curta -> dimension", code2 == "dimension" and dim2 == 2 and err2:find("Linha 2", 1, true), err2)
  check("O.valid_precision usa o padrao", O.valid_precision("") == C.DEFAULTS.precision and O.valid_precision("6") == 6)
  check("O.formatted: notacao cientifica", O.formatted(1.5e-20, 3) == "1.5\\times 10^{-20}")
  check("O.solution_text sem calculo", O.solution_text(nil, "list") == "\\text{Cálculo não registrado}")
end

-- forma polar na exibicao e valores crus de modulo e argumento
do
  local O = require("luanumsolve_output")
  local polar_deg, exp_rad = O.style("polar", "deg"), O.style("exp", "rad")
  local z = {real = 5 * math.sqrt(3), imaginary = 5}
  check("polar em graus", O.formatted(z, 6, polar_deg) == "10\\angle 30^{\\circ}", O.formatted(z, 6, polar_deg))
  check("polar em radianos", O.formatted(z, 6, O.style("polar", "rad")) == "10\\angle 0.523599")
  check("exponencial", O.formatted(z, 6, exp_rad) == "10\\,e^{\\mathrm{i}\\,0.523599}", O.formatted(z, 6, exp_rad))
  check("exponencial com angulo negativo", O.formatted({real = 0, imaginary = -3}, 6, O.style("exp", "deg"))
    == "3\\,e^{-\\mathrm{i}\\,90^{\\circ}}")
  check("real negativo complexo: 180 graus", O.formatted({real = -2, imaginary = 0}, 6, polar_deg) == "2\\angle 180^{\\circ}")
  check("zero em polar", O.formatted({real = 0, imaginary = 0}, 6, polar_deg) == "0")
  check("numero real nao vira polar", O.formatted(2.5, 6, polar_deg) == "2.5")
  check("estilo padrao = retangular", O.formatted(z, 6, O.style()) == O.formatted(z, 6))
  local st = O.style("polares", "graus")
  check("estilo invalido usa o padrao", st.format == "rect" and st.unit == "deg")
  check("estilo aceita maiusculas e espacos", O.style(" Polar ", "RAD").format == "polar")
  -- pela ponte: lista, componente, modulo e argumento
  api.compute_complex_system("pz", "LU", "1,0;0,1", "10∠30, -2", "", "", "", OPTS)
  check("lista em forma polar", api.get_solution("pz", "list", "6", "", "polar", "deg")
    == "x_{1}=10\\angle 30^{\\circ},\\quad x_{2}=2\\angle 180^{\\circ}", api.get_solution("pz", "list", "6", "", "polar", "deg"))
  check("componente polar", api.get_component("pz", "1", "6", "full", "", "polar", "deg") == "10\\angle 30^{\\circ}")
  check("modulo formatado", api.get_component("pz", "1", "6", "abs", "", "", "") == "10")
  check("argumento formatado em graus", api.get_component("pz", "1", "6", "arg", "", "", "deg") == "30^{\\circ}")
  check("argumento formatado em radianos", api.get_component("pz", "2", "6", "arg", "", "", "rad") == "3.14159")
  check("argumento de componente real", api.get_component("s1", "1", "6", "arg", "", "", "") == "0^{\\circ}")
  -- valores crus publicados
  local ab, ar, ad, rr = macro("pz", "Sol1Abs"), macro("pz", "Sol1Arg"), macro("pz", "Sol1Argdeg"), macro("pz", "Sol1Argrad")
  check("Abs cru", ab and math.abs(C.parse_number(ab) - 10) < 1e-14, ab)
  check("Arg cru em graus (padrao)", ar and ar == ad and math.abs(C.parse_number(ar) - 30) < 1e-12, ar)
  check("Arg cru em radianos", rr and math.abs(C.parse_number(rr) - math.pi / 6) < 1e-15, rr)
  check("Arg cru de -2 = 180", math.abs(C.parse_number(macro("pz", "Sol2Arg")) - 180) < 1e-12, macro("pz", "Sol2Arg"))
  -- republicar com menos componentes tambem limpa Abs/Arg
  api.compute_complex_system("pz", "LU", "1", "3", "", "", "", OPTS)
  check("Abs/Arg antigos removidos", undefined("pz", "Sol2Abs") and undefined("pz", "Sol2Argrad"))
end

-- sistemas complexos preparados (densos e esparsos)
do
  local X = require("luanumsolve_complex")
  local A = "4+i,-1,0;-1,4+i,-1;0,-1,4+i"
  api.prepare_complex("cpS", A, "3+i,2+i,3+i", "1,1,1", OPTS)
  local l1 = api.compute_prepared_complex("cp1", "LU", "cpS", "", "", OPTS)
  local l2 = api.compute_prepared_complex("cp2", "LU", "cpS", "", "", OPTS)
  check("preparado complexo: LU resolve", l1.code == "ok" and l1.relative_error == 0 and l1.factor_reused == false
    and l1.cache_hit == true and l1.method == "LU complexo", l1.status)
  check("preparado complexo: segunda LU reaproveita o fator", l2.factor_reused == true
    and l2.solution[1].real == l1.solution[1].real and l2.solution[1].imaginary == l1.solution[1].imaginary)
  local g = api.compute_prepared_complex("cp3", "Gauss", "cpS", "", "", OPTS)
  check("Gauss nao guarda fator", g.code == "ok" and g.factor_reused == false)
  local direct = api.compute_complex_system("cp4", "LU", A, "3+i,2+i,3+i", "", "", "", OPTS)
  check("preparado == direto, bit a bit", direct.solution[2].real == l1.solution[2].real
    and direct.solution[2].imaginary == l1.solution[2].imaginary)
  local eq = api.compute_prepared_complex("cp5", "LU", "cpS", "", "", {warnings = "false", equilibrate = "none"})
  check("equilibrio diferente refaz o fator", eq.code == "ok" and eq.factor_reused == false)
  local it = api.compute_prepared_complex("cp6", "Gauss-Seidel", "cpS", "", "", OPTS)
  check("preparado complexo iterativo em CSR", it.code == "ok" and it.storage == "csr" and it.iterations > 0, it.status)
  local x0 = api.compute_prepared_complex("cp7", "Jacobi", "cpS", "", "", {warnings = "false", x0 = "1,1,1"})
  check("chute inicial em preparado complexo", x0.code == "ok" and x0.iterations == 0, x0.iterations)
  -- esparso por triplas: mesma solucao da forma densa
  api.prepare_complex("cpP", "1,1,4+i;1,2,-1;2,1,-1;2,2,4+i;2,3,-1;3,2,-1;3,3,4+i", "3+i,2+i,3+i", "1,1,1", OPTS, "3")
  local sl = api.compute_prepared_complex("cp8", "LU", "cpP", "", "", OPTS)
  local sj = api.compute_prepared_complex("cp9", "Jacobi", "cpP", "", "", OPTS)
  local dj = api.compute_prepared_complex("cp10", "Jacobi", "cpS", "", "", OPTS)
  check("esparso complexo: LU = densa", sl.code == "ok" and sl.solution[3].real == l1.solution[3].real
    and sl.solution[3].imaginary == l1.solution[3].imaginary)
  check("esparso complexo: Jacobi = densa (iteracoes e solucao)", sj.code == "ok" and sj.iterations == dj.iterations
    and sj.solution[1].real == dj.solution[1].real and sj.solution[1].imaginary == dj.solution[1].imaginary)
  check("esparso complexo: referencia", sj.relative_error < 1e-8, sj.relative_error)
  -- erros
  local wrong1 = api.compute_prepared("cp11", "LU", "cpS", "", "", OPTS)
  check("comando real em sistema complexo -> input", wrong1.code == "input" and wrong1.status:find("é complexo", 1, true), wrong1.status)
  api.prepare("cpR", "2,1;1,3", "3,5", "", OPTS)
  local wrong2 = api.compute_prepared_complex("cp12", "LU", "cpR", "", "", OPTS)
  check("comando complexo em sistema real -> input", wrong2.code == "input" and wrong2.status:find("é real", 1, true), wrong2.status)
  local none = api.compute_prepared_complex("cp13", "LU", "naoexiste", "", "", OPTS)
  check("sistema complexo inexistente", none.code == "input" and none.status:find("não encontrado", 1, true))
  api.prepare_complex("cpD", "1,1,1;1,1,2;2,2,1", "1,1", "", OPTS, "2")
  local dup = api.compute_prepared_complex("cp14", "LU", "cpD", "", "", OPTS)
  check("coordenada repetida -> input", dup.code == "input" and dup.status:find("duplicada", 1, true), dup.status)
  api.prepare_complex("cpB", "1,1,abc", "1", "", OPTS, "1")
  local badv = api.compute_prepared_complex("cp15", "LU", "cpB", "", "", OPTS)
  check("tripla com valor invalido -> input", badv.code == "input", badv.code)
  api.prepare_complex("cpT", "1,5,1", "1,1", "", OPTS, "2")
  local badt = api.compute_prepared_complex("cp16", "LU", "cpT", "", "", OPTS)
  check("tripla fora da matriz -> input com posicao", badt.code == "input" and badt.status:find("Tripla 1", 1, true), badt.status)
  api.prepare_complex("cpG", "1,1,2", "1", "", {warnings = "false", max_dimension = "0"}, "1")
  api.prepare_complex("cpBig", "1,1,4;2,2,4;3,3,4", "1,1,1", "", OPTS, "3")
  local big = api.compute_prepared_complex("cp17", "LU", "cpBig", "", "", {warnings = "false", max_dimension = "2"})
  check("direto em esparso acima de max-dimension -> dimension", big.code == "dimension", big.code)
  api.forget_system("cpS")
  local gone = api.compute_prepared_complex("cp18", "LU", "cpS", "", "", OPTS)
  check("clearPreparedSystem descarta o complexo", gone.code == "input")
  -- warnings=false silencia o aviso do sistema preparado invalido (real e complexo)
  local logged = {}
  texio = {write_nl = function(_, m) logged[#logged + 1] = m end}
  api.prepare("cpW", "1,2", "1", "", OPTS)
  api.prepare_complex("cpW2", "1,2", "1", "", OPTS)
  check("prepare invalido com warnings=false nao avisa", #logged == 0, table.concat(logged, "\n"))
  api.prepare_complex("cpW3", "1,2", "1", "", {})
  check("prepare complexo invalido avisa com o nome", logged[1] and logged[1]:find("cpW3:", 1, true), logged[1])
  texio = nil
end

-- metodo cholesky pelos comandos (real, complexo e preparado)
do
  local r = api.compute("ch1", "cholesky", "4,1,0;1,4,1;0,1,4", "5,6,5", "1,1,1", "", "", OPTS)
  check("cholesky real pela ponte", r.code == "ok" and r.method == "Cholesky" and r.relative_error < 1e-15
    and r.iterations == 0 and type(r.rcond) == "number" and r.storage == "dense", r.status)
  local c = api.compute_complex_system("ch2", "Cholesky", "4,1+i;1-i,3", "5+i,4-i", "1,1", "", "", OPTS)
  check("cholesky complexo pela ponte", c.code == "ok" and c.method == "Cholesky complexo" and c.relative_error < 1e-15, c.status)
  local bad = api.compute("ch3", "cholesky", "1,2;2,1", "3,3", "", "", "", OPTS)
  check("indefinida -> notspd publicado", bad.code == "notspd" and macro("ch3", "Code") == "notspd" and bad.solution == nil, bad.code)
  api.prepare("chP", "4,1,0;1,4,1;0,1,4", "5,6,5", "", OPTS)
  local p1 = api.compute_prepared("ch4", "cholesky", "chP", "", "", OPTS)
  local p2 = api.compute_prepared("ch5", "cholesky", "chP", "", "", OPTS)
  local p3 = api.compute_prepared("ch6", "LU", "chP", "", "", OPTS)
  check("cholesky preparado reaproveita o fator", p1.factor_reused == false and p2.factor_reused == true
    and p3.factor_reused == false, tostring(p2.factor_reused))
  api.prepare_complex("chC", "4,1+i;1-i,3", "5+i,4-i", "", OPTS)
  local q1 = api.compute_prepared_complex("ch7", "cholesky", "chC", "", "", OPTS)
  local q2 = api.compute_prepared_complex("ch8", "cholesky", "chC", "", "", OPTS)
  check("cholesky complexo preparado reaproveita o fator", q1.code == "ok" and q2.factor_reused == true)
  local it = api.compute("ch9", "cholesky", "4,1;1,3", "1,2", "", "", "", {warnings = "false", equilibrate = "none"})
  check("cholesky sem equilibrio", it.code == "ok", it.code)
end

-- fracoes e expressoes nas matrizes e vetores reais
do
  local In = require("luanumsolve_input")
  local f = In.real_field
  check("campo numerico pelo caminho estrito", f("2.5") == 2.5 and f(" -3 ") == -3 and f("1e-3") == 1e-3)
  check("fracao = divisao em double", f("1/3") == 1 / 3 and f("-2/7") == -2 / 7, f("1/3"))
  check("expressoes reais", f("sqrt(2)") == math.sqrt(2) and f("2pi") == 2 * math.pi and f("2^-1") == 0.5
    and math.abs(f("cos(pi/3)") - 0.5) < 1e-15 and f("(1+2)*3") == 9, f("2^-1"))
  check("menos tipografico em expressao", f("\226\136\1461/4") == -0.25, f("\226\136\1461/4"))
  local function refused(text, piece)
    local v, why = f(text)
    return v == nil and type(why) == "string" and (not piece or why:find(piece, 1, true) ~= nil)
  end
  check("continuam recusados: hexadecimal, nan, inf, texto",
    refused("0x10") and refused("nan") and refused("inf") and refused("abc"))
  check("variavel, i e forma polar recusados", refused("x") and refused("2i") and refused("10∠30", "complexos"))
  check("divisao por zero, dominio e overflow recusados", refused("1/0", "zero") and refused("sqrt(-1)")
    and refused("1e400") and refused("10^400"))
  check("campo vazio e sintaxe", refused("", "vazio") and refused("(1+2", "Sintaxe") and refused("1 2"))

  local h = api.compute("fr1", "LU", "1, 1/2, 1/3; 1/2, 1/3, 1/4; 1/3, 1/4, 1/5", "11/6, 13/12, 47/60", "1,1,1", "", "", OPTS)
  check("Hilbert 3 digitada com fracoes", h.code == "ok" and h.relative_error < 1e-14, h.status)
  local g = api.compute("fr2", "Gauss", "2, sqrt(2); sqrt(2), 3", "2 + sqrt(2), sqrt(2) + 3", "", "", "", OPTS)
  check("expressoes na matriz e no lado direito", g.code == "ok" and math.abs(g.solution[1] - 1) < 1e-15
    and math.abs(g.solution[2] - 1) < 1e-15, g.status)
  local it = api.compute("fr3", "jacobi", "4, -1/2; -1/2, 4", "7/2, 7/2", "", "1e-12", "", OPTS)
  check("iterativo com fracoes", it.code == "ok" and math.abs(it.solution[1] - 1) < 1e-11, it.status)
  local bad = api.compute("fr4", "LU", "1, 1/0; 0, 1", "1, 1", "", "", "", OPTS)
  check("divisao por zero -> input com posicao e motivo", bad.code == "input"
    and bad.status:find("linha 1, coluna 2", 1, true) and bad.status:find("zero", 1, true), bad.status)
  local bv = api.compute("fr5", "LU", "1,0;0,1", "1, sqrt(-1)", "", "", "", OPTS)
  check("vetor com expressao invalida -> input", bv.code == "input" and bv.status:find("campo 2", 1, true), bv.status)
  api.prepare("frS", "1,1,1/2; 2,2,1/4", "1, 1", "", OPTS, "2")
  local sp = api.compute_prepared("fr6", "jacobi", "frS", "", "", OPTS)
  check("esparso com fracao no valor", sp.code == "ok" and math.abs(sp.solution[1] - 2) < 1e-9, sp.status)
  api.prepare("frT", "1,1,abc", "1", "", OPTS, "1")
  local st = api.compute_prepared("fr7", "LU", "frT", "", "", OPTS)
  check("tripla com valor invalido indica a tripla", st.code == "input" and st.status:find("Tripla 1", 1, true), st.status)
end

-- classificacao pelo posto, determinante e inversa pela ponte
do
  local O = require("luanumsolve_output")
  local abs = math.abs
  local a = api.compute("rk1", "Gauss", "1,2;3,4", "5,11", "", "", "", OPTS)
  check("determinado: posto, det exato e cond", a.class == "determinado" and a.rank == 2 and a.det == -2
    and a.det_exact and a.cond and abs(a.cond * a.rcond - 1) < 1e-15)
  check("macros de classificacao e det", macro("rk1", "Class") == "determinado" and macro("rk1", "Rank") == "2"
    and macro("rk1", "Det") == "-2" and macro("rk1", "DetExact") == "Sim" and macro("rk1", "FreeVars") == "0")
  local b = api.compute("rk2", "LU", "1,2;2,4", "3,6", "", "", "", OPTS)
  check("indeterminado: code singular, classe e mensagem", b.code == "singular" and b.class == "indeterminado"
    and b.free == 1 and b.status:find("1 variável livre", 1, true) and macro("rk2", "Class") == "indeterminado", b.status)
  local c = api.compute("rk3", "Gauss", "1,2;2,4", "3,7", "", "", "", OPTS)
  check("impossivel: posto de [A|b] maior", c.class == "impossível" and c.rank_aug == 2 and macro("rk3", "RankAug") == "2"
    and c.status:find("impossível", 1, true) and macro("rk3", "Det") == "0", c.status)
  local d = api.compute("rk4", "Gauss", "0.5,1;1,2", "1.5,3.1", "", "", "", OPTS)
  check("posto numerico em entradas nao inteiras", d.class == "impossível" and not d.rank_exact
    and d.status:find("posto numérico", 1, true) and macro("rk4", "RankExact") == "Não", d.status)
  local e = api.compute("rk5", "Gauss", "1/2,1/3;1/3,1/4", "1,1", "", "", "", OPTS)
  check("fracoes: det pela LU, nao exato", e.class == "determinado" and not e.det_exact and abs(e.det - 1 / 72) < 1e-16)
  local it = api.compute("rk6", "jacobi", "4,1;1,3", "5,4", "", "", "", OPTS)
  check("iterativo nao classifica nem calcula det", it.class == nil and it.det == nil and undefined("rk6", "Det"))
  local ch = api.compute("rk7", "cholesky", "4,1;1,3", "5,4", "", "", "", OPTS)
  check("cholesky com det exato", ch.det == 11 and ch.class == "determinado")
  local big = api.compute("rk8", "Gauss", "1e200,0;0,1e200", "1,1", "", "", "", OPTS)
  check("det fora da faixa: texto m x 10^k e macro indefinida", big.det == nil and undefined("rk8", "Det")
    and O.det_text(big, 6) == "1\\times 10^{400}", O.det_text(big, 6))
  check("det_text exato por extenso", O.det_text(a, 3) == "-2" and O.det_text(nil, 3) == "\\text{N/D}")

  local inv = api.compute_inverse("iv1", "4,7;2,6", OPTS)
  check("inversa pela ponte", inv.code == "ok" and inv.converged and inv.residual < 1e-15 and inv.det == 10
    and inv.inverse and abs(inv.inverse[1][2] + 0.7) < 1e-15, inv.status)
  check("macros da inversa (valor cru = double publicado)", macro("iv1", "InvSize") == "2"
    and tonumber(macro("iv1", "Inv1:1")) == inv.inverse[1][1] and abs(tonumber(macro("iv1", "Inv2:1")) + 0.2) < 1e-16)
  check("texto da inversa", O.inverse_text(inv, "", "", 3, "") == "\\begin{pmatrix}0.6 & -0.7\\\\-0.2 & 0.4\\end{pmatrix}"
    and O.inverse_text(inv, "2", "2", 3, "") == "0.4" and O.inverse_text(inv, "3", "1", 3, "") == "\\text{N/D}",
    O.inverse_text(inv, "", "", 3, ""))
  local sg = api.compute_inverse("iv2", "1,2;2,4", OPTS)
  check("inversa de singular: posto e mensagem", sg.code == "singular" and sg.inverse == nil and sg.rank == 1
    and sg.status:find("não invertível", 1, true) and macro("iv2", "InvSize") == "0", sg.status)
  api.compute_inverse("iv3", "1,0,0;0,2,0;0,0,4", OPTS)
  api.compute_inverse("iv3", "2,0;0,4", OPTS)
  check("inversa menor republicada limpa as sobras", undefined("iv3", "Inv3:3") and undefined("iv3", "Inv1:3")
    and macro("iv3", "InvSize") == "2")
  local bad = api.compute_inverse("iv4", "1,2;3", OPTS)
  check("inversa com matriz invalida", bad.code == "dimension", bad.code)
  local na = api.unavailable_reference({"\\lns@na {rk2}{determinante}"})
  check("referencia indisponivel a det cita a origem", na and na:find("determinante de 'rk2'", 1, true)
    and na:find("singular", 1, true) == nil and na:find("pivô", 1, true), na)
  local na2 = api.unavailable_reference({"\\lns@na {rk6}{determinante}"})
  check("det de iterativo indisponivel", na2 and na2:find("não calculado", 1, true), na2)
end

-- classificacao, determinante e inversa complexos pela ponte
do
  local O = require("luanumsolve_output")
  local abs = math.abs
  local a = api.compute_complex_system("kc1", "Gauss", "1+i,2;i,3-i", "1,1", "", "", "", OPTS)
  check("complexo determinado: det exato e macros", a.class == "determinado" and a.det_exact
    and macro("kc1", "Det") == "4" and macro("kc1", "Class") == "determinado", macro("kc1", "Det"))
  local b = api.compute_complex_system("kc2", "LU", "1,2+i;1+i,1+3i", "1,1+i", "", "", "", OPTS)
  check("complexo indeterminado", b.code == "singular" and b.class == "indeterminado" and b.free == 1
    and b.status:find("1 variável livre", 1, true), b.status)
  local c = api.compute_complex_system("kc3", "Gauss", "1,2+i;1+i,1+3i", "1,1", "", "", "", OPTS)
  check("complexo impossivel", c.class == "impossível" and macro("kc3", "RankAug") == "2")
  local d = api.compute_complex_system("kc4", "Gauss", "1+i,2;3,4i", "1,1", "", "", "", OPTS)
  check("det complexo nao real publicado como a+bi", macro("kc4", "Det") == "-10+4i"
    and O.det_text(d, 6, O.style("rect", "deg")) == "-10+4\\,\\mathrm{i}", macro("kc4", "Det"))
  local it = api.compute_complex_system("kc5", "jacobi", "4,i;-i,4", "1,1", "", "", "", OPTS)
  check("iterativo complexo nao classifica", it.class == nil and it.det == nil)
  local ch = api.compute_complex_system("kc6", "cholesky", "1,2;2,1", "1,1", "", "", "", OPTS)
  check("cholesky complexo recusado nao classifica", ch.code == "notspd" and ch.class == nil)
  api.prepare_complex("kcP", "1,2+i;1+i,1+3i", "1,1", "", OPTS)
  local p = api.compute_prepared_complex("kc7", "LU", "kcP", "", "", OPTS)
  check("preparado complexo singular classifica", p.class == "impossível", tostring(p.class))
  local inv = api.compute_complex_inverse("kci", "1+i,2;i,3-i", OPTS)
  check("inversa complexa pela ponte", inv.code == "ok" and inv.residual < 1e-15 and macro("kci", "InvSize") == "2"
    and macro("kci", "Inv1:2") == "-0.5" and macro("kci", "Det") == "4", macro("kci", "Inv1:2"))
  check("texto da inversa complexa em polar", O.inverse_text(inv, "1", "2", 3, "", O.style("polar", "deg"))
    == "0.5\\angle 180^{\\circ}", O.inverse_text(inv, "1", "2", 3, "", O.style("polar", "deg")))
  local sg = api.compute_complex_inverse("kci2", "1,2+i;1+i,1+3i", OPTS)
  check("inversa complexa singular", sg.code == "singular" and sg.rank == 1 and sg.status:find("não invertível", 1, true))
  local bad = api.compute_complex_inverse("kci3", "1,abc;1,1", OPTS)
  check("inversa complexa com entrada invalida", bad.code == "input", bad.code)
end

-- interface chave=valor: \solveSystem, \prepareSystem, \solvePreparedSystem, \computeInverse, \solveEquation
do
  local In = require("luanumsolve_input")
  local function opts(t) local o = {warnings = "false"} for k, v in pairs(t or {}) do o[k] = v end return o end
  -- deteccao real/complexo
  check("looks_complex: i", In.looks_complex({"2+i, 1; 1, 3"}))
  check("looks_complex: 2i", In.looks_complex({"1, 2i"}))
  check("looks_complex: angulo", In.looks_complex({"10∠30, 1"}))
  check("looks_complex: cis/conj", In.looks_complex({"cis(pi)"}) and In.looks_complex({"conj(1)"}))
  check("looks_complex: reais", not In.looks_complex({"1e-3, pi, sin(1), sqrt(2), exp(1), 1/3", ""}))
  check("looks_complex: valor indisponivel", not In.looks_complex({"\\lns@na {x}{i}, 1"}))
  -- sistema real, metodo padrao e por chave
  local g = api.solve_system("ks1", "2,1;1,3", "3,5", opts())
  check("solve_system: Gauss por padrao", g.method == "Gauss" and g.code == "ok"
    and math.abs(g.solution[1] - 0.8) < 1e-15, g.method)
  local l = api.solve_system("ks2", "2,1;1,3", "3,5", opts({method = "lu", reference = "0.8, 1.4"}))
  check("solve_system: method=lu e reference", l.method == "LU" and l.absolute_error ~= nil, l.method)
  local s = api.solve_system("ks3", "4,1,0;1,4,1;0,1,4", "5,6,5",
    opts({method = "sor", omega = "1.1", tolerance = "1e-12", limit = "300"}))
  check("solve_system: SOR com omega e tolerancia", s.code == "ok" and s.omega == 1.1, s.status)
  -- complexo detectado, forcado e recusado
  local c = api.solve_system("ks4", "2+i,1;1,3-i", "3+i,4-i", opts())
  check("solve_system: complexo detectado", c.method == "Gauss complexo" and c.code == "ok", c.method)
  local cr = api.solve_system("ks5", "2,1;1,3", "3,5", opts({field = "complex"}))
  check("solve_system: field=complex forca o caminho complexo", cr.method == "Gauss complexo"
    and cr.solution[1].real == g.solution[1], cr.method)
  local fr = api.solve_system("ks6", "2+i,1;1,3", "1,1", opts({field = "real"}))
  check("solve_system: field=real recusa i", fr.code == "input", fr.code)
  check("solve_system: field invalido", api.solve_system("ks7", "1", "1", opts({field = "x"})).code == "input")
  -- triplas, real e complexa, sem preparar
  local t = api.solve_system("ks8", "1,1,4;1,2,1;2,1,1;2,2,3", "5,4", opts({format = "triples", size = "2"}))
  check("solve_system: triplas reais", t.code == "ok" and math.abs(t.solution[1] - 1) < 1e-14, t.status)
  local tc = api.solve_system("ks9", "1,1,4+i;1,2,1;2,1,1;2,2,4-i", "5+i,5-i",
    opts({format = "triples", size = "2", method = "gauss-seidel"}))
  check("solve_system: triplas complexas", tc.code == "ok" and tc.storage == "csr", tc.status)
  check("solve_system: triples sem size", api.solve_system("ks10", "1,1,1", "1", opts({format = "triples"})).code == "input")
  check("solve_system: format invalido", api.solve_system("ks11", "1", "1", opts({format = "x"})).code == "input")
  -- preparados: o caminho segue o sistema guardado
  api.prepare_system("kp", "4,1;1,3", "1,2", opts())
  local p1 = api.solve_prepared("kq1", "kp", opts({method = "lu"}))
  local p2 = api.solve_prepared("kq2", "kp", opts({method = "lu"}))
  check("solve_prepared: real, fator reaproveitado", p1.code == "ok" and p2.factor_reused, p2.status)
  api.prepare_system("kpc", "4+i,1;1,3", "1,2", opts())
  local pc = api.solve_prepared("kq3", "kpc", opts({method = "lu"}))
  check("solve_prepared: complexo", pc.method == "LU complexo" and pc.code == "ok", pc.method)
  api.prepare_system("kpt", "1,1,4;2,2,4", "4,8", opts({format = "triples", size = "2"}))
  local pt = api.solve_prepared("kq4", "kpt", opts({method = "jacobi"}))
  check("solve_prepared: triplas", pt.code == "ok" and math.abs(pt.solution[2] - 2) < 1e-9, pt.status)
  api.prepare_system("kpx", "1", "1", opts({format = "triples"}))
  check("prepare_system: erro guardado e relatado", api.solve_prepared("kq5", "kpx", opts()).code == "input")
  -- inversa
  local inv = api.inverse("ki1", "4,7;2,6", opts())
  check("inverse: real", inv.method == "Inversa (LU)" and inv.code == "ok", inv.method)
  local invc = api.inverse("ki2", "1,i;0,1", opts())
  check("inverse: complexa detectada", invc.method == "Inversa (LU) complexa" and invc.code == "ok", invc.method)
  -- equacoes
  local b = api.solve_equation("ke1", "x^2 - 2", opts({interval = "1, 2"}))
  check("solve_equation: bissecao por interval", b.method == "Bisseção" and math.abs(b.solution[1] - math.sqrt(2)) < 1e-9)
  local n = api.solve_equation("ke2", "z^2 + 1", opts({start = "1+i"}))
  check("solve_equation: Newton por start", n.code == "ok" and math.abs(n.solution[1].imaginary - 1) < 1e-12, n.method)
  local nd = api.solve_equation("ke3", "z^2 - 2", opts({start = "1", derivative = "2*z"}))
  check("solve_equation: derivada informada", nd.method == "Newton complexo" and nd.code == "ok", nd.method)
  check("solve_equation: nem interval nem start", api.solve_equation("ke4", "x", opts()).code == "input")
  check("solve_equation: os dois", api.solve_equation("ke5", "x", opts({interval = "0,1", start = "1"})).code == "input")
  check("solve_equation: interval com um extremo", api.solve_equation("ke6", "x", opts({interval = "1"})).code == "input")
  check("solve_equation: derivative na bissecao", api.solve_equation("ke7", "x", opts({interval = "0,1", derivative = "1"})).code == "input")
  check("solve_equation: method global nao interfere", api.solve_equation("ke8", "x - 0.5",
    opts({interval = "0,1", method = "lu"})).code == "ok")
end

print(string.format("\n%d passaram, %d falharam", passed, failed))
if failed > 0 then os.exit(1) end
