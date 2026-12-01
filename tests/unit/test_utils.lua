-- Uso (na raiz do repositorio): texlua tests/unit/test_utils.lua
-- Aritmetica inteira exata em pares de doubles (Bareiss) e portabilidade para o LuaJIT.
package.path = "./src/lua/?.lua;./?.lua;" .. package.path
local C = require("luanumsolve_utils")

local passed, failed = 0, 0
local function check(name, cond, detail)
  if cond then passed = passed + 1
  else failed = failed + 1; print("FALHOU: " .. name .. (detail and (" -> " .. tostring(detail)) or "")) end
end

-- exact_dot4: soma de produtos exata como par (s, e)
do
  local s, e = C.exact_dot4(3, 4, -2, 5, 0, 0, 0, 0)
  check("dot4 pequeno", s == 2 and e == 0, s)
  -- (2^40 + 1)^2 - 2^80 = 2^41 + 1: os produtos passam de 2^53, a diferenca e exata
  local a = 2 ^ 40 + 1
  s, e = C.exact_dot4(a, a, -(2 ^ 40), 2 ^ 40, 0, 0, 0, 0)
  check("dot4 com cancelamento acima de 2^53", s + e == 2 ^ 41 + 1 and s == 2 ^ 41 + 1, string.format("%.17g %.17g", s, e))
  -- soma que precisa do par: 2^60 + 1 nao cabe num double; s = 2^60, e = 1
  s, e = C.exact_dot4(2 ^ 30, 2 ^ 30, 1, 1, 0, 0, 0, 0)
  check("dot4 guarda a parte baixa", s == 2 ^ 60 and e == 1, string.format("%.17g %.17g", s, e))
  check("dot4 recusa produto >= 2^100", C.exact_dot4(2 ^ 50, 2 ^ 50, 0, 0, 0, 0, 0, 0) == nil)
  check("dot4 recusa soma parcial >= 2^100", C.exact_dot4(2 ^ 49, 2 ^ 50, 2 ^ 49, 2 ^ 50, 0, 0, 0, 0) == nil)
end

-- exact_div: quociente inteiro exato ou nil
do
  check("div exata simples", C.exact_div(12, 0, 4) == 3)
  check("div negativa", C.exact_div(-12, 0, 4) == -3)
  check("div nao exata -> nil", C.exact_div(13, 0, 4) == nil)
  -- (2^60 + 2^10) / 2^10 = 2^50 + 1: quociente acima do limite -> nil
  check("quociente >= 2^50 -> nil", C.exact_div(2 ^ 60, 2 ^ 10, 2 ^ 10) == nil)
  -- N = 3 * (2^45 + 7) * (2^4 + 1), com N em par: (2^45+7)*51 / 51
  local q = 2 ^ 45 + 7
  local s, e = C.exact_dot4(q, 51, 0, 0, 0, 0, 0, 0)
  check("div de par grande", C.exact_div(s, e, 51) == q)
  -- quociente proximo de 2^50 com dividendo acima de 2^53
  q = 2 ^ 50 - 3
  s, e = C.exact_dot4(q, 1023, 0, 0, 0, 0, 0, 0)
  check("quociente perto de 2^50", C.exact_div(s, e, 1023) == q)
  s, e = C.exact_dot4(q, 1023, 1, 1, 0, 0, 0, 0)
  check("dividendo grande nao exato -> nil", C.exact_div(s, e, 1023) == nil)
end

-- exact_cdiv: quociente de inteiros gaussianos
do
  -- (3+4i)(2-i) = 10+5i
  local qr, qi = C.exact_cdiv(10, 0, 5, 0, 2, -1)
  check("cdiv simples", qr == 3 and qi == 4, tostring(qr) .. "," .. tostring(qi))
  check("cdiv nao exata -> nil", C.exact_cdiv(10, 0, 6, 0, 2, -1) == nil)
  -- quociente grande: (2^45 + 3 + (2^44 - 5) i)(7 + 2i), produto acima de 2^53
  local ar, ai, pr, pi = 2 ^ 45 + 3, 2 ^ 44 - 5, 7, 2
  local nrs, nre = C.exact_dot4(ar, pr, -ai, pi, 0, 0, 0, 0)
  local nis, nie = C.exact_dot4(ar, pi, ai, pr, 0, 0, 0, 0)
  qr, qi = C.exact_cdiv(nrs, nre, nis, nie, pr, pi)
  check("cdiv com produto grande", qr == ar and qi == ai, string.format("%.17g %.17g", qr or 0, qi or 0))
end

-- pares (re, im): modulo sem overflow e divisao de Smith
do
  check("cabs real exato", C.cabs(-3, 0) == 3 and C.cabs(0, -4) == 4)
  check("cabs sem overflow", C.cabs(3e300, 4e300) == 5e300, C.cabs(3e300, 4e300))
  local qr, qi = C.cdivp(10, 5, 2, -1)
  check("cdivp (10+5i)/(2-i) = 3+4i", math.abs(qr - 3) < 1e-15 and math.abs(qi - 4) < 1e-15)
  qr, qi = C.cdivp(6, 3, 2, 0)
  check("cdivp com Im nulo = divisao real", qr == 3 and qi == 1.5)
  qr, qi = C.cdivp(1, 0, 1e-300, 1e300)
  check("cdivp com escala extrema", qr == 0 or math.abs(qr) < 1e-299, qr)
end

-- Portabilidade: os modulos nao usam recursos exclusivos do Lua 5.3, para carregar no LuaJIT
-- (luajitlatex). Comentarios e textos entre aspas sao removidos antes da busca.
do
  local forbidden = {
    {"//", "divisao inteira //"}, {"math%.tointeger", "math.tointeger"}, {"math%.type", "math.type"},
    {"math%.ult", "math.ult"}, {"utf8%.", "biblioteca utf8"}, {"string%.pack", "string.pack"},
    {"string%.unpack", "string.unpack"}, {"table%.move", "table.move"}, {"<<", "deslocamento <<"},
    {">>", "deslocamento >>"}, {"[^~=<>]&[^&]", "operador &"}, {"%f[%w_]math%.atan%s*%(%s*[%w_.]+%s*,", "math.atan(y, x)"},
    {"[%w_%)%]]%s*|%s*[%w_%(]", "operador |"}, {"[%w_%)%]]%s*~%s*[%w_%(]", "operador ~ binario"},
  }
  local function strip(src)
    src = src:gsub("%-%-%[(=*)%[.-%]%1%]", "")      -- comentarios longos
    src = src:gsub("%[(=*)%[.-%]%1%]", '""')        -- textos longos
    src = src:gsub('"[^"\n]*"', '""'):gsub("'[^'\n]*'", "''")
    src = src:gsub("%-%-[^\n]*", "")                -- comentarios de linha
    return src
  end
  local modules = {"bridge", "input", "output", "direct_solvers", "iterative_solvers", "equations",
    "complex_systems", "complex_iterative", "rank", "expressions", "complex", "utils"}
  for _, m in ipairs(modules) do
    local f = assert(io.open("src/lua/luanumsolve_" .. m .. ".lua", "rb"))
    local code = strip(f:read("a")); f:close()
    local found = {}
    for _, rule in ipairs(forbidden) do
      if code:find(rule[1]) then found[#found + 1] = rule[2] end
    end
    check("portavel (LuaJIT): luanumsolve_" .. m, #found == 0, table.concat(found, ", "))
  end
end

-- Cobertura da interface: todo comando publico (\NewDocumentCommand e \NewExpandableDocumentCommand) aparece em algum tests/tex/*.tex,
-- isto e, e compilado ao menos uma vez por run_tests.sh (test_api.tex cobre os demais).
do
  local function read(path) local f = assert(io.open(path, "rb")); local s = f:read("a"); f:close(); return s end
  local sty = read("src/tex/luanumsolve.sty")
  local tex = ""
  for _, name in ipairs({"test_commands", "test_chaining", "test_ambiente", "test_api"}) do
    tex = tex .. read("tests/tex/" .. name .. ".tex") .. "\n"
  end
  local missing, total = {}, 0
  for name in sty:gmatch("\\New%a*DocumentCommand{\\([%a]+)}") do
    total = total + 1
    if not tex:find("\\" .. name .. "%f[^%a]") then missing[#missing + 1] = name end
  end
  check("interface: comandos publicos encontrados no .sty", total >= 60, total)
  check("interface: todo comando publico e compilado em tests/tex", #missing == 0, table.concat(missing, ", "))
end

print(string.format("%d passaram, %d falharam", passed, failed))
os.exit(failed == 0 and 0 or 1)
