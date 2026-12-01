-- luanumsolve_utils.lua: constantes, valores padrão, códigos de resultado e utilitários.
-- Parte do pacote luanumsolve. Não depende do TeX.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
local C = {}
local huge, log, exp, max, abs = math.huge, math.log, math.exp, math.max, math.abs

C.EPS = 2.220446049250313e-16 -- 2^-52; a unidade de arredondamento e u = EPS/2

-- Valores padrão das opções: fonte única. O .sty guarda as opções vazias e o Lua completa com
-- estes valores (luanumsolve_input.options e luanumsolve_output para precisão e limiar de zero).
C.DEFAULTS = {
  tolerance = 1e-10, limit = 10000, precision = 12, mode = "relative",
  profile = "false", omega = "auto", refine = "auto", equilibrate = "both", max_dimension = 2000,
  max_sparse = 1000000, time_limit = 0, deterministic = "false", warnings = "true", strict = "false",
  x0 = "", zero = 1e-14, complex_format = "rect", angle_unit = "deg",
  method = "gauss", field = "auto", format = "dense",
}

-- Códigos de resultado (lista única). `cleared` = resultado removido por \clearResult;
-- `notspd` = Cholesky em matriz que não é simétrica/hermitiana definida positiva.
C.CODES = {ok = true, singular = true, nonfinite = true, dimension = true, illcond = true, limit = true,
  diverged = true, stagnated = true, zerodiag = true, badomega = true, timeout = true, input = true,
  error = true, cleared = true, notspd = true}

-- Convenção de retorno dos módulos numéricos (direct_solvers, iterative_solvers, equations,
-- complex_systems): uma tabela `out` com
--   code       um dos C.CODES;
--   message    texto para o usuário (vai para \getResultStatus e para o log);
--   x          vetor solução, quando há solução (ausente se não há);
--   converged  só nos métodos iterativos (nos diretos, ter `x` equivale a ter convergido);
-- e indicadores opcionais (iterations, residual, rcond, growth, swaps, refine_steps, omega, rho,
-- rho_jacobi, warning, ...). A ponte copia esses campos para o resultado publicado.
-- Erro de ENTRADA do usuário (texto inválido, intervalo errado...) não é retorno: é C.raise.
function C.raise(code, message)
  assert(C.CODES[code], "código desconhecido: " .. tostring(code))
  error({code = code, message = message}, 0)
end

function C.finite(v)
  return type(v) == "number" and v == v and v ~= huge and v ~= -huge
end

function C.trim(v)
  return (tostring(v or ""):match("^%s*(.-)%s*$"))
end

-- Texto vazio (ou só espaços) conta como ausente: as opções chegam do TeX sempre como texto.
function C.blank(v)
  return v == nil or C.trim(v) == ""
end

function C.valid_id(identifier)
  return type(identifier) == "string"
    and identifier:match("^[A-Za-z@:_%-][A-Za-z0-9@:_%-]*$") ~= nil
end

function C.split(text, separator)
  local fields = {}
  for field in (text .. separator):gmatch("(.-)" .. separator) do
    fields[#fields + 1] = C.trim(field)
  end
  return fields
end

-- Linhas de uma matriz "a,b;c,d". Aceita UM ';' final (hábito de quem fecha a linha com \\);
-- linha vazia no meio é erro com posição. Devolve lista de textos ou nil, mensagem.
function C.split_rows(text)
  text = C.trim(text)
  if text == "" then return nil, "Matriz vazia" end
  text = text:gsub("%s*;$", "", 1)
  local rows = C.split(text, ";")
  for i, row in ipairs(rows) do
    if row == "" then
      return nil, "Linha " .. i .. " da matriz vazia (separador ';' duplicado ou sobrando?)"
    end
  end
  return rows
end

-- Mensagem para quantidade errada de elementos: "Linha 2 tem 1 elemento; esperado 2".
function C.count_message(what, count, expected)
  return string.format("%s tem %d elemento%s; esperado %d", what, count, count == 1 and "" or "s", expected)
end

-- Número decimal estrito: sem hexadecimal, 'inf', 'nan'. Aceita vírgula decimal
-- apenas se `comma` for verdadeiro (e então não pode haver ponto).
function C.parse_number(text, comma)
  text = C.trim(text):gsub("\226\136\146", "-") -- U+2212 (sinal de menos tipográfico)
  if comma then text = text:gsub(",", ".", 1) end
  local mantissa = text:match("^([%+%-]?[%d%.]*)[eE][%+%-]?%d+$") or text:match("^([%+%-]?[%d%.]*)$")
  if not mantissa or not mantissa:match("^[%+%-]?%d*%.?%d*$") or not mantissa:match("%d") then
    return nil
  end
  local value = tonumber(text)
  if not C.finite(value) then return nil end
  return value + 0.0
end

-- Erro retroativo normwise  ||r|| / (||A|| ||x|| + ||b||)  em escala logarítmica
-- (evita overflow nos produtos).  Devolve nil se indefinido.
function C.backward_error(anorm, xnorm, bnorm, residual)
  if residual == nil then return nil end
  if residual == 0 then return 0 end
  local matrix_log = (anorm > 0 and xnorm > 0) and log(anorm) + log(xnorm) or -huge
  local rhs_log = bnorm > 0 and log(bnorm) or -huge
  local largest = max(matrix_log, rhs_log)
  if largest == -huge then return nil end
  local denominator = largest + log(exp(matrix_log - largest) + exp(rhs_log - largest))
  return exp(log(residual) - denominator)
end

-- Maior potência de 2 <= x (x > 0 finito). Exata e imune a erro de log(). Usada no equilíbrio:
-- dividir por potências de 2 não introduz arredondamento.
function C.pow2_floor(x)
  local p = 2.0 ^ math.floor(log(x) / log(2))
  if p == huge then p = 2.0 ^ 1023 end
  if p == 0 then p = 2.0 ^ -1074 end
  while p > x and p > 2.0 ^ -1074 do p = p / 2 end
  while p * 2 <= x and p < 2.0 ^ 1023 do p = p * 2 end
  return p
end

-- Resíduo b - row·x (n termos) com produto escalar compensado (Dot2 de Ogita, Rump e Oishi:
-- TwoSum + TwoProduct de Dekker): precisão próxima da dupla da dupla, sem FMA.
local SPLIT = 134217729.0 -- 2^27 + 1
function C.residual_dot2(row, x, b, n)
  local s, c = b, 0.0
  for j = 1, n do
    local a, v = row[j], x[j]
    local p = a * v
    local t = SPLIT * a; local ah = t - (t - a); local al = a - ah
    t = SPLIT * v;       local vh = t - (t - v); local vl = v - vh
    local e = al * vl - (((p - ah * vh) - al * vh) - ah * vl)
    local np = -p
    local ns = s + np
    local z = ns - s
    c = c + (((s - (ns - z)) + (np - z)) - e)
    s = ns
  end
  return s + c
end

-- Aritmética sobre pares (re, im), compartilhada pelos caminhos real e complexo.
-- |a + bi| sem overflow; exato (= |a|) quando b = 0, como no caso real.
function C.cabs(a, b)
  if b == 0 then return abs(a) end
  if a == 0 then return abs(b) end
  local s = max(abs(a), abs(b))
  local x, y = a / s, b / s
  return s * math.sqrt(x * x + y * y)
end

-- (ar + i ai) / (br + i bi) pelo algoritmo de Smith. Com bi = 0 reduz-se a (ar/br, ai/br).
function C.cdivp(ar, ai, br, bi)
  if abs(br) >= abs(bi) then
    local t = bi / br
    local den = br + bi * t
    return (ar + ai * t) / den, (ai - ar * t) / den
  end
  local t = br / bi
  local den = br * t + bi
  return (ar * t + ai) / den, (ai * t - ar) / den
end

-- Aritmética inteira exata em ponto flutuante (Bareiss real e complexo). Não usa //,
-- math.tointeger nem math.type, exclusivos do Lua 5.3, para o pacote também carregar no LuaJIT.
-- Entradas e quocientes ficam abaixo de EXACT_LIMIT = 2^50; cada produto é guardado como par
-- (p, e) com p + e exato (TwoProduct de Dekker, TwoSum de Knuth) e soma abaixo de 2^100.
C.EXACT_LIMIT = 2.0 ^ 50
local DOT_LIMIT = 2.0 ^ 100
local floor = math.floor
local function two_sum(a, b)
  local s = a + b
  local z = s - a
  return s, (a - (s - z)) + (b - z)
end
local function two_prod(a, b)
  local p = a * b
  local t = SPLIT * a; local ah = t - (t - a); local al = a - ah
  t = SPLIT * b;       local bh = t - (t - b); local bl = b - bh
  return p, al * bl - (((p - ah * bh) - al * bh) - ah * bl)
end

-- a1*b1 + a2*b2 + a3*b3 + a4*b4 exato para inteiros (|a|, |b| < 2^50), como par normalizado
-- (s, e): s = fl(soma), e = soma - s. nil se algum produto ou soma parcial chegar a 2^100.
function C.exact_dot4(a1, b1, a2, b2, a3, b3, a4, b4)
  local s, c = 0.0, 0.0
  local p, e, t
  p, e = two_prod(a1, b1); s = p; c = e
  if abs(p) >= DOT_LIMIT then return nil end
  p, e = two_prod(a2, b2); s, t = two_sum(s, p); c = c + t + e
  if abs(p) >= DOT_LIMIT or abs(s) >= DOT_LIMIT then return nil end
  p, e = two_prod(a3, b3); s, t = two_sum(s, p); c = c + t + e
  if abs(p) >= DOT_LIMIT or abs(s) >= DOT_LIMIT then return nil end
  p, e = two_prod(a4, b4); s, t = two_sum(s, p); c = c + t + e
  if abs(p) >= DOT_LIMIT or abs(s) >= DOT_LIMIT then return nil end
  return two_sum(s, c)
end
local dot4 = C.exact_dot4

local function round(v) return floor(v + 0.5) end

-- (s + e) / d, com s + e e d inteiros, quando o quociente é inteiro exato e |q| < 2^50; senão nil.
function C.exact_div(s, e, d)
  local q = round(s / d)
  for _ = 1, 3 do
    if abs(q) >= C.EXACT_LIMIT then return nil end
    local rs, re = dot4(s, 1.0, e, 1.0, -q, d, 0.0, 0.0)
    if not rs then return nil end
    if rs == 0 then return q end
    q = q + round((rs + re) / d)
  end
  return nil
end

-- (nr + i ni) / (pr + i pi), com nr = nrs + nre e ni = nis + nie inteiros exatos, quando o
-- quociente é inteiro gaussiano exato com partes abaixo de 2^50; senão nil.
function C.exact_cdiv(nrs, nre, nis, nie, pr, pi)
  local den = pr * pr + pi * pi
  local rr, ri = nrs + nre, nis + nie
  local qr, qi = 0.0, 0.0
  for _ = 1, 3 do
    qr, qi = qr + round((rr * pr + ri * pi) / den), qi + round((ri * pr - rr * pi) / den)
    if abs(qr) >= C.EXACT_LIMIT or abs(qi) >= C.EXACT_LIMIT then return nil end
    local as, ae = dot4(nrs, 1.0, nre, 1.0, -pr, qr, pi, qi)       -- Re(N - prev q)
    local bs, be = dot4(nis, 1.0, nie, 1.0, -pr, qi, -pi, qr)      -- Im(N - prev q)
    if not as or not bs then return nil end
    if as == 0 and bs == 0 then return qr, qi end
    rr, ri = as + ae, bs + be
  end
  return nil
end

-- ||v||_inf, ou nil se algum componente não for finito.
function C.norm_inf(vector)
  local norm = 0
  for i = 1, #vector do
    local v = vector[i]
    if v ~= v or v == huge or v == -huge then return nil end
    if v < 0 then v = -v end
    if v > norm then norm = v end
  end
  return norm
end

return C
