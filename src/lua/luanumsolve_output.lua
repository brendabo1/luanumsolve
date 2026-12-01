-- luanumsolve_output.lua: tudo o que vai para o TeX (formatação, macros publicadas, avisos).
-- Parte do pacote luanumsolve. É o único módulo, além da ponte, que conhece o TeX.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Macros publicadas por cálculo: \lns@result@<id>@<Campo> (Status, Code, Method, Dim, ...) e
-- \lns@result@<id>@Sol<i>[Re|Im|Abs|Arg|Argdeg|Argrad] com o valor cru de cada componente (lido por
-- \calcSolutionValue, \calcSolutionRe, \calcSolutionIm, \calcSolutionAbs e \calcSolutionArg).

local C = require("luanumsolve_utils")
local O = {}
local finite, trim = C.finite, C.trim
local abs, max, sqrt, pi = math.abs, math.max, math.sqrt, math.pi
local atan2 = math.atan2 or math.atan -- Lua 5.3: math.atan(y, x); LuaJIT: math.atan2

local PREFIX = "lns@result@"
local NA = "\\ensuremath{\\text{N/D}}"
local YES, NO = "Sim", "Não"

local published_sizes = {} -- quantos Sol<i> cada identificador publicou (para limpar sobras)
local inverse_sizes = {}   -- ordem da inversa publicada por identificador (Inv<i>:<j>)
local vector_macros = {}   -- macros criadas por \setSolutionVector (podem ser redefinidas)

------------------------------------------------------------------ mensagens

function O.warn(message)
  if luatexbase and luatexbase.module_warning then
    luatexbase.module_warning("luanumsolve", message)
  elseif texio and texio.write_nl then
    texio.write_nl("term and log", "Package luanumsolve Warning: " .. message)
  end
end

function O.fatal(message)
  if luatexbase and luatexbase.module_error then luatexbase.module_error("luanumsolve", message)
  else error("luanumsolve: " .. message, 0) end
end

-- Escreve no fluxo do TeX (sem efeito fora do LuaTeX, por exemplo nos testes com texlua).
function O.emit(text)
  if tex and tex.sprint then tex.sprint(text) end
  return text
end

------------------------------------------------------------------ formatação de números

-- Módulo e argumento (radianos, em (-pi, pi]) de a + bi, sem overflow no módulo.
local function polar(re, im)
  local r
  if im == 0 then r = abs(re) elseif re == 0 then r = abs(im)
  else
    local s = max(abs(re), abs(im))
    r = s * sqrt((re / s) ^ 2 + (im / s) ^ 2)
  end
  local theta = (re == 0 and im == 0) and 0.0 or atan2(im, re)
  return r, theta
end
O.polar = polar

-- Estilo de exibição dos complexos: format = "rect" | "polar" | "exp"; unit = "deg" | "rad".
-- Texto vazio usa o padrão (C.DEFAULTS); valor inválido avisa e usa o padrão.
function O.style(format, unit)
  local function pick(value, allowed, default, option)
    if C.blank(value) then return default end
    local v = trim(value):lower()
    if allowed[v] then return v end
    O.warn(option .. " inválido (" .. tostring(value) .. "): usando " .. default)
    return default
  end
  return {format = pick(format, {rect = true, polar = true, exp = true}, C.DEFAULTS.complex_format, "complex-format"),
    unit = pick(unit, {deg = true, rad = true}, C.DEFAULTS.angle_unit, "angle-unit")}
end

-- Ângulo (em radianos) na unidade do estilo; em graus leva o símbolo °.
function O.angle_text(theta, precision, unit)
  if unit == "deg" then return O.formatted(theta * 180 / pi, precision) .. "^{\\circ}" end
  return O.formatted(theta, precision)
end

-- Número (ou complexo) em notação matemática, com `precision` algarismos significativos.
-- style (opcional, de O.style): forma retangular (a + b i), polar (r∠θ) ou exponencial (r e^{iθ});
-- só se aplica a valores complexos (números reais saem sempre como número).
function O.formatted(value, precision, style)
  if type(value) == "table" and value.real ~= nil then
    local re, im = value.real, value.imaginary
    if style and style.format ~= "rect" then
      if not finite(re) or not finite(im) then return "\\text{N/D}" end
      local r, theta = polar(re, im)
      if r == 0 then return "0" end
      local rtext = O.formatted(r, precision)
      if style.format == "polar" then
        return rtext .. "\\angle " .. O.angle_text(theta, precision, style.unit)
      end
      local sign = theta < 0 and "-" or ""
      return rtext .. "\\,e^{" .. sign .. "\\mathrm{i}\\," .. O.angle_text(abs(theta), precision, style.unit) .. "}"
    end
    if im == 0 then return O.formatted(re, precision) end
    local coef = abs(im) == 1 and "" or O.formatted(abs(im), precision) .. "\\,"
    local imtext = coef .. "\\mathrm{i}"
    if re == 0 then return (im < 0 and "-" or "") .. imtext end
    return O.formatted(re, precision) .. (im < 0 and "-" or "+") .. imtext
  end
  if not finite(value) then return "\\text{N/D}" end
  if value == 0 then value = 0.0 end -- nunca exibir "-0"
  local text = string.format("%." .. precision .. "g", value)
  local mantissa, exponent = text:match("^(.-)[eE]([%+%-]?%d+)$")
  if mantissa then return mantissa .. "\\times 10^{" .. tonumber(exponent) .. "}" end
  return text
end

function O.valid_precision(p)
  p = tonumber(p)
  if not p or p ~= p or p % 1 ~= 0 or p < 1 or p > 17 then return C.DEFAULTS.precision end
  return p
end

-- zero-threshold (só exibição): fração de ||x||_inf abaixo da qual uma parte é mostrada como 0.
function O.valid_zero(z)
  if C.blank(z) then return C.DEFAULTS.zero end
  local v = C.parse_number(z)
  if not v or v < 0 or v >= 1 then
    O.warn("zero-threshold inválido (" .. tostring(z) .. "): usando " .. C.DEFAULTS.zero)
    return C.DEFAULTS.zero
  end
  return v
end

-- Cópia da solução para exibição: partes (real/imaginária) com |p| <= tau*||x||_inf viram 0.
-- ||x||_inf usa o maior módulo de parte entre todos os componentes. Não altera a solução
-- (\calcSolutionValue continua devolvendo o valor cru).
function O.for_display(solution, tau)
  if tau == 0 then return solution end
  local norm = 0
  for _, v in ipairs(solution) do
    if type(v) == "table" then norm = max(norm, abs(v.real), abs(v.imaginary)) else norm = max(norm, abs(v)) end
  end
  local cut = tau * norm
  local function chop(p) if abs(p) <= cut then return 0.0 end return p end
  local out = {}
  for i, v in ipairs(solution) do
    if type(v) == "table" then out[i] = {real = chop(v.real), imaginary = chop(v.imaginary)}
    else out[i] = chop(v) end
  end
  return out
end

function O.tex_escape(value)
  local replacements = {["\\"] = "\\textbackslash{}", ["{"] = "\\{", ["}"] = "\\}", ["%"] = "\\%",
    ["#"] = "\\#", ["&"] = "\\&", ["_"] = "\\_", ["$"] = "\\$", ["^"] = "\\textasciicircum{}",
    ["~"] = "\\textasciitilde{}"}
  local text = tostring(value):gsub("[\\{}%%#&_$%^~]", replacements)
  return (text:gsub("[%c]", " "))
end

-- Texto que reproduz exatamente o double (%.17g) e que os leitores do pacote aceitam de volta:
-- real -> C.parse_number; complexo "a+bi" -> leitor de expressões complexas. nil se não finito.
function O.raw(value)
  if type(value) == "table" and value.real ~= nil then
    local re, im = value.real, value.imaginary
    if not finite(re) or not finite(im) then return nil end
    if im == 0 then return O.raw(re) end
    return string.format("%.17g%s%.17gi", re, im < 0 and "-" or "+", abs(im))
  end
  if not finite(value) then return nil end
  return string.format("%.17g", value)
end

------------------------------------------------------------------ textos de exibição

local function solution_components(result, precision, zero, label, style)
  local components = {}
  for index, value in ipairs(O.for_display(result.solution, O.valid_zero(zero))) do
    components[index] = (label and "x_{" .. index .. "}=" or "") .. O.formatted(value, precision, style)
  end
  return components
end

-- layout: "list" (x_1 = ..., x_2 = ...) ou "matrix" (pmatrix). style: de O.style (opcional).
function O.solution_text(result, layout, precision, zero, style)
  if not result then return "\\text{Cálculo não registrado}" end
  if not result.solution then return "\\text{Solução não disponível}" end
  local components = solution_components(result, O.valid_precision(precision or result.precision), zero,
    layout == "list", style)
  if layout == "list" then return table.concat(components, ",\\quad ") end
  if #components == 1 then return components[1] end -- equação (ou sistema 1x1): o valor, sem vetor
  return "\\begin{pmatrix}" .. table.concat(components, "\\\\") .. "\\end{pmatrix}"
end

-- part: "full", "re", "im", "abs" (módulo) ou "arg" (argumento, na unidade do estilo).
function O.component_text(result, index, precision, part, zero, style)
  index = tonumber(index)
  if not (result and result.solution and index and index >= 1 and index <= #result.solution and index % 1 == 0) then
    return "\\text{N/D}"
  end
  style = style or O.style()
  precision = O.valid_precision(precision or result.precision)
  local value = O.for_display(result.solution, O.valid_zero(zero))[index]
  local re = type(value) == "table" and value.real or value
  local im = type(value) == "table" and value.imaginary or 0.0
  if part == "re" then return O.formatted(re, precision) end
  if part == "im" then return O.formatted(im, precision) end
  if part == "abs" or part == "arg" then
    if not finite(re) or not finite(im) then return "\\text{N/D}" end
    local r, theta = polar(re, im)
    if part == "abs" then return O.formatted(r, precision) end
    return O.angle_text(theta, precision, style.unit)
  end
  return O.formatted(value, precision, style)
end

-- Campos numéricos acessíveis por \getResultValue (lista branca).
O.FIELDS = {
  time = true, setup_time = true, total_time = true, residual = true, backward_error = true,
  absolute_error = true, relative_error = true, memory = true, retained_memory = true,
  sampled_peak_memory = true, density = true, rcond = true, growth = true, omega = true,
  rho = true, rho_jacobi = true, iterations = true, nnz = true, dimension = true, swaps = true, refine_steps = true,
  cond = true, det = true, rank = true, rank_aug = true,
}

-- Determinante para exibição: inteiro exato por extenso (até 15 algarismos); fora da faixa do
-- double, m x 10^k a partir de log10|det|.
function O.det_text(result, precision, style)
  precision = O.valid_precision(precision or (result and result.precision))
  if not result then return "\\text{N/D}" end
  local det = result.det
  if type(det) == "table" then return O.formatted(det, precision, style) end
  if det ~= nil then
    if result.det_exact and det % 1 == 0 and abs(det) < 1e15 then return string.format("%.0f", det) end
    return O.formatted(det + 0.0, precision)
  end
  if result.det_log10 then
    local k = math.floor(result.det_log10)
    local m = string.format("%." .. precision .. "g", 10 ^ (result.det_log10 - k))
    local text = m .. "\\times 10^{" .. k .. "}"
    if result.det_sign then return (result.det_sign < 0 and "-" or "") .. text end
    if result.det_arg then -- complexo fora da faixa: |det| e^{i arg}
      return text .. "\\,e^{\\mathrm{i}\\," .. O.angle_text(result.det_arg, precision, (style or O.style()).unit) .. "}"
    end
  end
  return "\\text{N/D}"
end

-- Inversa: matriz inteira (i e j vazios) em pmatrix, ou o elemento (i, j). zero-threshold relativo
-- ao maior elemento da inversa.
function O.inverse_text(result, i, j, precision, zero, style)
  if not result or not result.inverse then return "\\text{N/D}" end
  local inv = result.inverse
  local n = #inv
  precision = O.valid_precision(precision or result.precision)
  local flat = {}
  for r = 1, n do for c = 1, n do flat[#flat + 1] = inv[r][c] end end
  flat = O.for_display(flat, O.valid_zero(zero))
  local function at(r, c) return O.formatted(flat[(r - 1) * n + c], precision, style) end
  if C.blank(i) and C.blank(j) then
    local rows = {}
    for r = 1, n do
      local cells = {}
      for c = 1, n do cells[c] = at(r, c) end
      rows[r] = table.concat(cells, " & ")
    end
    return "\\begin{pmatrix}" .. table.concat(rows, "\\\\") .. "\\end{pmatrix}"
  end
  local r, c = tonumber(i), tonumber(j)
  if not (r and c and r % 1 == 0 and c % 1 == 0 and r >= 1 and c >= 1 and r <= n and c <= n) then
    return "\\text{N/D}"
  end
  return at(r, c)
end

function O.method_value_text(result, field, precision)
  field = trim(field)
  if not O.FIELDS[field] then
    O.warn("Campo desconhecido em \\getResultValue: " .. field)
    return "\\text{campo inválido}"
  end
  return O.formatted(result and result[field], O.valid_precision(precision))
end

-- Define \nome com o vetor solução. Recusa sobrescrever macros que não foram criadas por este pacote.
function O.define_vector(command_name, result, precision, zero, style)
  command_name = trim(command_name)
  if command_name:sub(1, 1) == "\\" then command_name = command_name:sub(2) end
  local protected = token and token.is_defined and token.is_defined(command_name) and not vector_macros[command_name]
  if not C.valid_id(command_name) or command_name:match("^lns@") or protected then
    O.warn("Nome de macro inválido ou já em uso para o vetor: \\" .. command_name)
    return nil, "Nome de macro inválido"
  end
  local text
  if not result or not result.solution then
    text = "\\ensuremath{\\text{Solução não disponível}}"
  else
    local components = solution_components(result, O.valid_precision(precision or result.precision), zero, false, style)
    text = "\\ensuremath{\\begin{pmatrix}" .. table.concat(components, "\\\\") .. "\\end{pmatrix}}"
  end
  vector_macros[command_name] = true
  O.emit("\\expandafter\\gdef\\csname " .. command_name .. "\\endcsname{" .. text .. "}")
  return result
end

------------------------------------------------------------------ publicação

local function yes_no(value) return value and YES or NO end
local function integer(v) return finite(v) and string.format("%d", v) or NA end
local function optional_integer(v) return v and integer(v) or NA end

-- Campos de texto e contagens de um resultado, como pares {Campo, valor TeX}.
local function scalar_fields(result)
  return {
    {"Dim", integer(result.dimension or 0)},
    {"Iterations", optional_integer(result.iterations)},
    {"NNZ", optional_integer(result.nnz)},
    {"Swaps", optional_integer(result.swaps)},
    {"RefineSteps", optional_integer(result.refine_steps)},
    {"Status", O.tex_escape(result.status or "Indefinido")},
    {"Code", O.tex_escape(result.code)},
    {"Method", O.tex_escape(result.method or "Indefinido")},
    {"Storage", O.tex_escape(result.storage or "N/D")},
    {"Dominant", result.dominant == nil and "N/D" or yes_no(result.dominant)},
    {"Converged", yes_no(result.converged)},
    {"HasSolution", result.solution and "1" or "0"},
    {"CacheHit", yes_no(result.cache_hit)},
    {"FactorReused", yes_no(result.factor_reused)},
    {"Permuted", yes_no(result.permuted)},
    {"Rank", optional_integer(result.rank)},
    {"RankAug", optional_integer(result.rank_aug)},
    {"FreeVars", optional_integer(result.free)},
    {"Class", result.class and O.tex_escape(result.class) or NA},
    {"RankExact", result.rank == nil and NA or yes_no(result.rank_exact)},
    {"DetExact", result.det == nil and NA or yes_no(result.det_exact)},
  }
end

-- Determinante cru: inteiro exato por extenso (%.0f, |det| < 2^53) ou %.17g. nil se indisponível.
local function det_raw(result)
  local det = result.det
  if det == nil then return nil end
  if result.det_exact and type(det) == "number" and det % 1 == 0 and abs(det) < 2 ^ 53 then
    return string.format("%.0f", det)
  end
  if type(det) == "table" then return O.raw(det) end
  return O.raw(det + 0.0)
end

-- Sufixos publicados por componente. Arg sem unidade = graus (padrão de angle-unit); \calcSolutionArg
-- escolhe Argdeg ou Argrad conforme a opção angle-unit no momento do uso.
local SUFFIXES = {"", "Re", "Im", "Abs", "Arg", "Argdeg", "Argrad"}

-- Valores crus de cada componente (Sol<i>, Re, Im, Abs, Arg...). Componente não finito, ou que
-- sobrou de uma publicação anterior maior, fica indefinido (\calcSolutionValue mostra N/D).
-- Um valor cru negativo ou complexo, inserido como texto numa expressão, mudaria de sentido pela
-- precedência dos operadores: 2*-3^2 ou 2*0.5-2i. Para esses, publica-se também <campo>@P com o
-- valor entre parênteses, que \calcSolutionValue & cia. usam dentro dos argumentos dos comandos do
-- pacote (\lns@P = @P em \lns@local). Fora deles (\fpeval, \num, \edef), vale o valor sem parênteses.
function O.needs_parentheses(text)
  return text:sub(1, 1) == "-" or text:find("i", 1, true) ~= nil
end

local function component_definitions(identifier, solution, define, undefine)
  local size = 0
  for i, v in ipairs(solution or {}) do
    local re = type(v) == "table" and v.real or v
    local im = type(v) == "table" and v.imaginary or 0.0
    local text, tre, tim = O.raw(v), O.raw(re), O.raw(im)
    if text and tre and tim then
      local r, theta = polar(re, im)
      local deg = O.raw(theta * 180 / pi)
      define("Sol" .. i, text, true); define("Sol" .. i .. "Re", tre, true); define("Sol" .. i .. "Im", tim, true)
      define("Sol" .. i .. "Abs", O.raw(r), true); define("Sol" .. i .. "Arg", deg, true)
      define("Sol" .. i .. "Argdeg", deg, true); define("Sol" .. i .. "Argrad", O.raw(theta), true)
    else
      undefine(i)
    end
    size = i
  end
  for i = size + 1, published_sizes[identifier] or 0 do undefine(i) end
  published_sizes[identifier] = size
  return size
end

-- Publica o resultado como macros globais. Devolve true, ou false se o identificador é inválido.
function O.publish(identifier, result)
  if not (tex and tex.sprint) then return true end
  local defs = {}
  local function undefine_field(field)
    defs[#defs + 1] = "\\global\\expandafter\\let\\csname " .. PREFIX .. identifier .. "@" .. field
      .. "\\endcsname\\lns@undefined"
  end
  -- raw = true: valor cru encadeável; publica também <campo>@P (entre parênteses) ou o apaga
  local function define(field, value, raw)
    defs[#defs + 1] = "\\expandafter\\gdef\\csname " .. PREFIX .. identifier .. "@" .. field .. "\\endcsname{" .. value .. "}"
    if raw then
      if O.needs_parentheses(value) then
        defs[#defs + 1] = "\\expandafter\\gdef\\csname " .. PREFIX .. identifier .. "@" .. field
          .. "@P\\endcsname{(" .. value .. ")}"
      else
        undefine_field(field .. "@P")
      end
    end
  end
  local function undefine(i)
    for _, suffix in ipairs(SUFFIXES) do
      undefine_field("Sol" .. i .. suffix)
      undefine_field("Sol" .. i .. suffix .. "@P")
    end
  end
  for _, pair in ipairs(scalar_fields(result)) do define(pair[1], pair[2]) end
  define("Size", string.format("%d", component_definitions(identifier, result.solution, define, undefine)))
  local det = det_raw(result)
  if det then define("Det", det, true) else undefine_field("Det"); undefine_field("Det@P") end
  -- inversa: Inv<i>:<j> (valores crus); sobras de uma inversa maior publicada antes ficam indefinidas
  local inv, size = result.inverse, 0
  if inv then
    size = #inv
    for r = 1, size do
      for c = 1, size do
        local text = O.raw(inv[r][c])
        if text then define("Inv" .. r .. ":" .. c, text, true)
        else undefine_field("Inv" .. r .. ":" .. c); undefine_field("Inv" .. r .. ":" .. c .. "@P") end
      end
    end
  end
  for r = 1, inverse_sizes[identifier] or 0 do
    for c = 1, inverse_sizes[identifier] do
      if r > size or c > size then undefine_field("Inv" .. r .. ":" .. c); undefine_field("Inv" .. r .. ":" .. c .. "@P") end
    end
  end
  inverse_sizes[identifier] = size
  define("InvSize", string.format("%d", size))
  -- tabela de catcodes com @ letra: \lns@undefined precisa ser um único token
  local cct = luatexbase and luatexbase.registernumber and luatexbase.registernumber("catcodetable@atletter")
  if cct then tex.sprint(cct, table.concat(defs)) else tex.sprint(table.concat(defs)) end
  return true
end

return O
