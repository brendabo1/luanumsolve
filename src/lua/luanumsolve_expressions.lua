-- luanumsolve_expressions.lua: leitura de expressões reais e complexas ("x^2 = 2", "10*exp(i*pi/6)").
-- Parte do pacote luanumsolve. Não depende do TeX.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Três etapas: tokenize (texto -> tokens, com multiplicação implícita: 2x, 3(x+1), 2pi),
-- parse (tokens -> árvore, por precedência) e evaluate (árvore -> valor). Erros de escrita
-- são error(texto, 0) (código `input` na ponte); erros de domínio são C.raise("nonfinite").
--
-- Derivada automática (E.dual): a mesma árvore é avaliada com números duais (valor, derivada),
-- aplicando a regra de cada operação e função (diferenciação no modo direto). Não é diferença
-- finita: a derivada sai com a precisão do próprio valor.
--
-- Ângulos: `deg` = pi/180 (cis(30deg), sin(45deg)); o sufixo ° converte graus em radianos
-- (sin(30°)). Forma polar (só complexos): r∠θ = r·e^{iθ}, com θ SEMPRE em graus, como nas
-- calculadoras de engenharia: 10∠30 e 10∠30° são o mesmo número. Para radianos, use cis(θ).

local C = require("luanumsolve_utils")
local X = require("luanumsolve_complex")
local E = {}
local finite, trim, raise = C.finite, C.trim, C.raise
local complex = X.complex

local MAX_LENGTH, MAX_TOKENS, MAX_DEPTH = 4096, 512, 64
local ANGLE, DEGREE = "\226\136\160", "\194\176" -- "∠" e "°" em UTF-8
local DEG = math.pi / 180
local PRECEDENCE = {["+"] = 10, ["-"] = 10, ["*"] = 20, ["/"] = 20, ["∠"] = 20, ["^"] = 30}
-- r∠θ (θ em graus) = r·e^{iθ·pi/180}
local function polar_angle(r, theta)
  return X.mul(r, X.exp(X.mul(complex(0, 1), X.mul(theta, complex(DEG)))))
end
local COMPLEX_OPERATION = {["+"] = X.add, ["-"] = X.sub, ["*"] = X.mul, ["/"] = X.div, ["^"] = X.pow,
  ["∠"] = polar_angle}

------------------------------------------------------------------ tokens

local function tokenize(text, functions)
  local tokens, position = {}, 1
  while position <= #text do
    local remaining = text:sub(position)
    local spaces = remaining:match("^%s+")
    if spaces then
      position = position + #spaces
    else
      local number = remaining:match("^%d+%.?%d*[eE][%+%-]?%d+") or remaining:match("^%.%d+[eE][%+%-]?%d+")
        or remaining:match("^%d+%.?%d*") or remaining:match("^%.%d+")
      local name = not number and remaining:match("^[A-Za-z][A-Za-z0-9_]*")
      local special = not number and not name and ((remaining:sub(1, 3) == ANGLE and ANGLE)
        or (remaining:sub(1, 2) == DEGREE and DEGREE))
      local symbol = number or name or special or remaining:sub(1, 1)
      if special then
        tokens[#tokens + 1] = {kind = special == ANGLE and "∠" or "°"}
        if #tokens > MAX_TOKENS then error("Expressão excede " .. MAX_TOKENS .. " tokens", 0) end
        position = position + #symbol
        goto continue
      end
      if not number and not name and not symbol:match("^[%+%-%*/%^%(%)=]$") then
        error("Caractere não permitido na expressão", 0)
      end
      local previous = tokens[#tokens]
      local implicit = previous and (previous.kind == "number" or previous.kind == "name" and not functions[previous.value]
        or previous.kind == ")")
      if number then
        local value = tonumber(number)
        if not finite(value) then error("Número não finito na expressão", 0) end
        if previous and previous.kind == ")" then tokens[#tokens + 1] = {kind = "*"} end
        tokens[#tokens + 1] = {kind = "number", value = value + 0.0}
      elseif name then
        if implicit then tokens[#tokens + 1] = {kind = "*"} end -- 2x, 2pi, 2i, 2sin(x), (x+1)x
        tokens[#tokens + 1] = {kind = "name", value = name}
      else
        if symbol == "(" and implicit then tokens[#tokens + 1] = {kind = "*"} end
        tokens[#tokens + 1] = {kind = symbol}
      end
      if #tokens > MAX_TOKENS then error("Expressão excede " .. MAX_TOKENS .. " tokens", 0) end
      position = position + #symbol
    end
    ::continue::
  end
  tokens[#tokens + 1] = {kind = "end"}
  return tokens
end

------------------------------------------------------------------ árvore

-- mode: {complex = bool, variable = bool, equation = bool, functions = tabela}
local function parse(tokens, mode)
  local cursor, depth = 1, 0
  local function take(kind)
    local token = tokens[cursor]
    if token.kind ~= kind then error("Sintaxe inválida na expressão", 0) end
    cursor = cursor + 1
    return token
  end
  local expression
  local function name_node(value)
    if value == "pi" or value == "e" or value == "deg" or (mode.complex and value == "i") then
      if value == "i" then return {kind = "constant", value = complex(0, 1)} end
      local v = (value == "pi" and math.pi) or (value == "deg" and DEG) or math.exp(1)
      return {kind = "constant", value = mode.complex and complex(v) or v}
    end
    if mode.variable and (value == "x" or (mode.complex and value == "z")) then return {kind = "variable"} end
    if mode.functions[value] then
      take("(")
      local node = {kind = "function", name = value, action = mode.functions[value], child = expression(0)}
      take(")")
      return node
    end
    error("Nome ou função não permitido na expressão", 0)
  end
  local function operand()
    local token = tokens[cursor]
    cursor = cursor + 1
    if token.kind == "number" then
      return {kind = "constant", value = mode.complex and complex(token.value) or token.value}
    elseif token.kind == "name" then
      return name_node(token.value)
    elseif token.kind == "+" or token.kind == "-" then
      return {kind = token.kind == "-" and "negate" or "positive", child = expression(25)}
    elseif token.kind == "(" then
      local node = expression(0)
      take(")")
      return node
    end
    error("Operando ausente na expressão", 0)
  end
  expression = function(minimum)
    depth = depth + 1
    if depth > MAX_DEPTH then error("Expressão excessivamente aninhada", 0) end
    local node = operand()
    while tokens[cursor].kind == "°" do         -- sufixo de graus: 30° = 30·pi/180
      cursor = cursor + 1
      node = {kind = "degree", child = node}
    end
    while true do
      local operator = tokens[cursor].kind
      local precedence = PRECEDENCE[operator]
      if not precedence or precedence < minimum then break end
      if operator == "∠" and not mode.complex then
        error("O operador ∠ (forma polar) só vale em números complexos", 0)
      end
      cursor = cursor + 1
      node = {kind = operator, left = node, right = expression(operator == "^" and precedence or precedence + 1)}
    end
    depth = depth - 1
    return node
  end
  local tree = expression(0)
  if tokens[cursor].kind == "=" and mode.equation then -- f = g vira f - g
    cursor = cursor + 1
    tree = {kind = "-", left = tree, right = expression(0)}
  end
  take("end")
  return tree
end

------------------------------------------------------------------ avaliação

local function real_operation(kind, left, right)
  if kind == "+" then return left + right end
  if kind == "-" then return left - right end
  if kind == "*" then return left * right end
  if kind == "/" then
    if right == 0 then raise("nonfinite", "Divisão por zero na expressão") end
    return left / right
  end
  return left ^ right
end

local function evaluate(node, variable, complex_mode)
  if node.kind == "constant" then return node.value end
  if node.kind == "variable" then return variable end
  local value
  if node.kind == "∠" and node.right.kind == "degree" then
    -- 10∠30°: o ° só marca a unidade, que no ∠ já é grau
    return polar_angle(evaluate(node.left, variable, complex_mode), evaluate(node.right.child, variable, complex_mode))
  end
  if node.kind == "degree" then
    local v = evaluate(node.child, variable, complex_mode)
    value = complex_mode and X.mul(v, complex(DEG)) or v * DEG
  elseif node.child then
    local child = evaluate(node.child, variable, complex_mode)
    if node.kind == "function" then value = node.action(child)
    elseif node.kind == "positive" then value = child
    else value = complex_mode and X.neg(child) or -child end
  else
    local left, right = evaluate(node.left, variable, complex_mode), evaluate(node.right, variable, complex_mode)
    value = complex_mode and COMPLEX_OPERATION[node.kind](left, right) or real_operation(node.kind, left, right)
  end
  if not complex_mode and not finite(value) then raise("nonfinite", "Expressão fora do domínio real ou overflow") end
  return value
end

------------------------------------------------------------------ derivada automática

-- Aritmética de cada modo, para escrever as regras de derivação uma vez só.
local REAL = {
  add = function(a, b) return a + b end, sub = function(a, b) return a - b end,
  mul = function(a, b) return a * b end, neg = function(a) return -a end,
  div = function(a, b)
    if b == 0 then raise("nonfinite", "Divisão por zero na expressão") end
    return a / b
  end,
  pow = function(a, b) return a ^ b end, log = math.log, const = function(c) return c end,
  is_zero = function(a) return a == 0 end, f = X.real_functions,
}
local COMPLEX = {
  add = X.add, sub = X.sub, mul = X.mul, neg = X.neg, div = X.div, pow = X.pow, log = X.log,
  const = function(c) return complex(c) end,
  is_zero = function(a) return a.real == 0 and a.imaginary == 0 end, f = X.complex_functions,
}

-- f'(u) de cada função (a regra da cadeia multiplica por u'). Funções que não são holomorfas
-- (abs, re, im, conj no modo complexo) não têm derivada complexa: são recusadas antes do cálculo.
local function real_sign(u)
  if u == 0 then raise("nonfinite", "Derivada de abs indefinida em 0") end
  return u > 0 and 1 or -1
end
local DERIVATIVE = {
  [REAL] = {
    sin = math.cos, cos = function(u) return -math.sin(u) end,
    tan = function(u) local c = math.cos(u) return 1 / (c * c) end,
    asin = function(u) return 1 / math.sqrt(1 - u * u) end,
    acos = function(u) return -1 / math.sqrt(1 - u * u) end,
    atan = function(u) return 1 / (1 + u * u) end,
    exp = math.exp, log = function(u) return REAL.div(1, u) end,
    sqrt = function(u) return REAL.div(1, 2 * math.sqrt(u)) end,
    abs = real_sign,
    sinh = function(u) return X.real_functions.cosh(u) end,
    cosh = function(u) return X.real_functions.sinh(u) end,
    tanh = function(u) local t = X.real_functions.tanh(u) return 1 - t * t end,
  },
  [COMPLEX] = {
    sin = function(u) return X.complex_functions.cos(u) end,
    cos = function(u) return X.neg(X.complex_functions.sin(u)) end,
    tan = function(u) local c = X.complex_functions.cos(u) return X.div(complex(1), X.mul(c, c)) end,
    exp = X.exp, log = function(u) return X.div(complex(1), u) end,
    sqrt = function(u) return X.div(complex(1), X.mul(complex(2), X.sqrt(u))) end,
    sinh = function(u) return X.complex_functions.cosh(u) end,
    cosh = function(u) return X.complex_functions.sinh(u) end,
    cis = function(u) return X.mul(complex(0, 1), X.complex_functions.cis(u)) end,
  },
}

-- Avalia o nó e sua derivada em relação à variável. Devolve valor, derivada.
local function dual(node, x, A)
  local kind = node.kind
  if kind == "constant" then return node.value, A.const(0) end
  if kind == "variable" then return x, A.const(1) end
  if kind == "positive" then return dual(node.child, x, A) end
  if kind == "negate" then
    local v, d = dual(node.child, x, A)
    return A.neg(v), A.neg(d)
  end
  if kind == "degree" then
    local v, d = dual(node.child, x, A)
    return A.mul(v, A.const(DEG)), A.mul(d, A.const(DEG))
  end
  if kind == "function" then
    local u, du = dual(node.child, x, A)
    return node.action(u), A.mul(DERIVATIVE[A][node.name](u), du)
  end
  if kind == "∠" then                          -- r∠θ = r·e^{iθ·pi/180}
    local r, dr = dual(node.left, x, A)
    local angle = node.right.kind == "degree" and node.right.child or node.right
    local t, dt = dual(angle, x, A)
    local e = X.exp(X.mul(complex(0, 1), X.mul(t, complex(DEG))))
    local de = X.mul(e, X.mul(complex(0, DEG), dt))
    return X.mul(r, e), X.add(X.mul(dr, e), X.mul(r, de))
  end
  local a, da = dual(node.left, x, A)
  local b, db = dual(node.right, x, A)
  if kind == "+" then return A.add(a, b), A.add(da, db) end
  if kind == "-" then return A.sub(a, b), A.sub(da, db) end
  if kind == "*" then return A.mul(a, b), A.add(A.mul(da, b), A.mul(a, db)) end
  if kind == "/" then
    local v = A.div(a, b)
    return v, A.div(A.sub(A.mul(da, b), A.mul(a, db)), A.mul(b, b))
  end
  -- potência: expoente constante -> b·a^(b-1)·a'; senão a^b·(b'·log a + b·a'/a)
  local v = A.pow(a, b)
  if A.is_zero(db) then
    if A.is_zero(da) then return v, A.const(0) end
    return v, A.mul(A.mul(b, A.pow(a, A.sub(b, A.const(1)))), da)
  end
  return v, A.mul(v, A.add(A.mul(db, A.log(a)), A.div(A.mul(b, da), a)))
end

local NOT_HOLOMORPHIC = {abs = true, re = true, im = true, conj = true}
local function check_differentiable(node, complex_mode)
  if not node then return end
  if node.kind == "function" and complex_mode and NOT_HOLOMORPHIC[node.name] then
    error("A derivada automática não se aplica a " .. node.name .. "(): a função não é derivável no sentido "
      .. "complexo. Informe f'(z) no comando", 0)
  end
  check_differentiable(node.child, complex_mode)
  check_differentiable(node.left, complex_mode)
  check_differentiable(node.right, complex_mode)
end

------------------------------------------------------------------ interface

-- Devolve uma função f(variável). complex_mode: números complexos e `i`; allow_variable: aceita
-- x (e z no modo complexo); allow_equation: aceita "lado = lado" (vira lado - lado).
function E.expression(text, complex_mode, allow_variable, allow_equation)
  text = trim(text)
  if text == "" or #text > MAX_LENGTH then error("Expressão vazia ou maior que " .. MAX_LENGTH .. " caracteres", 0) end
  local functions = complex_mode and X.complex_functions or X.real_functions
  local tree = parse(tokenize(text, functions), {complex = complex_mode, variable = allow_variable,
    equation = allow_equation, functions = functions})
  return function(variable) return evaluate(tree, variable, complex_mode) end
end

-- Valor e derivada de f na variável: devolve g(x) -> f(x), f'(x). Mesmo texto aceito por
-- E.expression (com variável). Funções não holomorfas no modo complexo dão erro de entrada.
function E.dual(text, complex_mode, allow_equation)
  text = trim(text)
  if text == "" or #text > MAX_LENGTH then error("Expressão vazia ou maior que " .. MAX_LENGTH .. " caracteres", 0) end
  local functions = complex_mode and X.complex_functions or X.real_functions
  local tree = parse(tokenize(text, functions), {complex = complex_mode, variable = true,
    equation = allow_equation, functions = functions})
  check_differentiable(tree, complex_mode)
  local A = complex_mode and COMPLEX or REAL
  return function(x)
    local v, d = dual(tree, x, A)
    if not complex_mode and (not finite(v) or not finite(d)) then
      raise("nonfinite", "Expressão ou derivada fora do domínio real ou overflow")
    end
    return v, d
  end
end

-- Valor de uma expressão sem variável (constante real ou complexa).
function E.constant(text, complex_mode) return E.expression(text, complex_mode, false, false)() end

return E
