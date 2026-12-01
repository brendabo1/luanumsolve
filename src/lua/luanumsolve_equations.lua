-- luanumsolve_equations.lua: raiz real por bisseção e raiz complexa por Newton amortecido.
-- Parte do pacote luanumsolve. Não depende do TeX nem do leitor de expressões: recebe funções.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Retorno segue a convenção de luanumsolve_utils: {code, message, x = {raiz}, converged,
-- iterations, residual}. opts: tolerance, limit, mode ("relative"|"absolute"), sample (opcional).

local C = require("luanumsolve_utils")
local X = require("luanumsolve_complex")
local Q = {}
local raise = C.raise
local abs, max = math.abs, math.max
local magnitude = X.magnitude

local CONVERGED, LIMIT = "Convergência atingida", "Não convergiu dentro do limite de iterações"

local function outcome(code, message, root, residual, iterations, converged)
  return {code = code, message = message, x = {root}, residual = residual, iterations = iterations,
    converged = converged}
end

-- f: função real; a < b com f(a) e f(b) de sinais opostos.
function Q.bisection(f, a, b, opts)
  local sample = opts.sample or function() end
  if a >= b then raise("input", "Intervalo exige extremo esquerdo menor que o direito") end
  local left, right = a, b
  local left_value, right_value = f(left), f(right)
  if left_value == 0 then return outcome("ok", "Raiz no extremo esquerdo", left, 0, 0, true) end
  if right_value == 0 then return outcome("ok", "Raiz no extremo direito", right, 0, 0, true) end
  if (left_value > 0) == (right_value > 0) then
    raise("input", "Intervalo sem mudança de sinal; escolha outro intervalo")
  end
  for iteration = 1, opts.limit do
    local middle = left / 2 + right / 2
    local value = f(middle)
    local half = abs(right / 2 - left / 2)
    local width = opts.mode == "absolute" and half or half / max(1, abs(middle))
    sample()
    if value == 0 or (abs(value) <= opts.tolerance and width <= opts.tolerance) then
      return outcome("ok", CONVERGED, middle, abs(value), iteration, true)
    end
    if middle == left or middle == right then
      return outcome("stagnated", "Estagnação ou descontinuidade; resíduo não satisfeito", middle, abs(value),
        iteration, false)
    end
    if iteration == opts.limit then return outcome("limit", LIMIT, middle, abs(value), iteration, false) end
    if (value > 0) == (left_value > 0) then left, left_value = middle, value else right = middle end
  end
end

-- Passo de Newton com amortecimento: divide o passo por 2 até o resíduo diminuir (até 30 vezes).
-- Devolve o novo ponto, f nele e |f|, ou nil se nenhum passo diminuiu o resíduo.
local function damped_step(f, current, direction, residual, tolerance)
  local damping = 1
  for _ = 1, 30 do
    local valid, point, value, norm = pcall(function()
      local p = X.sub(current, X.mul(X.complex(damping), direction))
      local v = f(p)
      return p, v, magnitude(v)
    end)
    if valid and (norm < residual or norm <= tolerance) then return point, value, norm end
    damping = damping / 2
  end
end

-- Menor double normal: abaixo disso o valor é subnormal ou zero (underflow).
local TINY = 2.2250738585072014e-308

-- |f(z)| numericamente nulo é raiz verdadeira ou platô de underflow? Num platô (por exemplo e^z
-- com Re z < -745), f e f' arredondam para 0 numa região inteira, sem raiz perto. Uma raiz isolada
-- tem f' não nula ou, se for múltipla (z^2 em 0), f não nula num ponto vizinho.
local function underflow_plateau(f, df, z)
  local ok_slope, slope = pcall(df, z)
  if ok_slope and magnitude(slope) > TINY then return false end
  local h = math.sqrt(C.EPS) * max(1, magnitude(z))
  local ok_near, near = pcall(f, X.add(z, X.complex(h)))
  return ok_near and magnitude(near) <= TINY
end

local UNDERFLOW = "Newton se afastou para uma região em que f(z) e f'(z) são numericamente nulas "
  .. "(underflow): não há raiz verificável; escolha outra estimativa inicial"

-- f, df: funções complexas; z0: complexo.
function Q.newton(f, df, z0, opts)
  local sample = opts.sample or function() end
  -- resíduo (quase) nulo: confirma que não é um platô de underflow antes de aceitar a raiz
  local function accept(z, residual, iteration, message)
    if residual <= TINY and underflow_plateau(f, df, z) then
      return {code = "diverged", message = UNDERFLOW, residual = residual, iterations = iteration, converged = false}
    end
    return outcome("ok", message, z, residual, iteration, true)
  end
  local current = z0
  local value = f(current)
  local residual = magnitude(value)
  if residual == 0 then return accept(current, 0, 0, "Raiz na estimativa inicial") end
  for iteration = 1, opts.limit do
    local slope = df(current)
    if magnitude(slope) == 0 then raise("singular", "Derivada nula; escolha outra estimativa inicial") end
    local point, point_value, point_residual = damped_step(f, current, X.div(value, slope), residual, opts.tolerance)
    if not point then
      return outcome("stagnated", "Newton estagnou; escolha outra estimativa inicial", current, residual, iteration, false)
    end
    local change = magnitude(X.sub(point, current))
    current, value, residual = point, point_value, point_residual
    if opts.mode == "relative" then change = change / max(1, magnitude(current)) end
    sample()
    if residual == 0 or (residual <= opts.tolerance and change <= opts.tolerance) then
      return accept(current, residual, iteration, CONVERGED)
    end
    if iteration == opts.limit then return outcome("limit", LIMIT, current, residual, iteration, false) end
  end
end

return Q
