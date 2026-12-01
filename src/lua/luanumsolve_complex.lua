-- luanumsolve_complex.lua: aritmética complexa e funções elementares (reais e complexas).
-- Parte do pacote luanumsolve. Não depende do TeX.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Um complexo é a tabela {real = a, imaginary = b}. Toda operação verifica overflow e levanta
-- C.raise("nonfinite", ...), que a ponte transforma no código `nonfinite`.

local C = require("luanumsolve_utils")
local X = {}
local EPS, finite, raise = C.EPS, C.finite, C.raise
local abs, max, sqrt = math.abs, math.max, math.sqrt
local atan2 = math.atan2 or math.atan -- Lua 5.3: math.atan(y, x); LuaJIT: math.atan2

function X.complex(real, imaginary)
  imaginary = imaginary or 0
  if not finite(real) or not finite(imaginary) then raise("nonfinite", "Overflow ou número complexo inválido") end
  return {real = real + 0.0, imaginary = imaginary + 0.0}
end
local complex = X.complex

-- Módulo |z| sem overflow intermediário.
function X.magnitude(value)
  local scale = max(abs(value.real), abs(value.imaginary))
  if scale == 0 then return 0 end
  local norm = scale * sqrt((value.real / scale) ^ 2 + (value.imaginary / scale) ^ 2)
  if not finite(norm) then raise("nonfinite", "Overflow no módulo complexo") end
  return norm
end
local magnitude = X.magnitude

-- max |v_i| de um vetor complexo.
function X.norm(vector)
  local norm = 0
  for _, v in ipairs(vector) do norm = max(norm, magnitude(v)) end
  return norm
end

function X.add(l, r) return complex(l.real + r.real, l.imaginary + r.imaginary) end
function X.sub(l, r) return complex(l.real - r.real, l.imaginary - r.imaginary) end
function X.mul(l, r)
  return complex(l.real * r.real - l.imaginary * r.imaginary, l.real * r.imaginary + l.imaginary * r.real)
end
-- Divisão escalada (evita overflow em |r|^2).
function X.div(l, r)
  local scale = max(abs(r.real), abs(r.imaginary))
  if scale == 0 then raise("nonfinite", "Divisão por zero") end
  local re, im = r.real / scale, r.imaginary / scale
  local den = re * re + im * im
  local lr, li = l.real / scale, l.imaginary / scale
  return complex((lr * re + li * im) / den, (li * re - lr * im) / den)
end
function X.neg(v) return complex(-v.real, -v.imaginary) end
local cmul, cdiv = X.mul, X.div

function X.exp(v)
  local s = math.exp(v.real)
  return complex(s * math.cos(v.imaginary), s * math.sin(v.imaginary))
end
function X.log(v)
  local nrm = magnitude(v)
  if nrm == 0 then raise("nonfinite", "Logaritmo de zero") end
  return complex(math.log(nrm), atan2(v.imaginary, v.real))
end
function X.sqrt(v)
  local nrm = magnitude(v)
  if nrm == 0 then return complex(0) end
  local comp = sqrt(nrm / 2 + abs(v.real) / 2)
  if v.real >= 0 then return complex(comp, v.imaginary / (2 * comp)) end
  return complex(abs(v.imaginary) / (2 * comp), v.imaginary < 0 and -comp or comp)
end
-- Expoente inteiro: potência por quadrados (exata para inteiros pequenos); senão exp(w log z).
function X.pow(base, exponent)
  if exponent.imaginary == 0 and exponent.real % 1 == 0 and abs(exponent.real) <= 2147483647 then
    local power, result = abs(exponent.real), complex(1)
    if exponent.real < 0 then base = cdiv(complex(1), base) end
    while power > 0 do
      if power % 2 == 1 then result = cmul(result, base) end
      power = math.floor(power / 2)
      if power > 0 then base = cmul(base, base) end
    end
    return result
  end
  if magnitude(base) == 0 then
    if exponent.imaginary == 0 and exponent.real > 0 then return complex(0) end
    raise("nonfinite", "Potência indefinida na origem")
  end
  return X.exp(cmul(exponent, X.log(base)))
end

------------------------------------------------------------------ funções elementares

local function sinh(v)
  if abs(v) < 1e-5 then return v + v ^ 3 / 6 end
  return math.exp(v) / 2 - math.exp(-v) / 2
end
local function cosh(v) return math.exp(v) / 2 + math.exp(-v) / 2 end
local function csin(v) return complex(math.sin(v.real) * cosh(v.imaginary), math.cos(v.real) * sinh(v.imaginary)) end
local function ccos(v) return complex(math.cos(v.real) * cosh(v.imaginary), -math.sin(v.real) * sinh(v.imaginary)) end
local function ctan(v)
  local c = ccos(v)
  if magnitude(c) <= 16 * EPS then raise("nonfinite", "Polo de tan ou argumento numericamente singular") end
  return cdiv(csin(v), c)
end

-- Funções aceitas nas expressões, por modo (os nomes são os que o usuário escreve).
X.real_functions = {
  sin = math.sin, cos = math.cos, asin = math.asin, acos = math.acos, atan = math.atan,
  exp = math.exp, log = math.log, sqrt = math.sqrt, abs = math.abs, sinh = sinh, cosh = cosh,
  tanh = function(v)
    if abs(v) < 1e-5 then return v - v ^ 3 / 3 end
    local e = math.exp(-2 * abs(v))
    return (v < 0 and -1 or 1) * (1 - e) / (1 + e)
  end,
  tan = function(v)
    if abs(math.cos(v)) <= 16 * EPS then raise("nonfinite", "Polo de tan ou argumento numericamente singular") end
    return math.tan(v)
  end,
}
X.complex_functions = {
  sin = csin, cos = ccos, tan = ctan, exp = X.exp, log = X.log, sqrt = X.sqrt,
  sinh = function(v) return complex(sinh(v.real) * math.cos(v.imaginary), cosh(v.real) * math.sin(v.imaginary)) end,
  cosh = function(v) return complex(cosh(v.real) * math.cos(v.imaginary), sinh(v.real) * math.sin(v.imaginary)) end,
  abs = function(v) return complex(magnitude(v)) end,
  re = function(v) return complex(v.real) end,
  im = function(v) return complex(v.imaginary) end,
  conj = function(v) return complex(v.real, -v.imaginary) end,
  cis = function(v) return X.exp(X.mul(complex(0, 1), v)) end, -- cis(θ) = e^{iθ}, θ em radianos
}

return X
