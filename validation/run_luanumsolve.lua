-- Roda o banco de casos (validation/cases.lua) pelo luanumsolve e grava validation/results/luanumsolve.json.
-- Uso (na raiz do repositorio): texlua validation/run_luanumsolve.lua
-- Os casos passam pela mesma porta que o documento usa (luanumsolve_bridge: texto -> resultado),
-- entao a leitura da matriz, o equilibrio, o diagnostico e o codigo sao exercitados de ponta a ponta.
package.path = "./src/lua/?.lua;./validation/?.lua;" .. package.path
tex = {sprint = function() end}               -- a publicacao em macros nao interessa aqui
local api = require("luanumsolve_bridge")
local cases = dofile("validation/cases.lua")

local OPTS = {warnings = "false"}
local function opts_with(extra)
  local o = {warnings = "false"}
  for k, v in pairs(extra or {}) do o[k] = v end
  return o
end

------------------------------------------------------------------ JSON minimo
local function jstr(s)
  return '"' .. tostring(s):gsub('[%c"\\]', function(c)
    if c == '"' then return '\\"' elseif c == "\\" then return "\\\\" end
    return string.format("\\u%04x", c:byte())
  end) .. '"'
end
local function num(v)
  if type(v) ~= "number" or v ~= v or v == math.huge or v == -math.huge then return nil end
  return string.format("%.17g", v)
end
local function encode(v)
  local t = type(v)
  if v == nil then return "null" end
  if t == "boolean" then return v and "true" or "false" end
  if t == "number" then local s = num(v); return s and jstr(s) or "null" end -- numeros como texto: ida e volta exata
  if t == "string" then return jstr(v) end
  if v.real ~= nil then return "[" .. encode(v.real) .. "," .. encode(v.imaginary) .. "]" end
  if #v > 0 or next(v) == nil then
    local parts = {}
    for i = 1, #v do parts[i] = encode(v[i]) end
    return "[" .. table.concat(parts, ",") .. "]"
  end
  local keys = {}
  for k in pairs(v) do keys[#keys + 1] = k end
  table.sort(keys)
  local parts = {}
  for _, k in ipairs(keys) do parts[#parts + 1] = jstr(k) .. ":" .. encode(v[k]) end
  return "{" .. table.concat(parts, ",") .. "}"
end

------------------------------------------------------------------ execucao dos casos
local function pick(r)
  return {
    code = r.code, status = r.status, x = r.solution, iterations = r.iterations, rcond = r.rcond,
    growth = r.growth, refine_steps = r.refine_steps, swaps = r.swaps, omega = r.omega,
    rho_jacobi = r.rho_jacobi, residual = r.residual, backward_error = r.backward_error,
    permuted = r.permuted, time = r.total_time, warning = r.warning,
    -- classificacao, determinante e inversa (CT-31 a CT-33)
    class = r.class, rank = r.rank, rank_aug = r.rank_aug, free = r.free, rank_exact = r.rank_exact,
    det = r.det, det_exact = r.det_exact, det_log10 = r.det_log10, det_sign = r.det_sign,
    inverse = r.inverse, cond = r.cond,
  }
end

local results = {}
for _, c in ipairs(cases) do
  api.clear_cache()
  local r
  if c.kind == "linear" or c.kind == "invalid" or c.kind == "classify" or c.kind == "det" or c.kind == "expr" then
    r = api.compute(c.id, c.method, c.A, c.b, "", "", "", opts_with(c.opts))
  elseif c.kind == "inverse" then
    r = api.compute_inverse(c.id, c.A, OPTS)
  elseif c.kind == "iterative" then
    r = api.compute(c.id, c.method, c.A, c.b, "", c.tol, c.limit, opts_with(c.opts))
  elseif c.kind == "bisection" then
    r = api.compute_real_equation(c.id, c.f, c.a, c.b, c.tol, c.limit, OPTS)
  elseif c.kind == "newton" then
    r = api.compute_complex_equation(c.id, c.f, c.df, c.z0, c.tol, c.limit, OPTS)
  elseif c.kind == "complex" then
    r = api.compute_complex_system(c.id, c.method, c.A, c.b, "", "", "", OPTS)
  end
  results[c.id] = pick(r or {code = "error", status = "caso sem resultado"})
end

------------------------------------------------------------------ saida
local env = {
  tool = "luanumsolve", version = api.version, lua = _VERSION,
  luatex = status and status.luatex_version and string.format("%d.%d", status.luatex_version // 100,
    status.luatex_version % 100) .. "." .. tostring(status.luatex_revision or "") or "?",
}
os.execute(package.config:sub(1, 1) == "\\" and "if not exist validation\\results mkdir validation\\results"
  or "mkdir -p validation/results")
local fh = assert(io.open("validation/results/luanumsolve.json", "w"))
fh:write(encode({env = env, results = results}), "\n")
fh:close()
local count = 0
for _ in pairs(results) do count = count + 1 end
print(string.format("luanumsolve: %d casos gravados em validation/results/luanumsolve.json", count))
