-- luanumsolve_bridge.lua: ponto de entrada do pacote (chamado pelo luanumsolve.sty).
-- Parte do pacote luanumsolve.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Camadas (dependências em um só sentido):
--   luanumsolve.sty -> bridge -> input (leitura) / output (TeX)
--                             -> direct_solvers, iterative_solvers, equations, complex_systems
--                             -> expressions -> complex -> utils
-- A ponte guarda o estado do documento (resultados, sistemas preparados), roda cada cálculo
-- protegido por pcall e traduz o retorno dos módulos numéricos no resultado publicado.
--
-- Comandos do .sty -> entradas desta ponte: \solveSystem -> api.solve_system, \prepareSystem ->
-- api.prepare_system, \solvePreparedSystem -> api.solve_prepared, \computeInverse -> api.inverse,
-- \solveEquation -> api.solve_equation. Elas leem as chaves (method, field, format, size, reference,
-- interval, start, derivative) e despacham para as funções por caminho (api.compute, api.compute_complex_system,
-- api.prepare, api.prepare_complex, api.compute_prepared..., api.compute_inverse..., api.compute_..._equation),
-- que continuam expostas para os testes e a validação.
--
-- Resultado publicado (api.results[id]), lido por \getResult..., \getSystem..., \getMethod...,
-- \getSolution... e \calcSolution...:
--   code, status                código (C.CODES) e mensagem
--   method, dimension           nome do método e ordem do sistema
--   solution, converged         solução (se houver) e se o método convergiu
--   precision                   precisão de exibição em vigor no cálculo
--   iterations, residual, backward_error, absolute_error, relative_error
--   rcond, growth, swaps, refine_steps, warning               (métodos diretos)
--   cond (1/rcond), det, det_exact, det_log10, det_sign, det_arg (determinante; diretos)
--   rank, rank_aug, rank_exact, class, free                   (classificação pelo posto; diretos)
--   inverse                                    (\computeInverse: A^-1)
--   omega, rho, rho_jacobi, permuted                          (métodos iterativos)
--   nnz, density, dominant, storage, cache_hit, factor_reused (estrutura e reaproveitamento)
--   time, setup_time, total_time, memory, sampled_peak_memory, retained_memory (medições)

local C = require("luanumsolve_utils")
local D = require("luanumsolve_direct_solvers")
local I = require("luanumsolve_iterative_solvers")
local Q = require("luanumsolve_equations")
local K = require("luanumsolve_complex_systems")
local X = require("luanumsolve_complex")
local E = require("luanumsolve_expressions")
local In = require("luanumsolve_input")
local O = require("luanumsolve_output")

local api = {results = {}, systems = {}, version = "1.0.1"}
local finite, trim, valid_id = C.finite, C.trim, C.valid_id
local max, abs = math.max, math.abs
local warn, fatal = O.warn, O.fatal

local last_system -- último sistema lido por \solveSystem (evita reler a mesma matriz)

local function lookup(id) return api.results[id] end

------------------------------------------------------------------ publicação e avisos

local function publish(identifier, result)
  if not valid_id(identifier) then
    warn("Identificador inválido.")
    return nil, "Identificador inválido"
  end
  if not C.CODES[result.code] then -- bug interno: nenhum caminho deveria publicar código fora da lista
    warn("Erro interno: código de resultado desconhecido (" .. tostring(result.code) .. ") em " .. identifier)
    result.code, result.converged, result.solution = "error", false, nil
  end
  api.results[identifier] = result
  O.publish(identifier, result)
  return result
end

local function report(identifier, result, config)
  if result.warning and result.solution and config.warnings then warn(tostring(identifier) .. ": " .. result.warning) end
  local has = result.solution or result.inverse
  local failed = not has or not result.converged or result.code == "illcond"
  if not failed then return end
  local message = tostring(identifier) .. ": " .. tostring(result.status)
  if config.strict and not has then fatal(message) end
  if config.warnings then warn(message) end
end

-- Copia o retorno de um módulo numérico (convenção de luanumsolve_utils) para o resultado.
local INDICATORS = {"iterations", "residual", "backward_error", "rcond", "growth", "swaps", "refine_steps",
  "warning", "omega", "rho", "rho_jacobi", "dominant", "nnz", "density", "storage", "permuted",
  "det", "det_log10", "det_sign", "det_arg"}
local function absorb(result, out)
  result.code, result.status = out.code, out.message
  for _, key in ipairs(INDICATORS) do
    if out[key] ~= nil then result[key] = out[key] end
  end
  result.solution = out.x
  if out.x == nil then result.converged = false
  elseif out.converged == nil then result.converged = true
  else result.converged = out.converged end
end

------------------------------------------------------------------ execução protegida

-- Erro levantado dentro de um cálculo: C.raise (código e mensagem), error(texto, 0) (entrada do
-- usuário: `input`) ou erro com posição de arquivo (bug: `error` e "Erro interno").
local function absorb_failure(result, failure)
  result.solution, result.converged = nil, false
  if type(failure) == "table" and C.CODES[failure.code] then
    result.code, result.status = failure.code, tostring(failure.message)
    return
  end
  local text = tostring(failure)
  if text:match("^[^:\n]+:%d+:") then
    text = "Erro interno: " .. text
    warn(text)
    result.code = "error"
  else
    result.code = "input"
  end
  result.status = text
end

local function measure_memory(result, config, before, peak)
  result.memory = collectgarbage("count") - before
  result.sampled_peak_memory = peak - before
  if config.profile then
    collectgarbage("collect")
    result.retained_memory = collectgarbage("count") - before
  end
end

-- Recusa o cálculo se alguma entrada usa \calcSolutionValue de um valor indisponível.
local function refuse_unavailable(identifier, method, options, missing)
  local result = {dimension = 0, method = method, status = missing, code = "input", converged = false}
  if not publish(identifier, result) then return result end
  if options and trim(options.strict or "") == "true" then fatal(identifier .. ": " .. missing)
  elseif not options or trim(options.warnings or "true") ~= "false" then warn(identifier .. ": " .. missing) end
  return result
end

-- Roda `body(result, config, sample)` protegido, mede tempo e memória, publica e avisa.
-- inputs: textos do usuário (matriz, vetor, expressão...) a verificar quanto a valor indisponível.
local function run(identifier, method, tolerance, limit, options, body, inputs)
  local started = os.clock()
  local texts = {tolerance or "", limit or "", options and options.x0 or ""}
  for _, t in ipairs(inputs or {}) do texts[#texts + 1] = t end
  local missing = In.unavailable_reference(texts, lookup)
  if missing then return refuse_unavailable(identifier, method, options, missing) end
  local config, config_error = In.options(options, tolerance, limit)
  local result = {dimension = 0, method = method, status = config_error or "Método desconhecido", code = "input"}
  if not config or not valid_id(identifier) then return publish(identifier, result) end
  if config.profile then collectgarbage("collect") end
  local memory_before = collectgarbage("count")
  local peak = memory_before
  local function sample() peak = max(peak, collectgarbage("count")) end
  result.precision = config.precision
  local ok, failure = pcall(body, result, config, sample)
  if not ok then absorb_failure(result, failure) end
  sample()
  measure_memory(result, config, memory_before, peak)
  result.total_time = os.clock() - started
  if config.deterministic then
    result.time, result.setup_time, result.total_time = nil, nil, nil
    result.memory, result.sampled_peak_memory, result.retained_memory = nil, nil, nil
  end
  publish(identifier, result)
  report(identifier, result, config)
  return result
end

------------------------------------------------------------------ sistemas reais

local ITERATIVE_ID = {Jacobi = "jacobi", ["Gauss-Seidel"] = "gauss-seidel", SOR = "sor", SSOR = "ssor"}

local function dense_of(system, config)
  if system.dense then return system.dense end
  if system.n > config.max_dimension then
    return nil, "Método direto exige matriz densa: dimensão excede max-dimension"
  end
  system.dense = I.csr_to_dense(system.csr)
  return system.dense
end

local function residual_dense(dense, x, b)
  local r = 0
  for i = 1, #dense do r = max(r, abs(D.residual_dot2(dense[i], x, b[i], #dense))) end
  return r
end

-- LU guarda o fator no sistema preparado e o reaproveita enquanto o equilíbrio não mudar.
local function lu_out(result, system, dense, config)
  local F = system.factor
  if F and system.factor_key ~= config.equilibrate then F = nil end
  result.factor_reused = F ~= nil
  if not F then
    local failure
    F, failure = D.lu_factor(dense, {equilibrate = config.equilibrate})
    if not F then return failure end
    system.factor, system.factor_key = F, config.equilibrate
  end
  return D.lu_solve(F, system.rhs, {refine = config.refine})
end

-- Cholesky real: o fator fica no sistema (por equilíbrio), como na LU, para sistemas preparados.
local function cholesky_out(result, system, dense, config)
  local key = config.equilibrate
  local F = system.cholesky_factor
  if F and system.cholesky_key ~= key then F = nil end
  result.factor_reused = F ~= nil
  if not F then
    local failure
    F, failure = D.cholesky_factor(dense, {equilibrate = key})
    if not F then return failure end
    system.cholesky_factor, system.cholesky_key = F, key
  end
  return D.lu_solve(F, system.rhs, {refine = config.refine})
end

-- Até esta ordem, um sistema resolvido de entradas inteiras ganha o determinante exato (Bareiss);
-- num sistema singular, a classificação exata vale até CLASSIFY_EXACT_MAX (depois: posto numérico).
local DET_EXACT_MAX, CLASSIFY_EXACT_MAX = 12, 40

-- Classificação pelo posto, determinante e número de condição de um método direto. M: módulo
-- numérico com classify (D para reais, K para complexos); zero: determinante nulo nesse módulo.
local function classify_direct(result, dense, rhs, n, M, zero)
  M, zero = M or D, zero or 0.0
  if result.rcond and result.rcond > 0 then result.cond = 1 / result.rcond end
  local info
  if result.code == "singular" then
    info = M.classify(dense, rhs, {exact_max = CLASSIFY_EXACT_MAX})
    result.status = tostring(result.status) .. "; " .. D.classification_text(info, n)
    if not info.det then result.det = zero end -- posto numérico < n: determinante numericamente nulo
  elseif result.solution and n <= DET_EXACT_MAX then
    info = M.classify(dense, rhs, {exact_max = DET_EXACT_MAX})
    if not info.exact then info = nil end
  end
  if info then
    result.rank, result.rank_aug, result.rank_exact = info.rank, info.rank_aug, info.exact
    result.class, result.free = info.class, info.free
    if info.det then result.det, result.det_exact, result.det_log10 = info.det, true, nil end
  elseif result.solution then
    result.rank, result.rank_aug, result.rank_exact, result.class, result.free = n, n, false, "determinado", 0
  end
end

local function solve_direct(result, system, name, config, sample)
  local dense, message = dense_of(system, config)
  if not dense then result.status, result.code = message, "dimension"; return end
  result.storage = "dense"
  local out
  if name == "Gauss" then out = D.gauss(dense, system.rhs, {equilibrate = config.equilibrate, refine = config.refine})
  elseif name == "Cholesky" then out = cholesky_out(result, system, dense, config)
  else out = lu_out(result, system, dense, config) end
  sample()
  absorb(result, out)
  if out.x then
    result.iterations = 0
    result.residual = residual_dense(dense, out.x, system.rhs)
  end
  if name ~= "Cholesky" or out.x then classify_direct(result, dense, system.rhs, system.n) end
end

-- Iterativos: sempre CSR; linhas com zero na diagonal são reordenadas antes.
local function solve_iterative(result, system, name, config, sample)
  result.storage = "csr"
  local csr, rhs = system.csr, system.rhs
  local fixed, permutation = I.fix_diagonal(csr)
  if not fixed then result.status, result.code = permutation, "singular"; return end
  if permutation then
    local permuted = {}
    for j = 1, system.n do permuted[j] = rhs[permutation[j]] end
    csr, rhs, result.permuted = fixed, permuted, true
  end
  local x0
  if config.x0 ~= "" then
    local message
    x0, message = In.vector(config.x0, system.n)
    if not x0 then result.status, result.code = "Chute inicial inválido: " .. message, "dimension"; return end
  end
  local out = I.solve(csr, rhs, {method = ITERATIVE_ID[name], omega = config.omega, tolerance = config.tolerance,
    limit = config.limit, mode = config.mode, x0 = x0, time_limit = config.time_limit})
  sample()
  absorb(result, out)
  if out.tolerance_clamped then warn("tolerância abaixo de 4*eps foi ajustada para 4*eps") end
end

-- Erro retroativo e, se houver solução de referência, erros absoluto e relativo.
local function finalize_real(result, system)
  local x = result.solution
  if not x then return end
  local xnorm = C.norm_inf(x)
  if not xnorm then
    result.solution, result.converged, result.status, result.code = nil, false, "Resultado não finito", "nonfinite"
    return
  end
  result.backward_error = result.residual and C.backward_error(system.anorm, xnorm, system.bnorm, result.residual) or nil
  if not system.reference then return end
  local difference = 0
  for i = 1, system.n do
    local e = abs(x[i] - system.reference[i])
    if not finite(e) then difference = nil; break end
    difference = max(difference, e)
  end
  result.absolute_error = difference
  local rn = C.norm_inf(system.reference)
  if difference and rn and rn > 0 and finite(difference / rn) then result.relative_error = difference / rn end
end

-- loader(config) -> sistema, mensagem, dimensão, veio do cache?, código
local function real_body(name, loader)
  return function(result, config, sample)
    local started = os.clock()
    local system, message, dimension, cached, code = loader(config)
    result.setup_time = os.clock() - started
    result.cache_hit = cached or false
    if not system then
      result.dimension, result.status, result.code = dimension or 0, message, code or "input"
      return
    end
    result.dimension, result.nnz, result.density = system.n, system.nnz, system.density
    result.dominant = system.dominant
    local solver_started = os.clock()
    if name == "Gauss" or name == "LU" or name == "Cholesky" then solve_direct(result, system, name, config, sample)
    else solve_iterative(result, system, name, config, sample) end
    result.time = os.clock() - solver_started
    finalize_real(result, system)
  end
end

local function execute(identifier, method, loader, tolerance, limit, options, inputs)
  local name = In.method_name(method)
  if not name then
    return run(identifier, method, tolerance, limit, options, function(result)
      result.status, result.code = "Método desconhecido", "input"
    end, inputs)
  end
  return run(identifier, name, tolerance, limit, options, real_body(name, loader), inputs)
end

-- sparse_dimension: ordem do sistema quando a matriz vem em triplas "linha,coluna,valor; ..."
function api.compute(identifier, method, matrix, rhs, reference, tolerance, limit, options, sparse_dimension)
  local function loader(config)
    if last_system and last_system.matrix == matrix and last_system.rhs == rhs
        and last_system.reference == reference and last_system.size == sparse_dimension then
      return last_system.system, nil, nil, true
    end
    local system, message, dimension, code = In.system(matrix, rhs, reference, config, sparse_dimension)
    if system then
      last_system = {matrix = matrix, rhs = rhs, reference = reference, size = sparse_dimension, system = system}
    end
    return system, message, dimension, false, code
  end
  return execute(identifier, method, loader, tolerance, limit, options, {matrix, rhs, reference, sparse_dimension})
end

-- ||A X - I||_max para a inversa X (reais ou complexos).
local function inverse_residual(dense, inv, n, complex_mode)
  local r = 0
  for i = 1, n do
    for j = 1, n do
      if complex_mode then
        local sr, si = i == j and -1.0 or 0.0, 0.0
        for k = 1, n do
          local a, x = dense[i][k], inv[k][j]
          sr = sr + (a.real * x.real - a.imaginary * x.imaginary)
          si = si + (a.real * x.imaginary + a.imaginary * x.real)
        end
        r = max(r, math.sqrt(sr * sr + si * si))
      else
        local s = i == j and -1.0 or 0.0
        for k = 1, n do s = s + dense[i][k] * inv[k][j] end
        r = max(r, abs(s))
      end
    end
  end
  return r
end

-- Corpo comum das inversas: LU com o diagnóstico de sempre, uma coluna de A^-1 por vez (com
-- refinamento). M: D (real) ou K (complexo); read(config) devolve a matriz densa ou nil, mensagem,
-- dimensão, código. Publica inverse, det, rcond/cond e, se singular, o posto.
local function inverse_body(M, read, complex_mode)
  return function(result, config, sample)
    local started = os.clock()
    local dense, message, dimension, code = read(config)
    result.setup_time = os.clock() - started
    if not dense then
      result.dimension, result.status, result.code = dimension or 0, message, code or "input"
      return
    end
    local n = #dense
    result.dimension, result.storage = n, "dense"
    local solver_started = os.clock()
    local F, failure = M.lu_factor(dense, {equilibrate = config.equilibrate})
    if not F then
      absorb(result, failure)
      if result.code == "singular" then
        local info = M.classify(dense, nil, {exact_max = CLASSIFY_EXACT_MAX})
        result.rank, result.rank_exact = info.rank, info.exact
        result.det, result.det_exact = info.det or (complex_mode and X.complex(0.0, 0.0) or 0.0), info.det ~= nil
        result.status = tostring(result.status) .. "; matriz não invertível ("
          .. (info.exact and "posto" or "posto numérico") .. " " .. info.rank .. " < " .. n .. ")"
      end
      result.time = os.clock() - solver_started
      return
    end
    local out = M.inverse(F, {refine = config.refine})
    sample()
    absorb(result, out)
    result.inverse = out.inverse
    result.converged = out.inverse ~= nil
    result.time = os.clock() - solver_started
    if not out.inverse then return end
    result.iterations = 0
    result.residual = inverse_residual(dense, out.inverse, n, complex_mode)
    if result.rcond and result.rcond > 0 then result.cond = 1 / result.rcond end
    result.rank, result.rank_exact = n, false
    if n <= DET_EXACT_MAX then
      local info = M.classify(dense, nil, {exact_max = DET_EXACT_MAX})
      if info.exact and info.det then
        result.det, result.det_exact, result.det_log10, result.rank_exact = info.det, true, nil, true
      end
    end
  end
end

-- Inversa de uma matriz real.
function api.compute_inverse(identifier, matrix, options)
  return run(identifier, "Inversa (LU)", "", "", options,
    inverse_body(D, function(config) return In.matrix(matrix, config) end, false), {matrix})
end

-- Inversa de uma matriz complexa; entradas são expressões complexas.
function api.compute_complex_inverse(identifier, matrix, options)
  return run(identifier, "Inversa (LU) complexa", "", "", options,
    inverse_body(K, function(config) return In.complex_matrix(matrix, config.max_dimension) end, true), {matrix})
end

function api.prepare(identifier, matrix, rhs, reference, options, sparse_dimension)
  if not valid_id(identifier) then return publish(identifier, {status = "Identificador inválido"}) end
  api.systems[identifier] = nil
  local config, message = In.options(options)
  local system, dimension, code
  local missing = In.unavailable_reference({matrix, rhs, reference, sparse_dimension or ""}, lookup)
  if missing then config, message = nil, missing end
  if config then system, message, dimension, code = In.system(matrix, rhs, reference, config, sparse_dimension) end
  api.systems[identifier] = {system = system, error = message, dimension = dimension, code = code}
  if not system and (not config or config.warnings) then warn(identifier .. ": " .. tostring(message)) end
  return system, message
end

function api.compute_prepared(identifier, method, system_id, tolerance, limit, options)
  return execute(identifier, method, function()
    local stored = api.systems[system_id]
    if not stored then return nil, "Sistema preparado não encontrado" end
    if stored.complex then
      return nil, "Sistema preparado '" .. system_id .. "' é complexo: resolva-o pelo caminho complexo",
        stored.dimension, true, "input"
    end
    return stored.system, stored.error, stored.dimension, true, stored.code
  end, tolerance, limit, options)
end

function api.clear_cache() last_system = nil end
function api.forget_system(identifier) api.systems[identifier] = nil end
function api.clear_result(identifier)
  local result = publish(identifier, {status = "Cálculo removido", code = "cleared", dimension = 0})
  if result then api.results[identifier] = nil end
end

------------------------------------------------------------------ equações e sistemas complexos

local function solver_options(config, sample)
  return {tolerance = config.tolerance, limit = config.limit, mode = config.mode, sample = sample,
    equilibrate = config.equilibrate, refine = config.refine}
end

-- Lê (setup_time), resolve (time) e absorve o retorno de um módulo numérico.
local function timed(result, read, solve)
  local started = os.clock()
  local data = read()
  result.setup_time = os.clock() - started
  local solver_started = os.clock()
  local out = solve(data)
  result.time = os.clock() - solver_started
  absorb(result, out)
  return out
end

function api.compute_real_equation(identifier, text, lower, upper, tolerance, limit, options)
  return run(identifier, "Bisseção", tolerance, limit, options, function(result, config, sample)
    timed(result, function()
      local data = {f = E.expression(text, false, true, true), a = E.constant(lower, false), b = E.constant(upper, false)}
      result.dimension = 1
      return data
    end, function(d) return Q.bisection(d.f, d.a, d.b, solver_options(config, sample)) end)
  end, {text, lower, upper})
end

-- derivative vazio: f'(z) por derivação automática da própria expressão (E.dual).
function api.compute_complex_equation(identifier, text, derivative, initial, tolerance, limit, options)
  local automatic = C.blank(derivative)
  return run(identifier, automatic and "Newton complexo (derivada automática)" or "Newton complexo",
    tolerance, limit, options, function(result, config, sample)
    timed(result, function()
      local data = {z0 = E.constant(initial, true)}
      if automatic then
        local g = E.dual(text, true, true)
        data.f = function(z) local v = g(z) return v end
        data.df = function(z) local _, d = g(z) return d end
      else
        data.f, data.df = E.expression(text, true, true, true), E.expression(derivative, true, true, false)
      end
      result.dimension = 1
      return data
    end, function(d) return Q.newton(d.f, d.df, d.z0, solver_options(config, sample)) end)
  end, {text, derivative, initial})
end

-- Resolve um sistema complexo S = {n, A?, csr?, b, reference?, x0?} (ver K.solve_system) e completa o
-- resultado: erros contra a referência e reaproveitamento da fatoração.
local function solve_complex(result, config, sample, name, S)
  local opts = solver_options(config, sample)
  opts.omega, opts.time_limit, opts.x0, opts.max_dimension = config.omega, config.time_limit, S.x0, config.max_dimension
  local out = K.solve_system(name, S, opts)
  result.factor_reused = out.factor_reused or false
  if out.tolerance_clamped then warn("tolerância abaixo de 4*eps foi ajustada para 4*eps") end
  return out
end

-- Depois de absorver o retorno: classificação pelo posto e determinante dos métodos diretos
-- complexos (o Cholesky que recusa a matriz, com notspd, não classifica).
local function classify_complex(result, name, S, out)
  if not (name == "Gauss" or name == "LU" or name == "Cholesky") or not S.A then return end
  if name == "Cholesky" and not out.x then return end
  if out.code ~= "singular" and not out.x then return end
  classify_direct(result, S.A, S.b, S.n, K, X.complex(0.0, 0.0))
end

local function complex_reference(result, out, reference)
  if out.x and reference then
    result.absolute_error, result.relative_error = K.reference_error(out.x, reference)
  end
end

-- Lê um sistema complexo: denso, ou em triplas com sparse_dimension (a ordem). Devolve
-- S = {n, A? (densa), csr? (triplas), b, reference?}. Erros: C.raise (código e posição).
local function read_complex(matrix, rhs, reference, config, sparse_dimension)
  if sparse_dimension ~= nil then
    local n, triples = In.complex_triples(sparse_dimension, matrix, config.max_sparse)
    local M, duplicate = K.csr_from_triples(n, triples)
    if not M then C.raise("input", duplicate) end
    return {n = n, csr = M, b = In.complex_vector(rhs, n, false, "Vetor do lado direito"),
      reference = In.complex_vector(reference, n, true, "Vetor de referência")}
  end
  local A, b, ref = In.complex_system(matrix, rhs, reference, config.max_dimension)
  return {n = #A, A = A, b = b, reference = ref}
end

function api.compute_complex_system(identifier, method, matrix, rhs, reference, tolerance, limit, options,
    sparse_dimension)
  local name = In.method_name(method)
  return run(identifier, name and name .. " complexo" or "Indefinido", tolerance, limit, options,
    function(result, config, sample)
      if not name then error("Método desconhecido para sistemas complexos", 0) end
      local S
      local out = timed(result, function()
        S = read_complex(matrix, rhs, reference, config, sparse_dimension)
        result.dimension = S.n
        if config.x0 ~= "" then S.x0 = In.complex_vector(config.x0, S.n, false, "Chute inicial") end
        return S
      end, function(system) return solve_complex(result, config, sample, name, system) end)
      complex_reference(result, out, S.reference)
      classify_complex(result, name, S, out)
    end, {matrix, rhs, reference, sparse_dimension})
end

-- Sistema complexo preparado (denso, ou esparso por triplas com sparse_dimension). Guarda o sistema
-- em api.systems com complex = true; erros de leitura ficam guardados e são relatados ao resolver.
function api.prepare_complex(identifier, matrix, rhs, reference, options, sparse_dimension)
  if not valid_id(identifier) then return publish(identifier, {status = "Identificador inválido"}) end
  api.systems[identifier] = nil
  local config, message = In.options(options)
  local missing = In.unavailable_reference({matrix, rhs, reference, sparse_dimension or ""}, lookup)
  if missing then config, message = nil, missing end
  local stored = {complex = true, error = message, code = "input", dimension = 0}
  if config then
    local ok, failure = pcall(function()
      stored.system = read_complex(matrix, rhs, reference, config, sparse_dimension)
      stored.dimension = stored.system.n
    end)
    if ok then stored.error = nil
    elseif type(failure) == "table" and failure.code then stored.error, stored.code = tostring(failure.message), failure.code
    else stored.error = tostring(failure) end
  end
  api.systems[identifier] = stored
  if stored.error and (not config or config.warnings) then warn(identifier .. ": " .. tostring(stored.error)) end
  return stored.system, stored.error
end

function api.compute_prepared_complex(identifier, method, system_id, tolerance, limit, options)
  local name = In.method_name(method)
  return run(identifier, name and name .. " complexo" or "Indefinido", tolerance, limit, options,
    function(result, config, sample)
      if not name then error("Método desconhecido para sistemas complexos", 0) end
      local stored = api.systems[system_id]
      if not stored then error("Sistema preparado não encontrado", 0) end
      if not stored.complex then
        error("Sistema preparado '" .. system_id .. "' é real: resolva-o pelo caminho real", 0)
      end
      result.dimension, result.cache_hit = stored.dimension or 0, true
      if stored.error then C.raise(stored.code or "input", stored.error) end
      local S = stored.system
      local out = timed(result, function()
        S.x0 = config.x0 ~= "" and In.complex_vector(config.x0, S.n, false, "Chute inicial") or nil
        return S
      end, function(system) return solve_complex(result, config, sample, name, system) end)
      complex_reference(result, out, S.reference)
      classify_complex(result, name, S, out)
    end, {})
end

------------------------------------------------------------------ interface do .sty (chave=valor)

-- Valor de uma chave: o texto do usuário (sem espaços nas pontas) ou o padrão de C.DEFAULTS.
local function option(options, key)
  local v = options and options[key]
  if v == nil or C.blank(v) then return C.DEFAULTS[key] end
  return trim(v)
end

-- Recusa a chamada (code = input) com a mensagem, pelo mesmo caminho dos demais cálculos.
local function refuse(identifier, method, options, message)
  return run(identifier, method, "", "", options, function() error(message, 0) end)
end

-- field=real|complex, ou auto: complexo se algum texto usar i, ∠, cis, conj, re ou im.
local function complex_field(options, texts)
  local field = tostring(option(options, "field")):lower()
  if field == "complex" then return true end
  if field == "real" then return false end
  if field == "auto" then return In.looks_complex(texts) end
  return nil, "field deve ser auto, real ou complex"
end

-- format=dense (padrão) ou triples (exige size = ordem do sistema). Devolve size ou nil.
local function sparse_size(options)
  local format = tostring(option(options, "format")):lower()
  if format == "dense" then return nil end
  if format ~= "triples" then return nil, "format deve ser dense ou triples" end
  local size = options and options.size or ""
  if C.blank(size) then return nil, "format=triples exige size (a ordem do sistema)" end
  return size
end

local function system_keys(options, matrix, rhs)
  local reference = options and options.reference or ""
  local size, problem = sparse_size(options)
  local complex_mode, field_problem = complex_field(options, {matrix, rhs, reference})
  return reference, size, complex_mode, problem or field_problem
end

-- \solveSystem[chaves]{id}{A}{b}
function api.solve_system(identifier, matrix, rhs, options)
  local method = option(options, "method")
  local reference, size, complex_mode, problem = system_keys(options, matrix, rhs)
  if problem then return refuse(identifier, method, options, problem) end
  if complex_mode then
    return api.compute_complex_system(identifier, method, matrix, rhs, reference, "", "", options, size)
  end
  return api.compute(identifier, method, matrix, rhs, reference, "", "", options, size)
end

-- \prepareSystem[chaves]{nome}{A}{b}
function api.prepare_system(name, matrix, rhs, options)
  local reference, size, complex_mode, problem = system_keys(options, matrix, rhs)
  if problem then
    if not valid_id(name) then return publish(name, {status = "Identificador inválido"}) end
    api.systems[name] = {error = problem, code = "input", dimension = 0}
    if trim(options and options.warnings or "true") ~= "false" then warn(name .. ": " .. problem) end
    return nil, problem
  end
  if complex_mode then return api.prepare_complex(name, matrix, rhs, reference, options, size) end
  return api.prepare(name, matrix, rhs, reference, options, size)
end

-- \solvePreparedSystem[chaves]{id}{nome}: o caminho (real ou complexo) é o do sistema guardado.
function api.solve_prepared(identifier, name, options)
  local method = option(options, "method")
  local stored = api.systems[name]
  if stored and stored.complex then
    return api.compute_prepared_complex(identifier, method, name, "", "", options)
  end
  return api.compute_prepared(identifier, method, name, "", "", options)
end

-- \computeInverse[chaves]{id}{A}
function api.inverse(identifier, matrix, options)
  local complex_mode, problem = complex_field(options, {matrix})
  if problem then return refuse(identifier, "Inversa (LU)", options, problem) end
  if complex_mode then return api.compute_complex_inverse(identifier, matrix, options) end
  return api.compute_inverse(identifier, matrix, options)
end

-- \solveEquation[chaves]{id}{f}: interval={a, b} -> bisseção (real); start=z0 -> Newton (complexo,
-- derivada automática ou derivative=f'). A chave method não se aplica às equações.
function api.solve_equation(identifier, text, options)
  local interval = options and options.interval or ""
  local start = options and options.start or ""
  local derivative = options and options.derivative or ""
  local has_interval, has_start = not C.blank(interval), not C.blank(start)
  if has_interval == has_start then
    return refuse(identifier, "Equação", options,
      "Informe interval={a, b} (bisseção) ou start=z0 (Newton), e só um dos dois")
  end
  if has_interval then
    local ends = C.split(interval, ",")
    if #ends ~= 2 then return refuse(identifier, "Bisseção", options, "interval deve ter dois extremos: interval={a, b}") end
    if not C.blank(derivative) then
      return refuse(identifier, "Bisseção", options, "derivative só vale no método de Newton (start=)")
    end
    return api.compute_real_equation(identifier, text, ends[1], ends[2], "", "", options)
  end
  return api.compute_complex_equation(identifier, text, derivative, start, "", "", options)
end

------------------------------------------------------------------ leitura dos resultados

-- fmt, unit: opções complex-format e angle-unit (texto; vazio = padrão).
function api.get_component(identifier, index, precision, part, zero, fmt, unit)
  return O.emit(O.component_text(api.results[identifier], index, precision, part, zero, O.style(fmt, unit)))
end

function api.get_solution(identifier, layout, precision, zero, fmt, unit)
  return O.emit(O.solution_text(api.results[identifier], layout, precision, zero, O.style(fmt, unit)))
end

function api.get_method_value(identifier, field, precision)
  return O.emit(O.method_value_text(api.results[identifier], field, precision))
end

-- Inversa: i, j vazios -> matriz inteira (pmatrix); senão o elemento (i, j).
function api.get_inverse(identifier, i, j, precision, zero, fmt, unit)
  return O.emit(O.inverse_text(api.results[identifier], i, j, precision, zero, O.style(fmt, unit)))
end

function api.get_det(identifier, precision, zero, fmt, unit)
  return O.emit(O.det_text(api.results[identifier], precision, O.style(fmt, unit)))
end

function api.set_solution_vector(command_name, identifier, precision, zero, fmt, unit)
  return O.define_vector(command_name, api.results[identifier], precision, zero, O.style(fmt, unit))
end

-- expostos para testes e para a validação
api.raw, api.for_display, api.options_from = O.raw, O.for_display, In.options
api.unavailable_reference = function(texts) return In.unavailable_reference(texts, lookup) end

return api
