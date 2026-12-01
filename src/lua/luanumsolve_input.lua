-- luanumsolve_input.lua: leitura do que o usuário escreveu (opções, matrizes, vetores, métodos).
-- Parte do pacote luanumsolve. Não depende do TeX: recebe textos já expandidos pelo .sty.
--
-- Copyright (C) 2026 Brenda Barbosa de Oliveira
-- Este arquivo pode ser distribuído e/ou modificado nos termos da LaTeX Project Public License,
-- versão 1.3c ou (a seu critério) posterior: https://www.latex-project.org/lppl.txt
-- Situação de manutenção LPPL: `maintained'. Mantenedora: Brenda Barbosa de Oliveira.
--
-- Funções de leitura devolvem o valor lido ou nil, mensagem[, dimensão, código]; nunca escrevem
-- no TeX. As mensagens indicam a posição do problema (linha, coluna, campo).

local C = require("luanumsolve_utils")
local I = require("luanumsolve_iterative_solvers")
local E = require("luanumsolve_expressions")
local In = {}
local trim, split, blank, DEFAULTS = C.trim, C.split, C.blank, C.DEFAULTS

------------------------------------------------------------------ opções

local function number_option(value)
  if type(value) == "number" then return value end
  return C.parse_number(value)
end

local function choice(value, allowed, message)
  value = trim(value):lower()
  for _, v in ipairs(allowed) do if v == value then return value end end
  return nil, message
end

-- options: tabela de textos vinda do .sty (chave vazia = padrão de C.DEFAULTS). tolerance e limit
-- são os argumentos opcionais dos comandos, que têm precedência sobre as opções.
-- Devolve config ou nil, mensagem.
function In.options(options, tolerance, limit)
  options = options or {}
  local function get(key, argument)
    if not blank(argument) then return argument end
    if not blank(options[key]) then return options[key] end
    return DEFAULTS[key]
  end
  local config, err = {}, nil
  config.tolerance = number_option(get("tolerance", tolerance))
  if not config.tolerance or config.tolerance <= 0 then return nil, "Tolerância deve ser positiva e finita" end
  config.limit = number_option(get("limit", limit))
  if not config.limit or config.limit < 1 or config.limit % 1 ~= 0 or config.limit > 2147483647 then
    return nil, "Limite de iterações deve ser inteiro entre 1 e 2147483647"
  end
  config.precision = number_option(get("precision"))
  if not config.precision or config.precision % 1 ~= 0 or config.precision < 1 or config.precision > 17 then
    return nil, "Precisão de exibição deve ser inteira entre 1 e 17"
  end
  config.mode, err = choice(get("mode"), {"relative", "absolute"}, "Critério deve ser relative ou absolute")
  if err then return nil, err end
  local profile
  profile, err = choice(get("profile"), {"true", "false"}, "Perfil de memória deve ser true ou false")
  if err then return nil, err end
  config.profile = profile == "true"
  config.equilibrate, err = choice(get("equilibrate"), {"none", "row", "both"}, "Equilíbrio deve ser none, row ou both")
  if err then return nil, err end
  config.refine, err = choice(get("refine"), {"auto", "on", "off"}, "Refinamento deve ser auto, on ou off")
  if err then return nil, err end
  config.max_dimension, config.max_sparse = number_option(get("max_dimension")), number_option(get("max_sparse"))
  if not config.max_dimension or config.max_dimension < 1 or not config.max_sparse or config.max_sparse < 1 then
    return nil, "Limites de dimensão inválidos"
  end
  config.time_limit = number_option(get("time_limit"))
  if not config.time_limit or config.time_limit < 0 then return nil, "Limite de tempo inválido" end
  local omega = trim(get("omega")):lower()
  config.omega = omega == "auto" and "auto" or C.parse_number(omega)
  if config.omega ~= "auto" and not (config.omega and config.omega > 0 and config.omega < 2) then
    return nil, "omega deve ser auto ou um número em (0,2)"
  end
  config.deterministic = trim(get("deterministic")):lower() == "true"
  config.warnings = trim(get("warnings")):lower() ~= "false"
  config.strict = trim(get("strict")):lower() == "true"
  config.x0 = trim(get("x0"))
  return config
end

------------------------------------------------------------------ vetores e matrizes reais

-- Um campo real de matriz ou vetor: número (leitura estrita, caminho rápido) ou expressão real
-- constante (1/3, sqrt(2), 2pi, cos(pi/3)), avaliada em dupla precisão. Devolve o valor ou
-- nil, motivo. Hexadecimal, NaN, inf, texto e vírgula decimal continuam recusados: o leitor de
-- expressões não os aceita. Um erro com "arquivo:linha:" é bug interno e é propagado.
local function real_field(field)
  local value = C.parse_number(field)
  if value then return value end
  local text = trim(field):gsub("\226\136\146", "-") -- U+2212 (sinal de menos tipográfico)
  if text == "" then return nil, "campo vazio" end
  local ok, result = pcall(E.constant, text, false)
  if not ok then
    if type(result) == "table" then return nil, result.message end
    if tostring(result):match("^[^\n]-%.lua:%d+:") then error(result, 0) end
    return nil, tostring(result)
  end
  if not C.finite(result) then return nil, "valor não finito" end
  return result + 0.0
end

In.real_field = real_field

-- Vetor "a, b, c" de tamanho `dimension` (cada campo: número ou expressão real). optional: texto
-- vazio devolve nil sem erro. Devolve vetor ou nil, mensagem, código.
function In.vector(text, dimension, optional, what)
  if optional and blank(text) then return nil end
  what = what or "Vetor"
  local fields = split(trim(text), ",")
  if #fields ~= dimension then return nil, C.count_message(what, #fields, dimension), "dimension" end
  for index, field in ipairs(fields) do
    local value, reason = real_field(field)
    if not value then
      return nil, what .. ": campo " .. index .. " vazio ou inválido ('" .. trim(field) .. "'): " .. reason, "input"
    end
    fields[index] = value
  end
  return fields
end

-- Matriz densa "a,b; c,d". Devolve linhas, n ou nil, mensagem, dimensão, código.
local function read_dense(text, config)
  local row_texts, rows_error = C.split_rows(text)
  if not row_texts then return nil, rows_error, 0 end
  local n = #row_texts
  if n > config.max_dimension then
    return nil, "Dimensão excede max-dimension (" .. string.format("%d", config.max_dimension) .. ")", n, "dimension"
  end
  local dense = {}
  for row, row_text in ipairs(row_texts) do
    local fields = split(row_text, ",")
    if #fields ~= n then
      return nil, C.count_message("Linha " .. row, #fields, n) .. " (matriz quadrada " .. n .. "x" .. n .. ")", n, "dimension"
    end
    local line = {}
    for column, field in ipairs(fields) do
      local value, reason = real_field(field)
      if not value then
        return nil, "Campo vazio ou inválido na matriz (linha " .. row .. ", coluna " .. column .. ": '"
          .. trim(field) .. "'): " .. reason, n
      end
      line[column] = value
    end
    dense[row] = line
  end
  return dense, n
end

-- Matriz esparsa por triplas "linha,coluna,valor; ...". Devolve csr, n ou nil, mensagem, dimensão.
local function read_sparse(dimension_text, text, config)
  local n = C.parse_number(dimension_text)
  if not n or n < 1 or n % 1 ~= 0 then return nil, "Dimensão esparsa deve ser um inteiro positivo" end
  if n > config.max_sparse then
    return nil, "Dimensão esparsa excede max-sparse (" .. string.format("%d", config.max_sparse) .. ")", n
  end
  local rows, cols, vals = {}, {}, {}
  if not blank(text) then
    local triples, rows_error = C.split_rows(text)
    if not triples then return nil, (rows_error:gsub("^Linha (%d+) da matriz", "Tripla %1")), n end
    for k, triple in ipairs(triples) do
      local fields = split(triple, ",")
      local r, c = C.parse_number(fields[1]), C.parse_number(fields[2])
      if #fields ~= 3 or not r or not c or r % 1 ~= 0 or c % 1 ~= 0
          or r < 1 or r > n or c < 1 or c > n then
        return nil, "Entrada esparsa inválida (tripla " .. k .. "): use linha,coluna,valor", n
      end
      local v, reason = real_field(fields[3])
      if not v then
        return nil, "Tripla " .. k .. ": valor inválido ('" .. trim(fields[3]) .. "'): " .. reason, n
      end
      if v ~= 0 then rows[#rows + 1], cols[#cols + 1], vals[#vals + 1] = r, c, v end
    end
  end
  local csr, message = I.csr_from_triples(rows, cols, vals, n)
  if not csr then return nil, message, n end
  return csr, n
end

-- Matriz real densa sozinha (\computeInverse). Devolve linhas ou nil, mensagem, dimensão, código.
function In.matrix(text, config)
  local dense, failure, dimension, code = read_dense(text, config)
  if not dense then return nil, failure, dimension, code end
  return dense
end

-- Sistema real completo. sparse_dimension ~= nil: matriz por triplas. Devolve o sistema
-- {n, csr, dense?, rhs, reference?, nnz, density, dominant, anorm, bnorm} ou nil, mensagem,
-- dimensão, código.
function In.system(matrix_text, vector_text, reference_text, config, sparse_dimension)
  local dense, csr, n
  if sparse_dimension ~= nil then
    local failure, dimension
    csr, failure, dimension = read_sparse(sparse_dimension, matrix_text, config)
    if not csr then return nil, failure, dimension end
    n = csr.n
  else
    local failure, dimension, code
    dense, failure, dimension, code = read_dense(matrix_text, config)
    if not dense then return nil, failure, dimension, code end
    n = #dense
    csr = I.csr_from_dense(dense)
  end
  local rhs, rhs_error, rhs_code = In.vector(vector_text, n, false, "Vetor do lado direito")
  if not rhs then return nil, rhs_error, n, rhs_code end
  local reference, reference_error, reference_code = In.vector(reference_text, n, true, "Vetor de referência")
  if reference_error then return nil, reference_error, n, reference_code end
  local analysis = I.analyze(csr)
  return {n = n, csr = csr, dense = dense, rhs = rhs, reference = reference,
    nnz = csr.nnz, density = csr.nnz / n / n, dominant = analysis.dominant,
    anorm = analysis.anorm, bnorm = C.norm_inf(rhs) or 0}
end

------------------------------------------------------------------ sistemas complexos

-- Vetor de expressões complexas "a+bi, c, ..." (erros: C.raise com código e posição).
local function complex_vector(text, dimension, optional, what)
  if optional and blank(text) then return nil end
  local fields = split(trim(text), ",")
  if #fields ~= dimension then C.raise("dimension", C.count_message(what, #fields, dimension)) end
  for index, field in ipairs(fields) do fields[index] = E.constant(field, true) end
  return fields
end

In.complex_vector = complex_vector

-- Matriz, vetor e referência complexos (cada entrada é uma expressão). Erros: C.raise.
function In.complex_system(matrix_text, rhs_text, reference_text, max_dimension)
  local rows, rows_error = C.split_rows(matrix_text)
  if not rows then C.raise("input", rows_error) end
  local n = #rows
  if n > max_dimension then C.raise("dimension", "Dimensão excede max-dimension") end
  local A = {}
  for row, text in ipairs(rows) do A[row] = complex_vector(text, n, false, "Linha " .. row) end
  return A, complex_vector(rhs_text, n, false, "Vetor do lado direito"),
    complex_vector(reference_text, n, true, "Vetor de referência")
end

-- Matriz complexa sozinha (\computeInverse com field complexo). Erros: C.raise.
function In.complex_matrix(matrix_text, max_dimension)
  local rows, rows_error = C.split_rows(matrix_text)
  if not rows then C.raise("input", rows_error) end
  local n = #rows
  if n > max_dimension then C.raise("dimension", "Dimensão excede max-dimension") end
  local A = {}
  for row, text in ipairs(rows) do A[row] = complex_vector(text, n, false, "Linha " .. row) end
  return A
end

-- Matriz complexa esparsa: triplas "linha,coluna,valor; ..." (valor é expressão complexa).
-- Devolve n e a lista de triplas {linha, coluna, complexo} sem as entradas nulas. Erros: C.raise.
function In.complex_triples(dimension_text, text, max_sparse)
  local n = C.parse_number(dimension_text)
  if not n or n < 1 or n % 1 ~= 0 then C.raise("dimension", "Dimensão esparsa deve ser um inteiro positivo") end
  if n > max_sparse then
    C.raise("dimension", "Dimensão esparsa excede max-sparse (" .. string.format("%d", max_sparse) .. ")")
  end
  local triples = {}
  if not blank(text) then
    local items, rows_error = C.split_rows(text)
    if not items then C.raise("input", (rows_error:gsub("^Linha (%d+) da matriz", "Tripla %1"))) end
    for k, item in ipairs(items) do
      local fields = split(item, ",")
      local r, c = C.parse_number(fields[1]), C.parse_number(fields[2])
      if #fields ~= 3 or not r or not c or r % 1 ~= 0 or c % 1 ~= 0 or r < 1 or r > n or c < 1 or c > n then
        C.raise("input", "Tripla " .. k .. " inválida: use linha,coluna,valor")
      end
      local z = E.constant(fields[3], true)
      if z.real ~= 0 or z.imaginary ~= 0 then triples[#triples + 1] = {r, c, z} end
    end
  end
  return n, triples
end

------------------------------------------------------------------ métodos e referências

-- Nome canônico do método, ou nil se desconhecido.
local METHODS = {
  ["gauss"] = "Gauss", ["eliminacao de gauss"] = "Gauss", ["eliminação de gauss"] = "Gauss",
  ["lu"] = "LU", ["decomposicao lu"] = "LU", ["decomposição lu"] = "LU", ["fatoracao lu"] = "LU",
  ["fatoração lu"] = "LU", ["jacobi"] = "Jacobi", ["gauss-seidel"] = "Gauss-Seidel",
  ["gauss seidel"] = "Gauss-Seidel", ["sor"] = "SOR", ["ssor"] = "SSOR", ["cholesky"] = "Cholesky",
}
-- field=auto: o sistema é complexo se algum texto usa a unidade imaginária `i`, o operador ∠ ou
-- uma função só dos complexos (cis, conj, re, im). Um valor cru complexo vindo de
-- \calcSolutionValue ("1+2i") também conta. Números como 1e-3, pi e sin não contam.
local COMPLEX_NAMES = {i = true, cis = true, conj = true, re = true, im = true}
local ANGLE = "\226\136\160" -- "∠" em UTF-8
function In.looks_complex(texts)
  for k = 1, #texts do
    local text = texts[k]
    if type(text) == "string" then
      if text:find(ANGLE, 1, true) then return true end
      for name in text:gsub("\\lns@na%s*{[^{}]*}%s*{[^{}]*}", ""):gmatch("%f[%a_][%a_][%w_]*") do
        if COMPLEX_NAMES[name:lower()] then return true end
      end
    end
  end
  return false
end

function In.method_name(method)
  return METHODS[(trim(method):lower():gsub("%s+", " "))]
end

-- \calcSolutionValue de um componente indisponível expande para \lns@na{id}{i} (protegido), que chega
-- aqui como texto depois do \detokenize. lookup(id) devolve o resultado publicado (ou nil).
-- Devolve a mensagem para o usuário, ou nil se nenhum texto tem referência quebrada.
function In.unavailable_reference(texts, lookup)
  for k = 1, #texts do
    local text = texts[k]
    if type(text) == "string" then
      local id, index = text:match("\\lns@na%s*{([^{}]*)}%s*{([^{}]*)}")
      if id then
        id, index = trim(id), trim(index)
        local source = lookup(id)
        local why
        local component = tonumber(index) ~= nil
        if not source then why = "cálculo não registrado"
        elseif source.code ~= "ok" and source.code ~= "illcond" then why = tostring(source.status)
        elseif component and source.solution then why = "índice fora de 1.." .. #source.solution
        elseif component then why = "o cálculo não tem vetor solução"
        else why = "valor não calculado por este comando ou método" end
        return "Valor indisponível: " .. (component and "componente " or "") .. index .. " de '" .. id .. "' (" .. why .. ")"
      end
    end
  end
end

return In
