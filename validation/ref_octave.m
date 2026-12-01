% Referencia GNU Octave para o banco de casos da validacao (docs/plano-testes.md).
%
% Uso, na raiz do repositorio:
%   octave-cli --no-gui validation/ref_octave.m
% ou, dentro do Octave, com a pasta do repositorio como diretorio atual:
%   run('validation/ref_octave.m')
% Le validation/cases.json e grava validation/results/octave.json.
%
% linear    A\b (aviso "singular to machine precision" -> illcond, ou singular se rcond = 0 / x nao finito),
%           rcond(A), cond(A,1), crescimento de [L,U,P] = lu(A).
% iterative Jacobi/GS/SOR/SSOR de referencia com o MESMO criterio do pacote (erro retroativo <= tol, x0 = 0)
%           e salvaguarda de divergencia pelo crescimento do residuo; raios espectrais por eig.
% bisection fzero (iteracoes e avaliacoes de f).
% newton    roots no polinomio do caso.
% complex   A\b complexo; nos mal condicionados, tambem rcond(A) e o codigo como no caso real.
%           Na forma polar (CT-37) usa A_oct/b_oct, com r*exp(1i*theta*pi/180).
% classify  rank(A) e rank([A b]) (CT-31).  det  det(A) (CT-32).  inverse  inv(A) e rcond (CT-33).
% expr      as mesmas expressoes do caso avaliadas pelo Octave e A\b (CT-35).
% linear com method = Cholesky (CT-34): [R, p] = chol(A); x = R\(R'\b); p > 0 ou nao simetrica -> notspd.

1;  % arquivo de script com funcoes locais

function t = num2txt(v)
  if isempty(v) || ~isfinite(v)
    t = [];
  else
    t = sprintf('%.17g', v);
  end
end

function c = vec2cell(x)
  c = cell(1, numel(x));
  for k = 1:numel(x)
    if isreal(x(k))
      c{k} = num2txt(x(k));
    else
      c{k} = {num2txt(real(x(k))), num2txt(imag(x(k)))};
    end
  end
end

function e = eta_of(A, b, x, anorm, bnorm)
  den = anorm * norm(x, inf) + bnorm;
  e = norm(b - A * x, inf) / den;
end

function [code, k, x] = iterate(A, b, method, omega, tol, limit)
  n = numel(b); d = diag(A);
  anorm = norm(A, inf); bnorm = norm(b, inf);
  tol = max(tol, 4 * eps);
  x = zeros(n, 1); r0 = bnorm;
  if eta_of(A, b, x, anorm, bnorm) <= tol
    code = 'ok'; k = 0; return;
  end
  for k = 1:limit
    switch method
      case 'Jacobi'
        x = x + (b - A * x) ./ d;
      otherwise
        order = 1:n;
        if strcmp(method, 'SSOR'), order = [1:n, n:-1:1]; end
        for i = order
          sigma = A(i, :) * x - A(i, i) * x(i);
          x(i) = (1 - omega) * x(i) + omega * (b(i) - sigma) / A(i, i);
        end
    end
    r = norm(b - A * x, inf);
    if any(~isfinite(x)) || ~isfinite(r) || r > 1e12 * r0
      code = 'diverged'; x = []; return;
    end
    if eta_of(A, b, x, anorm, bnorm) <= tol
      code = 'ok'; return;
    end
  end
  code = 'limit'; k = limit;
end

function rho = spectral(A, method, omega)
  D = diag(diag(A)); L = tril(A, -1); U = triu(A, 1);
  switch method
    case 'Jacobi'
      G = -(D \ (L + U));
    case {'Gauss-Seidel', 'SOR'}
      G = (D + omega * L) \ ((1 - omega) * D - omega * U);
    otherwise
      F = (D + omega * L) \ ((1 - omega) * D - omega * U);
      B = (D + omega * U) \ ((1 - omega) * D - omega * L);
      G = B * F;
  end
  rho = max(abs(eig(G)));
end

% ------------------------------------------------------------------ casos
here = fileparts(mfilename('fullpath'));
if isempty(here), here = 'validation'; end
data = jsondecode(fileread(fullfile(here, 'cases.json')));
cases = data.cases;
if ~iscell(cases), cases = num2cell(cases); end
out = {};
warning('off', 'all');

for ci = 1:numel(cases)
  c = cases{ci};
  r = struct('id', c.id);
  switch c.kind
    case 'linear'
      A = eval(['[' c.A ']']); b = eval(['[' c.b ']'])';
      if isfield(c, 'method') && strcmp(c.method, 'Cholesky')
        % CT-34: chol (dpotrf); falha da fatoracao ou matriz nao simetrica -> notspd
        [R, p] = chol(A);
        if ~isequal(A, A.') || p > 0
          r.code = 'notspd'; r.x = [];
        else
          x = R \ (R' \ b);
          rc = rcond(A);
          if rc < eps, r.code = 'illcond'; else, r.code = 'ok'; end
          r.x = vec2cell(x); r.rcond = num2txt(rc);
        end
        out{end + 1} = r;
        continue;
      end
      lastwarn('');
      x = A \ b;
      [msg, ~] = lastwarn();
      rc = rcond(A);
      if rc == 0 || any(~isfinite(x))
        r.code = 'singular'; r.x = [];
      elseif rc < eps || ~isempty(strfind(lower(msg), 'singular'))
        % o Octave emite "matrix singular to machine precision" quando rcond < eps
        r.code = 'illcond'; r.x = vec2cell(x);
      else
        r.code = 'ok'; r.x = vec2cell(x);
      end
      r.rcond = num2txt(rc);
      r.cond1 = num2txt(cond(A, 1));
      [L, U, P] = lu(A);
      r.growth = num2txt(max(abs(U(:))) / max(abs(A(:))));
      r.warning = msg;
    case 'iterative'
      if any(strcmp(c.ct, {'CT-11', 'CT-12', 'CT-13'}))
        A = eval(['[' c.A ']']); b = eval(['[' c.b ']'])';
        rhoj = spectral(A, 'Jacobi', 1);
        om = [];
        if isfield(c.opts, 'omega'), om = c.opts.omega; end
        if strcmp(c.method, 'Gauss-Seidel') || strcmp(c.method, 'Jacobi')
          omega = 1;
        elseif isempty(om) || strcmp(om, 'auto')
          omega = 2 / (1 + sqrt(1 - rhoj^2));
        else
          omega = str2double(om);
        end
        [code, k, x] = iterate(A, b, c.method, omega, str2double(c.tol), str2double(c.limit));
        r.code = code; r.iterations = k; r.omega = num2txt(omega);
        r.rho_jacobi = num2txt(rhoj); r.rho_method = num2txt(spectral(A, c.method, omega));
        r.x = vec2cell(x);
      else
        r.skipped = 'codigo de parada especifico do pacote (CT-14)';
      end
    case 'bisection'
      if strcmp(c.ct, 'CT-15')
        f = str2func(c.f_oct);
        [root, ~, flag, info] = fzero(f, [str2double(c.a), str2double(c.b)], optimset('TolX', str2double(c.tol)));
        r.fzero = struct('x', num2txt(root), 'iterations', info.iterations, 'calls', info.funcCount, 'flag', flag);
      else
        r.skipped = 'falha esperada do pacote (CT-17)';
      end
    case 'newton'
      if isfield(c, 'poly') && ~isempty(c.poly)
        r.roots = vec2cell(roots(c.poly(:)'));
      else
        r.skipped = 'sem polinomio de referencia';
      end
    case 'classify'
      % CT-31: posto numerico por SVD (rank) de A e de [A b]
      A = eval(['[' c.A ']']); b = eval(['[' c.b ']'])';
      n = numel(b); ra = rank(A); rb = rank([A b]);
      r.rank = ra; r.rank_aug = rb;
      if ra < rb
        r.class = 'impossível';
      elseif ra < n
        r.class = 'indeterminado'; r.free = n - ra;
      else
        r.class = 'determinado';
      end
    case 'det'
      A = eval(['[' c.A ']']);
      r.det = num2txt(det(A));
    case 'inverse'
      A = eval(['[' c.A ']']);
      lastwarn('');
      X = inv(A);
      rc = rcond(A);
      if rc == 0 || any(~isfinite(X(:)))
        r.code = 'singular'; r.inverse = [];
      else
        if rc < eps, r.code = 'illcond'; else, r.code = 'ok'; end
        rows = cell(1, size(X, 1));
        for k = 1:size(X, 1), rows{k} = vec2cell(X(k, :)); end
        r.inverse = rows;
      end
      r.rcond = num2txt(rc);
    case 'expr'
      % CT-35: as mesmas expressoes (1/3, sqrt(2), pi/4...) avaliadas pelo Octave
      A = eval(['[' c.A ']']); b = eval(['[' c.b ']'])';
      r.code = 'ok'; r.x = vec2cell(A \ b);
    case 'complex'
      if isfield(c, 'A_oct')
        A = eval(['[' c.A_oct ']']); b = eval(['[' c.b_oct ']']).';
      else
        A = eval(['[' c.A ']']); b = eval(['[' c.b ']']).';
      end
      lastwarn('');
      x = A \ b;
      [msg, ~] = lastwarn();
      if isfield(c, 'ill') && c.ill
        % mesmo diagnostico do caso real; para hermitiana com diagonal positiva o "\" tenta chol
        rc = rcond(A);
        if rc == 0 || any(~isfinite(x))
          r.code = 'singular'; r.x = [];
        elseif rc < eps || ~isempty(strfind(lower(msg), 'singular'))
          r.code = 'illcond'; r.x = vec2cell(complex(x));
        else
          r.code = 'ok'; r.x = vec2cell(complex(x));
        end
        r.rcond = num2txt(rc);
        r.warning = msg;
      else
        r.code = 'ok'; r.x = vec2cell(complex(x));
      end
    otherwise
      continue;
  end
  out{end + 1} = r;
end

env = struct('tool', 'octave', 'octave', version(), 'blas', '', 'platform', computer());
try
  env.blas = version('-blas');
catch
end
result = struct('env', env);
result.results = out;
resdir = fullfile(here, 'results');
if ~exist(resdir, 'dir'), mkdir(resdir); end
fid = fopen(fullfile(resdir, 'octave.json'), 'w');
fprintf(fid, '%s\n', jsonencode(result));
fclose(fid);
printf('octave: %d casos gravados em %s\n', numel(out), fullfile(resdir, 'octave.json'));
