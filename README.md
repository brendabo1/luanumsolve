# luanumsolve

Pacote LuaLaTeX para resolver sistemas lineares **dentro do documento**, durante a compilação,
sem calcular em outra ferramenta e copiar o resultado.

```latex
\usepackage{luanumsolve}
...
\solveSystem{s}{2,1,1; 1,3,2; 1,0,2}{4, 9, 5}
A solução é $x = \getSolution{s}$.
```

Voltado a estudantes e autores de material técnico: sistemas reais e complexos de pequeno e médio porte, com
prioridade para clareza e robustez. Cada cálculo informa se deu certo, quão confiável é o resultado
e, em caso de falha, o motivo, sem interromper a compilação.

## Summary (English)

**luanumsolve** solves linear systems and scalar equations *inside* a LuaLaTeX document, during
compilation, with no external program and no extra compilation run. Results are computed in Lua
(double precision), shown with configurable formatting and reusable as exact raw values in further
calculations, `\fpeval` or `siunitx`.

- **Linear systems:** Gauss elimination and LU with partial pivoting, Cholesky, and the iterative
  Jacobi, Gauss-Seidel, SOR (automatic ω) and SSOR methods; dense or sparse (triplet) input,
  real or complex coefficients (including polar form `10∠30`), fractions and constant expressions.
- **Reliability:** row/column equilibration, condition estimate (rcond), growth factor, iterative
  refinement, a sensitivity warning for ill-conditioned systems, and classification by rank
  (unique solution, infinitely many, or none; exact for integer entries).
- **Also:** determinant, matrix inverse, bisection and complex Newton (automatic differentiation).
- **Robust in documents:** a failed computation never stops compilation; every result carries a
  status code, the text shows “N/D”, and the reason goes to the log.

```latex
\usepackage{luanumsolve}
\solveSystem[method=lu]{s}{2,1; 1,3}{3,5}
$x = \getSolution{s}$, $\kappa \approx \getSystemCond{s}$
\solveEquation[interval={1,2}]{r}{x^2 - 2}
```

The user manual ([`doc/luanumsolve-doc.pdf`](doc/luanumsolve-doc.pdf)) and messages are in Portuguese. License: LPPL 1.3c.
Repository and issue tracker: <https://github.com/brendabo1/luanumsolve>.

## Documentação

O manual do usuário é o **[`doc/luanumsolve-doc.pdf`](doc/luanumsolve-doc.pdf)**, também incluído
no pacote de distribuição. Ele traz
instalação, sintaxe de todos os comandos e opções, como interpretar o diagnóstico (códigos,
condicionamento, aviso de sensibilidade), um guia de escolha do método, exemplos de aplicação e
solução de problemas. Os exemplos do manual são executados pelo próprio pacote ao compilá-lo.
O fonte está em `src/doc/luanumsolve-doc.tex`; `sh build.sh` gera o PDF e o atualiza em `doc/`
(versione-o junto com qualquer mudança em `src/`: o CI confere).

## Requisitos

- LuaLaTeX (LuaTeX com Lua 5.3) e um LaTeX de 2022-06-01 ou mais recente.
- Pacotes `iftex` e `amsmath`, presentes em qualquer distribuição.
- Nenhum programa externo, nenhuma segunda compilação.

## Instalação

Baixe o `.zip` da versão desejada (ou gere-o com `sh build.sh`, que cria `dist/luanumsolve/`)
e copie o `luanumsolve.sty` e os `luanumsolve_*.lua` para a pasta do seu documento. Eles precisam
ficar juntos, na pasta do documento ou no seu `texmf`. No Overleaf, envie os arquivos para o projeto
e escolha o compilador LuaLaTeX.

Compile com `lualatex documento.tex`. O arquivo `exemplo.tex` mostra os usos mais comuns; o manual
detalha a instalação em cada caso.

## Uso

Os nomes seguem um padrão: `\<verbo><Objeto>[<Propriedade>]`. `solve` resolve e guarda o resultado
num identificador, `compute` calcula a inversa, `prepare`/`clear` guardam e descartam sistemas,
`get` **exibe** (formatado) e `calc` devolve o **valor cru** (expansível, para outro cálculo). As
consultas são sobre a `Solution`, o `System` (a matriz), o `Method` (a execução) ou o `Result`.

### Resolver

| Comando | O que faz |
|---|---|
| `\solveSystem[chaves]{id}{A}{b}` | Resolve `Ax = b`. Chaves: `method` (`gauss`, padrão; `lu`, `cholesky`, `jacobi`, `gauss-seidel`, `sor`, `ssor`), `reference`, `tolerance`, `max-iterations`, `omega`... |
| `\prepareSystem[chaves]{nome}{A}{b}` + `\solvePreparedSystem[chaves]{id}{nome}` | Sistema guardado e resolvido depois pelo nome; a LU e o Cholesky reaproveitam a fatoração |
| `\computeInverse[chaves]{id}{A}` | Matriz inversa (LU, com refinamento), com determinante e condicionamento |
| `\solveEquation[interval={a, b}]{id}{f}` | Raiz real por bisseção |
| `\solveEquation[start=z0]{id}{f}` | Raiz complexa por Newton; `derivative={f'}` é opcional (sem ela, a derivada é automática) |
| `\clearResult{id}`, `\clearPreparedSystem{nome}` | Descartam um resultado ou um sistema guardado |

`A` usa vírgula entre colunas e ponto e vírgula entre linhas; `b` usa vírgulas. A ordem do sistema é
deduzida da entrada. Cada entrada pode ser um número, uma fração ou uma expressão constante
(`1/3`, `sqrt(2)`, `cos(pi/3)`), calculada em dupla precisão. Um sistema é **complexo** quando alguma
entrada usa `i`, `∠` (forma polar, em graus), `cis`, `conj`, `re` ou `im` (`field=complex` força).
Com `format=triples, size=n`, a matriz é dada só pelas entradas não nulas (`linha,coluna,valor; ...`).

```latex
\solveSystem[method=sor, omega=1.2, tolerance=1e-12]{s}{4,1,0; 1,4,1; 0,1,4}{5,6,5}
\solveSystem{c}{10+5i, -5i; -5i, 8-2i}{10∠30, 0}
\solveEquation[interval={0, pi}]{r}{x - 0.3 sin(x) = 1}
```

### Mostrar o resultado

| Exibe (`get`) | Valor cru (`calc`) | O quê |
|---|---|---|
| `\getSolution{id}` | | vetor solução (numa equação, a raiz) |
| `\getSolutionList{id}` | | `x_1 = ..., x_2 = ...` |
| `\getSolutionValue{id}{i}` | `\calcSolutionValue{id}{i}` | componente `i` (cru: 17 algarismos, entra em outro cálculo ou no `\fpeval`) |
| `\getSolutionRe`, `\getSolutionIm`, `\getSolutionAbs`, `\getSolutionArg` | `\calcSolutionRe`, `...Im`, `...Abs`, `...Arg` | partes, módulo e argumento |
| `\getInverse{id}`, `\getInverseValue{id}{i}{j}` | `\calcInverseValue{id}{i}{j}` | inversa e seus elementos |

### Consultar o diagnóstico

| Comando | Informação |
|---|---|
| `\getResultCode{id}`, `\getResultStatus{id}` | código de situação (tabela abaixo) e mensagem em português |
| `\IfSolvedTF{id}{sim}{não}` | texto condicionado a haver solução |
| `\getSystemClass{id}` | determinado, indeterminado ou impossível (pelo posto; exato com entradas inteiras ou inteiras gaussianas) |
| `\getSystemRank{id}`, `\getSystemRankAug{id}` | posto de `A` e de `[A\|b]` |
| `\getSystemDet{id}`, `\calcSystemDet{id}` | determinante (exato com entradas inteiras e n ≤ 12) e valor cru |
| `\getSystemRCond{id}`, `\getSystemCond{id}` | recíproco do número de condição e o número de condição estimados |
| `\getMethodBackwardError{id}`, `\getMethodIterations{id}` | erro retroativo; iterações |
| `\getResultValue{id}{campo}`, `\getResultTable{id}` | qualquer indicador; tabela com todos |

### Opções

Na carga do pacote, com `\luanumsolveSetup{...}` (do ponto em diante, respeitando grupos) ou no
argumento opcional de um comando (só naquele cálculo). Além das chaves de cálculo acima:

| Opção | Padrão | Significado |
|---|---|---|
| `precision` | `12` | algarismos significativos na exibição (1 a 17) |
| `tolerance` | `1e-10` | tolerância dos métodos iterativos (sobre o erro retroativo) |
| `max-iterations` | `10000` | limite de iterações |
| `refine` | `auto` | refinamento iterativo: `auto`, `on`, `off` |
| `equilibrate` | `both` | equilíbrio da matriz: `none`, `row`, `both` |
| `zero-threshold` | `1e-14` | valores relativos abaixo disso são exibidos como 0 |
| `complex-format` | `rect` | complexos como `a+bi` (`rect`), `r∠θ` (`polar`) ou `r e^{iθ}` (`exp`) |
| `angle-unit` | `deg` | unidade do ângulo: `deg` ou `rad` |
| `warnings` | `true` | avisos no log quando um cálculo falha |
| `strict` | `false` | transforma falha sem solução em erro de compilação |
| `max-dimension` | `2000` | maior ordem aceita em matriz densa |

### Códigos de situação

| Código | Significado |
|---|---|
| `ok` | resolvido |
| `illcond` | resolvido, mas o sistema é muito mal condicionado |
| `singular` | matriz singular; a mensagem e `\getSystemClass` dizem se o sistema é indeterminado ou impossível |
| `input` | entrada inválida (campo vazio, texto não numérico, valor indisponível) |
| `dimension` | tamanhos incompatíveis |
| `diverged`, `stagnated`, `limit` | o método iterativo não convergiu |
| `notspd` | Cholesky em matriz que não é simétrica (hermitiana) definida positiva |
| `zerodiag`, `badomega`, `timeout`, `nonfinite` | outras falhas numéricas ou de configuração |
| `error` | erro interno (por favor, relate) |

## Organização do repositório

```
src/tex/     luanumsolve.sty                    camada TeX: opções e comandos do usuário
src/lua/     luanumsolve_bridge.lua             ponto de entrada: executa cada cálculo, guarda os resultados
             luanumsolve_input.lua              leitura e validação de opções, matrizes e vetores
             luanumsolve_output.lua             formatação e publicação no TeX, avisos
             luanumsolve_direct_solvers.lua     Gauss, LU e Cholesky (pivotamento, equilíbrio, rcond, refinamento)
             luanumsolve_iterative_solvers.lua  Jacobi, Gauss-Seidel, SOR, SSOR (matriz esparsa CSR)
             luanumsolve_equations.lua          bisseção e Newton complexo
             luanumsolve_complex_systems.lua    sistemas lineares complexos (Gauss, LU, Cholesky, det., inversa)
             luanumsolve_complex_iterative.lua  Jacobi, Gauss-Seidel, SOR, SSOR complexos (CSR)
             luanumsolve_rank.lua               classificação pelo posto (exata e numérica), reais e complexos
             luanumsolve_expressions.lua        leitura de expressões reais e complexas, derivação automática
             luanumsolve_complex.lua            aritmética complexa e funções elementares
             luanumsolve_utils.lua              constantes, valores padrão, códigos, utilitários
src/doc/     luanumsolve-doc.tex                manual do usuário (gera luanumsolve-doc.pdf)
doc/         luanumsolve-doc.pdf                manual compilado (atualizado por build.sh)
tests/unit/  test_*.lua                         testes de unidade e de propriedades
tests/tex/   test_commands.tex                  integração: comandos e opções no LuaLaTeX
             test_chaining.tex                  integração: resultado de um cálculo como entrada de outro
             test_ambiente.tex                  integração: babel brazilian, hyperref e siunitx
             test_api.tex                       todo comando público executado ao menos uma vez
             test_artigo.tex                    listagens do artigo do TCC, com os valores citados
bench/       bench_*_solvers.lua                medições de desempenho (não fazem parte do pacote)
             bench_artigo.lua                   reproduz os tempos citados no artigo do TCC
validation/  run_all.sh, gen_cases.py, ...      validação: gabarito exato, Octave e NumPy (37 cenários)
             results/                           resultados brutos da última execução
docs/        plano-testes.md                    plano de validação (cenários e critérios)
             relatorio-testes.md e .pdf         resultado da última validação
             tcc/README.md                      onde conferir cada resultado do artigo do TCC
             tcc/tabelas/                       tabelas geradas para o artigo do TCC
examples/    exemplo.tex                        documento de exemplo
build.sh                                        gera dist/luanumsolve/ (com o manual em PDF) e o .zip
run_tests.sh                                    roda todos os testes
CONTRIBUTING.md                                 arquitetura, convenções e como contribuir
```

As dependências entre as camadas vão em um só sentido: o `.sty` chama apenas `luanumsolve_bridge`, que
usa `input` (leitura) e `output` (TeX) e chama os módulos numéricos. Só a ponte e o `output` conhecem o
TeX; os demais podem ser testados com `texlua`. Os módulos numéricos seguem uma convenção comum de
retorno (`code`, `message`, `x` e indicadores), descrita em `luanumsolve_utils.lua`.

## Desenvolvimento

```sh
sh run_tests.sh                     # todos os testes (unidade + LuaLaTeX + exemplo)
texlua tests/unit/test_direct_solvers.lua   # um módulo
texlua bench/bench_direct_solvers.lua       # medições
sh build.sh                         # pacote de distribuição em dist/
sh validation/run_all.sh            # validação contra gabarito exato, Octave e NumPy
```

Os comandos são executados na raiz do repositório. Os testes de integração compilam em
`build/test`, sobre uma cópia plana dos arquivos, do mesmo modo que o pacote é instalado.
Arquitetura, convenções de código e o que cada teste exige estão em [CONTRIBUTING.md](CONTRIBUTING.md).

### Validação

Além dos testes automáticos, o pacote foi validado em 37 cenários, descritos em
[`docs/plano-testes.md`](docs/plano-testes.md), contra soluções exatas (frações), o GNU Octave e
NumPy/SciPy/LAPACK: correção, robustez, condicionamento, métodos iterativos, equações, sistemas
complexos, encadeamento no TeX, propriedades, tempo de compilação, classificação, determinante e
inversa. Na última execução, os 37 foram aprovados; o relatório completo, com os critérios e os
resultados caso a caso, está em [`docs/relatorio-testes.md`](docs/relatorio-testes.md) (e em PDF,
com os trechos de código de cada cenário). Para refazer: `sh validation/run_all.sh` (requer Octave e
Python com NumPy, SciPy e mpmath).

O pacote é o objeto do trabalho de conclusão de curso *Computação Numérica Integrada ao LaTeX com
LuaTeX: Uma Abordagem para Resolução de Sistemas Lineares* (UEFS). O mapa
[`docs/tcc/README.md`](docs/tcc/README.md) indica, para cada tabela e resultado do artigo, o cenário
de validação, o arquivo de dados e o comando que o reproduz.

## Limitações

- Exige LuaLaTeX; não funciona com pdfLaTeX nem XeLaTeX.
- O cálculo é numérico (dupla precisão), não simbólico: frações como `1/3` são aceitas, mas viram
  decimais com 16 algarismos.
- Sistemas sem solução única dão o código `singular`; a classificação (indeterminado ou impossível)
  vai para a mensagem e para `\getSystemClass`.
- Em sistemas complexos não hermitianos, o ω automático do SOR vale 1.
- Mensagens só em português.

## Repositório e problemas

- Código-fonte e versões: <https://github.com/brendabo1/luanumsolve>
- Relatar um problema ou sugerir uma melhoria: <https://github.com/brendabo1/luanumsolve/issues>

## Licença

LaTeX Project Public License, versão 1.3c ou posterior. Veja `LICENSE`.

## Autoria

Brenda Barbosa de Oliveira. Desenvolvido como trabalho de conclusão de curso.
