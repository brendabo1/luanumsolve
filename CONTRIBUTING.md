# Contribuindo com o luanumsolve

Este guia descreve a arquitetura, as convenções de código e o que se espera de uma mudança. O manual
do usuário (`src/doc/luanumsolve-doc.tex`) descreve o pacote do ponto de vista de quem o usa.

## Objetivo e escopo

Pacote LuaLaTeX para estudantes e autores resolverem sistemas lineares **pequenos e médios** direto
no documento, sem calcular fora e copiar o resultado. A prioridade é **clareza didática e
robustez**, não desempenho bruto. Sistemas enormes e métodos de Krylov (CG, GMRES), LU esparsa e
precondicionadores estão fora do escopo.

## Ambiente

- TeX Live ou MiKTeX recente com `lualatex`, `texlua` e `makeindex`.
- Para os testes de integração e o manual: `babel` (português), `hyperref`, `siunitx`, `tcolorbox`,
  `imakeidx` e `booktabs`. O **pacote** em si só depende de `iftex` e `amsmath`.
- Os módulos Lua rodam com `texlua` (Lua 5.3 do LuaTeX); não é preciso instalar Lua.

```sh
sh run_tests.sh                               # tudo: unidade, integração TeX, exemplo e manual
texlua tests/unit/test_direct_solvers.lua     # um módulo
texlua bench/bench_direct_solvers.lua         # medições de desempenho
sh build.sh                                   # dist/luanumsolve/ e luanumsolve-<versão>.zip, com o manual em PDF
```

Execute na raiz do repositório. Os testes TeX compilam em `build/test`, sobre uma cópia plana de
`src/`, do mesmo modo que o usuário instala. `build/` e `dist/` são gerados e ficam fora do git.
O manual compilado fica versionado em `doc/luanumsolve-doc.pdf`: o `build.sh` o atualiza, e um commit
que muda `src/` deve levar o PDF novo junto (o CI falha se `src/` mudou depois do último PDF).

## Arquitetura

As dependências vão em um só sentido:

```
luanumsolve.sty ─► bridge ─► input  (leitura do que o usuário escreveu)
                          ─► output (tudo o que vai para o TeX)
                          ─► direct_solvers, iterative_solvers, equations, complex_systems
                                     └─► expressions ─► complex ─► utils
```

Entre os numéricos: `direct_solvers` e `complex_systems` usam `rank`; `complex_systems` usa
`complex_iterative`, que usa `iterative_solvers`.

| Arquivo | Responsabilidade |
|---|---|
| `src/tex/luanumsolve.sty` | Só a camada TeX: opções, comandos, tabela de métricas. Não faz contas. |
| `luanumsolve_bridge.lua` | Ponto de entrada. Estado do documento (resultados, sistemas preparados), execução protegida por `pcall`, medição de tempo e memória. O comentário do topo lista os campos do resultado publicado. |
| `luanumsolve_input.lua` | Opções (`In.options`), vetores, matrizes densa, esparsa e complexa (entradas reais: número ou expressão, `In.real_field`), nome do método, referências `\calcSolutionValue` indisponíveis. |
| `luanumsolve_output.lua` | Formatação, publicação das macros, avisos. Único módulo, além da ponte, que conhece o TeX. |
| `luanumsolve_direct_solvers.lua` | Gauss e LU: pivotamento parcial, equilíbrio por potências de 2, rcond (Hager/Higham), crescimento, refinamento com resíduo Dot2; Cholesky com equilíbrio simétrico; determinante e inversa. |
| `luanumsolve_rank.lua` | Classificação pelo posto (determinado, indeterminado, impossível), real e complexa lado a lado: exata por Bareiss com entradas inteiras (inteiros gaussianos), numérica nos demais casos. |
| `luanumsolve_iterative_solvers.lua` | Jacobi, Gauss-Seidel, SOR e SSOR sobre CSR; divergência e estagnação; ω por Lanczos; reordenação de diagonal nula. |
| `luanumsolve_equations.lua` | Bisseção e Newton complexo. Recebem funções Lua, não texto. |
| `luanumsolve_complex_systems.lua` | Gauss, LU e Cholesky complexos com o mesmo diagnóstico dos reais (equilíbrio, rcond, refinamento, aviso), determinante e inversa; despacha os iterativos. |
| `luanumsolve_complex_iterative.lua` | Jacobi, Gauss-Seidel, SOR e SSOR complexos com o controle comum `I.iterate`. |
| `luanumsolve_expressions.lua` | Leitor de expressões: `tokenize` → `parse` → `evaluate`; derivada automática (`E.dual`). |
| `luanumsolve_complex.lua` | Aritmética complexa e funções elementares. |
| `luanumsolve_utils.lua` | `C.DEFAULTS` (fonte única dos valores padrão), `C.CODES`, convenção de retorno, leitura numérica estrita. |

### Convenções

- **Retorno dos módulos numéricos:** uma tabela com `code` (um de `C.CODES`), `message`, `x` (se há
  solução), `converged` (nos iterativos) e indicadores (`iterations`, `residual`, `rcond`...). A
  ponte copia esses campos para o resultado (`absorb`).
- **Erro de entrada do usuário** não é retorno: é `C.raise(code, mensagem)`. `error(texto, 0)` sem
  posição vira `input`; um erro com `arquivo:linha:` é bug e vira `error` com "Erro interno".
- **Códigos** são sempre um de `C.CODES` (`ok`, `singular`, `nonfinite`, `dimension`, `illcond`,
  `limit`, `diverged`, `stagnated`, `zerodiag`, `badomega`, `timeout`, `input`, `error`, `cleared`, `notspd`).
  A publicação rebaixa qualquer outro para `error`.
- **Valores padrão** só em `C.DEFAULTS`. O `.sty` guarda as opções vazias em `\lns@opt@<chave>` e o
  Lua completa.
- **Interface pública:** nomes no padrão `\<verbo><Objeto>[<Propriedade>]`. Verbos: `solve` (resolve
  e guarda num id), `compute` (inversa), `prepare`/`clear`, `get` (exibe, formatado), `calc` (valor
  cru, expansível, com o mesmo nome do `get`), `set` e `If…TF`. Objetos: `Solution`, `System` (a
  matriz), `Method` (a execução), `Inverse` e `Result`. Escolhas de cálculo são chaves
  (`method`, `field`, `format`...), válidas no pacote, em `\luanumsolveSetup` e no argumento opcional
  do comando; um comando novo segue esse padrão, e não cria um nome por variante. Use
  `\NewDocumentCommand`, e `\NewExpandableDocumentCommand` para o que só lê campos publicados. Na
  ponte, as entradas da interface (`api.solve_system`, `api.solve_equation`...) só leem as chaves e
  despacham para as funções de cada caminho.
- **Nomes TeX internos** usam o prefixo `lns@`; a tabela Lua global é `luanumsolve`. Nunca
  sobrescreva macros existentes.
- **Argumentos TeX → Lua** passam por `\lns@lstr` (expande, `\detokenize`, `\luaescapestring`). Não
  use `\luastring`: é do `luacode`, que o pacote não carrega, e não faz `\detokenize`, do qual a
  detecção de `\lns@na` depende.
- **Textos que vão para o PDF** (situação, rótulos, Sim/Não) são em português com acentos (UTF-8).
  Os `\PackageError` do `.sty` ficam em ASCII.
- **Compatibilidade:** Lua 5.3 (LuaTeX) e LuaJIT. Não use `//`, `math.tointeger`, `math.type`,
  operadores bit a bit, `utf8` nem `string.pack`; para `atan2`, use `math.atan2 or math.atan`.
  `tests/unit/test_utils.lua` procura esses recursos em `src/lua`.
- **Espelho real/complexo:** `complex_systems` repete as operações de `direct_solvers` na mesma ordem,
  e com partes imaginárias nulas os dois dão o mesmo resultado bit a bit (o mesmo vale para os
  iterativos e para a classificação). Mudou um lado, mude o outro; as propriedades CT-19, CT-19c,
  CT-19e e CT-27c falham se eles se afastarem.

## Decisões de projeto (e por quê)

- **Ponto flutuante como motor.** Aritmética racional exata (Bareiss) estoura inteiros por volta de
  n = 12 e não se mostrou mais rápida. Frações entram, no futuro, só como entrada e exibição.
- **Gauss = `lu_factor` + `lu_solve` por coluna**, bit a bit igual à LU. Por isso o Gauss também tem
  rcond, crescimento, `illcond` e refinamento (`refine=auto` refina quando rcond < 10⁻³).
- **O método é sempre escolhido pelo usuário.** Não há escolha automática nem troca de método em
  caso de falha: o texto deve descrever o que de fato foi calculado.
- **Armazenamento:** iterativos sempre em CSR, diretos sempre densos (`\getMethodStorage` informa qual).
- **Aritmética exata sem inteiros de 64 bits:** o Bareiss trabalha com inteiros em doubles (abaixo de
  2⁵⁰) e passa a pares de doubles quando um produto excede 2⁵²; assim roda também no LuaJIT.
- **Aviso de sensibilidade:** se eps ≤ rcond < 100u, o código continua `ok` (para não quebrar
  encadeamentos) e o log informa o κ estimado e quanto a solução pode variar. O limiar é 100u, e não
  10u, porque o estimador de Hager pode subestimar κ em até 10 vezes. LAPACK e Octave não avisam
  nessa faixa.
- **Valor separado da exibição:** `\calcSolutionValue` devolve `%.17g` (ida e volta exata) e é expansível;
  `\getSolution…` só formatam. Um componente indisponível expande para `\lns@na{id}{i}`, que mostra
  N/D no texto e é recusado (`input`) quando usado como entrada.
- **Forma polar:** na entrada, `r∠θ` tem θ sempre em graus (como nas calculadoras de engenharia), e
  `cis(θ)` usa radianos; na exibição, `complex-format` e `angle-unit` só afetam valores complexos.
- **Leitura estrita:** vírgula decimal e hexadecimal são recusados na matriz real; toda mensagem de
  entrada inválida indica linha e coluna.

## Testes

**Todo código novo precisa de teste**, e `sh run_tests.sh` deve terminar com
`TODOS OS TESTES PASSARAM` (status 0) antes de uma mudança ser dada como pronta.

| Arquivo | O que cobre |
|---|---|
| `tests/unit/test_utils.lua` | aritmética inteira exata, pares (re, im), portabilidade para o LuaJIT, todo comando público presente em `tests/tex` |
| `tests/unit/test_direct_solvers.lua` | Gauss, LU, Cholesky, rcond, refinamento, aviso de sensibilidade, determinante, posto, inversa |
| `tests/unit/test_iterative_solvers.lua` | métodos iterativos, ω, divergência, diagonal nula |
| `tests/unit/test_expressions.lua` | leitor de expressões, aritmética complexa, equações, derivada automática, forma polar |
| `tests/unit/test_complex_systems.lua` | sistemas complexos: diretos, iterativos, Cholesky, diagnóstico, determinante, posto, inversa |
| `tests/unit/test_bridge.lua` | ponte, entrada, saída, publicação, encadeamento |
| `tests/unit/test_properties.lua` | propriedades com semente fixa (escala por 2ᵏ, permutação, denso × esparso, real × complexo) |
| `tests/tex/test_commands.tex` | todos os comandos no LuaLaTeX |
| `tests/tex/test_chaining.tex` | resultado de um cálculo como entrada de outro |
| `tests/tex/test_ambiente.tex` | convivência com babel (português), hyperref e siunitx |
| `tests/tex/test_api.tex` | todo comando público executado ao menos uma vez, com os valores conferidos |
| `tests/tex/test_artigo.tex` | as listagens do artigo do TCC que executam o pacote, com os valores citados no texto |

Linhas como `CT-25: ok (...)` identificam cenários do plano de validação
([`docs/plano-testes.md`](docs/plano-testes.md)): 37 cenários, em 10 grupos, que comparam o pacote com
gabarito exato (frações, ou 60 algarismos nas entradas por expressão), com o GNU Octave e com
NumPy/SciPy/LAPACK. Na última execução, os 37 foram aprovados; o resultado está em
[`docs/relatorio-testes.md`](docs/relatorio-testes.md) e, com os trechos de código de cada cenário, em
[`docs/relatorio-testes.pdf`](docs/relatorio-testes.pdf).

### Validação

```sh
sh validation/run_all.sh        # gera os casos, roda o pacote e as referências, mede a compilação e gera o relatório
SKIP_COMPILE=1 sh validation/run_all.sh   # sem a medição do tempo de compilação (mais rápido)
```

| Etapa | Arquivo | Saída |
|---|---|---|
| Casos e gabarito exato (só a biblioteca padrão do Python) | `validation/gen_cases.py` | `validation/cases.json`, `cases.lua` |
| Pacote em todos os casos (`texlua`) | `validation/run_luanumsolve.lua` | `validation/results/luanumsolve.json` |
| Referência GNU Octave | `validation/ref_octave.m` | `validation/results/octave.json` |
| Referência NumPy/SciPy/LAPACK (também roda no Google Colab) | `validation/ref_python.py` | `validation/results/python.json` |
| Tempo de compilação (15 rodadas intercaladas) | documentos de `validation/tex/` | `validation/results/compile.json` |
| Critérios, relatório e tabelas | `validation/report.py`, `explicacoes.py`, `report_pdf.py` | `docs/relatorio-testes.md` e `.pdf`, `docs/tcc/tabelas/*.tex` |

Os resultados brutos da última execução ficam versionados em `validation/results/`, para que o
relatório possa ser conferido sem refazer as medições. As referências exigem Octave (9.4 usado na
última execução) e Python com NumPy, SciPy e mpmath; sem eles, a etapa correspondente é pulada.

Afirmações de desempenho precisam de medição (`bench/`), não de suposição. Os tempos de resolução
citados no artigo do TCC (chamada completa ao `\solveSystem` e Cholesky contra LU) são reproduzidos
por `texlua bench/bench_artigo.lua`.

## Documentação

Ao mudar um comando, uma opção ou uma mensagem, atualize o manual (`src/doc/luanumsolve-doc.tex`),
o `README.md` e o `CHANGELOG.md`. Os exemplos do manual são executados pelo pacote; os ambientes
`exemplo` e `codigo` **não podem ter argumento opcional** (procurar o `[` leria a primeira linha
antes do modo literal e engoliria o comando que abre o exemplo).

## Versões

O número da versão aparece em `\ProvidesPackage` (`luanumsolve.sty`) e em `api.version`
(`luanumsolve_bridge.lua`); o `build.sh` recusa gerar o pacote se os dois diferirem. O projeto segue
[versionamento semântico](https://semver.org/lang/pt-BR/).

## Limites conhecidos e roteiro

Limites:
- o ω automático é heurístico (matriz simétrica e consistentemente ordenada);
- em complexos não hermitianos o ω automático vale 1 (a fórmula de Young supõe autovalores reais);
- frações e expressões nas matrizes reais são calculadas em dupla precisão (`1/3` não é exato);
- o Newton reconhece o platô de underflow (`exp(z)` a partir de 0 dá `diverged` perto de z = −746), mas
  uma função que só se anula por underflow em pontos isolados ainda poderia enganá-lo.

Roteiro sugerido:
1. Exibição da solução como fração (reconstrução validada pelo resíduo).
2. Pivotamento selecionável no Gauss (`none`/`partial`/`complete`).
3. Modo passo a passo (matriz aumentada por etapa, L/U/P, tabela de iterações), limitado a n ≤ 8.
4. Interface chave-valor e definição única da matriz (gera `bmatrix` e resolve).
5. Thomas com pivotamento, mínimos quadrados, Newton multivariado.
6. Documentação `.dtx`, cache entre compilações, mensagens em inglês.
