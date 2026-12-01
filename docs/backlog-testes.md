# Backlog de testes do `luanumsolve`

> **Este arquivo é o backlog**, não o plano em execução. O plano executável, com os cenários rodados a cada versão e os critérios de aprovação, está em [`plano-testes.md`](plano-testes.md); o relatório da última execução está em [`relatorio-testes.md`](relatorio-testes.md). Aqui ficam todos os cenários levantados, inclusive os de algoritmos ainda não implementados (⏳) e os que exigem infraestrutura fora do escopo atual (CI multi-distribuição, estudo com usuários, fuzzing). Quando um item do backlog passa a ser executado, ele ganha um ID `CT-` no plano.

Este backlog diz **o que** testar, **como medir**, **com o que comparar** e **quando um teste passa**. Ele vale para os algoritmos que já existem e para os do [`plano-melhorias.md`](plano-melhorias.md).

Na coluna **Situação**, ✅ indica que o cenário já está coberto pela suíte atual (`test_*.lua`, `test_chaining.tex`), ◐ que está coberto em parte, ☐ que o cenário não tem teste e ⏳ que depende de um algoritmo ainda não implementado.

---

## 1. Objetivos e níveis

| Nível | Pergunta que responde | Onde mora |
|---|---|---|
| **N1. Unidade (Lua)** | Cada algoritmo dá a resposta certa e o `code` certo? | `test_direct_solvers.lua`, `test_iterative_solvers.lua`, `test_expressions.lua`, `test_bridge.lua` |
| **N2. Propriedades / metamórfico** | As invariâncias matemáticas valem para entradas aleatórias? | `test_props.lua` (novo, com semente fixa) |
| **N3. Integração TeX** | Macros, catcodes, expansão, encadeamento e avisos funcionam num documento real? | `test_commands.tex`, `test_chaining.tex`, `test_tex_*.tex` (novos) |
| **N4. Precisão contra referência** | O erro está dentro do que a teoria prevê e do que LAPACK, Octave ou mpmath entregam? | `refbank/` + `compare_ref.lua` (novo) |
| **N5. Desempenho** | Quanto custa, como escala e se piorou desde a versão anterior? | `bench_*.lua` |
| **N6. Compatibilidade** | Funciona em TeX Live, MiKTeX e Overleaf, com babel, hyperref e beamer? | matriz de CI |
| **N7. Usabilidade e didática** | Um estudante usa sem ajuda e entende o diagnóstico? | protocolo com usuários (seção 10) |

## 2. Métricas e definições

Notação: u = 2⁻⁵³ ≈ 1,11·10⁻¹⁶; x̂ é a solução calculada; x é a exata; r = b − A·x̂.

| Métrica | Definição | Uso |
|---|---|---|
| Resíduo | ‖r‖∞ | Sempre se reporta, mas sozinho não basta, porque depende da escala |
| **Erro retroativo normwise** (Rigal-Gaches) | η = ‖r‖∞ / (‖A‖∞‖x̂‖∞ + ‖b‖∞) | Critério principal de estabilidade de métodos diretos |
| Erro retroativo componentwise (Oettli-Prager) | ω = maxᵢ \|rᵢ\| / (\|A\|\|x̂\| + \|b\|)ᵢ | Verifica o refino. Deve chegar a ~u após o Dot2 |
| **Erro direto relativo** | ‖x̂ − x‖∞ / ‖x‖∞ | Só existe com x exato conhecido (seção 6) |
| Algarismos corretos | −log₁₀(erro direto) | Forma legível para o TCC e as tabelas |
| Distância em ULPs | \|x̂ᵢ − xᵢ\| / ulp(xᵢ) | Comparação fina com outra implementação |
| κ e `rcond` | κ₁ = ‖A‖₁‖A⁻¹‖₁ exato, de mpmath ou SVD, contra o `rcond` estimado | Qualidade do estimador: espera-se 1 ≤ rcond_est·κ₁ ≤ 10 (seção 4.1) |
| Fator de crescimento | ρ = maxᵢⱼ\|uᵢⱼ\| / maxᵢⱼ\|aᵢⱼ\| | Alarme de instabilidade (Wilkinson) |
| Passos de refino | inteiro | Comparar com `dgerfs`/`dgesvx` |
| Iterações | k até o critério | Comparar com uma implementação de referência que use o mesmo critério |
| Taxa observada | ‖rₖ₊₁‖/‖rₖ‖ média das últimas iterações | Deve estar próxima de ρ(G) teórico |
| Ordem de convergência empírica | q ≈ log(eₖ₊₁/eₖ) / log(eₖ/eₖ₋₁) | Bisseção ≈ 1 (razão ½), Newton ≈ 2, secante ≈ 1,618, Brent > 1 |
| Avaliações de f | contagem | Custo real dos métodos de raiz |
| Tempo | CPU por `os.clock`, melhor de k e mediana | Ver seção 9 |
| Memória | `collectgarbage("count")` antes e depois, e pico amostrado | Ver seção 9 |
| Código | valor de `C.CODES` | Deve ser **exatamente** o esperado em todo cenário |

## 3. Critérios de aceitação numérica

| Classe | Critério |
|---|---|
| Direto, bem condicionado (κ·u < 10⁻⁶) | η ≤ 10·n·u e erro direto ≤ 10·n·κ∞·u |
| Direto com refino (κ·u < 0,1) | ω ≤ 4u após o refino; erro direto ≤ 10u·(1 + κ·u·n) |
| Direto, mal condicionado (κ·u ≥ 0,1) | `code = illcond` ou `singular`, nunca `ok` silencioso |
| Singular exato | `code = singular`, com a coluna citada na mensagem |
| Iterativo convergente | ‖r‖/‖b‖ ≤ tol (relativo) ou ‖r‖ ≤ tol (absoluto); iterações = referência ± 1 |
| Iterativo divergente | `diverged` em menos de 100 iterações quando ρ > 1,05 |
| Raiz real (Brent/bisseção) | \|x̂ − x*\| ≤ 2·(tol + 4u\|x*\|) |
| Raiz por Newton | \|x̂ − x*\| ≤ tol·(1 + \|x*\|) e q ≈ 2 nas três últimas iterações (raiz simples) |
| Valor cru (`\calcValue`) | `tonumber(raw(x)) == x` bit a bit |
| Exibição | n algarismos significativos corretos e `-0` nunca aparece |

---

## 4. Catálogo de cenários

### 4.1 Métodos diretos reais (Gauss, LU)

| ID | Cenário | Entrada | Esperado | Situação |
|---|---|---|---|---|
| D-01 | Solução inteira 2×2 | [[2,1],[1,3]], b=[4,7] | x=(1,2), η=0, `ok` | ✅ |
| D-02 | Solução fracionária | sysBeta do TCC | erro direto ≤ 2u | ✅ |
| D-03 | n = 1 | [[5]], b=[10] | x=2 | ☐ |
| D-04 | Identidade, permutação, diagonal | n=1..20 | x exato, 0 trocas (identidade) | ☐ |
| D-05 | Triangular superior e inferior | aleatória | x exato para entradas inteiras com solução inteira | ☐ |
| D-06 | Pivô nulo que exige troca | [[0,1],[1,0]] | x=(3,2), 1 troca | ✅ |
| D-07 | Pivô minúsculo | [[1e-20,1],[1,1]] | x=(1,1), `ok` | ✅ |
| D-08 | Singular exato | [[1,2],[2,4]] | `singular`, coluna 2 | ✅ |
| D-09 | Singular com posto n−2 | 4×4 com duas linhas repetidas | `singular` | ☐ |
| D-10 | Quase singular | [[1,1],[1,1+1e-15]] | `illcond`, nunca `ok` | ◐ |
| D-11 | Hilbert n=2..13 (entradas inteiras via mmc) | x=(1..1) | Tabela 3 do TCC reproduzida; n=12 `illcond`, n=13 `singular` | ◐ |
| D-12 | Vandermonde n=5..15 com nós equiespaçados | x conhecido | erro dentro do critério da seção 3 para o κ medido | ☐ |
| D-13 | Matriz de crescimento de Wilkinson n=10, 30, 60 | 1 na diagonal, −1 abaixo, 1 na última coluna | crescimento = 2ⁿ⁻¹ reportado; aviso quando > 10⁸; com `pivot=complete` (⏳) o erro cai | ☐ |
| D-14 | Escala extrema por linhas | linhas multiplicadas por 10^{±150} | mesmo x da matriz sem escala (equilíbrio) | ◐ |
| D-15 | Escala extrema por colunas | colunas de 1 a 10⁻¹⁸ | η ≈ u (caso do adendo da análise) | ✅ |
| D-16 | Entradas perto do overflow | 1e307 | `ok` com equilíbrio, ou `nonfinite` com mensagem clara | ☐ |
| D-17 | Subnormais | 1e-310 | sem perda silenciosa: `ok` ou aviso | ☐ |
| D-18 | NaN, Inf, `nan`, `inf` no texto | — | `input`, com linha e coluna citadas | ◐ |
| D-19 | Vários RHS | 3 colunas | cada coluna é bit a bit igual à solução isolada | ◐ |
| D-20 | Gauss contra LU | 50 matrizes aleatórias | bit a bit iguais | ✅ |
| D-21 | `refine=off/auto/always` | Hilbert 8 | passos 0 / 3 / 3; erro conforme a seção 3 | ◐ |
| D-22 | `equilibrate=none/rows/both` | D-14, D-15 | `none` falha ou perde precisão, `both` resolve | ☐ |
| D-23 | `max-dimension` | n = limite e limite+1 | `ok` e depois `limit` | ◐ |
| D-24 | `time-limit` | n=400 com limite de 0,01 s | `timeout` | ☐ |
| D-25 | Sistema preparado e reaproveitado | `\prepareSystemNxN` + 2× compute | `getMethodFactorReused = true` na 2ª chamada; mesma solução | ◐ |
| D-R01 | `rcond` contra κ₁ exato | 200 aleatórias + Hilbert + Vandermonde | 1 ≤ rcond_est·κ₁ ≤ 10 em ≥ 95 % dos casos; nunca < 1 | ☐ |
| D-R02 | `rcond` igual ao do LAPACK | mesmas matrizes, `dgecon` na mesma matriz equilibrada | razão entre 0,5 e 2 | ☐ |
| D-G01 | Fator de crescimento contra o do Octave | `[L,U,P]=lu(A)` | igual até 1e-12 relativo | ☐ |

**Pivotamento (⏳ 2.1).**

| ID | Cenário | Esperado |
|---|---|---|
| D-P01 | `pivot=none` em D-07 | x=(0,1) errado **com aviso** de crescimento |
| D-P02 | `pivot=none` em D-06 | `zerodiag`/`singular` com a mensagem "pivô nulo sem pivotamento" |
| D-P03 | `pivot=complete` em D-13 com n=60 | crescimento ≤ n, erro ≤ 10nu |
| D-P04 | `partial` contra `complete` em 500 matrizes aleatórias | mesma precisão (diferença ≤ 1 algarismo) |
| D-P05 | `complete` em matriz singular de posto r | detecta o posto r (base para o roteiro 4) |
| D-P06 | Valor inválido de `pivot` | `input` com a lista de valores aceitos |

**Cholesky (⏳ 2.2).**

| ID | Cenário | Esperado |
|---|---|---|
| D-CH01 | Pascal n=5..12 (SPD, det=1, inversa inteira) | x exato com b=A·1 |
| D-CH02 | Lehmer, minij, tridiag(−1,2,−1) | erro conforme a seção 3 |
| D-CH03 | Simétrica indefinida [[1,2],[2,1]] | código de "não SPD", coluna 2 |
| D-CH04 | Não simétrica | `input`: "matriz não simétrica" (tolerância relativa 10·u·‖A‖) |
| D-CH05 | SPD quase singular (Hilbert 10) | `illcond`; resultado igual ao da LU em ±1 algarismo |
| D-CH06 | Cholesky contra LU em 200 SPD aleatórias | mesma solução até 10nκu; Cholesky ≈ 2× mais rápido (medido) |

**Thomas (⏳ 2.3).**

| ID | Cenário | Esperado |
|---|---|---|
| D-T01 | tridiag(−1,2,−1), n=10..10⁴ | erro ≤ 10nκu; tempo linear (expoente de ajuste 0,9–1,1) |
| D-T02 | Pivô diagonal 10⁻¹⁷ | erro 0 com pivotamento (protótipo) |
| D-T03 | Pivô diagonal 0 | resolve com pivotamento |
| D-T04 | Singular | `singular` |
| D-T05 | Tamanhos inconsistentes de sub/diag/sup | `dimension` |

**QR, posto e classificação (⏳ 2.4).**

| ID | Cenário | Esperado |
|---|---|---|
| D-Q01 | Determinado | classe "determinado", mesmo x que a LU |
| D-Q02 | Indeterminado compatível (posto 2, n=3) | classe "indeterminado", 1 grau de liberdade, solução particular com resíduo ~u |
| D-Q03 | Impossível ([[1,1],[1,1]], b=(1,2)) | classe "impossível", resíduo mínimo reportado |
| D-Q04 | Posto numérico perto da tolerância (σ_min = 10⁻¹³‖A‖) | posto igual ao do `rank` do MATLAB/Octave na mesma tolerância |
| D-Q05 | Mínimos quadrados: ajuste de reta a 10 pontos | coeficientes iguais aos do `polyfit`/`numpy.polyfit` até 1e-12 relativo |
| D-Q06 | Mínimos quadrados mal condicionado (Vandermonde grau 10) | QR melhor que as equações normais (comparar os dois) |
| D-Q07 | Retangular m<n | solução básica ou de norma mínima, documentado qual |
| D-Q08 | Matriz nula | posto 0; `b=0` dá indeterminado e `b≠0` impossível |

**SVD, determinante, inversa, RREF e frações (⏳).**

| ID | Cenário | Esperado |
|---|---|---|
| D-S01 | σ de diag(3,2,1) permutada | (3,2,1) exatos |
| D-S02 | κ₂ de Hilbert n=4..10 | igual ao do mpmath até 1e-10 relativo (n ≤ 8) |
| D-S03 | Posto pelo SVD contra o posto pelo QR em 200 casos de posto deficiente | iguais |
| D-S04 | Pseudo-inversa | as quatro condições de Penrose com tolerância 10nu‖A‖ |
| D-DET01 | det de matrizes inteiras pequenas | inteiro exato (comparar com SymPy) |
| D-DET02 | det(Pascal n) = 1 | erro ≤ 10nκu |
| D-DET03 | det(H₁₅) ≈ 10⁻¹²⁰ e det(10⁸·I₅₀) = 10⁴⁰⁰ | sem underflow/overflow; mantissa e expoente corretos |
| D-DET04 | Sinal da permutação | det de uma permutação ímpar = −1 |
| D-DET05 | Singular | det = 0 exato ou \|det\| ≤ u·∏‖linhas‖, com aviso |
| D-INV01 | Inversa de Hilbert n=4..8 | comparar com a inversa inteira exata (fórmula fechada) |
| D-INV02 | A·A⁻¹ − I | ‖·‖ ≤ 10nκu |
| D-INV03 | Inversa de singular | `singular` |
| D-INV04 | κ exato (‖A‖‖A⁻¹‖) contra a estimativa | razão em [1,10] |
| D-RREF01..05 | Determinado, indeterminado com 1 e 2 parâmetros, impossível, com zeros fora de ordem | forma escalonada reduzida igual à do SymPy `rref()` em entradas racionais |
| D-F01 | x = (1/3, 2/7) | exibe "1/3", "2/7" |
| D-F02 | x = (π, √2) | não exibe fração e mantém o decimal |
| D-F03 | x = 0,1 + 1e-12 | não força 1/10, porque o resíduo da fração é pior |
| D-F04 | Denominador no limite D | respeita D |
| D-F05 | Negativo e zero | "−3/4" e "0" |
| D-F06 | `\calcValue` com frações ativas | continua `%.17g` e não a fração |

### 4.2 Métodos iterativos (Jacobi, GS, SOR, SSOR)

| ID | Cenário | Esperado | Situação |
|---|---|---|---|
| I-01 | Estritamente dominante n=20 (diag 4, vizinhos −1) | todos convergem; iterações GS ≈ metade das do Jacobi (Tabela 5 do TCC) | ✅ |
| I-02 | Fracamente dominante e irredutível | converge | ☐ |
| I-03 | SPD não dominante (Lehmer) | GS converge; Jacobi pode divergir; a mensagem diz isso | ☐ |
| I-04 | **Jacobi converge e GS diverge**: [[1,2,−2],[1,1,1],[2,2,1]] | Jacobi em ≤ 3 iterações (ρ_J=0); GS `diverged` | ☐ |
| I-05 | **GS converge e Jacobi diverge**: [[2,−1,1],[2,2,2],[−1,−1,2]] | Jacobi `diverged` (ρ_J=√5/2); GS converge (ρ=½) | ☐ |
| I-06 | Diagonal nula resolvível por permutação | [[0,1],[1,0]] dá `permuted=true` e converge | ✅ |
| I-07 | Diagonal nula sem permutação possível | coluna nula dá `zerodiag` | ✅ |
| I-08 | Poisson 1D n=50, 100, 200 | iterações de GS ∝ n² e de SOR(ω_opt) ∝ n (ajuste de expoente) | ◐ |
| I-09 | Poisson 2D 10×10 e 20×20 (5 pontos) | ρ_J = cos(πh) estimado até 1e-3 | ☐ |
| I-10 | `max-iterations` atingido | `limit`, com a última estimativa publicada e o aviso | ✅ |
| I-11 | Estagnação (tol abaixo do alcançável, 1e-20) | `stagnated` antes do limite | ✅ |
| I-12 | Divergência rápida | `diverged` em < 100 iterações | ✅ |
| I-13 | `initial-guess` correto, de tamanho errado e com valor inválido | menos iterações / `dimension` / `input` | ◐ |
| I-14 | x0 igual à solução exata | 0 ou 1 iteração, `ok` | ☐ |
| I-15 | `residual-mode=absolute/relative` com b em escala 10⁶ | critérios diferentes e documentados | ☐ |
| I-16 | Tolerância 0, negativa ou não numérica | `input` | ◐ |
| I-17 | Entrada esparsa: triplas duplicadas | soma, ou recusa documentada | ☐ |
| I-18 | Entrada esparsa: índice fora de 1..n, linha sem nenhuma entrada | `dimension` / `zerodiag` | ◐ |
| I-19 | Mesma matriz densa e esparsa | iterações e x bit a bit iguais | ☐ |
| I-20 | `deterministic=true` | duas execuções iguais bit a bit | ☐ |
| I-S01 | ω = 1 | SOR idêntico ao GS (bit a bit) | ☐ |
| I-S02 | ω ≤ 0 ou ω ≥ 2 | `badomega` | ✅ |
| I-S03 | ω ótimo teórico 2/(1+sin(πh)) em Poisson 1D | iterações ≤ as de qualquer ω na grade 1,0..1,99 (varredura) | ☐ |
| I-S04 | ω automático contra o teórico | \|ω_auto − ω_opt\| ≤ 0,01 em n ≤ 100 | ◐ |
| I-S05..07 | ω automático em n = 200, 500, 1000 | registrar o desvio; após I5 (⏳), desvio ≤ 0,01 | ☐ |
| I-S08 | Vermelho-preto (⏳ I4) em Poisson 2D | iterações ≤ as da ordem natural | ⏳ |
| I-SS01 | SSOR em SPD | converge; a mensagem diz que exige A simétrica | ☐ |
| I-G01..06 | Mensagem de garantia de convergência (⏳ I1) para os casos I-01..I-05 e I-09 | frase correta: "garantida (dominância)", "garantida (SPD)", "sem garantia, ρ≈…" | ⏳ |
| I-H01..03 | Histórico (⏳ I2) | tamanho ≤ limite; taxa observada ≈ ρ(G) ± 5 %; ‖r‖ final = residual publicado | ⏳ |
| I-J07 | Jacobi ponderado (⏳ I3) ω=2/3 em Poisson | fator de suavização dos modos altos ≈ 1/3 | ⏳ |

### 4.3 Equações escalares

**Bisseção e Brent (Brent ⏳ E1).**

| ID | Cenário | Esperado | Situação |
|---|---|---|---|
| E-B01 | x²−2 em [1,2] | √2 até tol; iterações = ⌈log₂((b−a)/tol)⌉ ± 1 | ✅ |
| E-B02 | Raiz no extremo (f(a)=0) | devolve a, com 0 iterações | ☐ |
| E-B03 | Sem troca de sinal | `input`: "f(a) e f(b) com o mesmo sinal" | ✅ |
| E-B04 | Raiz dupla (x−1)² | sem troca de sinal dá `input`, com dica de multiplicidade par | ☐ |
| E-B05 | Função íngreme 1e10·(x−1) | converge pela largura (após C2) | ☐ |
| E-B06 | Função plana (x−1)⁹ | não declara raiz enquanto o intervalo for largo | ☐ |
| E-B07 | Polo 1/(x−0,3) | `nonfinite` (já testado); após C2, nunca `ok` | ✅ |
| E-B08 | tan(x) em [1,2] (polo em π/2) | nunca `ok` | ◐ |
| E-B09 | Intervalo invertido (a > b) e a = b | aceita invertido ou recusa com `input` | ☐ |
| E-R01..08 | Os mesmos casos com Brent | mesmas raízes; avaliações ≤ as da bisseção; igual ao `brentq` do scipy em ±2 avaliações | ⏳ |

**Newton (complexo hoje; real, secante e ponto fixo ⏳ E2).**

| ID | Cenário | Esperado | Situação |
|---|---|---|---|
| E-N01 | z²+1 a partir de 1+i | i; q ≈ 2 | ✅ |
| E-N02 | z³−1 a partir de três chutes diferentes | as três raízes da unidade | ◐ |
| E-N03 | Raiz múltipla (z−1)² | converge linearmente (razão ½), sem `stagnated` falso | ☐ |
| E-N04 | Derivada zero (z² a partir de 0) | `singular` | ✅ |
| E-N05 | Ciclo: z³−2z+2 a partir de 0 | `limit` ou `stagnated`, nunca `ok` | ☐ |
| E-N06 | Divergência: atan(z) a partir de 1,5 | `limit`/`stagnated`/`nonfinite` | ☐ |
| E-N07 | Chute real em raiz complexa (z²+1, z0=1) | documentar o comportamento (sai do eixo real?) | ☐ |
| E-N08 | **Underflow: exp(z) a partir de 0** | hoje dá `limit` com limite 50 (bug documentado); após C1, nunca `ok` | ◐ |
| E-N09 | Derivada errada informada pelo usuário | convergência lenta; após AD, mensagem de inconsistência | ☐ |
| E-N10..16 | Newton real, secante e ponto fixo: x=cos x, x³−x−2, e^x=3x, g com \|g'\|>1 | raízes; q ≈ 2 / 1,618 / 1; ponto fixo divergente detectado | ⏳ |
| E-AD01..06 | Derivada por AD contra a derivada analítica | igual até 1e-15 relativo em polinômios, exp, log, sin, cos, sqrt, pow e composições; erro de domínio dá `nonfinite` | ⏳ |
| E-V01..04 | Varredura: sin(x) em [0,10], polinômio com 5 raízes, raiz dupla, N pequeno demais | acha todas, ou avisa sobre as perdidas | ⏳ |
| E-P01..06 | Raízes de polinômio: Wilkinson grau 20, xⁿ−1, raízes múltiplas, coeficientes complexos, grau 1, coeficiente líder 0 | comparar com `numpy.roots`/`roots` (erro relativo dentro de κ_raiz·u) | ⏳ |
| E-M01..03 | Müller: x²+1 a partir de pontos reais e casos de E-N | chega a ±i | ⏳ |
| E-NM01..08 | Newton multivariado: círculo∩reta, Rosenbrock ∇f=0, circuito com diodo, Jacobiana singular, sem solução, busca linear necessária, n=10 Broyden-tridiagonal, chute ruim | comparar com `scipy.optimize.root`/`fsolve` | ⏳ |

### 4.4 Sistemas complexos

| ID | Cenário | Esperado | Situação |
|---|---|---|---|
| C-01 | 2×2 com solução conhecida (1+i, 2−i) | exato até 2u | ✅ |
| C-02 | Matriz real no caminho complexo | x igual ao do solver real até 10nκu e parte imaginária = 0 exato | ☐ |
| C-03 | Formulação real equivalente [[Re,−Im],[Im,Re]] | mesma solução que o caminho complexo | ☐ |
| C-04 | Expressões nas entradas (`exp(i*pi/3)`, `2i`, `1/(1+i)`) | avaliadas corretamente | ✅ |
| C-05 | Singular complexo | `singular` | ✅ |
| C-06 | Diagonal nula no Jacobi complexo | `zerodiag` | ✅ |
| C-07..09 | Após C3 (⏳): equilíbrio, `rcond` e refino nos complexos; Hilbert complexa i·H₈ | mesmos critérios da seção 3 | ⏳ |
| C-10 | Circuito RLC em regime senoidal (fasores) | igual à solução analítica | ☐ |

### 4.5 Leitura de entrada e parser

| ID | Cenário | Esperado | Situação |
|---|---|---|---|
| P-01 | `;` final aceito; `;;` recusado | `ok` / `input` com o número da linha | ✅ |
| P-02 | Linha com elementos de menos ou de mais | `dimension`: "Linha 2 tem 1 elemento; esperado 2" | ✅ |
| P-03 | Campo vazio ou inválido | `input` (linha r, coluna c, 'txt') | ✅ |
| P-04 | Vírgula decimal e hexadecimal na matriz real | recusados com mensagem | ✅ |
| P-05 | Notação científica `1e-3`, `1E+3`, `.5`, `5.`, `+3` | aceita (documentar os casos de borda) | ◐ |
| P-06 | Espaços, tabs e quebras de linha no meio da matriz | ignorados | ◐ |
| P-07 | Precedência: `2^3^2` = 512, `-2^2` = −4, `2*-3` | conforme a documentação | ◐ |
| P-08 | Funções fora do domínio real: sqrt(−1), log(0), log(−1) | `nonfinite` no real; complexo no caminho complexo | ✅ |
| P-09 | Tokens desconhecidos e parênteses desbalanceados | `input` com a posição | ✅ |
| P-10 | Entrada enorme (10⁶ caracteres) | `limit` ou tempo aceitável, sem travar | ☐ |
| P-11 | Frações e expressões na matriz real (⏳ U1): `1/3`, `sqrt(2)`, `pi/4`, `2^-3` | valor = avaliação em `%.17g` | ⏳ |
| P-12 | Texto com código Lua ou TeX: `os.exit()`, `\directlua{...}`, `]]` | rejeitado como `input`; nada é executado | ☐ |
| P-13 | Unicode: `−` (U+2212), `×`, espaço inseparável | recusa clara ou aceitação documentada | ☐ |

### 4.6 Integração TeX e encadeamento

| ID | Cenário | Esperado | Situação |
|---|---|---|---|
| T-01 | `\calcValue` dentro de `\fpeval` e de outro `\computeSystemNxN` | valor exato encadeado | ✅ |
| T-02 | `\calcValueRe/Im` de resultado complexo | partes corretas | ✅ |
| T-03 | Componente fora de 1..n e id inexistente | N/D no texto; usado como entrada dá `input` citando a origem | ✅ |
| T-04 | Republicar com menos componentes | `Sol<i>` antigos ficam indefinidos | ✅ |
| T-05 | Expansão completa: `\edef\x{\calcValue{s}{1}}` e `\expanded` | expande só para o número | ✅ |
| T-06 | `\calcValue` em `\num` do siunitx, em `tabular` e em `\pgfmathsetmacro` | funciona (precisão do pgfmath limitada, documentar) | ☐ |
| T-07 | Ids com `_`, `-`, `.`, dígitos, acento, espaço | aceitos ou recusados com mensagem; nenhum erro TeX | ◐ |
| T-08 | Argumentos com `%`, `#`, `&`, `~`, `\\`, `{}` desbalanceados | mensagem limpa, sem "Runaway argument" | ☐ |
| T-09 | `\calculateSetup` dentro de um grupo | vale só no grupo | ☐ |
| T-10 | Precedência das opções de pacote, do setup e do argumento opcional | argumento > setup > pacote | ◐ |
| T-11 | `strict=true` | erro de compilação no primeiro código ≠ ok | ◐ |
| T-12 | `warnings=false` | nenhum `Package Warning` no log | ☐ |
| T-13 | **babel francês**, que torna `;` e `:` ativos | matriz com `;` funciona (detokenize) | ☐ |
| T-14 | babel português e brazilian (`"` ativo) | funciona | ☐ |
| T-15 | hyperref, beamer com `[fragile]` e sem ele, `\include`, `\input` | funciona; no beamer, o mesmo id em overlays não duplica avisos | ☐ |
| T-16 | Duas compilações seguidas | PDF idêntico (sem estado no `.aux`, por enquanto) | ☐ |
| T-17 | `\IfCalculateConverged` | ramos corretos para ok, limit, diverged e singular | ◐ |
| T-18 | `\getMethodMetrics` | tabela compila para todos os métodos e códigos | ◐ |
| T-19 | `\setSolutionVector` e `\getSolutionMatrix/List` com `precision` e `zero-threshold` | formatação correta; -0 vira 0 | ✅ |
| T-20 | Pacote carregado com `pdflatex` | erro claro: "requer LuaLaTeX" | ☐ |
| T-21 | `.lua` ausentes no diretório | erro claro do `module_error` | ☐ |
| T-22 | Persistência no `.aux` (⏳ U5): citar antes de calcular | 1ª passada mostra "??" e a 2ª o valor; rerun pedido no log | ⏳ |
| T-23 | Definição única da matriz (⏳ U2) | a `bmatrix` exibida e a matriz resolvida vêm do mesmo texto | ⏳ |

### 4.7 Propriedades e testes metamórficos (N2, entradas aleatórias com semente)

Cada propriedade roda em pelo menos 500 casos com n ∈ {1..30}. Se uma falhar, o teste registra a semente e o caso mínimo.

| ID | Propriedade |
|---|---|
| M-01 | Escalar A e b por 2ᵏ (k ∈ −100..100) não muda x̂ **bit a bit**, porque o equilíbrio é feito em potências de 2 |
| M-02 | Permutar linhas de [A\|b] dá o mesmo x̂ dentro de 10nκu |
| M-03 | Permutar colunas de A permuta x̂ da mesma forma, dentro de 10nκu |
| M-04 | Escolher x e montar b = A·x em aritmética exata (entradas inteiras pequenas): o erro direto obedece à seção 3 |
| M-05 | Vários RHS dão o mesmo resultado que resolver cada coluna isolada (bit a bit) |
| M-06 | Gauss ≡ LU (bit a bit) |
| M-07 | Real pelo caminho complexo ≡ real pelo caminho real (dentro da tolerância) |
| M-08 | `tonumber(raw(x)) == x` para x aleatório, incluindo subnormais e ±max |
| M-09 | Iterativo convergente ⇒ resíduo publicado ≤ tol e igual ao recalculado com `residual_dense` |
| M-10 | Iterativo em densa ≡ esparsa (bit a bit) |
| M-11 | Raiz de Brent/bisseção: f muda de sinal em [x̂−δ, x̂+δ] com δ = tolerância final |
| M-12 | `for_display` nunca altera `\calcValue` |
| M-13 | Todo resultado tem `code` ∈ `C.CODES`, inclusive quando a entrada é texto aleatório (fuzzing do parser): nenhum "Erro interno" |

### 4.8 Regressão de bugs corrigidos

| ID | Bug | Teste |
|---|---|---|
| X-01 | Passagem de argumentos sem `luacode` (`\calcvt@lstr` no lugar de `\luastring`) | o pacote compila (test_commands) |
| X-02 | B1: códigos da bisseção e do Newton | ✅ test_expressions |
| X-03 | B2: enum de códigos e classificação de erros | ✅ test_bridge |
| X-04 | B3: runner que não falhava | `run_tests.sh` com um teste propositalmente quebrado dá status 1 |
| X-05 | B4: Gauss sem diagnóstico | ✅ test_direct_solvers |
| X-06 | B5: zero-threshold | ✅ test_bridge |
| X-07 | B6: `;` final e mensagens com posição | ✅ test_bridge |
| X-08 | Valor arredondado no armazenamento (protótipo guardava 0,1111) | ✅ test_chaining |

---

## 5. Matrizes e funções de referência

Todas têm propriedades conhecidas em forma fechada, o que dispensa confiar num software externo para a "verdade".

| Família | Propriedade útil |
|---|---|
| Hilbert Hₙ | inversa com entradas inteiras em fórmula fechada; κ cresce ~e^{3,5n} |
| Pascal Pₙ | SPD, det = 1, inversa inteira |
| Lehmer, minij | SPD, inversa tridiagonal conhecida |
| tridiag(−1,2,−1) | autovalores 2−2cos(kπ/(n+1)); ρ_J = cos(π/(n+1)); ω_opt fechado |
| Poisson 2D | ρ_J = cos(πh) |
| Wilkinson (crescimento) | fator 2ⁿ⁻¹ com pivotamento parcial |
| Kahan | mal condicionada, triangular, engana estimadores simples de posto |
| Vandermonde | κ exponencial; mínimos quadrados polinomiais |
| Frank, Moler | autovalores mal condicionados (Frank); SPD mal condicionada (Moler) |
| Polinômio de Wilkinson grau 20 | raízes 1..20 extremamente sensíveis aos coeficientes |
| Exemplos de Burden & Faires | I-04/I-05; exercícios de livro, bons para o TCC |

## 6. Banco de referência (`refbank/`) e geração da verdade

1. **Gerar** os casos (A, b, opções) com semente em JSON, com números em `%.17g` para que a leitura seja exata em qualquer ferramenta.
2. **Verdade exata.**
   - Entradas racionais: SymPy (`Matrix.LUsolve` em `Rational`) ou xint (`\xinteval`) para n pequeno.
   - Demais: **mpmath** com 50 dígitos (`mp.lu_solve`, `mp.cond`, `mp.svd`). Arredondar a verdade para double só na hora de comparar.
3. **Saída esperada** gravada em JSON: x, κ₁, κ∞, posto, det e classe.
4. `compare_ref.lua` roda o pacote em cada caso e calcula as métricas da seção 2. Gera `refbank/report.csv` e falha se algum critério da seção 3 for violado.
5. O banco é versionado. Mudar uma saída esperada exige justificativa no commit.

> Sem rede no ambiente local, a geração com Python/mpmath roda uma vez em outra máquina ou no CI, e os JSON resultantes são versionados. A comparação usa só `texlua`.

## 7. Comparação com outros softwares

### 7.1 Com o que comparar

| Software | Função equivalente | Comparar | Observação |
|---|---|---|---|
| **LAPACK `dgesvx`** (via SciPy `scipy.linalg.lapack.dgesvx` ou Octave `linsolve`) | Gauss/LU + equilíbrio + `rcond` + refino | x, `rcond`, passos de refino, erro retroativo, `ferr`/`berr` | É o análogo direto do núcleo. A diferença esperada é só de ordem de operações |
| **GNU Octave / MATLAB** | `A\b`, `lu`, `chol`, `qr`, `rank`, `rcond`, `condest`, `cond`, `det`, `inv`, `fzero`, `roots`, `fsolve` | x, avisos de singularidade, posto, det, raízes | O aviso "matrix singular to machine precision" deve coincidir com `singular`/`illcond` |
| **NumPy / SciPy** | `linalg.solve`, `lu_factor`, `cho_factor`, `lstsq`, `optimize.brentq`, `bisect`, `newton`, `root` | x, iterações e avaliações de f | `brentq` dá contagem de avaliações comparável |
| **mpmath / SymPy** | precisão arbitrária e racionais | **verdade** (seção 6) | Não é concorrente; é o gabarito |
| **Julia** `LinearAlgebra` e `BigFloat` | `\`, `lu`, `cond` | x e tempo | Referência de desempenho nativo |
| Implementação de referência **escrita à mão** (Python/Octave) de Jacobi, GS, SOR e SSOR | mesmo critério de parada e mesma ordem | iterações e x por iteração | Bibliotecas não trazem estacionários; o histórico deve bater iteração a iteração |
| **Pacotes LaTeX**: `xint`/`xintexpr`, `l3fp` (`\fpeval`), `pgfmath`, `lualinalg`, `luacas`, `pythontex`/`sagetex` | aritmética ou álgebra linear dentro do TeX | funcionalidade, precisão, tempo de compilação e fluxo de uso | Posiciona o pacote no TCC (trabalhos relacionados). O `pgfmath` tem precisão de ~5 algarismos e o `l3fp` 16 dígitos decimais |
| **WolframAlpha / calculadora HP-Casio** | resolução manual de um estudante | resultado e tempo de tarefa | Para o estudo de usabilidade (seção 10) |

### 7.2 O que **não** se espera

- **Igualdade bit a bit** com LAPACK, NumPy ou Octave: a ordem das operações difere, e o BLAS usa FMA e blocos. Use os critérios da seção 3 e a distância em ULPs só como informação.
- **Mesmo `rcond`**: só é comparável se for calculado sobre a mesma matriz (equilibrada ou não; ver C4). Mesmo assim, razões de até 2× são normais.
- **Mesmo número de iterações** em métodos de raiz de bibliotecas: critérios de parada diferentes. Normalize pela tolerância ou compare o erro final por avaliação de f.

### 7.3 Protocolo de comparação

1. Mesmo banco de casos (seção 6), mesma máquina, sem outra carga.
2. Para cada caso e ferramenta, registrar: x̂, código ou aviso, η, ω, erro direto, `rcond`, posto, iterações, avaliações de f e tempo.
3. Tabelas-resumo por família: mediana e pior caso de algarismos corretos por ferramenta, e porcentagem de casos em que o diagnóstico (ok, illcond, singular) coincide com o do Octave.
4. Gráfico de erro direto contra κ (log-log) com a reta κ·u: todos os pontos de todas as ferramentas devem ficar abaixo dela até um fator de 10n.
5. Divergência de diagnóstico, como o pacote dizer `ok` onde o Octave avisa, vira um caso a investigar, mesmo que o x esteja certo.

## 8. Desempenho (N5)

| Medida | Como | Critério |
|---|---|---|
| Tempo por chamada completa (`\computeSystemNxN`) | n ∈ {2,3,5,10,20,50,100,200}; n ≤ 20 com 2000 repetições, melhor de 3; demais, melhor de 5 | Tabela 4 do TCC como linha de base; regressão > 20 % falha o bench |
| Escala | ajuste log-log de t(n) | diretos com expoente entre 2,6 e 3,1 para n ≥ 50; Thomas entre 0,9 e 1,1; iterativo por iteração ≈ nnz |
| Custo dos diagnósticos | `refine=off` contra `auto`; `rcond` ligado e desligado | registrar (hoje: n=200, 0,187 → 0,202 → 0,226 s) |
| Reuso de fator | `prepare` + k resoluções contra k resoluções completas | ganho ≥ (k−1)·fatoração |
| Compilação | documento mínimo sem o pacote contra com 4 sistemas e com 50 sistemas n=10 | diferença dentro do ruído para 4; registrar para 50 |
| Memória | `getMethodMemory`, pico amostrado, n=200 densa e n=10⁵ esparsa | sem crescimento entre chamadas repetidas (vazamento) |
| Comparação externa | NumPy/Octave/Julia no mesmo n | **só ordem de grandeza**: Lua interpretado contra BLAS. O argumento do pacote é o fluxo, não a velocidade |

Regras: medir com `bench_*.lua` na mesma máquina; reportar CPU, sistema operacional, versão do LuaTeX e da distribuição; nunca afirmar ganho sem duas medições (antes e depois).

## 9. Compatibilidade (N6)

| Eixo | Valores |
|---|---|
| Distribuição | TeX Live 2023, 2024, 2025 e 2026; MiKTeX atual; Overleaf (registrar a versão do TeX Live) |
| Motor | LuaLaTeX (Lua 5.3); LuaJITLaTeX (verificar `math.atan2` e `math.atan` e inteiros); `lualatex-dev` |
| Sistema | Windows (CRLF: `.gitattributes`), Linux, macOS |
| Pacotes vizinhos | babel (francês, português, brazilian), polyglossia, hyperref, siunitx, pgfplots, beamer, amsmath, mathtools, unicode-math |
| Classes | article, report, beamer, abntex2, IEEEtran |

## 10. Usabilidade e validação didática (N7)

1. **Tarefas.** Cinco tarefas: resolver um 3×3, citar x₂ no texto, usar x₁ em outro cálculo, interpretar um `illcond` e comparar Jacobi com GS. Feitas por 5 a 10 estudantes de Cálculo Numérico.
2. **Medir.**
   - tempo por tarefa;
   - erros cometidos;
   - quantas mensagens de erro foram entendidas sem ajuda;
   - SUS (System Usability Scale);
   - comparação com o fluxo "calcular fora e copiar" (tempo e erros de transcrição).
3. **Mensagens.** Para cada `code`, a mensagem deve dizer **o que** aconteceu, **onde** (linha, coluna ou componente) e **o que fazer**. Fazer uma revisão por pares dessa lista.
4. **Exemplos do material didático.** Ao menos 10 exercícios de livro (Burden & Faires; Ruggiero & Lopes) reproduzidos, com a resposta do livro como gabarito.

## 11. Automação

- `run_tests.sh` passa a chamar também:
  - `texlua test_props.lua` (N2, com semente);
  - `texlua compare_ref.lua` (N4, sobre `refbank/*.json` versionado);
  - `test_tex_*.tex` (N3, um arquivo por cenário que precisa de preâmbulo próprio, como babel francês e beamer). Cada um grava `TEX-TESTS: N ok, M falhas` no log, como o `test_chaining`.
- Verificar o log de **todo** documento de teste: nenhum `Erro interno`, e nenhum `Package Warning` não esperado (lista de permitidos por arquivo).
- **CI (GitHub Actions)**:
  - matriz de TeX Live com as imagens `texlive/texlive:latest` e a do ano anterior;
  - job que executa `run_tests.sh`;
  - job semanal que regenera o `refbank` com Python/mpmath e abre um alerta se mudar;
  - cobertura com luacov publicada como artefato.
- **Bench de regressão** fora do CI padrão (é ruidoso): roda manualmente antes de cada versão, e o resultado vai para `docs/bench/<versão>.csv`.

## 12. Rastreabilidade (requisito → testes)

| Requisito | Testes |
|---|---|
| R1. Resolver sistemas reais pequenos e médios com precisão de máquina | D-01..D-25, M-01..M-06, comparação 7 |
| R2. Diagnosticar sistemas mal condicionados, singulares e instáveis | D-08..D-13, D-R01, D-R02, D-G01, D-P01, D-Q* |
| R3. Métodos iterativos didáticos e honestos sobre a convergência | I-*, I-G*, I-H* |
| R4. Raízes reais e complexas | E-* |
| R5. Usar soluções em cadeia e no texto sem perda | T-01..T-05, M-08, M-12, X-08 |
| R6. Erros do usuário com mensagens claras, nunca erro interno | P-*, T-07, T-08, M-13 |
| R7. Funcionar nos ambientes reais dos estudantes | T-13..T-15, T-20, T-21, seção 9 |
| R8. Custo de compilação aceitável | seção 8 |
| R9. Ser útil e compreensível para estudantes | seção 10 |

## 13. Critérios de saída de uma versão

1. `sh run_tests.sh` termina com `TODOS OS TESTES PASSARAM` e status 0 em pelo menos duas distribuições (seção 9).
2. Nenhum cenário ✅ regrediu, e todo item novo do plano tem os cenários ⏳ correspondentes como ✅.
3. Relatório do `refbank`: 100 % dos casos dentro dos critérios da seção 3 e diagnóstico concordante com o do Octave em ≥ 98 % (divergências explicadas).
4. Bench sem regressão > 20 % em relação à versão anterior.
5. Nenhum "Erro interno" no fuzzing (M-13) em 10⁴ entradas.
