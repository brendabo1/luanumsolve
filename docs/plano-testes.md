# Plano de testes do `luanumsolve`

Este é o plano **executável**: 37 cenários (CT-01 a CT-37) em 10 grupos, só sobre o que está implementado, cada um com descrição, procedimento e critério de aprovação objetivo. Os cenários de algoritmos futuros e de infraestrutura fora do escopo atual estão no [`backlog-testes.md`](backlog-testes.md). O resultado da última execução está em [`relatorio-testes.md`](relatorio-testes.md).

**Faixa de tamanho:** todos os cenários usam n ≤ 50. A matriz é escrita à mão no `.tex`, e sistemas maiores estão fora do uso previsto do pacote.

## Como executar

```bash
sh run_tests.sh
```

```bash
sh validation/run_all.sh
```

| Etapa | Ferramenta | Saída |
|---|---|---|
| Suíte do pacote (unidade, propriedades, integração TeX) | `run_tests.sh` | `TODOS OS TESTES PASSARAM`, status 0 |
| Banco de casos com gabarito exato | `validation/gen_cases.py` (só biblioteca padrão) | `validation/cases.json`, `cases.lua` |
| luanumsolve em todos os casos | `validation/run_luanumsolve.lua` (`texlua`) | `validation/results/luanumsolve.json` |
| Referência Octave | `validation/ref_octave.m` | `validation/results/octave.json` |
| Referência NumPy/SciPy/LAPACK | `validation/ref_python.py` (também roda no Colab) | `validation/results/python.json` |
| Relatório e tabelas do TCC | `validation/report.py` | `docs/relatorio-testes.md`, `docs/tcc/tabelas/*.tex` |

O `run_all.sh` encontra o `octave-cli` no PATH ou na instalação padrão do Windows (ou pela variável `OCTAVE`). Sem Octave ou sem NumPy, a etapa correspondente é pulada e o relatório marca a referência como ausente.

**Colab.** Envie `validation/ref_python.py` e `validation/cases.json`, rode `!python ref_python.py --cases cases.json --out python_colab.json` e copie o arquivo para `validation/results/`. O relatório registra as versões do Colab.

## Gabarito exato

Cada entrada do texto da matriz é convertida para o double que o solver lê e, a partir dele, para `fractions.Fraction`. A solução de referência é, portanto, a solução **exata do sistema armazenado**, calculada sem nenhum arredondamento. O mesmo vale para κ₁ e κ∞, obtidos da inversa exata. O erro de representação da entrada (por exemplo, `1e-15` não ser exato em binário) fica fora do erro do solver e aparece separadamente quando importa (CT-10).

## Métricas

u = 2⁻⁵³ ≈ 1,11·10⁻¹⁶; x̂ é a solução calculada e x a exata.

| Métrica | Definição | Uso |
|---|---|---|
| Erro retroativo η | ‖b−Ax̂‖∞ / (‖A‖∞‖x̂‖∞ + ‖b‖∞), calculado em racionais | estabilidade |
| Erro direto | ‖x̂−x‖∞ / ‖x‖∞ | exatidão |
| Algarismos corretos | −log₁₀(erro direto); 16 quando o erro é 0 | leitura no artigo |
| κ₁ exato | ‖A‖₁‖A⁻¹‖₁, com A⁻¹ racional | gabarito do `rcond` |
| Qualidade do `rcond` | rcond·κ₁ | boa se \|log₁₀(rcond·κ₁)\| ≤ 1 |
| Crescimento | max\|U\| / max\|A\| | alarme de instabilidade |
| Iterações e código | contagem, `C.CODES` | comportamento |
| Acréscimo na compilação | (mediana com o pacote − mediana sem) / mediana sem | impacto na escrita |

## Critérios gerais

| ID | Critério |
|---|---|
| C-EST | η ≤ 10·n·u |
| C-EXA | erro direto ≤ 10·n·κ∞·u (sem refino); ≤ 10u se κ∞·u < 0,1 e houve refino |
| C-DIAG | κ₁·u ≥ 0,1 ⇒ código `illcond` ou `singular`, ou `ok` com aviso de sensibilidade; nunca `ok` silencioso |
| C-COD | o código devolvido é exatamente o esperado |
| C-REF | erro direto do luanumsolve ≤ 10 × o do Octave/NumPy no mesmo caso, ou ≤ 10nu |

**Aprovação da suíte:** todos os cenários aprovados, exceto falhas conhecidas listadas, e concordância de diagnóstico com o Octave (ok × não ok) em ≥ 95 % dos casos de G1 a G3, com cada divergência explicada no relatório.

## Cenários

Coluna **Ref.**: **F** = gabarito exato (`fractions`), **O** = Octave, **P** = NumPy/SciPy/LAPACK, **A** = valor analítico.

### G1. Correção dos métodos diretos

| ID | Descrição | Como testar | Ref. | Aprovação |
|---|---|---|---|---|
| CT-01 | Sistemas pequenos com solução racional: sysAlfa, sysBeta, malhas (do TCC), n=1, identidade, triangular | Gauss pelo `luanumsolve_bridge` (texto → resultado), η e erro direto | F, O, P | `ok`; C-EST; erro ≤ 4u |
| CT-02 | 40 sistemas aleatórios com entradas inteiras em [−9,9], n = 5, 10, 20, 50, b = A·x com x inteiro | Idem, mais κ₁ exato | F, O, P | `ok`; C-EST; C-EXA; C-REF |
| CT-03 | Vários lados direitos; Gauss ≡ LU | 200 sistemas × 3 colunas de b, comparados com resoluções isoladas e com `lu_factor`/`lu_solve` (`test_properties.lua`) | — | igualdade bit a bit |
| CT-34 | Cholesky real: 6 matrizes BᵀB + nI (n = 5, 10, 20), Hilbert inteira n = 4..12, e três não SPD (indefinida, não simétrica, semidefinida) | `method=Cholesky` pela ponte; η, erro direto e código | F, O (`chol`), P (`cho_solve`) | SPD: `ok` (Hilbert 12: `illcond`), C-EST, C-EXA, C-REF; não SPD: `notspd` nas três ferramentas |

### G2. Robustez e pivotamento

| ID | Descrição | Como testar | Ref. | Aprovação |
|---|---|---|---|---|
| CT-04 | Pivô nulo `[[0,1],[1,0]]` e pivô `1e-20` | Solução, trocas de linha e, para contraste, eliminação ingênua sem pivô (em `ref_python.py`) | A, O | `ok`; erro ≤ u (solução corretamente arredondada); 1 troca |
| CT-05 | Singular exato `[[1,2],[2,4]]` e 4×4 de posto 2 | Código e mensagem | O, P | `singular` com a coluna na mensagem; Octave e SciPy também não dão `ok` |
| CT-06 | Escalas extremas: linhas × 10^{150}, 1, 10^{−150}; colunas × 1, 10⁻⁹, 10⁻¹⁸ | η e erro direto | F, O, P | `ok`; C-EST; erro ≤ 10⁻¹⁴ |
| CT-07 | Matriz de crescimento de Wilkinson, n = 10, 30, 50 | Fator de crescimento reportado | F, O | crescimento = 2ⁿ⁻¹, igual ao do Octave |

### G3. Condicionamento e refinamento

| ID | Descrição | Como testar | Ref. | Aprovação |
|---|---|---|---|---|
| CT-08 | Hilbert com entradas inteiras (× mmc), n = 2..13, x = (1..1), `refine=off` e `auto` | Erro direto, `rcond` contra κ₁ exato, passos de refino e código | F, O, P | C-EXA; C-DIAG; \|log₁₀(rcond·κ₁)\| ≤ 1; n=12 `illcond`, n=13 `singular` |
| CT-09 | Vandermonde com nós 1..n, n = 4..10 | Idem | F, O, P | C-EXA; C-DIAG |
| CT-10 | Quase singular `[[1,1],[1,1+1e-15]]` (κ₁ ≈ 3,6·10¹⁵) | Código | F, O, P | `illcond`/`singular`, ou `ok` com aviso (C-DIAG) |

### G4. Métodos iterativos

| ID | Descrição | Como testar | Ref. | Aprovação |
|---|---|---|---|---|
| CT-11 | Tridiagonal (−1, 4, −1), n = 20: Jacobi, GS, SOR, SSOR (ω ótimo pela fórmula com ρ_J exato) | Iterações até η ≤ 10⁻¹⁰; referências em Octave e Python com o **mesmo** critério (x0 = 0, η do iterado) | O, P | `ok`; referência ≤ iterações ≤ referência + 3 (janela de confirmação do GS/SOR/SSOR) |
| CT-12 | Burden & Faires: `[[1,2,−2],[1,1,1],[2,2,1]]` (Jacobi converge, GS diverge) e `[[2,−1,1],[2,2,2],[−1,−1,2]]` (o contrário) | Código; ρ da matriz de iteração por `eig` no Octave | O | `ok` se ρ < 1, `diverged` se ρ > 1 |
| CT-13 | Poisson 1D, n = 20 e 50: SOR com ω automático contra o ω ótimo 2/(1+sin(πh)) | ω e iterações | A, O, P | \|ω_auto − ω_opt\| ≤ 0,01; iterações ≤ 1,2 × as do ω ótimo |
| CT-14 | Códigos de parada: limite de iterações, tolerância 10⁻³⁰, diagonal nula permutável, coluna nula, ω = 2,5, x0 com tamanho errado | Um caso por código | — | C-COD |

### G5. Equações escalares

| ID | Descrição | Como testar | Ref. | Aprovação |
|---|---|---|---|---|
| CT-15 | Bisseção com tol 10⁻¹²: x²−2 em [1,2], cos x − x em [0,1], eˣ − 3x em [0,1] | Raiz contra o valor em 50 dígitos (Decimal no gerador, mpmath na referência); iterações | O (`fzero`), P (`bisect`, `brentq`) | \|x̂ − x*\| ≤ 2·tol·max(1,\|x*\|); iterações = ⌈log₂((b−a)/tol)⌉ ± 2 |
| CT-16 | Newton complexo: z²+1 a partir de 1+i; z³−1 a partir de 1,2, −1+i e −1−i | Raiz contra a exata e contra `roots` | A, O, P | `ok`; erro ≤ tol·(1+\|z*\|); distância a `roots()` ≤ 10⁻¹² |
| CT-17 | Falhas: sem troca de sinal, polo 1/(x−0,3), derivada nula, ciclo z³−2z+2 a partir de 0, `exp(z)` (sem raiz) | Código | — | C-COD; se `ok`, a raiz é verdadeira; `exp(z)` com limite alto (z ≈ −746, underflow) dá `diverged` |
| CT-36 | Newton com derivada automática: z²+1, z³−1, eᶻ+1, z·eᶻ−1, cos z − z, sin z − 2, cada um com a derivada automática e com a informada | Raiz, iterações e diferença entre as duas execuções | A, O e P (`roots`, nos polinômios) | `ok` nas duas; erro ≤ tol·(1+\|z*\|); \|Δiterações\| ≤ 1; diferença ≤ 10⁻¹⁴ |

A ordem de convergência empírica do Newton não é medida: o pacote não expõe o histórico de iterações (backlog I2).

### G6. Sistemas complexos

| ID | Descrição | Como testar | Ref. | Aprovação |
|---|---|---|---|---|
| CT-18 | 2×2 e 4×4 com solução gaussiana inteira (gabarito em racionais gaussianos); 2×2 com `exp(i*pi/3)`; mal condicionados: Hilbert complexa hermitiana n = 2..16 (LU e Cholesky), Vandermonde nós k+i n = 4..12, quase singular 2×2 | Erro relativo e diferença para Octave e NumPy; nos mal condicionados, κ₁ exato da matriz e da matriz equilibrada, `rcond` e código | F, O, P | `ok`; erro ≤ 100·n·u; diferença ≤ 10⁻¹³; mal condicionados: critérios do CT-08 com κ₁ da matriz equilibrada, mais C-REF |
| CT-19 | Matriz real pelo caminho complexo | Solução e partes imaginárias | F | igual à solução real; partes imaginárias nulas |
| CT-37 | Forma polar: 7 leituras (r∠θ, cis, exp(iθ)) em sistemas 1×1, circuito CA de 2 malhas em fasores e um 3×3 misto | Erro relativo contra o valor exato (60 algarismos, Decimal) | O, P (r·exp(iθ)) | leituras: erro ≤ 4u; sistemas: erro ≤ 10³·n·u ou ≤ 10 × Octave/NumPy |

### G7. Encadeamento e integração com o TeX

| ID | Descrição | Como testar | Aprovação |
|---|---|---|---|
| CT-20 | Ida e volta do valor cru `%.17g` | 10⁴ doubles aleatórios em 10^{−320}..10^{300}, mais subnormais e ±máx, relidos pelo mesmo leitor da matriz (`test_properties.lua`) | 100 % iguais |
| CT-21 | Cadeia sistema → `\calcSolutionValue` → outro sistema, `\fpeval`, macro do usuário | `test_chaining.tex` | `0 falhas` |
| CT-22 | Valor indisponível ou desatualizado | `test_chaining.tex` e `test_bridge.lua` | N/D no texto; `input` citando a origem quando usado como entrada |
| CT-23 | Entradas inválidas: `;;`, linha curta, campo `abc`, matriz não quadrada, `2,5` com vírgula decimal, hexadecimal, NaN, lado direito curto | Código e mensagem | `dimension` ou `input`; mensagem com linha, coluna ou contagem; nunca "Erro interno" |
| CT-24 | babel brazilian, hyperref e siunitx (`\num{\calcSolutionValue…}`) | `tests/tex/test_ambiente.tex` | compila; `TEX-TESTS: … 0 falhas` |
| CT-35 | Frações e expressões nas matrizes reais: 3 sistemas só com frações (n = 3, 5, 8) e 3 com frações, raízes, π, cos e exp (n = 3, 4, 6) | Erro contra a solução do sistema **pretendido** (60 algarismos, Decimal); Octave e NumPy avaliam as mesmas expressões | `ok`; erro ≤ 10·n·κ∞·u; C-REF |

### G8. Propriedades (semente fixa, `test_properties.lua`)

| ID | Descrição | Aprovação |
|---|---|---|
| CT-25 | Escalar A e b por 2ᵏ, k ∈ [−100, 100], 300 casos | x̂ igual bit a bit |
| CT-26 | Permutar as linhas de [A\|b], 300 casos | diferença ≤ 10·n·κ·u |
| CT-27 | Iterativo em CSR de matriz densa e de triplas esparsas, 50 casos (Jacobi, GS, SOR, SSOR) | código, iterações e x̂ iguais bit a bit |

### G9. Impacto na compilação

O pacote não compete em velocidade com Octave ou NumPy, e o tempo de uma resolução isolada não é métrica de avaliação. O que se mede é o que o usuário percebe: quanto o pacote acrescenta à compilação do documento.

| ID | Descrição | Como testar | Aprovação |
|---|---|---|---|
| CT-28 | Lista de exercícios: 20 sistemas de ordem 2 a 10 (Gauss, LU, Jacobi, Gauss-Seidel), todos exibidos (`validation/tex/lista.tex`) | `run_all.sh`: uma compilação de aquecimento e 15 rodadas intercaladas dos 4 documentos de `validation/tex`; mediana do tempo de parede contra a do documento mínimo sem o pacote (`minimo.tex`) | acréscimo ≤ 10 % |
| CT-29 | Documento típico: 4 sistemas pequenos, um encadeado (`com_pacote.tex`) | Idem | acréscimo ≤ 10 % |
| CT-30 | Maior sistema previsto: um sistema 50 × 50 (`grande.tex`) | Idem | acréscimo ≤ 10 % |

### G10. Classificação, determinante e inversa

| ID | Descrição | Como testar | Ref. | Aprovação |
|---|---|---|---|---|
| CT-31 | Classificação pelo posto: 18 sistemas singulares A = B·C com posto r conhecido (n = 3 a 20), um lado direito compatível e um incompatível para cada A; metade com inteiros, metade com os mesmos valores em decimais (÷10) | Classe, postos de A e [A\|b] e variáveis livres | F, O (`rank`), P (`matrix_rank`) | `singular`; classe, postos e variáveis livres iguais aos da construção |
| CT-32 | Determinante: 10 matrizes inteiras em [−9, 9] (n = 3 a 12) e 6 com decimais de 2 casas (n = 5 a 20) | Erro relativo contra o determinante exato da matriz armazenada | F, O, P (`det`) | `ok`; zero quando o pacote declara o valor exato (Bareiss); senão ≤ 10·n·κ∞·u ou ≤ 10 × Octave/NumPy |
| CT-33 | Inversa: 6 aleatórias inteiras (n = 5, 10, 20), Hilbert inteira n = 4..10 e uma singular | Erro relativo (norma do máximo) contra a inversa exata | F, O, P (`inv`) | `ok`; erro ≤ 10·n·κ∞·u; C-REF; singular: `singular` nas três |

## Rastreabilidade

| Requisito | Cenários |
|---|---|
| Resolver sistemas reais pequenos e médios com precisão de máquina | CT-01, CT-02, CT-03, CT-25, CT-26 |
| Diagnosticar sistemas singulares, mal condicionados ou instáveis | CT-04 a CT-10 |
| Métodos iterativos corretos e honestos sobre a convergência | CT-11 a CT-14, CT-27 |
| Raízes reais e complexas | CT-15 a CT-17 |
| Sistemas complexos | CT-18, CT-19 |
| Usar soluções em cadeia e no texto sem perda | CT-20 a CT-22 |
| Erros do usuário com mensagem clara, nunca erro interno | CT-23 |
| Funcionar no ambiente típico do estudante | CT-24 |
| Não atrasar a escrita (compilação) | CT-28 a CT-30 |
| Classificar sistemas sem solução única, determinante e inversa | CT-05, CT-31 a CT-33 |
| Cholesky (real e complexo) | CT-18, CT-34 |
| Frações, expressões e forma polar na entrada | CT-35, CT-37 |
| Derivada automática no Newton | CT-36 |
