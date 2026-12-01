# Relatório de testes do `luanumsolve`

Gerado por `validation/report.py` a partir de `validation/results/`. Plano e critérios: [`plano-testes.md`](plano-testes.md). **Não edite à mão**: rode `sh validation/run_all.sh`.

## Ambiente

- luanumsolve 1.0 (LuaTeX 1.25.7, Lua 5.3)
- GNU Octave 9.4.0 (OpenBLAS)
- Python 3.11.5, NumPy 2.4.6, SciPy 1.17.1, mpmath 1.4.1 (Windows-10-10.0.26300-SP0)
- Banco de casos: 256 casos (semente fixa), gabarito em aritmética racional exata.

## Resumo

**37 de 37 cenários aprovados**. Concordância de diagnóstico com o Octave (ok × não ok) em G1–G3: **74/76** (97 %).

| Grupo | Cenário | Descrição | Casos | Veredito |
|---|---|---|---|---|
| G1 | CT-01 | Sistemas pequenos com solução racional | 6/6 casos | aprovado |
| G1 | CT-02 | Aleatórios inteiros n = 5 a 50 | 40/40 casos | aprovado |
| G1 | CT-03 | Vários lados direitos; Gauss ≡ LU | 1/1 casos | aprovado |
| G1 | CT-34 | Cholesky real | 14/14 casos | aprovado |
| G2 | CT-04 | Pivô nulo e pivô 1e-20 | 2/2 casos | aprovado |
| G2 | CT-05 | Singular exato e posto deficiente | 2/2 casos | aprovado |
| G2 | CT-06 | Escalas extremas de linhas e colunas | 3/3 casos | aprovado |
| G2 | CT-07 | Crescimento de Wilkinson | 3/3 casos | aprovado |
| G3 | CT-08 | Hilbert n = 2 a 13, com e sem refino | 24/24 casos | aprovado |
| G3 | CT-09 | Vandermonde n = 4 a 10 | 7/7 casos | aprovado |
| G3 | CT-10 | Quase singular (κ ≈ 4e15) | 1/1 casos | aprovado |
| G4 | CT-11 | Tridiagonal n = 20: Jacobi, GS, SOR, SSOR | 4/4 casos | aprovado |
| G4 | CT-12 | Burden & Faires: convergência oposta | 4/4 casos | aprovado |
| G4 | CT-13 | Poisson 1D: ω automático × ótimo | 2/2 casos | aprovado |
| G4 | CT-14 | Códigos de parada | 6/6 casos | aprovado |
| G5 | CT-15 | Bisseção | 3/3 casos | aprovado |
| G5 | CT-16 | Newton complexo | 4/4 casos | aprovado |
| G5 | CT-17 | Falhas das equações | 5/5 casos | aprovado |
| G5 | CT-36 | Newton com derivada automática | 6/6 casos | aprovado |
| G6 | CT-18 | Sistemas complexos | 43/43 casos | aprovado |
| G6 | CT-19 | Real pelo caminho complexo | 2/2 casos | aprovado |
| G6 | CT-37 | Forma polar | 9/9 casos | aprovado |
| G7 | CT-20 | Ida e volta do valor cru | 1/1 casos | aprovado |
| G7 | CT-21 | Encadeamento no documento | 1/1 casos | aprovado |
| G7 | CT-22 | Valor indisponível ou desatualizado | 2/2 casos | aprovado |
| G7 | CT-23 | Entradas inválidas | 8/8 casos | aprovado |
| G7 | CT-24 | babel brazilian + hyperref + siunitx | 1/1 casos | aprovado |
| G7 | CT-35 | Frações e expressões nas matrizes | 6/6 casos | aprovado |
| G8 | CT-25 | Escala por 2^k (bit a bit) | 1/1 casos | aprovado |
| G8 | CT-26 | Permutação de linhas | 1/1 casos | aprovado |
| G8 | CT-27 | Iterativo denso ≡ esparso | 2/2 casos | aprovado |
| G9 | CT-28 | Lista de exercícios (20 sistemas) | 1/1 casos | aprovado |
| G9 | CT-29 | Documento típico (4 sistemas) | 1/1 casos | aprovado |
| G9 | CT-30 | Maior sistema previsto (n = 50) | 1/1 casos | aprovado |
| G10 | CT-31 | Classificação pelo posto | 18/18 casos | aprovado |
| G10 | CT-32 | Determinante | 16/16 casos | aprovado |
| G10 | CT-33 | Matriz inversa | 11/11 casos | aprovado |

## Achados

- **Aviso de sensibilidade (CT-08, CT-10).** Entre `ok` e `illcond` há uma faixa em que a resposta é a solução exata do sistema armazenado, mas pequenos arredondamentos nos dados mudam muito o resultado. Octave, SciPy e LAPACK não dizem nada nessa faixa (só avisam quando rcond < eps). O luanumsolve mantém o código `ok`, para não quebrar cálculos encadeados, e emite um aviso no log quando o κ estimado passa de 0,01/u (o estimador pode subestimar κ em até 10 vezes, então isso cobre κ·u ≥ 0,1). No CT-10, x = (1,2; 0,8) e o aviso diz: "sistema sensível (número de condição estimado 3.6e+15): erros de arredondamento nos dados podem alterar a solução em 40% ou mais". Hilbert 11 recebe o mesmo aviso; Hilbert 10 não.
- **Equilíbrio (CT-06).** Com linhas escaladas por 10^±150 ou colunas até 10^-18, Octave e SciPy avisam "matriz singular" (rcond da matriz original ~10^-300) e o luanumsolve, que equilibra por potências de 2, resolve com ~16 algarismos corretos e código `ok`. São as únicas divergências de diagnóstico além de Hilbert 13 (`singular` × `illcond`).
- **Refino com resíduo compensado (CT-08, CT-09).** Em Vandermonde e Hilbert o refino automático com resíduo Dot2 recupera a solução até o arredondamento, enquanto `A\b` do Octave, `numpy.linalg.solve` e até o `dgesvx` do LAPACK (cujo refino usa resíduo na precisão de trabalho) ficam limitados por κ·u.
- **CT-14, opção `warnings=false`.** O aviso "tolerancia abaixo de 4*eps foi ajustada" (`luanumsolve_bridge.lua`, `solve_real`) é emitido mesmo com `warnings=false`; os demais avisos respeitam a opção.
- **Referências iterativas.** O critério puro de erro retroativo (η ≤ tol) declara convergência numa iteração divergente quando ‖x‖ explode (η → ‖Ax‖/(‖A‖‖x‖)). O pacote evita isso vigiando o crescimento do resíduo; as referências em Octave/Python usam a mesma salvaguarda.

## Como ler este relatório

### O que se compara

Cada caso é resolvido pelo luanumsolve **pela mesma porta que o documento usa**: o texto da matriz entra
no `luanumsolve_bridge`, que lê, valida, resolve, diagnostica e devolve um resultado com `code`. Não se
chama o solver por dentro, então a leitura do texto, o equilíbrio e o diagnóstico também são testados.

O resultado é comparado com até quatro referências:

| Sigla | Referência | Para que serve |
|---|---|---|
| F | Gabarito exato em frações (`fractions` do Python), calculado por `gen_cases.py` | Diz se o resultado está **certo**. Cada número do texto é convertido no mesmo double que o pacote lê e depois em fração; a eliminação é feita sem nenhum arredondamento. O gabarito é, portanto, a solução exata do sistema que o pacote de fato recebeu. |
| O | GNU Octave 9.4 (`A\b`, `rcond`, `cond`, `lu`, `fzero`, `roots`, `eig`) | Diz se o pacote está **tão certo quanto** a ferramenta que um estudante usaria para conferir. |
| P | NumPy/SciPy, incluindo as rotinas do LAPACK `dgesv`, `dgecon` e `dgesvx` | O LAPACK é a biblioteca padrão de álgebra linear (Octave, NumPy, MATLAB e R a usam). `dgecon` é o mesmo estimador de condicionamento implementado no pacote; `dgesvx` faz equilíbrio e refinamento, como o pacote. Concordar com elas mostra que os algoritmos foram implementados corretamente. |
| A | Valor analítico (fórmula fechada) | Usado quando a teoria dá a resposta: raio espectral, ω ótimo, número de iterações da bisseção. |

O tempo de execução **não** é comparado: o pacote não pretende ser mais rápido que essas ferramentas, e sim
resolver o sistema dentro do documento. O G9 mede apenas o efeito na compilação.

### Grandezas que aparecem nas linhas

- **u = 2⁻⁵³ ≈ 1,1·10⁻¹⁶**: a unidade de arredondamento do double. É o menor erro relativo que se pode
  esperar ao guardar um número; quase todos os limites são múltiplos dela.
- **eta (η), erro retroativo**: ‖b − A·x̂‖ / (‖A‖·‖x̂‖ + ‖b‖), calculado em frações. Responde: "x̂ é a solução
  exata de um sistema muito próximo do pedido?". Se η ≈ u, o método foi **estável** e fez o melhor possível
  com os dados. É a métrica que separa erro do algoritmo de dificuldade do problema.
- **erro (erro direto)**: ‖x̂ − x‖ / ‖x‖ contra o gabarito exato. É o que o usuário quer saber: quantos
  algarismos do resultado estão certos (algarismos corretos ≈ −log₁₀(erro); 16 = exato em double).
- **kappa1 (κ₁), número de condição exato**: ‖A‖₁·‖A⁻¹‖₁ com a inversa em frações. Mede a sensibilidade do
  problema: o erro direto pode chegar a cerca de κ·η. Com κ ≈ 10¹² perdem-se uns 12 dos 16 algarismos, por
  melhor que seja o método.
- **rcond**: a estimativa de 1/κ₁ que o pacote calcula (algoritmo de Hager/Higham, o mesmo do LAPACK). O
  produto **rcond·kappa1** mostra a qualidade da estimativa: 1 seria perfeito; entre 0,1 e 10 é considerado
  bom, porque a estimativa só precisa acertar a ordem de grandeza para decidir se avisa o usuário.
- **crescimento**: maior elemento que aparece durante a eliminação dividido pelo maior elemento de A. Se
  cresce muito, os arredondamentos crescem junto; é o alarme clássico de instabilidade do Gauss.
- **trocas**: quantas trocas de linha o pivotamento fez.
- **code**: o código de situação devolvido ao documento (`ok`, `singular`, `illcond`, `diverged`, `input`,
  `dimension`…). Faz parte do teste: um resultado numericamente bom com o código errado também reprova.
- ✅ caso aprovado, ❌ reprovado, — informativo (registrado, mas não julgado).

### Critérios gerais (citados como C-…)

| ID | Critério | Por que esse limite |
|---|---|---|
| C-EST | η ≤ 10·n·u | A teoria da eliminação com pivotamento garante η da ordem de n·u quando o crescimento é pequeno; o fator 10 dá folga para constantes. |
| C-EXA | erro ≤ 10·n·κ∞·u sem refino; ≤ 10·u com refino se κ∞·u < 0,1 | Sem refino, o erro esperado é κ vezes o erro retroativo. Com o refino (resíduo em precisão estendida), o pacote promete o resultado quase exato enquanto o problema não for numericamente singular. |
| C-DIAG | κ₁·u ≥ 0,1 ⇒ código `illcond` ou `singular`, ou `ok` com aviso de sensibilidade; nunca `ok` silencioso | Com κ·u ≥ 0,1, o erro pode chegar a 10 % ou mais: o usuário precisa ser avisado. O código pode continuar `ok` (a resposta é a solução exata do sistema armazenado), desde que o aviso diga quanto ela pode variar. |
| C-COD | código exatamente o esperado | O documento decide o que exibir pelo código. |
| C-REF | erro do pacote ≤ 10 × o do Octave/NumPy, ou ≤ 10·n·u | O pacote não pode ser notavelmente pior que as ferramentas de referência. |

## Detalhe por cenário

Cada cenário traz por que existe, como foi feito, o critério de aprovação, os resultados caso a caso e como lê-los.

### G1. Correção dos métodos diretos

Verifica o caso básico: sistemas bem comportados devem sair com precisão de máquina e código `ok`, em pé de igualdade com Octave e NumPy.

#### CT-01. Sistemas pequenos com solução racional: aprovado (6/6 casos)

**Por que.** São os sistemas que aparecem no próprio artigo e os casos-limite mais simples (n = 1, identidade, triangular). Se algo der errado aqui, nada mais importa.

**Como foi feito.** Seis sistemas com solução inteira ou racional conhecida: sysAlfa (2×2), sysBeta (3×3), o circuito de malhas do TCC, um 1×1, a identidade 4×4 e uma triangular superior 4×4. Cada um é resolvido por Gauss a partir do texto, e η e o erro direto são calculados contra o gabarito exato.

**Critério.** Código `ok`, C-EST e erro direto ≤ 4u (o resultado tem de ser o double mais próximo da solução, ou quase).

**Resultados.**

- ✅ `CT01-alfa`: code=ok, eta=0, erro=0
- ✅ `CT01-beta`: code=ok, eta=1.9e-17, erro=8.1e-17
- ✅ `CT01-malhas`: code=ok, eta=2.9e-17, erro=1.1e-16
- ✅ `CT01-n1`: code=ok, eta=0, erro=0
- ✅ `CT01-ident`: code=ok, eta=0, erro=0
- ✅ `CT01-triang`: code=ok, eta=1.0e-17, erro=8.1e-17

**Como ler.** `eta` e `erro` iguais a 0 significam resultado exato em double. Valores perto de 10⁻¹⁶ são o último algarismo arredondado.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-02. Aleatórios inteiros n = 5 a 50: aprovado (40/40 casos)

**Por que.** Seis exemplos não provam nada sobre o caso geral. Sistemas aleatórios de vários tamanhos mostram que a precisão se mantém até o maior tamanho previsto (n = 50).

**Como foi feito.** 40 sistemas: 10 para cada n = 5, 10, 20 e 50, com entradas inteiras sorteadas em [−9, 9] (semente fixa), descartando os singulares. A solução x é inteira e b = A·x, então o gabarito é conhecido. Para cada caso calculam-se η, erro direto, κ₁ exato e o erro do Octave e do NumPy no mesmo sistema.

**Critério.** Código `ok`, C-EST, C-EXA e C-REF em todos os 40 casos.

**Resultados.**

- ✅ `CT02-n5-01`: eta=1.8e-17, erro=9.9e-17, Octave=3.0e-16, NumPy=3.9e-16, kappa1=17.9
- ✅ `CT02-n5-02`: eta=2.9e-17, erro=3.0e-16, Octave=3.9e-16, NumPy=2.0e-16, kappa1=33.1
- ✅ `CT02-n5-03`: eta=5.3e-17, erro=3.9e-16, Octave=0, NumPy=2.0e-16, kappa1=22.8
- ✅ `CT02-n5-04`: eta=3.6e-17, erro=4.9e-16, Octave=2.0e-16, NumPy=7.9e-16, kappa1=26.5
- ✅ `CT02-n5-05`: eta=4.8e-17, erro=2.2e-16, Octave=3.2e-16, NumPy=3.0e-16, kappa1=51.4
- ✅ `CT02-n5-06`: eta=1.0e-16, erro=5.0e-15, Octave=2.4e-15, NumPy=5.6e-16, kappa1=124
- ✅ `CT02-n5-07`: eta=0, erro=0, Octave=3.8e-14, NumPy=2.3e-13, kappa1=4.25e+04
- ✅ `CT02-n5-08`: eta=4.2e-17, erro=4.1e-15, Octave=6.9e-16, NumPy=3.3e-15, kappa1=186
- ✅ `CT02-n5-09`: eta=6.9e-17, erro=2.7e-16, Octave=1.8e-16, NumPy=3.6e-16, kappa1=12.1
- ✅ `CT02-n5-10`: eta=8.7e-17, erro=1.8e-15, Octave=2.0e-16, NumPy=1.4e-15, kappa1=39.2
- ✅ `CT02-n10-01`: eta=0, erro=0, Octave=2.1e-15, NumPy=2.2e-14, kappa1=1.3e+03
- ✅ `CT02-n10-02`: eta=6.4e-17, erro=6.9e-16, Octave=3.9e-16, NumPy=5.9e-16, kappa1=135
- ✅ `CT02-n10-03`: eta=1.2e-16, erro=1.1e-15, Octave=7.4e-16, NumPy=5.9e-16, kappa1=77.1
- ✅ `CT02-n10-04`: eta=9.1e-17, erro=7.9e-16, Octave=7.9e-16, NumPy=5.4e-16, kappa1=137
- ✅ `CT02-n10-05`: eta=7.6e-17, erro=6.3e-16, Octave=5.1e-16, NumPy=2.5e-16, kappa1=31
- ✅ `CT02-n10-06`: eta=4.1e-17, erro=3.3e-16, Octave=2.2e-16, NumPy=4.4e-16, kappa1=71.8
- ✅ `CT02-n10-07`: eta=5.9e-17, erro=1.0e-15, Octave=1.6e-15, NumPy=8.9e-16, kappa1=379
- ✅ `CT02-n10-08`: eta=4.9e-17, erro=8.9e-16, Octave=1.1e-15, NumPy=6.4e-16, kappa1=114
- ✅ `CT02-n10-09`: eta=1.6e-16, erro=2.6e-15, Octave=4.1e-15, NumPy=1.9e-15, kappa1=377
- ✅ `CT02-n10-10`: eta=5.9e-17, erro=6.9e-16, Octave=3.9e-16, NumPy=4.9e-16, kappa1=29.2
- ✅ `CT02-n20-01`: eta=1.3e-16, erro=1.1e-14, Octave=1.1e-15, NumPy=2.7e-15, kappa1=778
- ✅ `CT02-n20-02`: eta=0, erro=0, Octave=3.8e-15, NumPy=1.2e-15, kappa1=1.07e+03
- ✅ `CT02-n20-03`: eta=8.9e-17, erro=5.5e-15, Octave=2.0e-15, NumPy=5.3e-15, kappa1=308
- ✅ `CT02-n20-04`: eta=0, erro=0, Octave=2.5e-14, NumPy=1.5e-14, kappa1=3.06e+03
- ✅ `CT02-n20-05`: eta=1.2e-16, erro=2.2e-15, Octave=8.2e-15, NumPy=1.7e-15, kappa1=644
- ✅ `CT02-n20-06`: eta=1.4e-16, erro=4.9e-15, Octave=6.3e-15, NumPy=2.3e-15, kappa1=658
- ✅ `CT02-n20-07`: eta=1.4e-16, erro=3.3e-15, Octave=1.4e-15, NumPy=5.9e-16, kappa1=234
- ✅ `CT02-n20-08`: eta=7.0e-17, erro=1.3e-15, Octave=3.0e-15, NumPy=1.8e-15, kappa1=538
- ✅ `CT02-n20-09`: eta=9.4e-17, erro=1.1e-15, Octave=4.9e-16, NumPy=1.7e-15, kappa1=180
- ✅ `CT02-n20-10`: eta=7.6e-17, erro=1.3e-15, Octave=2.6e-15, NumPy=3.5e-15, kappa1=194
- ✅ `CT02-n50-01`: eta=3.0e-43, erro=7.8e-42, Octave=7.5e-14, NumPy=1.2e-13, kappa1=1.05e+04
- ✅ `CT02-n50-02`: eta=2.3e-16, erro=6.6e-15, Octave=8.5e-15, NumPy=1.2e-14, kappa1=829
- ✅ `CT02-n50-03`: eta=2.3e-16, erro=8.1e-15, Octave=3.7e-15, NumPy=1.1e-14, kappa1=619
- ✅ `CT02-n50-04`: eta=2.1e-16, erro=4.9e-15, Octave=4.3e-15, NumPy=7.1e-15, kappa1=535
- ✅ `CT02-n50-05`: eta=2.1e-16, erro=3.8e-15, Octave=3.0e-15, NumPy=6.6e-15, kappa1=769
- ✅ `CT02-n50-06`: eta=1.5e-16, erro=7.4e-15, Octave=6.6e-15, NumPy=7.7e-15, kappa1=807
- ✅ `CT02-n50-07`: eta=3.7e-16, erro=5.9e-15, Octave=5.3e-15, NumPy=1.1e-14, kappa1=540
- ✅ `CT02-n50-08`: eta=3.6e-16, erro=7.5e-15, Octave=3.6e-15, NumPy=6.9e-15, kappa1=595
- ✅ `CT02-n50-09`: eta=1.9e-16, erro=3.8e-15, Octave=2.3e-15, NumPy=3.0e-15, kappa1=405
- ✅ `CT02-n50-10`: eta=4.4e-45, erro=6.7e-44, Octave=3.7e-15, NumPy=7.3e-15, kappa1=1.62e+03

**Como ler.** Compare a coluna `erro` com `Octave` e `NumPy`: devem ser da mesma ordem. Valores como 10⁻⁴² aparecem quando a solução tem um componente nulo e o refinamento devolve algo como 10⁻⁴¹ em vez de 0 exato; o erro relativo é desprezível. `kappa1` alto (10⁴) explica erros um pouco maiores no Octave e no NumPy nesses casos.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-03. Vários lados direitos; Gauss ≡ LU: aprovado (1/1 casos)

**Por que.** O Gauss do pacote aceita vários lados direitos de uma vez e é implementado como fatoração LU mais substituições. É preciso garantir que resolver três colunas juntas dá exatamente o mesmo que resolvê-las uma a uma, e que Gauss e LU não divergem.

**Como foi feito.** Em `test_properties.lua`: 200 sistemas aleatórios com 3 lados direitos cada, comparados com três resoluções isoladas e com `lu_factor`/`lu_solve`.

**Critério.** Igualdade bit a bit (diferença zero, não apenas pequena).

**Resultados.**

- ✅ `test_properties.lua`: 200 sistemas x 3 lados direitos, 0 diferencas

**Como ler.** `0 diferencas` é o resultado esperado.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-34. Cholesky real: aprovado (14/14 casos)

**Por que.** A fatoração de Cholesky substitui a LU em matrizes simétricas definidas positivas e serve de teste para essa propriedade. Os complexos já eram validados no CT-18; aqui entra o caminho real.

**Como foi feito.** 6 matrizes BᵀB + nI (n = 5, 10, 20), as de Hilbert inteiras com n = 4 a 12 e três que não são SPD (indefinida, não simétrica e semidefinida). Referências: `chol` do Octave e `cho_solve` do SciPy.

**Critério.** Nas SPD: código `ok` (ou `illcond` na Hilbert 12), C-EST, C-EXA e C-REF. Nas demais: `notspd` nas três ferramentas.

**Resultados.**

- ✅ `CT34-spd-n05-1`: code=ok, eta=6.6e-17, erro=3.9e-16 (Octave chol 3.9e-16, SciPy cho_solve 3.9e-16), kappa1=12.9
- ✅ `CT34-spd-n05-2`: code=ok, eta=1.1e-16, erro=3.9e-16 (Octave chol 4.9e-16, SciPy cho_solve 4.9e-16), kappa1=11
- ✅ `CT34-spd-n10-1`: code=ok, eta=4.2e-17, erro=3.3e-16 (Octave chol 4.4e-16, SciPy cho_solve 4.4e-16), kappa1=27.7
- ✅ `CT34-spd-n10-2`: code=ok, eta=2.6e-17, erro=3.9e-16 (Octave chol 3.0e-16, SciPy cho_solve 3.0e-16), kappa1=30
- ✅ `CT34-spd-n20-1`: code=ok, eta=7.9e-17, erro=5.9e-16 (Octave chol 4.4e-16, SciPy cho_solve 3.9e-16), kappa1=39
- ✅ `CT34-spd-n20-2`: code=ok, eta=5.8e-17, erro=5.9e-16 (Octave chol 6.9e-16, SciPy cho_solve 7.9e-16), kappa1=42.3
- ✅ `CT34-hilbert-04`: code=ok, eta=0, erro=0 (Octave chol 7.9e-13, SciPy cho_solve 7.2e-13), kappa1=2.84e+04
- ✅ `CT34-hilbert-06`: code=ok, eta=0, erro=0 (Octave chol 1.8e-10, SciPy cho_solve 2.8e-10), kappa1=2.9e7
- ✅ `CT34-hilbert-08`: code=ok, eta=0, erro=0 (Octave chol 3.5e-7, SciPy cho_solve 9.9e-8), kappa1=3.4e+10
- ✅ `CT34-hilbert-10`: code=ok, eta=0, erro=0 (Octave chol 2.2e-4, SciPy cho_solve 8.1e-4), kappa1=3.5e+13
- ✅ `CT34-hilbert-12`: code=illcond, eta=1.1e-17, erro=2.0e-8 (Octave chol 0.533, SciPy cho_solve 0.124), kappa1=4.1e+16
- ✅ `CT34-indefinida`: code=notspd (pivô não positivo na coluna 2: a matriz não é definida positiva (pode ser indefinida ou singular); use LU); Octave=notspd, NumPy=notspd
- ✅ `CT34-nao-simetrica`: code=notspd (a matriz não é simétrica (hermitiana): Cholesky exige A = A^H; use LU); Octave=notspd, NumPy=notspd
- ✅ `CT34-semidefinida`: code=notspd (pivô não positivo na coluna 2: a matriz não é definida positiva (pode ser indefinida ou singular); use LU); Octave=notspd, NumPy=notspd

**Como ler.** A Hilbert 12 recebe `illcond`, mas com o refinamento o erro fica em 10⁻⁸, enquanto o Octave e o SciPy erram já no primeiro algarismo.

**Conclusão.** Todos os casos julgados atendem ao critério.

### G2. Robustez e pivotamento

Verifica as situações em que a eliminação ingênua falha: pivô nulo ou minúsculo, matriz singular, linhas e colunas em escalas muito diferentes e o pior caso teórico do pivotamento parcial.

#### CT-04. Pivô nulo e pivô 1e-20: aprovado (2/2 casos)

**Por que.** É o exemplo clássico de por que o pivotamento existe. Com pivô 0 a eliminação ingênua divide por zero; com pivô 10⁻²⁰ ela não falha, mas devolve uma resposta completamente errada.

**Como foi feito.** Dois sistemas 2×2: `[[0,1],[1,0]]` e `[[1e-20,1],[1,1]]`. Registra-se a solução, o número de trocas de linha e, para contraste, o resultado de uma eliminação **sem** pivotamento escrita na referência em Python.

**Critério.** Código `ok`, erro ≤ u (solução corretamente arredondada) e exatamente 1 troca de linha.

**Resultados.**

- ✅ `CT04-pivo-nulo`: x=['3', '2'], erro=0, trocas=1, sem pivotamento=None
- ✅ `CT04-pivo-1e-20`: x=['1', '1'], erro=1.0e-20, trocas=1, sem pivotamento=['0.0', '1.0']

**Como ler.** Em `CT04-pivo-1e-20`, `sem pivotamento=['0.0', '1.0']` é a resposta errada da eliminação ingênua; o pacote devolve (1, 1). O erro 10⁻²⁰ não é erro do pacote: a solução exata do sistema armazenado é 1 ± 10⁻²⁰, e o double mais próximo é 1.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-05. Singular exato e posto deficiente: aprovado (2/2 casos)

**Por que.** Um sistema sem solução única não pode devolver números. O pacote precisa dizer que é singular e onde a eliminação parou, para o usuário achar o erro de digitação.

**Como foi feito.** Uma matriz 2×2 com uma linha múltipla da outra e uma 4×4 de posto 2. Registra-se o código, a mensagem e o que Octave e SciPy dizem.

**Critério.** Código `singular`, mensagem indicando a coluna, e nenhuma das referências devolvendo `ok`.

**Resultados.**

- ✅ `CT05-singular-2x2`: code=singular (pivô numericamente nulo na coluna 2; sistema indeterminado (posto de A = posto de [A|b] = 1 < 2: 1 variável livre)); Octave=singular, SciPy=singular
- ✅ `CT05-posto2-4x4`: code=singular (pivô numericamente nulo na coluna 3; sistema indeterminado (posto de A = posto de [A|b] = 2 < 4: 2 variáveis livres)); Octave=singular, SciPy=singular

**Como ler.** A mensagem entre parênteses é a que o usuário vê no documento.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-06. Escalas extremas de linhas e colunas: aprovado (3/3 casos)

**Por que.** Equações escritas em unidades diferentes (por exemplo, uma em metros e outra em nanômetros) geram linhas e colunas de escalas muito distintas. Isso engana a escolha do pivô e o diagnóstico. O pacote equilibra a matriz por potências de 2 para evitar o problema.

**Como foi feito.** Um sistema 3×3 bem comportado (caso base) e duas versões dele: linhas multiplicadas por 10¹⁵⁰, 1 e 10⁻¹⁵⁰; e colunas multiplicadas por 1, 10⁻⁹ e 10⁻¹⁸. A solução das versões escaladas é conhecida a partir da base.

**Critério.** Código `ok`, C-EST e erro direto ≤ 10⁻¹⁴.

**Resultados.**

- ✅ `CT06-base`: eta=5.6e-17, erro=1.5e-16 (Octave 2.2e-16, NumPy 2.2e-16), rcond=0.389
- ✅ `CT06-linhas`: eta=2.5e-17, erro=7.5e-17 (Octave 7.5e-17, NumPy 7.5e-17), rcond=0.309
- ✅ `CT06-colunas`: eta=6.2e-35, erro=7.2e-17 (Octave 9.9e-17, NumPy 9.9e-17), rcond=9.1e-10

**Como ler.** O `rcond` é estimado sobre a matriz equilibrada: no caso das linhas volta a ser o da base; no das colunas fica em 10⁻⁹, ainda longe do limiar de aviso. Octave e SciPy acertam a solução mas avisam "matriz singular", porque estimam o condicionamento da matriz original; é a divergência de diagnóstico explicada na seção de comparação.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-07. Crescimento de Wilkinson: aprovado (3/3 casos)

**Por que.** Existe uma matriz (de Wilkinson) em que o pivotamento parcial faz os elementos dobrarem a cada etapa, crescimento 2ⁿ⁻¹. É o pior caso conhecido do método usado pelo pacote e pelo LAPACK; o teste documenta que o pacote mede e informa esse crescimento corretamente.

**Como foi feito.** Matriz de Wilkinson (1 na diagonal, −1 abaixo, 1 na última coluna) com n = 10, 30 e 50, e x inteiro sorteado. Compara-se o crescimento reportado com 2ⁿ⁻¹ e com o do Octave.

**Critério.** Crescimento igual a 2ⁿ⁻¹ e igual ao do Octave.

> Entradas inteiras: com crescimento < 2^53 a eliminacao e exata; o caso documenta o crescimento, nao um erro.

**Resultados.**

- ✅ `CT07-wilkinson-10`: crescimento=512 (2^9=512, Octave 512), erro=0
- ✅ `CT07-wilkinson-30`: crescimento=5.4e8 (2^29=5.4e8, Octave 5.4e8), erro=0
- ✅ `CT07-wilkinson-50`: crescimento=5.6e+14 (2^49=5.6e+14, Octave 5.6e+14), erro=0

**Como ler.** O erro é 0 porque as entradas são inteiras e todos os números intermediários cabem exatamente no double (crescimento < 2⁵³). O caso documenta o comportamento; não é falha.

**Conclusão.** Todos os casos julgados atendem ao critério.

### G3. Condicionamento e refinamento

Verifica problemas mal condicionados, em que o erro não vem do método e sim da sensibilidade dos dados. Aqui o que se testa é se o pacote **avisa** quando a resposta não é confiável e se o refinamento recupera algarismos.

#### CT-08. Hilbert n = 2 a 13, com e sem refino: aprovado (24/24 casos)

**Por que.** A matriz de Hilbert é o exemplo didático de mau condicionamento: κ cresce cerca de 30 vezes a cada aumento de n. Serve para testar três coisas ao mesmo tempo: se a estimativa do condicionamento (`rcond`) acerta, se o pacote avisa quando a resposta deixa de ser confiável e quanto o refinamento iterativo recupera.

**Como foi feito.** Hilbert de n = 2 a 13, multiplicada pelo mínimo múltiplo comum dos denominadores para ficar com entradas inteiras (assim o texto representa a matriz sem arredondamento). Solução x = (1, …, 1). Cada n é resolvido duas vezes: `refine=off` e `refine=auto`. Registra-se κ₁ exato, rcond·κ₁, erro direto e código, ao lado do Octave e do NumPy.

**Critério.** C-EXA; rcond·κ₁ entre 0,1 e 10; C-DIAG (`illcond`, ou `ok` com aviso, quando κ₁·u ≥ 0,1); n = 12 `illcond` e n = 13 `singular`.

**Resultados.**

- ✅ `CT08-hilbert-02-off`: code=ok, kappa1=27, rcond*kappa1=1.35, erro=0 (Octave 1.2e-15, NumPy 1.2e-15)
- ✅ `CT08-hilbert-02-auto`: code=ok, kappa1=27, rcond*kappa1=1.35, erro=0 (Octave 1.2e-15, NumPy 1.2e-15)
- ✅ `CT08-hilbert-03-off`: code=ok, kappa1=748, rcond*kappa1=1.76, erro=5.3e-15 (Octave 1.4e-14, NumPy 1.0e-14)
- ✅ `CT08-hilbert-03-auto`: code=ok, kappa1=748, rcond*kappa1=1.76, erro=5.3e-15 (Octave 1.4e-14, NumPy 1.0e-14)
- ✅ `CT08-hilbert-04-off`: code=ok, kappa1=2.84e+04, rcond*kappa1=1.34, erro=4.8e-13 (Octave 7.9e-13, NumPy 7.9e-13)
- ✅ `CT08-hilbert-04-auto`: code=ok, kappa1=2.84e+04, rcond*kappa1=1.34, erro=0 (Octave 7.9e-13, NumPy 7.9e-13)
- ✅ `CT08-hilbert-05-off`: code=ok, kappa1=9.4e5, rcond*kappa1=1.54, erro=1.5e-11 (Octave 5.0e-12, NumPy 1.2e-11)
- ✅ `CT08-hilbert-05-auto`: code=ok, kappa1=9.4e5, rcond*kappa1=1.54, erro=0 (Octave 5.0e-12, NumPy 1.2e-11)
- ✅ `CT08-hilbert-06-off`: code=ok, kappa1=2.9e7, rcond*kappa1=3.33, erro=1.6e-10 (Octave 1.8e-10, NumPy 1.3e-10)
- ✅ `CT08-hilbert-06-auto`: code=ok, kappa1=2.9e7, rcond*kappa1=3.33, erro=0 (Octave 1.8e-10, NumPy 1.3e-10)
- ✅ `CT08-hilbert-07-off`: code=ok, kappa1=9.9e8, rcond*kappa1=1.71, erro=5.1e-9 (Octave 1.2e-8, NumPy 1.6e-8)
- ✅ `CT08-hilbert-07-auto`: code=ok, kappa1=9.9e8, rcond*kappa1=1.71, erro=0 (Octave 1.2e-8, NumPy 1.6e-8)
- ✅ `CT08-hilbert-08-off`: code=ok, kappa1=3.4e+10, rcond*kappa1=2.64, erro=1.3e-7 (Octave 3.5e-7, NumPy 2.0e-7)
- ✅ `CT08-hilbert-08-auto`: code=ok, kappa1=3.4e+10, rcond*kappa1=2.64, erro=0 (Octave 3.5e-7, NumPy 2.0e-7)
- ✅ `CT08-hilbert-09-off`: code=ok, kappa1=1.1e+12, rcond*kappa1=3.29, erro=5.7e-6 (Octave 1.7e-5, NumPy 4.1e-6)
- ✅ `CT08-hilbert-09-auto`: code=ok, kappa1=1.1e+12, rcond*kappa1=3.29, erro=0 (Octave 1.7e-5, NumPy 4.1e-6)
- ✅ `CT08-hilbert-10-off`: code=ok, kappa1=3.5e+13, rcond*kappa1=2.78, erro=7.8e-5 (Octave 2.2e-4, NumPy 6.4e-4)
- ✅ `CT08-hilbert-10-auto`: code=ok, kappa1=3.5e+13, rcond*kappa1=2.78, erro=0 (Octave 2.2e-4, NumPy 6.4e-4)
- ✅ `CT08-hilbert-11-off`: code=ok + aviso, kappa1=1.2e+15, rcond*kappa1=3.73, erro=0.00775 (Octave 0.0373, NumPy 0.00662)
- ✅ `CT08-hilbert-11-auto`: code=ok + aviso, kappa1=1.2e+15, rcond*kappa1=3.73, erro=3.2e-13 (Octave 0.0373, NumPy 0.00662)
- ✅ `CT08-hilbert-12-off`: code=illcond, kappa1=4.1e+16, rcond*kappa1=1.79, erro=0.293 (Octave 0.23, NumPy 0.871)
- ✅ `CT08-hilbert-12-auto`: code=illcond, kappa1=4.1e+16, rcond*kappa1=1.79, erro=1.2e-7 (Octave 0.23, NumPy 0.871)
- ✅ `CT08-hilbert-13-off`: code=singular, kappa1=1.3e+18, rcond*kappa1=—, erro=— (Octave 24.7, NumPy 1.82)
- ✅ `CT08-hilbert-13-auto`: code=singular, kappa1=1.3e+18, rcond*kappa1=—, erro=— (Octave 24.7, NumPy 1.82)

**Como ler.** Compare as linhas `-off` com as `-auto`: sem refino o erro cresce com κ, como no Octave; com refino ele fica em 0 até n = 10. Em n = 11 (κ₁·u = 0,14) o código continua `ok`, mas sai o aviso de sensibilidade: sem refino restam uns 2 algarismos, com refino 12. O LAPACK e o Octave não avisam nessa faixa; só a partir de rcond < eps, que aqui acontece em n = 12.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-09. Vandermonde n = 4 a 10: aprovado (7/7 casos)

**Por que.** A matriz de Vandermonde aparece na interpolação polinomial, um uso comum em trabalhos de estudantes, e também é mal condicionada.

**Como foi feito.** Nós 1, 2, …, n para n = 4 a 10, x = (1, …, 1). Mesmo procedimento do CT-08.

**Critério.** C-EXA e C-DIAG.

**Resultados.**

- ✅ `CT09-vander-04`: code=ok, kappa1=2e+03, rcond*kappa1=1.67, erro=0 (Octave 0, NumPy 0)
- ✅ `CT09-vander-05`: code=ok, kappa1=4.41e+04, rcond*kappa1=1.31, erro=0 (Octave 0, NumPy 0)
- ✅ `CT09-vander-06`: code=ok, kappa1=1.3e6, rcond*kappa1=1.79, erro=0 (Octave 2.0e-12, NumPy 3.1e-11)
- ✅ `CT09-vander-07`: code=ok, kappa1=4.1e7, rcond*kappa1=2.76, erro=0 (Octave 1.4e-10, NumPy 9.7e-11)
- ✅ `CT09-vander-08`: code=ok, kappa1=1.7e9, rcond*kappa1=3.3, erro=0 (Octave 7.3e-9, NumPy 1.1e-8)
- ✅ `CT09-vander-09`: code=ok, kappa1=7.1e+10, rcond*kappa1=4.67, erro=0 (Octave 4.3e-8, NumPy 1.0e-7)
- ✅ `CT09-vander-10`: code=ok, kappa1=3.6e+12, rcond*kappa1=4.82, erro=0 (Octave 7.3e-6, NumPy 2.3e-5)

**Como ler.** O pacote chega a erro 0 em todos os casos graças ao refinamento automático; Octave e NumPy perdem de 5 a 10 algarismos em n = 10.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-10. Quase singular (κ ≈ 4e15): aprovado (1/1 casos)

**Por que.** É o caso de um usuário que digita um sistema quase singular: as duas equações são praticamente a mesma. A pergunta é se o pacote avisa.

**Como foi feito.** `[[1,1],[1,1+1e-15]]` com b escolhido para dar x = (1, 1) nos números decimais digitados. Registra-se o código, a solução e o que Octave e SciPy fazem.

**Critério.** C-DIAG, pois κ₁·u ≈ 0,4: código `illcond` ou `singular`, ou `ok` com aviso de sensibilidade.

**Resultados.**

- ✅ `CT10-quase-singular`: code=ok + aviso, x=['1.2', '0.80000000000000004'], rcond=2.8e-16, kappa1=3.6e+15, erro vs sistema armazenado=3.7e-17; Octave=ok, SciPy=ok

**Como ler.** O pacote devolve (1,2; 0,8) com `ok`. Essa é a solução exata do sistema que o double consegue guardar (10⁻¹⁵ não é representável em binário), por isso o erro contra o sistema armazenado é 10⁻¹⁷; mas não é o que o usuário quis dizer. Por isso o pacote emite o aviso "sistema sensível", estimando que arredondamentos nos dados podem mudar a solução em 40 % ou mais. Octave e SciPy devolvem o mesmo x sem aviso.

**Conclusão.** Todos os casos julgados atendem ao critério.

### G4. Métodos iterativos

Verifica os métodos iterativos (Jacobi, Gauss-Seidel, SOR, SSOR): se param no momento certo, se detectam divergência e se escolhem bem o ω do SOR.

#### CT-11. Tridiagonal n = 20: Jacobi, GS, SOR, SSOR: aprovado (4/4 casos)

**Por que.** Verifica se os quatro métodos iterativos convergem no número de iterações que a teoria e uma implementação independente preveem, isto é, se o critério de parada está certo.

**Como foi feito.** Sistema tridiagonal (−1, 4, −1) de ordem 20, solução (1, …, 1), tolerância 10⁻¹⁰ no erro retroativo, x0 = 0. O ω do SOR/SSOR é o ótimo, calculado pela fórmula a partir do raio espectral exato do Jacobi. As referências em Octave e em Python implementam os mesmos métodos com o mesmo critério de parada.

**Critério.** Código `ok`; iterações entre a referência e a referência + 3.

> Jacobi testa o residuo do iterado anterior na propria varredura (igual a referencia). GS/SOR/SSOR usam o residuo parcial da varredura e confirmam com o residuo verdadeiro, o que pode atrasar a parada em ate 3 iteracoes (janela de confirmacao).

**Resultados.**

- ✅ `CT11-jacobi`: iteracoes=31, referencia Octave/Python=[31, 31], omega=1
- ✅ `CT11-gauss-seidel`: iteracoes=21, referencia Octave/Python=[20, 20], omega=1
- ✅ `CT11-sor`: iteracoes=18, referencia Octave/Python=[17, 17], omega=1.06996
- ✅ `CT11-ssor`: iteracoes=9, referencia Octave/Python=[9, 9], omega=1.06996

**Como ler.** Jacobi e SSOR batem exatamente. GS e SOR param uma iteração depois porque o pacote, antes de declarar convergência, confirma com o resíduo verdadeiro (a janela de até 3 iterações do critério existe por isso).

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-12. Burden & Faires: convergência oposta: aprovado (4/4 casos)

**Por que.** Um método iterativo que diverge não pode devolver números como se fossem a resposta. Os dois exemplos de Burden e Faires mostram que não existe método melhor em geral: em um sistema o Jacobi converge e o Gauss-Seidel diverge; no outro, o contrário.

**Como foi feito.** As duas matrizes 3×3 do livro, cada uma resolvida por Jacobi e por Gauss-Seidel. O raio espectral ρ da matriz de iteração é calculado no Octave (`max(abs(eig(G)))`): ρ < 1 converge, ρ > 1 diverge.

**Critério.** Código `ok` quando ρ < 1 e `diverged` quando ρ > 1.

**Resultados.**

- ✅ `CT12-A1-jacobi`: code=ok em 3 iteracoes, rho(G)=1.081e-5 (Octave)
- ✅ `CT12-A1-gs`: code=diverged em 37 iteracoes, rho(G)=2 (Octave)
- ✅ `CT12-A2-jacobi`: code=diverged em 80 iteracoes, rho(G)=1.118 (Octave)
- ✅ `CT12-A2-gs`: code=ok em 38 iteracoes, rho(G)=0.5 (Octave)

**Como ler.** `rho(G)` é o valor do Octave; o código do pacote deve concordar com ele em cada linha.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-13. Poisson 1D: ω automático × ótimo: aprovado (2/2 casos)

**Por que.** O SOR depende de um parâmetro ω; mal escolhido, pode ser muito mais lento que o Gauss-Seidel. O pacote oferece `omega=auto`, que estima ω a partir do raio espectral. O teste verifica a estimativa num problema em que o ω ótimo é conhecido por fórmula.

**Como foi feito.** Equação de Poisson 1D (tridiagonal 2, −1) com n = 20 e 50. Resolve-se uma vez com `omega=auto` e outra com o ω ótimo teórico 2/(1 + sen(π/(n+1))); as referências usam o ω ótimo.

**Critério.** |ω_auto − ω_ótimo| ≤ 0,01 e iterações com ω automático ≤ 1,2 × as do ω ótimo.

**Resultados.**

- ✅ `CT13-poisson-20`: omega auto=1.74058, otimo=1.74058, iteracoes auto=84, com omega otimo=84 (referencias [83, 83])
- ✅ `CT13-poisson-50`: omega auto=1.88402, otimo=1.88402, iteracoes auto=202, com omega otimo=202 (referencias [200, 200])

**Como ler.** Os dois ω coincidem em cinco casas e o número de iterações é o mesmo.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-14. Códigos de parada: aprovado (6/6 casos)

**Por que.** Cada forma de parar sem sucesso precisa de um código próprio, para o documento mostrar uma mensagem útil em vez de números sem sentido.

**Como foi feito.** Um caso para cada situação: limite de 5 iterações; tolerância 10⁻³⁰ (inatingível em double, o pacote a ajusta para 4u); diagonal nula que se resolve trocando linhas; coluna inteira nula; ω = 2,5 (fora do intervalo permitido); chute inicial com tamanho errado.

**Critério.** C-COD: o código exato esperado em cada caso.

**Resultados.**

- ✅ `CT14-limit`: code=limit — Não convergiu dentro do limite de iterações
- ✅ `CT14-tol-inatingivel`: code=ok — Convergência atingida
- ✅ `CT14-diagonal-nula`: code=ok — Convergência atingida
- ✅ `CT14-coluna-nula`: code=singular — Sistema estruturalmente singular: coluna 1 sem elemento utilizável para a diagonal
- ✅ `CT14-badomega`: code=input — omega deve ser auto ou um número em (0,2)
- ✅ `CT14-x0-tamanho`: code=dimension — Chute inicial inválido: Vetor tem 2 elementos; esperado 20

**Como ler.** Depois do código está a mensagem que o usuário vê.

**Conclusão.** Todos os casos julgados atendem ao critério.

### G5. Equações escalares

Verifica as equações de uma variável: bisseção para raízes reais e Newton para raízes complexas, incluindo os casos em que devem falhar com mensagem clara.

#### CT-15. Bisseção: aprovado (3/3 casos)

**Por que.** Verifica a bisseção, o método de raiz real do pacote: se acha a raiz com a tolerância pedida e se gasta o número de iterações que a teoria prevê.

**Como foi feito.** Três equações com tolerância 10⁻¹²: x² − 2 em [1, 2], cos x − x em [0, 1] e eˣ − 3x em [0, 1]. A raiz de referência tem 50 dígitos (Newton em `Decimal` no gerador). Compara-se com `bisect` e `brentq` do SciPy e `fzero` do Octave.

**Critério.** |x̂ − x*| ≤ 2·tol·max(1, |x*|) e iterações = ⌈log₂((b − a)/tol)⌉ ± 2.

**Resultados.**

- ✅ `CT15-raiz2`: raiz=1.414213562372879, erro=2.2e-13, iteracoes=41 (teorico 40; scipy bisect 40, brentq 7, fzero 7)
- ✅ `CT15-dottie`: raiz=0.7390851332156672, erro=5.1e-13, iteracoes=40 (teorico 40; scipy bisect 40, brentq 7, fzero 5)
- ✅ `CT15-exp3x`: raiz=0.6190612867367236, erro=7.8e-13, iteracoes=40 (teorico 40; scipy bisect 40, brentq 9, fzero 8)

**Como ler.** `teorico` é a contagem prevista. `brentq` e `fzero` usam métodos mais rápidos e aparecem só como referência de valor.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-16. Newton complexo: aprovado (4/4 casos)

**Por que.** Verifica o Newton complexo, que acha raízes fora da reta real, inclusive cada uma das três raízes cúbicas da unidade conforme o ponto de partida.

**Como foi feito.** z² + 1 a partir de 1 + i, e z³ − 1 a partir de 1,2, −1 + i e −1 − i. Compara-se com a raiz exata e com `roots` do Octave e do NumPy.

**Critério.** Código `ok`, erro ≤ tol·(1 + |z*|) e distância às raízes de `roots` ≤ 10⁻¹².

> A ordem de convergencia empirica nao e medida: o pacote nao expoe o historico do Newton.

**Resultados.**

- ✅ `CT16-z2p1`: z=1j, erro=0, iteracoes=7, distancia a roots()=['0', '0']
- ✅ `CT16-z3m1-a`: z=(1+0j), erro=0, iteracoes=5, distancia a roots()=['2.2e-16', '2.2e-16']
- ✅ `CT16-z3m1-b`: z=(-0.5+0.8660254037844386j), erro=0, iteracoes=6, distancia a roots()=['3.3e-16', '9.9e-16']
- ✅ `CT16-z3m1-c`: z=(-0.5-0.8660254037844386j), erro=0, iteracoes=6, distancia a roots()=['3.3e-16', '9.9e-16']

**Como ler.** Cada ponto de partida deve levar a uma raiz diferente. A ordem de convergência não é medida porque o pacote não guarda o histórico das iterações.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-17. Falhas das equações: aprovado (5/5 casos)

**Por que.** Os métodos de equação podem falhar de vários modos. O usuário precisa de uma mensagem que diga o que mudar (outro intervalo, outro chute), e nunca de uma "raiz" falsa.

**Como foi feito.** Cinco casos: x² + 1 sem troca de sinal no intervalo; 1/(x − 0,3), cujo polo engana a bisseção; derivada nula no ponto inicial; o ciclo 0 → 1 → 0 do Newton em z³ − 2z + 2; e eˣ, que não tem raiz.

**Critério.** C-COD; se algum caso der `ok`, a raiz devolvida tem de ser verdadeira. No eˣ, com limite alto (5000 iterações), o Newton chega a z ≈ −746, onde eˣ arredonda para 0 (underflow); o pacote tem de reconhecer o platô e devolver `diverged`, e não uma raiz falsa.

**Resultados.**

- ✅ `CT17-sem-troca`: code=input — Intervalo sem mudança de sinal; escolha outro intervalo
- ✅ `CT17-polo`: code=nonfinite — Divisão por zero na expressão
- ✅ `CT17-derivada-nula`: code=singular — Derivada nula; escolha outra estimativa inicial
- ✅ `CT17-ciclo`: code=stagnated — Newton estagnou; escolha outra estimativa inicial
- ✅ `CT17-exp-underflow`: code=diverged — Newton se afastou para uma região em que f(z) e f'(z) são numericamente nulas (underflow): não há raiz verificável; escolha outra estimativa inicial

**Como ler.** Depois do código está a mensagem que o usuário vê.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-36. Newton com derivada automática: aprovado (6/6 casos)

**Por que.** Sem a chave `derivative`, o Newton calcula a derivada por números duais. É preciso conferir que a derivada automática leva à mesma raiz, no mesmo número de iterações, que a derivada escrita à mão.

**Como foi feito.** 6 equações (polinômios, exponencial, z·e^z = 1, cos z = z e sin z = 2), cada uma resolvida duas vezes: com a derivada automática e com a derivada informada. As raízes de referência são analíticas ou calculadas com 50 algarismos; nos polinômios, também por `roots`.

**Critério.** Código `ok` nas duas, erro ≤ tol·(1 + |z*|), diferença de no máximo uma iteração e as duas raízes iguais a 10⁻¹⁴.

**Resultados.**

- ✅ `CT36-z2p1`: z^2+1 a partir de 1+i: raiz=1j, erro=0; iteracoes automatica=7, informada=7; diferenca entre as duas=0; distancia a roots()=['0', '0']
- ✅ `CT36-z3m1`: z^3-1 a partir de -1+i: raiz=(-0.5+0.8660254037844386j), erro=0; iteracoes automatica=6, informada=6; diferenca entre as duas=0; distancia a roots()=['3.3e-16', '9.9e-16']
- ✅ `CT36-expz1`: exp(z)+1 a partir de 1+3i: raiz=(-2.05016896005326e-17+3.141592653589793j), erro=2.1e-17; iteracoes automatica=6, informada=6; diferenca entre as duas=0
- ✅ `CT36-lambert`: z*exp(z)-1 a partir de 0.5: raiz=(0.5671432904097838+0j), erro=0; iteracoes automatica=5, informada=5; diferenca entre as duas=0
- ✅ `CT36-dottie`: cos(z)-z a partir de 0.7: raiz=(0.7390851332151607+0j), erro=0; iteracoes automatica=4, informada=4; diferenca entre as duas=0
- ✅ `CT36-asin2`: sin(z)-2 a partir de 1+i: raiz=(1.5707963267948966+1.3169578969248168j), erro=0; iteracoes automatica=6, informada=6; diferenca entre as duas=0

**Como ler.** Iterações iguais e diferença zero mostram que a derivada automática coincide com a escrita à mão até o último bit nesses casos.

**Conclusão.** Todos os casos julgados atendem ao critério.

### G6. Sistemas complexos

Verifica a resolução de sistemas com coeficientes complexos.

#### CT-18. Sistemas complexos: aprovado (43/43 casos)

**Por que.** Sistemas complexos aparecem em circuitos de corrente alternada. O caminho complexo tem o mesmo diagnóstico do real (equilíbrio, `rcond`, refinamento, `illcond`, aviso), e isso precisa de verificação própria, inclusive em matrizes mal condicionadas.

**Como foi feito.** Bem condicionados: um 2×2 e um 4×4 com solução inteira gaussiana (gabarito em racionais gaussianos) e um 2×2 com `exp(i*pi/3)`, comparado com o NumPy. Mal condicionados (40 casos): Hilbert complexa 1/((j+k−1) + i(j−k)), hermitiana definida positiva, n = 2 a 16, por LU e por Cholesky; Vandermonde com nós k + i, n = 4 a 12; e o quase singular [[1, i], [i, −1+10⁻¹⁵]]. O gabarito é a solução exata do sistema guardado em double, com κ₁ exato da matriz e da matriz equilibrada (D_rAD_c, ou D⁻¹AD⁻¹ no Cholesky), que é a que o pacote fatora e a que o `rcond` se refere.

**Critério.** Bem condicionados: `ok`, erro ≤ 100·n·u e diferença para Octave e NumPy ≤ 10⁻¹³. Mal condicionados: os critérios do CT-08 com κ₁ da matriz equilibrada (código esperado, C-DIAG, C-EXA, rcond·κ₁ em [0,1; 10]) e C-REF contra Octave e NumPy.

**Resultados.**

- ✅ `CT18-2x2`: erro relativo vs referencia exata=0; diferenca para Octave/NumPy=['2.2e-16', '2.2e-16']
- ✅ `CT18-4x4`: erro relativo vs referencia exata=1.3e-16; diferenca para Octave/NumPy=['1.3e-16', '3.5e-17']
- ✅ `CT18-exp`: erro relativo vs referencia NumPy=0; diferenca para Octave/NumPy=['0', '0']
- ✅ `CT18-hilbertc-02-lu`: code=ok, kappa1=15.7, kappa1(eq)=16.3, rcond*kappa1(eq)=1, erro=4.8e-16 (Octave 3.1e-16 [ok], NumPy 2.8e-16 [ok], zgesvx 2.8e-16)
- ✅ `CT18-hilbertc-02-cholesky`: code=ok, kappa1=15.7, kappa1(eq)=9.31, rcond*kappa1(eq)=1, erro=2.8e-16 (Octave 3.1e-16 [ok], NumPy 3.1e-16 [ok])
- ✅ `CT18-hilbertc-03-lu`: code=ok, kappa1=245, kappa1(eq)=110, rcond*kappa1(eq)=1, erro=3.4e-15 (Octave 6.3e-16 [ok], NumPy 4.8e-15 [ok], zgesvx 4.8e-15)
- ✅ `CT18-hilbertc-03-cholesky`: code=ok, kappa1=245, kappa1(eq)=187, rcond*kappa1(eq)=1, erro=4.9e-15 (Octave 6.3e-16 [ok], NumPy 6.3e-16 [ok])
- ✅ `CT18-hilbertc-04-lu`: code=ok, kappa1=5.25e+03, kappa1(eq)=3.75e+03, rcond*kappa1(eq)=1, erro=0 (Octave 1.0e-13 [ok], NumPy 1.1e-13 [ok], zgesvx 1.1e-13)
- ✅ `CT18-hilbertc-04-cholesky`: code=ok, kappa1=5.25e+03, kappa1(eq)=1.89e+03, rcond*kappa1(eq)=1, erro=0 (Octave 1.0e-13 [ok], NumPy 1.1e-13 [ok])
- ✅ `CT18-hilbertc-05-lu`: code=ok, kappa1=1.0e5, kappa1(eq)=4.56e+04, rcond*kappa1(eq)=1, erro=0 (Octave 4.3e-13 [ok], NumPy 5.5e-13 [ok], zgesvx 5.5e-13)
- ✅ `CT18-hilbertc-05-cholesky`: code=ok, kappa1=1.0e5, kappa1(eq)=3.62e+04, rcond*kappa1(eq)=1, erro=0 (Octave 4.3e-13 [ok], NumPy 1.5e-12 [ok])
- ✅ `CT18-hilbertc-06-lu`: code=ok, kappa1=1.8e6, kappa1(eq)=5.9e5, rcond*kappa1(eq)=1, erro=0 (Octave 2.8e-11 [ok], NumPy 7.8e-12 [ok], zgesvx 7.8e-12)
- ✅ `CT18-hilbertc-06-cholesky`: code=ok, kappa1=1.8e6, kappa1(eq)=6.8e5, rcond*kappa1(eq)=1, erro=0 (Octave 2.8e-11 [ok], NumPy 4.0e-11 [ok])
- ✅ `CT18-hilbertc-07-lu`: code=ok, kappa1=3.3e7, kappa1(eq)=1.7e7, rcond*kappa1(eq)=1, erro=0 (Octave 1.4e-10 [ok], NumPy 5.2e-10 [ok], zgesvx 5.4e-10)
- ✅ `CT18-hilbertc-07-cholesky`: code=ok, kappa1=3.3e7, kappa1(eq)=1.3e7, rcond*kappa1(eq)=1, erro=0 (Octave 1.4e-10 [ok], NumPy 2.5e-10 [ok])
- ✅ `CT18-hilbertc-08-lu`: code=ok, kappa1=6.6e8, kappa1(eq)=3.8e8, rcond*kappa1(eq)=1, erro=0 (Octave 1.2e-8 [ok], NumPy 3.7e-9 [ok], zgesvx 3.7e-9)
- ✅ `CT18-hilbertc-08-cholesky`: code=ok, kappa1=6.6e8, kappa1(eq)=2.8e8, rcond*kappa1(eq)=1, erro=0 (Octave 1.2e-8 [ok], NumPy 6.8e-9 [ok])
- ✅ `CT18-hilbertc-09-lu`: code=ok, kappa1=1.3e+10, kappa1(eq)=6.3e9, rcond*kappa1(eq)=1, erro=0 (Octave 7.1e-8 [ok], NumPy 1.7e-7 [ok], zgesvx 1.7e-7)
- ✅ `CT18-hilbertc-09-cholesky`: code=ok, kappa1=1.3e+10, kappa1(eq)=5.9e9, rcond*kappa1(eq)=1, erro=0 (Octave 7.1e-8 [ok], NumPy 3.3e-8 [ok])
- ✅ `CT18-hilbertc-10-lu`: code=ok, kappa1=2.3e+11, kappa1(eq)=8.1e+10, rcond*kappa1(eq)=1, erro=0 (Octave 8.8e-7 [ok], NumPy 1.5e-6 [ok], zgesvx 1.5e-6)
- ✅ `CT18-hilbertc-10-cholesky`: code=ok, kappa1=2.3e+11, kappa1(eq)=1.1e+11, rcond*kappa1(eq)=1, erro=0 (Octave 8.8e-7 [ok], NumPy 3.6e-6 [ok])
- ✅ `CT18-hilbertc-11-lu`: code=ok, kappa1=4.4e+12, kappa1(eq)=1.4e+12, rcond*kappa1(eq)=1, erro=0 (Octave 4.5e-5 [ok], NumPy 5.6e-5 [ok], zgesvx 2.4e-5)
- ✅ `CT18-hilbertc-11-cholesky`: code=ok, kappa1=4.4e+12, kappa1(eq)=2.2e+12, rcond*kappa1(eq)=1, erro=0 (Octave 4.5e-5 [ok], NumPy 4.6e-5 [ok])
- ✅ `CT18-hilbertc-12-lu`: code=ok, kappa1=8.6e+13, kappa1(eq)=3.3e+13, rcond*kappa1(eq)=1, erro=4.1e-15 (Octave 0.00174 [ok], NumPy 8.8e-4 [ok], zgesvx 0.00136)
- ✅ `CT18-hilbertc-12-cholesky`: code=ok, kappa1=8.6e+13, kappa1(eq)=3.2e+13, rcond*kappa1(eq)=1, erro=1.8e-16 (Octave 0.00174 [ok], NumPy 6.9e-4 [ok])
- ✅ `CT18-hilbertc-13-lu`: code=ok + aviso, kappa1=1.6e+15, kappa1(eq)=6.7e+14, rcond*kappa1(eq)=1, erro=3.1e-10 (Octave 0.0174 [ok], NumPy 0.017 [ok], zgesvx 0.0179)
- ✅ `CT18-hilbertc-13-cholesky`: code=ok + aviso, kappa1=1.6e+15, kappa1(eq)=4.1e+14, rcond*kappa1(eq)=1, erro=5.6e-13 (Octave 0.0174 [ok], NumPy 0.0135 [ok])
- ✅ `CT18-hilbertc-14-lu`: code=illcond, kappa1=3.0e+16, kappa1(eq)=1.4e+16, rcond*kappa1(eq)=1.03, erro=4.2e-6 (Octave 0.283 [illcond], NumPy 0.234 [illcond], zgesvx 0.272)
- ✅ `CT18-hilbertc-14-cholesky`: code=illcond, kappa1=3.0e+16, kappa1(eq)=6.7e+15, rcond*kappa1(eq)=0.989, erro=1.6e-7 (Octave 0.283 [illcond], NumPy 0.656 [illcond])
- ✅ `CT18-hilbertc-15-lu`: code=illcond, kappa1=7.8e+17, kappa1(eq)=3.7e+17, rcond*kappa1(eq)=1.33, erro=0.0026 (Octave 1.69 [illcond], NumPy 0.935 [illcond], zgesvx 2.35)
- ✅ `CT18-hilbertc-15-cholesky`: code=illcond, kappa1=7.8e+17, kappa1(eq)=1.7e+17, rcond*kappa1(eq)=0.904, erro=0.00137 (Octave 1.69 [illcond], NumPy 0.525 [illcond])
- ✅ `CT18-hilbertc-16-lu`: code=singular, kappa1=3.2e+18, kappa1(eq)=1.4e+18, rcond*kappa1(eq)=—, erro=— (Octave 1.59 [illcond], NumPy 0.68 [illcond], zgesvx 0.754)
- ✅ `CT18-hilbertc-16-cholesky`: code=notspd, kappa1=3.2e+18, kappa1(eq)=7.2e+17, rcond*kappa1(eq)=—, erro=— (Octave 1.59 [illcond], NumPy — [notspd])
- ✅ `CT18-vanderc-04`: code=ok, kappa1=2.93e+03, kappa1(eq)=1.25e+03, rcond*kappa1(eq)=1, erro=0 (Octave 1.9e-14 [ok], NumPy 0 [ok], zgesvx 4.4e-14)
- ✅ `CT18-vanderc-05`: code=ok, kappa1=6.54e+04, kappa1(eq)=1.81e+04, rcond*kappa1(eq)=1, erro=0 (Octave 0 [ok], NumPy 0 [ok], zgesvx 4.4e-13)
- ✅ `CT18-vanderc-06`: code=ok, kappa1=1.9e6, kappa1(eq)=3.4e5, rcond*kappa1(eq)=1, erro=0 (Octave 3.1e-11 [ok], NumPy 4.6e-11 [ok], zgesvx 1.1e-11)
- ✅ `CT18-vanderc-07`: code=ok, kappa1=6.1e7, kappa1(eq)=6.3e6, rcond*kappa1(eq)=1, erro=0 (Octave 7.4e-10 [ok], NumPy 4.2e-10 [ok], zgesvx 4.7e-10)
- ✅ `CT18-vanderc-08`: code=ok, kappa1=2.4e9, kappa1(eq)=1.6e8, rcond*kappa1(eq)=1, erro=0 (Octave 1.7e-8 [ok], NumPy 2.1e-8 [ok], zgesvx 1.1e-8)
- ✅ `CT18-vanderc-09`: code=ok, kappa1=1.0e+11, kappa1(eq)=2.4e9, rcond*kappa1(eq)=1, erro=0 (Octave 7.3e-8 [ok], NumPy 8.3e-8 [ok], zgesvx 2.2e-7)
- ✅ `CT18-vanderc-10`: code=ok, kappa1=5.3e+12, kappa1(eq)=1.3e+11, rcond*kappa1(eq)=1, erro=0 (Octave 1.0e-5 [ok], NumPy 7.3e-6 [ok], zgesvx 7.2e-6)
- ✅ `CT18-vanderc-11`: code=ok, kappa1=2.8e+14, kappa1(eq)=2.2e+12, rcond*kappa1(eq)=1, erro=0 (Octave 5.6e-4 [ok], NumPy 0.00263 [ok], zgesvx 2.5e-5)
- ✅ `CT18-vanderc-12`: code=ok, kappa1=1.8e+16, kappa1(eq)=7.5e+13, rcond*kappa1(eq)=1, erro=8.6e-35 (Octave 0.159 [illcond], NumPy 0.113 [illcond], zgesvx 0.00802)
- ✅ `CT18-quase-singular`: code=ok + aviso, kappa1=4.0e+15, kappa1(eq)=4.0e+15, rcond*kappa1(eq)=1, erro=0 (Octave 0 [ok], NumPy 0 [ok], zgesvx 0)

**Como ler.** Sem equilíbrio o `rcond` bate com 1/κ₁ exato; com equilíbrio, bate com 1/κ₁ da matriz equilibrada (razão entre 0,9 e 1,3). Na Vandermonde complexa n = 12, κ₁ ≈ 1,8·10¹⁶, mas a matriz equilibrada tem κ₁ ≈ 7,5·10¹³: o pacote resolve com erro ~10⁻³⁴, enquanto Octave e NumPy dão `illcond` com erro ~10⁻¹. Na Hilbert complexa n = 13, Octave e NumPy devolvem `ok` sem aviso com erro ~10⁻², e o pacote dá erro ~10⁻¹⁰ com aviso de sensibilidade.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-19. Real pelo caminho complexo: aprovado (2/2 casos)

**Por que.** Um sistema real resolvido pelo caminho complexo deve dar a mesma resposta do caminho real e partes imaginárias nulas; senão o usuário veria um "+0,000…i" espúrio.

**Como foi feito.** Um sistema real resolvido pelo comando de sistemas complexos, comparado com o gabarito exato. Em `test_properties.lua`, 120 sistemas reais (aleatórios e de Hilbert, com refinamento acionado) são resolvidos pelos dois caminhos e comparados bit a bit: solução, rcond, crescimento, trocas e passos de refinamento.

**Critério.** Igual à solução real e todas as partes imaginárias nulas.

**Resultados.**

- ✅ `test_properties.lua (bit a bit)`: 120 sistemas reais pelo caminho complexo, 0 diferencas
- ✅ `CT19-real-via-complexo`: erro relativo vs referencia exata=1.5e-16; diferenca para Octave/NumPy=['2.2e-16', '0'], partes imaginarias nulas

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-37. Forma polar: aprovado (9/9 casos)

**Por que.** Na análise de circuitos de corrente alternada, os valores são escritos como fasores (10∠30). A leitura da forma polar e a solução do sistema precisam concordar com o valor exato.

**Como foi feito.** 7 leituras isoladas (r∠θ, cis e exp(i·θ)) em sistemas 1×1, um circuito de duas malhas e um 3×3 que mistura formas retangular e polar. O valor exato é calculado com 60 algarismos; o Octave e o NumPy recebem as mesmas grandezas como r·exp(iθ).

**Critério.** Leituras: erro relativo ≤ 4u. Sistemas: erro ≤ 10³·n·u ou ≤ 10 × o do Octave/NumPy.

**Resultados.**

- ✅ `CT37-leitura-1`: leitura de 10∠30 (sistema 1x1: x = b): erro relativo contra o valor exato=1.2e-16 (Octave 1.2e-16, NumPy 1.2e-16)
- ✅ `CT37-leitura-2`: leitura de 5∠-45 (sistema 1x1: x = b): erro relativo contra o valor exato=3.7e-17 (Octave 6.8e-17, NumPy 3.7e-17)
- ✅ `CT37-leitura-3`: leitura de 2∠90 (sistema 1x1: x = b): erro relativo contra o valor exato=6.1e-17 (Octave 6.1e-17, NumPy 6.1e-17)
- ✅ `CT37-leitura-4`: leitura de 1∠180 (sistema 1x1: x = b): erro relativo contra o valor exato=1.2e-16 (Octave 1.2e-16, NumPy 1.2e-16)
- ✅ `CT37-leitura-5`: leitura de 3∠0.5 (sistema 1x1: x = b): erro relativo contra o valor exato=5.8e-17 (Octave 5.8e-17, NumPy 5.8e-17)
- ✅ `CT37-leitura-6`: leitura de cis(pi/6) (sistema 1x1: x = b): erro relativo contra o valor exato=8.2e-17 (Octave 8.2e-17, NumPy 8.2e-17)
- ✅ `CT37-leitura-7`: leitura de 4*exp(i*pi/4) (sistema 1x1: x = b): erro relativo contra o valor exato=6.8e-17 (Octave 7.9e-17, NumPy 6.8e-17)
- ✅ `CT37-circuito-2malhas`: circuito CA de 2 malhas em fasores (Z1=8∠20, Z2=7∠45, Z3=5∠-60, fonte 10∠30 V): erro relativo contra o valor exato=1.9e-16 (Octave 1.2e-16, NumPy 1.2e-16)
- ✅ `CT37-misto-3x3`: 3x3 com entradas retangulares, polares (∠) e cis: erro relativo contra o valor exato=1.4e-16 (Octave 6.1e-17, NumPy 6.1e-17)

**Como ler.** Erros de 10⁻¹⁶ correspondem ao arredondamento de cos e sin; as três ferramentas ficam no mesmo nível.

**Conclusão.** Todos os casos julgados atendem ao critério.

### G7. Encadeamento e integração com o TeX

Verifica o que é específico de estar dentro do TeX: reaproveitar resultados no texto e em outros cálculos, tratar entradas inválidas sem quebrar a compilação e conviver com os pacotes comuns de um documento em português.

#### CT-20. Ida e volta do valor cru: aprovado (1/1 casos)

**Por que.** Para encadear cálculos, o pacote publica cada valor como texto (`%.17g`) e o lê de volta em outro cálculo. Se essa ida e volta perder um bit, o encadeamento acumula erro.

**Como foi feito.** Em `test_properties.lua`: 10⁴ doubles aleatórios de 10⁻³²⁰ a 10³⁰⁰, mais subnormais e os extremos ±máx, escritos com `%.17g` e relidos pelo mesmo leitor que lê a matriz.

**Critério.** 100 % dos valores relidos iguais ao original.

**Resultados.**

- ✅ `test_properties.lua`: 10009 valores, 0 sem ida e volta exata

**Como ler.** `0 sem ida e volta exata` é o esperado.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-21. Encadeamento no documento: aprovado (1/1 casos)

**Por que.** É a função que diferencia o pacote de calcular fora e colar: usar uma solução como dado de outro sistema, de `\fpeval` ou de uma macro do usuário, sempre sincronizado com o texto.

**Como foi feito.** `test_chaining.tex` compila um documento com cadeias reais: o valor cru de uma solução (`0.80000000000000004`, os 17 algarismos); essa solução usada como coeficiente de outro sistema, cuja resposta exata é 5; o mesmo valor dentro de `\fpeval`; uma macro do usuário (`\edef`) guardando a solução e alimentando uma equação; e um complexo encadeado em outro sistema complexo. Cada verificação compara o valor expandido com o esperado e registra no log.

**Critério.** Log com `0 falhas`.

**Resultados.**

- ✅ `test_chaining.tex`: CHAIN-TESTS: 58 ok, 0 falhas

**Como ler.** A linha mostra quantas verificações passaram.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-22. Valor indisponível ou desatualizado: aprovado (2/2 casos)

**Por que.** Se um cálculo de origem falhou ou mudou de tamanho, quem depende dele não pode usar um valor velho em silêncio.

**Como foi feito.** Em `test_chaining.tex`: um sistema singular usado como origem (no texto e como coeficiente), um sistema republicado com menos componentes e depois citado pelo componente que sumiu, e um índice não numérico (`\calcSolutionValue{m}{abc}`). `test_bridge.lua` verifica a mesma detecção pela API Lua, sem passar pelo TeX.

**Critério.** No texto aparece N/D; como entrada de outro cálculo, código `input` com mensagem citando a origem.

**Resultados.**

- ✅ `test_chaining.tex`: CHAIN-TESTS: 58 ok, 0 falhas
- ✅ `test_bridge.lua`: test_bridge: 203 passaram, 0 falharam

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-23. Entradas inválidas: aprovado (8/8 casos)

**Por que.** Estudantes erram digitação. A compilação não pode parar com um erro de Lua incompreensível; a mensagem deve dizer em que linha e coluna está o problema.

**Como foi feito.** Oito entradas inválidas: `;;`, linha curta, campo `abc`, matriz não quadrada, vírgula decimal (`2,5`), hexadecimal, NaN e lado direito curto.

**Critério.** Código `dimension` (tamanho) ou `input` (conteúdo), mensagem com a posição ou a contagem e nunca "Erro interno".

**Resultados.**

- ✅ `CT23-ponto-e-virgula-duplo`: '1,2;;3,4' | '1,2' -> code=input: Linha 2 da matriz vazia (separador ';' duplicado ou sobrando?)
- ✅ `CT23-linha-curta`: '1,2;3' | '1,2' -> code=dimension: Linha 2 tem 1 elemento; esperado 2 (matriz quadrada 2x2)
- ✅ `CT23-campo-texto`: '1,abc;3,4' | '1,2' -> code=input: Campo vazio ou inválido na matriz (linha 1, coluna 2: 'abc'): Nome ou função não permitido na expressão
- ✅ `CT23-nao-quadrada`: '1;2' | '1' -> code=dimension: Linha 1 tem 1 elemento; esperado 2 (matriz quadrada 2x2)
- ✅ `CT23-virgula-decimal`: '2,5' | '5' -> code=dimension: Linha 1 tem 2 elementos; esperado 1 (matriz quadrada 1x1)
- ✅ `CT23-hexadecimal`: '0x10,1;1,1' | '1,2' -> code=input: Campo vazio ou inválido na matriz (linha 1, coluna 1: '0x10'): Nome ou função não permitido na expressão
- ✅ `CT23-nan`: 'nan,1;1,1' | '1,2' -> code=input: Campo vazio ou inválido na matriz (linha 1, coluna 1: 'nan'): Nome ou função não permitido na expressão
- ✅ `CT23-rhs-curto`: '1,2;3,4' | '1' -> code=dimension: Vetor do lado direito tem 1 elemento; esperado 2

**Como ler.** Cada linha mostra a entrada, o código e a mensagem. A vírgula decimal `2,5` é lida como dois números, e a mensagem de tamanho denuncia o engano.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-24. babel brazilian + hyperref + siunitx: aprovado (1/1 casos)

**Por que.** Um documento brasileiro típico usa babel brazilian (que torna as aspas " um caractere ativo), hyperref e siunitx. Esses pacotes costumam quebrar macros que leem argumentos.

**Como foi feito.** `test_ambiente.tex` carrega os três pacotes, resolve sistemas antes e depois de texto com aspas, usa `\calcSolutionValue` dentro de `\num` do siunitx e de um título de seção com hyperref, e encadeia uma equação.

**Critério.** Compila e registra `0 falhas`.

**Resultados.**

- ✅ `test_ambiente.tex`: TEX-TESTS: 4 ok, 0 falhas

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-35. Frações e expressões nas matrizes: aprovado (6/6 casos)

**Por que.** As matrizes reais aceitam frações e expressões (1/3, sqrt(2), pi/4). O gabarito aqui é o sistema que o usuário quis escrever, não o arredondado: mede o efeito de converter cada entrada em double.

**Como foi feito.** 3 sistemas só com frações (n = 3, 5, 8) e 3 com frações, raízes, π, cos e exp (n = 3, 4, 6). A solução pretendida é calculada com 60 algarismos (Decimal). O Octave e o NumPy avaliam as mesmas expressões em double e resolvem o sistema.

**Critério.** Código `ok`, erro relativo ≤ 10·n·κ∞·u contra a solução pretendida e C-REF.

**Resultados.**

- ✅ `CT35-fracoes-n3`: erro relativo contra o sistema pretendido=7.4e-17 (Octave 5.9e-17, NumPy 7.4e-17), kappa_inf=1.3
- ✅ `CT35-fracoes-n5`: erro relativo contra o sistema pretendido=1.2e-16 (Octave 1.2e-16, NumPy 1.7e-17), kappa_inf=1.44
- ✅ `CT35-fracoes-n8`: erro relativo contra o sistema pretendido=1.4e-16 (Octave 1.0e-16, NumPy 9.1e-17), kappa_inf=1.55
- ✅ `CT35-expressoes-n3`: erro relativo contra o sistema pretendido=1.2e-16 (Octave 1.2e-16, NumPy 1.2e-16), kappa_inf=1.7
- ✅ `CT35-expressoes-n4`: erro relativo contra o sistema pretendido=1.6e-16 (Octave 1.6e-16, NumPy 2.4e-17), kappa_inf=1.72
- ✅ `CT35-expressoes-n6`: erro relativo contra o sistema pretendido=1.5e-16 (Octave 3.6e-16, NumPy 6.4e-17), kappa_inf=2.54

**Como ler.** Erros de 10⁻¹⁶ mostram que a leitura das expressões não acrescenta erro além do arredondamento inevitável de cada entrada.

**Conclusão.** Todos os casos julgados atendem ao critério.

### G8. Propriedades

Verifica propriedades que valem para qualquer entrada, testadas em centenas de casos aleatórios com semente fixa (reproduzíveis). Pegam erros que exemplos escolhidos à mão não pegariam.

#### CT-25. Escala por 2^k (bit a bit): aprovado (1/1 casos)

**Por que.** Multiplicar uma equação por uma potência de 2 não muda a solução, e em binário essa multiplicação é exata. Como o equilíbrio do pacote também usa potências de 2, a resposta tem de sair idêntica, bit a bit. Isso testa o equilíbrio de forma rigorosa.

**Como foi feito.** 300 sistemas aleatórios; A e b multiplicados por 2ᵏ com k de −100 a 100.

**Critério.** x̂ idêntico bit a bit ao do sistema original.

**Resultados.**

- ✅ `test_properties.lua`: 300 casos com fator 2^k, k em [-100,100], 0 diferencas

**Como ler.** `0 diferencas` é o esperado.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-26. Permutação de linhas: aprovado (1/1 casos)

**Por que.** Trocar a ordem das equações não muda a solução. Com pivotamento, a resposta pode diferir só no arredondamento.

**Como foi feito.** 300 sistemas aleatórios com as linhas de [A | b] permutadas ao acaso.

**Critério.** Diferença ≤ 10·n·κ·u.

**Resultados.**

- ✅ `test_properties.lua`: 300 casos, pior razao diferenca/(10 n kappa u) = 0

**Como ler.** A razão mostrada é a pior diferença dividida pelo limite; 0 quer dizer resposta idêntica.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-27. Iterativo denso ≡ esparso: aprovado (2/2 casos)

**Por que.** Os métodos iterativos guardam a matriz em formato esparso (CSR). A matriz pode ser escrita densa ou como lista de triplas (linha, coluna, valor); as duas formas devem dar exatamente o mesmo resultado.

**Como foi feito.** 50 sistemas aleatórios, cada um pelos quatro métodos iterativos, nas duas formas de entrada. Em `CT-27c`, 240 casos reais (60 sistemas × 4 métodos, com omega automático e fixo e diagonal reordenada) são resolvidos também pelo caminho complexo, que compartilha o controle das iterações (`I.iterate`) com o real.

**Critério.** Código, número de iterações e solução iguais bit a bit (e, em CT-27c, omega e rho).

**Resultados.**

- ✅ `denso x esparso`: 50 casos (Jacobi, GS, SOR, SSOR), 0 diferencas
- ✅ `real x complexo (iterativos)`: 240 casos iterativos reais pelo caminho complexo, 0 diferencas

**Como ler.** `0 diferencas` é o esperado nas duas linhas.

**Conclusão.** Todos os casos julgados atendem ao critério.

### G9. Impacto na compilação

Verifica o que o usuário percebe ao escrever: quanto o pacote acrescenta ao tempo de compilação. O tempo de uma resolução isolada não é avaliado.

#### CT-28. Lista de exercícios (20 sistemas): aprovado (1/1 casos)

**Por que.** Uma lista de exercícios é o uso mais pesado e mais comum para um estudante: muitos sistemas pequenos no mesmo documento.

**Como foi feito.** `validation/tex/lista.tex`: 20 sistemas de ordem 2 a 10, resolvidos por Gauss, LU, Jacobi e Gauss-Seidel e exibidos como vetor. Os quatro documentos de `validation/tex` são compilados com `lualatex` em 15 rodadas intercaladas, depois de uma compilação de aquecimento (para cache de disco e fontes não favorecer ninguém). Compara-se a mediana do tempo de parede com a do documento mínimo sem o pacote.

**Critério.** Acréscimo ≤ 10 %.

> Mediana de 15 compilacoes intercaladas com lualatex, apos aquecimento (tempo de parede), contra o documento minimo sem o pacote.

**Resultados.**

- ✅ `lista`: 20 sistemas (n de 2 a 10), Gauss, LU, Jacobi e GS, com exibição: mediana 1.49 s contra 1.39 s sem o pacote (acrescimo +7.4 %, limite 10 %)

**Como ler.** Acréscimos menores que a variação natural entre compilações do mesmo documento (veja a faixa na tabela de impacto) são imperceptíveis para o usuário. Valores negativos são ruído de medição.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-29. Documento típico (4 sistemas): aprovado (1/1 casos)

**Por que.** Representa um trabalho comum: poucos sistemas pequenos e um resultado reaproveitado.

**Como foi feito.** `validation/tex/com_pacote.tex`: os três sistemas da tabela de correção do artigo e um sistema encadeado. Mesma medição do CT-28.

**Critério.** Acréscimo ≤ 10 %.

> Mediana de 15 compilacoes intercaladas com lualatex, apos aquecimento (tempo de parede), contra o documento minimo sem o pacote.

**Resultados.**

- ✅ `com_pacote`: 4 sistemas (2×2 e 3×3), um encadeado: mediana 1.45 s contra 1.39 s sem o pacote (acrescimo +4.1 %, limite 10 %)

**Como ler.** Veja o CT-28.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-30. Maior sistema previsto (n = 50): aprovado (1/1 casos)

**Por que.** Mostra o custo no limite do uso previsto: n = 50 é o maior sistema que alguém escreveria à mão no documento.

**Como foi feito.** `validation/tex/grande.tex`: um sistema 50×50 de inteiros. Mesma medição do CT-28.

**Critério.** Acréscimo ≤ 10 %.

> Mediana de 15 compilacoes intercaladas com lualatex, apos aquecimento (tempo de parede), contra o documento minimo sem o pacote.

**Resultados.**

- ✅ `grande`: 1 sistema 50×50 (maior previsto): mediana 1.47 s contra 1.39 s sem o pacote (acrescimo +5.4 %, limite 10 %)

**Como ler.** Veja o CT-28.

**Conclusão.** Todos os casos julgados atendem ao critério.

### G10. Classificação, determinante e inversa

Verifica o que o pacote calcula além da solução: a classificação dos sistemas sem solução única, o determinante e a matriz inversa, comparados com valores exatos e com o Octave e o NumPy.

#### CT-31. Classificação pelo posto: aprovado (18/18 casos)

**Por que.** Quando o sistema não tem solução única, o pacote diz se ele é indeterminado (e com quantas variáveis livres) ou impossível. A classificação depende de decidir se um número é zero, o que o arredondamento pode mascarar; por isso ela é exata (Bareiss) com inteiros pequenos e numérica nos demais casos. É preciso conferir as duas.

**Como foi feito.** 18 sistemas singulares construídos com posto conhecido, A = B·C com B de n×r e C de r×n inteiras (n = 3 a 20). Para cada A, um lado direito compatível (b = A·x) e um incompatível (posto de [A|b] = r + 1, verificado em frações). Metade com entradas inteiras e metade com as mesmas entradas divididas por 10, escritas como decimais (0,3; −1,2…): em double o sistema armazenado deixa de ser exatamente singular, e a classificação pretendida só aparece pelo posto numérico. Referências: `rank` do Octave e `matrix_rank` do NumPy (SVD).

**Critério.** Código `singular`, classe, posto de A, posto de [A|b] e número de variáveis livres iguais aos da construção.

**Resultados.**

- ✅ `CT31-inteira-n03-indet`: classe=indeterminado, posto=2/2, livres=1 (exata (Bareiss)); esperado indeterminado, posto 2/2; Octave concorda, NumPy concorda
- ✅ `CT31-inteira-n03-imposs`: classe=impossível, posto=2/3, livres=None (exata (Bareiss)); esperado impossível, posto 2/3; Octave concorda, NumPy concorda
- ✅ `CT31-inteira-n05-indet`: classe=indeterminado, posto=4/4, livres=1 (exata (Bareiss)); esperado indeterminado, posto 4/4; Octave concorda, NumPy concorda
- ✅ `CT31-inteira-n05-imposs`: classe=impossível, posto=4/5, livres=None (exata (Bareiss)); esperado impossível, posto 4/5; Octave concorda, NumPy concorda
- ✅ `CT31-inteira-n08-indet`: classe=indeterminado, posto=5/5, livres=3 (exata (Bareiss)); esperado indeterminado, posto 5/5; Octave concorda, NumPy concorda
- ✅ `CT31-inteira-n08-imposs`: classe=impossível, posto=5/6, livres=None (exata (Bareiss)); esperado impossível, posto 5/6; Octave concorda, NumPy concorda
- ✅ `CT31-inteira-n12-indet`: classe=indeterminado, posto=9/9, livres=3 (numérica); esperado indeterminado, posto 9/9; Octave concorda, NumPy concorda
- ✅ `CT31-inteira-n12-imposs`: classe=impossível, posto=9/10, livres=None (numérica); esperado impossível, posto 9/10; Octave concorda, NumPy concorda
- ✅ `CT31-inteira-n20-indet`: classe=indeterminado, posto=17/17, livres=3 (numérica); esperado indeterminado, posto 17/17; Octave concorda, NumPy concorda
- ✅ `CT31-inteira-n20-imposs`: classe=impossível, posto=17/18, livres=None (numérica); esperado impossível, posto 17/18; Octave concorda, NumPy concorda
- ✅ `CT31-decimal-n03-indet`: classe=indeterminado, posto=2/2, livres=1 (numérica); esperado indeterminado, posto 2/2; Octave concorda, NumPy concorda
- ✅ `CT31-decimal-n03-imposs`: classe=impossível, posto=2/3, livres=None (numérica); esperado impossível, posto 2/3; Octave concorda, NumPy concorda
- ✅ `CT31-decimal-n05-indet`: classe=indeterminado, posto=4/4, livres=1 (numérica); esperado indeterminado, posto 4/4; Octave concorda, NumPy concorda
- ✅ `CT31-decimal-n05-imposs`: classe=impossível, posto=4/5, livres=None (numérica); esperado impossível, posto 4/5; Octave concorda, NumPy concorda
- ✅ `CT31-decimal-n08-indet`: classe=indeterminado, posto=5/5, livres=3 (numérica); esperado indeterminado, posto 5/5; Octave concorda, NumPy concorda
- ✅ `CT31-decimal-n08-imposs`: classe=impossível, posto=5/6, livres=None (numérica); esperado impossível, posto 5/6; Octave concorda, NumPy concorda
- ✅ `CT31-decimal-n12-indet`: classe=indeterminado, posto=9/9, livres=3 (numérica); esperado indeterminado, posto 9/9; Octave concorda, NumPy concorda
- ✅ `CT31-decimal-n12-imposs`: classe=impossível, posto=9/10, livres=None (numérica); esperado impossível, posto 9/10; Octave concorda, NumPy concorda

**Como ler.** Entre parênteses, se a classificação foi exata (Bareiss) ou numérica. Com inteiros e n ≤ 8 ela é exata; acima disso, ou com decimais, numérica. "Octave concorda" quer dizer mesma classe e mesmo posto.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-32. Determinante: aprovado (16/16 casos)

**Por que.** O determinante é calculado pelos pivôs da fatoração (com o sinal das trocas) e, com entradas inteiras, exatamente por Bareiss. É uma grandeza que estudantes conferem à mão.

**Como foi feito.** 10 matrizes inteiras em [−9, 9] (n = 3 a 12) e 6 com decimais de duas casas (n = 5 a 20). O gabarito é o determinante exato, em frações, da matriz armazenada; referências: `det` do Octave e do NumPy.

**Critério.** Código `ok`. Se o pacote declara o valor exato, erro relativo zero; senão, erro relativo ≤ 10·n·κ∞·u ou ≤ 10 × o erro do Octave/NumPy.

**Resultados.**

- ✅ `CT32-inteira-n03-1`: det=-270.0 (exato), erro relativo=0 (Octave 0, NumPy 6.3e-16), kappa_inf=5.91
- ✅ `CT32-inteira-n03-2`: det=444.0 (exato), erro relativo=0 (Octave 0, NumPy 9.0e-16), kappa_inf=10.8
- ✅ `CT32-inteira-n05-1`: det=-141624.0 (exato), erro relativo=0 (Octave 2.1e-16, NumPy 1.0e-15), kappa_inf=7.9
- ✅ `CT32-inteira-n05-2`: det=-55294.0 (exato), erro relativo=0 (Octave 1.3e-16, NumPy 0), kappa_inf=9.69
- ✅ `CT32-inteira-n08-1`: det=395440596.0 (exato), erro relativo=0 (Octave 3.0e-16, NumPy 4.5e-16), kappa_inf=20.9
- ✅ `CT32-inteira-n08-2`: det=-7349947.0 (exato), erro relativo=0 (Octave 1.3e-15, NumPy 2.0e-15), kappa_inf=249
- ✅ `CT32-inteira-n10-1`: det=53705489450.0 (exato), erro relativo=0 (Octave 0, NumPy 4.8e-15), kappa_inf=63.9
- ✅ `CT32-inteira-n10-2`: det=-20430246873.0 (exato), erro relativo=0 (Octave 1.9e-16, NumPy 4.5e-15), kappa_inf=88.3
- ✅ `CT32-inteira-n12-1`: det=4338890026044.0015 (pela LU), erro relativo=3.4e-16 (Octave 3.3e-15, NumPy 1.8e-15), kappa_inf=146
- ✅ `CT32-inteira-n12-2`: det=30501932621.999165 (pela LU), erro relativo=2.7e-14 (Octave 6.3e-14, NumPy 7.6e-14), kappa_inf=7.56e+03
- ✅ `CT32-decimal-n05-1`: det=7681.805447251897 (pela LU), erro relativo=3.5e-17 (Octave 3.5e-17, NumPy 1.2e-15), kappa_inf=43.1
- ✅ `CT32-decimal-n05-2`: det=-20330.536586100807 (pela LU), erro relativo=1.2e-16 (Octave 1.2e-16, NumPy 6.5e-16), kappa_inf=14.1
- ✅ `CT32-decimal-n10-1`: det=-5695207138.250922 (pela LU), erro relativo=1.1e-15 (Octave 1.8e-15, NumPy 4.4e-15), kappa_inf=357
- ✅ `CT32-decimal-n10-2`: det=-1510065321.3937159 (pela LU), erro relativo=9.3e-16 (Octave 8.0e-16, NumPy 1.7e-15), kappa_inf=297
- ✅ `CT32-decimal-n20-1`: det=7.149727367299806e+22 (pela LU), erro relativo=3.3e-15 (Octave 3.7e-16, NumPy 5.0e-15), kappa_inf=583
- ✅ `CT32-decimal-n20-2`: det=-6.354993555817111e+23 (pela LU), erro relativo=7.3e-16 (Octave 9.4e-16, NumPy 7.5e-16), kappa_inf=191

**Como ler.** "exato" indica o caminho de Bareiss; "pela LU", o produto dos pivôs. Com n = 12 os inteiros intermediários passam do limite e o pacote usa a LU.

**Conclusão.** Todos os casos julgados atendem ao critério.

#### CT-33. Matriz inversa: aprovado (11/11 casos)

**Por que.** A inversa é calculada coluna a coluna com a mesma fatoração e o mesmo refinamento dos sistemas. Em matrizes mal condicionadas, é aí que o refinamento com resíduo compensado faz diferença.

**Como foi feito.** 6 matrizes inteiras aleatórias (n = 5, 10, 20), as de Hilbert inteiras com n = 4 a 10 e uma singular. O gabarito é a inversa exata em frações; referências: `inv` do Octave e do NumPy.

**Critério.** Código `ok`, erro relativo (norma do máximo) ≤ 10·n·κ∞·u e C-REF; na singular, código `singular` nas três ferramentas.

**Resultados.**

- ✅ `CT33-aleatoria-n05-1`: erro relativo=0 (Octave 4.0e-14, NumPy 3.5e-15), ‖AX−I‖=1.1e-13, kappa_inf=6.84e+03
- ✅ `CT33-aleatoria-n05-2`: erro relativo=3.0e-16 (Octave 3.0e-16, NumPy 3.0e-16), ‖AX−I‖=3.1e-16, kappa_inf=7.99
- ✅ `CT33-aleatoria-n10-1`: erro relativo=1.2e-15 (Octave 1.4e-15, NumPy 3.0e-16), ‖AX−I‖=3.6e-15, kappa_inf=266
- ✅ `CT33-aleatoria-n10-2`: erro relativo=4.0e-16 (Octave 7.2e-16, NumPy 4.0e-16), ‖AX−I‖=6.1e-16, kappa_inf=53.3
- ✅ `CT33-aleatoria-n20-1`: erro relativo=1.0e-15 (Octave 1.0e-15, NumPy 7.2e-16), ‖AX−I‖=1.3e-15, kappa_inf=153
- ✅ `CT33-aleatoria-n20-2`: erro relativo=7.4e-16 (Octave 7.4e-16, NumPy 5.3e-16), ‖AX−I‖=2.4e-15, kappa_inf=205
- ✅ `CT33-hilbert-04`: erro relativo=0 (Octave 6.3e-14, NumPy 8.6e-14), ‖AX−I‖=3.6e-15, kappa_inf=2.84e+04
- ✅ `CT33-hilbert-06`: erro relativo=0 (Octave 7.0e-12, NumPy 1.0e-10), ‖AX−I‖=2.3e-13, kappa_inf=2.9e7
- ✅ `CT33-hilbert-08`: erro relativo=0 (Octave 5.7e-8, NumPy 2.4e-9), ‖AX−I‖=3.0e-8, kappa_inf=3.4e+10
- ✅ `CT33-hilbert-10`: erro relativo=0 (Octave 8.6e-5, NumPy 2.8e-5), ‖AX−I‖=6.1e-5, kappa_inf=3.5e+13
- ✅ `CT33-singular`: code=singular (pivô numericamente nulo na coluna 2; matriz não invertível (posto 1 < 2)); Octave=singular, NumPy=singular

**Como ler.** ‖AX−I‖ é o resíduo que o pacote publica. Nas de Hilbert, o erro do Octave e do NumPy cresce com κ, e o do pacote fica em zero porque cada coluna é refinada.

**Conclusão.** Todos os casos julgados atendem ao critério.

## Comparação de precisão (G1–G3)

Algarismos corretos = −log₁₀(erro direto relativo) contra a solução exata do sistema armazenado (16 = exato).

| Família | Casos | luanumsolve (mín / mediana) | Octave (mín / mediana) | NumPy (mín / mediana) | LAPACK dgesvx (mín / mediana) |
|---|---|---|---|---|---|
| Aleatória inteira n = 5 | 10 | 14.3 / 15.5 | 13.4 / 15.5 | 12.6 / 15.3 | 12.8 / 15.5 |
| Aleatória inteira n = 10 | 10 | 14.6 / 15.1 | 14.4 / 15.1 | 13.7 / 15.2 | 15.1 / 15.3 |
| Aleatória inteira n = 20 | 10 | 14.0 / 14.8 | 13.6 / 14.6 | 13.8 / 14.7 | 14.1 / 14.8 |
| Aleatória inteira n = 50 | 10 | 14.1 / 14.3 | 13.1 / 14.4 | 12.9 / 14.1 | 13.9 / 14.9 |
| Hilbert n = 2–11 (sem refino) | 10 | 2.1 / 9.0 | 1.4 / 8.8 | 2.2 / 8.8 | 2.2 / 8.8 |
| Hilbert n = 2–11 (refino automático) | 10 | 12.5 / 16.0 | 1.4 / 8.8 | 2.2 / 8.8 | 2.2 / 8.8 |
| Vandermonde n = 4–10 | 7 | 16.0 / 16.0 | 5.1 / 9.8 | 4.6 / 10.0 | 5.9 / 9.5 |
| Escalas extremas | 3 | 15.8 / 16.0 | 15.7 / 16.0 | 15.7 / 16.0 | 15.8 / 16.0 |

Casos em que os códigos diferem (luanumsolve / Octave / SciPy):

- `CT06-linhas`: ok / illcond / illcond
- `CT06-colunas`: ok / illcond / illcond
- `CT08-hilbert-13-auto`: singular / illcond / illcond

## Impacto na compilação (CT-28 a CT-30)

| Documento | Conteúdo | Mediana (s) | Faixa (s) | Acréscimo |
|---|---|---|---|---|
| `minimo.tex` | sem o pacote (referência) | 1.39 | 1.38–1.58 | — |
| `lista.tex` | 20 sistemas (n de 2 a 10), Gauss, LU, Jacobi e GS, com exibição | 1.49 | 1.48–1.72 | +7.4 % |
| `com_pacote.tex` | 4 sistemas (2×2 e 3×3), um encadeado | 1.45 | 1.43–1.53 | +4.1 % |
| `grande.tex` | 1 sistema 50×50 (maior previsto) | 1.47 | 1.44–1.67 | +5.4 % |

Uma compilação de aquecimento e 15 rodadas intercaladas dos 4 documentos com `lualatex` (tempo de parede). O tempo de uma chamada isolada não é métrica do pacote: o que importa para quem escreve é o acréscimo na compilação.

