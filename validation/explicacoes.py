"""Textos explicativos do relatorio de testes (docs/relatorio-testes.md), usados por report.py.

Para cada cenario: por que ele existe, como foi feito, o criterio de aprovacao (e por que esse limite)
e como ler as linhas de resultado. Os numeros de cada execucao vem dos resultados; aqui so ha texto fixo.
Ao mudar um cenario em gen_cases.py, report.py ou docs/plano-testes.md, atualize o texto correspondente.
"""

COMO_LER = """\
### O que se compara

Cada caso é resolvido pelo luanumsolve **pela mesma porta que o documento usa**: o texto da matriz entra
no `luanumsolve_bridge`, que lê, valida, resolve, diagnostica e devolve um resultado com `code`. Não se
chama o solver por dentro, então a leitura do texto, o equilíbrio e o diagnóstico também são testados.

O resultado é comparado com até quatro referências:

| Sigla | Referência | Para que serve |
|---|---|---|
| F | Gabarito exato em frações (`fractions` do Python), calculado por `gen_cases.py` | Diz se o resultado está **certo**. Cada número do texto é convertido no mesmo double que o pacote lê e depois em fração; a eliminação é feita sem nenhum arredondamento. O gabarito é, portanto, a solução exata do sistema que o pacote de fato recebeu. |
| O | GNU Octave 9.4 (`A\\b`, `rcond`, `cond`, `lu`, `fzero`, `roots`, `eig`) | Diz se o pacote está **tão certo quanto** a ferramenta que um estudante usaria para conferir. |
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
"""

GRUPOS = {
    "G1": "Verifica o caso básico: sistemas bem comportados devem sair com precisão de máquina e código `ok`, "
          "em pé de igualdade com Octave e NumPy.",
    "G2": "Verifica as situações em que a eliminação ingênua falha: pivô nulo ou minúsculo, matriz singular, "
          "linhas e colunas em escalas muito diferentes e o pior caso teórico do pivotamento parcial.",
    "G3": "Verifica problemas mal condicionados, em que o erro não vem do método e sim da sensibilidade dos "
          "dados. Aqui o que se testa é se o pacote **avisa** quando a resposta não é confiável e se o "
          "refinamento recupera algarismos.",
    "G4": "Verifica os métodos iterativos (Jacobi, Gauss-Seidel, SOR, SSOR): se param no momento certo, se "
          "detectam divergência e se escolhem bem o ω do SOR.",
    "G5": "Verifica as equações de uma variável: bisseção para raízes reais e Newton para raízes complexas, "
          "incluindo os casos em que devem falhar com mensagem clara.",
    "G6": "Verifica a resolução de sistemas com coeficientes complexos.",
    "G7": "Verifica o que é específico de estar dentro do TeX: reaproveitar resultados no texto e em outros "
          "cálculos, tratar entradas inválidas sem quebrar a compilação e conviver com os pacotes comuns de "
          "um documento em português.",
    "G8": "Verifica propriedades que valem para qualquer entrada, testadas em centenas de casos aleatórios "
          "com semente fixa (reproduzíveis). Pegam erros que exemplos escolhidos à mão não pegariam.",
    "G9": "Verifica o que o usuário percebe ao escrever: quanto o pacote acrescenta ao tempo de compilação. "
          "O tempo de uma resolução isolada não é avaliado.",
    "G10": "Verifica o que o pacote calcula além da solução: a classificação dos sistemas sem solução única, o "
           "determinante e a matriz inversa, comparados com valores exatos e com o Octave e o NumPy.",
}

CENARIOS = {
    "CT-01": dict(
        porque="São os sistemas que aparecem no próprio artigo e os casos-limite mais simples (n = 1, "
               "identidade, triangular). Se algo der errado aqui, nada mais importa.",
        como="Seis sistemas com solução inteira ou racional conhecida: sysAlfa (2×2), sysBeta (3×3), o "
             "circuito de malhas do TCC, um 1×1, a identidade 4×4 e uma triangular superior 4×4. Cada um é "
             "resolvido por Gauss a partir do texto, e η e o erro direto são calculados contra o gabarito "
             "exato.",
        criterio="Código `ok`, C-EST e erro direto ≤ 4u (o resultado tem de ser o double mais próximo da "
                 "solução, ou quase).",
        leitura="`eta` e `erro` iguais a 0 significam resultado exato em double. Valores perto de 10⁻¹⁶ são "
                "o último algarismo arredondado.",
    ),
    "CT-02": dict(
        porque="Seis exemplos não provam nada sobre o caso geral. Sistemas aleatórios de vários tamanhos "
               "mostram que a precisão se mantém até o maior tamanho previsto (n = 50).",
        como="40 sistemas: 10 para cada n = 5, 10, 20 e 50, com entradas inteiras sorteadas em [−9, 9] "
             "(semente fixa), descartando os singulares. A solução x é inteira e b = A·x, então o gabarito "
             "é conhecido. Para cada caso calculam-se η, erro direto, κ₁ exato e o erro do Octave e do "
             "NumPy no mesmo sistema.",
        criterio="Código `ok`, C-EST, C-EXA e C-REF em todos os 40 casos.",
        leitura="Compare a coluna `erro` com `Octave` e `NumPy`: devem ser da mesma ordem. Valores como "
                "10⁻⁴² aparecem quando a solução tem um componente nulo e o refinamento devolve algo como "
                "10⁻⁴¹ em vez de 0 exato; o erro relativo é desprezível. `kappa1` alto (10⁴) explica erros "
                "um pouco maiores no Octave e no NumPy nesses casos.",
    ),
    "CT-03": dict(
        porque="O Gauss do pacote aceita vários lados direitos de uma vez e é implementado como fatoração LU "
               "mais substituições. É preciso garantir que resolver três colunas juntas dá exatamente o "
               "mesmo que resolvê-las uma a uma, e que Gauss e LU não divergem.",
        como="Em `test_properties.lua`: 200 sistemas aleatórios com 3 lados direitos cada, comparados com "
             "três resoluções isoladas e com `lu_factor`/`lu_solve`.",
        criterio="Igualdade bit a bit (diferença zero, não apenas pequena).",
        leitura="`0 diferencas` é o resultado esperado.",
    ),
    "CT-04": dict(
        porque="É o exemplo clássico de por que o pivotamento existe. Com pivô 0 a eliminação ingênua divide "
               "por zero; com pivô 10⁻²⁰ ela não falha, mas devolve uma resposta completamente errada.",
        como="Dois sistemas 2×2: `[[0,1],[1,0]]` e `[[1e-20,1],[1,1]]`. Registra-se a solução, o número de "
             "trocas de linha e, para contraste, o resultado de uma eliminação **sem** pivotamento escrita "
             "na referência em Python.",
        criterio="Código `ok`, erro ≤ u (solução corretamente arredondada) e exatamente 1 troca de linha.",
        leitura="Em `CT04-pivo-1e-20`, `sem pivotamento=['0.0', '1.0']` é a resposta errada da eliminação "
                "ingênua; o pacote devolve (1, 1). O erro 10⁻²⁰ não é erro do pacote: a solução exata do "
                "sistema armazenado é 1 ± 10⁻²⁰, e o double mais próximo é 1.",
    ),
    "CT-05": dict(
        porque="Um sistema sem solução única não pode devolver números. O pacote precisa dizer que é singular "
               "e onde a eliminação parou, para o usuário achar o erro de digitação.",
        como="Uma matriz 2×2 com uma linha múltipla da outra e uma 4×4 de posto 2. Registra-se o código, a "
             "mensagem e o que Octave e SciPy dizem.",
        criterio="Código `singular`, mensagem indicando a coluna, e nenhuma das referências devolvendo `ok`.",
        leitura="A mensagem entre parênteses é a que o usuário vê no documento.",
    ),
    "CT-06": dict(
        porque="Equações escritas em unidades diferentes (por exemplo, uma em metros e outra em nanômetros) "
               "geram linhas e colunas de escalas muito distintas. Isso engana a escolha do pivô e o "
               "diagnóstico. O pacote equilibra a matriz por potências de 2 para evitar o problema.",
        como="Um sistema 3×3 bem comportado (caso base) e duas versões dele: linhas multiplicadas por "
             "10¹⁵⁰, 1 e 10⁻¹⁵⁰; e colunas multiplicadas por 1, 10⁻⁹ e 10⁻¹⁸. A solução das versões "
             "escaladas é conhecida a partir da base.",
        criterio="Código `ok`, C-EST e erro direto ≤ 10⁻¹⁴.",
        leitura="O `rcond` é estimado sobre a matriz equilibrada: no caso das linhas volta a ser o da base; "
                "no das colunas fica em 10⁻⁹, ainda longe do limiar de aviso. Octave e SciPy acertam a solução "
                "mas avisam \"matriz singular\", porque estimam o condicionamento da matriz original; é a "
                "divergência de diagnóstico explicada na seção de comparação.",
    ),
    "CT-07": dict(
        porque="Existe uma matriz (de Wilkinson) em que o pivotamento parcial faz os elementos dobrarem a cada "
               "etapa, crescimento 2ⁿ⁻¹. É o pior caso conhecido do método usado pelo pacote e pelo LAPACK; "
               "o teste documenta que o pacote mede e informa esse crescimento corretamente.",
        como="Matriz de Wilkinson (1 na diagonal, −1 abaixo, 1 na última coluna) com n = 10, 30 e 50, e x "
             "inteiro sorteado. Compara-se o crescimento reportado com 2ⁿ⁻¹ e com o do Octave.",
        criterio="Crescimento igual a 2ⁿ⁻¹ e igual ao do Octave.",
        leitura="O erro é 0 porque as entradas são inteiras e todos os números intermediários cabem "
                "exatamente no double (crescimento < 2⁵³). O caso documenta o comportamento; não é falha.",
    ),
    "CT-08": dict(
        porque="A matriz de Hilbert é o exemplo didático de mau condicionamento: κ cresce cerca de 30 vezes a "
               "cada aumento de n. Serve para testar três coisas ao mesmo tempo: se a estimativa do "
               "condicionamento (`rcond`) acerta, se o pacote avisa quando a resposta deixa de ser confiável "
               "e quanto o refinamento iterativo recupera.",
        como="Hilbert de n = 2 a 13, multiplicada pelo mínimo múltiplo comum dos denominadores para ficar com "
             "entradas inteiras (assim o texto representa a matriz sem arredondamento). Solução x = (1, …, 1). "
             "Cada n é resolvido duas vezes: `refine=off` e `refine=auto`. Registra-se κ₁ exato, rcond·κ₁, "
             "erro direto e código, ao lado do Octave e do NumPy.",
        criterio="C-EXA; rcond·κ₁ entre 0,1 e 10; C-DIAG (`illcond`, ou `ok` com aviso, quando κ₁·u ≥ 0,1); n = 12 `illcond` e n = 13 "
                 "`singular`.",
        leitura="Compare as linhas `-off` com as `-auto`: sem refino o erro cresce com κ, como no Octave; com "
                "refino ele fica em 0 até n = 10. Em n = 11 (κ₁·u = 0,14) o código continua `ok`, mas sai o aviso "
                "de sensibilidade: sem refino restam uns 2 algarismos, com refino 12. O LAPACK e o Octave não "
                "avisam nessa faixa; só a partir de rcond < eps, que aqui acontece em n = 12.",
    ),
    "CT-09": dict(
        porque="A matriz de Vandermonde aparece na interpolação polinomial, um uso comum em trabalhos de "
               "estudantes, e também é mal condicionada.",
        como="Nós 1, 2, …, n para n = 4 a 10, x = (1, …, 1). Mesmo procedimento do CT-08.",
        criterio="C-EXA e C-DIAG.",
        leitura="O pacote chega a erro 0 em todos os casos graças ao refinamento automático; Octave e NumPy "
                "perdem de 5 a 10 algarismos em n = 10.",
    ),
    "CT-10": dict(
        porque="É o caso de um usuário que digita um sistema quase singular: as duas equações são praticamente "
               "a mesma. A pergunta é se o pacote avisa.",
        como="`[[1,1],[1,1+1e-15]]` com b escolhido para dar x = (1, 1) nos números decimais digitados. "
             "Registra-se o código, a solução e o que Octave e SciPy fazem.",
        criterio="C-DIAG, pois κ₁·u ≈ 0,4: código `illcond` ou `singular`, ou `ok` com aviso de sensibilidade.",
        leitura="O pacote devolve (1,2; 0,8) com `ok`. Essa é a solução exata do sistema que o double "
                "consegue guardar (10⁻¹⁵ não é representável em binário), por isso o erro contra o sistema "
                "armazenado é 10⁻¹⁷; mas não é o que o usuário quis dizer. Por isso o pacote emite o aviso "
                "\"sistema sensível\", estimando que arredondamentos nos dados podem mudar a solução em 40 % ou "
                "mais. Octave e SciPy devolvem o mesmo x sem aviso.",
    ),
    "CT-11": dict(
        porque="Verifica se os quatro métodos iterativos convergem no número de iterações que a teoria e uma "
               "implementação independente preveem, isto é, se o critério de parada está certo.",
        como="Sistema tridiagonal (−1, 4, −1) de ordem 20, solução (1, …, 1), tolerância 10⁻¹⁰ no erro "
             "retroativo, x0 = 0. O ω do SOR/SSOR é o ótimo, calculado pela fórmula a partir do raio "
             "espectral exato do Jacobi. As referências em Octave e em Python implementam os mesmos métodos "
             "com o mesmo critério de parada.",
        criterio="Código `ok`; iterações entre a referência e a referência + 3.",
        leitura="Jacobi e SSOR batem exatamente. GS e SOR param uma iteração depois porque o pacote, antes de "
                "declarar convergência, confirma com o resíduo verdadeiro (a janela de até 3 iterações do "
                "critério existe por isso).",
    ),
    "CT-12": dict(
        porque="Um método iterativo que diverge não pode devolver números como se fossem a resposta. Os dois "
               "exemplos de Burden e Faires mostram que não existe método melhor em geral: em um sistema o "
               "Jacobi converge e o Gauss-Seidel diverge; no outro, o contrário.",
        como="As duas matrizes 3×3 do livro, cada uma resolvida por Jacobi e por Gauss-Seidel. O raio "
             "espectral ρ da matriz de iteração é calculado no Octave (`max(abs(eig(G)))`): ρ < 1 converge, "
             "ρ > 1 diverge.",
        criterio="Código `ok` quando ρ < 1 e `diverged` quando ρ > 1.",
        leitura="`rho(G)` é o valor do Octave; o código do pacote deve concordar com ele em cada linha.",
    ),
    "CT-13": dict(
        porque="O SOR depende de um parâmetro ω; mal escolhido, pode ser muito mais lento que o Gauss-Seidel. "
               "O pacote oferece `omega=auto`, que estima ω a partir do raio espectral. O teste verifica a "
               "estimativa num problema em que o ω ótimo é conhecido por fórmula.",
        como="Equação de Poisson 1D (tridiagonal 2, −1) com n = 20 e 50. Resolve-se uma vez com `omega=auto` "
             "e outra com o ω ótimo teórico 2/(1 + sen(π/(n+1))); as referências usam o ω ótimo.",
        criterio="|ω_auto − ω_ótimo| ≤ 0,01 e iterações com ω automático ≤ 1,2 × as do ω ótimo.",
        leitura="Os dois ω coincidem em cinco casas e o número de iterações é o mesmo.",
    ),
    "CT-14": dict(
        porque="Cada forma de parar sem sucesso precisa de um código próprio, para o documento mostrar uma "
               "mensagem útil em vez de números sem sentido.",
        como="Um caso para cada situação: limite de 5 iterações; tolerância 10⁻³⁰ (inatingível em double, o "
             "pacote a ajusta para 4u); diagonal nula que se resolve trocando linhas; coluna inteira nula; "
             "ω = 2,5 (fora do intervalo permitido); chute inicial com tamanho errado.",
        criterio="C-COD: o código exato esperado em cada caso.",
        leitura="Depois do código está a mensagem que o usuário vê.",
    ),
    "CT-15": dict(
        porque="Verifica a bisseção, o método de raiz real do pacote: se acha a raiz com a tolerância pedida e "
               "se gasta o número de iterações que a teoria prevê.",
        como="Três equações com tolerância 10⁻¹²: x² − 2 em [1, 2], cos x − x em [0, 1] e eˣ − 3x em [0, 1]. "
             "A raiz de referência tem 50 dígitos (Newton em `Decimal` no gerador). Compara-se com `bisect` e "
             "`brentq` do SciPy e `fzero` do Octave.",
        criterio="|x̂ − x*| ≤ 2·tol·max(1, |x*|) e iterações = ⌈log₂((b − a)/tol)⌉ ± 2.",
        leitura="`teorico` é a contagem prevista. `brentq` e `fzero` usam métodos mais rápidos e aparecem só "
                "como referência de valor.",
    ),
    "CT-16": dict(
        porque="Verifica o Newton complexo, que acha raízes fora da reta real, inclusive cada uma das três "
               "raízes cúbicas da unidade conforme o ponto de partida.",
        como="z² + 1 a partir de 1 + i, e z³ − 1 a partir de 1,2, −1 + i e −1 − i. Compara-se com a raiz "
             "exata e com `roots` do Octave e do NumPy.",
        criterio="Código `ok`, erro ≤ tol·(1 + |z*|) e distância às raízes de `roots` ≤ 10⁻¹².",
        leitura="Cada ponto de partida deve levar a uma raiz diferente. A ordem de convergência não é medida "
                "porque o pacote não guarda o histórico das iterações.",
    ),
    "CT-17": dict(
        porque="Os métodos de equação podem falhar de vários modos. O usuário precisa de uma mensagem que diga "
               "o que mudar (outro intervalo, outro chute), e nunca de uma \"raiz\" falsa.",
        como="Cinco casos: x² + 1 sem troca de sinal no intervalo; 1/(x − 0,3), cujo polo engana a bisseção; "
             "derivada nula no ponto inicial; o ciclo 0 → 1 → 0 do Newton em z³ − 2z + 2; e eˣ, que não tem "
             "raiz.",
        criterio="C-COD; se algum caso der `ok`, a raiz devolvida tem de ser verdadeira. No eˣ, com limite "
                 "alto (5000 iterações), o Newton chega a z ≈ −746, onde eˣ arredonda para 0 (underflow); o "
                 "pacote tem de reconhecer o platô e devolver `diverged`, e não uma raiz falsa.",
        leitura="Depois do código está a mensagem que o usuário vê.",
    ),
    "CT-18": dict(
        porque="Sistemas complexos aparecem em circuitos de corrente alternada. O caminho complexo tem o mesmo "
               "diagnóstico do real (equilíbrio, `rcond`, refinamento, `illcond`, aviso), e isso precisa de "
               "verificação própria, inclusive em matrizes mal condicionadas.",
        como="Bem condicionados: um 2×2 e um 4×4 com solução inteira gaussiana (gabarito em racionais gaussianos) "
             "e um 2×2 com `exp(i*pi/3)`, comparado com o NumPy. Mal condicionados (40 casos): Hilbert complexa "
             "1/((j+k−1) + i(j−k)), hermitiana definida positiva, n = 2 a 16, por LU e por Cholesky; "
             "Vandermonde com nós k + i, n = 4 a 12; e o quase singular [[1, i], [i, −1+10⁻¹⁵]]. O gabarito é a "
             "solução exata do sistema guardado em double, com κ₁ exato da matriz e da matriz equilibrada "
             "(D_rAD_c, ou D⁻¹AD⁻¹ no Cholesky), que é a que o pacote fatora e a que o `rcond` se refere.",
        criterio="Bem condicionados: `ok`, erro ≤ 100·n·u e diferença para Octave e NumPy ≤ 10⁻¹³. Mal "
                 "condicionados: os critérios do CT-08 com κ₁ da matriz equilibrada (código esperado, C-DIAG, "
                 "C-EXA, rcond·κ₁ em [0,1; 10]) e C-REF contra Octave e NumPy.",
        leitura="Sem equilíbrio o `rcond` bate com 1/κ₁ exato; com equilíbrio, bate com 1/κ₁ da matriz "
                "equilibrada (razão entre 0,9 e 1,3). Na Vandermonde complexa n = 12, κ₁ ≈ 1,8·10¹⁶, mas a matriz "
                "equilibrada tem κ₁ ≈ 7,5·10¹³: o pacote resolve com erro ~10⁻³⁴, enquanto Octave e NumPy "
                "dão `illcond` com erro ~10⁻¹. Na Hilbert complexa n = 13, Octave e NumPy devolvem `ok` "
                "sem aviso com erro ~10⁻², e o pacote dá erro ~10⁻¹⁰ com aviso de sensibilidade.",
    ),
    "CT-19": dict(
        porque="Um sistema real resolvido pelo caminho complexo deve dar a mesma resposta do caminho real e "
               "partes imaginárias nulas; senão o usuário veria um \"+0,000…i\" espúrio.",
        como="Um sistema real resolvido pelo comando de sistemas complexos, comparado com o gabarito exato. "
             "Em `test_properties.lua`, 120 sistemas reais (aleatórios e de Hilbert, com refinamento acionado) "
             "são resolvidos pelos dois caminhos e comparados bit a bit: solução, rcond, crescimento, trocas "
             "e passos de refinamento.",
        criterio="Igual à solução real e todas as partes imaginárias nulas.",
        leitura="—",
    ),
    "CT-20": dict(
        porque="Para encadear cálculos, o pacote publica cada valor como texto (`%.17g`) e o lê de volta em "
               "outro cálculo. Se essa ida e volta perder um bit, o encadeamento acumula erro.",
        como="Em `test_properties.lua`: 10⁴ doubles aleatórios de 10⁻³²⁰ a 10³⁰⁰, mais subnormais e os "
             "extremos ±máx, escritos com `%.17g` e relidos pelo mesmo leitor que lê a matriz.",
        criterio="100 % dos valores relidos iguais ao original.",
        leitura="`0 sem ida e volta exata` é o esperado.",
    ),
    "CT-21": dict(
        porque="É a função que diferencia o pacote de calcular fora e colar: usar uma solução como dado de "
               "outro sistema, de `\\fpeval` ou de uma macro do usuário, sempre sincronizado com o texto.",
        como="`test_chaining.tex` compila um documento com cadeias reais: o valor cru de uma solução "
             "(`0.80000000000000004`, os 17 algarismos); essa solução usada como coeficiente de outro "
             "sistema, cuja resposta exata é 5; o mesmo valor dentro de `\\fpeval`; uma macro do usuário "
             "(`\\edef`) guardando a solução e alimentando uma equação; e um complexo encadeado em outro "
             "sistema complexo. Cada verificação compara o valor expandido com o esperado e registra no log.",
        criterio="Log com `0 falhas`.",
        leitura="A linha mostra quantas verificações passaram.",
    ),
    "CT-22": dict(
        porque="Se um cálculo de origem falhou ou mudou de tamanho, quem depende dele não pode usar um valor "
               "velho em silêncio.",
        como="Em `test_chaining.tex`: um sistema singular usado como origem (no texto e como coeficiente), "
             "um sistema republicado com menos componentes e depois citado pelo componente que sumiu, e um "
             "índice não numérico (`\\calcSolutionValue{m}{abc}`). `test_bridge.lua` verifica a mesma detecção "
             "pela API Lua, sem passar pelo TeX.",
        criterio="No texto aparece N/D; como entrada de outro cálculo, código `input` com mensagem citando a "
                 "origem.",
        leitura="—",
    ),
    "CT-23": dict(
        porque="Estudantes erram digitação. A compilação não pode parar com um erro de Lua incompreensível; "
               "a mensagem deve dizer em que linha e coluna está o problema.",
        como="Oito entradas inválidas: `;;`, linha curta, campo `abc`, matriz não quadrada, vírgula decimal "
             "(`2,5`), hexadecimal, NaN e lado direito curto.",
        criterio="Código `dimension` (tamanho) ou `input` (conteúdo), mensagem com a posição ou a contagem e "
                 "nunca \"Erro interno\".",
        leitura="Cada linha mostra a entrada, o código e a mensagem. A vírgula decimal `2,5` é lida como dois "
                "números, e a mensagem de tamanho denuncia o engano.",
    ),
    "CT-24": dict(
        porque="Um documento brasileiro típico usa babel brazilian (que torna as aspas \" um caractere "
               "ativo), hyperref e siunitx. Esses pacotes costumam quebrar macros que leem argumentos.",
        como="`test_ambiente.tex` carrega os três pacotes, resolve sistemas antes e depois de texto com "
             "aspas, usa `\\calcSolutionValue` dentro de `\\num` do siunitx e de um título de seção com hyperref, e "
             "encadeia uma equação.",
        criterio="Compila e registra `0 falhas`.",
        leitura="—",
    ),
    "CT-25": dict(
        porque="Multiplicar uma equação por uma potência de 2 não muda a solução, e em binário essa "
               "multiplicação é exata. Como o equilíbrio do pacote também usa potências de 2, a resposta "
               "tem de sair idêntica, bit a bit. Isso testa o equilíbrio de forma rigorosa.",
        como="300 sistemas aleatórios; A e b multiplicados por 2ᵏ com k de −100 a 100.",
        criterio="x̂ idêntico bit a bit ao do sistema original.",
        leitura="`0 diferencas` é o esperado.",
    ),
    "CT-26": dict(
        porque="Trocar a ordem das equações não muda a solução. Com pivotamento, a resposta pode diferir só no "
               "arredondamento.",
        como="300 sistemas aleatórios com as linhas de [A | b] permutadas ao acaso.",
        criterio="Diferença ≤ 10·n·κ·u.",
        leitura="A razão mostrada é a pior diferença dividida pelo limite; 0 quer dizer resposta idêntica.",
    ),
    "CT-27": dict(
        porque="Os métodos iterativos guardam a matriz em formato esparso (CSR). A matriz pode ser escrita "
               "densa ou como lista de triplas (linha, coluna, valor); as duas formas devem dar exatamente o "
               "mesmo resultado.",
        como="50 sistemas aleatórios, cada um pelos quatro métodos iterativos, nas duas formas de entrada. "
             "Em `CT-27c`, 240 casos reais (60 sistemas × 4 métodos, com omega automático e fixo e diagonal "
             "reordenada) são resolvidos também pelo caminho complexo, que compartilha o controle das "
             "iterações (`I.iterate`) com o real.",
        criterio="Código, número de iterações e solução iguais bit a bit (e, em CT-27c, omega e rho).",
        leitura="`0 diferencas` é o esperado nas duas linhas.",
    ),
    "CT-28": dict(
        porque="Uma lista de exercícios é o uso mais pesado e mais comum para um estudante: muitos sistemas "
               "pequenos no mesmo documento.",
        como="`validation/tex/lista.tex`: 20 sistemas de ordem 2 a 10, resolvidos por Gauss, LU, Jacobi e "
             "Gauss-Seidel e exibidos como vetor. Os quatro documentos de `validation/tex` são compilados com "
             "`lualatex` em 15 rodadas intercaladas, depois de uma compilação de aquecimento (para cache de "
             "disco e fontes não favorecer ninguém). Compara-se a mediana do tempo de parede com a do "
             "documento mínimo sem o pacote.",
        criterio="Acréscimo ≤ 10 %.",
        leitura="Acréscimos menores que a variação natural entre compilações do mesmo documento (veja a "
                "faixa na tabela de impacto) são imperceptíveis para o usuário. Valores negativos são ruído "
                "de medição.",
    ),
    "CT-29": dict(
        porque="Representa um trabalho comum: poucos sistemas pequenos e um resultado reaproveitado.",
        como="`validation/tex/com_pacote.tex`: os três sistemas da tabela de correção do artigo e um sistema "
             "encadeado. Mesma medição do CT-28.",
        criterio="Acréscimo ≤ 10 %.",
        leitura="Veja o CT-28.",
    ),
    "CT-30": dict(
        porque="Mostra o custo no limite do uso previsto: n = 50 é o maior sistema que alguém escreveria à "
               "mão no documento.",
        como="`validation/tex/grande.tex`: um sistema 50×50 de inteiros. Mesma medição do CT-28.",
        criterio="Acréscimo ≤ 10 %.",
        leitura="Veja o CT-28.",
    ),
    "CT-31": dict(
        porque="Quando o sistema não tem solução única, o pacote diz se ele é indeterminado (e com quantas "
               "variáveis livres) ou impossível. A classificação depende de decidir se um número é zero, o que o "
               "arredondamento pode mascarar; por isso ela é exata (Bareiss) com inteiros pequenos e numérica nos "
               "demais casos. É preciso conferir as duas.",
        como="18 sistemas singulares construídos com posto conhecido, A = B·C com B de n×r e C de r×n inteiras "
             "(n = 3 a 20). Para cada A, um lado direito compatível (b = A·x) e um incompatível (posto de [A|b] = "
             "r + 1, verificado em frações). Metade com entradas inteiras e metade com as mesmas entradas "
             "divididas por 10, escritas como decimais (0,3; −1,2…): em double o sistema armazenado deixa de ser "
             "exatamente singular, e a classificação pretendida só aparece pelo posto numérico. Referências: "
             "`rank` do Octave e `matrix_rank` do NumPy (SVD).",
        criterio="Código `singular`, classe, posto de A, posto de [A|b] e número de variáveis livres iguais aos da "
                 "construção.",
        leitura="Entre parênteses, se a classificação foi exata (Bareiss) ou numérica. Com inteiros e n ≤ 8 ela é "
                "exata; acima disso, ou com decimais, numérica. \"Octave concorda\" quer dizer mesma classe e mesmo "
                "posto.",
    ),
    "CT-32": dict(
        porque="O determinante é calculado pelos pivôs da fatoração (com o sinal das trocas) e, com entradas "
               "inteiras, exatamente por Bareiss. É uma grandeza que estudantes conferem à mão.",
        como="10 matrizes inteiras em [−9, 9] (n = 3 a 12) e 6 com decimais de duas casas (n = 5 a 20). O gabarito "
             "é o determinante exato, em frações, da matriz armazenada; referências: `det` do Octave e do NumPy.",
        criterio="Código `ok`. Se o pacote declara o valor exato, erro relativo zero; senão, erro relativo ≤ "
                 "10·n·κ∞·u ou ≤ 10 × o erro do Octave/NumPy.",
        leitura="\"exato\" indica o caminho de Bareiss; \"pela LU\", o produto dos pivôs. Com n = 12 os inteiros "
                "intermediários passam do limite e o pacote usa a LU.",
    ),
    "CT-33": dict(
        porque="A inversa é calculada coluna a coluna com a mesma fatoração e o mesmo refinamento dos sistemas. Em "
               "matrizes mal condicionadas, é aí que o refinamento com resíduo compensado faz diferença.",
        como="6 matrizes inteiras aleatórias (n = 5, 10, 20), as de Hilbert inteiras com n = 4 a 10 e uma "
             "singular. O gabarito é a inversa exata em frações; referências: `inv` do Octave e do NumPy.",
        criterio="Código `ok`, erro relativo (norma do máximo) ≤ 10·n·κ∞·u e C-REF; na singular, código `singular` "
                 "nas três ferramentas.",
        leitura="‖AX−I‖ é o resíduo que o pacote publica. Nas de Hilbert, o erro do Octave e do NumPy cresce com κ, "
                "e o do pacote fica em zero porque cada coluna é refinada.",
    ),
    "CT-34": dict(
        porque="A fatoração de Cholesky substitui a LU em matrizes simétricas definidas positivas e serve de teste "
               "para essa propriedade. Os complexos já eram validados no CT-18; aqui entra o caminho real.",
        como="6 matrizes BᵀB + nI (n = 5, 10, 20), as de Hilbert inteiras com n = 4 a 12 e três que não são SPD "
             "(indefinida, não simétrica e semidefinida). Referências: `chol` do Octave e `cho_solve` do SciPy.",
        criterio="Nas SPD: código `ok` (ou `illcond` na Hilbert 12), C-EST, C-EXA e C-REF. Nas demais: `notspd` "
                 "nas três ferramentas.",
        leitura="A Hilbert 12 recebe `illcond`, mas com o refinamento o erro fica em 10⁻⁸, enquanto o Octave e o "
                "SciPy erram já no primeiro algarismo.",
    ),
    "CT-35": dict(
        porque="As matrizes reais aceitam frações e expressões (1/3, sqrt(2), pi/4). O gabarito aqui é o sistema que "
               "o usuário quis escrever, não o arredondado: mede o efeito de converter cada entrada em double.",
        como="3 sistemas só com frações (n = 3, 5, 8) e 3 com frações, raízes, π, cos e exp (n = 3, 4, 6). A "
             "solução pretendida é calculada com 60 algarismos (Decimal). O Octave e o NumPy avaliam as mesmas "
             "expressões em double e resolvem o sistema.",
        criterio="Código `ok`, erro relativo ≤ 10·n·κ∞·u contra a solução pretendida e C-REF.",
        leitura="Erros de 10⁻¹⁶ mostram que a leitura das expressões não acrescenta erro além do arredondamento "
                "inevitável de cada entrada.",
    ),
    "CT-36": dict(
        porque="Sem a chave `derivative`, o Newton calcula a derivada por números duais. É preciso conferir que a "
               "derivada automática leva à mesma raiz, no mesmo número de iterações, que a derivada escrita à mão.",
        como="6 equações (polinômios, exponencial, z·e^z = 1, cos z = z e sin z = 2), cada uma resolvida duas "
             "vezes: com a derivada automática e com a derivada informada. As raízes de referência são "
             "analíticas ou calculadas com 50 algarismos; nos polinômios, também por `roots`.",
        criterio="Código `ok` nas duas, erro ≤ tol·(1 + |z*|), diferença de no máximo uma iteração e as duas raízes "
                 "iguais a 10⁻¹⁴.",
        leitura="Iterações iguais e diferença zero mostram que a derivada automática coincide com a escrita à mão "
                "até o último bit nesses casos.",
    ),
    "CT-37": dict(
        porque="Na análise de circuitos de corrente alternada, os valores são escritos como fasores (10∠30). A "
               "leitura da forma polar e a solução do sistema precisam concordar com o valor exato.",
        como="7 leituras isoladas (r∠θ, cis e exp(i·θ)) em sistemas 1×1, um circuito de duas malhas e um 3×3 que "
             "mistura formas retangular e polar. O valor exato é calculado com 60 algarismos; o Octave e o NumPy "
             "recebem as mesmas grandezas como r·exp(iθ).",
        criterio="Leituras: erro relativo ≤ 4u. Sistemas: erro ≤ 10³·n·u ou ≤ 10 × o do Octave/NumPy.",
        leitura="Erros de 10⁻¹⁶ correspondem ao arredondamento de cos e sin; as três ferramentas ficam no mesmo "
                "nível.",
    ),
}


# ------------------------------------------------------------------ trechos de codigo (relatorio em PDF)
# Cada trecho: (arquivo, regex da primeira linha, fim, legenda). O fim e a regex da linha que encerra o
# trecho (exclusiva), um numero maximo de linhas ou None (ate o fim do arquivo). report_pdf.py extrai os trechos na hora, entao mostram o codigo
# realmente executado. Um trecho repetido em outro cenario aparece so uma vez (com referencia).
PY_NEXT = r"^(def |class |# -{10})"
LUA_NEXT_CT = r"^-- CT-|^print\("

TRECHOS_EXECUCAO = [
    ("validation/run_all.sh", r"^#!/bin/sh", None,
     "Orquestração da validação completa (`sh validation/run_all.sh`)."),
    ("run_tests.sh", r"^#!/bin/sh", None,
     "Suíte de testes do pacote (`sh run_tests.sh`), etapa 5 do `run_all.sh`."),
    ("validation/gen_cases.py", r"^def lu_exact\(A\)", r"^# -+ formatacao",
     "Gabarito exato: eliminação em frações, inversa exata e κ₁/κ∞ (`gen_cases.py`)."),
    ("validation/run_luanumsolve.lua", r"^-+ execucao dos casos", r"^-+ saida",
     "Execução de cada caso pelo luanumsolve, pela mesma API que o documento usa (`run_luanumsolve.lua`)."),
    ("validation/ref_octave.m", r"^  switch c.kind", r"^    case 'iterative'",
     "Referência Octave para sistemas lineares: `A\\b`, `rcond`, `cond` e `lu` (`ref_octave.m`)."),
    ("validation/ref_python.py", r"^def run_linear\(c\)", PY_NEXT,
     "Referência NumPy/SciPy/LAPACK para sistemas lineares: `solve`, `dgecon`, `dgesvx` (`ref_python.py`)."),
    ("validation/report.py", r"^def linear_metrics\(c, x\)", r"^# -+ formatacao",
     "Métricas η e erro direto calculadas em frações contra o gabarito (`report.py`)."),
]

TRECHOS = {
    "CT-01": [("validation/gen_cases.py", r"^def g1\(\)", PY_NEXT, "Geração dos casos do G1 (CT-01 e CT-02)."),
              ("validation/report.py", r"^def ct01\(\)", PY_NEXT, "Veredito do CT-01.")],
    "CT-02": [("validation/gen_cases.py", r"^def g1\(\)", PY_NEXT, ""),
              ("validation/report.py", r"^def c_exa\(", PY_NEXT, "Critério C-EXA."),
              ("validation/report.py", r"^def ct02\(\)", PY_NEXT, "Veredito do CT-02 (C-EST, C-EXA, C-REF).")],
    "CT-03": [("tests/unit/test_properties.lua", r"^-- CT-03", LUA_NEXT_CT, "Teste de propriedade CT-03.")],
    "CT-04": [("validation/gen_cases.py", r"^def g2\(\)", PY_NEXT, "Geração dos casos do G2 (CT-04 a CT-07)."),
              ("validation/ref_python.py", r"^def naive_gauss\(A, b\)", PY_NEXT,
               "Eliminação sem pivotamento, usada só para contraste."),
              ("validation/report.py", r"^def ct04\(\)", PY_NEXT, "Veredito do CT-04.")],
    "CT-05": [("validation/gen_cases.py", r"^def g2\(\)", PY_NEXT, ""),
              ("validation/report.py", r"^def ct05\(\)", PY_NEXT, "Veredito do CT-05.")],
    "CT-06": [("validation/gen_cases.py", r"^def g2\(\)", PY_NEXT, ""),
              ("validation/report.py", r"^def ct06\(\)", PY_NEXT, "Veredito do CT-06.")],
    "CT-07": [("validation/gen_cases.py", r"^def g2\(\)", PY_NEXT, ""),
              ("validation/report.py", r"^def ct07\(\)", PY_NEXT, "Veredito do CT-07.")],
    "CT-08": [("validation/gen_cases.py", r"^def hilbert_int\(n\)", r"^# -+ G4",
               "Geração dos casos do G3: Hilbert inteira, Vandermonde e quase singular (CT-08 a CT-10)."),
              ("validation/report.py", r"^def rcond_quality\(", PY_NEXT, "Qualidade do rcond."),
              ("validation/report.py", r"^def ct08_09\(ct\)", PY_NEXT,
               "Veredito do CT-08 e do CT-09 (C-EXA, C-DIAG).")],
    "CT-09": [("validation/gen_cases.py", r"^def hilbert_int\(n\)", r"^# -+ G4", ""),
              ("validation/report.py", r"^def ct08_09\(ct\)", PY_NEXT, "")],
    "CT-10": [("validation/gen_cases.py", r"^def hilbert_int\(n\)", r"^# -+ G4", ""),
              ("validation/report.py", r"^def ct10\(\)", PY_NEXT, "Veredito do CT-10.")],
    "CT-11": [("validation/gen_cases.py", r"^def tridiag\(", r"^# -+ G5",
               "Geração dos casos do G4 (CT-11 a CT-14)."),
              ("validation/ref_python.py", r"^def iterate\(", PY_NEXT,
               "Implementação de referência dos métodos iterativos em Python, com o mesmo critério de parada."),
              ("validation/ref_octave.m", r"^function \[code, k, x\] = iterate", r"^function rho = spectral",
               "A mesma referência em Octave."),
              ("validation/report.py", r"^def ct11\(\)", PY_NEXT, "Veredito do CT-11.")],
    "CT-12": [("validation/ref_octave.m", r"^function rho = spectral", r"^% -{10}",
               "Raio espectral da matriz de iteração no Octave (`eig`)."),
              ("validation/report.py", r"^def ct12\(\)", PY_NEXT, "Veredito do CT-12.")],
    "CT-13": [("validation/gen_cases.py", r"^def tridiag\(", r"^# -+ G5", ""),
              ("validation/report.py", r"^def ct13\(\)", PY_NEXT, "Veredito do CT-13.")],
    "CT-14": [("validation/gen_cases.py", r"^def tridiag\(", r"^# -+ G5", ""),
              ("validation/report.py", r"^def simple_codes\(ct\)", PY_NEXT, "Veredito por código (C-COD).")],
    "CT-15": [("validation/gen_cases.py", r"^def dnewton\(", r"^# -+ G6",
               "Geração dos casos do G5, com raízes de referência em 50 dígitos (CT-15 a CT-17)."),
              ("validation/ref_python.py", r"^def run_bisection\(c\)", PY_NEXT,
               "Referência SciPy: `bisect`, `brentq` e mpmath."),
              ("validation/report.py", r"^def ct15\(\)", PY_NEXT, "Veredito do CT-15.")],
    "CT-16": [("validation/gen_cases.py", r"^def dnewton\(", r"^# -+ G6", ""),
              ("validation/report.py", r"^def ct16\(\)", PY_NEXT, "Veredito do CT-16.")],
    "CT-17": [("validation/gen_cases.py", r"^def dnewton\(", r"^# -+ G6", ""),
              ("validation/report.py", r"^def ct17\(\)", PY_NEXT, "Veredito do CT-17.")],
    "CT-18": [("validation/gen_cases.py", r"^class GQ:", r"^# -+ G10",
               "Gabarito exato em racionais gaussianos e geração dos casos do G6, incluindo os mal condicionados "
               "(κ₁ da matriz equilibrada)."),
              ("validation/report.py", r"^def cerr\(", r"^def ct18_19\(ct\)",
               "Métricas e critérios dos complexos mal condicionados."),
              ("validation/report.py", r"^def ct18_19\(ct\)", PY_NEXT, "Veredito do CT-18 e do CT-19.")],
    "CT-19": [("tests/unit/test_properties.lua", r"^-- CT-19", LUA_NEXT_CT, "Propriedade CT-19 (bit a bit)."),
              ("validation/gen_cases.py", r"^class GQ:", r"^# -+ G10", ""),
              ("validation/report.py", r"^def ct18_19\(ct\)", PY_NEXT, "")],
    "CT-20": [("tests/unit/test_properties.lua", r"^-- CT-20", LUA_NEXT_CT, "Teste de propriedade CT-20.")],
    "CT-21": [("tests/tex/test_chaining.tex", r"^\\begin\{document\}", None,
               "Documento de teste do encadeamento (CT-21 e CT-22).")],
    "CT-22": [("tests/tex/test_chaining.tex", r"^\\begin\{document\}", None, "")],
    "CT-23": [("validation/gen_cases.py", r"^def g7\(\)", PY_NEXT, "Casos de entrada inválida."),
              ("validation/report.py", r"^def ct23\(\)", PY_NEXT, "Veredito do CT-23.")],
    "CT-24": [("tests/tex/test_ambiente.tex", r"^%", None, "Documento de teste com babel, hyperref e siunitx.")],
    "CT-25": [("tests/unit/test_properties.lua", r"^-- CT-25", LUA_NEXT_CT, "Teste de propriedade CT-25.")],
    "CT-26": [("tests/unit/test_properties.lua", r"^-- CT-26", LUA_NEXT_CT, "Teste de propriedade CT-26.")],
    "CT-27": [("tests/unit/test_properties.lua", r"^-- CT-27:", LUA_NEXT_CT, "Teste de propriedade CT-27."),
              ("tests/unit/test_properties.lua", r"^-- CT-27 \(complexo\)", LUA_NEXT_CT, "Propriedade CT-27c.")],
    "CT-28": [("validation/run_all.sh", r"^if \[ \"\$SKIP_COMPILE\"", r"^fi$",
               "Medição do impacto na compilação (etapa 6 do `run_all.sh`)."),
              ("validation/tex/lista.tex", r"^%", r"^\\solveSystem\[[^]]*\]\{e3\}",
               "Início de `lista.tex` (20 sistemas no total)."),
              ("validation/report.py", r"^COMPILE_DOCS = ", r"^# -{10}", "Veredito do G9.")],
    "CT-29": [("validation/tex/com_pacote.tex", r"^%", None, "Documento típico."),
              ("validation/tex/minimo.tex", r"^%", None, "Documento de referência, sem o pacote.")],
    "CT-30": [("validation/tex/grande.tex", r"^%", 11,
               "Início de `grande.tex` (a matriz continua por 50 linhas).")],
    "CT-31": [("validation/gen_cases.py", r"^def ct31\(\)", PY_NEXT, "Sistemas singulares com posto conhecido."),
              ("validation/ref_python.py", r"^def run_classify\(c\)", PY_NEXT, "Referência: posto por SVD."),
              ("validation/report.py", r"^def ct31\(\)", PY_NEXT, "Veredito do CT-31.")],
    "CT-32": [("validation/gen_cases.py", r"^def det_exact\(A\)", PY_NEXT, "Determinante exato em frações."),
              ("validation/gen_cases.py", r"^def ct32\(\)", PY_NEXT, "Casos do CT-32."),
              ("validation/report.py", r"^def ct32\(\)", PY_NEXT, "Veredito do CT-32.")],
    "CT-33": [("validation/gen_cases.py", r"^def ct33\(\)", PY_NEXT, "Casos do CT-33 e inversa exata."),
              ("validation/report.py", r"^def ct33\(\)", PY_NEXT, "Veredito do CT-33.")],
    "CT-34": [("validation/gen_cases.py", r"^def ct34\(\)", PY_NEXT, "Casos do CT-34."),
              ("validation/ref_python.py", r"^def run_cholesky\(A, b\)", PY_NEXT, "Referência SciPy (cho_solve)."),
              ("validation/report.py", r"^def ct34\(\)", PY_NEXT, "Veredito do CT-34.")],
    "CT-35": [("validation/gen_cases.py", r"^EXPR_TOKENS = ", r"^def ct36\(\)",
               "Entradas por expressão e solução pretendida com 60 algarismos."),
              ("validation/report.py", r"^def ct35\(\)", PY_NEXT, "Veredito do CT-35.")],
    "CT-36": [("validation/gen_cases.py", r"^def ct36\(\)", PY_NEXT, "Pares derivada automática × informada."),
              ("validation/report.py", r"^def ct36\(\)", PY_NEXT, "Veredito do CT-36.")],
    "CT-37": [("validation/gen_cases.py", r"^def ct37\(\)", PY_NEXT, "Leituras polares e circuito CA."),
              ("validation/report.py", r"^def ct37\(\)", PY_NEXT, "Veredito do CT-37.")],
}
