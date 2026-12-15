# Histórico de alterações

O formato segue [Keep a Changelog](https://keepachangelog.com/pt-BR/1.1.0/) e o projeto usa
[versionamento semântico](https://semver.org/lang/pt-BR/).

## [1.0.1] - 2026-12-15

Sem mudança nos comandos, nos cálculos nem nos resultados: a validação da versão 1.0 vale para esta.

- Nome completo da autora (Brenda Barbosa de Oliveira) na licença, no manual, no README e nos cabeçalhos dos arquivos.
- `tests/tex/test_artigo.tex` confere também as listagens do circuito de corrente alternada e do sistema massa-mola do artigo do TCC.
- `validation/article_data.py` gera os dados dos gráficos do artigo; `docs/tcc/README.md` segue a numeração da versão
  revisada.

## [1.0] - 2026-11-30

Primeira versão publicada.

### Interface
- Cinco comandos resolvem e calculam, com as escolhas em chave=valor: `\solveSystem`, `\prepareSystem`,
  `\solvePreparedSystem`, `\computeInverse` e `\solveEquation` (`method`, `reference`, `field`,
  `format`, `size`, `interval`, `start`, `derivative`, além das opções gerais). Toda chave vale na carga
  do pacote, em `\luanumsolveSetup` e no argumento opcional do comando (só naquele cálculo).
- Nomes no padrão `\<verbo><Objeto>[<Propriedade>]`: `get` exibe e `calc` devolve o valor cru, com o
  mesmo nome (`\getSolutionValue`/`\calcSolutionValue`, `\getSystemDet`/`\calcSystemDet`); as
  consultas são sobre `Solution`, `System` (a matriz), `Method` (a execução) e `Result`.
- Real ou complexo reconhecido pela entrada (`i`, `∠`, `cis`, `conj`, `re`, `im`), ou escolhido com `field`.

### Sistemas lineares reais
- Eliminação de Gauss e fatoração LU com pivotamento parcial, equilíbrio por potências de 2,
  estimativa do condicionamento (rcond, Hager/Higham), fator de crescimento e refinamento
  iterativo com resíduo em precisão estendida (`refine=auto|on|off`).
- Classificação pelo posto nos métodos diretos, reais e complexos: determinado, indeterminado (com as
  variáveis livres) ou impossível, exata com entradas inteiras ou inteiras gaussianas (Bareiss) e numérica
  nos demais casos; o código continua
  `singular` e a classificação vai para a mensagem e para `\getSystemClass`. Determinante (`\getSystemDet`,
  `\calcSystemDet`; exato com entradas inteiras e n ≤ 12), número de condição (`\getSystemCond`) e inversa
  (`\computeInverse`, `\getInverse`, `\getInverseValue`, `\calcInverseValue`).
- Frações e expressões constantes nas matrizes e vetores reais (`1/3`, `sqrt(2)`, `2pi`, `cos(pi/3)`),
  inclusive nas triplas esparsas, calculadas em dupla precisão; números continuam pela leitura estrita,
  e hexadecimal, `nan`, `inf`, variáveis e `i` continuam recusados com a posição e o motivo.
- Cholesky (`cholesky`) para matrizes simétricas definidas positivas e, nos complexos, hermitianas
  definidas positivas: mesmo diagnóstico da LU, equilíbrio simétrico, fator reaproveitado em sistemas
  preparados; matriz fora dessa classe dá o código `notspd`.
- Diagnóstico em três níveis: `ok`; `ok` com **aviso de sensibilidade** quando o número de
  condição estimado passa de 0,01/u (o log informa quanto a solução pode variar); `illcond`
  quando rcond < eps; `singular` com a coluna em que a eliminação parou.
- Métodos iterativos Jacobi, Gauss-Seidel, SOR e SSOR sobre matriz esparsa, com detecção de
  divergência e de estagnação, ω automático para SOR/SSOR, chute inicial e reordenação de
  linhas com zero na diagonal.
- Sistemas preparados (`\prepareSystem`, `\solvePreparedSystem`) e esparsos por triplas
  (`format=triples`), resolvidos depois por qualquer método.

### Sistemas complexos e equações
- Sistemas com coeficientes complexos (Gauss, LU, Jacobi, Gauss-Seidel), com entradas escritas
  como expressões (`3+2i`, `10*exp(i*pi/6)`). Gauss e LU complexos têm o mesmo diagnóstico dos reais
  (equilíbrio, rcond, crescimento, refinamento com resíduo compensado, `illcond` e aviso de
  sensibilidade); um sistema real resolvido por eles dá o mesmo resultado, bit a bit, do caminho real.
- Sistemas complexos preparados, densos ou esparsos por triplas, com reaproveitamento da fatoração LU.
- Jacobi, Gauss-Seidel, SOR e SSOR complexos com o mesmo controle dos reais: divergência,
  estagnação, limite de tempo, chute inicial complexo e reordenação de diagonal nula; ω automático
  por Lanczos para matrizes reais ou hermitianas.
- Newton não aceita platô de underflow como raiz: `exp(z)` a partir de 0 termina com `diverged`
  (perto de z = −746), em vez de uma raiz falsa.
- Newton com derivada automática: sem a chave `derivative`, a derivada é obtida da própria expressão
  (derivação automática no modo direto, sem diferenças finitas).
- Raiz real por bisseção e raiz complexa por Newton, com expressões, funções elementares e
  multiplicação implícita.

### Integração com o documento
- Exibição formatada da solução (vetor, lista, componente, partes real e imaginária) com
  precisão e limiar de zero configuráveis.
- Forma polar dos complexos: exibição retangular, polar (r∠θ) ou exponencial (`complex-format`),
  ângulo em graus ou radianos (`angle-unit`), `\getSolutionAbs`/`\getSolutionArg` e os valores crus
  `\calcSolutionAbs`/`\calcSolutionArg`. Na entrada, `10∠30` (graus), `cis(θ)`, `deg` e o sufixo `°`.
- Valor separado da exibição: `\calcSolutionValue`, `\calcSolutionRe` e `\calcSolutionIm` devolvem o valor com
  17 algarismos e são expansíveis, para encadear cálculos, `\fpeval` e `\num` do siunitx.
- Dentro dos comandos do pacote, um valor encadeado negativo ou complexo entra entre parênteses,
  para que uma expressão como `2*\calcSolutionValue{z}{1}` trate o número inteiro; em `\fpeval` e
  `\num` o valor sai sem parênteses.
- Falhas não interrompem a compilação: cada resultado tem um código de situação
  (`ok`, `illcond`, `singular`, `diverged`, `input`, ...), o texto mostra N/D e o motivo vai para
  o log. Valor indisponível usado como entrada é recusado citando a origem. `strict=true`
  transforma falhas em erro de compilação.
- Indicadores consultáveis no texto: rcond, erro retroativo, resíduo, iterações, ω, tempos e
  memória, entre outros, e a tabela `\getResultTable`.
- `\IfSolvedTF` (expansível) escolhe um texto conforme haja solução; `\clearResult`,
  `\clearPreparedSystem` e `\clearSystemCache` descartam o que foi guardado.
- Testado no LuaLaTeX. O código Lua evita recursos exclusivos do Lua 5.3 (verificado por teste), para
  poder carregar também no LuaJITLaTeX: a aritmética exata do Bareiss usa pares de doubles (até 2^50).
- Mensagens e rótulos em português com acentuação.

### Documentação e distribuição
- Manual do usuário `luanumsolve-doc.pdf`, com exemplos executados pelo próprio pacote.
- `build.sh` gera a pasta de distribuição e o `.zip`; `exemplo.tex` mostra os usos mais comuns.
- Licença LPPL 1.3c.
