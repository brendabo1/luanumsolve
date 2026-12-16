# Artigo do TCC: onde conferir cada resultado

Este diretório reúne o que o artigo *Computação Numérica Integrada ao LaTeX com LuaTeX: Uma Abordagem
para Resolução de Sistemas Lineares* (Brenda Barbosa de Oliveira, orientação de Delmar Broglio Carvalho,
UEFS) usa do repositório. Cada número publicado no artigo vem de um dos arquivos abaixo e pode ser
refeito com os comandos indicados, executados na raiz do repositório.

```sh
sh run_tests.sh                    # testes automáticos (unidade, propriedades, integração no LuaLaTeX)
sh validation/run_all.sh           # validação: 37 cenários contra gabarito exato, Octave e NumPy
texlua bench/bench_artigo.lua      # tempos de resolução citados na subseção Desempenho
```

O plano de validação, com a descrição e o critério de cada cenário (CT-01 a CT-37), está em
[`../plano-testes.md`](../plano-testes.md); o resultado da última execução, caso a caso, em
[`../relatorio-testes.md`](../relatorio-testes.md) e, com o código de cada cenário, em
[`../relatorio-testes.pdf`](../relatorio-testes.pdf). As tabelas deste diretório (`tabelas/`) são
geradas por `validation/report.py` e `validation/article_data.py` (dados dos gráficos, `fig_*.dat`, e tabelas
condensadas) e lidas pelo artigo: não devem ser editadas à mão. As tabelas marcadas com "relatório" não
aparecem no artigo, que traz só o resultado principal.

## Figuras, tabelas e resultados do artigo

| No artigo | Cenários | Origem dos dados | Arquivo gerado |
|---|---|---|---|
| Síntese da validação por grupo (Resultados, Tab. IX) | CT-01 a CT-37 | `validation/results/*.json`, `report.py` | (texto; relatório: `tab_resumo.tex`) |
| Correção: sysAlfa, sysBeta e malhas (Tab. X) | CT-01 | idem | `tabelas/tab_correcao_erro.tex` (relatório: `tab_correcao.tex`) |
| 40 sistemas aleatórios de ordem 5 a 50 | CT-02 | idem | (texto; relatório) |
| Vários lados direitos, Gauss igual à LU, escala por 2ᵏ | CT-03, CT-25 | `tests/unit/test_properties.lua` | (texto) |
| Efeito do pivotamento parcial (Tab. XI) | CT-04, CT-05 | `validation/results/*.json` | `tabelas/tab_pivot.tex` |
| Escalas extremas (equilíbrio) | CT-06 | idem | (texto; relatório) |
| Crescimento de Wilkinson e matrizes de Vandermonde | CT-07, CT-09 | idem | (texto; relatório) |
| Matrizes de Hilbert, rcond e refinamento (Fig. 6) | CT-08 | idem | `tabelas/fig_hilbert_*.dat` (relatório: `tab_hilbert.tex`) |
| Aviso de sensibilidade (Hilbert 11 e matriz quase singular) | CT-08, CT-10 | idem | (texto; relatório) |
| Comparação com Octave e NumPy (Fig. 7) e concordância de diagnóstico (74 de 76) | CT-01 a CT-10 | idem | `tabelas/fig_algarismos.dat` (relatório: `tab_comparacao.tex`) |
| Tempo de resolução por sistema e Cholesky contra LU (Tab. XII) | — | `bench/bench_artigo.lua` | (texto) |
| Tempo de compilação, 15 rodadas (Fig. 8) | CT-28 a CT-30 | `validation/tex/*.tex`, `validation/results/compile.json` | `tabelas/fig_compila_*.dat` (relatório: `tab_compilacao.tex`) |
| Métodos iterativos, tridiagonal n = 20 (Tab. XIII) | CT-11 | `validation/results/*.json` | `tabelas/tab_iterativos.tex` |
| Detecção de divergência e ω automático | CT-12, CT-13 | idem | (texto; relatório) |
| Bisseção contra SciPy e Octave | CT-15 | idem | (texto; relatório: `tab_equacoes.tex`) |
| Newton complexo e falhas das equações | CT-16, CT-17 | idem | (texto; relatório) |
| Sistemas complexos mal condicionados (Tab. XIV) | CT-18 | idem | `tabelas/tab_complexos_resumo.tex` (relatório: `tab_complexos.tex`) |
| Coerência real × complexo (bit a bit) | CT-19, CT-27 | `tests/unit/test_properties.lua` | (texto) |
| Classificação, determinante, inversa, Cholesky, frações, derivada automática e forma polar (Fig. 7 e texto) | CT-31 a CT-37 | `validation/results/*.json` | (texto; relatório: `tab_recursos.tex`) |
| Encadeamento de cálculos e valor indisponível | CT-21, CT-22 | `tests/tex/test_chaining.tex` | (texto) |
| Ida e volta dos valores, entradas inválidas e uso com outros pacotes | CT-20, CT-23, CT-24 | `tests/unit/test_properties.lua`, `validation/results/*.json`, `tests/tex/test_ambiente.tex` | (texto; relatório) |
| Aplicações em engenharia: circuito CC, circuito CA com impedâncias e sistema massa-mola | CT-01 | `tests/tex/test_artigo.tex` | (texto) |

## Listagens do artigo que executam o pacote

As listagens "Declaração de dois sistemas e uso dos resultados" (Metodologia) e as três listagens
das aplicações em engenharia (circuito de corrente contínua, circuito de corrente alternada e
sistema massa-mola, nos Resultados) estão reproduzidas, com o mesmo texto, em
[`../../tests/tex/test_artigo.tex`](../../tests/tex/test_artigo.tex), que confere os valores citados no
artigo (por exemplo, x₁ guardado como 0,11111111111111116, a potência de 4,959 W, as correntes
6,765∠−30,89° A e 3,739∠−87,34° A e os deslocamentos de 29,43, 53,955 e 73,575 mm). O `run_tests.sh`
compila esse documento e falha se algum valor divergir.

## Ambiente da última execução

LuaTeX 1.25 (MiKTeX, Lua 5.3), GNU Octave 9.4 (OpenBLAS), Python 3.11 com NumPy 2.4, SciPy 1.17 e
mpmath 1.4, em Windows 11 (AMD Ryzen 5 2600, 16 GB). Os tempos dependem do computador; os demais
resultados não.
