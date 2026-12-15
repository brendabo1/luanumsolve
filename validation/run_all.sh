#!/bin/sh
# Validacao completa (docs/plano-testes.md). Uso, na raiz do repositorio: sh validation/run_all.sh
# 1. gera o banco de casos (gabarito exato)      python validation/gen_cases.py
# 2. roda o luanumsolve                           texlua validation/run_luanumsolve.lua
# 3. referencia Octave (se encontrado)            octave-cli validation/ref_octave.m
# 4. referencia NumPy/SciPy (se instalados)       python validation/ref_python.py
# 5. suite de testes do pacote                    sh run_tests.sh  -> results/run_tests.txt
# 6. impacto na compilacao (CT-28 a CT-30)       15 rodadas intercaladas dos documentos de validation/tex -> results/compile.json
# 7. relatorio e tabelas do TCC                   python validation/report.py
# 7b. dados dos graficos do artigo              python validation/article_data.py -> docs/tcc/tabelas/fig_*.dat
# 8. relatorio explicativo em PDF, com o codigo   python validation/report_pdf.py -> docs/relatorio-testes.pdf
# Variaveis: OCTAVE (caminho do octave-cli), PYTHON (interpretador), SKIP_COMPILE=1 (pula o passo 6).
cd "$(dirname "$0")/.." || exit 1
PYTHON=${PYTHON:-python}
mkdir -p validation/results

echo "== 1. casos"; $PYTHON validation/gen_cases.py || exit 1
echo "== 2. luanumsolve"; texlua validation/run_luanumsolve.lua 2>&1 | grep -v 'MiKTeX' | sed 's/^Package.*4*eps//' || exit 1

echo "== 3. Octave"
if [ -z "$OCTAVE" ]; then
  for c in octave-cli "$LOCALAPPDATA/Programs/GNU Octave"/Octave-*/mingw64/bin/octave-cli.exe \
           "/c/Program Files/GNU Octave"/Octave-*/mingw64/bin/octave-cli.exe; do
    if command -v "$c" >/dev/null 2>&1 || [ -x "$c" ]; then OCTAVE=$c; fi
  done
fi
if [ -n "$OCTAVE" ]; then "$OCTAVE" --no-gui --quiet validation/ref_octave.m 2>&1 | tail -1
else echo "Octave nao encontrado: rode validation/ref_octave.m no Octave e coloque octave.json em validation/results/"; fi

echo "== 4. Python (NumPy/SciPy)"
if $PYTHON -c "import numpy, scipy" 2>/dev/null; then $PYTHON validation/ref_python.py
else echo "NumPy/SciPy ausentes: python -m pip install numpy scipy mpmath (ou rode ref_python.py no Colab)"; fi

echo "== 5. suite do pacote"
sh run_tests.sh > validation/results/run_tests.txt 2>&1; tail -1 validation/results/run_tests.txt

if [ "$SKIP_COMPILE" != "1" ]; then
  echo "== 6. impacto na compilacao (CT-28 a CT-30)"
  work=build/validation; rm -rf "$work"; mkdir -p "$work"
  cp src/tex/*.sty src/lua/*.lua validation/tex/*.tex "$work"/
  docs="minimo com_pacote lista grande"
  # aquecimento (cache de disco e de fontes), depois rodadas intercaladas: a ordem nao favorece nenhum documento
  failed=""
  for doc in $docs; do
    (cd "$work" && lualatex -interaction=nonstopmode -halt-on-error "$doc.tex" >/dev/null 2>&1) \
      || { echo "FALHOU: $doc (ver $work/$doc.log)"; failed="$failed\"$doc\","; }
  done
  for k in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15; do
    for doc in $docs; do
      t0=$(date +%s.%N)
      (cd "$work" && lualatex -interaction=nonstopmode -halt-on-error "$doc.tex" >/dev/null 2>&1) || echo "FALHOU: $doc"
      t1=$(date +%s.%N)
      echo "$doc $(awk "BEGIN{printf \"%.3f\", $t1 - $t0}")"
    done
  done > "$work/times.txt"
  json="{"
  for doc in $docs; do
    times=$(awk -v d="$doc" '$1 == d {printf "%s%s", sep, $2; sep = ","}' "$work/times.txt")
    json="$json\"$doc\": [$times],"
    echo "$doc: $times s"
  done
  # documentos que nao compilaram: o tempo deles nao vale, e o report.py reprova o cenario
  json="$json\"failed\": [${failed%,}]"
  printf '%s}\n' "$json" > validation/results/compile.json
fi

echo "== 7. relatorio"; $PYTHON validation/report.py
echo "== 7b. graficos do artigo"; $PYTHON validation/article_data.py
echo "== 8. relatorio em PDF"; $PYTHON validation/report_pdf.py
