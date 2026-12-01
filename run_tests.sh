#!/bin/sh
# Uso: sh run_tests.sh   (requer texlua e lualatex; execute na raiz do repositorio)
# Termina com status 1 se qualquer teste falhar ou se um documento nao compilar.
#
# 1. Testes de unidade (tests/unit): rodam com texlua direto sobre src/lua.
# 2. Testes de integracao (tests/tex) e exemplo (examples): compilados em build/test,
#    uma copia plana de src/tex + src/lua, isto e, do mesmo jeito que o usuario instala.
cd "$(dirname "$0")" || exit 1
status=0
for t in test_utils test_direct_solvers test_iterative_solvers test_expressions test_complex_systems test_bridge test_properties; do
  if out=$(texlua "tests/unit/$t.lua" 2>&1); then mark="ok"; else mark="FALHOU"; status=1; fi
  printf '%s: %s  [%s]\n' "$t" "$(printf '%s\n' "$out" | grep -v 'MiKTeX' | grep -v '^$' | tail -1)" "$mark"
  [ "$mark" = "ok" ] || printf '%s\n' "$out" | grep 'FALHOU' || true
  # linhas CT-xx: cenarios de validacao cobertos por este modulo
  printf '%s\n' "$out" | grep '^CT-' | sed 's/^/  /' || true
done

work=build/test
rm -rf "$work" && mkdir -p "$work" || exit 1
cp src/tex/*.sty src/lua/*.lua tests/tex/*.tex examples/*.tex "$work"/ || exit 1
cd "$work" || exit 1

echo "--- test_commands.tex (LuaLaTeX) ---"
if lualatex -interaction=nonstopmode -halt-on-error test_commands.tex >/dev/null 2>&1; then echo "compilou"
else echo "FALHOU ao compilar"; status=1; fi
echo "--- test_chaining.tex (encadeamento) ---"
lualatex -interaction=nonstopmode -halt-on-error test_chaining.tex >/dev/null 2>&1 || { echo "FALHOU ao compilar"; status=1; }
line=$(grep -a "CHAIN-TESTS" test_chaining.log 2>/dev/null)
echo "${line:-FALHOU: test_chaining.log sem resultado}"
grep -a "CHAIN FALHOU" test_chaining.log 2>/dev/null || true
case "$line" in *" 0 falhas"*) ;; *) status=1 ;; esac
echo "--- test_ambiente.tex (babel brazilian + hyperref + siunitx) ---"
lualatex -interaction=nonstopmode -halt-on-error test_ambiente.tex >/dev/null 2>&1 || { echo "FALHOU ao compilar"; status=1; }
line=$(grep -a "TEX-TESTS" test_ambiente.log 2>/dev/null)
echo "${line:-FALHOU: test_ambiente.log sem resultado}"
grep -a "TEX FALHOU" test_ambiente.log 2>/dev/null || true
case "$line" in *" 0 falhas"*) ;; *) status=1 ;; esac
echo "--- test_api.tex (todo comando publico executado) ---"
lualatex -interaction=nonstopmode -halt-on-error test_api.tex >/dev/null 2>&1 || { echo "FALHOU ao compilar"; status=1; }
line=$(grep -a "API-TESTS" test_api.log 2>/dev/null)
echo "${line:-FALHOU: test_api.log sem resultado}"
grep -a "API FALHOU" test_api.log 2>/dev/null || true
case "$line" in *" 0 falhas"*) ;; *) status=1 ;; esac
echo "--- test_artigo.tex (listagens do artigo do TCC e valores citados) ---"
lualatex -interaction=nonstopmode -halt-on-error test_artigo.tex >/dev/null 2>&1 || { echo "FALHOU ao compilar"; status=1; }
line=$(grep -a "ARTIGO-TESTS" test_artigo.log 2>/dev/null)
echo "${line:-FALHOU: test_artigo.log sem resultado}"
grep -a "ARTIGO FALHOU" test_artigo.log 2>/dev/null || true
case "$line" in *" 0 falhas"*) ;; *) status=1 ;; esac
echo "--- exemplo.tex (exemplo de uso) ---"
if lualatex -interaction=nonstopmode -halt-on-error exemplo.tex >/dev/null 2>&1; then echo "compilou"
else echo "FALHOU ao compilar"; status=1; fi
echo "--- luanumsolve-doc.tex (manual: os exemplos sao executados) ---"
cp ../../src/doc/luanumsolve-doc.tex . || status=1
if lualatex -interaction=nonstopmode -halt-on-error luanumsolve-doc.tex >/dev/null 2>&1 \
   && ! grep -aq "Erro interno" luanumsolve-doc.log; then echo "compilou"
else echo "FALHOU ao compilar (ou Erro interno no log)"; status=1; fi
[ $status -eq 0 ] && echo "=== TODOS OS TESTES PASSARAM ===" || echo "=== HA FALHAS ==="
exit $status
