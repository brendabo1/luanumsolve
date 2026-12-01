#!/bin/sh
# Uso: sh build.sh
# Gera o pacote de distribuicao em dist/luanumsolve/ e o arquivo dist/luanumsolve-<versao>.zip.
# A pasta e plana (.sty e .lua lado a lado): basta copia-la para junto do documento.
# Inclui o manual luanumsolve-doc.pdf, compilado aqui (requer lualatex e makeindex).
cd "$(dirname "$0")" || exit 1

version=$(sed -n 's/^\\ProvidesPackage{luanumsolve}\[[0-9/]* v\([0-9.]*\) .*/\1/p' src/tex/luanumsolve.sty)
lua_version=$(sed -n 's/.*version = "\([0-9.]*\)".*/\1/p' src/lua/luanumsolve_bridge.lua | head -1)
if [ -z "$version" ]; then echo "ERRO: versao nao encontrada em src/tex/luanumsolve.sty"; exit 1; fi
if [ "$version" != "$lua_version" ]; then
  echo "ERRO: versao do .sty ($version) difere da versao do luanumsolve_bridge.lua ($lua_version)"; exit 1
fi

# Todo .lua do pacote tem de constar como parte da obra no LICENSE e no cabecalho do .sty (LPPL).
for f in src/lua/*.lua src/doc/luanumsolve-doc.tex; do
  b=$(basename "$f")
  grep -q "$b" LICENSE || { echo "ERRO: $b nao consta da lista de arquivos do LICENSE"; exit 1; }
  grep -q "$b" src/tex/luanumsolve.sty || { echo "ERRO: $b nao consta do cabecalho de src/tex/luanumsolve.sty"; exit 1; }
done

# CTAN: o .zip contem uma unica pasta com o nome do pacote (luanumsolve/), sem a versao.
name="luanumsolve-$version"
out="dist/luanumsolve"
rm -rf "$out" "dist/$name" "dist/$name.zip"
mkdir -p "$out" || exit 1
cp src/tex/*.sty src/lua/*.lua "$out"/ || exit 1
cp README.md LICENSE CHANGELOG.md examples/exemplo.tex src/doc/luanumsolve-doc.tex "$out"/ || exit 1

# manual do usuario: compilado sobre a propria pasta de distribuicao (os exemplos executam o pacote)
doc=build/doc
rm -rf "$doc" && mkdir -p "$doc" || exit 1
cp "$out"/*.sty "$out"/*.lua "$out"/luanumsolve-doc.tex "$doc"/ || exit 1
(
  cd "$doc" || exit 1
  run() { lualatex -interaction=nonstopmode -halt-on-error luanumsolve-doc.tex >/dev/null 2>&1; }
  run && makeindex -q luanumsolve-doc.idx && run && run
) || { echo "ERRO: o manual nao compilou; veja $doc/luanumsolve-doc.log"; exit 1; }
cp "$doc/luanumsolve-doc.pdf" "$out"/ || exit 1
# repositorio publico: o manual tambem fica versionado em doc/ (a pasta so existe la)
if [ -d doc ]; then cp "$doc/luanumsolve-doc.pdf" doc/ || exit 1; fi

cd dist || exit 1
if command -v zip >/dev/null 2>&1; then
  zip -qr "$name.zip" luanumsolve
elif command -v python >/dev/null 2>&1; then
  python -m zipfile -c "$name.zip" luanumsolve
elif command -v python3 >/dev/null 2>&1; then
  python3 -m zipfile -c "$name.zip" luanumsolve
else
  echo "AVISO: sem zip nem python; apenas a pasta dist/luanumsolve foi gerada"
fi
echo "Pacote gerado: dist/luanumsolve (versao $version)"
ls luanumsolve
[ -f "$name.zip" ] && echo "Arquivo: dist/$name.zip"
exit 0
