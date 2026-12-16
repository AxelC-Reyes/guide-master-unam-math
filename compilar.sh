#!/bin/zsh
# Uso:
#   ./compilar.sh                        arma y compila guia.pdf y soluciones.pdf
#   ./compilar.sh respuestas/AL01.tex    compila tus respuestas de un capítulo
#   ./compilar.sh --respuestas          compila las plantillas de la edición revisada
set -e
cd "$(dirname "$0")"

if [ $# -eq 0 ]; then
  python3 herramientas/armar.py
  tectonic --keep-logs --chatter minimal guia.tex
  tectonic --keep-logs --chatter minimal soluciones.tex
  echo "Listo: guia.pdf y soluciones.pdf"
elif [ "$1" = "--respuestas" ]; then
  python3 herramientas/armar.py
  cd respuestas
  for archivo in *_rev20260915.tex; do
    tectonic --keep-logs --chatter minimal "$archivo"
  done
  echo "Listo: PDF de las respuestas de la edición revisada"
else
  cd "$(dirname "$1")"
  tectonic --keep-logs --chatter minimal "$(basename "$1")"
  echo "Listo: ${1%.tex}.pdf"
fi
