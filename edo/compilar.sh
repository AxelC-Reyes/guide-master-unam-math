#!/bin/zsh
# Uso (desde maestria-unam/edo):
#   ./compilar.sh                        arma y compila guia.pdf y soluciones.pdf
#   ./compilar.sh respuestas/ED01_ed20260924.tex   compila tus respuestas de un capítulo
#   ./compilar.sh --respuestas          compila todas las plantillas de la edición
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
  for archivo in *_ed20260924.tex; do
    tectonic --keep-logs --chatter minimal "$archivo"
  done
  echo "Listo: PDF de las hojas de respuesta"
else
  cd "$(dirname "$1")"
  tectonic --keep-logs --chatter minimal "$(basename "$1")"
  echo "Listo: ${1%.tex}.pdf"
fi
