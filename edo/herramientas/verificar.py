#!/usr/bin/env python3
"""Corre todas las comprobaciones de la guía de EDO.

Uso (desde maestria-unam/edo):  python3 herramientas/verificar.py [ruta/al/python/con/sympy]
1. armar.py validar (IDs, soluciones, orden).
2. Cada herramientas/checks/EDnn.py con el intérprete indicado (o el de este proceso).
3. Cuenta ejercicios por nivel y busca macros prohibidas.
"""
import re
import subprocess
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
py = sys.argv[1] if len(sys.argv) > 1 else sys.executable
fallos = []

r = subprocess.run([sys.executable, "herramientas/armar.py", "validar"], cwd=RAIZ, capture_output=True, text=True)
print(r.stdout.strip())
if r.returncode != 0:
    fallos.append("armar.py validar")

for chk in sorted((RAIZ / "herramientas" / "checks").glob("ED*.py")) + sorted((RAIZ / "herramientas" / "checks").glob("SED*.py")):
    r = subprocess.run([py, str(chk)], cwd=RAIZ, capture_output=True, text=True)
    oks = len(re.findall(r"^OK ", r.stdout, re.M))
    estado = "ok" if r.returncode == 0 else "FALLO"
    print(f"{chk.name}: {oks} comprobaciones, {estado}")
    if r.returncode != 0:
        fallos.append(chk.name)
        print(r.stdout[-1500:], r.stderr[-1500:])

niveles = {1: 0, 2: 0, 3: 0}
prohibidas = []
for cap in sorted((RAIZ / "capitulos").glob("*.tex")) + sorted((RAIZ / "soluciones").glob("*.tex")):
    if cap.name.startswith("_"):
        continue
    t = cap.read_text(encoding="utf-8")
    if cap.parent.name == "capitulos":
        for m in re.finditer(r"\\begin\{ejercicio\}\{[A-Z0-9.]+\}\{([123])\}", t):
            niveles[int(m.group(1))] += 1
    for mac in (r"\usepackage", r"\newcommand", r"\def", r"\label", r"\documentclass"):
        if mac in t:
            prohibidas.append(f"{cap.relative_to(RAIZ)}: {mac}")
total = sum(niveles.values())
print(f"Ejercicios: {total} (nivel 1/2/3: {niveles[1]}/{niveles[2]}/{niveles[3]})")
for p in prohibidas:
    print("PROHIBIDA:", p)
if prohibidas:
    fallos.append("macros prohibidas")
print("TODO OK" if not fallos else f"FALLOS: {', '.join(fallos)}")
sys.exit(1 if fallos else 0)
