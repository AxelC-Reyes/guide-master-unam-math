#!/usr/bin/env python3
"""Arma la guía a partir de capitulos/ y soluciones/.

Uso (desde la carpeta maestria-unam/edo):
  python3 herramientas/armar.py                  valida y genera guia.tex, soluciones.tex,
                                                 bitacora.tex y las plantillas de respuestas que falten
  python3 herramientas/armar.py validar          solo revisa IDs y soluciones
  python3 herramientas/armar.py intento ED01 2   crea respuestas/ED01_intento2.tex en blanco
                                                 (para simulacros: intento SED1 2)

Las plantillas de respuestas existentes NUNCA se sobrescriben.
"""
import re
import sys
from pathlib import Path

RAIZ = Path(__file__).resolve().parent.parent
EDICION = "ed20260924"
SIMULACROS = ("SED",)
N_SIM = 2

PARTES = [
    ("Ecuaciones de primer orden", [f"ED{i:02d}" for i in range(1, 5)]),
    ("Ecuaciones lineales de orden superior", [f"ED{i:02d}" for i in range(5, 9)]),
    ("Sistemas y teoría cualitativa", [f"ED{i:02d}" for i in range(9, 12)]),
    ("Ampliación: hacia las ecuaciones en derivadas parciales", ["ED12"]),
    ("Simulacros", ["SED"]),
]

RE_EJ = re.compile(
    r"^\\begin\{ejercicio\}\{([A-Z0-9.]+)\}\{([123])\}[ \t]*\n(.*?)^[ \t]*\\end\{ejercicio\}",
    re.M | re.S,
)
RE_EJ_SUELTO = re.compile(r"\\begin\{ejercicio\}")
RE_SOL = re.compile(r"^\\begin\{solucion\}\{([A-Z0-9.]+)\}[ \t]*$", re.M)
RE_SOL_SUELTO = re.compile(r"\\begin\{solucion\}")
RE_CAP = re.compile(r"^\\(capitulo|simulacro)\{([A-Z0-9]+)\}\{(.*)\}[ \t]*$", re.M)
RE_SUB = re.compile(r"^\\subsection\*\{(.*)\}[ \t]*$", re.M)


def leer(id_):
    """Devuelve (eventos, ids_de_soluciones, avisos) o None si el capítulo no existe."""
    ruta_cap = RAIZ / "capitulos" / f"{id_}.tex"
    ruta_sol = RAIZ / "soluciones" / f"{id_}.tex"
    if not ruta_cap.exists():
        return None
    texto = ruta_cap.read_text(encoding="utf-8")
    eventos = []
    for m in RE_CAP.finditer(texto):
        eventos.append((m.start(), "cap", m.group(2), m.group(3)))
    for m in RE_SUB.finditer(texto):
        eventos.append((m.start(), "sub", m.group(1)))
    ejercicios = list(RE_EJ.finditer(texto))
    for m in ejercicios:
        eventos.append((m.start(), "ej", m.group(1), int(m.group(2)), m.group(3).rstrip()))
    eventos.sort(key=lambda e: e[0])

    avisos = []
    sueltos = len(RE_EJ_SUELTO.findall(texto))
    if sueltos != len(ejercicios):
        avisos.append(f"{id_}: {sueltos} \\begin{{ejercicio}} pero solo {len(ejercicios)} con el formato exacto")

    sols = []
    if ruta_sol.exists():
        texto_sol = ruta_sol.read_text(encoding="utf-8")
        sols = RE_SOL.findall(texto_sol)
        if len(RE_SOL_SUELTO.findall(texto_sol)) != len(sols):
            avisos.append(f"{id_}: hay \\begin{{solucion}} sin el formato exacto")
    else:
        avisos.append(f"{id_}: falta soluciones/{id_}.tex")
    return eventos, sols, avisos


def validar(id_, datos):
    eventos, sols, avisos = datos
    ids = [e[2] for e in eventos if e[1] == "ej"]
    problemas = list(avisos)
    if not ids:
        problemas.append(f"{id_}: capítulo sin ejercicios")
    caps = [e[2] for e in eventos if e[1] == "cap"]
    cap_esperados = [f"{id_}{i}" for i in range(1, N_SIM + 1)] if id_ in SIMULACROS else [id_]
    if caps != cap_esperados:
        problemas.append(f"{id_}: cabeceras de capítulo incorrectas")
    if len(set(ids)) != len(ids):
        problemas.append(f"{id_}: IDs repetidos")
    if id_ in SIMULACROS:
        esperados = [f"{id_}{s}.{p}" for s in range(1, N_SIM + 1) for p in range(1, 6)]
    else:
        esperados = [f"{id_}.{k:02d}" for k in range(1, len(ids) + 1)]
    if ids != esperados:
        malos = [f"{a}≠{b}" for a, b in zip(ids, esperados) if a != b][:5]
        problemas.append(f"{id_}: IDs no consecutivos ({len(ids)} ejercicios; {', '.join(malos) or 'cantidad distinta'})")
    if sols != ids:
        faltan = [i for i in ids if i not in sols][:5]
        sobran = [i for i in sols if i not in ids][:5]
        problemas.append(f"{id_}: soluciones no coinciden (faltan {faltan}, sobran {sobran}, o cambia el orden)")
    return ids, problemas


# ---------------------------------------------------------------------------
# Documentos

PORTADA = r"""
\hypersetup{pageanchor=false}
\begin{titlepage}
\centering
\vspace*{3cm}
{\Huge\bfseries Ecuaciones diferenciales\par}
\vspace{0.6cm}
{\Large Guía de aprendizaje con ejercicios\par}
{\large Basada en el curso \emph{Ecuaciones Diferenciales I} de blog.nekomath.com\par}
\vspace{1.2cm}
{\Large\color{NavyBlue} Primer orden \quad$\cdot$\quad Orden superior \quad$\cdot$\quad Sistemas \quad$\cdot$\quad Teoría cualitativa\par}
\vspace{1.5cm}
\begin{tabular}{rl}
Capítulos & @@CAPS@@ \\
Simulacros de examen & @@SIMS@@ \\
Ejercicios en total & @@TOTAL@@ \\
Nivel $\bigstar$ / $\bigstar\bigstar$ / $\bigstar\bigstar\bigstar$ & @@N1@@ / @@N2@@ / @@N3@@ \\
\end{tabular}
\vfill
{\large Edición del 24 de septiembre de 2026\par}
\end{titlepage}
\hypersetup{pageanchor=true}
"""

COMO_USAR = r"\input{orientacion.tex}"


EXTRA_GUIA = r"""
\usepackage{multicol}
\newcommand{\bit}[2]{\makebox[4.8em][l]{\texttt{\footnotesize #1}}\makebox[2.8em][l]{\scriptsize\dificultad{#2}}%
  \makebox[1.6em]{$\square$}\makebox[1.6em]{$\square$}\makebox[1.6em]{$\square$}\par}
\newcommand{\bitcap}[1]{\par\medskip{\bfseries\small #1}\par\smallskip}
"""


def generar(todos):
    total = n1 = n2 = n3 = caps = sims = 0
    for id_, eventos in todos.items():
        for e in eventos:
            if e[1] == "ej":
                total += 1
                n1 += e[3] == 1
                n2 += e[3] == 2
                n3 += e[3] == 3
            elif e[1] == "cap":
                if id_ in SIMULACROS:
                    sims += 1
                else:
                    caps += 1

    portada = (PORTADA.replace("@@CAPS@@", str(caps)).replace("@@SIMS@@", str(sims))
               .replace("@@TOTAL@@", str(total)).replace("@@N1@@", str(n1))
               .replace("@@N2@@", str(n2)).replace("@@N3@@", str(n3)))

    cuerpo, cuerpo_sol = [], []
    for nombre, ids in PARTES:
        presentes = [i for i in ids if i in todos]
        if not presentes:
            continue
        cuerpo.append(f"\\clearpage\n\\part{{{nombre}}}")
        cuerpo_sol.append(f"\\clearpage\n\\part*{{{nombre}}}")
        for i in presentes:
            cuerpo.append(f"\\input{{capitulos/{i}.tex}}")
            cuerpo_sol.append(f"\\clearpage\n\\input{{soluciones/{i}.tex}}")

    bit = ["\\clearpage", "\\section*{Bitácora de intentos}", "\\addcontentsline{toc}{section}{Bitácora de intentos}",
           "Tres casillas por ejercicio, una por vuelta. Escribe B (bien sin ayuda), A (con ayuda o incompleto) o M (mal).",
           "\\begin{multicols}{3}"]
    for id_, eventos in todos.items():
        for e in eventos:
            if e[1] == "cap":
                bit.append(f"\\bitcap{{{e[2]}}}")
            elif e[1] == "ej":
                bit.append(f"\\bit{{{e[2]}}}{{{e[3]}}}")
    bit.append("\\end{multicols}")
    (RAIZ / "bitacora.tex").write_text("\n".join(bit) + "\n", encoding="utf-8")

    guia = "\n".join([
        "% Generado por herramientas/armar.py. No editar a mano: edita capitulos/ y vuelve a correr el script.",
        "\\documentclass[11pt]{article}",
        "\\input{preambulo.tex}",
        "\\input{edicion.tex}",
        EXTRA_GUIA,
        "\\begin{document}",
        portada,
        COMO_USAR,
        "\\clearpage\n\\tableofcontents",
        *cuerpo,
        "\\input{bitacora.tex}",
        "\\end{document}",
    ])
    (RAIZ / "guia.tex").write_text(guia + "\n", encoding="utf-8")

    sol = "\n".join([
        "% Generado por herramientas/armar.py.",
        "\\documentclass[11pt]{article}",
        "\\input{preambulo.tex}",
        "\\begin{document}",
        "\\begin{center}{\\Huge\\bfseries Soluciones\\par}\\medskip",
        "{\\large Guía de aprendizaje de ecuaciones diferenciales\\par}\\end{center}",
        "\\medskip Intenta cada ejercicio antes de leer su solución.",
        *cuerpo_sol,
        "\\end{document}",
    ])
    (RAIZ / "soluciones.tex").write_text(sol + "\n", encoding="utf-8")
    return total, n1, n2, n3, caps, sims


def plantilla(nombre_archivo, titulo, eventos, intento=1):
    lineas = [
        f"% Mis respuestas: {titulo}",
        "% 1. Escribe cada respuesta dentro de su caja \\begin{respuesta} ... \\end{respuesta}.",
        f"% 2. Compila:   ./compilar.sh respuestas/{nombre_archivo}",
        f"% 3. Para revisión:   revisa respuestas/{nombre_archivo}",
        "\\documentclass[11pt]{article}",
        "\\input{../preambulo.tex}",
        "\\input{../edicion.tex}",
        r"\newcommand{\reservarespuesta}{\par\ifdim\dimexpr\pagegoal-\pagetotal\relax<8cm\relax\newpage\fi}",
        "\\begin{document}",
        f"\\section*{{Mis respuestas: {titulo}}}",
        f"Intento {intento} \\hfill Fecha: \\underline{{\\hspace{{4cm}}}}",
        "",
    ]
    for e in eventos:
        if e[1] == "sub":
            lineas += [f"\\subsection*{{{e[2]}}}", ""]
        elif e[1] == "ej":
            lineas += [
                r"\reservarespuesta",
                f"\\begin{{ejercicio}}{{{e[2]}}}{{{e[3]}}}", e[4], "\\end{ejercicio}",
                f"\\begin{{respuesta}}{{{e[2]}}}", "% Escribe aquí; elimina el espacio vertical al responder en LaTeX.", r"\vspace{5cm}", "", "\\end{respuesta}", "",
            ]
    lineas.append("\\end{document}")
    return "\n".join(lineas) + "\n"


def bloques_de_respuesta(id_, eventos):
    """Un bloque por capítulo; los simulacros se separan en un archivo por examen."""
    bloques, actual = [], None
    for e in eventos:
        if e[1] == "cap":
            actual = [e[2], f"{e[2]} --- {e[3]}", []]
            bloques.append(actual)
        elif actual is not None:
            actual[2].append(e)
    if id_ not in SIMULACROS and len(bloques) > 1:
        bloques = [[id_, bloques[0][1], [e for b in bloques for e in b[2]]]]
    return bloques


def main():
    args = sys.argv[1:]
    todos, problemas = {}, []
    for _, ids in PARTES:
        for id_ in ids:
            datos = leer(id_)
            if datos is None:
                problemas.append(f"{id_}: falta capitulos/{id_}.tex")
                continue
            _, p = validar(id_, datos)
            problemas += p
            todos[id_] = datos[0]

    if args and args[0] not in ("intento", "validar"):
        sys.exit("Uso: armar.py [validar | intento ID NUMERO]")
    if args[:1] == ["intento"]:
        if len(args) != 3 or not args[2].isdigit() or int(args[2]) < 1:
            sys.exit("Uso: armar.py intento ID NUMERO_POSITIVO")
        objetivo, n = args[1], int(args[2])
        for id_, eventos in todos.items():
            for clave, titulo, evs in bloques_de_respuesta(id_, eventos):
                if clave == objetivo:
                    ruta = RAIZ / "respuestas" / f"{clave}_intento{n}.tex"
                    if ruta.exists():
                        sys.exit(f"Ya existe {ruta.name}; no la sobrescribo.")
                    ruta.write_text(plantilla(ruta.name, titulo, evs, n), encoding="utf-8")
                    print(f"Creado respuestas/{ruta.name}")
                    return
        sys.exit(f"No encontré {objetivo}")

    for p in problemas:
        print("AVISO:", p)
    if args[:1] == ["validar"]:
        print("Sin problemas." if not problemas else f"{len(problemas)} avisos.")
        sys.exit(1 if problemas else 0)

    if problemas:
        sys.exit("Corrige los avisos antes de generar los documentos completos.")

    total, n1, n2, n3, caps, sims = generar(todos)
    nuevas = 0
    (RAIZ / "respuestas").mkdir(exist_ok=True)
    for id_, eventos in todos.items():
        for clave, titulo, evs in bloques_de_respuesta(id_, eventos):
            ruta = RAIZ / "respuestas" / f"{clave}_{EDICION}.tex"
            if not ruta.exists():
                ruta.write_text(plantilla(ruta.name, titulo, evs), encoding="utf-8")
                nuevas += 1
    print(f"{caps} capítulos, {sims} simulacros, {total} ejercicios (nivel 1/2/3: {n1}/{n2}/{n3}); "
          f"{nuevas} plantillas de respuesta nuevas.")


if __name__ == "__main__":
    main()
