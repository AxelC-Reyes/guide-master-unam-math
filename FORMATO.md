# Formato de la guía (reglas para quien escribe capítulos)

Proyecto: guía de ejercicios para el examen de admisión a la Maestría en Ciencias Matemáticas (UNAM).
La preparación cubre dos partes escritas. La guía oficial indica 90 minutos por parte y varios ejemplos históricos indican 120 minutos; los simulacros propios usan cinco problemas de 20 puntos y 90 minutos (75 de resolución y 15 de revisión). Consulta `FUENTES.md`. Las materias son:
**Álgebra Lineal** (casi todo demostraciones, notación principal de Friedberg–Insel–Spence y equivalencias con otras convenciones) y
**Cálculo Diferencial e Integral** (mezcla de demostraciones de análisis básico y problemas: áreas, tangentes, optimización, etc.).
Hay ocho exámenes históricos válidos en `referencia/`, además de una copia del plan. Dos antiguas descargas 404 están separadas en `referencia/descargas-invalidas/`. Usa los exámenes válidos para calibrar el nivel y el estilo.

## Archivos

Raíz: `/Users/axelcazaresreyes/Desktop/maestria-unam/`

| Archivo | Contenido |
|---|---|
| `preambulo.tex` | Paquetes, macros y entornos. **No lo modifiques.** |
| `edicion.tex` | Ajustes de duración de simulacros, cargados después del preámbulo |
| `orientacion.tex` | Método, calendario y glosario |
| `herramientas/plan_estudio.py` | Selección de primera vuelta y estimaciones de tiempo |
| `capitulos/<ID>.tex` | Enunciados del capítulo |
| `soluciones/<ID>.tex` | Soluciones del capítulo |
| `pruebas/<ID>.tex` | Documento mínimo para compilar tu capítulo |
| `capitulos/_EJEMPLO.tex`, `soluciones/_EJEMPLO.tex` | Ejemplo del formato; cópialo |

Al corregir contenido, trabaja por capítulo y conserva las respuestas del alumno. El generador protege las plantillas existentes. La revisión usa `respuestas/*_rev20260915.tex`; los originales conservan sus enunciados. Documenta cambios que requieran un nuevo intento.

## Estructura de `capitulos/<ID>.tex`

```latex
\capitulo{AL03}{Transformaciones lineales}

\begin{dominar}
\begin{itemize}
  \item ... (6 a 12 definiciones/teoremas clave, en una línea cada uno, sin demostración)
\end{itemize}
\end{dominar}

\subsection*{Núcleo e imagen}          % opcional: subsecciones temáticas sin número

\begin{ejercicio}{AL03.01}{1}
Enunciado...
\begin{enumerate}
  \item inciso (sale como (a), (b), ...)
\end{enumerate}
\end{ejercicio}
```

Simulacros (IDs `SAL` / `SCA`): usa `\simulacro{SAL1}{Simulacro 1 de Álgebra Lineal}` en lugar de `\capitulo`,
sin caja `dominar`, y exactamente 5 ejercicios `SAL1.1` … `SAL1.5`, cada uno con dificultad 2 y el texto "(20 puntos)" al inicio.
Los cinco simulacros de una materia van en el mismo archivo.

## Estructura de `soluciones/<ID>.tex`

```latex
\section*{Soluciones: AL03 --- Transformaciones lineales}

\begin{solucion}{AL03.01}
...
\end{solucion}
```

Una solución por ejercicio, con el mismo ID y en el mismo orden.

## Reglas de sintaxis (se procesan con un script; respétalas al pie de la letra)

- `\begin{ejercicio}{ID}{d}` con `d` ∈ {1,2,3}, y `\begin{solucion}{ID}`. Cada uno en su propia línea, sin nada más en esa línea.
- IDs con dos dígitos y consecutivos: `AL03.01`, `AL03.02`, … Simulacros: `SAL1.1`.
- No anides ejercicios. No uses `\label` dentro de ejercicios.
- Nada de `\usepackage`, `\newcommand`, `\def` ni `\documentclass` en tus archivos. Usa solo las macros de `preambulo.tex`:
  `\N \Z \Q \R \C \F`, `\Img{T}`→Im, `\Nuc`→N, `\rango`, `\nulidad`, `\gen`, `\tr`, `\diag`, `\sgn`, `\id`,
  `A\transp`, `\Mat{m}{n}` → M_{m×n}(F), `\Mat[\R]{n}{n}`, `\Lin(V,W)`, `\coord{x}{\beta}`, `\ip{x}{y}`, `\norm{x}`, `\abs{x}`,
  `\eps`, `\dd` (como en `\int f\dd x`), `\pd{f}{x}`, `\dive`, `\rot`. Si te falta algo, escríbelo explícito (`\operatorname{...}`).
- Figuras: TikZ o pgfplots dentro del ejercicio, pequeñas (ancho ≤ 7 cm). Solo cuando ayuden de verdad.
- Babel en español: `\lim` sale "lím", `\max` sale "máx". Usa `\sin`, `\cos` normales.
- Texto en español de México, tuteando ("Demuestra", "Calcula", "Encuentra").

## Notación de la guía (los exámenes varían)

Campo `F` (o `\F`), `N(T)` núcleo, `Im(T)` imagen, `rango(T)`, `nulidad(T)`, `E_\lambda` eigenespacio, "eigenvalor",
"dimensión finita", `\beta` bases ordenadas, `[T]_\beta^\gamma` matriz de T respecto a β y γ, `\Mat{n}{n}`,
producto interior `\ip{x}{y}`, `W^\perp`, `T^*` adjunto. Sucesiones `(a_n)_{n\in\N}`.

## Contenido y dificultad

- **Ejercicios originales**: no copies textualmente de libros ni de los exámenes oficiales. Resultados clásicos se valen, redactados por ti.
- Dificultad: `1` = aplicación directa; `2` = combinación de herramientas o demostración estándar; `3` = argumento de mayor profundidad. No expresa duración ni frecuencia en examen.
- Tiempo y prioridad se registran por separado en `ruta-estudio.csv`. Los ejercicios con varios incisos pueden ocupar varias sesiones; no prometas 20–30 minutos para todos los de nivel 2.
- No se exige una proporción fija de estrellas. La primera vuelta incluye temas oficiales aun cuando sean de nivel 3. Conserva IDs y referencias de ejercicios existentes; la ruta permite seleccionar y ordenar el trabajo.
- Al menos 40 % deben ser demostraciones. En cálculo incluye también problemas de cuentas del estilo oficial
  (área de una región, ángulo entre curvas, optimización con dibujo, volumen, etc.) y preguntas "falso o verdadero, justifica".
- Cada enunciado debe ser **verdadero, completo y sin ambigüedad**: hipótesis explícitas (dimensión finita, campo, continuidad, dominio).
- Nada de ejercicios que requieran calculadora: los números deben salir limpios.

## Soluciones

- Cuentas: procedimiento suficiente para seguirlo y el resultado final destacado (`\boxed{}` o en negritas).
- Demostraciones: completas y rigurosas, sin saltos. Si hay un truco, empieza con "*Idea:* ..." en una línea.
- Falso/verdadero: si es falso, contraejemplo explícito y verificado.
- Verifica toda cuenta con Python (sympy/numpy disponibles en
  `/private/tmp/claude-501/-Users-axelcazaresreyes/23bb4388-16c0-4680-a729-67fed6348d6e/scratchpad/venv-mate/bin/python`).

## Compilar

```bash
cd /Users/axelcazaresreyes/Desktop/maestria-unam/pruebas
sed 's/_EJEMPLO/AL03/g' _EJEMPLO.tex > AL03.tex
tectonic --keep-logs AL03.tex
grep -nE 'Undefined control|Missing character|Overfull|^!' AL03.log
```

Debe compilar sin errores, sin "Undefined control sequence" ni "Missing character".
Corrige cualquier "Overfull \hbox" mayor a 10pt (fórmulas largas: pártelas con `align*` o `multline*`).
Al terminar, abre el PDF (`pruebas/<ID>.pdf`) con un visor o renderizado de páginas y revisa a ojo al menos 3 páginas.
