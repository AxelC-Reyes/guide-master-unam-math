# Formato de la guía de ecuaciones diferenciales (edo/)

Subproyecto de `~/Desktop/maestria-unam/`. Misma maquinaria que la guía de admisión (preámbulo, cajas, generador, hojas de respuesta), pero con contenido propio: **Ecuaciones Diferenciales I** siguiendo el curso de blog.nekomath.com/ed1/ (notas de Omar González Franco; videos de Eduardo Vera Rosales), más un capítulo puente hacia EDP.

Lee también `../FORMATO.md`: las reglas de sintaxis, macros y soluciones aplican íntegras salvo lo que aquí se dice distinto.

## Archivos

| Archivo | Contenido |
|---|---|
| `preambulo.tex` | Copia del preámbulo general + macros de EDO (`\dv{y}{x}`, `\ddv{y}{x}`, `\Wr`, `\Lap`, `\vect{x}`, `\Jac`). **No lo modifiques.** |
| `edicion.tex` | Instrucciones de los simulacros (2 horas, 5 problemas de 20 puntos) |
| `orientacion.tex` | Cómo usar la guía, ruta de lectura del blog, calendario |
| `capitulos/EDnn.tex` | Enunciados del capítulo (ED01 … ED12) |
| `soluciones/EDnn.tex` | Soluciones del capítulo |
| `capitulos/SED.tex` | Dos simulacros `SED1`, `SED2` de cinco problemas |
| `herramientas/armar.py` | Valida IDs, arma `guia.tex`/`soluciones.tex`/`bitacora.tex`, crea hojas de respuesta |
| `herramientas/checks/EDnn.py` | Comprobaciones con sympy de TODAS las cuentas del capítulo |
| `pruebas/EDnn.tex` | Documento mínimo para compilar un capítulo (`sed 's/_EJEMPLO/ED03/g' _EJEMPLO.tex > ED03.tex`) |
| `capitulos/_EJEMPLO.tex`, `soluciones/_EJEMPLO.tex` | Ejemplo del formato y de la PROFUNDIDAD esperada en soluciones; cópialo |

## Estructura de un capítulo

```latex
\capitulo{ED03}{Ecuaciones no lineales de primer orden}

\begin{dominar}
\begin{itemize}
  \item ... (8 a 12 definiciones/teoremas clave, una línea cada uno, con sus hipótesis)
\end{itemize}
\end{dominar}

\subsection*{Ecuaciones separables}      % subsecciones temáticas sin número (2 a 5 por capítulo)

\begin{ejercicio}{ED03.01}{1}
Enunciado...
\begin{enumerate}
  \item inciso (sale como (a), (b), ...)
\end{enumerate}
\end{ejercicio}
```

Simulacros: `\simulacro{SED1}{Simulacro 1: primer orden y orden superior}`, sin caja `dominar`, exactamente 5 ejercicios `SED1.1` … `SED1.5`, cada uno de dificultad 2 y con "(20 puntos)" al inicio. Los dos simulacros van en `capitulos/SED.tex`.

## Reglas (resumen de las obligatorias)

- `\begin{ejercicio}{ID}{d}` y `\begin{solucion}{ID}` cada uno en su propia línea, sin nada más. IDs `ED03.01`, `ED03.02`, … consecutivos con dos dígitos. Una solución por ejercicio, mismo ID, mismo orden.
- Nada de `\usepackage`, `\newcommand`, `\def`, `\label`. Solo macros del preámbulo. Lo que falte, `\operatorname{...}` explícito.
- Notación: `y' , y''` o `\dv{y}{x}`; variable independiente `x` en primer orden y orden superior (como el blog), `t` en modelos, sistemas y teoría cualitativa. Sistemas: `\vect{Y}' = A\vect{Y}`, matriz fundamental `\Phi(t)`, exponencial `e^{At}`. Wronskiano `\Wr(y_1,y_2)`. Laplace `\Lap\{f\}(s)` y `\Lap^{-1}`. Constantes `c_1, c_2`. PVI = problema de valor inicial.
- Babel español: `\lim`→lím, `\max`→máx. Usa `\sin,\cos,\ln,\exp` normales. Tutea ("Resuelve", "Demuestra", "Clasifica").
- Figuras: TikZ/pgfplots pequeñas (≤ 7 cm), solo si ayudan (líneas fase, planos fase, campos de pendientes). Sin archivos externos.
- Cada enunciado: **verdadero, completo, sin ambigüedad**, con hipótesis explícitas (intervalo, continuidad, dominio de la solución). Sin calculadora: coeficientes y raíces limpias.
- Ejercicios **originales** (no copies la Tarea moral del blog ni ejercicios de libros; resultados clásicos sí, redactados por ti).

## Dificultad y mezcla por capítulo

- `1` = aplicación directa del método; `2` = combinación de herramientas, modelo completo o demostración estándar; `3` = argumento de mayor profundidad (demostración de un teorema del capítulo, contraejemplo fino, análisis cualitativo completo).
- 10 a 12 ejercicios por capítulo, aproximadamente 35 % / 45 % / 20 % por nivel. Al menos 4 ejercicios de demostración o de "falso o verdadero, justifica". Al menos 1 modelo aplicado cuando el tema lo permita (mezclas, enfriamiento, capital con depósitos continuos, poblaciones, osciladores, circuitos, epidemias, depredador-presa).
- Los ejercicios se ordenan por dificultad dentro de cada subsección.

## Soluciones (lo que más falló en ediciones anteriores: soluciones escuetas)

- Cuentas: escribe el método, POR QUÉ aplica (ecuación separable porque…, factor integrante $\mu = e^{\int p}$ porque…), los pasos intermedios que un alumno oxidado necesitaría para seguirlo, el intervalo de validez de la solución y el resultado final en `\boxed{}`. Verifica sustituyendo en la ecuación cuando sea corto.
- Demostraciones: completas, con hipótesis usadas de manera visible. Si hay un truco, empieza con "*Idea:*" en una línea.
- Falso/verdadero: si es falso, contraejemplo explícito y verificado.
- Cualitativo: describe equilibrios, signos, estabilidad y la forma de las trayectorias; incluye figura si el enunciado la pide.
- TODA cuenta se verifica en `herramientas/checks/EDnn.py` con sympy (`dsolve`, `checkodesol`, sustitución directa, `eigenvects`, `series`, `laplace_transform`, etc.). El script debe imprimir `OK EDnn.kk` por cada comprobación y terminar sin `assert` fallidos. Python con sympy: `/private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python` (si esa ruta desaparece, crea un venv con `python3 -m venv` e instala sympy).

## Compilar y revisar

```bash
cd /Users/axelcazaresreyes/Desktop/maestria-unam/edo/pruebas
sed 's/_EJEMPLO/ED03/g' _EJEMPLO.tex > ED03.tex
tectonic --keep-logs ED03.tex
grep -nE 'Undefined control|Missing character|Overfull|^!' ED03.log
```

Sin errores, sin "Undefined control sequence" ni "Missing character"; corrige todo "Overfull \hbox" mayor a 10pt partiendo fórmulas con `align*`/`multline*`. Renderiza al menos dos páginas a PNG (pymupdf en el mismo venv: `doc=pymupdf.open('ED03.pdf'); doc[0].get_pixmap(dpi=80).save('p1.png')`) y míralas.
