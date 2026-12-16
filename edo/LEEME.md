# Ecuaciones diferenciales: guía de aprendizaje con ejercicios

Basada en el curso [Ecuaciones Diferenciales I](https://blog.nekomath.com/ed1/) del blog de Leo (notas de Omar González Franco, videos de Eduardo Vera Rosales y colaboradores), que cubre el temario oficial de la Facultad de Ciencias de la UNAM. Los ejercicios y soluciones son material propio de esta carpeta, redactado con ayuda de IA y verificado con sympy; no es material del blog ni de la UNAM.

**Edición del 24 de septiembre de 2026: guía completa. 12 capítulos (ED01–ED12) y 2 simulacros, 151 ejercicios (48 de una estrella, 78 de dos, 25 de tres), soluciones detalladas y 808 comprobaciones con sympy, todas en OK.**

## Empieza aquí

1. Lee [guia.pdf](guia.pdf) desde la primera página ("Cómo usar esta guía"): método, prerrequisitos, ruta de lectura y calendario.
2. Lee las notas del blog del capítulo ED01 (enlaces abajo), reescribe con tus palabras la caja "Lo que tienes que dominar" y resuelve los ejercicios de una estrella en la hoja [respuestas/ED01_ed20260924.pdf](respuestas/ED01_ed20260924.pdf).
3. Corrige con [soluciones.pdf](soluciones.pdf) y marca B/A/M en la bitácora (última sección de la guía).
4. No sigas al siguiente capítulo con más de dos ejercicios en M sin repetir.

## Calendario recomendado

| Fase | Cuándo | Ritmo | Capítulos |
|---|---|---|---|
| 1 | oct–dic 2026 | 3 h/semana | ED01, ED02, ED03 (unas 20 h). Refuerzan la integración que también pide el examen de admisión. Consumen la reserva de esa guía: si el diagnóstico de admisión sale mal, pospón esta fase. |
| 2 (opcional) | ene–abr 2027 | 2–3 h/semana | ED05, ED06 (unas 15 h), solo si la guía de admisión va al día. |
| 3 | oct 2027–ene 2028 | 8 h/semana | ED04, ED07–ED12 y los simulacros SED1, SED2 (unas 63 h). Entre el examen de admisión y el inicio de clases. |

Todo de corrido a 8 h/semana: 12–13 semanas, un capítulo por semana.

## Ruta de lectura por capítulo

Lee las notas ANTES de resolver; los videos complementan (misma numeración que la página del curso). Horas = teoría + ejercicios + corrección.

- **ED01 Conceptos básicos y análisis cualitativo en una dimensión** (≈6 h)
  - [N01 Introducción al curso](https://blog.nekomath.com/introduccion-ecuaciones-diferenciales/)
  - [N02 Introducción a las ecuaciones diferenciales](https://blog.nekomath.com/ecuaciones-diferenciales-i-introduccion-a-las-ecuaciones-diferenciales/)
  - [N03 Soluciones a las ecuaciones diferenciales](https://blog.nekomath.com/ecuaciones-diferenciales-i-soluciones-a-las-ecuaciones-diferenciales/)
  - [N04 Ecuaciones diferenciales como modelos matemáticos](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-diferenciales-como-modelos-matematicos/)
  - [N05 Campos de pendientes y su ecuación diferencial asociada](https://blog.nekomath.com/ecuaciones-diferenciales-i-campos-de-pendientes-y-su-ecuacion-diferencial-asociada/)
  - [N06 Ecuaciones diferenciales autónomas](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-diferenciales-autonomas/)
  - Videos: [V01 Introducción al curso y definiciones básicas](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-introduccion-al-curso-y-definiciones-basicas/); [V02 Campo de pendientes asociado a una ecuación diferencial, curvas integrales y método de las isoclinas](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-campo-de-pendientes-asociado-a-una-ecuacion-diferencial-curvas-integrales-y-metodo-de-las-isoclinas/); [V03 Ecuaciones autónomas, soluciones de equilibrio, línea fase y esbozo de soluciones](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-autonomas-soluciones-de-equilibrio-linea-fase-y-esbozo-de-soluciones/); [V11 Introducción a las bifurcaciones](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-introduccion-a-las-bifurcaciones/)

- **ED02 Ecuaciones lineales de primer orden** (≈6 h)
  - [N07 Ecuaciones diferenciales lineales de primer orden – Método por factor integrante](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-diferenciales-lineales-de-primer-orden/)
  - [N08 Ecuaciones diferenciales lineales de primer orden y el teorema de existencia y unicidad – Método de variación de parámetros](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-diferenciales-lineales-de-primer-orden-y-el-teorema-de-existencia-y-unicidad/)
  - Videos: [V04 Ecuaciones lineales homogéneas de primer orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-lineales-homogeneas-de-primer-orden/); [V05 Ecuaciones lineales no homogéneas. Solución por factor integrante y por variación de parámetros](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-lineales-no-homogeneas-de-primer-orden-solucion-por-factor-integrante-y-por-variacion-de-parametros/); [V06 Teorema de existencia y unicidad para ecuaciones lineales de primer orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-teorema-de-existencia-y-unicidad-para-ecuaciones-lineales-de-primer-orden/)

- **ED03 Ecuaciones no lineales de primer orden** (≈8 h)
  - [N09 Ecuaciones diferenciales no lineales de primer orden – Ecuaciones separables y homogéneas](https://blog.nekomath.com/ecuaciones-diferenciales-l-ecuaciones-diferenciales-no-lineales-de-primer-orden-metodos-de-resolucion/)
  - [N10 Ecuaciones diferenciales exactas](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-diferenciales-exactas/)
  - [N11 Ecuación de Bernoulli y ecuación de Riccati](https://blog.nekomath.com/ecuaciones-diferenciales-l-ecuacion-de-bernoulli-y-ecuacion-de-riccati/)
  - Videos: [V07 Ecuaciones no lineales de primer orden separables](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-no-lineales-de-primer-orden-separables/); [V08 Ecuaciones diferenciales exactas](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-exactas/); [V09 Ecuaciones de Bernoulli y Riccati](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-de-bernoulli-y-riccati/)

- **ED04 Existencia y unicidad** (≈8 h)
  - [N12 Teorema de Existencia y Unicidad – Ecuación Integral, Funciones Lipschitzianas y Lema de Gronwall](https://blog.nekomath.com/ecuaciones-diferenciales-i-teorema-de-existencia-y-unicidad-ecuacion-integral-funciones-lipschitzianas-y-lema-de-gronwall/)
  - [N13 Teorema de Existencia y Unicidad – Iterantes de Picard y Convergencia](https://blog.nekomath.com/ecuaciones-diferenciales-i-teorema-de-existencia-y-unicidad-iteraciones-de-picard-y-convergencia/)
  - [N14 Demostración del Teorema de Existencia y Unicidad de Picard – Lindelöf](https://blog.nekomath.com/ecuaciones-diferenciales-i-demostracion-del-teorema-de-existencia-y-unicidad/)
  - Videos: [V10 Teorema de existencia y unicidad de Picard](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-teorema-de-existencia-y-unicidad-de-picard/)

- **ED05 Ecuaciones lineales de orden superior: teoría y coeficientes constantes** (≈7 h)
  - [N15 Ecuaciones diferenciales de orden superior](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-diferenciales-de-orden-superior/)
  - [N16 Soluciones a ecuaciones diferenciales de orden superior](https://blog.nekomath.com/ecuaciones-diferenciales-i-soluciones-a-ecuaciones-diferenciales-de-orden-superior/)
  - [N17 Método de reducción de orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-metodo-de-reduccion-de-orden/)
  - [N18 Ecuaciones diferenciales homogéneas con coeficientes constantes](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-diferenciales-homogeneas-con-coeficientes-constantes/)
  - Videos: [V12 Ecuaciones lineales homogéneas de segundo orden. Propiedades del conjunto de soluciones](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-lineales-homogeneas-de-segundo-orden-propiedades-del-conjunto-de-soluciones/); [V13 Método de reducción de orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-metodo-de-reduccion-de-orden/); [V14 Ecuaciones lineales homogéneas de segundo orden con coeficientes constantes](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-lineales-homogeneas-de-segundo-orden-con-coeficientes-constantes/)

- **ED06 No homogéneas, Cauchy–Euler y oscilaciones** (≈8 h)
  - [N19 Ecuaciones lineales no homogéneas de segundo orden – Método de coeficientes indeterminados](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-lineales-no-homogeneas-de-segundo-orden-solucion-por-coeficientes-indeterminados/)
  - [N20 Ecuaciones lineales no homogéneas de segundo orden – Método de variación de parámetros](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-lineales-no-homogeneas-de-segundo-orden-metodo-de-variacion-de-parametros/)
  - [N21 Ecuación de Cauchy – Euler](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuacion-de-cauchy-euler/)
  - [N22 Oscilaciones mecánicas](https://blog.nekomath.com/ecuaciones-diferenciales-i-oscilaciones-mecanicas/)
  - Videos: [V15 Ecuaciones lineales no homogéneas de segundo orden. Solución por variación de parámetros](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-lineales-no-homogeneas-de-segundo-orden-solucion-por-variacion-de-parametros/); [V16 Ecuaciones lineales no homogéneas de segundo orden. Solución por coeficientes indeterminados](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-lineales-no-homogeneas-de-segundo-orden-solucion-por-coeficientes-indeterminados/); [V18 Ecuación diferencial de Euler](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuacion-de-euler/)

- **ED07 Soluciones en series de potencias** (≈8 h)
  - [N23 Ecuaciones lineales de segundo orden con coeficientes variables – Soluciones en series de potencias respecto a puntos ordinarios](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-lineales-de-segundo-orden-con-coeficientes-variables-soluciones-en-series-de-potencias-respecto-a-puntos-ordinarios/)
  - [N24 Ecuaciones lineales de segundo orden con coeficientes variables – Soluciones en series de potencias respecto a puntos singulares](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-lineales-de-segundo-orden-con-coeficientes-variables-soluciones-en-series-de-potencias-respecto-a-puntos-singulares/)
  - [N25 Ecuaciones del Hermite, Laguerre y Legendre](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-del-hermite-laguerre-y-legendre/)
  - [N26 Ecuaciones de Bessel, Chebyshev e Hipergeométrica](https://blog.nekomath.com/ecuaciones-diferenciales-i-ecuaciones-de-bessel-chebyshev-e-hipergeometrica/)
  - Videos: [V17 Ecuaciones lineales de segundo orden con coeficientes variables. Solución por series de potencias cerca de un punto ordinario](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-lineales-de-segundo-orden-con-coeficientes-variables-solucion-por-series-de-potencias-cerca-de-un-punto-ordinario/); [V19 Ecuaciones lineales de segundo orden con coeficientes variables. Solución por series cerca de un punto singular regular](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-lineales-de-segundo-orden-con-coeficientes-variables-solucion-por-series-cerca-de-un-punto-singular-regular/); [V20 Ecuaciones de Hermite y Laguerre](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-de-hermite-y-laguerre/); [V21 Ecuaciones de Bessel y Legendre](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-de-bessel-y-legendre/); [V22 Ecuaciones de Chebyshev e hipergeométrica](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-ecuaciones-de-chebyshev-e-hipergeometrica/)

- **ED08 Transformada de Laplace** (≈6 h)
  - Sin nota escrita en el blog: solo el video V23. Apoyo: Boyce–DiPrima cap. 6, Zill cap. 7.
  - Videos: [V23 Método de la transformada de Laplace](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-metodo-de-la-transformada-de-laplace/)

- **ED09 Sistemas lineales de primer orden** (≈10 h)
  - [N27 Sistemas de ecuaciones diferenciales](https://blog.nekomath.com/ecuaciones-diferenciales-i-sistemas-de-ecuaciones-diferenciales/)
  - [N28 Soluciones a sistemas de ecuaciones diferenciales](https://blog.nekomath.com/ecuaciones-diferenciales-i-soluciones-a-sistemas-de-ecuaciones-diferenciales/)
  - [N29 Exponencial de una matriz y matriz fundamental de soluciones](https://blog.nekomath.com/ecuaciones-diferenciales-i-exponencial-de-una-matriz-y-matriz-fundamental-de-soluciones/)
  - [N30 Método de eliminación de variables](https://blog.nekomath.com/ecuaciones-diferenciales-i-metodo-de-eliminacion-de-variables/)
  - [N31 Valores y vectores propios para resolver sistemas lineales](https://blog.nekomath.com/ecuaciones-diferenciales-i-valores-y-vectores-propios-para-resolver-sistemas-lineales/)
  - [N32 Sistemas lineales homogéneos con coeficientes constantes – Valores propios distintos](https://blog.nekomath.com/ecuaciones-diferenciales-i-sistemas-lineales-homogeneos-con-coeficientes-constantes-valores-propios-distintos/)
  - [N33 Sistemas lineales homogéneos con coeficientes constantes – Valores propios complejos](https://blog.nekomath.com/ecuaciones-diferenciales-i-sistemas-lineales-homogeneos-con-coeficientes-constantes-valores-propios-complejos/)
  - [N34 Sistemas lineales homogéneos con coeficientes constantes – Valores propios repetidos](https://blog.nekomath.com/ecuaciones-diferenciales-i-sistemas-lineales-homogeneos-con-coeficientes-constantes-valores-propios-repetidos/)
  - [N35 Sistemas lineales no homogéneos – Método de variación de parámetros](https://blog.nekomath.com/ecuaciones-diferenciales-i-sistemas-lineales-no-homogeneos-metodo-de-variacion-de-parametros/)
  - [N36 Teorema de existencia y unicidad para sistemas lineales](https://blog.nekomath.com/ecuaciones-diferenciales-i-teorema-de-existencia-y-unicidad-para-sistemas-lineales/)
  - [N37 Teorema de existencia y unicidad para sistemas de ecuaciones diferenciales de primer orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-teorema-de-existencia-y-unicidad-para-sistemas-de-ecuaciones-diferenciales-de-primer-orden/)
  - Videos: [V24 Introducción a sistemas de ecuaciones de primer orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-introduccion-a-sistemas-de-ecuaciones-de-primer-orden/); [V25 Propiedades del conjunto de soluciones a un sistema lineal de ecuaciones de primer orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-propiedades-del-conjunto-de-soluciones-a-un-sistema-lineal-de-ecuaciones-de-primer-orden/); [V26 Método de eliminación de variables](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-metodo-de-eliminacion-de-variables/); [V27 La exponencial de una matriz](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-la-exponencial-de-una-matriz/); [V28 Teorema de existencia y unicidad para sistemas lineales de primer orden con coeficientes constantes](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-teorema-de-existencia-y-unicidad-para-sistemas-lineales-de-primer-orden-con-coeficientes-constantes/); [V29 Método de valores y vectores propios para calcular la exponencial de una matriz diagonalizable](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-valores-y-vectores-propios-polinomio-caracteristico-y-la-exponencial-de-una-matriz/); [V30 Método de valores y vectores propios para sistemas lineales homogéneos con coeficientes constantes. Valores propios distintos](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-metodo-de-valores-y-vectores-propios-para-sistemas-lineales-homogeneos-con-coeficientes-constantes-raices-reales-distintas-del-polinomio-caracteristico/); [V31 Método de valores y vectores propios para sistemas lineales homogéneos con coeficientes constantes. Valores propios complejos](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-metodo-de-valores-y-vectores-propios-para-sistemas-lineales-homogeneos-con-coeficientes-constantes-raices-complejas-del-polinomio-caracteristico/); [V32 Método de valores y vectores propios para sistemas lineales homogéneos con coeficientes constantes. Valores propios repetidos](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-metodo-de-valores-y-vectores-propios-para-sistemas-lineales-homogeneos-con-coeficientes-constantes-raices-repetidas-del-polinomio-caracteristico/); [V33 Sistemas de ecuaciones lineales no homogéneas. Solución por variación de parámetros](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-sistemas-de-ecuaciones-lineales-no-homogeneas-solucion-por-variacion-de-parametros/); [V34 Teorema de existencia y unicidad para sistemas de ecuaciones de primer orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-teorema-de-existencia-y-unicidad-para-sistemas-de-ecuaciones-de-primer-orden/)

- **ED10 Teoría cualitativa de sistemas lineales** (≈8 h)
  - [N38 Introducción a la teoría cualitativa de las ecuaciones diferenciales](https://blog.nekomath.com/ecuaciones-diferenciales-i-introduccion-a-la-teoria-cualitativa-de-las-ecuaciones-diferenciales/)
  - [N39 Sistemas autónomos, puntos de equilibrio y su estabilidad](https://blog.nekomath.com/ecuaciones-diferenciales-i-sistemas-autonomos-puntos-de-equilibrio-y-su-estabilidad/)
  - [N40 Propiedades cualitativas de las trayectorias](https://blog.nekomath.com/ecuaciones-diferenciales-i-propiedades-cualitativas-de-las-trayectorias/)
  - [N41 Teoría cualitativa de los sistemas lineales homogéneos – Valores propios reales y distintos](https://blog.nekomath.com/ecuaciones-diferenciales-i-teoria-cualitativa-de-los-sistemas-lineales-homogeneos-valores-propios-reales-y-distintos/)
  - [N42 Teoría cualitativa de los sistemas lineales homogéneos – Valores propios complejos](https://blog.nekomath.com/ecuaciones-diferenciales-i-teoria-cualitativa-de-los-sistemas-lineales-homogeneos-valores-propios-complejos/)
  - [N43 Teoría cualitativa de los sistemas lineales homogéneos – Valores propios repetidos](https://blog.nekomath.com/ecuaciones-diferenciales-i-teoria-cualitativa-de-los-sistemas-lineales-homogeneos-valores-propios-repetidos/)
  - [N44 Teoría cualitativa de los sistemas lineales homogéneos – Valores propios nulos](https://blog.nekomath.com/ecuaciones-diferenciales-i-teoria-cualitativa-de-los-sistemas-lineales-homogeneos-valores-propios-nulos/)
  - [N45 El plano Traza – Determinante](https://blog.nekomath.com/ecuaciones-diferenciales-i-el-plano-traza-determinante/)
  - Videos: [V35 Geometría de soluciones a sistemas de dos ecuaciones de primer orden. Plano fase y campo vectorial asociado](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-geometria-de-las-soluciones-a-un-sistema-de-dos-ecuaciones-de-primer-orden-plano-fase-y-campo-vectorial-asociado/); [V36 Puntos de equilibrio y estabilidad para sistemas de dos ecuaciones de primer orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-puntos-de-equilibrio-y-estabilidad-para-sistemas-de-dos-ecuaciones-de-primer-orden/); [V37 Plano fase para sistemas lineales con valores propios reales distintos no nulos](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-plano-fase-para-sistemas-lineales-con-valores-propios-reales-distintos-no-nulos/); [V38 Plano fase para sistemas lineales con valores propios complejos](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-plano-fase-para-sistemas-lineales-con-valores-propios-complejos/); [V39 Plano fase para sistemas lineales con valores propios repetidos](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-plano-fase-para-sistemas-lineales-con-valores-propios-repetidos/); [V40 Plano fase para sistemas lineales con cero como valor propio](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-plano-fase-para-sistemas-lineales-con-cero-como-valor-propio/); [V41 El plano traza-determinante](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-el-plano-traza-determinante/)

- **ED11 Sistemas no lineales en el plano** (≈9 h)
  - [N46 Linealización de los puntos de equilibrio de sistemas no lineales](https://blog.nekomath.com/ecuaciones-diferenciales-i-linealizacion-de-los-puntos-de-equilibrio-de-sistemas-no-lineales/)
  - [N47 Las nulclinas en el estudio cualitativo de los sistemas no lineales](https://blog.nekomath.com/ecuaciones-diferenciales-i-las-nulclinas-en-el-estudio-cualitativo-de-los-sistemas-no-lineales/)
  - [N48 Teorema de Poincaré – Bendixson en el plano](https://blog.nekomath.com/ecuaciones-diferenciales-i-teorema-de-poincare-bendixson-en-el-plano/)
  - Videos: [V42 Sistemas de ecuaciones no lineales. Linealización de puntos de equilibrio](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-sistemas-de-ecuaciones-no-lineales-linealizacion-de-puntos-de-equilibrio/); [V43 Sistemas de ecuaciones no lineales. Las nulclinas y el plano fase](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-sistemas-de-ecuaciones-no-lineales-las-nulclinas-y-el-plano-fase/); [V44 Sistemas hamiltonianos](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-sistemas-hamiltonianos/); [V45 Funciones de Lyapunov](https://blog.nekomath.com/ecuaciones-diferenciales-videos-funciones-de-lyapunov/); [V46 Sistemas gradiente](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-sistemas-gradiente/); [V47 Introducción a bifurcaciones en sistemas de dos ecuaciones de primer orden](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-introduccion-a-bifurcaciones-en-sistemas-de-dos-ecuaciones-de-primer-orden/); [V48 Teorema de Poincaré – Bendixson en el plano](https://blog.nekomath.com/ecuaciones-diferenciales-i-videos-teorema-de-poincare-bendixson-en-el-plano/)

- **ED12 Puente a las ecuaciones en derivadas parciales** (≈8 h)
  - Fuera del curso ED1. Apoyo: Strauss, *Partial Differential Equations* caps. 1–5; Wilmott–Howison–Dewynne, *The Mathematics of Financial Derivatives* caps. 3–5.

- **SED1 y SED2** (≈6 h): dos simulacros de 2 horas, con corrección.

Total aproximado: **98 horas**.

## Archivos

| Archivo | Qué es |
|---|---|
| `guia.pdf` | Orientación, ruta, capítulos ED01–ED12, simulacros y bitácora |
| `soluciones.pdf` | Solucionario completo, mismos identificadores |
| `respuestas/EDnn_ed20260924.pdf` | Hojas con los enunciados y espacio para responder (a mano o en LaTeX) |
| `capitulos/`, `soluciones/` | Fuentes LaTeX editables |
| `herramientas/checks/EDnn.py` | Comprobaciones con sympy de las cuentas de cada capítulo |
| `herramientas/plan-capitulos.md` | Qué cubre cada capítulo y de qué notas del blog sale |
| `FORMATO.md` | Reglas para escribir o corregir capítulos |

## Comandos

Desde esta carpeta (`~/Desktop/maestria-unam/edo`):

```sh
./compilar.sh                                   # regenera y compila guia.pdf y soluciones.pdf
./compilar.sh --respuestas                      # compila todas las hojas de respuesta
./compilar.sh respuestas/ED01_ed20260924.tex    # compila una hoja que contestaste
python3 herramientas/armar.py intento ED01 2    # nueva hoja en blanco (nunca sobrescribe)
python3 herramientas/armar.py validar           # revisa IDs y correspondencia con soluciones
```

Para repetir las comprobaciones simbólicas hace falta Python con sympy:

```sh
python3 -m venv .venv && .venv/bin/pip install sympy
for f in herramientas/checks/ED*.py; do .venv/bin/python "$f" | tail -1; done
```

## Bibliografía del curso (por si quieres un libro)

El blog se apoya en Carmona–Filio, Nagle–Saff–Snider, Edwards–Penney, Zill, Brannan–Boyce, Blanchard–Devaney–Hall, Braun y Agarwal–O'Regan (notas), y en Blanchard–Devaney–Hall, Boyce–DiPrima y Braun (videos). Para ED08 (Laplace) sirve Boyce–DiPrima cap. 6; para ED12 (EDP) Strauss caps. 1–5 y, para Black–Scholes, Wilmott–Howison–Dewynne caps. 3–5.
