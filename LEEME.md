# Guía de preparación para la Maestría en Ciencias Matemáticas UNAM

**Edición revisada: 676 ejercicios con soluciones, 24 capítulos y 10 simulacros.** Revisión iniciada el 15 y cerrada el 16 de septiembre de 2026.

## Empieza aquí

- [Guía de ejercicios](guia.pdf): enunciados, resúmenes, método, calendario, glosario y bitácora.
- [Solucionario](soluciones.pdf): mismos identificadores y orden que la guía.
- [Primera hoja de álgebra](respuestas/AL01_rev20260915.pdf) y [primera de cálculo](respuestas/CA01_rev20260915.pdf).
- [Registro de cambios](CAMBIOS-2026-09-15.md) y [ruta por ejercicio](ruta-estudio.csv).
- [Libros de apoyo](apoyo/LEEME.md): 10 PDF gratuitos (Treil, Axler, Hefferon, Pérez González, Lebl, Páez, Corral, apuntes FI-UNAM y la guía oficial) con la correspondencia capítulo de la guía → páginas del libro, y por dónde empezar si llevas tiempo sin estudiar.
- [Guía de ecuaciones diferenciales](edo/LEEME.md): subproyecto aparte (carpeta `edo/`) basado en el curso ED1 de nekomath, con su propia guía, solucionario y hojas de respuesta; no forma parte del examen de admisión.

Usa las 34 hojas `respuestas/*_rev20260915.pdf` para esta edición. Los archivos anteriores se conservan con sus enunciados originales y tus respuestas. Los PDF tienen espacio para escribir a mano; también puedes contestar sus archivos `.tex`.

Empieza con un examen histórico de cada materia en `referencia/` y conserva los otros seis para julio. Después trabaja AL01 y CA01 en paralelo, siguiendo la selección de primera vuelta al principio de la guía. No necesitas resolver todo el banco: la selección tiene 363 ejercicios, con refuerzo según tus resultados.

## Calendario y dificultad

El plan personal programa 8 horas por semana dentro de una disponibilidad de 10–12: cuatro de álgebra y cuatro de cálculo, incluyendo teoría y corrección. Suma **432 horas programadas y 108 de reserva** sobre una base de 540 disponibles. El cierre de aprendizaje se sitúa en septiembre de 2027; las fechas oficiales del ciclo que elijas determinan los ajustes.

Las estrellas describen dificultad, no duración ni prioridad. Hay **192 ejercicios de nivel 1, 392 de nivel 2 y 92 de nivel 3**. Un problema de álgebra con varios incisos puede requerir varias sesiones. `ruta-estudio.csv` contiene estimaciones iniciales de resolución; ajústalas tras dos semanas de práctica. Incluye sucesiones de funciones, impropias y temas prioritarios de operadores desde la primera vuelta.

Los simulacros propios tienen cinco problemas de 20 puntos y un objetivo de **90 minutos**: 75 para resolver y 15 para revisar. Un intento de adaptación de 120 minutos se registra por separado. Los exámenes históricos varían en formato y duración; consulta [FUENTES.md](FUENTES.md).

## Responder en LaTeX

1. Abre, por ejemplo, `respuestas/AL01_rev20260915.tex`.
2. Dentro de cada entorno `respuesta`, sustituye el comentario y `\vspace{5cm}` por tu solución.
3. Desde esta carpeta, compila:

```sh
./compilar.sh respuestas/AL01_rev20260915.tex
```

Para pedir revisión, indica el archivo exacto que contestaste. Para crear otro intento con los enunciados vigentes:

```sh
python3 herramientas/armar.py intento AL01 2
./compilar.sh respuestas/AL01_intento2.tex
```

Usa `SAL1` o `SCA3`, por ejemplo, para simulacros. Si el intento ya existe, el generador se detiene y lo conserva: elige otro número positivo.

## Regenerar los documentos

Necesitas Python 3 y Tectonic:

```sh
./compilar.sh
./compilar.sh --respuestas
```

El primer comando genera y compila guía y solucionario. El segundo compila las 34 hojas de la edición revisada. **Ninguna plantilla existente se sobrescribe**, ni siquiera si sus enunciados quedaron desactualizados: crea un intento nuevo para recibir cambios posteriores.

Los originales editables son `capitulos/*.tex` y `soluciones/*.tex`. Las instrucciones viven en `orientacion.tex`; `edicion.tex` ajusta la duración de los simulacros sin modificar `preambulo.tex`. La selección y las estimaciones se editan en `herramientas/plan_estudio.py`. El generador `herramientas/armar.py` produce los documentos principales, bitácora, ruta y plantillas faltantes.

## Contenido

| Bloque | Capítulos | Temas |
|---|---|---|
| Álgebra lineal | AL01–AL09 | Espacios, bases, transformaciones, matrices, determinantes, espectro, invariantes y producto interior |
| Una variable | CA01–CA08 | Reales, sucesiones, continuidad, derivadas, integrales, series y sucesiones de funciones |
| Varias variables | CV01–CV05 | Topología, diferenciabilidad, extremos, inversa e implícita, integrales múltiples |
| Ampliación opcional | AL10 y CV06 | Jordan y cálculo vectorial integral |
| Simulacros | SAL1–SAL5 y SCA1–SCA5 | Entrenamiento y corrección de redacción |

## Verificaciones

- Correspondencia de los 676 ejercicios y soluciones, sin IDs repetidos; textos y niveles de las 34 hojas revisadas coinciden con la fuente.
- Compilación de los PDF principales, las hojas revisadas y los documentos de los capítulos.
- Logs sin errores LaTeX, caracteres ausentes ni desbordamientos horizontales mayores de 10 puntos. Hay avisos de espaciado y de pila de color de Tectonic; se inspeccionó la presentación de las muestras.
- 132 comprobaciones simbólicas previas y 45 comprobaciones de esta revisión, incluyendo cálculos nuevos, calendario y conservación de respuestas.
- Cinco pruebas del generador en una copia temporal: creación, preservación de respuestas, intentos repetidos, entradas inválidas y soluciones faltantes.

Para repetirlas (las matemáticas requieren `sympy` y la auditoría de PDF requiere `pymupdf`):

```sh
python3 herramientas/armar.py validar
python3 herramientas/verificar_calculos.py
python3 herramientas/verificar_revision.py
python3 herramientas/verificar_generador.py
python3 herramientas/verificar_documentos.py
```

Estas comprobaciones no constituyen una verificación formal de todas las demostraciones ni una nueva resolución independiente de los 676 ejercicios. El [registro de cambios](CAMBIOS-2026-09-15.md) detalla el alcance.

## Respaldos

- Antes de esta revisión: `respaldo/antes-revision-20260915.tar.gz`.
- Trabajo inicial de Claude: `respaldo/claude-antes-de-continuar.tar.gz`.
- [Informe independiente original](REVISION-2026-09-15.md), conservado sin modificaciones.
