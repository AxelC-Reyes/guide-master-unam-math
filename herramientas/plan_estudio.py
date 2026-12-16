"""Ruta seleccionada y tiempos estimados; no modifica ejercicios ni respuestas."""
from pathlib import Path
import csv,json,re
R=Path(__file__).resolve().parent.parent
SELECCION={
'AL01':[1,4,7,8,12,15,16,20,21,24,25],
'AL02':[3,5,9,10,13,14,17,19,23,25],
'AL03':[1,5,8,9,11,12,14,18,22,24,28,29,30,31],
'AL04':[1,4,6,7,10,12,14,18,21,22],
'AL05':[1,3,6,9,12,15,18,21,26],
'AL06':[1,3,5,7,9,11,14,17,22,26],
'AL07':[1,2,3,8,11,13,17,18,22,26],
'AL08':[1,3,5,6,9,10,11,12,14,15,16,18,19,21,25,26,27,28],
'AL09':[1,3,5,7,9,10,13,17,18,19,20,23,24,26],
'AL10':[],
'CA01':[1,2,4,8,9,12,13,15,16,17,18,20,21,22],
'CA02':[1,2,3,4,7,8,9,10,11,12,13,14,15,16,17,18,19,20,25,26],
'CA03':[1,2,3,5,6,8,10,11,12,13,14,15,16,18,20,21,22,23,24],
'CA04':[1,2,3,4,5,6,8,9,10,11,12,13,14,15,16,17,18,19,23,24],
'CA05':[1,2,3,4,5,6,8,9,10,11,12,13,14,15,16,17,18,20,21,22,23,25,26],
'CA06':[1,2,3,4,5,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,24,25,26],
'CA07':[1,2,3,4,5,6,8,9,10,11,12,13,14,15,16,17,18,20,21,24,25,26],
'CA08':[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,25,28],
'CV01':[1,2,3,4,5,8,9,10,11,12,13,14,15,16,18,19,23,24],
'CV02':[1,2,3,4,5,6,8,9,10,11,12,13,14,15,16,17,18,19,20],
'CV03':[1,2,3,4,5,6,8,9,10,11,12,13,14,15,16,17,18,19,20],
'CV04':[1,2,3,4,5,7,8,10,11,12,13,20],
'CV05':[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22],
'CV06':[]}
# Las horas son topes de trabajo calendarizado, no promesas de dominio.
FASES=[('Diagnóstico','septiembre 2026',2,16),('Fundamentos','octubre–diciembre 2026',13,104),('Desarrollo','enero–abril 2027',17,136),('Integración y repaso','mayo–junio 2027',9,72),('Exámenes históricos','julio 2027',4,32),('Simulacros y cierre','agosto–septiembre 2027',9,72)]
def generar(todos):
 filas=[]; ruta=[]
 for clave,evs in todos.items():
  elegidos={f'{clave}.{n:02d}' for n in SELECCION.get(clave,[])}
  disponibles={e[2] for e in evs if e[1]=='ej'}
  assert elegidos<=disponibles,(clave,elegidos-disponibles)
  for e in evs:
   if e[1]!='ej':continue
   _,_,id_,nivel,texto=e
   # Sólo incisos de primer nivel: las listas anidadas no son problemas adicionales.
   profundidad=0;incisos=0
   for m in re.finditer(r'\\begin\{enumerate\}|\\end\{enumerate\}|\\item\b',texto):
    token=m.group()
    if token.startswith(r'\begin'):profundidad+=1
    elif token.startswith(r'\end'):profundidad-=1
    elif profundidad==1:incisos+=1
   unidades=max(1,incisos)
   if clave in ('SAL','SCA'):prioridad='Simulacro';bajo,alto=12,18
   else:
    prioridad='Primera vuelta' if id_ in elegidos else ('Ampliación' if clave in ('AL10','CV06') else 'Refuerzo')
    bajo,alto={1:(5,10),2:(15,25),3:(25,45)}[nivel]
    if unidades>1:
     # Cada inciso exige trabajo; el rango se aplica al ejercicio completo.
     bajo,alto={1:(5,8),2:(10,15),3:(15,25)}[nivel];bajo*=unidades;alto*=unidades
   filas.append({'id':id_,'dificultad':nivel,'incisos_explicitos':incisos,'prioridad':prioridad,'minutos_min':bajo,'minutos_max':alto})
  if clave in SELECCION:
   cadena=', '.join(f'{n:02d}' for n in SELECCION[clave]) or 'Ampliación opcional'
   ruta.append(f'\\textbf{{{clave}}} & {cadena} \\\\')
 with (R/'ruta-estudio.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=filas[0].keys());w.writeheader();w.writerows(filas)
 resumen={grupo: {'ejercicios':len(xs),'horas_resolucion_min':round(sum(x['minutos_min'] for x in xs)/60,1),'horas_resolucion_max':round(sum(x['minutos_max'] for x in xs)/60,1)} for grupo in ('Álgebra','Cálculo') for xs in [[x for x in filas if x['prioridad']=='Primera vuelta' and (x['id'].startswith('AL') if grupo=='Álgebra' else x['id'].startswith(('CA','CV')))]]}
 plan={'seleccion':SELECCION,'fases':[dict(zip(['fase','periodo','semanas','horas_programadas'],f)) for f in FASES],'horas_programadas':sum(f[3] for f in FASES),'horas_disponibles_a_10_por_semana':sum(f[2]*10 for f in FASES),'primera_vuelta':resumen,'nota':'Estimaciones iniciales de resolución sin lectura ni corrección. Recalibrar tras dos semanas; los topes incluyen teoría y corrección y no obligan a completar todo el banco.'}
 (R/'herramientas/plan-estudio.json').write_text(json.dumps(plan,ensure_ascii=False,indent=2)+'\n')
 tex=r'''\clearpage
\section*{Ruta de primera vuelta}
\addcontentsline{toc}{section}{Ruta de primera vuelta}
Los números de cada fila son sufijos: en AL01, 04 significa AL01.04. Esta selección es una ruta inicial, no una promesa de terminarla a ritmo fijo. Lee todos los resúmenes; usa el resto del banco para reforzar errores. Si falta una definición previa, recupera el ejercicio correspondiente antes de seguir. Las estrellas describen dificultad, no prioridad: los ejercicios de esta tabla entran en primera vuelta aunque tengan tres estrellas. Incluye explícitamente sucesiones de funciones, integrales impropias, adjuntos y descomposición espectral.

Los tiempos por ejercicio están en \path{ruta-estudio.csv}: separan dificultad, prioridad e incisos. Son rangos orientativos para resolución, no para lectura o corrección. En ejercicios largos divide los incisos entre sesiones. Dentro de cada capítulo empieza por los de una estrella de esta selección y luego avanza a dos y tres, respetando las referencias a resultados previos. No se renumeraron los ejercicios para conservar tus referencias y respuestas.
\begin{longtable}{@{}p{1.5cm}p{13.3cm}@{}}
\toprule Capítulo & Ejercicios seleccionados \\ \midrule
'''+ '\n'.join(ruta)+r'''
\bottomrule
\end{longtable}
\textbf{Repaso repetido.} AL01.08 y AL02.01 prueban el mismo resultado: la primera vuelta incluye sólo AL01.08. AL02.11(a), AL02.24(c), AL02.25(b) y AL02.26(a) repiten o consolidan ideas anteriores: si ya las resolviste sin ayuda, registra ese antecedente y usa el tiempo para cálculo. AL02.25(c) ahora usa datos distintos. Prioridad no equivale a frecuencia predicha: los exámenes históricos son una muestra pequeña y el temario oficial manda.
'''
 (R/'ruta-estudio.tex').write_text(tex+'\n')
 return plan
if __name__=='__main__':
 import armar
 todos={i:armar.leer(i)[0] for _,ids in armar.PARTES for i in ids}
 print(json.dumps(generar(todos),ensure_ascii=False,indent=2))
