#!/usr/bin/env python3
"""Audita estructura, PDF y logs. Requiere pymupdf; no modifica respuestas."""
from pathlib import Path
import re,json,sys
import pymupdf
import armar
R=armar.RAIZ
problemas=[];ids=[];bloques=[];conteo={}
for _,claves in armar.PARTES:
    for clave in claves:
        datos=armar.leer(clave)
        if datos is None:
            problemas.append(f'Falta {clave}');continue
        ejercicios,errores=armar.validar(clave,datos);problemas+=errores
        ids+=ejercicios;conteo[clave]=len(ejercicios)
        bloques+=armar.bloques_de_respuesta(clave,datos[0])
        for carpeta in ['capitulos','soluciones']:
            p=R/carpeta/f'{clave}.tex';texto=p.read_text();pila=[]
            for tipo,nombre in re.findall(r'\\(begin|end)\{([^}]+)\}',texto):
                if tipo=='begin':pila.append(nombre)
                elif not pila or pila.pop()!=nombre:problemas.append(f'Entorno desbalanceado en {p}')
            if pila:problemas.append(f'Entorno sin cierre en {p}: {pila}')
        if clave in ['SAL','SCA']:
            for ev in datos[0]:
                if ev[1]=='ej' and (ev[3]!=2 or not ev[4].lstrip().startswith('(20 puntos)')):
                    problemas.append(f'Puntuación o dificultad incorrecta: {ev[2]}')
if len(ids)!=len(set(ids)):problemas.append('IDs duplicados entre capítulos')
pdfs={}
for nombre,etiqueta in [('guia','Ejercicio'),('soluciones','Solución')]:
    p=R/f'{nombre}.pdf'
    if not p.exists():problemas.append(f'Falta {p}');continue
    doc=pymupdf.open(p);texto='\n'.join(p.get_text() for p in doc)
    presentes=set(re.findall(etiqueta+r'\s+([A-Z]+[0-9]+\.[0-9]+)',texto))
    faltantes=set(ids)-presentes
    if faltantes:problemas.append(f'{nombre}.pdf: faltan IDs {sorted(faltantes)}')
    pdfs[nombre]={'paginas':len(doc),'bytes':p.stat().st_size,'ids_presentes':len(presentes)}
for clave,titulo,eventos in bloques:
    en_ids=[e[2] for e in eventos if e[1]=='ej']
    p=R/'respuestas'/f'{clave}_{armar.EDICION}.tex'
    if not p.exists():problemas.append(f'Falta {p}');continue
    texto=p.read_text();res_ids=re.findall(r'\\begin\{respuesta\}\{([^}]+)\}',texto)
    if res_ids!=en_ids:problemas.append(f'No coinciden cajas de respuesta: {clave}')
    copias={m.group(1):(int(m.group(2)),m.group(3).strip()) for m in armar.RE_EJ.finditer(texto)}
    for ev in eventos:
        if ev[1]=='ej' and copias.get(ev[2])!=(ev[3],ev[4].strip()):problemas.append(f'Enunciado o dificultad desactualizado en plantilla: {ev[2]}')
    p=p.with_suffix('.pdf')
    if not p.exists():problemas.append(f'Falta PDF de respuestas {clave}');continue
    doc=pymupdf.open(p);contenido='\n'.join(p.get_text() for p in doc)
    for id_ in en_ids:
        if id_ not in contenido:problemas.append(f'Falta {id_} en PDF de respuestas')
for p in [R/'guia.log',R/'soluciones.log',*(R/'pruebas').glob('*.log'),*(R/'respuestas').glob('*.log')]:
    texto=p.read_text(errors='replace')
    if re.search(r'Undefined control sequence|Missing character|^!',texto,re.M):problemas.append(f'Error LaTeX en {p.relative_to(R)}')
    for exceso in re.findall(r'Overfull \\hbox \(([0-9.]+)pt',texto):
        if float(exceso)>10:problemas.append(f'Desbordamiento >10 pt: {p.relative_to(R)}')
resultado={'capitulos':24,'simulacros':10,'ejercicios':len(ids),'por_archivo':conteo,'plantillas':len(bloques),'pdf':pdfs,'problemas':problemas}
(R/'herramientas/auditoria-documentos.json').write_text(json.dumps(resultado,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(resultado,ensure_ascii=False,indent=2))
sys.exit(bool(problemas))
