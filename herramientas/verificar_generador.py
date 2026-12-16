"""Regresiones del generador en una copia temporal; no edita respuestas reales."""
from pathlib import Path
import hashlib, json, shutil, subprocess, sys, tempfile
R=Path(__file__).resolve().parent.parent
hechos=[]
with tempfile.TemporaryDirectory(prefix='unam-generador-') as td:
    copia=Path(td)
    for carpeta in ['capitulos','soluciones','herramientas']:
        shutil.copytree(R/carpeta,copia/carpeta,ignore=shutil.ignore_patterns('__pycache__','*.pdf','*.log'))
    for nombre in ['orientacion.tex','edicion.tex','preambulo.tex']:
        shutil.copy2(R/nombre,copia/nombre)
    def run(*args):
        return subprocess.run([sys.executable,str(copia/'herramientas/armar.py'),*args],cwd=copia,capture_output=True,text=True)
    def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
    assert run().returncode==0
    nuevas=list((copia/'respuestas').glob('*_rev20260915.tex'))
    assert len(nuevas)==34
    hechos.append('Genera 34 plantillas de la edición revisada')
    p=copia/'respuestas/AL01_rev20260915.tex'
    p.write_text(p.read_text()+'\n% Respuesta del alumno: conservar.\n')
    anterior=copia/'respuestas/AL01.tex';anterior.write_text('% Intento anterior: conservar.\n')
    antes={f.name:digest(f) for f in (copia/'respuestas').glob('*.tex')}
    assert run().returncode==0
    assert antes=={f.name:digest(f) for f in (copia/'respuestas').glob('*.tex')}
    hechos.append('Regenerar conserva respuestas antiguas y revisadas byte por byte')
    assert run('intento','AL01','2').returncode==0
    intento=copia/'respuestas/AL01_intento2.tex';sha=digest(intento)
    assert run('intento','AL01','2').returncode!=0 and digest(intento)==sha
    hechos.append('Crea intento nuevo y rechaza sobrescribirlo')
    assert run('intento','AL01','0').returncode!=0
    assert run('intento','ZZ99','1').returncode!=0
    hechos.append('Rechaza número de intento inválido e identificador inexistente')
    salidas=[copia/n for n in ['guia.tex','soluciones.tex','bitacora.tex','ruta-estudio.csv']]
    antes={str(f):digest(f) for f in salidas}
    (copia/'soluciones/AL01.tex').rename(copia/'soluciones/AL01-ausente.tex')
    assert run().returncode!=0 and run('validar').returncode!=0
    assert antes=={str(f):digest(f) for f in salidas}
    hechos.append('Solución faltante impide regenerar sin alterar documentos existentes')
resultado={'comprobaciones':len(hechos),'detalle':hechos,'entorno':'Copia temporal aislada'}
(R/'herramientas/generador-verificado.json').write_text(json.dumps(resultado,ensure_ascii=False,indent=2)+'\n')
print(len(hechos),'comprobaciones del generador correctas.')
