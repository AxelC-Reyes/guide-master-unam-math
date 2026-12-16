"""Regresiones de la revisión 2026-09-15: SymPy y comprobaciones de integración."""
from pathlib import Path
import json,re,tarfile,hashlib
import sympy as s
import armar
R=armar.RAIZ
hechos=[]
def check(id_,a,b=0):
 diff=a-b
 assert (all(s.simplify(x)==0 for x in diff) if isinstance(diff,s.MatrixBase) else s.simplify(diff)==0),(id_,diff)
 hechos.append(id_)
x,y,t,r,th,ph=s.symbols('x y t r th ph',real=True)
# Contraejemplos sin divisiones: las identidades sobreviven en cualquier característica.
A=s.diag(1,0);B=s.diag(0,1)
check('AL05.09 suma',(A+B).det(),1);check('AL05.09 sumandos',A.det()+B.det(),0)
C=s.diag(1,0);M=s.eye(2).row_join(C).col_join(C.row_join(s.eye(2)))
check('AL05.18 bloque',M.det(),0);check('AL05.18 fórmula falsa',1-C.det()**2,1)
# Cambio del parámetro de AL04.21 y nuevos datos del cociente AL02.25.
a=s.symbols('a');check('AL04.21 determinante',s.Matrix([[1,1,a],[1,a,1],[a,1,1]]).det(),-(a+2)*(a-1)**2)
assert all(p.subs(x,0)==0 and s.diff(p,x).subs(x,0)==0 for p in [x*x,x**3,x**4]);hechos.append('AL02.25 base de W')
# Rama implícita y signo en coordenadas esféricas.
d=s.sqrt(1-4*x+4*y);u=(1+d)/2;v=x-u
check('CV04.12 ecuación 1',u+v,x);check('CV04.12 ecuación 2',u*u+v,y)
J=s.Matrix([u,v]).jacobian([x,y]);check('CV04.12 matriz puntual',J.subs({x:1,y:1}),s.Matrix([[-1,1],[2,-1]]));check('CV04.12 determinante',J.det(),-1/d)
F=s.Matrix([r*s.sin(ph)*s.cos(th),r*s.sin(ph)*s.sin(th),r*s.cos(ph)])
check('CV04.24 determinante',F.jacobian([r,th,ph]).det(),-r*r*s.sin(ph))
# Nuevas aplicaciones de producto interior.
P=s.Matrix([[1,2],[2,4]])/5;check('AL08.25 idempotencia',P*P,P);check('AL08.25 adjunto',P.T,P);check('AL08.25 núcleo',P*s.Matrix([-2,1]),s.zeros(2,1))
T=s.diag(0,2);check('AL08.26 ejemplo',T*T-2*T+2*s.eye(2),2*s.eye(2))
check('AL08.27 constantes',s.integrate((t+t*t-s.Rational(1,3))**2,(t,-1,1)),s.Rational(38,45))
check('AL08.27 afines',s.integrate((t*t-s.Rational(1,3))**2,(t,-1,1)),s.Rational(8,45))
A=s.Matrix([[1,0],[1,1],[1,2],[1,3]]);b=s.Matrix([0,1,3,4]);coef=s.Matrix([-s.Rational(1,10),s.Rational(7,5)]);res=b-A*coef
check('AL08.28 normales',A.T*res,s.zeros(2,1));check('AL08.28 error',(res.T*res)[0],s.Rational(1,5))
# Curvas, acumulación y áreas.
check('CA05.25 derivada del bosquejo',s.diff(x**3/3-x,x),x*x-1)
D=t*t+(t*t-1)**2+1;check('CA05.26 cota global',D,(t*t-s.Rational(1,2))**2+s.Rational(7,4))
masa=s.symbols('masa',positive=True);consumo=s.integrate(3*masa*s.exp(-3*t),(t,0,x));restante=masa-consumo
check('CA06.25 masa',restante,masa*s.exp(-3*x));check('CA06.25 umbral',restante.subs(x,s.log(masa/2)/3),2)
check('CA06.26 distancia',s.integrate(4-2*t,(t,0,2))+s.integrate(2*t-4,(t,2,4)),8)
check('CA06.26 desplazamiento',s.integrate(2*t-4,(t,0,4)),0)
k=s.symbols('k',integer=True,positive=True);check('CA07.25 área',s.integrate(x*x-x**(2*k),(x,0,1)),s.Rational(1,3)-1/(2*k+1))
check('CA07.26 área',s.integrate(x**3-x,(x,-1,0))+s.integrate(x-x**3,(x,0,1)),s.Rational(1,2))
# Enunciados sustituidos el 16 de septiembre: acumulación (SCA5.4), sucesión pico (SCA5.5) y eigenbase (SAL5.5).
u=s.symbols('u',real=True);n=s.symbols('n',positive=True);a=s.symbols('a',positive=True)
V=16+s.integrate(6-2*t,(t,0,u))
check('SCA5.4 volumen',V,16+6*u-u**2);check('SCA5.4 razón',s.diff(V,u),6-2*u);check('SCA5.4 máximo',V.subs(u,3),25)
assert set(s.solve(s.Eq(V,0),u))=={-2,8};hechos.append('SCA5.4 se vacía en u=8')
check('SCA5.4 cambio neto',s.integrate(6-2*t,(t,0,8)),-16)
f=n*x*s.exp(-n*x*x);xn=1/s.sqrt(2*n)
check('SCA5.5 límite puntual',s.limit(f.subs(x,a),n,s.oo),0)
check('SCA5.5 punto crítico',s.diff(f,x).subs(x,xn),0)
check('SCA5.5 máximo',f.subs(x,xn),s.sqrt(n/2)*s.exp(-s.Rational(1,2)))
check('SCA5.5 integral',s.integrate(f,(x,0,1)),(1-s.exp(-n))/2)
check('SCA5.5 cola uniforme',s.limit(f.subs(x,s.Rational(1,2)),n,s.oo),0)
A=s.Matrix([[5,-3,-3],[3,-1,-3],[3,-3,-1]]);Q=s.Matrix([[1,1,1],[1,0,1],[0,1,1]])
check('SAL5.5 característico',(A-t*s.eye(3)).det(),-(t-2)**2*(t+1))
check('SAL5.5 diagonalización',Q.inv()*A*Q,s.diag(2,2,-1))
assert (A-2*s.eye(3)).rank()==1 and (A+s.eye(3)).rank()==2;hechos.append('SAL5.5 multiplicidades geométricas 2 y 1')
assert not s.Matrix([[2,1],[0,2]]).is_diagonalizable();hechos.append('SAL5.5 contraejemplo con eigenvalor repetido')
assert not s.Matrix([[0,-1],[1,0]]).is_diagonalizable(reals_only=True);hechos.append('SAL5.5 rotación sin raíces reales sobre R')
# Prueba finita de regresión: el algoritmo debe consumir también todos los ceros.
def termino(i):
 if i%2==0:return s.Rational(0)
 n=(i+1)//2;return s.Rational((-1)**(n-1),n)
def indices(positivos):
 i=1
 while True:
  a=termino(i)
  if (a>=0)==positivos:yield i,a
  i+=1
# Usa float sólo para cruzar el umbral; comprueba partición y cobertura de índices, no un teorema numérico de convergencia.
p=indices(True);m=indices(False);total=0.;usados=[]
for vuelta in range(500):
 while total<=.5:
  i,a=next(p);total+=float(a);usados.append(i)
 while total>=.5:
  i,a=next(m);total+=float(a);usados.append(i)
assert len(usados)==len(set(usados))
assert set(range(1,401))<=set(usados)
assert any(i%2==0 for i in usados)
assert abs(total-.5)<.01
hechos.append('CA08.27 incluye ceros, sin índices repetidos y cobertura inicial')
# Prioridades y reservas independientes de estrellas.
plan=json.loads((R/'herramientas/plan-estudio.json').read_text())
assert set(range(20,25))<=set(plan['seleccion']['CA03']) and 28 in plan['seleccion']['CA08']
assert 21 in plan['seleccion']['AL08'] and 19 in plan['seleccion']['AL09']
assert plan['horas_programadas']==432 and plan['horas_disponibles_a_10_por_semana']==540
hechos.append('Calendario: 20% de reserva y temas prioritarios en primera vuelta')
# Verifica que ningún archivo de respuestas de la edición anterior cambió.
backup=R/'respaldo/antes-revision-20260915.tar.gz'
if backup.exists():
 with tarfile.open(backup) as tar:
  for member in tar.getmembers():
   if member.isfile() and member.name.startswith('./respuestas/'):
    p=R/member.name.removeprefix('./')
    assert p.exists() and hashlib.sha256(p.read_bytes()).digest()==hashlib.sha256(tar.extractfile(member).read()).digest(),str(p)
 hechos.append('Respuestas anteriores conservadas byte por byte')
resultado={'comprobaciones':len(hechos),'detalle':hechos,'alcance':'Regresiones simbólicas y de integridad; la simulación de Riemann es finita y no sustituye su demostración.'}
(R/'herramientas/revision-verificada.json').write_text(json.dumps(resultado,ensure_ascii=False,indent=2)+'\n')
print(len(hechos),'comprobaciones de revisión correctas.')
