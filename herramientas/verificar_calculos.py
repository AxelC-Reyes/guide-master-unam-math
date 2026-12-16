#!/usr/bin/env python3
"""Comprobaciones simbólicas de cálculos añadidos. Requiere SymPy.
No sustituye la lectura de las demostraciones ni es una prueba formal del libro.
Ejecutar: python3 herramientas/verificar_calculos.py
"""
import sympy as s
from pathlib import Path
import json
x,y,z,t,r,u,v,n,m=s.symbols('x y z t r u v n m', real=True)
N=s.symbols('N',integer=True,positive=True)
R=s.Rational
hechos=[]
def check(id_,a,b=0):
    dif=a-b
    ok=all(s.simplify(q)==0 for q in dif) if isinstance(dif,s.MatrixBase) else s.simplify(dif)==0
    assert ok, (id_,s.simplify(dif))
    hechos.append(id_)
def integral(id_,f,limits,valor):check(id_,s.integrate(f,*limits),valor)
def derivada(id_,f,variable,valor):check(id_,s.diff(f,variable),valor)
# Álgebra: cambios de base, potencias, productos interiores y mínimos cuadrados.
A=s.Matrix([[2,0,0],[-2,-1,3],[-1,0,3]]);P=s.Matrix([[1,1,0],[0,1,0],[1,1,1]])
check('AL07.02',P.inv()*A*P,s.Matrix([[1,2,-3],[1,0,3],[0,0,3]]))
A=s.Matrix([[0,0,1,0],[0,2,2,0],[-1,0,2,1],[0,0,0,-1]])
for j,k,cs in [(0,3,[2,-5,4]),(3,4,[2,-3,-1,3])]:
 Q=s.Matrix.hstack(*[A**i*s.eye(4)[:,j] for i in range(k)])
 assert Q.rank()==k
 check('AL07.07',A**k*s.eye(4)[:,j],Q*s.Matrix(cs))
A=s.Matrix([[0,1,1],[0,0,1],[1,2,1]])
check('AL07.11',A**3-A**2-3*A-s.eye(3),s.zeros(3));check('AL07.11 inversa',A.inv(),s.Matrix([[-2,1,1],[1,-1,0],[0,1,0]]))
check('AL07.11 potencia',A**5,s.Matrix([[12,29,29],[8,20,21],[21,50,49]]))
A=s.Matrix([[2,2,1],[0,2,0],[-1,-1,0]])
for k in [0,1,2,10]:
 B=s.Matrix([[k+1,3*2**k-k-3,k],[0,2**k,0],[-k,-2**(k+1)+k+2,1-k]])
 check('AL07.14',A**k,B)
for a,p in [([[3,0,0],[2,2,3],[2,0,2]],(t-2)**2*(t-3)),([[2,2,0],[0,3,0],[0,3,2]],(t-2)*(t-3)),([[2,-1,0],[0,2,0],[0,1,2]],(t-2)**2),([[2,0,0],[-1,2,2],[-1,0,2]],(t-2)**3)]:
 A=s.Matrix(a);poly=s.Poly(p,t);val=s.zeros(3)
 for (k,),c in poly.terms():val+=c*A**k
 check('AL07.16 anulador',val,s.zeros(3))
A=s.Matrix([[1,1,1],[0,1,0],[0,1,2]]);B=s.Matrix([[-1,-2,0],[0,1,0],[0,-2,-1]]);Q=s.Matrix([[1,-1,1],[0,1,0],[0,-1,1]])
check('AL07.25 A',Q.inv()*A*Q,s.diag(1,1,2));check('AL07.25 B',Q.inv()*B*Q,s.diag(-1,1,-1))
C=s.Matrix([[2,0,-1],[2,2,2],[1,0,0]]);Q=s.Matrix([[-1,-1,0],[4,6,1],[-1,0,0]])
check('AL07.25 C',Q.inv()*C*Q,s.Matrix([[1,1,0],[0,1,0],[0,0,2]]))
G=s.Matrix(3,3,lambda i,j:s.integrate(t**(i+j),(t,-1,1)))
check('AL08.03',G,s.Matrix([[2,0,R(2,3)],[0,R(2,3),0],[R(2,3),0,R(2,5)]]))
Q=s.Matrix.hstack(s.Matrix([1,1,0])/s.sqrt(2),s.Matrix([1,-1,2])/s.sqrt(6),s.Matrix([-1,1,1])/s.sqrt(3))
check('AL08.09',Q.T*Q,s.eye(3))
ps=[1/s.sqrt(2),s.sqrt(R(3,2))*t,s.sqrt(R(45,8))*(t*t-R(1,3))]
check('AL08.10',s.Matrix(3,3,lambda i,j:s.integrate(ps[i]*ps[j],(t,-1,1))),s.eye(3))
A=s.Matrix([[1,0],[1,1],[1,2]]);b=s.Matrix([1,2,2]);check('AL08.16',A.T*(A*s.Matrix([R(7,6),R(1,2)])-b),s.zeros(2,1))
integral('AL08.17',(t*t-R(1,3))**2,[(t,-1,1)],R(8,45))
G=s.diag(2,1);A=s.Matrix([[1,1],[0,2]]);check('AL08.20',G.inv()*A.T*G,s.Matrix([[1,0],[2,2]]))
A=s.Matrix([[2,1,1],[0,2,0],[0,0,3]]);P=s.Matrix([[1,0,1],[0,1,0],[0,0,1]])
check('AL10.07',P.inv()*A*P,s.Matrix([[2,1,0],[0,2,0],[0,0,3]]))
for k in range(7):check('AL10.15',s.Matrix([[1,1,0],[0,1,1],[0,0,1]])**k,s.Matrix([[1,k,k*(k-1)//2],[0,1,k],[0,0,1]]))
# Cálculo de una variable: límites y derivadas.
for id_,f,var,at,out in [
 ('CA02.01',(3*n+1)/(n+2),n,s.oo,3),('CA02.02',s.sqrt(n*n+2*n)-n,n,s.oo,1),
 ('CA03.03',(s.sqrt(x)-2)/(x-4),x,4,R(1,4)),('CA04.06a',(s.exp(2*x)-1)/x,x,0,2),
 ('CA04.06b',s.log(1+3*x)/x,x,0,3),('CA04.18',(s.sin(x)-x)/x**3,x,0,-R(1,6)),
 ('CA08.08',(s.cos(x)-1+x*x/2)/x**4,x,0,R(1,24)),('SCA3.1',(s.log(1+x)-x+x*x/2)/x**3,x,0,R(1,3))]:check(id_,s.limit(f,var,at),out)
derivada('CA04.03a',x*x*s.exp(3*x),x,s.exp(3*x)*(2*x+3*x*x));derivada('CA04.03b',s.log(1+x*x),x,2*x/(1+x*x))
derivada('CA04.11',x*x*s.sin(1/x),x,2*x*s.sin(1/x)-s.cos(1/x))
derivada('CA05.09',x*(12-2*x)**2,x,(12-2*x)*(12-6*x))
derivada('CA05.10',2*s.pi*r*r+32*s.pi/r,r,4*s.pi*r-32*s.pi/r**2)
derivada('CA05.15',x/(1+x*x),x,(1-x*x)/(1+x*x)**2)
check('CA05.12',s.sqrt(8**2+36)+s.sqrt(12**2+81),25)
check('CA05.22',s.diff(x-(2+s.pi/2)*x*x,x).subs(x,1/(4+s.pi)),0)
# Integrales de una variable y geometría.
for id_,f,lo,hi,out in [
 ('CA03.23',N*x*(1-x*x)**N,0,1,N/(2*(N+1))),
 ('CA06.01',x,0,1,R(1,2)),('CA06.02',x*x,0,1,R(1,3)),('CA06.03',1/(1+x),0,1,s.log(2)),
 ('CA06.06a',1/s.sqrt(x),1,4,2),('CA06.06b',s.cos(x),0,s.pi/2,1),
 ('CA07.02',x*s.exp(x),0,1,1),('CA07.04',s.sin(x)**3*s.cos(x),0,s.pi/2,R(1,4)),
 ('CA07.05',x-x*x,0,1,R(1,6)),('CA07.06',s.pi*x**4,0,1,s.pi/5),
 ('CA07.10',s.sqrt(1-x*x),0,1,s.pi/4),('CA07.11',2*s.sqrt(1-x*x),R(1,2),1,s.pi/3-s.sqrt(3)/4),
 ('CA07.12',2*s.pi*x*(x-x*x),0,1,s.pi/6),('CA07.13',(1+s.cos(x))**2/2,0,2*s.pi,3*s.pi/2),
 ('CA07.14',s.cos(3*x)**2/2,-s.pi/6,s.pi/6,s.pi/12),('CA07.15',s.sqrt(1+x),0,3,R(14,3)),
 ('CA07.17',2*s.pi*s.sqrt(2)*x,0,1,s.pi*s.sqrt(2)),
 ('CA07.20a',s.sin(x)**4,0,s.pi/2,3*s.pi/16),('CA07.20b',s.sin(x)**5,0,s.pi/2,R(8,15)),
 ('CA07.22',x*s.sin(x)*s.cos(x),0,s.pi/2,s.pi/8),
 ('SCA1.4',2*x-x*x,0,2,R(4,3)),('SCA3.4',x*s.cos(x*x),0,1,s.sin(1)/2),
 ('SAL3.5',(x-R(1,2))**2,0,1,R(1,12))]:integral(id_,f,[(x,lo,hi)],out)
derivada('CA07.01',s.sin(x*x),x,2*x*s.cos(x*x))
derivada('CA07.03',s.log((x-1)/(x+1))/2,x,1/(x*x-1))
derivada('CA07.23',s.tan(x/2),x,1/(1+s.cos(x)))
for k in range(5):integral('CA07.21',x**k*s.log(x),[(x,0,1)],-R(1,(k+1)**2))
check('CA08.01',s.summation(R(2,3)**N,(N,0,s.oo)),3)
check('CA08.02',s.summation(1/(N*(N+2)),(N,1,s.oo)),R(3,4))
check('CA08.17',s.summation(N/2**N,(N,1,s.oo)),2)
check('CA08.20 polinomio',R(1,2)-R(1,2)**3/6,R(23,48));assert abs(s.sin(R(1,2))-R(23,48))<R(1,3840)
# Varias variables: jacobianos, hessianas, restricciones e integrales.
f=x*x*y+s.exp(y);check('CV02.01',s.Matrix([s.diff(f,x),s.diff(f,y)]).subs({x:1,y:0}).dot(s.Matrix([R(3,5),R(4,5)])),R(8,5))
check('CV02.02',s.Matrix([x*x-y,x*y]).jacobian([x,y]).subs({x:1,y:2}),s.Matrix([[2,-1],[2,1]]))
check('CV02.06',s.hessian(x**3+x*y*y,[x,y]),s.Matrix([[6*x,2*y],[2*y,2*x]]))
check('CV02.07',5+R(3,5)*R(3,100)-R(4,5)*R(4,100),R(2493,500))
check('CV03.01',x*x+2*y*y-2*x+4*y,(x-1)**2+2*(y+1)**2-3)
for a,expected in [(1,s.diag(6,2)),(-1,s.diag(-6,2))]:check('CV03.07',s.hessian(x**3-3*x+y*y,[x,y]).subs(x,a),expected)
H=x*x+x*y+y*y-3; yp=-s.diff(H,x)/s.diff(H,y)
ypp=-(s.diff(H,x,2)+2*s.diff(H,x,y)*yp+s.diff(H,y,2)*yp**2)/s.diff(H,y)
check('CV04.04 primera',yp.subs({x:1,y:1}),-1);check('CV04.04 segunda',ypp.subs({x:1,y:1}),-R(2,3))
check('CV04.05',s.Matrix([[1,1],[2,1]]).inv(),s.Matrix([[-1,1],[2,-1]]))
check('CV04.07',s.Matrix([r*s.cos(t),r*s.sin(t)]).jacobian([r,t]).det(),r)
check('CV04.09',s.Matrix([s.exp(x)*s.cos(y),s.exp(x)*s.sin(y)]).jacobian([x,y]).det(),s.exp(2*x))
check('CV04.15',s.Matrix([2,2,-2]).cross(s.Matrix([1,1,1])),s.Matrix([4,-4,0]))
for id_,f,lims,out in [
 ('CV05.01',x+y,[(y,0,2),(x,0,1)],3),('CV05.02',1,[(y,0,2-x),(x,0,2)],2),
 ('CV05.03',r**3,[(r,0,1),(t,0,2*s.pi)],s.pi/2),('CV05.04',1-x-y,[(y,0,1-x),(x,0,1)],R(1,6)),
 ('CV05.05',x*y*z,[(x,0,1),(y,0,1),(z,0,1)],R(1,8)),
 ('CV05.08',y*s.exp(y*y),[(y,0,1)],(s.E-1)/2),('CV05.09',x*y,[(y,x*x,x),(x,0,1)],R(1,24)),
 ('CV05.10',u/2,[(u,0,2),(v,0,2)],2),('CV05.11',r*(4-r*r),[(r,0,2),(t,0,2*s.pi)],8*s.pi),
 ('CV05.14',r*r*s.sin(t),[(r,0,1),(t,0,s.pi/4),(u,0,2*s.pi)],2*s.pi*(1-1/s.sqrt(2))/3),
 ('CV05.15 masa',x+y,[(x,0,1),(y,0,1)],1),('CV05.15 momento',x*(x+y),[(x,0,1),(y,0,1)],R(7,12)),
 ('CV05.20',s.exp(-r*r)*r,[(r,0,s.oo),(t,0,2*s.pi)],s.pi),
 ('CV06.01',2*s.sqrt(2)*t,[(t,0,1)],s.sqrt(2)),('CV06.02',4*t,[(t,0,1)],2),
 ('CV06.10',3*r**3,[(r,0,1),(t,0,2*s.pi)],3*s.pi/2),
 ('CV06.15',2*(x+y+z),[(x,0,1),(y,0,1),(z,0,1)],3),
 ('CV06.17',(1-r*r)*r,[(r,0,1),(t,0,2*s.pi)],s.pi/2),
 ('CV06.24',4*z*r,[(r,0,1),(t,0,2*s.pi),(z,0,2)],8*s.pi),
 ('SCA4.3',r**3,[(r,1,2),(t,0,2*s.pi)],15*s.pi/2)]:integral(id_,f,lims,out)
f=(x*x-y*y)/(x*x+y*y)**2
check('CV05.22 primitiva y',s.diff(y/(x*x+y*y),y),f);check('CV05.22 primitiva x',s.diff(-x/(x*x+y*y),x),f)
rad,altura=s.symbols('rad altura',positive=True)
integral('CV05.23',4*(rad**2-z*z),[(z,-rad,rad)],16*rad**3/3)
integral('CV05.24',s.pi*(altura**2/4-z*z),[(z,-altura/2,altura/2)],s.pi*altura**3/6)
F=s.Matrix([x*y,y*z,z*x]);curl=s.Matrix([s.diff(F[2],y)-s.diff(F[1],z),s.diff(F[0],z)-s.diff(F[2],x),s.diff(F[1],x)-s.diff(F[0],y)])
check('CV06.04 rotacional',curl,s.Matrix([-y,-z,-x]))
check('CV06.12',s.diff(x/(x*x+y*y),x)-s.diff(-y/(x*x+y*y),y),0)
# Simulacros: matrices, coordenadas y cuentas adicionales.
A=s.Matrix([[4,1],[2,3]])
for k in [0,1,2,5]:check('SAL1.4',A**k,s.Matrix([[2*5**k+2**k,5**k-2**k],[2*5**k-2*2**k,5**k+2*2**k]])/3)
A=s.Matrix([[1,1,0],[0,1,0],[0,0,2]]);check('SAL3.3',A.inv(),(A*A-4*A+5*s.eye(3))/2)
A=s.Matrix([[3,2],[2,3]]);Q=s.Matrix([[1,1],[1,-1]])/s.sqrt(2);check('SAL4.5',Q.T*A*Q,s.diag(5,1))
check('SCA1.5',24*x-2*x*x,72-2*(x-6)**2)
check('SCA2.4',s.diff(s.pi*x**3/12,x).subs(x,2)*2,2*s.pi)
check('SCA4.4',s.sqrt(15**2+10**2),5*s.sqrt(13))
check('SCA4.5',(-(2*x+y)/(x+2*y)).subs({x:1,y:2}),-R(4,5))
check('SCA5.3',x*x+x*y+y*y,(x+y/2)**2+3*y*y/4)
resultado={'comprobaciones':len(hechos),'identificadores':sorted(set(hechos)), 'alcance':'Cálculos simbólicos seleccionados, familias de fórmulas y ejemplos; no validación formal de todas las demostraciones.'}
p=Path(__file__).with_name('calculos-verificados.json');p.write_text(json.dumps(resultado,ensure_ascii=False,indent=2)+'\n')
print(f'{len(hechos)} comprobaciones simbólicas correctas; {len(set(hechos))} identificadores.')
