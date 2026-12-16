#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED04
(Existencia y unicidad).

Ejecutar:
  /private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python herramientas/checks/ED04.py

Imprime "OK ED04.kk: <qué se comprobó>" por comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (symbols, exp, sin, cos, tan, tanh, atan, log, sqrt, pi, E, Rational,
                   oo, diff, integrate, simplify, limit, series, factorial, Function, dsolve,
                   Eq, cbrt, Abs, nsimplify)

x, t, s = symbols("x t s", real=True)
n_ok = 0


def ok(id_, msg):
    global n_ok
    n_ok += 1
    print(f"OK {id_}: {msg}")


def cero(expr):
    return simplify(expr) == 0


def picard(f, x0, y0, n):
    """Iterantes de Picard y_0..y_n para y' = f(x, y)."""
    its = [sp.Integer(y0)]
    for _ in range(n):
        yn = its[-1]
        its.append(sp.expand(y0 + integrate(f(t, yn.subs(x, t)), (t, x0, x))))
    return its


# ---------------------------------------------------------------- ED04.01
y = symbols("y", real=True)
fa = x**2*sin(y) + exp(x)
assert cero(diff(fa, y) - x**2*cos(y))
# |x^2 cos y| <= 4 en [0,2]xR y el cociente tiende a 4
assert limit(Abs(4*sin(s))/Abs(s), s, 0) == 4
ok("ED04.01", "(a) f_y = x^2 cos y, cota 4 en [0,2]xR, constante 4 óptima (x=2)")
# (b) |y| lipschitz con L=1: comprobación numérica de la desigualdad del triángulo en una malla
import itertools
vals = [Rational(k, 3) for k in range(-9, 10)]
assert all(abs(abs(a) - abs(b)) <= abs(a - b) for a, b in itertools.product(vals, vals))
ok("ED04.01", "(b) ||y1|-|y2|| <= |y1-y2| (malla), L = 1")
fc = x*y**2
assert cero(diff(fc, y) - 2*x*y)
# máx |2xy| en [0,1]x[-3,3]
assert max(abs(2*a*b) for a in [0, 1] for b in [-3, 3]) == 6
n = symbols("n", positive=True, integer=True)
assert limit((fc.subs({x: 1, y: n}) - fc.subs({x: 1, y: 0}))/n, n, oo) == oo
ok("ED04.01", "(c) L = 6 en U1; en U2 el cociente con x=1, y1=n, y2=0 es n -> oo")
assert limit(sqrt(1/n**2)/(1/n**2), n, oo) == oo
ok("ED04.01", "(d) sqrt|y|: cociente con y1=1/n^2, y2=0 es n -> oo")

# ---------------------------------------------------------------- ED04.02
yb = 2*exp(x**2/2)
assert cero(2 + integrate(t*yb.subs(x, t), (t, 0, x)) - yb)
ok("ED04.02", "(b) y = 2 e^{x^2/2} satisface y = 2 + int_0^x t y(t) dt")
Y = Function("Y")
sol = dsolve(Eq(Y(x).diff(x), x*Y(x)), Y(x), ics={Y(0): 2})
assert cero(sol.rhs - yb)
ok("ED04.02", "(b) dsolve del PVI y' = xy, y(0)=2 coincide")
yc = exp(x) - x - 1
assert cero(integrate(yc.subs(x, t) + t, (t, 0, x)) - yc)
assert cero(integrate(x*exp(-x), x) + (x + 1)*exp(-x))
ok("ED04.02", "(c) y = e^x - x - 1 satisface y = int_0^x (y + t) dt; int x e^{-x} = -(x+1)e^{-x}")
yd = 1/(1 - x)
assert cero(diff(yd, x) - yd**2) and yd.subs(x, 0) == 1
assert cero(diff(1/yd, x) + 1)
ok("ED04.02", "(d) (1/y)' = -1 para y' = y^2; 1/y = 1 - x se anula en x = 1")

# ---------------------------------------------------------------- ED04.03
its = picard(lambda tt, yy: tt - yy, 0, 1, 4)
assert cero(its[1] - (1 - x + x**2/2))
assert cero(its[2] - (1 - x + x**2 - x**3/6))
assert cero(its[3] - (1 - x + x**2 - x**3/3 + x**4/24))
ok("ED04.03", "(a) y1, y2, y3 de Picard para y' = x - y, y(0)=1")
yex = x - 1 + 2*exp(-x)
assert cero(diff(yex, x) + yex - x) and yex.subs(x, 0) == 1
assert cero(integrate(x*exp(x), x) - (x - 1)*exp(x))
ok("ED04.03", "(b) y = x - 1 + 2e^{-x} resuelve el PVI")
tay = series(yex, x, 0, 5).removeO()
assert cero(tay - (1 - x + x**2 - x**3/3 + x**4/12))
assert cero(sp.Poly(tay - its[3], x).as_expr() - x**4/24)
ok("ED04.03", "(c) Taylor grado 4: coincide con y3 hasta x^3, difiere en x^4 (1/12 vs 1/24)")
for k in range(0, 5):
    Yk = x - 1 + 2*sum((-x)**j/factorial(j) for j in range(k + 1)) + (-1)**(k + 1)*x**(k + 1)/factorial(k + 1)
    assert cero(Yk - its[k])
ok("ED04.03", "(d) fórmula cerrada de y_n verificada para n = 0..4")
# paso inductivo simbólico: int_0^x S_n(-t) dt = 1 - S_{n+1}(-x) para n = 0..6
for k in range(0, 7):
    Sn = sum((-t)**j/factorial(j) for j in range(k + 1))
    Sn1 = sum((-x)**j/factorial(j) for j in range(k + 2))
    assert cero(integrate(Sn, (t, 0, x)) - (1 - Sn1))
ok("ED04.03", "(d) identidad int_0^x S_n(-t) dt = 1 - S_{n+1}(-x) (n = 0..6)")

# ---------------------------------------------------------------- ED04.04
b = symbols("b", positive=True)
phi = b/(1 + b**2)
assert cero(diff(phi, b) - (1 - b**2)/(1 + b**2)**2)
assert sp.solve(diff(phi, b), b) == [1] and phi.subs(b, 1) == Rational(1, 2)
ok("ED04.04", "(b) máx de b/(1+b^2) es 1/2 en b = 1")
its = picard(lambda tt, yy: 1 + yy**2, 0, 0, 3)
assert cero(its[1] - x) and cero(its[2] - (x + x**3/3))
assert cero(its[3] - (x + x**3/3 + 2*x**5/15 + x**7/63))
ok("ED04.04", "(c) y1 = x, y2 = x + x^3/3, y3 = x + x^3/3 + 2x^5/15 + x^7/63")
assert cero(diff(tan(x), x) - 1 - tan(x)**2)
tt7 = series(tan(x), x, 0, 8).removeO()
assert cero(tt7 - (x + x**3/3 + 2*x**5/15 + 17*x**7/315))
assert cero(sp.expand(tt7 - its[3]) - (17 - 5)*x**7/315)
assert limit(tan(x), x, pi/2, '-') == oo
ok("ED04.04", "(d) tan x resuelve; Taylor coincide con y3 hasta x^6; difiere en x^7; explota en pi/2")

# ---------------------------------------------------------------- ED04.05
al, be, x0 = symbols("alpha beta x0", real=True)
V = Function("V")
G = exp(-be*(x - x0))*V(x)
assert cero(diff(G, x) - exp(-be*(x - x0))*(V(x).diff(x) - be*V(x)))
ok("ED04.05", "(a) G' = e^{-beta(x-x0)}(V' - beta V)")
# caso de igualdad: u = alpha e^{beta(x-x0)} cumple u = alpha + beta int u
bp = symbols("bp", positive=True)
u = al*exp(bp*(x - x0))
assert cero(al + bp*integrate(u.subs(x, t), (t, x0, x)) - u)
ok("ED04.05", "(a) la cota de Gronwall es exacta para u = alpha e^{beta(x-x0)}")
# (d) 3t^2 <= L|t|^3 falla para |t| < 3/L; y = t^3 resuelve y' = 3 y^{2/3}
L = symbols("L", positive=True)
tp = symbols("tp", positive=True)
assert cero(diff(tp**3, tp) - 3*cbrt(tp**3)**2)
assert sp.solve(sp.Eq(3*tp**2, L*tp**3), tp) == [3/L]
ok("ED04.05", "(d) x^3 resuelve y'=3y^{2/3} (x>0); 3t^2 = L t^3 solo en t = 3/L")

# ---------------------------------------------------------------- ED04.06
y0s, z0s = symbols("y0 z0", real=True)
yy = y0s*exp(L*(t - x0)); zz = z0s*exp(L*(t - x0))
assert cero(diff(yy, t) - L*yy)
assert cero((yy - zz) - (y0s - z0s)*exp(L*(t - x0)))
ok("ED04.06", "(b) y' = Ly: |y - z| = |y0 - z0| e^{L(t-t0)} (igualdad)")
P = Rational(1, 2) + tanh(t/2)/2
Q = Rational(1, 2) + tanh(t/4)/4
assert cero((diff(P, t) - P*(1 - P)).rewrite(exp))
assert cero((diff(Q, t) - (Q*(1 - Q) - Rational(3, 16))).rewrite(exp))
assert P.subs(t, 0) == Rational(1, 2) and Q.subs(t, 0) == Rational(1, 2)
ok("ED04.06", "(c) P = 1/2 + tanh(t/2)/2 y Q = 1/2 + tanh(t/4)/4 resuelven sus PVI")
assert sp.solve(y*(1 - y) - Rational(3, 16), y) == [Rational(1, 4), Rational(3, 4)]
assert limit(P - Q, t, oo) == Rational(1, 4)
ok("ED04.06", "(c) equilibrios con cosecha 1/4, 3/4; lím (P - Q) = 1/4")
dPQ = sp.lambdify(t, P - Q)
cota = sp.lambdify(t, Rational(3, 16)*t*exp(t))
import numpy as np
ts = np.linspace(0, 20, 4001)
assert np.all(dPQ(ts) <= cota(ts) + 1e-15) and np.all(dPQ(ts) >= 0)
assert cero(series(P - Q, t, 0, 2).removeO() - 3*t/16)
assert abs(float(dPQ(1.0)) - 0.1698) < 1e-3 and abs(float(3*E/16) - 0.5097) < 1e-3
ok("ED04.06", "(c) 0 <= P - Q <= (3/16) t e^t en [0,20]; P - Q ~ 3t/16; valores en t = 1")

# ---------------------------------------------------------------- ED04.07
Mm, Ll, n_ = symbols("M L n", positive=True)
X = symbols("X", positive=True)  # X = |x - x0|
term = Mm*Ll**n_*X**(n_ + 1)/factorial(n_ + 1)
paso = Ll*integrate(term.subs(X, s), (s, 0, X))
assert cero(sp.gammasimp(paso - Mm*Ll**(n_ + 1)*X**(n_ + 2)/factorial(n_ + 2)))
ok("ED04.07", "(b) paso inductivo: L int_0^X M L^n s^{n+1}/(n+1)! ds = M L^{n+1} X^{n+2}/(n+2)!")
kk = symbols("k", integer=True, nonnegative=True)
h_ = symbols("h", positive=True)
assert cero(sp.summation((Mm/Ll)*(Ll*h_)**(kk + 1)/factorial(kk + 1), (kk, 0, oo)) - (Mm/Ll)*(exp(Ll*h_) - 1))
ok("ED04.07", "(c) suma de las cotas m_k = (M/L)(e^{Lh} - 1)")
cola = sp.summation(1/factorial(kk), (kk, 4, oo))
assert cero(cola - (E - Rational(8, 3)))
ok("ED04.07", "(e) M=2, L=2, h=1/2: cota sum_{k>=4} 1/k! = e - 8/3")
y3 = x + x**3/3 + 2*x**5/15 + x**7/63
err = sp.lambdify(x, sp.Abs(tan(x) - y3))
xs = np.linspace(-0.5, 0.5, 2001)
emax = max(err(xs))
assert emax <= float(E - Rational(8, 3)) and abs(emax - 3.44e-4) < 1e-5
ok("ED04.07", f"(e) error real máx |tan x - y3| en [-1/2,1/2] = {emax:.3e} <= e - 8/3")

# ---------------------------------------------------------------- ED04.08
y0p = symbols("y0", nonzero=True, real=True)
ya = y0p/(1 - y0p*x)
assert cero(diff(ya, x) - ya**2) and ya.subs(x, 0) == y0p
assert limit(ya.subs(y0p, 2), x, Rational(1, 2), '-') == oo
assert limit(ya.subs(y0p, -2), x, -Rational(1, 2), '+') == -oo
assert limit(ya.subs(y0p, 2), x, -oo) == 0 and limit(ya.subs(y0p, -2), x, oo) == 0
ok("ED04.08", "(a) y = y0/(1 - y0 x); explota en 1/y0 (ejemplos y0 = ±2)")
yb8 = 1/(4 - x**2)
assert cero(diff(yb8, x) - 2*x*yb8**2) and yb8.subs(x, 0) == Rational(1, 4)
assert limit(yb8, x, 2, '-') == oo and limit(yb8, x, -2, '+') == oo
ok("ED04.08", "(b) y = 1/(4 - x^2) en (-2,2)")
yc8 = 1/sqrt(1 - 2*x)
assert cero(diff(yc8, x) - yc8**3) and yc8.subs(x, 0) == 1
assert limit(yc8, x, Rational(1, 2), '-') == oo and limit(yc8, x, -oo) == 0
ok("ED04.08", "(c) y = 1/sqrt(1 - 2x) en (-oo, 1/2)")

# ---------------------------------------------------------------- ED04.09
c2 = symbols("c2", real=True)
xr = symbols("xr", real=True)
# tramo derecho: (x - c2)^3 con x > c2
w = symbols("w", positive=True)  # w = x - c2 > 0
assert cero(diff(w**3, w) - 3*cbrt(w**3)**2)
# tramo izquierdo: x - c1 = -w < 0; raíz cúbica real de (-w)^3 es -w
assert cero(diff((-w)**3, w)*(-1) - 3*(-w)**2)
assert limit(w**3/w, w, 0, '+') == 0
ok("ED04.09", "(a) tramos cúbicos resuelven y' = 3y^{2/3}; derivada 0 en los pegados")
assert cero(diff(3*w**Rational(2, 3), w) - 2*w**Rational(-1, 3))
Lp = symbols("Lp", positive=True)
assert sp.solve(sp.Eq(3*w**Rational(2, 3), Lp*w), w) == [27/Lp**3]
ok("ED04.09", "(b) f_y = 2 y^{-1/3}; 3 s^{2/3} <= L s falla para s < 27/L^3")
z = (x + 1)**3
assert cero(diff(z, x) - 3*((x + 1)**2)) and z.subs(x, 0) == 1
ok("ED04.09", "(c) z = (x+1)^3 resuelve (3(z^{1/3})^2 = 3(x+1)^2) con z(0) = 1")
bb = symbols("bb", real=True)
yd9 = (w)**2/4  # w = x - b > 0
assert cero(diff(yd9, w) - sqrt(yd9))
assert cero(diff(2*sqrt(yd9), w) - 1)
yneg = -(w)**2/4  # w = a - x > 0, d/dx = -d/dw
assert cero(-diff(yneg, w) - sqrt(-yneg))
ok("ED04.09", "(d) (x-b)^2/4 (x>b) y -(x-a)^2/4 (x<a) resuelven y' = sqrt|y|")

# ---------------------------------------------------------------- ED04.10
assert cero(diff(w**Rational(3, 2), w) - Rational(3, 2)*cbrt(w**Rational(3, 2)))
assert limit(w**Rational(3, 2)/w, w, 0, '+') == 0
ok("ED04.10", "(a) x^{3/2} resuelve y' = (3/2) y^{1/3} con derivada 0 en 0")
ye = -log(1 - x)
assert cero(diff(ye, x) - exp(ye)) and ye.subs(x, 0) == 0
assert limit(ye, x, 1, '-') == oo
ok("ED04.10", "(c) y = -ln(1 - x) resuelve y' = e^y, y(0) = 0, explota en x = 1")
yf = x/(1 + x)
assert cero(diff(yf, x) - (yf - 1)**2) and yf.subs(x, 0) == 0
assert cero(yf - (1 - 1/(1 + x))) and limit(yf, x, oo) == 1
ok("ED04.10", "(f) y = x/(1+x) resuelve y' = (y-1)^2, y(0)=0, y < 1")

# ---------------------------------------------------------------- ED04.11
A, B = symbols("A B", nonnegative=True)
fy = diff(y*cos(x*y) + sin(x), y)
assert cero(fy - (cos(x*y) - x*y*sin(x*y)))
ok("ED04.11", "(b) f_y = cos(xy) - xy sin(xy), continua")
# (c) comparaciones
zsup = 1/(1 - x)
assert cero(diff(zsup, x) - zsup**2)
zinf = tan(x + pi/4)
assert cero(diff(zinf, x) - (1 + zinf**2)) and cero(zinf.subs(x, 0) - 1)
assert limit(zinf, x, pi/4, '-') == oo
ok("ED04.11", "(c) comparación: 1/(1-x) explota en 1, tan(x + pi/4) explota en pi/4")
# numérico: tiempo de explosión de y' = x^2 + y^2, y(0) = 1 (vía w = arctan y)
# w = arctan y cumple w' = x^2 cos^2 w + sin^2 w (suave); y explota cuando w llega a pi/2
def rhs(xx, ww):
    return xx**2*np.cos(ww)**2 + np.sin(ww)**2
hh, xx, ww = 1e-5, 0.0, np.pi/4
while ww < np.pi/2:
    k1 = rhs(xx, ww); k2 = rhs(xx + hh/2, ww + hh*k1/2)
    k3 = rhs(xx + hh/2, ww + hh*k2/2); k4 = rhs(xx + hh, ww + hh*k3)
    ww += hh*(k1 + 2*k2 + 2*k3 + k4)/6; xx += hh
omega = xx
assert np.pi/4 <= omega <= 1 and abs(omega - 0.97) < 0.01
ok("ED04.11", f"(c) omega numérico = {omega:.4f} en [pi/4, 1]")

print(f"\nTotal: {n_ok} comprobaciones OK")
