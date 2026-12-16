#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED02
(Ecuaciones lineales de primer orden).

Ejecutar:
  /private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python herramientas/checks/ED02.py

Imprime "OK ED02.kk: <qué se comprobó>" por comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (Function, Symbol, symbols, Eq, exp, sin, cos, tan, sec, log, sqrt, pi,
                   Rational, oo, diff, integrate, simplify, limit, dsolve, checkodesol,
                   Integral, S)

x, t, s = symbols("x t s", real=True)
c, c1, k = symbols("c c1 k", real=True)
n_ok = 0


def ok(id_, msg):
    global n_ok
    n_ok += 1
    print(f"OK {id_}: {msg}")


def es_cero(expr):
    return simplify(expr) == 0


def cumple(id_, ecuacion_residuo, msg):
    """ecuacion_residuo debe simplificar a 0."""
    assert es_cero(ecuacion_residuo), f"{id_}: residuo {simplify(ecuacion_residuo)} != 0 ({msg})"
    ok(id_, msg)


# ---------------------------------------------------------------- ED02.01
y = 2*x - 1 + c*exp(-2*x)
cumple("ED02.01", diff(y, x) + 2*y - 4*x, "(a) y = 2x - 1 + c e^{-2x} resuelve y' + 2y = 4x")
assert simplify(integrate(4*x*exp(2*x), x) - (2*x*exp(2*x) - exp(2*x))) == 0
ok("ED02.01", "(a) integral: int 4x e^{2x} dx = (2x - 1) e^{2x}")
assert simplify(exp(integrate(2, x)) - exp(2*x)) == 0
ok("ED02.01", "(a) factor integrante mu = e^{2x}")

y = (x + 1)**4 + c*(x + 1)**2
cumple("ED02.01", (x + 1)*diff(y, x) - 2*y - 2*(x + 1)**4, "(b) y = (x+1)^4 + c(x+1)^2 resuelve (x+1) y' - 2y = 2(x+1)^4")
xp = Symbol("xp", positive=True)
assert simplify(exp(integrate(-2/(xp + 1), xp)) - (xp + 1)**(-2)) == 0
ok("ED02.01", "(b) factor integrante mu = (x+1)^{-2} en (-1, inf)")
assert simplify((x + 1)**(-2)*2*(x + 1)**3 - 2*(x + 1)) == 0 and simplify(integrate(2*(x + 1), x) - ((x + 1)**2 - 1)) == 0
ok("ED02.01", "(b) mu g = 2(x+1), integral (x+1)^2 + cte")

y = sin(x) + c*cos(x)
cumple("ED02.01", diff(y, x) + tan(x)*y - sec(x), "(c) y = sin x + c cos x resuelve y' + (tan x) y = sec x")
# factor integrante sec x en (-pi/2, pi/2): int tan = -ln(cos x)
assert simplify(diff(-log(cos(x)), x) - tan(x)) == 0
ok("ED02.01", "(c) int tan x dx = -ln(cos x), mu = sec x")
assert simplify(integrate(sec(x)**2, x) - tan(x)) == 0
ok("ED02.01", "(c) int sec^2 x dx = tan x")

# ---------------------------------------------------------------- ED02.02
y = 1 + 2/(1 + x**2)
cumple("ED02.02", (1 + x**2)*diff(y, x) + 2*x*y - 2*x, "(a) y = 1 + 2/(1+x^2) resuelve (1+x^2) y' + 2xy = 2x")
assert y.subs(x, 0) == 3
ok("ED02.02", "(a) y(0) = 3")
assert simplify(y - (x**2 + 3)/(x**2 + 1)) == 0
ok("ED02.02", "(a) (x^2 + 3)/(x^2 + 1) = 1 + 2/(x^2 + 1)")
assert limit(y, x, oo) == 1
ok("ED02.02", "(a) lim y = 1 cuando x -> inf")

y = x**4 + x**3
cumple("ED02.02", x*diff(y, x) - 3*y - x**4, "(b) y = x^4 + x^3 resuelve x y' - 3y = x^4")
assert y.subs(x, 1) == 2
ok("ED02.02", "(b) y(1) = 2")
ygen = x**4 + c*x**3
cumple("ED02.02", x*diff(ygen, x) - 3*ygen - x**4, "(b) solución general y = x^4 + c x^3")
assert simplify(exp(integrate(-3/xp, xp)) - xp**(-3)) == 0
ok("ED02.02", "(b) factor integrante mu = x^{-3} en (0, inf)")

# ---------------------------------------------------------------- ED02.03
yv = Symbol("yv", real=True)  # aquí y es la variable independiente
X = c*exp(yv) - yv**2 - 2*yv - 2
cumple("ED02.03", diff(X, yv) - X - yv**2, "(a) x(y) = c e^y - y^2 - 2y - 2 resuelve dx/dy = x + y^2")
assert simplify(integrate(-yv**2*exp(-yv), yv) - (yv**2 + 2*yv + 2)*exp(-yv)) == 0
ok("ED02.03", "(a) int -y^2 e^{-y} dy = (y^2 + 2y + 2) e^{-y}")
# PVI: pasa por (x, y) = (-2, 0)
assert X.subs({yv: 0, c: 0}) == -2
ok("ED02.03", "(b) con c = 0 la curva pasa por (-2, 0)")
xm = Symbol("xm", real=True)
Y = -1 + sqrt(-1 - xm)
res = (xm + Y**2)*diff(Y, xm) - 1
assert simplify(res.subs(xm, -5)) == 0 and simplify(res) == 0
ok("ED02.03", "(b) y = -1 + sqrt(-1 - x) resuelve (x + y^2) y' = 1 en x < -1")
assert Y.subs(xm, -2) == 0
ok("ED02.03", "(b) y(-2) = 0")
assert simplify((xm + Y**2) - (-2*sqrt(-1 - xm))) == 0
ok("ED02.03", "(c) x + y^2 = -2 sqrt(-1 - x), se anula en x = -1")

# ---------------------------------------------------------------- ED02.04
kx = exp(x)*(sin(x) - cos(x))
cumple("ED02.04", diff(kx, x) - 2*exp(x)*sin(x), "(b) k(x) = e^x (sin x - cos x) cumple k' = 2 e^x sin x")
yp = sin(x) - cos(x)
cumple("ED02.04", diff(yp, x) + yp - 2*sin(x), "(b) y_p = sin x - cos x resuelve y' + y = 2 sin x")
ygen = sin(x) - cos(x) + c*exp(-x)
cumple("ED02.04", diff(ygen, x) + ygen - 2*sin(x), "(c) solución general y = sin x - cos x + c e^{-x}")
assert simplify(integrate(2*exp(x)*sin(x), x) - kx) == 0
ok("ED02.04", "(c) factor integrante: int 2 e^x sin x dx = e^x (sin x - cos x)")
f = Function("y")
sol = dsolve(Eq(f(x).diff(x) + f(x), 2*sin(x)), f(x))
assert simplify(sol.rhs.subs("C1", c) - ygen) == 0
ok("ED02.04", "(c) coincide con dsolve")

# ---------------------------------------------------------------- ED02.05
# (c) contraejemplo: y' + y = 1, y1 = y2 = 1
y1 = S(1)
cumple("ED02.05", diff(y1, x) + y1 - 1, "(c) y1 = 1 resuelve y' + y = 1")
suma = y1 + y1
assert simplify(diff(suma, x) + suma - 1) == 1  # residuo 1, NO es solución
ok("ED02.05", "(c)(i) y1 + y2 = 2 NO resuelve y' + y = 1 (residuo 1)")
prom = (y1 + y1)/2
cumple("ED02.05", diff(prom, x) + prom - 1, "(c)(ii) (y1 + y2)/2 sí resuelve")
# (d)
p = 2*x
g = 1 + 2*x**2
for nombre, yy in [("y1 = x", x), ("y2 = x + e^{-x^2}", x + exp(-x**2))]:
    cumple("ED02.05", diff(yy, x) + p*yy - g, f"(d) {nombre} resuelve y' + 2xy = 1 + 2x^2")
h = exp(-x**2)
assert simplify(-diff(h, x)/h - 2*x) == 0
ok("ED02.05", "(d) p = -(e^{-x^2})'/e^{-x^2} = 2x")
y = x + 5*exp(-x**2)
cumple("ED02.05", diff(y, x) + p*y - g, "(d) y = x + 5 e^{-x^2} resuelve la ecuación")
assert y.subs(x, 0) == 5
ok("ED02.05", "(d) y(0) = 5")

# ---------------------------------------------------------------- ED02.06
ygen = (x**2 + c)/(x - 1)
cumple("ED02.06", (x - 1)*diff(ygen, x) + ygen - 2*x, "(a) y = (x^2 + c)/(x - 1) resuelve (x-1) y' + y = 2x")
ya = (x**2 + 1)/(x - 1)
assert ya.subs(x, 2) == 5
ok("ED02.06", "(a) y(2) = 5 da c = 1")
yb = (x**2 + 3)/(x - 1)
assert yb.subs(x, 0) == -3
ok("ED02.06", "(a) y(0) = -3 da c = 3")
yc = x + 1
cumple("ED02.06", (x - 1)*diff(yc, x) + yc - 2*x, "(b) y = x + 1 resuelve la ecuación en todo R")
assert yc.subs(x, 1) == 2
ok("ED02.06", "(b) y(1) = 2")
assert simplify(ygen.subs(c, -1) - (x + 1)) == 0
ok("ED02.06", "(b) c = -1 da y = x + 1")
assert limit(ygen.subs(c, 2), x, 1, "+") in (oo, -oo)
ok("ED02.06", "(b) con c != -1 la solución explota en x = 1")
ygen2 = x**3 + c*x**2
cumple("ED02.06", x*diff(ygen2, x) - 2*ygen2 - x**3, "(c) y = x^3 + c x^2 resuelve x y' - 2y = x^3 en R para toda c")
assert ygen2.subs(x, 0) == 0
ok("ED02.06", "(c) toda solución pasa por (0, 0)")
assert simplify(exp(integrate(-2/xp, xp)) - xp**(-2)) == 0
ok("ED02.06", "(c) factor integrante x^{-2}")
h = Symbol("h", real=True)
c2 = Symbol("c2", real=True)
assert limit(((h**3 + c*h**2) - 0)/h, h, 0) == 0 and limit(((h**3 + c2*h**2) - 0)/h, h, 0) == 0
ok("ED02.06", "(c) la pegada x^3 + c1 x^2 | x^3 + c2 x^2 es derivable en 0 con y'(0) = 0")
# en x = 0 la ecuación obliga y(0) = 0
y0s = Symbol("y0s", real=True)
assert sp.solve(Eq(0*Symbol("yp0") - 2*y0s, 0), y0s) == [0]
ok("ED02.06", "(c) en x = 0: -2 y(0) = 0, así que y(0) = 1 es imposible")
# (b) en x = 1 la ecuación obliga y(1) = 2; y (x^2 + c)/(x-1) acotada cerca de 1 solo si c = -1
assert sp.solve(Eq(1 + c, 0), c) == [-1]
ok("ED02.06", "(b) acotada cerca de 1 exige 1 + c = 0")
assert simplify((x - 1)*diff(ya, x) + ya - 2*x) == 0 and simplify((x - 1)*diff(yb, x) + yb - 2*x) == 0
ok("ED02.06", "(a) las soluciones de los PVI resuelven la ecuación")

# ---------------------------------------------------------------- ED02.07
# (a) fórmula general con p, g funciones arbitrarias
pf, gf = Function("p"), Function("g")
x0, y0 = symbols("x0 y0", real=True)
P = Integral(pf(s), (s, x0, x))
Yf = exp(-P)*(y0 + Integral(exp(Integral(pf(s), (s, x0, s))) * gf(s), (s, x0, x)))
# derivamos: sympy maneja d/dx de integrales con límite variable
u = Symbol("u", real=True)
Pu = Integral(pf(u), (u, x0, x))
Yf = exp(-Pu)*(y0 + Integral(exp(Integral(pf(u), (u, x0, s)))*gf(s), (s, x0, x)))
resid = diff(Yf, x) + pf(x)*Yf - gf(x)
resid = simplify(resid)
assert resid == 0, resid
ok("ED02.07", "(a) y = e^{-P}(y0 + int_{x0}^x e^{P(s)} g(s) ds) resuelve y' + p y = g (p, g simbólicas)")
assert simplify(Yf.subs(x, x0)) == y0
ok("ED02.07", "(a) y(x0) = y0")
# (c) contraste no lineal
y = 1/(1 - x)
cumple("ED02.07", diff(y, x) - y**2, "(c) y = 1/(1-x) resuelve y' = y^2")
assert y.subs(x, 0) == 1 and limit(y, x, 1, "-") == oo
ok("ED02.07", "(c) y(0) = 1 y explota cuando x -> 1^-")
# (d)
y = exp(-x**2)*Integral(exp(s**2), (s, 0, x))
cumple("ED02.07", diff(y, x) + 2*x*y - 1, "(d) y = e^{-x^2} int_0^x e^{s^2} ds resuelve y' + 2xy = 1")
assert simplify(y.subs(x, 0)) == 0
ok("ED02.07", "(d) y(0) = 0")
for xv in [Rational(1, 10), Rational(1, 2), 1, 2, 3]:
    val = sp.N(y.subs(x, xv), 30)
    assert 0 < val < xv
ok("ED02.07", "(d) 0 < y(x) < x en x = 0.1, 0.5, 1, 2, 3 (numérico)")

# ---------------------------------------------------------------- ED02.08
y = 2 + exp(-x)/2 + c*exp(-3*x)
cumple("ED02.08", diff(y, x) + 3*y - 6 - exp(-x), "(a) y = 2 + e^{-x}/2 + c e^{-3x} resuelve y' + 3y = 6 + e^{-x}")
assert limit(y, x, oo) == 2 and Rational(6, 3) == 2
ok("ED02.08", "(a) toda solución tiende a 2 = L/a")
assert simplify(integrate(6*exp(3*x) + exp(2*x), x) - (2*exp(3*x) + exp(2*x)/2)) == 0
ok("ED02.08", "(a) int (6 e^{3x} + e^{2x}) dx = 2 e^{3x} + e^{2x}/2")
# cota usada en la demostración: e^{-ax} int_{x1}^x e^{as} ds <= 1/a
a, x1 = symbols("a x1", positive=True)
cota = simplify(exp(-a*x)*integrate(exp(a*s), (s, x1, x)))
assert simplify(cota - (1 - exp(-a*(x - x1)))/a) == 0
ok("ED02.08", "(a) e^{-ax} int_{x1}^x e^{as} ds = (1 - e^{-a(x-x1)})/a <= 1/a")

y = 2 - Rational(2, 3)*exp(-x) + c*exp(2*x)
cumple("ED02.08", diff(y, x) - 2*y + 4 - 2*exp(-x), "(b) y = 2 - (2/3) e^{-x} + c e^{2x} resuelve y' - 2y = -4 + 2e^{-x}")
assert simplify(integrate(-4*exp(-2*x) + 2*exp(-3*x), x) - (2*exp(-2*x) - Rational(2, 3)*exp(-3*x))) == 0
ok("ED02.08", "(b) int (-4 e^{-2x} + 2 e^{-3x}) dx = 2 e^{-2x} - (2/3) e^{-3x}")
assert y.subs({x: 0, c: 0}) == Rational(4, 3)
ok("ED02.08", "(b) la solución acotada tiene y(0) = 4/3")
assert limit(y.subs(c, 0), x, oo) == 2
ok("ED02.08", "(b) y con c = 0 tiende a 2")
assert limit(y.subs(c, 1), x, oo) == oo and limit(y.subs(c, -1), x, oo) == -oo
ok("ED02.08", "(b) con c != 0 la solución diverge")
# (c) ejemplo p = 1/(1+x)^2
p = 1/(1 + x)**2
Pex = integrate(p.subs(x, s), (s, 0, x))
assert simplify(Pex - (1 - 1/(1 + x))) == 0
ok("ED02.08", "(c) P(x) = int_0^x ds/(1+s)^2 = 1 - 1/(1+x)")
assert limit(Pex, x, oo) == 1
ok("ED02.08", "(c) int_0^inf p = 1 < inf")
yh = c*exp(-Pex)
cumple("ED02.08", diff(yh, x) + p*yh, "(c) y = c e^{-P} resuelve y' + p y = 0")
assert simplify(limit(yh, x, oo) - c*exp(-1)) == 0
ok("ED02.08", "(c) y -> c/e != 0")
assert p.subs(x, 0) == 1 and sp.solve(Eq(p, 0), x) == []
ok("ED02.08", "(c) p = 1/(1+x)^2 > 0 en [0, inf)")
Pinf = x**2
assert limit(exp(-Pinf), x, oo) == 0
ok("ED02.08", "(c) si P -> inf entonces e^{-P} -> 0 (ejemplo P = x^2)")
ya8 = 2 + exp(-x)/2 + c*exp(-3*x)
assert simplify(sp.integrate(Rational(6)*exp(3*s), (s, 0, x)) - 2*(exp(3*x) - 1)) == 0
ok("ED02.08", "(a) int_0^x e^{as} L ds = L(e^{ax} - 1)/a con a = 3, L = 6")

# ---------------------------------------------------------------- ED02.09
kk = log(2)/10
T = 20 + 60*exp(-kk*t)
cumple("ED02.09", diff(T, t) + kk*(T - 20), "(a) T = 20 + 60 e^{-kt} resuelve T' = -k(T - 20)")
Tgen = 20 + c*exp(-k*t)
cumple("ED02.09", diff(Tgen, t) + k*(Tgen - 20), "(a) solución general T = 20 + c e^{-kt}")
assert T.subs(t, 0) == 80
ok("ED02.09", "(a) T(0) = 80")
assert simplify(T.subs(t, 10) - 50) == 0
ok("ED02.09", "(a) T(10) = 50 con k = ln2/10")
assert simplify(T.subs(t, 20) - 35) == 0
ok("ED02.09", "(b) T(20) = 35")
assert simplify(T.subs(t, 30) - Rational(55, 2)) == 0
ok("ED02.09", "(b) T(30) = 27.5")
assert limit(T, t, oo) == 20
ok("ED02.09", "(c) T -> 20")

# ---------------------------------------------------------------- ED02.10
A = 20 - 10*exp(-t/20)
cumple("ED02.10", diff(A, t) - (1 - A/20), "(a) A = 20 - 10 e^{-t/20} resuelve A' = 1 - A/20")
assert A.subs(t, 0) == 10
ok("ED02.10", "(a) A(0) = 10")
assert limit(A, t, oo) == 20 and 100*Rational(1, 5) == 20
ok("ED02.10", "(a) A -> 20 = 100 L x (1/5) kg/L")
assert simplify(A.subs(t, 20*log(2)) - 15) == 0
ok("ED02.10", "(a) A(20 ln 2) = 15")
A = t*(t + 40)/(20 + t)
cumple("ED02.10", diff(A, t) - (2 - A/(20 + t)), "(b) A = t(t+40)/(20+t) resuelve A' = 2 - A/(20+t)")
assert A.subs(t, 0) == 0
ok("ED02.10", "(b) A(0) = 0")
assert simplify(exp(integrate(1/(20 + t), t)) - (20 + t)) == 0
ok("ED02.10", "(b) factor integrante mu = 20 + t")
assert simplify((2*t + 40)*(t + 20) - t*(t + 40) + t*(t + 40) - (2*t**2 + 80*t + 800)) == 0 and sp.expand(2*(t + 20)**2) == 2*t**2 + 80*t + 800
ok("ED02.10", "(b) numerador de A' + A/(t+20) es 2(t+20)^2")
assert 20 + 20 == 40
ok("ED02.10", "(b) V(20) = 40, el tanque se llena en t = 20")
A10 = 20 - 10*exp(-t/20)
sols = sp.solve(Eq(A10, 15), t)
assert len(sols) == 1 and simplify(sols[0] - 20*log(2)) == 0
ok("ED02.10", "(a) A = 15 solo en t = 20 ln 2")
assert simplify(integrate(2*(20 + t), t) - (40*t + t**2)) == 0
ok("ED02.10", "(b) int 2(20+t) dt = 40t + t^2")
assert A.subs(t, 20) == 30
ok("ED02.10", "(b) A(20) = 30 kg al llenarse (V = 40 L)")
assert Rational(30, 40) == Rational(3, 4)
ok("ED02.10", "(b) concentración final 3/4 kg/L")

# ---------------------------------------------------------------- ED02.11
v = 5*(1 - exp(-2*t))
cumple("ED02.11", 2*diff(v, t) - (20 - 4*v), "(a) v = 5(1 - e^{-2t}) resuelve 2v' = 20 - 4v")
assert v.subs(t, 0) == 0 and limit(v, t, oo) == 5
ok("ED02.11", "(a) v(0) = 0, velocidad terminal 5")
assert simplify(v.subs(t, log(2)/2) - Rational(5, 2)) == 0
ok("ED02.11", "(a) v = 5/2 en t = (ln 2)/2")
v0 = Symbol("v0", real=True)
vg = 5 + (v0 - 5)*exp(-2*t)
cumple("ED02.11", diff(vg, t) + 2*vg - 10, "(b) v = 5 + (v0 - 5) e^{-2t} resuelve v' + 2v = 10")
assert vg.subs(t, 0) == v0 and limit(vg, t, oo) == 5
ok("ED02.11", "(b) v(0) = v0 y v -> 5 para todo v0")
i = sin(t) - cos(t) + exp(-t)
cumple("ED02.11", diff(i, t) + i - 2*sin(t), "(c) i = sin t - cos t + e^{-t} resuelve i' + i = 2 sin t")
assert i.subs(t, 0) == 0
ok("ED02.11", "(c) i(0) = 0")
assert simplify(sin(t) - cos(t) - sqrt(2)*sin(t - pi/4)) == 0
ok("ED02.11", "(c) sin t - cos t = sqrt2 sin(t - pi/4)")
ig = sin(t) - cos(t) + c*exp(-t)
assert limit(ig - (sin(t) - cos(t)), t, oo) == 0
ok("ED02.11", "(d) i - i_est = c e^{-t} -> 0 para toda c")
i0 = Symbol("i0", real=True)
ig0 = sin(t) - cos(t) + (i0 + 1)*exp(-t)
cumple("ED02.11", diff(ig0, t) + ig0 - 2*sin(t), "(d) i = sin t - cos t + (i0+1) e^{-t} resuelve i' + i = 2 sin t")
assert simplify(ig0.subs(t, 0) - i0) == 0
ok("ED02.11", "(d) i(0) = i0")

# ---------------------------------------------------------------- ED02.12
r = Rational(1, 20)
A0 = Symbol("A0", real=True)
A = (A0 - 200)*exp(t/20) + 200
cumple("ED02.12", diff(A, t) - (r*A - 10), "(a) A = (A0 - 200) e^{t/20} + 200 resuelve A' = A/20 - 10")
assert A.subs(t, 0) == A0
ok("ED02.12", "(a) A(0) = A0")
assert Rational(10, 1)/r == 200
ok("ED02.12", "(a) equilibrio w/r = 200")
A100 = A.subs(A0, 100)
assert simplify(A100 - (200 - 100*exp(t/20))) == 0
ok("ED02.12", "(a) con A0 = 100: A = 200 - 100 e^{t/20}")
assert simplify(A100.subs(t, 20*log(2))) == 0
ok("ED02.12", "(a) se agota en T = 20 ln 2")
assert 100/10 == 10
ok("ED02.12", "(a) sin interés duraría 10 años")
A = 200*(exp(t/20) - 1)
cumple("ED02.12", diff(A, t) - (r*A + 10), "(b) A = 200(e^{t/20} - 1) resuelve A' = A/20 + 10")
assert A.subs(t, 0) == 0
ok("ED02.12", "(b) A(0) = 0")
assert simplify(A.subs(t, 20*log(3)) - 400) == 0
ok("ED02.12", "(b) llega a 400 en T = 20 ln 3")
assert 400/10 == 40
ok("ED02.12", "(b) sin interés tardaría 40 años")
# (c) fórmula general con d(t) simbólica y r simbólico
rr = Symbol("r", positive=True)
df = Function("d")
Ag = exp(rr*t)*(A0 + Integral(exp(-rr*s)*df(s), (s, 0, t)))
assert simplify(diff(Ag, t) - (rr*Ag + df(t))) == 0
ok("ED02.12", "(c) A = e^{rt}(A0 + int_0^t e^{-rs} d(s) ds) resuelve A' = rA + d(t)")
assert simplify(Ag.subs(t, 0)) == A0
ok("ED02.12", "(c) A(0) = A0")
# (d)
A = 10*t*exp(t/20)
cumple("ED02.12", diff(A, t) - (r*A + 10*exp(t/20)), "(d) A = 10 t e^{t/20} resuelve A' = A/20 + 10 e^{t/20}")
assert A.subs(t, 0) == 0
ok("ED02.12", "(d) A(0) = 0")
assert simplify(Ag.subs({rr: r, A0: 0}).replace(df, lambda z: 10*exp(z/20)).doit() - A) == 0
ok("ED02.12", "(d) coincide con la fórmula de (c)")

print(f"\nTodas las comprobaciones pasaron: {n_ok}")
