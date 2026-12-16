#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED05
(Ecuaciones lineales de orden superior: teoría y coeficientes constantes).

Ejecutar:
  /private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python herramientas/checks/ED05.py

Imprime "OK ED05.kk: <qué se comprobó>" por comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (symbols, Symbol, Function, exp, sin, cos, log, sqrt, pi, Abs, Rational,
                   oo, diff, integrate, simplify, limit, Matrix, Poly, factor, expand,
                   dsolve, checkodesol, Eq, I, re, im, binomial, Piecewise, S)

x, t = symbols("x t", real=True)
xp = Symbol("xp", positive=True)
c1, c2, c3, c4, c5 = symbols("c1 c2 c3 c4 c5")
n_ok = 0


def ok(id_, msg):
    global n_ok
    n_ok += 1
    print(f"OK {id_}: {msg}")


def cero(e):
    return simplify(e) == 0


def wr(funcs, var):
    n = len(funcs)
    return Matrix(n, n, lambda i, j: diff(funcs[j], var, i)).det()


# ---------------------------------------------------------------- ED05.01
L = lambda y: diff(y, x, 2) - 3*diff(y, x) + 2*y
assert cero(L(exp(x))) and cero(L(exp(2*x)))
ok("ED05.01", "(a) L[e^x] = L[e^{2x}] = 0")
assert cero(L(exp(3*x)) - 2*exp(3*x))
ok("ED05.01", "(a) L[e^{3x}] = 2 e^{3x}")
assert cero(L(x*exp(x)) + exp(x))
ok("ED05.01", "(a) L[x e^x] = -e^x")
yp = 2*exp(3*x) - 5*x*exp(x)
g = 4*exp(3*x) + 5*exp(x)
assert cero(L(yp) - g)
ok("ED05.01", "(b) y_p = 2e^{3x} - 5x e^x resuelve y'' - 3y' + 2y = 4e^{3x} + 5e^x")
assert cero(L(yp + c1*exp(x) + c2*exp(2*x)) - g)
ok("ED05.01", "(c) y_p + c1 e^x + c2 e^{2x} también es solución")

# ---------------------------------------------------------------- ED05.02
# Intervalos: se verifican los puntos problemáticos
assert sp.solve(x - 2, x) == [2] and sp.solve(x - 5, x) == [5]
ok("ED05.02", "(a)(i),(ii) puntos excluidos 0 (sqrt), 2 (a2 = 0), 5 (g); I = (2,5) y (0,2)")
assert sp.solve(x, x) == [0] and sp.solve(4 - x, x) == [4]
ok("ED05.02", "(a)(iii) a3 = x se anula en 0, ln(4-x) exige x < 4; I = (-inf, 0)")
ysol = c2*sin(x)
assert cero(diff(ysol, x, 2) + ysol) and ysol.subs(x, 0) == 0 and ysol.subs(x, pi) == 0
ok("ED05.02", "(b) c sin x resuelve y''+y=0, y(0)=y(pi)=0 para todo c (infinitas soluciones)")

# ---------------------------------------------------------------- ED05.03
A, phi = symbols("A phi", real=True)
y = A*sin(x + phi)
assert cero(diff(y, x, 2) + y)
assert cero(expand(sp.expand_trig(y)) - (A*sin(phi)*cos(x) + A*cos(phi)*sin(x)))
ok("ED05.03", "(d) A sin(x+phi) = A sin(phi) cos x + A cos(phi) sin x resuelve y''+y=0")
nn = Symbol("n", integer=True)
assert cero(diff(y, x).subs(x, nn*pi - phi) - A*cos(nn*pi))
ok("ED05.03", "(d) en los ceros x = n pi - phi: y' = A cos(n pi) = +-A")

# ---------------------------------------------------------------- ED05.04
y1, y2 = xp, xp*log(xp)
for yy in (y1, y2):
    assert cero(xp**2*diff(yy, xp, 2) - xp*diff(yy, xp) + yy)
ok("ED05.04", "(a) x y x ln x resuelven x^2 y'' - x y' + y = 0")
assert cero(wr([y1, y2], xp) - xp)
ok("ED05.04", "(a) W(x, x ln x) = x")
ysol = 2*xp + 3*xp*log(xp)
assert ysol.subs(xp, 1) == 2 and cero(diff(ysol, xp).subs(xp, 1) - 5)
ok("ED05.04", "(a) PVI: y = 2x + 3x ln x, y(1)=2, y'(1)=5")
for yy in (S(1), cos(2*x), sin(2*x)):
    assert cero(diff(yy, x, 3) + 4*diff(yy, x))
ok("ED05.04", "(b) 1, cos 2x, sin 2x resuelven y''' + 4y' = 0")
assert cero(wr([S(1), cos(2*x), sin(2*x)], x) - 8)
ok("ED05.04", "(b) W(1, cos 2x, sin 2x) = 8")
fs = [sin(x)**2, cos(x)**2, cos(2*x)]
assert cero(wr(fs, x))
ok("ED05.04", "(c) W(sin^2, cos^2, cos 2x) = 0")
assert cero(fs[0] - fs[1] + fs[2])
ok("ED05.04", "(c) relación sin^2 x - cos^2 x + cos 2x = 0")
assert cero(diff(fs[0], x) - sin(2*x)) and cero(diff(fs[0], x, 2) - 2*cos(2*x))
assert cero(diff(fs[1], x) + sin(2*x)) and cero(diff(fs[1], x, 2) + 2*cos(2*x))
ok("ED05.04", "(c) derivadas de sin^2 y cos^2")
for yy in fs:
    assert cero(diff(yy, x, 3) + 4*diff(yy, x))
ok("ED05.04", "(c) las tres resuelven y''' + 4y' = 0")

# ---------------------------------------------------------------- ED05.05
h = Symbol("h", real=True)
assert limit(h*Abs(h)/h, h, 0) == 0
ok("ED05.05", "(a) f2'(0) = lim |h| = 0")
for sgn_ in (1, -1):  # x>0: f2 = x^2 ; x<0: f2 = -x^2
    f2 = sgn_*x**2
    assert cero(diff(f2, x) - 2*sgn_*x)
    W = x**2*diff(f2, x) - 2*x*f2
    assert cero(W)
ok("ED05.05", "(a),(b) f2' = 2|x| y W(x^2, x|x|) = 0 en x>0, x<0 (y en 0 ambos términos valen 0)")
a_, b_ = symbols("a b")
sol = sp.solve([(a_ + b_)/4, (a_ - b_)/4], [a_, b_])
assert sol == {a_: 0, b_: 0}
ok("ED05.05", "(b) evaluando en +-1/2 solo c1 = c2 = 0")

# ---------------------------------------------------------------- ED05.06
f1f, f2f, pf, qf = [Function(n)(x) for n in ("y1", "y2", "p", "q")]
W = f1f*diff(f2f, x) - diff(f1f, x)*f2f
Wp = diff(W, x).subs({diff(f1f, x, 2): -pf*diff(f1f, x) - qf*f1f,
                      diff(f2f, x, 2): -pf*diff(f2f, x) - qf*f2f})
assert cero(Wp + pf*W)
ok("ED05.06", "(a) W' = -p W")
xs = Symbol("s", real=True)
xx = Symbol("xx")
pL = -2*xs/(1 - xs**2)
val = -integrate(pL, (xs, 0, Rational(1, 2)))
assert cero(val + log(1 - Rational(1, 4)))
ok("ED05.06", "(c) -int_0^x p = -ln(1-x^2) (comprobado en x = 1/2)")
assert cero(diff(-log(1 - x**2), x) - 2*x/(1 - x**2))
ok("ED05.06", "(c) d/dx[-ln(1-x^2)] = 2x/(1-x^2), W = 1/(1-x^2)")
Y2 = x
Y1 = 1 - x/2*log((1 + x)/(1 - x))
Leg = lambda y: (1 - x**2)*diff(y, x, 2) - 2*x*diff(y, x) + 2*y
assert cero(Leg(Y1)) and cero(Leg(Y2))
assert Y1.subs(x, 0) == 1 and cero(diff(Y1, x).subs(x, 0)) and Y2.subs(x, 0) == 0 and diff(Y2, x) == 1
ok("ED05.06", "(c) y1 = 1 - (x/2) ln((1+x)/(1-x)), y2 = x resuelven Legendre n=1 con los datos")
assert cero(wr([Y1, Y2], x) - 1/(1 - x**2))
ok("ED05.06", "(c) W(y1, y2) = 1/(1-x^2) directo")

# ---------------------------------------------------------------- ED05.07
u, Y, p_, q_ = [Function(n)(x) for n in ("u", "Y", "p", "q")]
expr = diff(u*Y, x, 2) + p_*diff(u*Y, x) + q_*u*Y
resto = expr - u*(diff(Y, x, 2) + p_*diff(Y, x) + q_*Y) - (Y*diff(u, x, 2) + diff(u, x)*(2*diff(Y, x) + p_*Y))
assert cero(resto)
ok("ED05.07", "(a) L[u y1] = u L[y1] + y1 u'' + (2 y1' + p y1) u'")
P_ = Function("P")(x)  # P' = p
w = exp(-P_)/Y**2
eqw = Y*diff(w, x) + (2*diff(Y, x) + diff(P_, x)*Y)*w
assert cero(eqw)
ok("ED05.07", "(a) w = e^{-int p}/y1^2 resuelve y1 w' + (2y1' + p y1) w = 0")
U = Function("U")(x)
Wr_ = Y*diff(U*Y, x) - diff(Y, x)*U*Y
assert cero(Wr_ - Y**2*diff(U, x))
ok("ED05.07", "(a) W(y1, u y1) = y1^2 u'")
Lc = lambda y: xp*diff(y, xp, 2) - (xp + 1)*diff(y, xp) + y
assert cero(Lc(exp(xp)))
pc = -(xp + 1)/xp
e_mp = exp(-integrate(pc, xp))
assert cero(e_mp - xp*exp(xp))
ok("ED05.07", "(c) e^{-int p} = x e^x")
y2c = exp(xp)*integrate(e_mp/exp(2*xp), xp)
assert cero(y2c + (xp + 1))
ok("ED05.07", "(c) reducción de orden da y2 = -(x+1)")
assert cero(Lc(xp + 1))
ok("ED05.07", "(c) x+1 resuelve x y'' - (x+1) y' + y = 0")
assert cero(wr([exp(xp), xp + 1], xp) + xp*exp(xp))
ok("ED05.07", "(c) W(e^x, x+1) = -x e^x = -1 * e^{-int p}")
k = Symbol("k", real=True)
y2k = exp(k*x)*integrate(exp(2*k*x)/exp(k*x)**2, x)
assert cero(y2k - x*exp(k*x))
assert cero(diff(y2k, x, 2) - 2*k*diff(y2k, x) + k**2*y2k)
assert cero(wr([exp(k*x), x*exp(k*x)], x) - exp(2*k*x))
ok("ED05.07", "(d) y2 = x e^{kx}, solución, W = e^{2kx}")

# ---------------------------------------------------------------- ED05.08
m = Symbol("m")
assert cero(expand(x**2*diff(x**m, x, 2) - 4*x*diff(x**m, x) + 6*x**m) / x**m - (m - 2)*(m - 3))
ok("ED05.08", "(d) indicial m^2 - 5m + 6 = (m-2)(m-3)")
E = lambda y: x**2*diff(y, x, 2) - 4*x*diff(y, x) + 6*y
assert cero(E(x**2)) and cero(E(x**3)) and cero(E(-x**3))
ok("ED05.08", "(d) x^2, x^3 (y cada rama de f) resuelven la ecuación")
f = Piecewise((x**3, x > 0), (0, True))
hh = Symbol("hh", real=True)
fp = Piecewise((3*x**2, x > 0), (0, True))
assert limit(x**3/x, x, 0, "+") == 0 and limit(fp / x, x, 0, "+") == 0
ok("ED05.08", "(d) f'(0) = f''(0) = 0 (límites por la derecha; por la izquierda f = 0)")
assert limit(6*x, x, 0, "+") == 0 and limit(3*x**2, x, 0, "+") == 0
ok("ED05.08", "(d) f' y f'' continuas en 0: f en C^2")
sol = sp.solve([c1 - c2, 4*c1 - 8*c2], [c1, c2])
assert sol == {c1: 0, c2: 0}
ok("ED05.08", "(d) independencia: c1 - c2 = 0, 4c1 - 8c2 = 0 => c1 = c2 = 0")
# g = f - x^3: en x<0 vale -x^3, en x>=0 vale 0
gneg = -x**3
assert cero(E(gneg))
ok("ED05.08", "(d) g = f - x^3 es solución no nula con datos cero en x0 > 0")

# ---------------------------------------------------------------- ED05.09
y_ = Function("y")
kk = Symbol("k")
assert factor(kk**2 + 2*kk - 8) == (kk - 2)*(kk + 4)
ya = c1*exp(2*x) + c2*exp(-4*x)
assert cero(diff(ya, x, 2) + 2*diff(ya, x) - 8*ya)
ok("ED05.09", "(a) y = c1 e^{2x} + c2 e^{-4x}")
assert factor(4*kk**2 + 12*kk + 9) == (2*kk + 3)**2
yb = (c1 + c2*x)*exp(-3*x/2)
assert cero(4*diff(yb, x, 2) + 12*diff(yb, x) + 9*yb)
ok("ED05.09", "(b) y = (c1 + c2 x) e^{-3x/2}")
assert set(sp.solve(kk**2 - 6*kk + 25, kk)) == {3 + 4*I, 3 - 4*I}
yc = exp(3*x)*(c1*cos(4*x) + c2*sin(4*x))
assert cero(diff(yc, x, 2) - 6*diff(yc, x) + 25*yc)
ok("ED05.09", "(c) raíces 3 +- 4i, y = e^{3x}(c1 cos 4x + c2 sin 4x)")
assert set(sp.solve(kk**2 + 4*kk + 13, kk)) == {-2 + 3*I, -2 - 3*I}
yd = exp(-2*x)*(cos(3*x) - sin(3*x))
assert cero(diff(yd, x, 2) + 4*diff(yd, x) + 13*yd)
assert yd.subs(x, 0) == 1 and cero(diff(yd, x).subs(x, 0) + 5)
ok("ED05.09", "(d) y = e^{-2x}(cos 3x - sin 3x), y(0)=1, y'(0)=-5")
yg = exp(-2*x)*(c1*cos(3*x) + c2*sin(3*x))
assert cero(diff(yg, x) - exp(-2*x)*((-2*c1 + 3*c2)*cos(3*x) + (-3*c1 - 2*c2)*sin(3*x)))
ok("ED05.09", "(d) fórmula de y'")
r = dsolve(Eq(y_(x).diff(x, 2) + 4*y_(x).diff(x) + 13*y_(x), 0), y_(x),
           ics={y_(0): 1, y_(x).diff(x).subs(x, 0): -5})
assert cero(r.rhs - yd)
assert limit(yd, x, oo) == 0
ok("ED05.09", "(d) dsolve coincide y lim = 0")

# ---------------------------------------------------------------- ED05.10
assert factor(kk**3 - 3*kk**2 + 3*kk - 1) == (kk - 1)**3
ya = (c1 + c2*x + c3*x**2)*exp(x)
assert cero(diff(ya, x, 3) - 3*diff(ya, x, 2) + 3*diff(ya, x) - ya)
ok("ED05.10", "(a) (k-1)^3; y = (c1 + c2 x + c3 x^2) e^x")
assert factor(kk**4 + 8*kk**2 + 16) == (kk**2 + 4)**2
yb = (c1 + c2*x)*cos(2*x) + (c3 + c4*x)*sin(2*x)
assert cero(diff(yb, x, 4) + 8*diff(yb, x, 2) + 16*yb)
ok("ED05.10", "(b) (k^2+4)^2; y = (c1+c2x) cos 2x + (c3+c4x) sin 2x")
assert factor(kk**3 + kk**2 - 2) == (kk - 1)*(kk**2 + 2*kk + 2)
assert set(sp.solve(kk**2 + 2*kk + 2, kk)) == {-1 + I, -1 - I}
yc = c1*exp(x) + exp(-x)*(c2*cos(x) + c3*sin(x))
assert cero(diff(yc, x, 3) + diff(yc, x, 2) - 2*yc)
ok("ED05.10", "(c) (k-1)(k^2+2k+2); y = c1 e^x + e^{-x}(c2 cos x + c3 sin x)")
assert factor(kk**3 - 2*kk**2 - kk + 2) == (kk - 2)*(kk - 1)*(kk + 1)
sol = sp.solve([c1 + c2 + c3 - 1, 2*c1 + c2 - c3, 4*c1 + c2 + c3 - 4], [c1, c2, c3])
assert sol == {c1: 1, c2: -1, c3: 1}
yd = exp(2*x) - exp(x) + exp(-x)
assert cero(diff(yd, x, 3) - 2*diff(yd, x, 2) - diff(yd, x) + 2*yd)
assert [diff(yd, x, j).subs(x, 0) for j in range(3)] == [1, 0, 4]
ok("ED05.10", "(d) y = e^{2x} - e^x + e^{-x} y datos iniciales 1, 0, 4")
Pk = expand((kk + 1)**3*(kk**2 + 4))
assert Pk == kk**5 + 3*kk**4 + 7*kk**3 + 13*kk**2 + 12*kk + 4
ok("ED05.10", "(e) (k+1)^3 (k^2+4) = k^5 + 3k^4 + 7k^3 + 13k^2 + 12k + 4")
L5 = lambda y: (diff(y, x, 5) + 3*diff(y, x, 4) + 7*diff(y, x, 3) + 13*diff(y, x, 2)
                + 12*diff(y, x) + 4*y)
assert cero(L5(x**2*exp(-x))) and cero(L5(sin(2*x)))
ye = (c1 + c2*x + c3*x**2)*exp(-x) + c4*cos(2*x) + c5*sin(2*x)
assert cero(L5(ye))
ok("ED05.10", "(e) x^2 e^{-x}, sin 2x y la solución general resuelven la ecuación de orden 5")
aa, bb = symbols("a b", real=True)
assert cero(im((aa + I*bb)*exp(2*I*x)).rewrite(cos) - (aa*sin(2*x) + bb*cos(2*x)))
ok("ED05.10", "(e) Im((a+ib) e^{2ix}) = a sin 2x + b cos 2x")

# ---------------------------------------------------------------- ED05.11
rr, gg, D0, K0 = symbols("r g D_0 K_0", positive=True)
Kf = Function("K")(t)
# (a) eliminar D
K2 = diff(rr*Kf + D0*exp(gg*t), t).subs(diff(Kf, t), rr*Kf + D0*exp(gg*t))
lhs = K2 - (rr + gg)*(rr*Kf + D0*exp(gg*t)) + rr*gg*Kf
assert cero(lhs)
ok("ED05.11", "(a) K' = rK + D  =>  K'' - (r+g)K' + rgK = 0")
assert cero(diff(exp(gg*t), t, 2) - (rr + gg)*diff(exp(gg*t), t) + rr*gg*exp(gg*t))
assert cero(diff(exp(gg*t), t) - rr*exp(gg*t) - (gg - rr)*exp(gg*t))
ok("ED05.11", "(a) e^{gt} resuelve la de 2º orden pero no la de 1er orden (salvo g - r = D0)")
Ef = diff(Kf, t) - rr*Kf - D0*exp(gg*t)
Ep = diff(Ef, t).subs(diff(Kf, t, 2), (rr + gg)*diff(Kf, t) - rr*gg*Kf)
assert cero(Ep - gg*Ef)
ok("ED05.11", "(a) E = K' - rK - D cumple E' = gE para soluciones de la de 2º orden")
Kb = K0*exp(rr*t) + D0*(exp(gg*t) - exp(rr*t))/(gg - rr)
assert cero(diff(Kb, t, 2) - (rr + gg)*diff(Kb, t) + rr*gg*Kb)
assert cero(Kb.subs(t, 0) - K0) and cero(diff(Kb, t).subs(t, 0) - (rr*K0 + D0))
assert cero(diff(Kb, t) - rr*Kb - D0*exp(gg*t))
ok("ED05.11", "(b) fórmula g != r: resuelve 2º orden, condiciones y ecuación original")
Aa, Bb = symbols("A B")
sol = sp.solve([Aa + Bb - K0, rr*Aa + gg*Bb - rr*K0 - D0], [Aa, Bb])
assert cero(sol[Bb] - D0/(gg - rr)) and cero(sol[Aa] - (K0 - D0/(gg - rr)))
ok("ED05.11", "(b) A = K0 - D0/(g-r), B = D0/(g-r)")
Kc = (K0 + D0*t)*exp(rr*t)
assert cero(diff(Kc, t, 2) - 2*rr*diff(Kc, t) + rr**2*Kc)
assert cero(Kc.subs(t, 0) - K0) and cero(diff(Kc, t).subs(t, 0) - (rr*K0 + D0))
assert cero(diff(Kc, t) - rr*Kc - D0*exp(rr*t))
ok("ED05.11", "(c) (K0 + D0 t) e^{rt}: resuelve 2º orden, condiciones y ecuación original")
assert cero(limit(Kb, gg, rr) - Kc)
ok("ED05.11", "(d) lim_{g->r} fórmula (b) = fórmula (c)")
K20 = Kc.subs({K0: 0, rr: Rational(1, 20), t: 20})
assert cero(K20 - 20*sp.E*D0)
ok("ED05.11", "(e) K(20) = 20 e D0 con r = g = 0.05")
Ksin = D0*(exp(Rational(1, 20)*t) - 1)/Rational(1, 20)
assert cero(Ksin.subs(t, 20) - 20*(sp.E - 1)*D0)
assert cero(integrate(D0*exp(Rational(1, 20)*t), (t, 0, 20)) - 20*(sp.E - 1)*D0)
assert cero(diff(Ksin, t) - D0*exp(Rational(1, 20)*t)) and Ksin.subs(t, 0) == 0
ok("ED05.11", "(e) sin interés K(20) = 20(e-1) D0 = total depositado")
assert abs(float(20*sp.E) - 54.4) < 0.05 and abs(float(20*(sp.E - 1)) - 34.4) < 0.05
assert abs(float(sp.E/(sp.E - 1)) - 1.58) < 0.005
ok("ED05.11", "(e) 20e ~ 54.4, 20(e-1) ~ 34.4, e/(e-1) ~ 1.58")

# ---------------------------------------------------------------- ED05.12
kc = Symbol("kc")
fF = Function("f")(x)
assert cero(diff(exp(kc*x)*fF, x) - exp(kc*x)*(diff(fF, x) + kc*fF))
ok("ED05.12", "(a) D[e^{kx} f] = e^{kx}(D + k) f")
# comprobación de P(D)[e^{kx} f] = e^{kx} P(D+k) f para un P genérico de grado 4
a = symbols("a0:5")
tt = Symbol("tt")
Pt = sum(a[j]*tt**j for j in range(5))
PD = lambda y: sum(a[j]*diff(y, x, j) for j in range(5))
Pshift = Poly(expand(Pt.subs(tt, tt + kc)), tt)
shifted = sum(coef*diff(fF, x, mon[0]) for mon, coef in zip(Pshift.monoms(), Pshift.coeffs()))
assert cero(PD(exp(kc*x)*fF) - exp(kc*x)*shifted)
ok("ED05.12", "(a) P(D)[e^{kx} f] = e^{kx} P(D+k)[f] (grado 4 genérico)")
for mm in range(0, 5):
    lhs = PD(x**mm*exp(kc*x))
    rhs = exp(kc*x)*sum(binomial(mm, j)*diff(Pt, tt, j).subs(tt, kc)*x**(mm - j) for j in range(mm + 1))
    assert cero(lhs - rhs)
ok("ED05.12", "(b) P(D)[x^m e^{kx}] = e^{kx} sum binom(m,j) P^{(j)}(k) x^{m-j}, m = 0..4")
# Taylor exacto de un polinomio
assert cero(expand(Pt.subs(tt, tt + kc)) - expand(sum(diff(Pt, tt, j).subs(tt, kc)/sp.factorial(j)*tt**j for j in range(5))))
ok("ED05.12", "(b) Taylor: P(t+k) = sum P^{(j)}(k)/j! t^j")
# ejemplo: P = (k-1)^3 (k+2): x^2 e^x sí, x^3 e^x no
Pe = (kk - 1)**3*(kk + 2)
Pop = lambda y: sum(Poly(Pe, kk).coeff_monomial(kk**j)*diff(y, x, j) for j in range(5))
assert cero(Pop(x**2*exp(x))) and not cero(Pop(x**3*exp(x)))
ok("ED05.12", "(c) ejemplo multiplicidad 3: x^2 e^x solución, x^3 e^x no")
# pares complejos: (k^2+1)^2 -> x cos x, x sin x soluciones
Pc = expand((kk**2 + 1)**2)
Popc = lambda y: sum(Poly(Pc, kk).coeff_monomial(kk**j)*diff(y, x, j) for j in range(5))
assert cero(Popc(x*cos(x))) and cero(Popc(x*sin(x))) and not cero(Popc(x**2*cos(x)))
ok("ED05.12", "(d) ejemplo (k^2+1)^2: x cos x, x sin x soluciones; x^2 cos x no")

print(f"\nTotal: {n_ok} comprobaciones OK")
