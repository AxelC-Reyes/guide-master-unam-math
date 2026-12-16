#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED03
(Ecuaciones no lineales de primer orden).

Ejecutar:
  /private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python herramientas/checks/ED03.py

Imprime "OK ED03.kk: <qué se comprobó>" por comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (symbols, exp, sin, cos, tan, tanh, log, sqrt, pi, atan, asin,
                   Rational, oo, diff, integrate, simplify, limit, solve, Function, cbrt, Abs)

x, y, t, s, u, C, c, k = symbols("x y t s u C c k", real=True)
xp = symbols("xp", positive=True)
n_ok = 0


def ok(id_, msg):
    global n_ok
    n_ok += 1
    print(f"OK {id_}: {msg}")


def cero(expr, id_, msg):
    r = simplify(expr)
    if r != 0:
        r = simplify(sp.expand(expr.rewrite(exp)))
    assert r == 0, f"{id_}: residuo {r} != 0 ({msg})"
    ok(id_, msg)


def num_cero(expr, var, puntos, id_, msg):
    for p in puntos:
        v = sp.N(expr.subs(var, p), 30)
        assert abs(v) < 1e-20, f"{id_}: residuo {v} en {p} ({msg})"
    ok(id_, msg)


# ---------------------------------------------------------------- ED03.01
Y = tan(x**2 + pi/4)
cero(diff(Y, x) - 2*x*(1 + Y**2), "ED03.01", "(a) y = tan(x^2+pi/4) resuelve y' = 2x(1+y^2)")
assert Y.subs(x, 0) == 1
ok("ED03.01", "(a) y(0) = 1")
assert solve(sp.Eq(x**2 + pi/4, pi/2), x) == [-sqrt(pi)/2, sqrt(pi)/2]
ok("ED03.01", "(a) x^2 + pi/4 = pi/2 en x = ±sqrt(pi)/2")

cero(sp.apart(1/(y**2 - 1), y) - Rational(1, 2)*(1/(y - 1) - 1/(y + 1)), "ED03.01", "(b) fracciones parciales 1/(y^2-1)")
Yb = (1 + C*exp(2*x**3))/(1 - C*exp(2*x**3))
cero(diff(Yb, x) - 3*x**2*(Yb**2 - 1), "ED03.01", "(b) familia (1+Ce^{2x^3})/(1-Ce^{2x^3}) resuelve y' = 3x^2(y^2-1)")
assert simplify(Yb.subs(C, 0) - 1) == 0
ok("ED03.01", "(b) C = 0 da y = 1")
assert solve(sp.Eq(Yb, -1), C) == []
ok("ED03.01", "(b) y = -1 no está en la familia")
cero(Yb.subs(C, -1) + tanh(x**3), "ED03.01", "(c) y(0)=0: C=-1 da -tanh(x^3)")
Y3 = (2 + exp(2*x**3))/(2 - exp(2*x**3))
cero(Yb.subs(C, Rational(1, 2)) - Y3, "ED03.01", "(c) y(0)=3: C=1/2 da (2+e^{2x^3})/(2-e^{2x^3})")
assert Y3.subs(x, 0) == 3
x3 = (log(2)/2)**Rational(1, 3)
cero(exp(2*x3**3) - 2, "ED03.01", "(c) denominador se anula en x = (ln2/2)^{1/3}")
assert limit(Y3, x, x3, "-") == oo
ok("ED03.01", "(c) y -> +oo por la izquierda de (ln2/2)^{1/3}")

# ---------------------------------------------------------------- ED03.02
tt = symbols("tt", positive=True)
M = x**2 + 3*y**2
N = -2*x*y
cero(M.subs({x: tt*x, y: tt*y}, simultaneous=True) - tt**2*M, "ED03.02", "(a) M homogénea grado 2")
cero(N.subs({x: tt*x, y: tt*y}, simultaneous=True) - tt**2*N, "ED03.02", "(a) N homogénea grado 2")
cero((1 + 3*u**2)/(2*u) - u - (1 + u**2)/(2*u), "ED03.02", "(b) x u' = (1+u^2)/(2u)")
cero(integrate(2*u/(1 + u**2), u) - log(1 + u**2), "ED03.02", "(b) int 2u/(1+u^2) = ln(1+u^2)")
# implícita x^2 + y^2 = C x^3: derivada implícita coincide con la ecuación
F = x**2 + y**2 - C*x**3
yp_impl = -diff(F, x)/diff(F, y)
cero((yp_impl - (x**2 + 3*y**2)/(2*x*y)).subs(C, (x**2 + y**2)/x**3), "ED03.02", "(b) x^2+y^2 = Cx^3 satisface y' = (x^2+3y^2)/(2xy)")
Y = xp*sqrt(2*xp - 1)
cero(diff(Y, xp) - (xp**2 + 3*Y**2)/(2*xp*Y), "ED03.02", "(c) y = x sqrt(2x-1) resuelve la ecuación")
assert Y.subs(xp, 1) == 1
cero(diff(Y, xp) - (3*xp - 1)/sqrt(2*xp - 1), "ED03.02", "(c) y' = (3x-1)/sqrt(2x-1)")

# ---------------------------------------------------------------- ED03.03
Yc = x**3
num_cero(diff(Yc, x) - 3*cbrt(Yc**2), x, [Rational(1, 3), 2, 5], "ED03.03", "(a) y = x^3 resuelve y' = 3 y^{2/3} (x>0)")
num_cero(diff(Yc, x) - 3*(Abs(Yc)**Rational(2, 3)), x, [-3, Rational(-1, 2), Rational(1, 2), 4], "ED03.03", "(a) y = x^3: 3|x^3|^{2/3} = 3x^2 para x real")
cero(diff(3*xp**Rational(2, 3), xp) - 2*xp**Rational(-1, 3), "ED03.03", "(a) h'(y) = 2 y^{-1/3} para y > 0")
Y = 1/(1 - x)
cero(diff(Y, x) - Y**2, "ED03.03", "(c) y = 1/(1-x) resuelve y' = y^2")
assert Y.subs(x, 0) == 1 and limit(Y, x, 1, "-") == oo
ok("ED03.03", "(c) y(0)=1 y explota en x = 1")

# ---------------------------------------------------------------- ED03.04
uu = sin(log(xp) + c)
# en el intervalo donde cos(ln x + c) > 0, sqrt(1-sin^2) = cos
cero(xp*diff(xp*uu, xp) - (xp*uu + xp*cos(log(xp) + c)), "ED03.04", "(a) y = x sin(ln x + c): x y' = y + x cos(ln x + c)")
cero(diff(asin(u), u) - 1/sqrt(1 - u**2), "ED03.04", "(a) d/du arcsin u = 1/sqrt(1-u^2)")
Y = xp*sin(log(xp))
f = lambda X, Yv: (Yv + sqrt(X**2 - Yv**2))/X
num_cero(diff(Y, xp) - f(xp, Y), xp, [exp(Rational(-3, 2)), Rational(1, 2), 1, 2, exp(Rational(3, 2))], "ED03.04", "(b) y = x sin(ln x) resuelve la ecuación en (e^{-pi/2}, e^{pi/2})")
for Yl in (xp, -xp):
    cero(xp*diff(Yl, xp) - (Yl + sqrt(xp**2 - Yl**2)), "ED03.04", f"(c) y = {Yl} es solución en (0,oo)")
dY = diff(Y, xp)
cero(dY.subs(xp, exp(pi/2)) - 1, "ED03.04", "(d) Y'(e^{pi/2}-) = 1 = derivada de x")
cero(dY.subs(xp, exp(-pi/2)) + 1, "ED03.04", "(d) Y'(e^{-pi/2}+) = -1 = derivada de -x")
cero(Y.subs(xp, exp(pi/2)) - exp(pi/2), "ED03.04", "(d) continuidad en e^{pi/2}")
cero(Y.subs(xp, exp(-pi/2)) + exp(-pi/2), "ED03.04", "(d) continuidad en e^{-pi/2}")
assert sp.N(exp(pi)) > sp.N(exp(pi/2))
ok("ED03.04", "(e) Y(e^pi) = e^pi porque e^pi >= e^{pi/2}; Y(1)=0 distinta de y=x")

# ---------------------------------------------------------------- ED03.05
def exacta(M, N, f, id_, msg):
    cero(diff(M, y) - diff(N, x), id_, msg + ": M_y = N_x")
    cero(diff(f, x) - M, id_, msg + ": f_x = M")
    cero(diff(f, y) - N, id_, msg + ": f_y = N")


exacta(2*x*y, x**2 + 2*y, x**2*y + y**2, "ED03.05", "(a)")
Y = (sqrt(x**4 + 4) - x**2)/2
cero((x**2*y + y**2).subs(y, Y) - 1, "ED03.05", "(a) y explícita cumple x^2 y + y^2 = 1")
assert Y.subs(x, 0) == 1
cero(2*x*Y + (x**2 + 2*Y)*diff(Y, x), "ED03.05", "(a) y explícita resuelve M + N y' = 0")
cero(x**2 + 2*Y - sqrt(x**4 + 4), "ED03.05", "(a) N = sqrt(x^4+4) > 0 sobre la solución")
exacta(y*cos(x) + 2*x*exp(y), sin(x) + x**2*exp(y) - 1, y*sin(x) + x**2*exp(y) - y, "ED03.05", "(b)")
assert solve(sp.Eq(diff(k*x*y**2 + 3*x**2, y), diff(4*x**2*y - 1, x)).subs({x: 1, y: 1}), k) == [4]
ok("ED03.05", "(c) k = 4")
exacta(4*x*y**2 + 3*x**2, 4*x**2*y - 1, 2*x**2*y**2 + x**3 - y, "ED03.05", "(c)")

# ---------------------------------------------------------------- ED03.06
M, N = 3*x*y + 2*y**2, x**2 + 2*x*y
assert simplify(diff(M, y) - diff(N, x)) != 0
ok("ED03.06", "(a) no exacta")
cero((diff(M, y) - diff(N, x))/N - 1/x, "ED03.06", "(a) (M_y - N_x)/N = 1/x")
exacta(x*M, x*N, x**3*y + x**2*y**2, "ED03.06", "(a) con mu = x")
M, N = 2*x*y + y**2, 2*x**2 + 3*x*y
assert simplify(diff(M, y) - diff(N, x)) != 0
ok("ED03.06", "(b) no exacta")
q = simplify((diff(M, y) - diff(N, x))/N)
assert simplify(q.subs({x: 1, y: 0}) + 1) == 0 and simplify(q.subs({x: 1, y: 1}) + Rational(3, 5)) == 0
ok("ED03.06", "(b) (M_y-N_x)/N no depende solo de x (valores -1 y -3/5)")
cero((diff(N, x) - diff(M, y))/M - 1/y, "ED03.06", "(b) (N_x - M_y)/M = 1/y")
exacta(y*M, y*N, x**2*y**2 + x*y**3, "ED03.06", "(b) con mu = y")
assert (x**2*y**2 + x*y**3).subs({x: 1, y: 1}) == 2
ok("ED03.06", "(b) c = 2")

# ---------------------------------------------------------------- ED03.07
p, g = Function("p"), Function("g")
M, N = p(x)*y - g(x), sp.Integer(1)
cero((diff(M, y) - diff(N, x))/N - p(x), "ED03.07", "(b) (M_y - N_x)/N = p(x)")
mu = exp(sp.Integral(p(x), x))
cero(diff(mu*M, y) - diff(mu*N, x), "ED03.07", "(b) mu = e^{int p} hace exacta la lineal")
# (c) caso general con funciones homogéneas concretas de varios grados + identidad simbólica
Mf, Nf = Function("M")(x, y), Function("N")(x, y)
D = x*Mf + y*Nf
dif = simplify(sp.together(diff(Mf/D, y) - diff(Nf/D, x))*D**2)
n = symbols("n")
euler = {diff(Mf, y): (n*Mf - x*diff(Mf, x))/y, diff(Nf, y): (n*Nf - x*diff(Nf, x))/y}
cero(sp.expand(dif.subs(euler)), "ED03.07", "(c) con Euler, (M/D)_y - (N/D)_x = 0 (identidad general)")
for (Mh, Nh) in [(x**2 + 3*y**2, -2*x*y), (x**3 - y**3, x*y**2 + 2*x**2*y), (sqrt(x**2 + y**2) + y, -x)]:
    Dh = x*Mh + y*Nh
    cero(diff(Mh/Dh, y) - diff(Nh/Dh, x), "ED03.07", f"(c) 1/(xM+yN) factor integrante para M={Mh}")
M, N = x**2 + 3*y**2, -2*x*y
cero(x*M + y*N - x*(x**2 + y**2), "ED03.07", "(d) xM + yN = x(x^2+y^2)")
mu = 1/(x*(x**2 + y**2))
fd = 3*log(xp) - log(xp**2 + y**2)
cero(diff(fd, xp) - (mu*M).subs(x, xp), "ED03.07", "(d) f_x = mu M con f = 3 ln x - ln(x^2+y^2)")
cero(diff(fd, y) - (mu*N).subs(x, xp), "ED03.07", "(d) f_y = mu N")

# ---------------------------------------------------------------- ED03.08
M, N = -y/(x**2 + y**2), x/(x**2 + y**2)
cero(diff(M, y) - (y**2 - x**2)/(x**2 + y**2)**2, "ED03.08", "(d) M_y = (y^2-x^2)/(x^2+y^2)^2")
cero(diff(N, x) - (y**2 - x**2)/(x**2 + y**2)**2, "ED03.08", "(d) N_x = (y^2-x^2)/(x^2+y^2)^2")
th = symbols("theta", real=True)
cero(M.subs({x: cos(th), y: sin(th)})*(-sin(th)) + N.subs({x: cos(th), y: sin(th)})*cos(th) - 1, "ED03.08", "(d) derivada sobre la circunferencia = 1")
fa = atan(y/xp)
cero(diff(fa, xp) - M.subs(x, xp), "ED03.08", "(d) arctan(y/x)_x = M en x > 0")
cero(diff(fa, y) - N.subs(x, xp), "ED03.08", "(d) arctan(y/x)_y = N en x > 0")
cero(M.subs(y, k*x) + N.subs(y, k*x)*k, "ED03.08", "(d) y = kx resuelve M + N y' = 0")
# (b) ejemplo concreto de la fórmula de f
M2, N2 = 2*x*y + cos(x), x**2 + 3*y**2
x0, y0 = 0, 0
f2 = integrate(M2.subs(x, s), (s, x0, x)) + integrate(N2.subs({x: x0, y: t}), (t, y0, y))
cero(diff(f2, x) - M2, "ED03.08", "(b) ejemplo: f_x = M con la fórmula integral")
cero(diff(f2, y) - N2, "ED03.08", "(b) ejemplo: f_y = N con la fórmula integral")

# ---------------------------------------------------------------- ED03.09
w = x - Rational(1, 2) + Rational(3, 2)*exp(-2*x)
cero(diff(w, x) + 2*w - 2*x, "ED03.09", "(a) w = x - 1/2 + (3/2)e^{-2x} resuelve w' + 2w = 2x")
cero(integrate(2*x*exp(2*x), x) - (x*exp(2*x) - exp(2*x)/2), "ED03.09", "(a) int 2x e^{2x} = x e^{2x} - e^{2x}/2")
Y = 1/sqrt(w)
cero(diff(Y, x) - (Y - x*Y**3), "ED03.09", "(a) y = w^{-1/2} resuelve y' = y - x y^3")
assert Y.subs(x, 0) == 1
xm = log(3)/2
cero(diff(w, x).subs(x, xm), "ED03.09", "(a) w' = 0 en x = ln3/2")
cero(w.subs(x, xm) - log(3)/2, "ED03.09", "(a) mínimo de w = ln3/2 > 0")
Y = exp(-x)/(1 - x)
cero(diff(Y, x) + Y - exp(x)*Y**2, "ED03.09", "(b) y = e^{-x}/(1-x) resuelve y' + y = e^x y^2")
assert Y.subs(x, 0) == 1 and limit(Y, x, 1, "-") == oo
ok("ED03.09", "(b) y(0) = 1, explota en x = 1")
a = symbols("a")
res = sp.expand((diff(a*exp(x), x) - (exp(2*x) + (1 + 2*exp(x))*a*exp(x) + a**2*exp(2*x)))/exp(2*x))
cero(res + (1 + a)**2, "ED03.09", "(c) sustitución a e^x da -(1+a)^2 e^{2x}")
v = C*exp(-x) - 1
cero(diff(v, x) + v + 1, "ED03.09", "(c) v = Ce^{-x} - 1 resuelve v' = -v - 1")
riccati = lambda Y: diff(Y, x) - (exp(2*x) + (1 + 2*exp(x))*Y + Y**2)
cero(riccati(-exp(x) + exp(x)/(C - exp(x))), "ED03.09", "(c) solución general -e^x + e^x/(C - e^x)")
Y = exp(x)*(exp(x) - 1)/(2 - exp(x))
cero(riccati(Y), "ED03.09", "(c) PVI: y = e^x(e^x-1)/(2-e^x)")
cero(Y - (-exp(x) + exp(x)/(2 - exp(x))), "ED03.09", "(c) dos formas de la solución coinciden")
assert Y.subs(x, 0) == 0
ok("ED03.09", "(c) y(0) = 0, denominador cero en x = ln 2")

# ---------------------------------------------------------------- ED03.10
q0, q1, q2, y1f, vf = [Function(nm)(x) for nm in ("q0", "q1", "q2", "y1", "v")]
yy = y1f + 1/vf
lhs = diff(yy, x) - (q0 + q1*yy + q2*yy**2)
lhs = lhs.subs(diff(y1f, x), q0 + q1*y1f + q2*y1f**2)
target = -(diff(vf, x) + (q1 + 2*q2*y1f)*vf + q2)/vf**2
cero(lhs - target, "ED03.10", "(a) residuo = -(v' + (q1+2q2 y1)v + q2)/v^2")
Yf, y2f = Function("Y")(x), Function("y2")(x)
rho = (Yf - y1f)/(Yf - y2f)
subsr = {diff(Yf, x): q0 + q1*Yf + q2*Yf**2, diff(y1f, x): q0 + q1*y1f + q2*y1f**2,
         diff(y2f, x): q0 + q1*y2f + q2*y2f**2}
cero(diff(rho, x).subs(subsr)/rho - q2*(y1f - y2f), "ED03.10", "(b) rho'/rho = q2 (y1 - y2)")
b = symbols("b")
assert set(solve(sp.expand(diff(b/xp, xp) - ((b/xp)**2 - 2/xp**2)), b)) == {1, -2}
ok("ED03.10", "(d) b = 1, -2")
ric = lambda Y: diff(Y, xp) - (Y**2 - 2/xp**2)
cero(ric(1/xp), "ED03.10", "(d) y1 = 1/x solución")
cero(ric(-2/xp), "ED03.10", "(d) y2 = -2/x solución")
cero(integrate(3/s, (s, 1, xp)) - 3*log(xp), "ED03.10", "(d) E = x^3")
Yg = (1 + 2*C*xp**3)/(xp*(1 - C*xp**3))
cero(ric(Yg), "ED03.10", "(d) solución general (1+2Cx^3)/(x(1-Cx^3))")
cero((Yg - 1/xp)/(Yg + 2/xp) - C*xp**3, "ED03.10", "(d) cociente = C x^3")
Yp = 2*(1 - xp**3)/(xp*(2 + xp**3))
cero(Yp - Yg.subs(C, -Rational(1, 2)), "ED03.10", "(d) C = -1/2")
cero(ric(Yp), "ED03.10", "(d) PVI resuelve la ecuación")
assert Yp.subs(xp, 1) == 0
ok("ED03.10", "(d) y(1) = 0")
# (c) razón doble constante con tres soluciones de (d)
y3 = Yg.subs(C, 1)
cr = (Yp - 1/xp)*(y3 + 2/xp)/((Yp + 2/xp)*(y3 - 1/xp))
cero(diff(cr, xp), "ED03.10", "(c) razón doble constante en ejemplo")

# ---------------------------------------------------------------- ED03.11
cc = symbols("cc")
F = y**2 - cc*x**3
yp_fam = (-diff(F, x)/diff(F, y)).subs(cc, y**2/x**3)
cero(yp_fam - 3*y/(2*x), "ED03.11", "(a) familia y' = 3y/(2x)")
G = 2*x**2 + 3*y**2
cero(-diff(G, x)/diff(G, y) + 2*x/(3*y), "ED03.11", "(a) elipses 2x^2+3y^2=k tienen y' = -2x/(3y)")
cero(yp_fam*(-2*x/(3*y)) + 1, "ED03.11", "(a) producto de pendientes = -1")
F = x**2 + y**2 - 2*cc*x
yp_fam = (-diff(F, x)/diff(F, y)).subs(cc, (x**2 + y**2)/(2*x))
cero(yp_fam - (y**2 - x**2)/(2*x*y), "ED03.11", "(b) familia y' = (y^2-x^2)/(2xy)")
cero(2*u/(1 - u**2) - u - u*(1 + u**2)/(1 - u**2), "ED03.11", "(b) x u' = u(1+u^2)/(1-u^2)")
cero(sp.apart((1 - u**2)/(u*(1 + u**2)), u) - (1/u - 2*u/(1 + u**2)), "ED03.11", "(b) fracciones parciales")
G = x**2 + y**2 - k*y
yp_orth = (-diff(G, x)/diff(G, y)).subs(k, (x**2 + y**2)/y)
cero(yp_orth - 2*x*y/(x**2 - y**2), "ED03.11", "(b) x^2+y^2 = ky satisface y' = 2xy/(x^2-y^2)")
cero(yp_fam*yp_orth + 1, "ED03.11", "(b) producto de pendientes = -1")

# ---------------------------------------------------------------- ED03.12
r, K, P0 = symbols("r K P0", positive=True)
P = K*P0/(P0 + (K - P0)*exp(-r*t))
cero(diff(P, t) - r*P*(1 - P/K), "ED03.12", "(a) solución logística")
assert simplify(P.subs(t, 0) - P0) == 0 and limit(P, t, oo) == K
ok("ED03.12", "(a) P(0) = P0 y P -> K")
Pb = P.subs({r: Rational(6, 5), K: 6, P0: 2})
cero(Pb - 6/(1 + 2*exp(-Rational(6, 5)*t)), "ED03.12", "(b) P = 6/(1+2e^{-6t/5})")
cero(Pb.subs(t, Rational(5, 6)*log(2)) - 3, "ED03.12", "(b) P = 3 en t = (5/6) ln 2")
Pv = symbols("P")
cero(Pv*(6 - Pv)/5 - 1 + (Pv - 1)*(Pv - 5)/5, "ED03.12", "(c) P(6-P)/5 - 1 = -(P-1)(P-5)/5")
cero(sp.apart(1/((Pv - 1)*(Pv - 5)), Pv) - Rational(1, 4)*(1/(Pv - 5) - 1/(Pv - 1)), "ED03.12", "(c) fracciones parciales")
g = lambda Pt: diff(Pt, t) - (Pt*(6 - Pt)/5 - 1)
Pc = (5 + exp(-4*t/5))/(1 + exp(-4*t/5))
cero(g(Pc), "ED03.12", "(c) P = (5+e^{-4t/5})/(1+e^{-4t/5}) resuelve")
assert Pc.subs(t, 0) == 3 and limit(Pc, t, oo) == 5
ok("ED03.12", "(c) P(0) = 3, límite 5")
Pd = (5 - 9*exp(-4*t/5))/(1 - 9*exp(-4*t/5))
cero(g(Pd), "ED03.12", "(d) P = (5-9e^{-4t/5})/(1-9e^{-4t/5}) resuelve")
assert Pd.subs(t, 0) == Rational(1, 2)
ts = Rational(5, 4)*log(Rational(9, 5))
cero(Pd.subs(t, ts), "ED03.12", "(d) P(t*) = 0 con t* = (5/4) ln(9/5)")
assert sp.N(Rational(5, 4)*log(9)) > sp.N(ts)
ok("ED03.12", "(d) polo en (5/4) ln 9 > t*")
gm = Pv*(6 - Pv)/5
assert solve(diff(gm, Pv), Pv) == [3] and gm.subs(Pv, 3) == Rational(9, 5)
ok("ED03.12", "(e) máximo de P(6-P)/5 es 9/5 en P = 3")
h = symbols("h", positive=True)
cero(P0/(h - Rational(9, 5)) - 5*P0/(5*h - 9), "ED03.12", "(e) cota T = 5P0/(5h-9)")

print(f"\nTodas las comprobaciones de ED03 pasaron ({n_ok}).")
