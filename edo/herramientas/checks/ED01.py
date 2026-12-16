#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED01
(Conceptos básicos y análisis cualitativo en una dimensión).

Ejecutar:
  /private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python herramientas/checks/ED01.py

Imprime "OK ED01.kk: <qué se comprobó>" por comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (symbols, Function, Eq, exp, sin, cos, tan, sec, sqrt, pi, Rational, E,
                   diff, simplify, solve, factor, expand, limit, oo, Abs, Piecewise, dsolve,
                   checkodesol, Poly, integrate)

x, t, y, c, c1, c2, m, h, mu = symbols("x t y c c1 c2 m h mu", real=True)
k, N, beta, P = symbols("k N beta P", positive=True)
n_ok = 0


def ok(id_, msg):
    global n_ok
    n_ok += 1
    print(f"OK {id_}: {msg}")


def cero(expr, id_, msg):
    r = simplify(expr)
    assert r == 0, f"{id_}: {msg}: residuo {r}"
    ok(id_, msg)


def signo_en(f, var, punto):
    v = f.subs(var, punto)
    return sp.sign(sp.nsimplify(v)) if v.is_number else None


def es_lineal(expr, derivs):
    """expr (=0) es lineal en las variables 'derivs' si todas las segundas derivadas
    respecto a ellas se anulan."""
    return all(simplify(diff(expr, a, b)) == 0 for a in derivs for b in derivs)


# ================================================================ ED01.01
Y0, Y1, Y2, Y3 = symbols("Y0 Y1 Y2 Y3")  # y, y', y'', y''' como variables
assert es_lineal(x**3*Y3 - 2*x*Y1 + sin(x)*Y0 - exp(x), [Y0, Y1, Y2, Y3])
ok("ED01.01", "(a) x^3 y''' - 2x y' + sin(x) y = e^x es lineal")
assert not es_lineal(Y2 + Y0*Y1 - x, [Y0, Y1, Y2])
ok("ED01.01", "(b) y'' + y y' = x no es lineal")
assert es_lineal(Y1 - 4*Y2, [Y0, Y1, Y2])
ok("ED01.01", "(c) u_t - 4 u_xx es lineal")
assert not es_lineal(Y1**2 + x*Y0 - 1, [Y0, Y1])
for s_ in (1, -1):
    yp = s_*sqrt(1 - x*Y0)
    cero(yp**2 + x*Y0 - 1, "ED01.01", f"(d) forma normal y' = {'+' if s_ > 0 else '-'}sqrt(1-xy) cumple la ecuación")
    cero(diff(s_*sqrt(1 - x*Y0), Y0) - (-s_*x/(2*sqrt(1 - x*Y0))), "ED01.01", "(d) df/dy = -+x/(2 sqrt(1-xy))")
X0, X1 = symbols("X0 X1")
assert es_lineal(X1 - t**2*X0 + cos(t), [X0, X1])
ok("ED01.01", "(e) x' = t^2 x - cos t es lineal en x")
th0, th2 = symbols("th0 th2")
assert not es_lineal(th2 + 4*sin(th0), [th0, th2])
ok("ED01.01", "(f) theta'' + 4 sin theta = 0 no es lineal")
# (g) y dx + (x - y^3) dy = 0
assert not es_lineal(Y0 + (x - Y0**3)*Y1, [Y0, Y1])
ok("ED01.01", "(g) y + (x - y^3) y' = 0 no es lineal en y")
xv, xp = symbols("xv xp")   # x como función de y: x, dx/dy
# multiplicar y + (x - y^3) y' = 0 por dx/dy = 1/y'
cero(expand((y + (xv - y**3)*(1/xp))*xp) - (y*xp + xv - y**3), "ED01.01", "(g) en x(y): y x' + x - y^3 = 0")
assert es_lineal(y*xp + xv - y**3, [xv, xp])
ok("ED01.01", "(g) y x' + x = y^3 es lineal en x")

# ================================================================ ED01.02
yy = tan(x) - x
cero(diff(yy, x) - (x + yy)**2, "ED01.02", "(a) y = tan x - x resuelve y' = (x+y)^2")
# (b) implícita
Yf = Function("Y")(x)
G = x**2 - x*Yf + Yf**2 - 3
dY = solve(diff(G, x), diff(Yf, x))[0]
cero(dY - (Yf - 2*x)/(2*Yf - x), "ED01.02", "(b) derivación implícita da y' = (y-2x)/(2y-x)")
ramas = solve(x**2 - x*y + y**2 - 3, y)
esperadas = [(x + sqrt(12 - 3*x**2))/2, (x - sqrt(12 - 3*x**2))/2]
assert all(any(simplify(r - e) == 0 for r in ramas) for e in esperadas)
ok("ED01.02", "(b) ramas y = (x +- sqrt(12-3x^2))/2")
yb = (x + sqrt(12 - 3*x**2))/2
assert yb.subs(x, 1) == 2 and ((x - sqrt(12 - 3*x**2))/2).subs(x, 1) == -1
ok("ED01.02", "(b) (1,2) está en la rama +, (1,-1) en la rama -")
cero(diff(yb, x) - (yb - 2*x)/(2*yb - x), "ED01.02", "(b) la rama + resuelve la EDO")
cero((2*yb - x) - sqrt(12 - 3*x**2), "ED01.02", "(b) 2y - x = sqrt(12-3x^2) (>0 si |x|<2)")
# (c)
yc = c1*exp(x) + c2*exp(-3*x) + 2
cero(diff(yc, x, 2) + 2*diff(yc, x) - 3*yc + 6, "ED01.02", "(c) familia resuelve y''+2y'-3y=-6")
sol = solve([yc.subs(x, 0) - 3, diff(yc, x).subs(x, 0) + 3], [c1, c2])
assert sol == {c1: 0, c2: 1}
ok("ED01.02", "(c) PVI: c1 = 0, c2 = 1, y = 2 + e^{-3x}")

# ================================================================ ED01.03
def clairaut_res(f):
    return f - x*diff(f, x) + diff(f, x)**2

cero(clairaut_res(c*x - c**2), "ED01.03", "(a) y = cx - c^2 resuelve y = xy' - (y')^2")
cero(clairaut_res(x**2/4), "ED01.03", "(b) y = x^2/4 resuelve la ecuación")
cero(x**2/4 - (c*x - c**2) - (x/2 - c)**2, "ED01.03", "(b) x^2/4 - (cx - c^2) = (x/2 - c)^2 (tangencia en x = 2c)")
cero(diff(x**2/4, x).subs(x, 2*c) - c, "ED01.03", "(b) pendiente de la parábola en x=2c es c")
p_ = symbols("p")
disc = sp.discriminant(p_**2 - x*p_ + y, p_)
cero(disc - (x**2 - 4*y), "ED01.03", "(c) discriminante de p^2 - xp + y es x^2 - 4y")
assert set(solve(c - c**2, c)) == {0, 1}
ok("ED01.03", "(c) rectas por (1,0): c = 0, 1 (y = 0, y = x - 1)")
assert solve(2*c - c**2 - 1, c) == [1]
ok("ED01.03", "(d) única recta por (2,1): c = 1 (doble)")
assert (x - 1).subs(x, 2) == 1 and (x**2/4).subs(x, 2) == 1
assert diff(x - 1, x).subs(x, 2) == 1 and diff(x**2/4, x).subs(x, 2) == 1
ok("ED01.03", "(d) en x=2 las dos piezas valen 1 y tienen derivada 1 (pegado C^1)")
fp = (x + sqrt(x**2 - 4*y))/2
cero(fp**2 - x*fp + y, "ED01.03", "(d) forma normal f_+ satisface p^2 - xp + y = 0")
cero(diff(fp, y) + 1/sqrt(x**2 - 4*y), "ED01.03", "(d) df_+/dy = -1/sqrt(x^2-4y)")

# ================================================================ ED01.04
y4 = c*x**3
cero(x*diff(y4, x) - 3*y4, "ED01.04", "(a) y = c x^3 cumple x y' = 3y")
y4 = c1*exp(2*x) + c2*exp(-x)
cero(diff(y4, x, 2) - diff(y4, x) - 2*y4, "ED01.04", "(b) familia cumple y'' - y' - 2y = 0")
cero((diff(y4, x) + y4) - 3*c1*exp(2*x), "ED01.04", "(b) y' + y = 3 c1 e^{2x}")
ys = sqrt(1 - (x - c)**2)
cero(ys**2*(1 + diff(ys, x)**2) - 1, "ED01.04", "(c) semicircunferencia superior cumple y^2(1+y'^2)=1")
ys = -sqrt(1 - (x - c)**2)
cero(ys**2*(1 + diff(ys, x)**2) - 1, "ED01.04", "(c) semicircunferencia inferior cumple y^2(1+y'^2)=1")
for yc_ in (1, -1):
    cero(sp.Integer(yc_)**2*(1 + 0) - 1, "ED01.04", f"(c) y = {yc_} cumple y^2(1+y'^2)=1 (singular)")

# ================================================================ ED01.05
f5 = y - 2*x
cero(f5.subs(y, 2*x + m) - m, "ED01.05", "(a) isoclina de pendiente m: y = 2x + m")
bb = symbols("bb")
assert solve(Eq(2, (2*x + bb) - 2*x), bb) == [2]
ok("ED01.05", "(b) la única recta y=2x+b solución es b = 2")
Yv = Function("Y")(x)
ypp = diff(Yv - 2*x, x).subs(diff(Yv, x), Yv - 2*x)
cero(ypp - (Yv - 2*x - 2), "ED01.05", "(c) y'' = y - 2x - 2")
xs, ys_ = [Rational(0)], [Rational(1)]
hh = Rational(1, 2)
for _ in range(2):
    ys_.append(ys_[-1] + hh*(ys_[-1] - 2*xs[-1]))
    xs.append(xs[-1] + hh)
assert ys_ == [1, Rational(3, 2), Rational(7, 4)]
ok("ED01.05", "(d) Euler: y1 = 3/2, y2 = 7/4")
ye = 2*x + 2 - exp(x)
cero(diff(ye, x) - (ye - 2*x), "ED01.05", "(d) y = 2x + 2 - e^x resuelve y' = y - 2x")
assert ye.subs(x, 0) == 1
ok("ED01.05", "(d) y(0) = 1")
assert ye.subs(x, 1) == 4 - E and sp.N(4 - E) < Rational(7, 4) and abs(sp.N(4 - E) - 1.28) < 0.005
ok("ED01.05", "(d) y(1) = 4 - e ~ 1.28 < 7/4")
assert Rational(3, 2) < 2*Rational(1, 2) + 2
ok("ED01.05", "(d) (1/2, 3/2) está debajo de y = 2x+2")
Y = Function("y")
sol = dsolve(Eq(Y(x).diff(x), Y(x) - 2*x), Y(x), ics={Y(0): 1})
cero(sol.rhs - ye, "ED01.05", "(d) dsolve confirma y = 2x + 2 - e^x")

# ================================================================ ED01.06
fa = 6 + y - y**2
cero(fa + (y - 3)*(y + 2), "ED01.06", "(a) 6 + y - y^2 = -(y-3)(y+2)")
assert [fa.subs(y, v) for v in (-3, 0, 4)] == [-6, 6, -6]
ok("ED01.06", "(a) signos f(-3)=-6, f(0)=6, f(4)=-6")
assert diff(fa, y).subs(y, -2) == 5 and diff(fa, y).subs(y, 3) == -5
ok("ED01.06", "(a) f'(-2)=5, f'(3)=-5")
fb = y**3 - 2*y**2 + y
cero(fb - y*(y - 1)**2, "ED01.06", "(b) y^3 - 2y^2 + y = y (y-1)^2")
assert [fb.subs(y, v) for v in (-1, Rational(1, 2), 2)] == [-4, Rational(1, 8), 2]
ok("ED01.06", "(b) signos f(-1)=-4, f(1/2)=1/8, f(2)=2")
cero(diff(fb, y) - (y - 1)*(3*y - 1), "ED01.06", "(b) f'(y) = (y-1)(3y-1)")
assert diff(fb, y).subs(y, 0) == 1 and diff(fb, y).subs(y, 1) == 0
ok("ED01.06", "(b) f'(0)=1, f'(1)=0")
nn = symbols("nn", integer=True)
cero(diff(sin(y), y).subs(y, nn*pi) - (-1)**nn, "ED01.06", "(c) f'(n pi) = cos(n pi) = (-1)^n")
for n_ in range(-3, 4):
    assert sp.sign(sin(n_*pi + pi/2)) == sp.Integer(-1)**n_
ok("ED01.06", "(c) signo de sin y en (n pi, (n+1) pi) es (-1)^n")

# ================================================================ ED01.07
f7 = y**2*(4 - y**2)
cero(f7 - y**2*(2 - y)*(2 + y), "ED01.07", "(a) f = y^2(2-y)(2+y)")
f7p = diff(f7, y)
cero(f7p - 4*y*(2 - y**2), "ED01.07", "(a) f'(y) = 4y(2 - y^2)")
assert f7p.subs(y, -2) == 16 and f7p.subs(y, 2) == -16 and f7p.subs(y, 0) == 0
ok("ED01.07", "(a) f'(-2)=16, f'(2)=-16, f'(0)=0")
assert [sp.sign(f7.subs(y, v)) for v in (-3, -1, 1, 3)] == [-1, 1, 1, -1]
ok("ED01.07", "(a) signos de f: -, +, +, -")
tabla = [(3, -1, -1), (Rational(17, 10), 1, -1), (1, 1, 1), (-1, 1, -1), (Rational(-17, 10), 1, 1), (-3, -1, 1)]
for v, sf, sfp in tabla:
    assert sp.sign(f7.subs(y, v)) == sf and sp.sign(f7p.subs(y, v)) == sfp
ok("ED01.07", "(b) tabla de signos de f y f' en las seis franjas")
assert set(solve(f7p, y)) == {0, sqrt(2), -sqrt(2)}
ok("ED01.07", "(b) f' = 0 en 0, +-sqrt 2")
assert f7.subs(y, -3) == -45
ok("ED01.07", "(d) f(-3) = -45")
# 4 - y^2 <= -(5/9) y^2  <=>  y^2 >= 9
cero((4 - y**2) - (-Rational(5, 9)*y**2) - (4 - Rational(4, 9)*y**2), "ED01.07", "(d) (4-y^2) + (5/9)y^2 = 4 - (4/9) y^2 (<=0 si y^2>=9)")
u = symbols("u", positive=True)
cero(-3*u**-4*Rational(5, 9)*u**4 + Rational(5, 3), "ED01.07", "(d) -3 u^-4 (5/9) u^4 = -5/3")
assert solve(Rational(1, 27) - Rational(5, 3)*x, x) == [Rational(1, 45)]
ok("ED01.07", "(d) 1/27 - (5/3) x = 0 en x = 1/45")
# tiempo exacto de explosión: beta = int_{-3}^{-oo} dy/f(y) = int_3^oo du/(u^2(u^2-4))
Tb = integrate(1/(u**2*(u**2 - 4)), (u, 3, oo))
assert sp.N(Tb) > 0 and sp.N(Tb) < sp.N(Rational(1, 45))
ok("ED01.07", f"(d) tiempo exacto de explosión beta = {sp.simplify(Tb)} ~ {sp.N(Tb):.5f} <= 1/45 ~ {1/45:.5f}")

# ================================================================ ED01.08
f8 = -y**3
assert f8.subs(y, 0) == 0 and diff(f8, y).subs(y, 0) == 0
assert sp.sign(f8.subs(y, 1)) == -1 and sp.sign(f8.subs(y, -1)) == 1
ok("ED01.08", "(a) f = -y^3: f(0)=f'(0)=0 y 0 es atractor")
Ysol = dsolve(Eq(Y(x).diff(x), -Y(x)**3), Y(x))
for s_ in (Ysol if isinstance(Ysol, list) else [Ysol]):
    assert checkodesol(Eq(Y(x).diff(x), -Y(x)**3), s_)[0]
ok("ED01.08", "(a) dsolve/checkodesol de y' = -y^3")
yl = (1 - x)**2
cero(diff(yl, x) - (-2*(1 - x)), "ED01.08", "(c) y = (1-x)^2: y' = -2(1-x)")
xl = symbols("xl", real=True)
cero((-2*sqrt((1 - xl)**2)).subs(xl, 1 - u) - (-2*u), "ED01.08", "(c) -2 sqrt|y| = -2(1-x) para x<1")
assert diff(yl, x).subs(x, 1) == 0 and yl.subs(x, 1) == 0
ok("ED01.08", "(c) en x=1: y=0 y derivada lateral izquierda 0")
yq = x**2/2
z = yq.subs(x, x + 1)
assert simplify(diff(z, x) - x) != 0 and simplify(diff(z, x) - (x + 1)) == 0
ok("ED01.08", "(e) z = (x+1)^2/2 tiene z' = x + 1 != x")

# ================================================================ ED01.09
# (a) ilustración: traslación de una solución de la logística y' = y(1-y)
cc = symbols("cc", real=True)
ylog = 1/(1 + exp(-x))
cero(diff(ylog, x) - ylog*(1 - ylog), "ED01.09", "(a) 1/(1+e^{-x}) resuelve y' = y(1-y)")
ytr = ylog.subs(x, x - cc)
cero(diff(ytr, x) - ytr*(1 - ytr), "ED01.09", "(a) su trasladada y(x-c) también")
cero(limit(ylog, x, oo) - 1, "ED01.09", "(c) su límite en +oo es 1, punto crítico de y(1-y)")

# ================================================================ ED01.10
T = symbols("T", real=True)
fT = -k*(T - 20)
cero(diff(fT, T)*fT - k**2*(T - 20), "ED01.10", "(a) T'' = f'(T) f(T) = k^2 (T - 20)")
cero(diff(fT, T) + k, "ED01.10", "(a) f'(20) = -k < 0")
P0, mm = symbols("P0 mm", positive=True)
cero(solve(k*P - mm, P)[0] - mm/k, "ED01.10", "(b) equilibrio m/k")
tt = solve(P0 - (mm - k*P0)*t, t)[0]
cero(tt - P0/(mm - k*P0), "ED01.10", "(b) cota de tiempo de extinción P0/(m - k P0)")
Tm = symbols("Tm", real=True)
sol = dsolve(Eq(Function("Q")(t).diff(t), k*Function("Q")(t) - mm), Function("Q")(t), ics={Function("Q")(0): P0})
# la solución exacta queda por debajo de la cota lineal: Q(t) = m/k + (P0 - m/k) e^{kt}
cero(sol.rhs - (mm/k + (P0 - mm/k)*exp(k*t)), "ED01.10", "(b) solución exacta (solo para comparar) m/k + (P0-m/k)e^{kt}")
g = beta*x*(N - x)
assert solve(diff(g, x), x) == [N/2]
cero(g.subs(x, N/2) - beta*N**2/4, "ED01.10", "(c) rapidez máxima beta N^2/4 en x = N/2")
cero(diff(g, x)*g - beta*(N - 2*x)*beta*x*(N - x), "ED01.10", "(c) x'' = beta(N-2x) beta x (N-x)")
assert simplify(diff(g, x).subs(x, 0) - beta*N) == 0 and simplify(diff(g, x).subs(x, N) + beta*N) == 0
ok("ED01.10", "(c) g'(0) = beta N > 0, g'(N) = -beta N < 0")

# ================================================================ ED01.11
fh = P*(6 - P) - h
Pr = symbols("Pr", real=True)
fhr = Pr*(6 - Pr) - h
assert set(solve(fhr.subs(h, 0), Pr)) == {0, 6}
assert diff(fhr, Pr).subs(Pr, 0) == 6 and diff(fhr, Pr).subs(Pr, 6) == -6
ok("ED01.11", "(a) h=0: equilibrios 0 (f'=6) y 6 (f'=-6)")
cero(fhr.subs(h, 5) + (Pr - 1)*(Pr - 5), "ED01.11", "(b) h=5: f = -(P-1)(P-5)")
cero(-fhr.subs(h, 5).subs(Pr, P0) - (1 - P0)*(5 - P0), "ED01.11", "(b) |f_5(P0)| = (1-P0)(5-P0)")
cero(diff(fhr, Pr) - (6 - 2*Pr), "ED01.11", "(b) f' = 6 - 2P (>0 si P<3)")
hs_ = symbols("hs", real=True)
raices = solve(Pr**2 - 6*Pr + hs_, Pr)
assert set(raices) == {3 - sqrt(9 - hs_), 3 + sqrt(9 - hs_)}
ok("ED01.11", "(c) equilibrios P = 3 +- sqrt(9-h)")
for s_ in (1, -1):
    cero((6 - 2*(3 + s_*sqrt(9 - hs_))) + s_*2*sqrt(9 - hs_), "ED01.11", f"(c) f'(P_{'+' if s_ > 0 else '-'}) = {'-' if s_ > 0 else '+'}2 sqrt(9-h)")
cero(fhr.subs(h, 9) + (Pr - 3)**2, "ED01.11", "(c) h=9: f = -(P-3)^2")
cero(fhr - (9 - h - (Pr - 3)**2), "ED01.11", "(d) f_h = 9 - h - (P-3)^2")
assert sp.maximum(Pr*(6 - Pr), Pr) == 9
ok("ED01.11", "(d) max P(6-P) = 9 (en P = 3)")

# ================================================================ ED01.12
f12 = y*(mu - (y - 1)**2)
fy = diff(f12, y)
cero(fy - (mu - (y - 1)**2 - 2*y*(y - 1)), "ED01.12", "(a) f_y = mu - (y-1)^2 - 2y(y-1)")
cero(fy.subs(y, 0) - (mu - 1), "ED01.12", "(a) f_y(0) = mu - 1")
mp = symbols("mp", positive=True)
for s_ in (1, -1):
    yb_ = 1 + s_*sqrt(mp)
    cero(f12.subs({mu: mp, y: yb_}), "ED01.12", f"(a) y = 1 {'+' if s_ > 0 else '-'} sqrt(mu) es punto crítico")
    cero(fy.subs({mu: mp, y: yb_}) - (-s_*2*sqrt(mp)*(1 + s_*sqrt(mp))), "ED01.12",
         f"(a) f_y en 1{'+' if s_ > 0 else '-'}sqrt(mu) = {'-' if s_ > 0 else '+'}2 sqrt(mu)(1{'+' if s_ > 0 else '-'}sqrt(mu))")
cero(f12.subs(mu, 0) + y*(y - 1)**2, "ED01.12", "(a) mu=0: f = -y(y-1)^2")
cero(f12.subs(mu, 1) - y**2*(2 - y), "ED01.12", "(a) mu=1: f = y^2(2-y)")
cero(diff(y**2*(2 - y), y) - (4*y - 3*y**2), "ED01.12", "(a) mu=1: f' = 4y - 3y^2, f'(2) = -4")
assert (4*y - 3*y**2).subs(y, 2) == -4
# signos para mu = -1, 1/4, 4
def signos(fm, puntos):
    return [sp.sign(fm.subs(y, v)) for v in puntos]
assert signos(f12.subs(mu, -1), [-2, -Rational(1, 2), Rational(1, 2), 3]) == [1, 1, -1, -1]
ok("ED01.12", "(a) mu=-1: f>0 para y<0, f<0 para y>0")
f14 = f12.subs(mu, Rational(1, 4))
cero(f14 + y*(y - Rational(1, 2))*(y - Rational(3, 2)), "ED01.12", "(c) mu=1/4: f = -y(y-1/2)(y-3/2)")
assert [f14.subs(y, v) for v in (-5, Rational(1, 4), 1, 3)] == [Rational(715, 4), -Rational(5, 64), Rational(1, 4), -Rational(45, 4)]
ok("ED01.12", "(c) f(-5)=715/4, f(1/4)=-5/64, f(1)=1/4, f(3)=-45/4")
f4 = f12.subs(mu, 4)
cero(f4 - y*(3 - y)*(1 + y), "ED01.12", "(b) mu=4: f = y(3-y)(1+y)")
assert signos(f4, [-2, -Rational(1, 2), 1, 4]) == [1, -1, 1, -1]
ok("ED01.12", "(b) mu=4: -1 atractor, 0 repulsor, 3 atractor")
for mv in (Rational(1, 2), 2):
    ym = 1 - sqrt(mv)
    val = fy.subs({mu: mv, y: ym})
    assert (sp.sign(val) == 1) == (mv < 1)
ok("ED01.12", "(a) rama 1 - sqrt(mu): repulsora si mu<1, atractora si mu>1")
mneg = symbols("mneg", negative=True)
assert (mneg - (y - 1)**2).is_negative is True
assert all(sp.sign(f12.subs(mu, mneg).subs(y, v)) == -sp.sign(v) for v in (-3, -1, Rational(1, 2), 2, 5))
ok("ED01.12", "(d) mu<0: mu - (y-1)^2 < 0 para todo y")

print(f"\nTotal: {n_ok} comprobaciones OK en ED01.")
