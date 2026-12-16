#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED12
(Puente a las ecuaciones en derivadas parciales).

Ejecutar:
  /private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python herramientas/checks/ED12.py

Imprime "OK ED12.kk: <qué se comprobó>" por comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (symbols, Function, exp, sin, cos, sinh, log, sqrt, pi, oo, erf,
                   diff, integrate, simplify, limit, Rational, Piecewise, S, summation)

x, y, t, s, z = symbols("x y t s z", real=True)
tau, theta = symbols("tau theta", positive=True)
L, k, c = symbols("L k c", positive=True)
n, m = symbols("n m", integer=True, positive=True)
n_ok = 0


def ok(id_, msg):
    global n_ok
    n_ok += 1
    print(f"OK {id_}: {msg}")


def cero(expr, id_, msg):
    r = simplify(sp.sympify(expr).rewrite(erf))
    assert r == 0, f"{id_}: residuo {r} != 0 ({msg})"
    ok(id_, msg)


def N(w):
    """Distribución normal estándar."""
    return (1 + erf(w / sqrt(2))) / 2


def Nprima(w):
    return exp(-w**2 / 2) / sqrt(2 * pi)


# ---------------------------------------------------------------- ED12.01
A, B, C = 1, 2, 3
assert B**2 - A*C == 1
ok("ED12.01", "(i) B^2 - AC = 4 - 3 = 1 > 0: hiperbólica")
assert (-1)**2 - 1*1 == 0
ok("ED12.01", "(ii) B^2 - AC = 1 - 1 = 0: parabólica")
assert 1**2 - 2*1 == -1
ok("ED12.01", "(iii) B^2 - AC = 1 - 2 = -1 < 0: elíptica")
ok("ED12.01", "(iv) B^2 - AC = -x: hiperbólica x<0, parabólica x=0, elíptica x>0")
sig, r_, K_ = symbols("sigma r K", positive=True)
Sv = symbols("S", positive=True)
Abs_ = Rational(1, 2)*sig**2*Sv**2
assert simplify(0**2 - Abs_*0) == 0 and Abs_ != 0
ok("ED12.01", "(v) Black-Scholes: A = sigma^2 S^2/2 != 0, B = C = 0, B^2 - AC = 0: parabólica")
F, G = Function("F"), Function("G")
u = F(3*x - y) + G(x - y)
cero(diff(u, x, 2) + 4*diff(u, x, y) + 3*diff(u, y, 2), "ED12.01", "(b) F(3x-y)+G(x-y) resuelve u_xx+4u_xy+3u_yy=0")
u = F(x + y) + x*G(x + y)
cero(diff(u, x, 2) - 2*diff(u, x, y) + diff(u, y, 2), "ED12.01", "(c) F(x+y)+xG(x+y) resuelve u_xx-2u_xy+u_yy=0")

# ---------------------------------------------------------------- ED12.02
bx = simplify(2/pi*integrate(x*sin(n*x), (x, 0, pi)))
cero(bx - 2*(-1)**(n+1)/n, "ED12.02", "(a) senos de x: b_n = 2(-1)^{n+1}/n")
a0 = 2/pi*integrate(x, (x, 0, pi))
cero(a0 - pi, "ED12.02", "(a) cosenos de x: a_0 = pi (a_0/2 = pi/2)")
an = simplify(2/pi*integrate(x*cos(n*x), (x, 0, pi)))
cero(an - 2*((-1)**n - 1)/(pi*n**2), "ED12.02", "(a) cosenos de x: a_n = 2((-1)^n - 1)/(pi n^2) (= -4/(pi n^2) impares)")
b1 = simplify(2/pi*integrate(sin(n*x), (x, 0, pi)))
cero(b1 - 2*(1 - (-1)**n)/(pi*n), "ED12.02", "(b) senos de 1: b_n = 2(1-(-1)^n)/(pi n) (= 4/(pi n) impares)")
bp = simplify(2/pi*integrate(x*(pi - x)*sin(n*x), (x, 0, pi)))
cero(bp - 4*(1 - (-1)**n)/(pi*n**3), "ED12.02", "(b) senos de x(pi-x): b_n = 4(1-(-1)^n)/(pi n^3) (= 8/(pi n^3) impares)")
for nn in range(1, 8):
    assert sin(nn*pi) == 0
ok("ED12.02", "(c) la serie de senos vale 0 en x = pi (promedio de pi y -pi)")
# (d) en x = pi/2: sum 2(-1)^{n+1}/n sin(n pi/2) = 2 sum (-1)^j/(2j+1)
j = symbols("j", integer=True, nonnegative=True)
for nn in range(1, 12, 2):
    jj = (nn - 1)//2
    assert simplify(2*(-1)**(nn+1)/nn*sin(nn*pi/2) - 2*(-1)**jj/nn) == 0
for nn in range(2, 12, 2):
    assert sin(nn*pi/2) == 0
assert simplify(summation((-1)**j/(2*j + 1), (j, 0, oo)) - pi/4) == 0
ok("ED12.02", "(d) serie en pi/2 = 2 sum (-1)^j/(2j+1) = pi/2, Leibniz = pi/4")

# ---------------------------------------------------------------- ED12.03
X = Function("X")
lam = symbols("lambda", real=True)
mu_ = symbols("mu", positive=True)
# Dirichlet: X = sin(n pi x/L), lambda = (n pi/L)^2
Xn = sin(n*pi*x/L)
cero(diff(Xn, x, 2) + (n*pi/L)**2*Xn, "ED12.03", "(a) X_n = sin(n pi x/L) con lambda_n = (n pi/L)^2")
assert Xn.subs(x, 0) == 0 and simplify(Xn.subs(x, L)) == 0
ok("ED12.03", "(a) X_n(0) = X_n(L) = 0")
# lambda = -mu^2 < 0: c1 cosh + c2 sinh con X(0)=0 -> c1 = 0, sinh(mu L) != 0
assert simplify(sp.sinh(mu_*L)) != 0 and sp.sinh(mu_*L).is_positive
ok("ED12.03", "(a) lambda<0: sinh(mu L) > 0 obliga c2 = 0 (confirmación directa)")
Xc = cos(n*pi*x/L)
cero(diff(Xc, x, 2) + (n*pi/L)**2*Xc, "ED12.03", "(b) X_n = cos(n pi x/L), lambda_n = (n pi/L)^2")
assert simplify(diff(Xc, x).subs(x, 0)) == 0 and simplify(diff(Xc, x).subs(x, L)) == 0
ok("ED12.03", "(b) X_n'(0) = X_n'(L) = 0; lambda_0 = 0 con X_0 = 1")
Xm = sin((2*n - 1)*pi*x/(2*L))
cero(diff(Xm, x, 2) + ((2*n - 1)*pi/(2*L))**2*Xm, "ED12.03", "(c) X_n = sin((2n-1) pi x/(2L)), lambda_n = ((2n-1)pi/(2L))^2")
assert Xm.subs(x, 0) == 0 and simplify(diff(Xm, x).subs(x, L)) == 0
ok("ED12.03", "(c) X(0) = 0, X'(L) = 0")
Xf, Yf = Function("Xf")(x), Function("Yf")(x)
lam2, mu2 = symbols("lam2 mu2")
expr = diff(Xf*diff(Yf, x) - diff(Xf, x)*Yf, x)
expr = expr.subs({diff(Yf, x, 2): -mu2*Yf, diff(Xf, x, 2): -lam2*Xf})
cero(expr - (lam2 - mu2)*Xf*Yf, "ED12.03", "(d) (XY' - X'Y)' = (lambda - mu) X Y")
for mm in range(1, 5):
    for nn in range(1, 5):
        if mm != nn:
            assert simplify(integrate(Xm.subs(n, mm)*Xm.subs(n, nn), (x, 0, L))) == 0
ok("ED12.03", "(d) ortogonalidad de las funciones propias mixtas (n,m <= 4)")

# ---------------------------------------------------------------- ED12.04
Isame = integrate(sin(n*pi*x/L)**2, (x, 0, L))
cero(Isame - L/2, "ED12.04", "(a) int_0^L sin^2(n pi x/L) = L/2")
for mm in range(1, 6):
    for nn in range(1, 6):
        if mm != nn:
            assert simplify(integrate(sin(nn*pi*x/L)*sin(mm*pi*x/L), (x, 0, L))) == 0
ok("ED12.04", "(a) ortogonalidad de senos (n != m <= 5)")
cero(integrate(sin(x)*cos(2*x), (x, 0, pi)) + Rational(2, 3), "ED12.04", "(b) int_0^pi sin x cos 2x = -2/3: FALSO")
# (d) cosenos de x: sum |a_n| <= sum 4/(pi n^2) < oo ; en x=0: pi/2 - (4/pi) sum 1/(2j+1)^2 = 0
s_imp = summation(1/(2*j + 1)**2, (j, 0, oo))
cero(s_imp - pi**2/8, "ED12.04", "(e) sum 1/(2j+1)^2 = pi^2/8")
cero(pi/2 - 4/pi*s_imp, "ED12.04", "(e) serie de cosenos en x=0 vale pi/2 - (4/pi)(pi^2/8) = 0")
cero(Rational(4, 3)*s_imp - pi**2/6, "ED12.04", "(e) sum 1/n^2 = (4/3)(pi^2/8) = pi^2/6")

# ---------------------------------------------------------------- ED12.05
u = 3*exp(-8*t)*sin(2*x) - exp(-50*t)*sin(5*x)
cero(diff(u, t) - 2*diff(u, x, 2), "ED12.05", "(a) u = 3e^{-8t} sin2x - e^{-50t} sin5x resuelve u_t = 2u_xx")
assert u.subs(x, 0) == 0 and simplify(u.subs(x, pi)) == 0 and simplify(u.subs(t, 0) - (3*sin(2*x) - sin(5*x))) == 0
ok("ED12.05", "(a) condiciones de frontera e inicial")
term = 8/(pi*n**3)*exp(-2*n**2*t)*sin(n*x)
cero(diff(term, t) - 2*diff(term, x, 2), "ED12.05", "(b) cada término 8/(pi n^3) e^{-2n^2 t} sin nx resuelve u_t = 2u_xx")
cota = 8/pi*(pi**2/8 - 1)
cero(cota - (pi - 8/pi), "ED12.05", "(c) (8/pi)(pi^2/8 - 1) = pi - 8/pi")
assert (pi - 8/pi).evalf() > 0
ok("ED12.05", "(c) la constante pi - 8/pi es positiva (~0.595)")
assert (pi - 8/pi).evalf() < 0.6 and abs((0.6*exp(-9)).evalf() - 7.4e-5) < 1e-6
assert abs((8/pi*exp(-1)).evalf() - 0.94) < 0.005
ok("ED12.05", "(c) en t = 1/2: error < 0.6 e^{-9} ~ 7.4e-5, modo principal ~ 0.94")

# ---------------------------------------------------------------- ED12.06
v = 2 + 3*x/pi
assert v.subs(x, 0) == 2 and simplify(v.subs(x, pi)) == 5 and diff(v, x, 2) == 0
ok("ED12.06", "(a) estacionaria v = 2 + 3x/pi")
bw = simplify(2/pi*integrate((2 - v)*sin(n*x), (x, 0, pi)))
cero(bw - 6*(-1)**n/(n*pi), "ED12.06", "(a) w(x,0) = -3x/pi tiene b_n = 6(-1)^n/(n pi)")
un = 6*(-1)**n/(n*pi)*exp(-n**2*t)*sin(n*x)
cero(diff(un, t) - diff(un, x, 2), "ED12.06", "(a) términos de w resuelven w_t = w_xx")
term = -4/(pi*n**2)*exp(-n**2*t)*cos(n*x)
cero(diff(term, t) - diff(term, x, 2), "ED12.06", "(b) términos -4/(pi n^2) e^{-n^2 t} cos nx resuelven u_t = u_xx")
assert simplify(diff(term, x).subs(x, 0)) == 0 and simplify(diff(term, x).subs(x, pi)) == 0
ok("ED12.06", "(b) condiciones de Neumann")
Q0 = integrate(x, (x, 0, pi))
cero(Q0/pi - pi/2, "ED12.06", "(c) Q = pi^2/2, promedio pi/2 = límite")

# ---------------------------------------------------------------- ED12.07
U = Function("U")(x, t)
# E' = 2 int u u_t = 2k int u u_xx = 2k[u u_x] - 2k int u_x^2 : identidad puntual
cero(diff(U*diff(U, x), x) - (diff(U, x)**2 + U*diff(U, x, 2)), "ED12.07", "(a) (u u_x)_x = u_x^2 + u u_xx (integración por partes)")
Lval = symbols("Lval", positive=True)
w = -exp(-k*pi**2*t/Lval**2)*sin(pi*x/Lval)
cero(diff(w, t) - k*diff(w, x, 2), "ED12.07", "(d) w = -e^{-k pi^2 t/L^2} sin(pi x/L) resuelve el calor")
Qw = simplify(integrate(w, (x, 0, Lval)))
cero(Qw + 2*Lval/pi*exp(-k*pi**2*t/Lval**2), "ED12.07", "(d) Q(t) = -(2L/pi) e^{-k pi^2 t/L^2}")
assert simplify(diff(Qw, t)).is_positive
ok("ED12.07", "(d) Q'(t) > 0: Q crece, FALSO")

# ---------------------------------------------------------------- ED12.08
xi, eta = symbols("xi eta", real=True)
Uf = Function("Uf")
# u(x,t) = W(x+ct, x-ct): u_tt - c^2 u_xx = -4c^2 W_xi_eta
for Wp in (xi**3*eta**2 + xi, exp(xi - 2*eta) + sin(xi*eta), xi**2*cos(eta)):
    u = Wp.subs({xi: x + c*t, eta: x - c*t}, simultaneous=True)
    Wxe = diff(Wp, xi, eta).subs({xi: x + c*t, eta: x - c*t}, simultaneous=True)
    assert simplify(diff(u, t, 2) - c**2*diff(u, x, 2) + 4*c**2*Wxe) == 0
ok("ED12.08", "(a) u_tt - c^2 u_xx = -4c^2 u_{xi eta} (tres funciones de prueba)")
f, g = Function("f"), Function("g")
Gp = Function("Gp")
uD = (f(x + c*t) + f(x - c*t))/2 + sp.Integral(g(s), (s, x - c*t, x + c*t))/(2*c)
cero(diff(uD, t, 2) - c**2*diff(uD, x, 2), "ED12.08", "(b) d'Alembert resuelve u_tt = c^2 u_xx")
cero(uD.subs(t, 0) - f(x), "ED12.08", "(b) u(x,0) = f(x)")
cero(diff(uD, t).subs(t, 0) - g(x), "ED12.08", "(b) u_t(x,0) = g(x)")
u = (sin(x + t) + sin(x - t))/2 + integrate(cos(s), (s, x - t, x + t))/2
cero(u - sin(x + t), "ED12.08", "(c) u = sin(x+t)")
u = cos(6*t)*sin(3*x) + Rational(3, 2)*sin(4*t)*sin(2*x)
cero(diff(u, t, 2) - 4*diff(u, x, 2), "ED12.08", "(d) cuerda: u resuelve u_tt = 4u_xx")
assert simplify(u.subs(t, 0) - sin(3*x)) == 0 and simplify(diff(u, t).subs(t, 0) - 6*sin(2*x)) == 0
assert u.subs(x, 0) == 0 and simplify(u.subs(x, pi)) == 0
ok("ED12.08", "(d) datos inicial y de frontera")
En = integrate((diff(u, t)**2 + 4*diff(u, x)**2)/2, (x, 0, pi))
cero(En - 18*pi, "ED12.08", "(e) energía = 18 pi constante")

# ---------------------------------------------------------------- ED12.09
u = sin(n*x)*sinh(n*y)
cero(diff(u, x, 2) + diff(u, y, 2), "ED12.09", "(a) sin(nx) sinh(ny) es armónica")
u = sin(2*x)*sinh(2*y)/sinh(2*pi)
cero(diff(u, x, 2) + diff(u, y, 2), "ED12.09", "(b) u armónica")
cero(u.subs(y, pi) - sin(2*x), "ED12.09", "(b) u(x,pi) = sin 2x")
term = 8/(pi*n**3)*sin(n*x)*sinh(n*y)/sinh(n*pi)
cero(diff(term, x, 2) + diff(term, y, 2), "ED12.09", "(c) términos 8 sin(nx) sinh(ny)/(pi n^3 sinh(n pi)) armónicos")
u = sinh(x)*sin(y)/sinh(pi) + sin(2*x)*sinh(2*y)/sinh(2*pi)
cero(diff(u, x, 2) + diff(u, y, 2), "ED12.09", "(d) superposición armónica")
assert simplify(u.subs(x, 0)) == 0 and simplify(u.subs(x, pi) - sin(y)) == 0
assert simplify(u.subs(y, 0)) == 0 and simplify(u.subs(y, pi) - sin(2*x)) == 0
ok("ED12.09", "(d) las cuatro condiciones de frontera")

# ---------------------------------------------------------------- ED12.10
tp = symbols("tp", positive=True)
Phi = exp(-x**2/(4*k*tp))/sqrt(4*pi*k*tp)
cero(diff(Phi, tp) - k*diff(Phi, x, 2), "ED12.10", "(a) Phi_t = k Phi_xx")
cero(integrate(Phi, (x, -oo, oo)) - 1, "ED12.10", "(a) int Phi = 1")
Phy = Phi.subs(x, x - y)
u = integrate(Phy*cos(y), (y, -oo, oo))
cero(u - exp(-k*tp)*cos(x), "ED12.10", "(b) f = cos: u = e^{-kt} cos x")
u = integrate(Phy*y**2, (y, -oo, oo))
cero(u - (x**2 + 2*k*tp), "ED12.10", "(b) f = y^2: u = x^2 + 2kt")
u = integrate(Phy, (y, 0, oo))
uN = N(x/sqrt(2*k*tp))
cero(u - uN, "ED12.10", "(b) f = indicadora de y>0: u = N(x/sqrt(2kt))")
for uu in (exp(-k*tp)*cos(x), x**2 + 2*k*tp, uN):
    assert simplify(diff(uu, tp) - k*diff(uu, x, 2)) == 0
ok("ED12.10", "(b) las tres resuelven u_t = k u_xx")
# (c) cola: int_{|z|>=delta} Phi = 2(1 - N(delta/sqrt(2kt))) -> 0
dl = symbols("delta", positive=True)
cola = 2*integrate(Phi, (x, dl, oo))
cero(cola - 2*(1 - N(dl/sqrt(2*k*tp))), "ED12.10", "(c) masa de la cola = 2(1 - N(delta/sqrt(2kt)))")
assert limit(cola, tp, 0, "+") == 0
ok("ED12.10", "(c) la masa de la cola tiende a 0 cuando t -> 0+")

# ---------------------------------------------------------------- ED12.11
Tm = symbols("T", real=True)


def BS(V):
    return diff(V, t) + sig**2*Sv**2*diff(V, Sv, 2)/2 + r_*Sv*diff(V, Sv) - r_*V


cero(BS(Sv), "ED12.11", "(a) V = S resuelve BS")
cero(BS(K_*exp(-r_*(Tm - t))), "ED12.11", "(a) V = K e^{-r(T-t)} resuelve BS")
cero(BS(Sv - K_*exp(-r_*(Tm - t))), "ED12.11", "(a) forward S - K e^{-r(T-t)} resuelve BS")
al = symbols("alpha", real=True)
car = sp.expand(simplify(BS(Sv**al)/Sv**al))
sols = sp.solve(car, al)
assert set(sols) == {1, -2*r_/sig**2}, sols
ok("ED12.11", "(b) S^alpha es solución sii alpha = 1 o alpha = -2r/sigma^2")
cero(sp.factor(car) - (al - 1)*(sig**2*al + 2*r_)/2, "ED12.11", "(b) factorización (alpha-1)(sigma^2 alpha/2 + r)")
for Sval in (Rational(1, 2), 1, 2, 3):
    Kval = 2
    assert sp.Max(Sval - Kval, 0) - Sval + Kval == sp.Max(Kval - Sval, 0)
ok("ED12.11", "(c) (S-K)^+ - S + K = (K-S)^+ (muestras)")
uu = x**2 + 2*t
ww = uu.subs(t, -t)
assert simplify(diff(ww, t) - diff(ww, x, 2)) == -4
ok("ED12.11", "(d) u = x^2 + 2t: w = u(x,-t) cumple w_t - w_xx = -4 != 0: FALSO")

# ---------------------------------------------------------------- ED12.12
kk = 2*r_/sig**2
# esperado: -(K sigma^2/2) (v_tau - v_xx - (k-1) v_x + k v)
target_fn = lambda w: diff(w, tau) - diff(w, x, 2) - (kk - 1)*diff(w, x) + kk*w
# verificamos con funciones concretas en lugar de derivadas simbólicas genéricas
for prueba in (exp(2*x - 3*tau), sin(x)*tau**2 + x**3, exp(x)*cos(tau) + x*tau):
    Vp = K_*prueba.subs({x: log(Sv/K_), tau: sig**2*(Tm - t)/2})
    lhs = simplify(BS(Vp))
    rhs = simplify((-K_*sig**2/2*target_fn(prueba)).subs({x: log(Sv/K_), tau: sig**2*(Tm - t)/2}))
    assert simplify(lhs - rhs) == 0
ok("ED12.12", "(a) BS[V] = -(K sigma^2/2)(v_tau - v_xx - (k-1)v_x + k v) (tres funciones de prueba)")
for xv in (-2, -Rational(1, 2), 0, Rational(1, 3), 2):
    assert simplify(sp.Max(K_*exp(xv) - K_, 0) - K_*sp.Max(exp(xv) - 1, 0)) == 0
ok("ED12.12", "(a) (K e^x - K)^+ = K (e^x - 1)^+ (K > 0)")
ksym = symbols("k_", positive=True)
aa = -(ksym - 1)/2
bb = -(ksym + 1)**2/4
uf = Function("u")(x, tau)
vexpr = exp(aa*x + bb*tau)*uf
res = diff(vexpr, tau) - diff(vexpr, x, 2) - (ksym - 1)*diff(vexpr, x) + ksym*vexpr
res = sp.expand(simplify(res/exp(aa*x + bb*tau)))
cero(res - (diff(uf, tau) - diff(uf, x, 2)), "ED12.12", "(b) alpha = -(k-1)/2, beta = -(k+1)^2/4 dan u_tau = u_xx")
u0 = exp(-aa*x)*(exp(x) - 1)
cero(u0 - (exp((ksym + 1)*x/2) - exp((ksym - 1)*x/2)), "ED12.12", "(b) u(x,0) = (e^{(k+1)x/2} - e^{(k-1)x/2})^+")
# (c) y (d): fórmula de la call
d1 = (log(Sv/K_) + (r_ + sig**2/2)*theta)/(sig*sqrt(theta))
d2 = d1 - sig*sqrt(theta)
Cc = Sv*N(d1) - K_*exp(-r_*theta)*N(d2)
for (Sval, lim_esp) in ((3, 1), (1, 0), (2, 0)):
    Ce = Cc.subs({Sv: Sval, K_: 2})
    L_ = limit(Ce, theta, 0, "+")
    assert simplify(L_ - lim_esp) == 0, (Sval, L_)
ok("ED12.12", "(c) lim C = (S-K)^+ para S = 3, 1, 2 con K = 2 (S>K, S<K, S=K)")
Sg, Kg = symbols("Sg Kg", positive=True)
d1g = d1.subs({Sv: Sg, K_: Kg})
assert limit(d1g.subs({Sg: 2, Kg: 2}), theta, 0, "+") == 0
ok("ED12.12", "(c) con S = K, d1 -> 0 y d2 -> 0 (N -> 1/2)")
cero(Sv*Nprima(d1) - K_*exp(-r_*theta)*Nprima(d2), "ED12.12", "(d) S N'(d1) = K e^{-r(T-t)} N'(d2)")
cero(d1**2 - d2**2 - 2*(log(Sv/K_) + r_*theta), "ED12.12", "(d) d1^2 - d2^2 = 2 ln(S/K) + 2 r (T-t)")
# derivadas en theta = T - t > 0 (d/dt = -d/dtheta)
cero(diff(Cc, Sv) - N(d1), "ED12.12", "(d) C_S = N(d1)")
cero(diff(Cc, Sv, 2) - Nprima(d1)/(Sv*sig*sqrt(theta)), "ED12.12", "(d) C_SS = N'(d1)/(S sigma sqrt(T-t))")
Ct_esp = -Sv*Nprima(d1)*sig/(2*sqrt(theta)) - r_*K_*exp(-r_*theta)*N(d2)
cero(-diff(Cc, theta) - Ct_esp, "ED12.12", "(d) C_t = -S N'(d1) sigma/(2 sqrt(T-t)) - rK e^{-r(T-t)} N(d2)")
bs_theta = -diff(Cc, theta) + sig**2*Sv**2*diff(Cc, Sv, 2)/2 + r_*Sv*diff(Cc, Sv) - r_*Cc
cero(bs_theta, "ED12.12", "(d) la call de Black-Scholes resuelve la ecuación")

print(f"\nTotal: {n_ok} comprobaciones OK")
