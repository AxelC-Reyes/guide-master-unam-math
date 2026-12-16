#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED07
(Soluciones en series de potencias).

Ejecutar:
  /private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python herramientas/checks/ED07.py

Imprime "OK ED07.kk: <qué se comprobó>" por comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (symbols, Symbol, Rational, sqrt, sin, cos, exp, log, atan, acos, pi,
                   gamma, factorial, rf, binomial, harmonic, diff, simplify, expand,
                   series, integrate, limit, oo, Poly, legendre, hermite, laguerre,
                   chebyshevt, besselj, hyper, hyperexpand, S)

x, t, s, r, lam = symbols("x t s r lambda")
xp = Symbol("xp", positive=True)
n_ok = 0


def ok(id_, msg):
    global n_ok
    n_ok += 1
    print(f"OK {id_}: {msg}")


def cero(e):
    return simplify(e) == 0


def sin_terminos_bajos(expr, var, grado):
    """expr (polinomio en var, quizá por x^r) no tiene términos de grado < grado."""
    p = Poly(expand(expr), var)
    return all(m[0] >= grado for m, c in p.terms() if c != 0)


# ======================================================================= ED07.01
L1 = lambda y: (1 + x**2) * diff(y, x, 2) + 2 * x * diff(y, x) - 2 * y
# singularidades: 1 + x^2 = 0
assert set(sp.solve(1 + x**2, x)) == {sp.I, -sp.I}
assert sp.Abs(sp.I - 0) == 1 and simplify(sp.Abs(sp.I - 1) - sqrt(2)) == 0
ok("ED07.01", "(a) puntos singulares ±i; distancias 1 desde 0 y sqrt(2) desde 1")
# recurrencia: coeficiente de x^k tras sustituir sum c_n x^n
c = symbols("c0:14")
N = 12
y = sum(c[n] * x**n for n in range(N + 2))
res = expand(L1(y))
k = symbols("k", integer=True, nonnegative=True)
for kk in range(N):
    coef = res.coeff(x, kk)
    esperado = (kk + 2) * (kk + 1) * c[kk + 2] + (kk + 2) * (kk - 1) * c[kk]
    assert cero(coef - esperado), (kk, coef)
assert cero((k * (k - 1) + 2 * k - 2) - (k + 2) * (k - 1))
ok("ED07.01", "(b) coeficiente de x^k: (k+2)(k+1)c_{k+2} + (k+2)(k-1)c_k, recurrencia c_{k+2} = -(k-1)/(k+1) c_k")
# coeficientes pares
cc = {0: S(1), 1: S(0)}
for kk in range(0, 12):
    cc[kk + 2] = -Rational(kk - 1, kk + 1) * cc[kk]
for m in range(1, 6):
    assert cc[2 * m] == (-1)**(m + 1) * Rational(1, 2 * m - 1), m
assert cc[2] == 1 and cc[4] == Rational(-1, 3) and cc[6] == Rational(1, 5)
ok("ED07.01", "(b) c_2 = c_0, c_4 = -c_0/3, c_6 = c_0/5, c_{2m} = (-1)^{m+1} c_0/(2m-1); c_3 = 0 corta la parte impar")
y2 = 1 + x * atan(x)
assert cero(L1(y2)) and cero(L1(x))
assert cero(series(y2, x, 0, 12).removeO() - sum(cc[j] * x**j for j in range(0, 12)))
ok("ED07.01", "(c) y = x y y = 1 + x arctan x son soluciones; la serie de 1 + x arctan x coincide con la de la recurrencia")
# radio: |c_{2m+2}/c_{2m}| -> 1
mm = symbols("m", positive=True)
assert limit((2 * mm - 1) / (2 * mm + 1), mm, oo) == 1
Wr = simplify(x * diff(y2, x) - y2 * 1)
assert cero(Wr.subs(x, 0) - (-1))
W12 = y2 * diff(x, x) - diff(y2, x) * x
assert cero(W12.subs(x, 0) - 1)
ok("ED07.01", "(c)(d) radio de 1 + x arctan x es exactamente 1; y = x tiene radio infinito; W(x, y2)(0) = -1 != 0")

# ======================================================================= ED07.02
Lr = lambda X: diff(X, t, 2) + (1 + t) * X
a = {0: S(1), 1: S(0)}
a[2] = -a[0] / 2
for kk in range(1, 10):
    a[kk + 2] = (-a[kk] - a[kk - 1]) / ((kk + 2) * (kk + 1))
assert [a[j] for j in range(6)] == [1, 0, Rational(-1, 2), Rational(-1, 6), Rational(1, 24), Rational(1, 30)]
X = sum(a[j] * t**j for j in range(12))
assert sin_terminos_bajos(Lr(X), t, 10)
ok("ED07.02", "(b)(c) recurrencia (k+2)(k+1)c_{k+2} = -c_k - c_{k-1}; x(t) = 1 - t^2/2 - t^3/6 + t^4/24 + t^5/30 + ...")
d = expand(sum(a[j] * t**j for j in range(6)) - series(cos(t), t, 0, 6).removeO())
assert cero(d - (-t**3 / 6 + t**5 / 30))
ok("ED07.02", "(d) x(t) - cos t = -t^3/6 + t^5/30 + ... (hasta grado 5)")
# cambio s = -(1+t): x(t) = w(s) con w'' = s w; se comprueba con las funciones de Airy
# comprobación con funciones de Airy
Xa = sp.airyai(-(1 + t))
assert cero(Lr(Xa)) and cero(Lr(sp.airybi(-(1 + t))))
ok("ED07.02", "(e) x(t) = Ai(-(1+t)) y Bi(-(1+t)) resuelven x'' + (1+t)x = 0: es Airy con s = -(1+t)")

# ======================================================================= ED07.03
def p0q0(P, Q, x0):
    return limit((x - x0) * P, x, x0), limit((x - x0)**2 * Q, x, x0)


# (i) x(x-2)^2 y'' + 3y' + (x-2) y = 0
P = 3 / (x * (x - 2)**2); Q = (x - 2) / (x * (x - 2)**2)
p0, q0 = p0q0(P, Q, 0)
assert p0 == Rational(3, 4) and q0 == 0
assert set(sp.solve(r * (r - 1) + p0 * r + q0, r)) == {0, Rational(1, 4)}
assert limit((x - 2) * P, x, 2, "+") == oo
ok("ED07.03", "(i) x=0 regular, p0 = 3/4, q0 = 0, r = 0, 1/4 (caso 1); x=2 irregular ((x-2)P = 3/(x(x-2)) no acotada)")
# (ii) x^2 y'' + x cos x y' + sin x y = 0
p0, q0 = cos(x).subs(x, 0), sin(x).subs(x, 0)
assert (p0, q0) == (1, 0)
assert sp.solve(r * (r - 1) + p0 * r + q0, r) == [0]
ok("ED07.03", "(ii) x=0 regular, p0 = 1, q0 = 0, r^2 = 0 (caso 2)")
# (iii) x^2(1-x) y'' - 2x y' + 2y = 0
P = -2 * x / (x**2 * (1 - x)); Q = 2 / (x**2 * (1 - x))
p0, q0 = p0q0(P, Q, 0)
assert (p0, q0) == (-2, 2)
assert set(sp.solve(r * (r - 1) + p0 * r + q0, r)) == {1, 2}
p1, q1 = p0q0(P, Q, 1)
assert (p1, q1) == (2, 0)
assert set(sp.solve(r * (r - 1) + p1 * r + q1, r)) == {0, -1}
assert cero(simplify((x - 1) * P - 2 / x)) and cero(simplify((x - 1)**2 * Q - (-2 * (x - 1) / x**2)))
ok("ED07.03", "(iii) x=0: r = 1, 2; x=1: (x-1)P = 2/x, (x-1)^2Q = -2(x-1)/x^2, r = 0, -1 (caso 3 en ambos)")
# (iv) x^3 y'' + x y' - y = 0
P = x / x**3; Q = -1 / x**3
assert cero(simplify(x * P - 1 / x))
assert cero(x**3 * 0 + x * 1 - x)
ok("ED07.03", "(iv) xP = 1/x no analítica: x=0 irregular; y = x es solución")
y4 = x * exp(1 / x)
assert cero(x**3 * diff(y4, x, 2) + x * diff(y4, x) - y4)
assert cero(simplify(exp(-integrate(1 / x**2, x)) - exp(1 / x))) and cero(integrate(exp(1 / x) / x**2, x) + exp(1 / x))
ok("ED07.03", "(iv) reducción de orden: y2 = x e^{1/x} también es solución (singularidad esencial en 0)")

# ======================================================================= ED07.04
L4 = lambda y: 3 * x * diff(y, x, 2) + diff(y, x) - y
# ecuación indicial y recurrencia con y = sum c_n x^{n+r}
n_ = symbols("n", integer=True, positive=True)
# coeficiente de x^{n+r-1}: 3(n+r)(n+r-1)c_n + (n+r)c_n - c_{n-1}
assert cero(expand(3 * (n_ + r) * (n_ + r - 1) + (n_ + r) - (n_ + r) * (3 * n_ + 3 * r - 2)))
assert set(sp.solve(3 * r * (r - 1) + r, r)) == {0, Rational(2, 3)}
ok("ED07.04", "indicial 3r^2 - 2r = 0, r = 0, 2/3; recurrencia c_n = c_{n-1}/((n+r)(3n+3r-2))")
for rr, esperado in [(S(0), [1, 1, Rational(1, 8), Rational(1, 168)]),
                     (Rational(2, 3), [1, Rational(1, 5), Rational(1, 80), Rational(1, 2640)])]:
    cf = [S(1)]
    for nn in range(1, 12):
        cf.append(cf[-1] / ((nn + rr) * (3 * nn + 3 * rr - 2)))
    assert cf[:4] == esperado, (rr, cf[:4])
    # fórmula cerrada
    for nn in range(0, 8):
        if rr == 0:
            f = 1 / (factorial(nn) * sp.prod([3 * j - 2 for j in range(1, nn + 1)]))
        else:
            f = 1 / (factorial(nn) * sp.prod([3 * j + 2 for j in range(1, nn + 1)]))
        assert cf[nn] == f
    yy = sum(cf[nn] * xp**(nn + rr) for nn in range(12))
    resid = simplify(L4(yy.subs(xp, x)).subs(x, xp) / xp**(rr - 1))
    assert sin_terminos_bajos(resid, xp, 12)
ok("ED07.04", "r=0: 1, 1, 1/8, 1/168 = 1/(n! prod(3k-2)); r=2/3: 1, 1/5, 1/80, 1/2640 = 1/(n! prod(3k+2)); series truncadas anulan la EDO")
assert limit(1 / ((n_) * (3 * n_ - 2)), n_, oo) == 0
ok("ED07.04", "cociente |c_n/c_{n-1}| -> 0: convergen para todo x > 0")

# ======================================================================= ED07.05
L5 = lambda y: x * diff(y, x, 2) + (1 - x) * diff(y, x) - y
assert cero(L5(exp(x)))
# recurrencia: (n+r)^2 c_n = (n+r) c_{n-1}
yv = sum(c[j] * x**j for j in range(10))
res = expand(L5(yv))
for nn in range(1, 9):
    assert cero(res.coeff(x, nn - 1) - (nn**2 * c[nn] - nn * c[nn - 1]))
ok("ED07.05", "(a)(b) indicial r^2 = 0; recurrencia n^2 c_n = n c_{n-1}; y1 = e^x")
# reducción de orden: P = (1-x)/x, e^{-int P} = e^x/x
Pint = integrate((1 - xp) / xp, xp)
assert cero(simplify(exp(-Pint) - exp(xp) / xp))
assert cero(simplify(exp(-Pint) / exp(2 * xp) - exp(-xp) / xp))
ok("ED07.05", "(c) e^{-int P} = e^x/x, integrando e^{-x}/x")
# y2 = e^x ln x - sum H_n x^n/n!
Nn = 12
u = -sum(harmonic(nn) * x**nn / factorial(nn) for nn in range(1, Nn))
ser_e = sum(x**j / factorial(j) for j in range(Nn))
ser_int = sum((-1)**j * x**j / (j * factorial(j)) for j in range(1, Nn))
assert sin_terminos_bajos(expand(ser_e * ser_int - u), x, Nn)
assert [-harmonic(j) / factorial(j) for j in range(1, 4)] == [-1, Rational(-3, 4), Rational(-11, 36)]
ok("ED07.05", "(c) e^x * sum (-1)^n x^n/(n n!) = -sum H_n x^n/n! = -x - 3x^2/4 - 11x^3/36 - ...")
# L[y1 ln x + u] = 2 y1' - y1 + L[u]
uu = sp.Function("u")(x)
y1 = exp(x)
assert cero(expand(L5(y1 * log(x) + uu) - (2 * diff(y1, x) - y1 + L5(uu))))
# recurrencia de u: n c_n - c_{n-1} = -1/n!
for nn in range(1, 10):
    cn = -harmonic(nn) / factorial(nn); cm = -harmonic(nn - 1) / factorial(nn - 1)
    assert cero(nn * cn - cm + 1 / factorial(nn))
ures = expand(L5(u) + ser_e)
assert sin_terminos_bajos(ures, x, Nn - 2)
ok("ED07.05", "(d) L[y1 ln x + u] = e^x + L[u]; u = -sum H_n x^n/n! cumple n c_n - c_{n-1} = -1/n! y L[u] = -e^x")
# y2 exacta: e^x (ln x + Ei-part); comprobación con Ei
y2e = exp(xp) * sp.Ei(-xp)
assert cero(simplify(L5(y2e.subs(xp, x)).subs(x, xp)))
ok("ED07.05", "y2 = e^x Ei(-x) = e^x(ln x + gamma + sum...) es solución (comprobación simbólica)")
W = simplify(exp(xp) * diff(y2e, xp) - y2e * exp(xp))
assert cero(W - exp(xp) / xp)
ok("ED07.05", "(c) W(y1, y2) = e^x/x != 0 en x > 0 (Abel: C e^{-int P})")

# ======================================================================= ED07.06
LB = lambda y: x**2 * diff(y, x, 2) + x * diff(y, x) + x**2 * y
M = 8
cr = {0: S(1), 1: S(0)}
for nn in range(2, 2 * M + 1):
    cr[nn] = -cr[nn - 2] / (nn + r)**2
xs = symbols("xs", positive=True)
mu = symbols("mu")
assert cero(simplify(LB(x**mu) - (mu**2 * x**mu + x**(mu + 2))))
# L[x^{n+r}] = (n+r)^2 x^{n+r} + x^{n+r+2}; dividimos entre x^r
resid = expand(sum(cr[nn] * ((nn + r)**2 * x**nn + x**(nn + 2)) for nn in range(2 * M + 1)))
bajo = sum(resid.coeff(x, j) * x**j for j in range(0, 2 * M + 1))
assert cero(bajo - r**2)
ok("ED07.06", "(a) L[y(x,r)] = r^2 x^r + (términos de grado > 2M) con c_1 = 0, c_n = -c_{n-2}/(n+r)^2")
for m in range(0, M + 1):
    assert cero(cr[2 * m] - (-1)**m / sp.prod([(2 * j + r)**2 for j in range(1, m + 1)]))
    assert cr[2 * m].subs(r, 0) == (-1)**m / (4**m * factorial(m)**2)
J0s = sum(cr[2 * m].subs(r, 0) * x**(2 * m) for m in range(M + 1))
assert cero(series(besselj(0, x), x, 0, 2 * M + 1).removeO() - J0s)
ok("ED07.06", "(b) c_{2m}(0) = (-1)^m/(4^m (m!)^2): la serie coincide con J_0")
for m in range(1, M + 1):
    dc = diff(cr[2 * m], r).subs(r, 0)
    assert cero(dc - (-1)**(m + 1) * harmonic(m) / (4**m * factorial(m)**2)), m
assert [diff(cr[2 * m], r).subs(r, 0) for m in (1, 2, 3)] == [Rational(1, 4), Rational(-3, 128), Rational(11, 13824)]
ok("ED07.06", "(c)(d) c'_{2m}(0) = (-1)^{m+1} H_m/(4^m (m!)^2): 1/4, -3/128, 11/13824")
# y2 = J0 ln x + sum c'_{2m}(0) x^{2m} anula L hasta orden alto
y2B = J0s * log(x) + sum(diff(cr[2 * m], r).subs(r, 0) * x**(2 * m) for m in range(1, M + 1))
rB = expand(simplify(LB(y2B)))
rB_log = expand(rB.coeff(log(x)))
rB_sin = expand(rB - rB_log * log(x))
assert sin_terminos_bajos(rB_log, x, 2 * M + 1) and sin_terminos_bajos(rB_sin, x, 2 * M + 1)
ok("ED07.06", "(d) y2 = J0 ln x + x^2/4 - 3x^4/128 + ... anula L hasta grado 2M")
# y2 = Y0 * pi/2 - (ln 2 - gamma) J0
Y = sp.bessely(0, xp) * pi / 2 + (log(2) - sp.EulerGamma) * besselj(0, xp)
for v in (Rational(1, 2), Rational(1, 5)):
    val = (Y - (J0s.subs(x, xp) * log(xp) + sum(diff(cr[2 * m], r).subs(r, 0) * xp**(2 * m) for m in range(1, M + 1)))).subs(xp, v)
    assert abs(sp.N(val, 30)) < 1e-12
ok("ED07.06", "y2 coincide numéricamente con (pi/2) Y_0 + (ln 2 - gamma) J_0 (comprobación externa)")
assert limit(log(xp) * besselj(0, xp), xp, 0, "+") == -oo
ok("ED07.06", "(e) J0(x) ln x -> -inf cuando x -> 0+: y2 no acotada")

# ======================================================================= ED07.07
LL = lambda y, nn: (1 - x**2) * diff(y, x, 2) - 2 * x * diff(y, x) + nn * (nn + 1) * y
kk_ = symbols("k")
nsym = symbols("n")
assert cero(expand(kk_ * (kk_ - 1) + 2 * kk_ - nsym * (nsym + 1) - (-(nsym - kk_) * (nsym + kk_ + 1))))
ok("ED07.07", "(a) k(k-1) + 2k - n(n+1) = -(n-k)(n+k+1): c_{k+2} = -(n-k)(n+k+1)/((k+2)(k+1)) c_k")
P = {0: S(1), 1: x, 2: (3 * x**2 - 1) / 2, 3: (5 * x**3 - 3 * x) / 2}
for nn, pol in P.items():
    assert cero(LL(pol, nn))
    assert pol.subs(x, 1) == 1
    assert cero(pol - legendre(nn, x))
    rod = diff((x**2 - 1)**nn, x, nn) / (2**nn * factorial(nn))
    assert cero(expand(rod - pol))
# recurrencia n=2: c2 = -3 c0 ; n=3: c3 = -5/3 c1
assert -Rational((2 - 0) * (2 + 0 + 1), 2) == -3
assert -Rational((3 - 1) * (3 + 1 + 1), 6) == Rational(-5, 3)
ok("ED07.07", "(b)(c) P0..P3 resuelven Legendre, P_n(1) = 1, c2 = -3c0 (n=2), c3 = -5c1/3 (n=3); Rodrigues reproduce P0..P3")
assert integrate(P[1] * P[3], (x, -1, 1)) == 0 and integrate(P[2]**2, (x, -1, 1)) == Rational(2, 5)
assert integrate(P[0] * P[2], (x, -1, 1)) == 0
assert cero(diff((x**2 - 1)**3, x, 3) - (120 * x**3 - 72 * x))
ok("ED07.07", "(d) int P1P3 = 0, int P0P2 = 0, int P2^2 = 2/5; D^3 (x^2-1)^3 = 120x^3 - 72x")

# ======================================================================= ED07.08
LH = lambda y, l: diff(y, x, 2) - 2 * x * diff(y, x) + l * y
cH = {0: S(1), 1: S(0)}
for kk in range(0, 8):
    cH[kk + 2] = Rational(2 * kk - 8, (kk + 2) * (kk + 1)) * cH[kk]
assert cH[2] == -4 and cH[4] == Rational(4, 3) and cH[6] == 0
H4 = 12 * (1 - 4 * x**2 + Rational(4, 3) * x**4)
assert cero(H4 - (16 * x**4 - 48 * x**2 + 12)) and cero(H4 - hermite(4, x)) and cero(LH(H4, 8))
ok("ED07.08", "(a) lambda=8: c2 = -4c0, c4 = 4c0/3, c6 = 0; c0 = 12 da H4 = 16x^4 - 48x^2 + 12")
# grado: coeficiente de x^d en L[y] es (lambda - 2d) a_d
dd, ad = symbols("d a_d")
yy = ad * x**dd
assert cero(expand(diff(x**dd, x, 2) * 0 + (-2 * x * diff(x**dd, x) + lam * x**dd) / x**dd - (lam - 2 * dd)))
ok("ED07.08", "(b) término de mayor grado de L[a_d x^d + ...] es (lambda - 2d) a_d x^d")
yf = sp.Function("y")(x)
expr = diff(LH(yf, 2 * nsym), x)
objetivo = LH(diff(yf, x), 2 * (nsym - 1))
assert cero(expand(expr - objetivo))
ok("ED07.08", "(c) d/dx [y'' - 2xy' + 2n y] = (y')'' - 2x(y')' + 2(n-1) y'")
for nn in range(1, 7):
    assert cero(diff(hermite(nn, x), x) - 2 * nn * hermite(nn - 1, x))
assert cero(diff(H4, x) - 8 * (8 * x**3 - 12 * x))
ok("ED07.08", "(c) H_n' = 2n H_{n-1} para n = 1..6; H4' = 8 H3")
LG = lambda y, l: x * diff(y, x, 2) + (1 - x) * diff(y, x) + l * y
# recurrencia r=0: n^2 c_n = (n - 1 - lambda) c_{n-1}
yv = sum(c[j] * x**j for j in range(8))
res = expand(LG(yv, lam))
for nn in range(1, 7):
    assert cero(res.coeff(x, nn - 1) - (nn**2 * c[nn] - (nn - 1 - lam) * c[nn - 1]))
cL = [S(1)]
for nn in range(1, 6):
    cL.append(Rational(nn - 4, nn**2) * cL[-1])
assert cL[:5] == [1, -3, Rational(3, 2), Rational(-1, 6), 0]
L3 = 1 - 3 * x + Rational(3, 2) * x**2 - x**3 / 6
L2 = 1 - 2 * x + x**2 / 2
assert cero(LG(L3, 3)) and cero(LG(L2, 2)) and cero(L3 - laguerre(3, x)) and cero(L2 - laguerre(2, x))
for nn, pol in [(2, L2), (3, L3)]:
    assert cero(simplify(exp(x) / factorial(nn) * diff(x**nn * exp(-x), x, nn) - pol))
pp = x**3
D1 = lambda g: diff(g, x) - g
assert cero(expand(D1(D1(D1(pp))) - (-x**3 + 9 * x**2 - 18 * x + 6)))
assert cero(simplify(diff(exp(-x) * pp, x, 3) - exp(-x) * (-x**3 + 9 * x**2 - 18 * x + 6)))
ok("ED07.08", "(d) Laguerre: n^2 c_n = (n-1-lambda)c_{n-1}; L2 = 1 - 2x + x^2/2, L3 = 1 - 3x + 3x^2/2 - x^3/6; Rodrigues e^x/n! D^n(x^n e^{-x})")

# ======================================================================= ED07.09
nn_ = 5
u9 = (x**2 - 1)**nn_
assert cero((x**2 - 1) * diff(u9, x) - 2 * nn_ * x * u9)
for nn in range(0, 8):
    v = diff((x**2 - 1)**nn, x, nn)
    assert cero(expand((1 - x**2) * diff(v, x, 2) - 2 * x * diff(v, x) + nn * (nn + 1) * v))
    assert v.subs(x, 1) == 2**nn * factorial(nn)
    assert Poly(v, x).LC() == factorial(2 * nn) / factorial(nn)
ok("ED07.09", "(a)(b)(c) (x^2-1)u' = 2nxu; v = D^n (x^2-1)^n resuelve Legendre, v(1) = 2^n n!, coef. principal (2n)!/n! (n = 0..7)")
# derivación de Leibniz simbólica: coeficientes de la ecuación en v
nS = symbols("n")
lhs_v2 = 1; lhs_v1 = (nS + 1) * 2 * x; lhs_v0 = binomial(nS + 1, 2) * 2
rhs_v1 = 2 * nS * x; rhs_v0 = 2 * nS * (nS + 1)
assert cero(expand(lhs_v1 - rhs_v1 - 2 * x))
assert cero(expand(lhs_v0 - rhs_v0 + nS * (nS + 1)))
ok("ED07.09", "(b) Leibniz: (x^2-1)v'' + 2x v' + [n(n+1) - 2n(n+1)] v = 0")
# grado de soluciones polinomiales de Legendre: -d(d+1) + n(n+1) = 0
dsym = symbols("d")
assert cero(expand(-dsym * (dsym - 1) - 2 * dsym + nS * (nS + 1) - (nS - dsym) * (nS + dsym + 1)))
ok("ED07.09", "(c) coeficiente principal de L[x^d]: n(n+1) - d(d+1) = (n-d)(n+d+1)")
for nn in range(1, 6):
    uu9 = (x**2 - 1)**nn
    for j in range(nn):
        assert diff(uu9, x, j).subs(x, 1) == 0 and diff(uu9, x, j).subs(x, -1) == 0
    for kk in range(nn):
        assert integrate(x**kk * legendre(nn, x), (x, -1, 1)) == 0
for m in range(5):
    for nn in range(5):
        if m != nn:
            assert integrate(legendre(m, x) * legendre(nn, x), (x, -1, 1)) == 0
ok("ED07.09", "(d) D^j (x^2-1)^n se anula en ±1 para j < n; int x^k P_n = 0 (k < n); ortogonalidad P_m, P_n para m,n <= 4")

# ======================================================================= ED07.10
LF = lambda y, al, be, ga: x * (1 - x) * diff(y, x, 2) + (ga - (al + be + 1) * x) * diff(y, x) - al * be * y
assert set(sp.solve([sp.Symbol("A") + sp.Symbol("B") - 3, sp.Symbol("A") * sp.Symbol("B") - 2],
                    [sp.Symbol("A"), sp.Symbol("B")], dict=False)) == {(1, 2), (2, 1)}
for nn in range(8):
    assert rf(1, nn) * rf(2, nn) / (factorial(nn) * rf(1, nn)) == nn + 1
f10 = (1 - x)**-2
assert cero(LF(f10, 1, 2, 1))
assert cero(x * (1 - x) * diff(f10, x, 2) + (1 - 4 * x) * diff(f10, x) - 2 * f10)
assert cero(series(f10, x, 0, 10).removeO() - sum((j + 1) * x**j for j in range(10)))
ok("ED07.10", "(a) alpha=1, beta=2, gamma=1; (1)_n(2)_n/(n!(1)_n) = n+1; 2F1 = (1-x)^{-2} resuelve la ecuación")
for nn in range(8):
    assert rf(1, nn)**2 / (factorial(nn) * rf(2, nn)) == Rational(1, nn + 1)
assert cero(series(log(1 + x), x, 0, 12).removeO() - x * sum((-x)**j / (j + 1) for j in range(11)))
assert cero(hyperexpand(x * hyper([1, 1], [2], -x)) - log(1 + x))
ok("ED07.10", "(b) (1)_n^2/(n!(2)_n) = 1/(n+1); x 2F1(1,1;2;-x) = ln(1+x)")
# (c) 2x(1-x)y'' + (1-5x)y' - y = 0 -> gamma = 1/2, alpha+beta = 3/2, alpha beta = 1/2
A_, B_ = symbols("A B")
sol = sp.solve([A_ + B_ - Rational(3, 2), A_ * B_ - Rational(1, 2)], [A_, B_])
assert set(sol) == {(Rational(1, 2), 1), (1, Rational(1, 2))}
yc1 = 1 / (1 - x)
yc2 = sqrt(xp) / (1 - xp)
Lc = lambda y, v: 2 * v * (1 - v) * diff(y, v, 2) + (1 - 5 * v) * diff(y, v) - y
assert cero(Lc(yc1, x)) and cero(Lc(yc2, xp))
assert cero(2 * LF(yc1, Rational(1, 2), 1, Rational(1, 2)) - Lc(yc1, x))
assert set(sp.solve(r * (r - 1) + Rational(1, 2) * r, r)) == {0, Rational(1, 2)}
for nn in range(8):
    assert rf(Rational(1, 2), nn) * rf(1, nn) / (factorial(nn) * rf(Rational(1, 2), nn)) == 1
ok("ED07.10", "(c) gamma = 1/2, {alpha, beta} = {1/2, 1}; indicial r = 0, 1/2; 1/(1-x) y sqrt(x)/(1-x) son soluciones")
W10 = simplify(yc1.subs(x, xp) * diff(yc2, xp) - yc2 * diff(yc1.subs(x, xp), xp))
assert cero(W10 - 1 / (2 * sqrt(xp) * (1 - xp)**2))
ok("ED07.10", "(c) W = 1/(2 sqrt(x)(1-x)^2) != 0 en (0,1)")
xx = x
tot = expand((-Rational(1, 2) * (1 - xx)**2 + 2 * xx * (1 - xx) + 4 * xx**2) + Rational(1, 2) * (1 - 5 * xx) * (1 + xx) - xx * (1 - xx))
assert tot == 0
assert cero(expand(simplify(Lc(yc2, xp) * sqrt(xp) * (1 - xp)**2)))
ok("ED07.10", "(c) cuenta a mano tras multiplicar por sqrt(x)(1-x)^2: suma 0")

# ======================================================================= ED07.11
LB2 = lambda y: xp**2 * diff(y, xp, 2) + xp * diff(y, xp) + (xp**2 - Rational(1, 4)) * y
assert set(sp.solve(r**2 - Rational(1, 4), r)) == {Rational(1, 2), Rational(-1, 2)}
assert cero(expand((nsym + Rational(1, 2))**2 - Rational(1, 4) - nsym * (nsym + 1)))
assert cero(expand((nsym - Rational(1, 2))**2 - Rational(1, 4) - nsym * (nsym - 1)))
ok("ED07.11", "(a)(b) r = ±1/2; (n+1/2)^2 - 1/4 = n(n+1), (n-1/2)^2 - 1/4 = n(n-1)")
# r = 1/2
cb = {0: S(1), 1: S(0)}
for nn in range(2, 14):
    cb[nn] = -cb[nn - 2] / (nn * (nn + 1))
for m in range(7):
    assert cb[2 * m] == (-1)**m / factorial(2 * m + 1)
cb2 = {0: S(1), 1: S(0)}
for nn in range(2, 14):
    cb2[nn] = -cb2[nn - 2] / (nn * (nn - 1))
for m in range(7):
    assert cb2[2 * m] == (-1)**m / factorial(2 * m)
assert cero(LB2(sin(xp) / sqrt(xp))) and cero(LB2(cos(xp) / sqrt(xp)))
ok("ED07.11", "(b)(c) r=1/2: c_{2m} = (-1)^m/(2m+1)! -> x^{-1/2} sin x; r=-1/2: c_{2m} = (-1)^m/(2m)! -> x^{-1/2} cos x")
for nn in range(8):
    assert cero(gamma(nn + Rational(3, 2)) - factorial(2 * nn + 1) * sqrt(pi) / (4**nn * factorial(nn) * 2))
    term = (-1)**nn / (factorial(nn) * gamma(nn + Rational(3, 2))) * (xp / 2)**(2 * nn + Rational(1, 2))
    assert cero(simplify(term - sqrt(2 / (pi * xp)) * (-1)**nn * xp**(2 * nn + 1) / factorial(2 * nn + 1)))
assert cero(simplify(besselj(Rational(1, 2), xp) - sqrt(2 / (pi * xp)) * sin(xp)))
ok("ED07.11", "(d) Gamma(n+3/2) = (2n+1)! sqrt(pi)/(2 4^n n!); J_{1/2} = sqrt(2/(pi x)) sin x")
nu = symbols("nu")
uf = sp.Function("u")(xp)
yv = uf / sqrt(xp)
expr = xp**2 * diff(yv, xp, 2) + xp * diff(yv, xp) + (xp**2 - nu**2) * yv
assert cero(expand(simplify(expr / xp**Rational(3, 2)) - (diff(uf, xp, 2) + (1 - (nu**2 - Rational(1, 4)) / xp**2) * uf)))
ok("ED07.11", "(e) y = u/sqrt(x): x^2y'' + xy' + (x^2 - nu^2)y = x^{3/2}[u'' + (1 - (nu^2 - 1/4)/x^2) u]")

# ======================================================================= ED07.12
LC = lambda y, l: (1 - x**2) * diff(y, x, 2) - x * diff(y, x) + l**2 * y
th = symbols("theta")
yf = sp.Function("Y")
# con x = cos(theta): (1-x^2) y_xx - x y_x = y_thth
Yth = yf(th)
yx = diff(Yth, th) / (-sin(th))
yxx = diff(yx, th) / (-sin(th))
assert cero(simplify((1 - cos(th)**2) * yxx - cos(th) * yx - diff(Yth, th, 2)))
ok("ED07.12", "(a) con x = cos(theta): (1-x^2)y'' - xy' = d^2y/dtheta^2")
assert cero(simplify(LC(acos(x), 0))) and cero(LC(S(1), 0))
ok("ED07.12", "(a) lambda = 0: 1 y arccos x son soluciones")
for nn in range(0, 7):
    Tn = cos(nn * acos(x))
    assert cero(simplify(LC(Tn, nn)))
    assert cero(simplify(LC(sin(nn * acos(x)), nn)))
ok("ED07.12", "(a) cos(n arccos x) y sin(n arccos x) resuelven Chebyshev con lambda = n (n = 0..6)")
assert cero(sp.expand_trig(cos(4 * th) + cos(2 * th) - 2 * cos(th) * cos(3 * th)))
T = {0: S(1), 1: x}
for nn in range(1, 6):
    T[nn + 1] = expand(2 * x * T[nn] - T[nn - 1])
assert T[2] == 2 * x**2 - 1 and T[3] == 4 * x**3 - 3 * x and T[4] == 8 * x**4 - 8 * x**2 + 1
for nn in range(7):
    assert cero(T[nn] - chebyshevt(nn, x))
    assert cero(sp.expand_trig(cos(nn * th)) - T[nn].subs(x, cos(th)))
ok("ED07.12", "(b) T_{n+1} = 2x T_n - T_{n-1}; T2 = 2x^2-1, T3 = 4x^3-3x, T4 = 8x^4-8x^2+1; T_n(cos theta) = cos(n theta)")
# recurrencia c_{k+2} = (k^2 - lambda^2)/((k+2)(k+1)) c_k
yv = sum(c[j] * x**j for j in range(12))
res = expand(LC(yv, lam))
for kk in range(0, 9):
    assert cero(res.coeff(x, kk) - ((kk + 2) * (kk + 1) * c[kk + 2] - (kk**2 - lam**2) * c[kk]))
c3 = Rational(1 - 9, 6)
assert c3 == Rational(-4, 3)
assert cero(-3 * (x - Rational(4, 3) * x**3) - T[3])
ok("ED07.12", "(c) recurrencia c_{k+2} = (k^2 - lambda^2)/((k+2)(k+1)) c_k; lambda=3: c3 = -4c1/3, c1 = -3 da T3")
ce = {0: S(-1), 1: S(0)}
for kk in range(0, 10):
    ce[kk + 2] = Rational(kk**2 - 9, (kk + 2) * (kk + 1)) * ce[kk]
assert ce[2] == Rational(9, 2)
f = sqrt(1 - x**2) * (4 * x**2 - 1)
assert cero(series(f, x, 0, 12).removeO() - sum(ce[j] * x**j for j in range(12)))
assert all(ce[2 * m] != 0 for m in range(6))
assert cero(simplify(sp.expand_trig(sin(3 * acos(x))) - f))
assert cero(simplify(LC(f, 3)))
ok("ED07.12", "(d) solución par con c0 = -1: sqrt(1-x^2)(4x^2-1) = sin(3 arccos x), no polinomial (c_{2m} != 0)")
# f no es polinomio: f^2 = (1-x^2)(4x^2-1)^2 tiene grado impar? grado 6; f'' no acotada en 1
assert limit(diff(f, x), x, 1, "-") == -oo
assert cero(simplify(diff(f, x) - (-x * (4 * x**2 - 1) / sqrt(1 - x**2) + 8 * x * sqrt(1 - x**2))))
ok("ED07.12", "(d) f'(x) -> -inf cuando x -> 1-: f no es polinomio")

print(f"Todas las comprobaciones de ED07 pasaron ({n_ok}).")
