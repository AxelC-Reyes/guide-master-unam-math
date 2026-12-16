#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED08 (Transformada de Laplace).

Uso:  <venv>/bin/python herramientas/checks/ED08.py
Imprime "OK ED08.kk: ..." por cada comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (Symbol, symbols, exp, sin, cos, sinh, cosh, pi, oo, Integral, integrate,
                   Heaviside, DiracDelta, Piecewise, Eq, Rational, factorial, simplify, apart,
                   laplace_transform, inverse_laplace_transform, limit, diff, Function, I, re, im,
                   sqrt, series, expand, together, cancel, Matrix, eye, det, nsimplify)

t = Symbol("t", positive=True)
tau = Symbol("tau", positive=True)
s = Symbol("s", positive=True)
a, b, c = symbols("a b c", positive=True)
n = Symbol("n", integer=True, nonnegative=True)
eps = Symbol("epsilon", positive=True)


def L(f):
    """Transformada de Laplace sin condiciones."""
    return laplace_transform(f, t, s, noconds=True)


def Linv(F):
    """Inversa, con Heaviside(t) -> 1 porque solo nos importa t > 0."""
    return inverse_laplace_transform(F, s, t).subs(Heaviside(t), 1)


def igual(A, B):
    return simplify(A - B) == 0


def ok(id_, texto):
    print(f"OK {id_}: {texto}")


# ---------------------------------------------------------------------------
# ED08.01  Tabla básica deducida desde la definición
def def_lap(f):
    """Transformada por la definición (integral impropia directa)."""
    return simplify(integrate(exp(-s * t) * f, (t, 0, oo)))


assert igual(def_lap(1), 1 / s)
ok("ED08.01", "L{1} = 1/s por la definición")
# (b) e^{at}: la integral por definición con s > a
s_big = Symbol("s_big", positive=True)  # s = a + s_big > a
assert igual(simplify(integrate(exp(-(a + s_big) * t) * exp(a * t), (t, 0, oo))), 1 / s_big)
ok("ED08.01", "L{e^{at}} = 1/(s-a) para s > a")
# la integral diverge si s = a (integrando 1): int_0^R 1 = R -> oo
R = Symbol("R", positive=True)
assert limit(integrate(exp(-a * t) * exp(a * t), (t, 0, R)), R, oo) == oo
ok("ED08.01", "la integral de e^{at} e^{-st} diverge cuando s = a")
for k in range(0, 6):
    assert igual(def_lap(t**k), factorial(k) / s**(k + 1))
    # la recursión L{t^k} = (k/s) L{t^{k-1}}
    if k >= 1:
        assert igual(def_lap(t**k), (k / s) * def_lap(t**(k - 1)))
ok("ED08.01", "L{t^n} = n!/s^{n+1} para n = 0..5 y la recursión L{t^n} = (n/s)L{t^{n-1}}")
assert igual(L(cosh(a * t)), s / (s**2 - a**2)) or igual(def_lap(cosh(a * t)).subs(s, a + s_big), (a + s_big) / ((a + s_big)**2 - a**2))
assert igual(simplify(Rational(1, 2) * (1 / (s - a) + 1 / (s + a))), s / (s**2 - a**2))
assert igual(simplify(Rational(1, 2) * (1 / (s - a) - 1 / (s + a))), a / (s**2 - a**2))
ok("ED08.01", "L{cosh at} = s/(s^2-a^2) y L{sinh at} = a/(s^2-a^2) vía linealidad")
# (e) integral compleja: 1/(s - ib) = (s + ib)/(s^2+b^2), partes real e imaginaria
z = 1 / (s - I * b)
assert igual(re(z), s / (s**2 + b**2)) and igual(im(z), b / (s**2 + b**2))
assert igual(def_lap(cos(b * t)), s / (s**2 + b**2)) and igual(def_lap(sin(b * t)), b / (s**2 + b**2))
ok("ED08.01", "L{cos bt} = s/(s^2+b^2), L{sin bt} = b/(s^2+b^2) por la definición y vía 1/(s-ib)")

# ---------------------------------------------------------------------------
# ED08.02  Linealidad y traslación en s
for f, F in [(t**2, 2 / s**3), (sin(3 * t), 3 / (s**2 + 9)), (cosh(2 * t), s / (s**2 - 4))]:
    for aa in [3, -2, 1]:
        assert igual(L(exp(aa * t) * f), F.subs(s, s - aa))
ok("ED08.02", "traslación en s: L{e^{at} f} = F(s-a) en tres ejemplos y tres valores de a")
casos_b = [
    (t**2 * exp(3 * t), 2 / (s - 3)**3),
    (exp(-2 * t) * sin(3 * t), 3 / ((s + 2)**2 + 9)),
    (exp(t) * cosh(2 * t), (s - 1) / ((s - 3) * (s + 1))),
    ((1 + exp(-t))**2, 1 / s + 2 / (s + 1) + 1 / (s + 2)),
    (sin(t)**2, 2 / (s * (s**2 + 4))),
]
for f, F in casos_b:
    assert igual(L(f), F), (f, L(f), F)
ok("ED08.02", "las cinco transformadas del inciso (b)")
assert igual(L(Rational(1, 3) * exp(-2 * t) * sin(3 * t)), 1 / (s**2 + 4 * s + 13))
assert igual(L(exp(-t) * (cos(2 * t) - Rational(1, 2) * sin(2 * t))), s / (s**2 + 2 * s + 5))
ok("ED08.02", "inversas de 1/(s^2+4s+13) y s/(s^2+2s+5) completando el cuadrado")

# ---------------------------------------------------------------------------
# ED08.03  Falso o verdadero
# (a) e^{t^2}: para t >= s el integrando e^{t^2 - st} >= 1, así que la integral crece al menos linealmente
for sv in [1, 5, 10]:
    val = integrate(exp(t**2 - sv * t), (t, sv, sv + 10))
    assert val.evalf() >= 10
ok("ED08.03", "(a) falso: la integral de e^{t^2 - st} sobre [s, s+10] es >= 10 para s = 1, 5, 10")
# (b) L{int_0^t f} = F/s
for f in [sin(t), t**2 * exp(t), cos(2 * t) + 3]:
    g = integrate(f.subs(t, tau), (tau, 0, t))
    assert igual(L(g), L(f) / s), f
# escalón: int_0^t u(tau-1) dtau = (t-1)u(t-1) (se verifica en t<1 y t>1 por separado)
gH = (t - 1) * Heaviside(t - 1)
assert integrate(sp.Integer(0), (tau, 0, sp.Rational(1, 2))) == gH.subs(t, sp.Rational(1, 2))
assert igual(integrate(sp.Integer(1), (tau, 1, t)), (t - 1))
assert igual(L(gH), L(Heaviside(t - 1)) / s)
ok("ED08.03", "(b) verdadero: L{int_0^t f} = F(s)/s en cuatro ejemplos")
# (c) cambiar un punto no cambia la integral
g = Piecewise((0, Eq(t, 1)), (1, True))
assert igual(integrate(exp(-s * t) * g, (t, 0, oo)), 1 / s)
ok("ED08.03", "(c) falso: la función 1 y la que vale 0 solo en t=1 tienen la misma transformada 1/s")
assert igual(L(1) * L(1), L(t)) and not igual(L(1 * 1), L(1) * L(1))
ok("ED08.03", "(d) falso: L{1·1} = 1/s pero L{1}L{1} = 1/s^2 = L{t}")

# ---------------------------------------------------------------------------
# ED08.04  Existencia y F(s) -> 0
for F in [1 / s, 6 / s**4, 1 / (s - 3), 3 / (s**2 + 9), s / (s**2 + 9), s / (s**2 - 4)]:
    assert limit(F, s, oo) == 0
ok("ED08.04", "(b) todas las transformadas de la tabla tienden a 0 cuando s -> oo")
assert limit(s / (s + 1), s, oo) == 1 and limit(sp.Integer(1), s, oo) == 1
ok("ED08.04", "(c) s/(s+1) -> 1 y 1 -> 1: no son transformadas de funciones de orden exponencial")
# la cota del pedazo [0,T0]: K(1 - e^{-sT0})/s -> 0
K, T0 = symbols("K T0", positive=True)
assert limit(K * (1 - exp(-s * T0)) / s, s, oo) == 0
M = Symbol("M", positive=True)
assert limit(M * exp(-(s - c) * T0) / (s - c), s, oo) == 0
ok("ED08.04", "(b) las dos cotas de la demostración tienden a 0")

# ---------------------------------------------------------------------------
# ED08.05  Inversa por fracciones parciales
casos5 = [
    ((s + 7) / (s**2 + 2 * s - 3), 2 / (s - 1) - 1 / (s + 3), 2 * exp(t) - exp(-3 * t)),
    (4 / (s * (s + 2)**2), 1 / s - 1 / (s + 2) - 2 / (s + 2)**2, 1 - exp(-2 * t) - 2 * t * exp(-2 * t)),
    (5 / ((s - 1) * (s**2 + 4)), 1 / (s - 1) - (s + 1) / (s**2 + 4), exp(t) - cos(2 * t) - Rational(1, 2) * sin(2 * t)),
    (1 / (s**4 - 1), Rational(1, 2) * (1 / (s**2 - 1) - 1 / (s**2 + 1)), Rational(1, 2) * (sinh(t) - sin(t))),
]
for F, frac, f in casos5:
    assert igual(apart(F, s), frac), (F, apart(F, s))
    assert igual(L(f), F), (F, L(f))
    assert igual(Linv(F), f), (F, Linv(F), f)
ok("ED08.05", "fracciones parciales (apart) e inversas de los cuatro incisos")

# ---------------------------------------------------------------------------
# ED08.06  PVI con coeficientes constantes
y = Function("y")
pvis = [
    (y(t).diff(t) + 2 * y(t) - exp(-t), {0: 3}, exp(-t) + 2 * exp(-2 * t),
     3 / (s + 2) + 1 / ((s + 1) * (s + 2))),
    (y(t).diff(t, 2) + 4 * y(t) - 8 * t, {0: 1, 1: 0}, cos(2 * t) + 2 * t - sin(2 * t),
     s / (s**2 + 4) + 8 / (s**2 * (s**2 + 4))),
    (y(t).diff(t, 2) + 2 * y(t).diff(t) + y(t) - 4 * exp(-t), {0: 0, 1: 0}, 2 * t**2 * exp(-t),
     4 / (s + 1)**3),
]
for ode, ci, sol, Ys in pvis:
    assert simplify(ode.subs(y(t), sol).doit()) == 0
    for k, v in ci.items():
        assert simplify(diff(sol, t, k).subs(t, 0)) == v
    assert igual(L(sol), Ys)
ok("ED08.06", "las tres soluciones cumplen la ecuación, las condiciones iniciales y su transformada es Y(s)")
assert igual(apart(8 / (s**2 * (s**2 + 4)), s), 2 / s**2 - 2 / (s**2 + 4))
ok("ED08.06", "(b) 8/(s^2(s^2+4)) = 2/s^2 - 2/(s^2+4)")

# ---------------------------------------------------------------------------
# ED08.07  Transformada de derivadas
for f in [sin(b * t), cos(b * t), t**3, exp(2 * t) * t, cosh(t)]:
    assert igual(L(diff(f, t)), s * L(f) - f.subs(t, 0))
    assert igual(L(diff(f, t, 2)), s**2 * L(f) - s * f.subs(t, 0) - diff(f, t).subs(t, 0))
ok("ED08.07", "L{f'} = sF - f(0) y L{f''} = s^2F - sf(0) - f'(0) en cinco ejemplos")
# (c) deducción de sin y cos vía f'' = -b^2 f
Fs = Symbol("F")
assert sp.solve(Eq(-b**2 * Fs, s**2 * Fs - b), Fs)[0] == b / (s**2 + b**2)
assert sp.solve(Eq(-b**2 * Fs, s**2 * Fs - s), Fs)[0] == s / (s**2 + b**2)
ok("ED08.07", "(c) despejar F en -b^2F = s^2F - b y en -b^2F = s^2F - s da la tabla")
# (d) la fórmula falla para el escalón
assert igual(L(Heaviside(t - 1)), exp(-s) / s)
assert igual(s * L(Heaviside(t - 1)) - 0, exp(-s)) and not igual(exp(-s), 0)
ok("ED08.07", "(d) L{u(t-1)} = e^{-s}/s; sF - f(0) = e^{-s} != 0 = L{f'}")

# ---------------------------------------------------------------------------
# ED08.08  Heaviside y traslación en t
for f, aa in [(t**2, 2), (sin(3 * t), pi), (exp(-t), 1)]:
    assert igual(L(Heaviside(t - aa) * f.subs(t, t - aa)), exp(-aa * s) * L(f))
ok("ED08.08", "(a) L{u(t-a) f(t-a)} = e^{-as} F(s) en tres ejemplos")
g = Piecewise((t, t < 2), (2, True))
assert igual(L(g), (1 - exp(-2 * s)) / s**2)
assert igual(L(t - (t - 2) * Heaviside(t - 2)), (1 - exp(-2 * s)) / s**2)
assert simplify(g - (t - (t - 2) * Heaviside(t - 2))).subs(t, 1) == 0 and simplify(g - (t - (t - 2) * Heaviside(t - 2))).subs(t, 5) == 0
ok("ED08.08", "(b) g(t) = t - (t-2)u(t-2) y L{g} = (1 - e^{-2s})/s^2")
# (c) capital con depósitos hasta T
r, D, A0, T = symbols("r D A_0 T", positive=True)
h = (exp(r * t) - 1) / r
assert igual(apart(1 / (s * (s - r)), s), (1 / (s - r) - 1 / s) / r)
assert igual(L(h), 1 / (s * (s - r)))
A_antes = A0 * exp(r * t) + D * h
A_despues = A_antes - D * h.subs(t, t - T)
assert simplify(diff(A_antes, t) - r * A_antes - D) == 0
assert simplify(diff(A_despues, t) - r * A_despues) == 0
assert simplify(A_antes.subs(t, T) - A_despues.subs(t, T)) == 0
assert simplify(A_despues - A_antes.subs(t, T) * exp(r * (t - T))) == 0
assert simplify(A_antes.subs(t, 0) - A0) == 0
ok("ED08.08", "(c) A(t) cumple A' = rA + D antes de T, A' = rA después, es continua en T y A(t) = A(T)e^{r(t-T)}")
A_full = A0 * exp(r * t) + D * h - D * h.subs(t, t - T) * Heaviside(t - T)
assert igual(L(A_full), A0 / (s - r) + D * (1 - exp(-T * s)) / (s * (s - r)))
ok("ED08.08", "(c) la transformada de A(t) con Heaviside coincide con la ecuación algebraica despejada")
# (d) oscilador con pulso
g8 = 2 - 2 * cos(2 * t)
assert igual(apart(8 / (s * (s**2 + 4)), s), 2 / s - 2 * s / (s**2 + 4)) and igual(L(g8), 8 / (s * (s**2 + 4)))
y_antes = g8
y_despues = g8 - g8.subs(t, t - pi)
assert simplify(diff(y_antes, t, 2) + 4 * y_antes - 8) == 0
assert simplify(y_despues) == 0
assert y_antes.subs(t, 0) == 0 and diff(y_antes, t).subs(t, 0) == 0
assert simplify(y_antes.subs(t, pi)) == 0 and simplify(diff(y_antes, t).subs(t, pi)) == 0
y_full = g8 - g8.subs(t, t - pi) * Heaviside(t - pi)
assert igual(L(y_full), 8 * (1 - exp(-pi * s)) / (s * (s**2 + 4)))
ok("ED08.08", "(d) y = 2 - 2cos 2t en [0,pi], y = 0 después; y(pi) = y'(pi) = 0; transformada correcta")

# ---------------------------------------------------------------------------
# ED08.09  Delta de Dirac
assert igual(L(DiracDelta(t - pi)), exp(-pi * s)) and igual(L(DiracDelta(t - 1)), exp(-s))
ok("ED08.09", "L{delta(t-a)} = e^{-as}")
y1 = exp(-t) * (cos(t) + sin(t))
y2 = y1 - exp(pi - t) * sin(t)
ode9 = lambda Y: diff(Y, t, 2) + 2 * diff(Y, t) + 2 * Y
assert simplify(ode9(y1)) == 0 and simplify(ode9(y2)) == 0
assert y1.subs(t, 0) == 1 and diff(y1, t).subs(t, 0) == 0
assert simplify(y1.subs(t, pi) - y2.subs(t, pi)) == 0
assert simplify(diff(y2, t).subs(t, pi) - diff(y1, t).subs(t, pi)) == 1
y9 = y1 - Heaviside(t - pi) * exp(pi - t) * sin(t)
assert igual(L(y9), (s + 2) / (s**2 + 2 * s + 2) + exp(-pi * s) / (s**2 + 2 * s + 2))
assert igual(apart((s + 2) / ((s + 1)**2 + 1), s), (s + 2) / (s**2 + 2 * s + 2))
assert igual(L(exp(-t) * cos(t)), (s + 1) / ((s + 1)**2 + 1)) and igual(L(exp(-t) * sin(t)), 1 / ((s + 1)**2 + 1))
ok("ED08.09", "(a),(b) y = e^{-t}(cos t + sin t) - u(t-pi) e^{pi-t} sin t: ecuación en ambos tramos, CI, continua en pi y y' salta 1")
# (c) pulso de ancho eps en t = 1
g9 = 1 - cos(t)
assert igual(L(g9), 1 / (s * (s**2 + 1)))
y_eps_medio = (g9.subs(t, t - 1)) / eps            # 1 <= t < 1 + eps
y_eps_fin = (g9.subs(t, t - 1) - g9.subs(t, t - 1 - eps)) / eps   # t >= 1 + eps
assert simplify(diff(y_eps_medio, t, 2) + y_eps_medio - 1 / eps) == 0
assert simplify(diff(y_eps_fin, t, 2) + y_eps_fin) == 0
assert simplify(y_eps_medio.subs(t, 1)) == 0 and simplify(diff(y_eps_medio, t).subs(t, 1)) == 0
assert simplify(y_eps_medio.subs(t, 1 + eps) - y_eps_fin.subs(t, 1 + eps)) == 0
assert simplify(diff(y_eps_medio, t).subs(t, 1 + eps) - diff(y_eps_fin, t).subs(t, 1 + eps)) == 0
assert simplify(limit(y_eps_fin, eps, 0) - sin(t - 1)) == 0
assert igual(Linv(exp(-s) / (s**2 + 1)).subs(Heaviside(t - 1), 1), sin(t - 1))
assert limit(exp(-s) * (1 - exp(-eps * s)) / (eps * s), eps, 0) == exp(-s)
ok("ED08.09", "(c) y_eps resuelve la ecuación con el pulso, es C^1 en 1 y 1+eps, y y_eps -> sin(t-1) cuando eps -> 0; L{f_eps} -> e^{-s}")

# ---------------------------------------------------------------------------
# ED08.10  Ecuaciones integrales de Volterra
y10a = sinh(t)
assert simplify(t + integrate((t - tau) * y10a.subs(t, tau), (tau, 0, t)) - y10a) == 0
Y = Symbol("Y")
assert sp.solve(Eq(Y, 1 / s**2 + Y / s**2), Y)[0] == 1 / (s**2 - 1)
ok("ED08.10", "(a) y = sinh t satisface y = t + int_0^t (t-tau) y(tau) dtau; Y = 1/(s^2-1)")
y10b = 1 + t
assert simplify(1 + integrate(exp(-(t - tau)) * y10b.subs(t, tau), (tau, 0, t)) - y10b) == 0
assert igual(sp.solve(Eq(Y, 1 / s + Y / (s + 1)), Y)[0], (s + 1) / s**2)
ok("ED08.10", "(b) y = 1 + t satisface y = 1 + int_0^t e^{-(t-tau)} y(tau) dtau; Y = (s+1)/s^2")
y10c = sin(t)
assert simplify(diff(y10c, t) - (1 - integrate(y10c.subs(t, tau), (tau, 0, t)))) == 0 and y10c.subs(t, 0) == 0
assert igual(sp.solve(Eq(s * Y, 1 / s - Y / s), Y)[0], 1 / (s**2 + 1))
ok("ED08.10", "(c) y = sin t satisface y' = 1 - int_0^t y, y(0) = 0; Y = 1/(s^2+1)")
# equivalencia con el PVI y'' = y, y(0)=0, y'(0)=1
assert simplify(diff(y10a, t, 2) - y10a) == 0 and y10a.subs(t, 0) == 0 and diff(y10a, t).subs(t, 0) == 1
ok("ED08.10", "(a) sinh t resuelve el PVI equivalente y'' = y, y(0) = 0, y'(0) = 1")

# ---------------------------------------------------------------------------
# ED08.11  Convolución
def conv(f, g):
    return simplify(integrate(f.subs(t, tau) * g.subs(t, t - tau), (tau, 0, t)))


for f, g in [(t, exp(-t)), (sin(t), cos(t)), (sp.Integer(1), t**2), (exp(t), exp(2 * t))]:
    assert igual(L(conv(f, g)), L(f) * L(g)), (f, g)
    assert igual(conv(f, g), conv(g, f))
ok("ED08.11", "(a) L{f*g} = F G y f*g = g*f en cuatro ejemplos por integración directa")
ss = conv(sin(t), sin(t))
assert igual(ss, (sin(t) - t * cos(t)) / 2)
assert igual(L(ss), 1 / (s**2 + 1)**2)
assert igual(L(t * cos(t)), -diff(s / (s**2 + 1), s))
ok("ED08.11", "(b) sin*sin = (sin t - t cos t)/2, su transformada es 1/(s^2+1)^2 y L{t cos t} = -F'(s)")
for g in [t, exp(t), cos(t), t**2 * exp(-t)]:
    yv = integrate(sin(t - tau) * g.subs(t, tau), (tau, 0, t))
    assert simplify(diff(yv, t, 2) + yv - g) == 0, g
    assert simplify(yv.subs(t, 0)) == 0 and simplify(diff(yv, t).subs(t, 0)) == 0
# g = u(t-1): para t < 1 la integral es 0; para t > 1 vale int_1^t sin(t-tau) dtau = 1 - cos(t-1)
yH = integrate(sin(t - tau), (tau, 1, t))
assert igual(yH, 1 - cos(t - 1))
assert simplify(diff(yH, t, 2) + yH - 1) == 0 and yH.subs(t, 1) == 0 and diff(yH, t).subs(t, 1) == 0
ok("ED08.11", "(c) y = int_0^t sin(t-tau) g(tau) dtau resuelve y'' + y = g, y(0) = y'(0) = 0 para g = t, e^t, cos t, t^2e^{-t}, u(t-1)")
# (a) ejemplo pedido: t * e^{-t} = t - 1 + e^{-t}, y 1/(s^2(s+1)) = 1/s^2 - 1/s + 1/(s+1)
assert igual(conv(t, exp(-t)), t - 1 + exp(-t))
assert igual(apart(1 / (s**2 * (s + 1)), s), 1 / s**2 - 1 / s + 1 / (s + 1))
ok("ED08.11", "(a) t*e^{-t} = t - 1 + e^{-t} y coincide con L^{-1}{1/(s^2(s+1))}")
# (c) casos pedidos: g = cos t (resonancia) y g = u(t-1)
yc = integrate(sin(t - tau) * cos(tau), (tau, 0, t))
assert igual(yc, t * sin(t) / 2)
assert igual(apart(s / (s**2 + 1)**2, s), s / (s**2 + 1)**2) and igual(L(t * sin(t) / 2), s / (s**2 + 1)**2)
ok("ED08.11", "(c) con g = cos t: y = (t sin t)/2, y su transformada es s/(s^2+1)^2")

# ---------------------------------------------------------------------------
# ED08.12  Sistemas 2x2 con Laplace
x11 = exp(3 * t) + exp(-t)
y11 = (exp(3 * t) - exp(-t)) / 2
assert simplify(diff(x11, t) - (x11 + 4 * y11)) == 0 and simplify(diff(y11, t) - (x11 + y11)) == 0
assert x11.subs(t, 0) == 2 and y11.subs(t, 0) == 0
X, Y = symbols("X Y")
sol11 = sp.solve([Eq(s * X - 2, X + 4 * Y), Eq(s * Y, X + Y)], [X, Y])
assert igual(sol11[X], L(x11)) and igual(sol11[Y], L(y11))
assert igual(apart(sol11[Y], s), (1 / (s - 3) - 1 / (s + 1)) / 2) and igual(apart(sol11[X], s), 1 / (s - 3) + 1 / (s + 1))
A11 = Matrix([[1, 4], [1, 1]])
assert sp.factor((s * eye(2) - A11).det()) == (s - 3) * (s + 1)
ok("ED08.12", "(a) x = e^{3t} + e^{-t}, y = (e^{3t} - e^{-t})/2; sistema algebraico, fracciones parciales y det(sI - A) = (s-3)(s+1)")
x11b = cos(t) + sin(t)
y11b = cos(t) - sin(t) - 1
assert simplify(diff(x11b, t) - (y11b + 1)) == 0 and simplify(diff(y11b, t) + x11b) == 0
assert x11b.subs(t, 0) == 1 and y11b.subs(t, 0) == 0
sol11b = sp.solve([Eq(s * X - 1, Y + 1 / s), Eq(s * Y, -X)], [X, Y])
assert igual(sol11b[X], L(x11b)) and igual(sol11b[Y], L(y11b))
assert igual(apart(sol11b[Y], s), -1 / s + (s - 1) / (s**2 + 1))
A11b = Matrix([[0, 1], [-1, 0]])
assert (s * eye(2) - A11b).det() == s**2 + 1
ok("ED08.12", "(b) x = cos t + sin t, y = cos t - sin t - 1; sistema algebraico y det(sI - A) = s^2 + 1")
# (c) Y' = AY, Y(0) = Y0  =>  Y(s) = (sI - A)^{-1} Y0; entradas con denominador det(sI - A)
x0, y0 = symbols("x0 y0")
for A_ in [A11, A11b]:
    Ys = (s * eye(2) - A_).inv() * Matrix([x0, y0])
    for comp in Ys:
        assert sp.expand(sp.cancel(comp * (s * eye(2) - A_).det())).is_polynomial(s)
Ys11 = (s * eye(2) - A11).inv() * Matrix([2, 0])
assert igual(Ys11[0], sol11[X]) and igual(Ys11[1], sol11[Y])
ok("ED08.12", "(c) (sI - A)^{-1} Y0 reproduce (a) y sus entradas son polinomio/det(sI - A)")

# ---------------------------------------------------------------------------
# Cuentas auxiliares que aparecen en las soluciones
assert sp.series(Rational(1, 2) * (sinh(t) - sin(t)), t, 0, 6).removeO() == t**3 / 6
ok("ED08.05", "(d) (sinh t - sin t)/2 = t^3/6 + O(t^5), coherente con 1/s^4")
assert igual(integrate(t * exp(-s * t) * exp(c * t), (t, 0, oo)).subs(s, c + a), 1 / a**2)
ok("ED08.11", "(a) cota de Fubini: int_0^oo t e^{-(s-c)t} dt = 1/(s-c)^2")
assert simplify(sp.expand_trig(sin(tau) * sin(t - tau) - (cos(2 * tau - t) - cos(t)) / 2)) == 0
assert simplify(sp.expand_trig(sin(t - tau) * cos(tau) - (sin(t) + sin(t - 2 * tau)) / 2)) == 0
ok("ED08.11", "(b),(c) identidades producto-suma usadas en las integrales")
sh = sinh(t)
assert simplify(diff(sh, t) - (1 + integrate(sinh(tau), (tau, 0, t)))) == 0
ok("ED08.10", "(a) y' = 1 + int_0^t y se cumple con y = sinh t")
w = exp(pi - t) * sin(t)
assert simplify(diff(w, t).subs(t, pi)) == -1 and w.subs(t, pi) == 0
ok("ED08.09", "(b) w = e^{pi-t} sin t: w(pi) = 0, w'(pi) = -1")
assert igual(-diff(1 / (s**2 + 1), s), 2 * s / (s**2 + 1)**2) and igual(L(t * sin(t)), 2 * s / (s**2 + 1)**2)
ok("ED08.11", "(c) L{t sin t} = 2s/(s^2+1)^2 = -(1/(s^2+1))'")

print("Todas las comprobaciones de ED08 pasaron.")
