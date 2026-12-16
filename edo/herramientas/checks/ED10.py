#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED10 (Teoría cualitativa de sistemas lineales).

Uso:  <venv>/bin/python herramientas/checks/ED10.py
Imprime "OK ED10.kk: ..." por cada comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (Matrix, symbols, Symbol, exp, sin, cos, pi, I, sqrt, simplify, eye, zeros,
                   diff, limit, oo, log, E, Rational, expand, sign)

t = Symbol("t", real=True)
x, y = symbols("x y", real=True)
c1, c2 = symbols("c1 c2", real=True)


def ok(id_, texto):
    print(f"OK {id_}: {texto}")


def es_cero(expr):
    if isinstance(expr, sp.MatrixBase):
        return all(simplify(e) == 0 for e in expr)
    return simplify(expr) == 0


def es_sol(A, Y):
    """Y(t) resuelve Y' = A Y."""
    return es_cero(Y.diff(t) - A * Y)


def TD(A):
    return A.trace(), A.det(), A.trace()**2 - 4 * A.det()


def vp(A, lam, v):
    return es_cero(A * Matrix(v) - lam * Matrix(v))


def giro(A):
    """x y' - y x' para el campo A(x,y)."""
    Fx, Fy = A * Matrix([x, y])
    return expand(x * Fy - y * Fx)


# ---------------------------------------------------------------------------
# ED10.01
A = Matrix([[0, 1], [-4, 0]])
assert A.det() == 4
assert sp.solve([y, -4 * x], [x, y], dict=True) == [{x: 0, y: 0}]
ok("ED10.01", "sistema x'=y, y'=-4x; único equilibrio (0,0), det = 4")
Fx, Fy = A * Matrix([x, y])
assert es_cero(diff(4 * x**2 + y**2, x) * Fx + diff(4 * x**2 + y**2, y) * Fy)
ok("ED10.01", "E = 4x^2 + y^2 se conserva")
assert (A * Matrix([1, 0])) == Matrix([0, -4])
ok("ED10.01", "F(1,0) = (0,-4): sentido horario")
Y = Matrix([cos(2 * t), -2 * sin(2 * t)])
Z = Matrix([-sin(2 * t), -2 * cos(2 * t)])
assert es_sol(A, Y) and es_sol(A, Z)
assert Y.subs(t, 0) == Matrix([1, 0]) and Z.subs(t, 0) == Matrix([0, -2])
assert es_cero(4 * Y[0]**2 + Y[1]**2 - 4) and es_cero(4 * Z[0]**2 + Z[1]**2 - 4)
assert es_cero(Y.subs(t, t + pi / 4) - Z)
assert es_cero(Y.subs(t, t + pi) - Y)
assert sp.solve(sp.Eq(cos(2 * t), 1), t) == [0, pi]  # el primer regreso a (1,0) con t > 0 es t = pi
ok("ED10.01", "Y=(cos2t,-2sin2t), Z=(-sin2t,-2cos2t), misma elipse 4x^2+y^2=4, Z(t)=Y(t+pi/4), periodo pi")

# ---------------------------------------------------------------------------
# ED10.02
x0, y0 = symbols("x0 y0", real=True)
A = Matrix([[-1, 0], [0, -3]])
Y = Matrix([x0 * exp(-t), y0 * exp(-3 * t)])
assert es_sol(A, Y)
tp = Symbol("tp", nonnegative=True)
# e^{-2t}(x0^2+y0^2) - |Y|^2 = y0^2 (e^{-2t} - e^{-6t}) >= 0 para t >= 0
dif = simplify(exp(-2 * tp) * (x0**2 + y0**2) - (Y.subs(t, tp)).dot(Y.subs(t, tp)))
assert es_cero(dif - y0**2 * (exp(-2 * tp) - exp(-6 * tp)))
assert all((exp(-2 * s) - exp(-6 * s)) >= 0 for s in [0, Rational(1, 10), 1, 5])
ok("ED10.02", "(a) |Y(t)|^2 <= e^{-2t}|Y(0)|^2, delta = eps")
A = Matrix([[0, 2], [-2, 0]])
Fx, Fy = A * Matrix([x, y])
assert es_cero(2 * x * Fx + 2 * y * Fy)
ok("ED10.02", "(b) x^2+y^2 constante en x'=2y, y'=-2x")
A = Matrix([[1, 0], [0, -2]])
eta = Symbol("eta", positive=True)
Y = Matrix([eta * exp(t), 0])
assert es_sol(A, Y)
assert simplify(Y[0].subs(t, log(1 / eta))) == 1
ok("ED10.02", "(c) Y=(eta e^t,0) vale 1 en t = ln(1/eta)")
M = Matrix([[1, -2], [3, 1]])  # matriz de prueba para la fórmula Y = x0 phi1 + y0 phi2
Phi = (M * t).exp()
assert es_cero(Phi * Matrix([x0, y0]) - (x0 * Phi[:, 0] + y0 * Phi[:, 1]))
ok("ED10.02", "(d) e^{At}Y0 = x0*col1 + y0*col2")

# ---------------------------------------------------------------------------
# ED10.03
Y = Matrix([t, t**2])
assert Y.diff(t) == Matrix([1, 2 * t])
Z = Y.subs(t, t + 1)
assert simplify(Z.diff(t)[1] - 2 * t) == 2
ok("ED10.03", "(t,t^2) resuelve x'=1,y'=2t; su trasladada no (y' - 2t = 2)")
A = -eye(2)
Y = Matrix([exp(-t), exp(-t)])
assert es_sol(A, Y) and Y.subs(t, 0) == Matrix([1, 1])
assert limit(exp(-t), t, oo) == 0 and limit(exp(-t), t, -oo) == oo
ok("ED10.03", "(e^{-t},e^{-t}) pasa por (1,1); su órbita es {(s,s): s>0}")

# ---------------------------------------------------------------------------
# ED10.04
A = Matrix([[-1, 3], [2, 0]])
assert TD(A)[:2] == (-1, -6)
lam = Symbol("lam")
assert sp.factor(A.charpoly(lam).as_expr()) == (lam - 2) * (lam + 3)
assert vp(A, 2, [1, 1]) and vp(A, -3, [3, -2])
Yg = c1 * exp(2 * t) * Matrix([1, 1]) + c2 * exp(-3 * t) * Matrix([3, -2])
assert es_sol(A, Yg)
sol = sp.solve(list(Yg.subs(t, 0) - Matrix([4, -1])), [c1, c2])
assert sol == {c1: 1, c2: 1}
Y = Yg.subs(sol)
assert es_cero(Y - Matrix([exp(2 * t) + 3 * exp(-3 * t), exp(2 * t) - 2 * exp(-3 * t)]))
assert all(limit(e, t, oo) == 0 for e in (Y - exp(2 * t) * Matrix([1, 1])))
assert all(limit(e, t, -oo) == 0 for e in (Y - exp(-3 * t) * Matrix([3, -2])))
assert 2 * 3 + 3 * (-2) == 0
ok("ED10.04", "(a) silla: 2 con (1,1), -3 con (3,-2); PVI c1=c2=1; asíntotas; tienden a 0 si 2x0+3y0=0")
A = Matrix([[-4, 1], [2, -3]])
assert TD(A)[:2] == (-7, 10)
assert sp.factor(A.charpoly(lam).as_expr()) == (lam + 2) * (lam + 5)
assert vp(A, -2, [1, 2]) and vp(A, -5, [1, -1])
Yg = c1 * exp(-2 * t) * Matrix([1, 2]) + c2 * exp(-5 * t) * Matrix([1, -1])
assert es_sol(A, Yg)
assert all(limit(e, t, oo) == 0 for e in (exp(2 * t) * Yg - c1 * Matrix([1, 2])))
ok("ED10.04", "(b) nodo atractor: -2 con (1,2), -5 con (1,-1); llegada tangente a y=2x")

# ---------------------------------------------------------------------------
# ED10.05
A = Matrix([[1, -4], [2, -3]])
assert TD(A) == (-2, 5, -16)
lam1 = -1 + 2 * I
z = Matrix([1 + I, 1])
assert es_cero(A * z - lam1 * z)
assert es_cero(A * z - Matrix([-3 + I, -1 + 2 * I]))
Y1 = exp(-t) * Matrix([cos(2 * t) - sin(2 * t), cos(2 * t)])
Y2 = exp(-t) * Matrix([sin(2 * t) + cos(2 * t), sin(2 * t)])
zc = sp.expand_complex(exp(lam1 * t) * z)
assert es_cero(Matrix([sp.re(e) for e in zc]) - Y1) and es_cero(Matrix([sp.im(e) for e in zc]) - Y2)
assert es_sol(A, Y1) and es_sol(A, Y2)
assert Matrix.hstack(Y1, Y2).subs(t, 0).det() == -1
g = giro(A)
assert es_cero(g - (2 * x**2 - 4 * x * y + 4 * y**2)) and es_cero(g - (2 * (x - y)**2 + 2 * y**2))
ok("ED10.05", "(a) -1±2i, vector (1+i,1), soluciones reales, foco atractor antihorario")
A = Matrix([[1, -2], [1, -1]])
assert A**2 == -eye(2)
assert es_cero((A * t).exp() - (cos(t) * eye(2) + sin(t) * A))
Y = (cos(t) * eye(2) + sin(t) * A) * Matrix([1, 0])
assert es_cero(Y - Matrix([cos(t) + sin(t), sin(t)])) and es_sol(A, Y)
assert TD(A)[:2] == (0, 1)
H = x**2 - 2 * x * y + 2 * y**2
Fx, Fy = A * Matrix([x, y])
assert es_cero(diff(H, x) * Fx + diff(H, y) * Fy)
assert es_cero(H - ((x - y)**2 + y**2))
assert es_cero(H.subs({x: Y[0], y: Y[1]}) - 1)
assert es_cero(giro(A) - H)
ok("ED10.05", "(b) A^2=-I, e^{At}=cos t I + sin t A, Y=(cos t+sin t, sin t), H conservada, giro antihorario")

# ---------------------------------------------------------------------------
# ED10.06
Y0 = Matrix([x0, y0])
assert es_sol(-2 * eye(2), exp(-2 * t) * Y0)
ok("ED10.06", "(a) Y = e^{-2t}Y0 para A = -2I")
A = Matrix([[3, -1], [1, 1]])
assert TD(A) == (4, 4, 0)
N = A - 2 * eye(2)
v, w = Matrix([1, 1]), Matrix([1, 0])
assert N * v == zeros(2, 1) and N * w == v and N != zeros(2, 2) and N.rank() == 1
Yg = exp(2 * t) * (c1 * v + c2 * (t * v + w))
assert es_sol(A, Yg)
sol = sp.solve(list(Yg.subs(t, 0) - Matrix([1, -1])), [c1, c2])
assert sol == {c1: -1, c2: 2}
Y = Yg.subs(sol)
assert es_cero(Y - exp(2 * t) * Matrix([1 + 2 * t, -1 + 2 * t]))
assert es_cero(Y.diff(t) - exp(2 * t) * Matrix([4 + 4 * t, 4 * t]))
assert es_cero(giro(A) - (x - y)**2)
ok("ED10.06", "(b) lambda=2, v=(1,1), w=(1,0); Y=e^{2t}(1+2t,-1+2t); giro (x-y)^2")
a_, b_, c_, d_, l_ = symbols("a b c d l")
# (d) caso general: A con valor propio doble l -> (A - lI)^2 = 0 (Cayley-Hamilton) y e^{At}
Ag = Matrix([[a_, b_], [c_, d_]])
cp = Ag.charpoly(lam).as_expr()
assert es_cero((Ag**2 - Ag.trace() * Ag + Ag.det() * eye(2)))
for Mt, l0 in [(A, 2), (Matrix([[1, -4], [1, -3]]), -1), (Matrix([[0, 1], [-4, -4]]), -2)]:
    Nn = Mt - l0 * eye(2)
    assert Nn**2 == zeros(2, 2)
    assert es_cero((Mt * t).exp() - exp(l0 * t) * (eye(2) + t * Nn))
ok("ED10.06", "(d) Cayley-Hamilton y e^{At} = e^{lt}(I + t(A - lI)) en los ejemplos del capítulo")
nn = Symbol("n", positive=True)
assert limit((1 + nn * t) * exp(-2 * t), t, oo) == 0
ok("ED10.06", "(d) (1+nt)e^{lambda t} -> 0 con lambda<0")

# ---------------------------------------------------------------------------
# ED10.07
A = Matrix([[-1, 2], [2, -4]])
assert TD(A)[:2] == (-5, 0)
assert sp.factor(A.charpoly(lam).as_expr()) == lam * (lam + 5)
assert vp(A, 0, [2, 1]) and vp(A, -5, [1, -2])
Yg = c1 * Matrix([2, 1]) + c2 * exp(-5 * t) * Matrix([1, -2])
assert es_sol(A, Yg)
assert Matrix([2, 1]).dot(Matrix([1, -2])) == 0
cc = Symbol("c", real=True)
dvec = Yg - cc * Matrix([2, 1])
assert es_cero(dvec.dot(dvec) - (5 * (c1 - cc)**2 + 5 * c2**2 * exp(-10 * t)))
sol = sp.solve(list(Yg.subs(t, 0) - Matrix([5, 0])), [c1, c2])
assert sol == {c1: 2, c2: 1}
Y = Yg.subs(sol)
assert [limit(e, t, oo) for e in Y] == [4, 2]
pr = (Matrix([5, 0]).dot(Matrix([2, 1])) / 5) * Matrix([2, 1])
assert pr == Matrix([4, 2])
ok("ED10.07", "(a) valores 0,-5; recta x=2y; |Y-p|^2 = 5(c1-c)^2+5c2^2 e^{-10t}; límite (4,2) = proyección")
B = Matrix([[2, -4], [1, -2]])
assert B**2 == zeros(2, 2) and B.det() == 0
Y = (eye(2) + t * B) * Y0
assert es_sol(B, Y)
assert es_cero(Y - (Y0 + (x0 - 2 * y0) * t * Matrix([2, 1])))
Fx, Fy = B * Matrix([x, y])
assert es_cero(Fx - 2 * Fy)
p0 = Symbol("p0", real=True)
Yp = (eye(2) + t * B) * (Matrix([2 * p0, p0]) + Matrix([eta, 0]))
assert es_cero(Yp - Matrix([2 * p0, p0]) - (Matrix([eta, 0]) + eta * t * Matrix([2, 1])))
ok("ED10.07", "(b) B^2=0, Y = Y0 + (x0-2y0) t (2,1), x-2y conservada, inestabilidad")

# ---------------------------------------------------------------------------
# ED10.08
Ybad = Matrix([exp(2 * t) * (1 + 2 * t), exp(2 * t) * (-1 + 2 * t)])
assert Ybad.subs(t, -Rational(1, 2)) == Matrix([0, -2 * exp(-1)])
assert Ybad.subs(t, Rational(1, 2)) == Matrix([2 * E, 0])
al, be = symbols("alpha beta")
tform = lambda a0, b0, k1, k2: Rational(k2 * a0 - k1 * b0, k2 * b0)
assert tform(0, 1, -1, 2) == Rational(1, 2) and tform(1, -1, -1, 2) == -Rational(1, 2)
assert Matrix([0, 1]) == Matrix([1, 1]) - Matrix([1, 0])
# dirección límite: Y e^{-2t}/t -> c2 v = 2(1,1)
assert [limit(e * exp(-2 * t) / t, t, oo) for e in Ybad] == [2, 2]
assert [limit(e * exp(-2 * t) / t, t, -oo) for e in Ybad] == [2, 2]
# condición general de cruce: det[p v + q w | alpha v + beta w] = (p beta - q alpha) det[v|w]
pp, qq = symbols("p q")
v1, v2, w1, w2 = symbols("v1 v2 w1 w2")
vv, ww = Matrix([v1, v2]), Matrix([w1, w2])
lhs = Matrix.hstack(pp * vv + qq * ww, al * vv + be * ww).det()
assert es_cero(lhs - (pp * be - qq * al) * Matrix.hstack(vv, ww).det())
ok("ED10.08", "cruces del nodo impropio: (0,-2/e) en t=-1/2 y (2e,0) en t=1/2; fórmula del determinante")
# (a) y (b): límites de dirección con los datos de ED10.04
Yn = c1 * exp(-2 * t) * Matrix([1, 2]) + c2 * exp(-5 * t) * Matrix([1, -1])
assert [limit(e * exp(5 * t), t, -oo) for e in Yn] == [c2, -c2]
ok("ED10.08", "(a) hacia atrás domina c2 e^{-5t}(1,-1)")

# ---------------------------------------------------------------------------
# ED10.09
esperado = {
    "A1": (Matrix([[2, -3], [1, -2]]), (0, -1, 4), {1: 1, -1: 1}),
    "A2": (Matrix([[-1, -4], [2, -5]]), (-6, 13, -16), {-3 + 2 * I: 1, -3 - 2 * I: 1}),
    "A3": (Matrix([[4, -1], [2, 1]]), (5, 6, 1), {2: 1, 3: 1}),
    "A4": (Matrix([[1, -4], [1, -3]]), (-2, 1, 0), {-1: 2}),
    "A5": (Matrix([[3, 5], [-2, -3]]), (0, 1, -4), {I: 1, -I: 1}),
}
for nombre, (M_, tdd, vals) in esperado.items():
    assert TD(M_) == tdd, nombre
    assert M_.eigenvals() == vals, nombre
A4 = esperado["A4"][0]
assert (A4 + eye(2)).rank() == 1 and vp(A4, -1, [2, 1])
assert esperado["A2"][0][1, 0] == 2 and esperado["A5"][0][1, 0] == -2
ok("ED10.09", "T, D, discriminante y valores propios de A1..A5; A4 nodo impropio")

# ---------------------------------------------------------------------------
# ED10.10
b, k = symbols("b k", real=True)
A = Matrix([[0, 1], [-k, -b]])
assert TD(A) == (-b, k, b**2 - 4 * k)
A4b = A.subs({k: 4, b: 4})
assert A4b.eigenvals() == {-2: 2} and A4b != -2 * eye(2)
assert A.subs({k: 4, b: 0}).eigenvals() == {2 * I: 1, -2 * I: 1}
A_k0 = A.subs({b: 2, k: 0})
assert A_k0.eigenvals() == {0: 1, -2: 1} and vp(A_k0, -2, [1, -2]) and vp(A_k0, 0, [1, 0])
Yk0 = c1 * Matrix([1, 0]) + c2 * exp(-2 * t) * Matrix([1, -2])
assert es_sol(A_k0, Yk0)
A_k1 = A.subs({b: 2, k: 1})
assert A_k1.eigenvals() == {-1: 2} and A_k1 != -eye(2)
# intersecciones con la parábola T^2 = 4D
assert sp.solve(sp.Eq(b**2, 16), b) == [-4, 4]
assert sp.solve(sp.Eq(4, 4 * k), k) == [1]
ok("ED10.10", "T=-b, D=k; fronteras b=±4 (k=4) y k=0,1 (b=2)")
xs = sp.Function("x")
sol = sp.dsolve(xs(t).diff(t, 2) + 5 * xs(t).diff(t) + 4 * xs(t), xs(t),
                ics={xs(0): 1, xs(t).diff(t).subs(t, 0): 0})
xt = Rational(4, 3) * exp(-t) - Rational(1, 3) * exp(-4 * t)
assert es_cero(sol.rhs - xt)
assert es_cero(xt - exp(-t) * (4 - exp(-3 * t)) / 3)
assert es_cero(xt.diff(t) + Rational(4, 3) * exp(-t) * (1 - exp(-3 * t)))
ok("ED10.10", "(e) x = 4/3 e^{-t} - 1/3 e^{-4t} > 0 y decreciente")

# ---------------------------------------------------------------------------
# ED10.11
a, bb, c, d = symbols("a b c d", real=True)
A = Matrix([[a, bb], [c, d]])
T_, D_ = A.trace(), A.det()
assert es_cero(A.charpoly(lam).as_expr() - (lam**2 - T_ * lam + D_))
l1, l2 = sp.solve(lam**2 - T_ * lam + D_, lam)
assert es_cero(l1 + l2 - T_) and es_cero(l1 * l2 - D_)
ok("ED10.11", "(a) polinomio característico, suma y producto de valores propios")
Ac = Matrix([[a, bb], [c, -a]])
Dc = Ac.det()
assert es_cero(Dc - (-a**2 - bb * c))
assert es_cero(Ac**2 + Dc * eye(2))
Hc = c * x**2 - 2 * a * x * y - bb * y**2
Fx, Fy = Ac * Matrix([x, y])
assert es_cero(diff(Hc, x) * Fx + diff(Hc, y) * Fy)
S = Matrix([[c, -a], [-a, -bb]])
assert es_cero(S.det() - Dc)
assert es_cero(Matrix([x, y]).T * S * Matrix([x, y]) - Matrix([Hc]))
assert es_cero(giro(Ac) - Hc)
om = Symbol("omega", positive=True)
# e^{At} = cos(wt) I + sin(wt)/w A para un ejemplo con T=0, D=w^2 (b=-w^2, c=1, a=0) y para A5
Aej = Matrix([[0, -om**2], [1, 0]])
assert es_cero((Aej * t).exp() - (cos(om * t) * eye(2) + sin(om * t) / om * Aej))
A5 = Matrix([[3, 5], [-2, -3]])
assert es_cero((A5 * t).exp() - (cos(t) * eye(2) + sin(t) * A5))
ok("ED10.11", "(c) A^2=-D I, H conservada, det S = D, x y' - y x' = H, fórmula de e^{At}")
lam_c = Symbol("alpha", real=True) + I * Symbol("beta", real=True)
al_, be_ = symbols("alpha beta", real=True)
assert es_cero(sp.Abs(exp((al_ + I * be_) * t))**2 - exp(2 * al_ * t))
Aeje = Matrix([[1, 0], [0, -2]])
assert Aeje.trace() == -1 and Aeje.det() == -2 and es_sol(Aeje, Matrix([exp(t), 0]))
ok("ED10.11", "(d) |e^{lambda t}|^2 = e^{2 alpha t}; (e) contraejemplo diag(1,-2)")

print("Todas las comprobaciones de ED10 pasaron.")
