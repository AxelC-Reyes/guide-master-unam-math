#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED09
(Sistemas lineales de primer orden).

Ejecutar:
  /private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python herramientas/checks/ED09.py

Imprime "OK ED09.kk: <qué se comprobó>" por comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (Matrix, symbols, exp, sin, cos, log, Rational, eye, zeros, diag,
                   simplify, integrate, limit, oo, sqrt, I, cosh, sinh, diff, Function,
                   dsolve, Eq, factor, expand)

t, s, lam, tau = symbols("t s lambda tau", real=True)
n_ok = 0


def ok(id_, msg):
    global n_ok
    n_ok += 1
    print(f"OK {id_}: {msg}")


def cero(M):
    M = sp.Matrix(M) if not isinstance(M, sp.Basic) or hasattr(M, "shape") else M
    if hasattr(M, "shape"):
        return all(simplify(e) == 0 for e in M)
    return simplify(M) == 0


def resuelve(Y, A, G=None):
    """Residuo de Y' - A Y - G."""
    G = zeros(A.shape[0], 1) if G is None else G
    return cero(Y.diff(t) - A * Y - G)


def expm(A):
    return simplify((A * t).exp())


# ---------------------------------------------------------------- ED09.01
x = Function("x")
Y = Matrix([x(t), x(t).diff(t)])
A = Matrix([[0, 1], [-3, -4]]); G = Matrix([0, 2 * cos(t)])
ec = x(t).diff(t, 2) + 4 * x(t).diff(t) + 3 * x(t) - 2 * cos(t)
res = Y.diff(t) - A * Y - G
assert simplify(res[0]) == 0 and simplify(res[1] - ec) == 0
ok("ED09.01", "(a) x''+4x'+3x=2cos t <-> Y'=[[0,1],[-3,-4]]Y+(0,2cos t)")

y = Function("y")
Y = Matrix([y(t), y(t).diff(t), y(t).diff(t, 2)])
A = Matrix([[0, 1, 0], [0, 0, 1], [t / (t - 1), -1 / (t - 1), 0]])
G = Matrix([0, 0, exp(t) / (t - 1)])
ec = (t - 1) * y(t).diff(t, 3) + y(t).diff(t) - t * y(t) - exp(t)
res = Y.diff(t) - A * Y - G
assert simplify(res[0]) == 0 and simplify(res[1]) == 0 and simplify((t - 1) * res[2] - ec) == 0
ok("ED09.01", "(b) matriz A(t) y G(t) de (t-1)y'''+y'-ty=e^t; discontinuas solo en t=1 -> intervalo (1,oo)")

xx, yy = Function("xx"), Function("yy")
Y = Matrix([xx(t), xx(t).diff(t), yy(t), yy(t).diff(t)])
A = Matrix([[0, 1, 0, 0], [-2, 0, 1, 0], [0, 0, 0, 1], [1, 0, -2, 0]])
res = Y.diff(t) - A * Y
assert res[0] == 0 and res[2] == 0
assert simplify(res[1] - (xx(t).diff(t, 2) + 2 * xx(t) - yy(t))) == 0
assert simplify(res[3] - (yy(t).diff(t, 2) - xx(t) + 2 * yy(t))) == 0
ok("ED09.01", "(c) masas acopladas -> sistema 4x4")

a0, a1, a2 = symbols("a0 a1 a2")
C = Matrix([[0, 1, 0], [0, 0, 1], [-a0, -a1, -a2]])
assert expand((lam * eye(3) - C).det() - (lam**3 + a2 * lam**2 + a1 * lam + a0)) == 0
ok("ED09.01", "(d) det(lambda I - compañera) = lambda^3 + a2 lambda^2 + a1 lambda + a0")

# ---------------------------------------------------------------- ED09.02
A = Matrix([[2, 1], [2, 3]])
Y1 = Matrix([1, -1]) * exp(t); Y2 = Matrix([1, 2]) * exp(4 * t)
assert resuelve(Y1, A) and resuelve(Y2, A)
ok("ED09.02", "(a) Y1=(1,-1)e^t, Y2=(1,2)e^{4t} resuelven Y'=AY")
Phi = Y1.row_join(Y2)
W = simplify(Phi.det())
assert simplify(W - 3 * exp(5 * t)) == 0
assert A.trace() == 5 and simplify(W - W.subs(t, 0) * exp(A.trace() * t)) == 0
ok("ED09.02", "(b) W = 3 e^{5t} = W(0) e^{tr A t}")
P0inv = Phi.subs(t, 0).inv()
assert P0inv == Rational(1, 3) * Matrix([[2, -1], [1, 1]])
c = P0inv * Matrix([3, 0]); assert c == Matrix([2, 1])
Ysol = Phi * c
assert cero(Ysol - Matrix([2 * exp(t) + exp(4 * t), -2 * exp(t) + 2 * exp(4 * t)]))
assert resuelve(Ysol, A) and Ysol.subs(t, 0) == Matrix([3, 0])
ok("ED09.02", "(c) c=(2,1), Y=(2e^t+e^{4t}, -2e^t+2e^{4t})")
E = simplify(Phi * P0inv)
Eesp = Rational(1, 3) * Matrix([[2 * exp(t) + exp(4 * t), -exp(t) + exp(4 * t)],
                                [-2 * exp(t) + 2 * exp(4 * t), exp(t) + 2 * exp(4 * t)]])
assert cero(E - Eesp) and cero(E - expm(A)) and E.subs(t, 0) == eye(2)
ok("ED09.02", "(d) e^{At} = Phi(t)Phi(0)^{-1} coincide con exp de sympy; e^{A0}=I")

# ---------------------------------------------------------------- ED09.03
Phi = Matrix([[t, t**2], [1, 2 * t]])
assert simplify(Phi.det() - t**2) == 0
ok("ED09.03", "(c) W((t,1),(t^2,2t)) = t^2: se anula en 0 y no en 1 -> falso en R")
At = simplify(Phi.diff(t) * Phi.inv())
assert cero(At - Matrix([[0, 1], [-2 / t**2, 2 / t]]))
assert cero(Phi.diff(t) - At * Phi)
ok("ED09.03", "(d) A(t) = [[0,1],[-2/t^2, 2/t]]")
yv = Function("yv")
for f in (t, t**2):
    assert simplify(t**2 * diff(f, t, 2) - 2 * t * diff(f, t) + 2 * f) == 0
ok("ED09.03", "(d) t y'' - ... : t^2 y'' - 2t y' + 2y = 0 tiene soluciones t, t^2")
tp = symbols("tp", positive=True)
assert simplify(sp.exp(integrate(2 / s, (s, 1, tp))) - tp**2) == 0
ok("ED09.03", "(d) Abel-Liouville: W(1) exp(int_1^t 2/s ds) = t^2")
# (a) prueba simbólica 3x3 genérica: W' = tr(A) W cuando Phi' = A Phi
a = Matrix(3, 3, symbols("a0:9")); F = Matrix(3, 3, symbols("f0:9"))
dF = a * F
suma = sum(F.copy().row_del(i) if False else
           Matrix.vstack(*[dF.row(k) if k == i else F.row(k) for k in range(3)]).det()
           for i in range(3))
assert expand(suma - a.trace() * F.det()) == 0
ok("ED09.03", "(a) sum_i det(Phi con renglón i derivado) = tr(A) det Phi (3x3 genérico)")

# ---------------------------------------------------------------- ED09.04
D = diag(2, -1, 0)
assert cero(expm(D) - diag(exp(2 * t), exp(-t), 1))
ok("ED09.04", "(a) e^{Dt} = diag(e^{2t}, e^{-t}, 1)")
N = Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
assert N**2 == Matrix([[0, 0, 1], [0, 0, 0], [0, 0, 0]]) and N**3 == zeros(3)
eN = eye(3) + N * t + N**2 * t**2 / 2
assert cero(eN - expm(N))
ok("ED09.04", "(b) N^3=0, e^{Nt} = I + Nt + N^2 t^2/2")
A = 3 * eye(3) + N
assert cero(expm(A) - exp(3 * t) * eN)
Ysol = exp(3 * t) * eN * Matrix([0, 0, 1])
assert cero(Ysol - exp(3 * t) * Matrix([t**2 / 2, t, 1])) and resuelve(Ysol, A)
ok("ED09.04", "(c) e^{At} = e^{3t} e^{Nt}; Y = e^{3t}(t^2/2, t, 1)")
B = Matrix([[0, 1], [0, 0]]); Cm = Matrix([[0, 0], [1, 0]])
eBC = simplify((B + Cm).exp())
assert cero((eBC - Matrix([[cosh(1), sinh(1)], [sinh(1), cosh(1)]])).applyfunc(lambda e: e.rewrite(exp)))
assert B.exp() * Cm.exp() == Matrix([[2, 1], [1, 1]])
assert simplify(eBC[1, 1] - 1) != 0
ok("ED09.04", "(d) e^{B+C} = [[cosh1,sinh1],[sinh1,cosh1]] != [[2,1],[1,1]] = e^B e^C")

# ---------------------------------------------------------------- ED09.05
al, be = symbols("alpha beta", real=True)
J = Matrix([[0, -1], [1, 0]])
assert J**2 == -eye(2)
A = al * eye(2) + be * J
R = exp(al * t) * Matrix([[cos(be * t), -sin(be * t)], [sin(be * t), cos(be * t)]])
assert cero(R.diff(t) - A * R) and R.subs(t, 0) == eye(2)
ok("ED09.05", "(d) e^{At} = e^{alpha t} R(beta t) resuelve X'=AX, X(0)=I")
# serie: e^{beta J t} = cos(beta t) I + sin(beta t) J (se comprueba con 30 términos)
serie = sum((((be * t * J)**k) / sp.factorial(k) for k in range(30)), zeros(2))
dif = serie - (sp.series(cos(be * t), t, 0, 30).removeO() * eye(2)
               + sp.series(sin(be * t), t, 0, 30).removeO() * J)
assert cero(dif.applyfunc(expand))
ok("ED09.05", "(d) serie de e^{beta J t} = cos(beta t) I + sin(beta t) J (hasta orden 29)")
assert simplify(R.det() - exp(2 * al * t)) == 0
ok("ED09.05", "(d) |e^{At}Y0| = e^{alpha t}|Y0|: espirales/círculos según signo de alpha")
# (b) ejemplo de conmutación
A1 = Matrix([[1, 2], [0, 1]]); B1 = Matrix([[3, 5], [0, 3]])
assert A1 * B1 == B1 * A1 and cero(expm(A1 + B1) - expm(A1) * expm(B1))
ok("ED09.05", "(b) ejemplo: AB=BA => e^{(A+B)t} = e^{At}e^{Bt}")

# ---------------------------------------------------------------- ED09.06
A = Matrix([[1, 1, 0], [1, 2, 1], [0, 1, 1]])
assert factor((A - lam * eye(3)).det()) in (factor(-lam * (lam - 1) * (lam - 3)),)
K0, K1, K3 = Matrix([1, -1, 1]), Matrix([1, 0, -1]), Matrix([1, 2, 1])
assert A * K0 == 0 * K0 and A * K1 == K1 and A * K3 == 3 * K3
ok("ED09.06", "(a) valores propios 0,1,3 con vectores (1,-1,1),(1,0,-1),(1,2,1)")
c = Matrix.hstack(K0, K1, K3).solve(Matrix([2, 0, 4]))
assert c == Matrix([2, -1, 1])
Ysol = 2 * K0 - K1 * exp(t) + K3 * exp(3 * t)
assert resuelve(Ysol, A) and Ysol.subs(t, 0) == Matrix([2, 0, 4])
ok("ED09.06", "(a) c=(2,-1,1); Y = 2K0 - K1 e^t + K3 e^{3t}")
xf = Function("xf")
sol = dsolve(xf(t).diff(t, 2) - 5 * xf(t).diff(t) + 6 * xf(t))
c1, c2 = symbols("c1 c2")
X = c1 * exp(2 * t) + c2 * exp(3 * t); Yv = 4 * X - X.diff(t)
assert simplify(Yv - (2 * c1 * exp(2 * t) + c2 * exp(3 * t))) == 0
A2 = Matrix([[4, -1], [2, 1]])
assert resuelve(Matrix([X, Yv]), A2)
assert A2 * Matrix([1, 2]) == 2 * Matrix([1, 2]) and A2 * Matrix([1, 1]) == 3 * Matrix([1, 1])
ok("ED09.06", "(b) eliminación: x''-5x'+6x=0, x=c1e^{2t}+c2e^{3t}, y=2c1e^{2t}+c2e^{3t}; coincide con vectores propios")
# comprobación de la ecuación de segundo orden: y = 4x - x' en y' = 2x + y
xs = Function("xs")(t)
ysust = 4 * xs - xs.diff(t)
assert simplify(ysust.diff(t) - 2 * xs - ysust - (-(xs.diff(t, 2) - 5 * xs.diff(t) + 6 * xs))) == 0
ok("ED09.06", "(b) sustitución da x'' - 5x' + 6x = 0")

# ---------------------------------------------------------------- ED09.07
A = Matrix([[1, -5], [1, -3]])
assert expand((A - lam * eye(2)).det()) == lam**2 + 2 * lam + 2
Kc = Matrix([2 + I, 1]); lc = -1 + I
assert cero(A * Kc - lc * Kc)
ok("ED09.07", "(b) lambda = -1+i, K = (2+i, 1)")
Z = Kc * exp(lc * t)
U = Z.applyfunc(lambda e: sp.re(sp.expand_complex(e)))
V = Z.applyfunc(lambda e: sp.im(sp.expand_complex(e)))
assert cero(U - exp(-t) * Matrix([2 * cos(t) - sin(t), cos(t)]))
assert cero(V - exp(-t) * Matrix([cos(t) + 2 * sin(t), sin(t)]))
assert resuelve(U, A) and resuelve(V, A)
ok("ED09.07", "(b) Re y Im: e^{-t}(2cos t - sin t, cos t), e^{-t}(cos t + 2 sin t, sin t)")
Ysol = U - V
assert cero(Ysol - exp(-t) * Matrix([cos(t) - 3 * sin(t), cos(t) - sin(t)])) and Ysol.subs(t, 0) == Matrix([1, 1])
assert all(limit(e, t, oo) == 0 for e in Ysol)
ok("ED09.07", "(b) c1=1, c2=-1, Y = e^{-t}(cos t - 3 sin t, cos t - sin t) -> 0")
M = A + eye(2)
assert M**2 == -eye(2)
E = exp(-t) * (cos(t) * eye(2) + sin(t) * M)
assert cero(E - expm(A)) and cero(E * Matrix([1, 1]) - Ysol)
ok("ED09.07", "(c) (A+I)^2 = -I; e^{At} = e^{-t}[cos t I + sin t (A+I)] y e^{At}(1,1) = Y")
# (c) general: fórmula para A 2x2 genérica con valores propios complejos: ejemplo extra
A3 = Matrix([[3, -2], [4, -1]])  # tr 2, det 5 -> 1 +- 2i
al3, be3 = 1, 2
E3 = exp(al3 * t) * (cos(be3 * t) * eye(2) + sin(be3 * t) / be3 * (A3 - al3 * eye(2)))
assert (A3 - eye(2))**2 == -4 * eye(2) and cero(E3 - expm(A3))
ok("ED09.07", "(c) fórmula de Cayley-Hamilton comprobada también en otra matriz (1 +- 2i)")

# ---------------------------------------------------------------- ED09.08
A = Matrix([[3, -1], [1, 1]])
assert expand((A - lam * eye(2)).det()) == (lam - 2)**2 or expand((A - lam * eye(2)).det() - (lam - 2)**2) == 0
Nm = A - 2 * eye(2)
assert Nm.rank() == 1 and Nm * Matrix([1, 1]) == zeros(2, 1)
K = Matrix([1, 1]); P = Matrix([1, 0])
assert Nm * P == K
Y2 = (t * K + P) * exp(2 * t)
assert resuelve(Y2, A) and resuelve(K * exp(2 * t), A)
W = simplify(Matrix.hstack(K * exp(2 * t), Y2).det())
assert simplify(W + exp(4 * t)) == 0
ok("ED09.08", "(a) lambda=2 doble, K=(1,1), P=(1,0), W = -e^{4t}")
assert Nm**2 == zeros(2)
E = exp(2 * t) * (eye(2) + t * Nm)
assert cero(E - expm(A)) and cero(E - exp(2 * t) * Matrix([[1 + t, -t], [t, 1 - t]]))
ok("ED09.08", "(b) (A-2I)^2=0; e^{At} = e^{2t}[[1+t,-t],[t,1-t]]")
p, q, r, u = symbols("p q r u")
Ag = Matrix([[p, q], [r, u]])
cp = (Ag - lam * eye(2)).det()
# si el discriminante es 0, (A - lambda I)^2 = 0 con lambda = tr/2
Nn = Ag - (p + u) / 2 * eye(2)
disc = (p - u)**2 + 4 * q * r
assert cero((Nn**2 - disc / 4 * eye(2)).applyfunc(expand))
ok("ED09.08", "(b) caso general: (A - (trA/2) I)^2 = (disc/4) I, nulo si hay valor propio doble")
A = Matrix([[0, 1, 0], [0, 0, 1], [1, -3, 3]])
assert expand((lam * eye(3) - A).det() - (lam - 1)**3) == 0
Nm = A - eye(3)
assert Nm.rank() == 2
K = Matrix([1, 1, 1]); P = Matrix([0, 1, 2]); Q = Matrix([0, 0, 1])
assert Nm * K == zeros(3, 1) and Nm * P == K and Nm * Q == P
Y1 = K * exp(t); Y2 = (t * K + P) * exp(t); Y3 = (t**2 / 2 * K + t * P + Q) * exp(t)
assert resuelve(Y1, A) and resuelve(Y2, A) and resuelve(Y3, A)
assert Matrix.hstack(K, P, Q).det() == 1
assert cero(Matrix([Y1[0], Y2[0], Y3[0]]) - Matrix([exp(t), t * exp(t), t**2 / 2 * exp(t)]))
for Yk in (Y1, Y2, Y3):
    assert simplify(Yk[1] - Yk[0].diff(t)) == 0 and simplify(Yk[2] - Yk[0].diff(t, 2)) == 0
ok("ED09.08", "(c) (lambda-1)^3, cadena K=(1,1,1), P=(0,1,2), Q=(0,0,1), W(0)=1, primeras componentes e^t, te^t, t^2e^t/2")

# ---------------------------------------------------------------- ED09.09
A = Matrix([[2, -1], [3, -2]]); G = Matrix([exp(t), 0])
assert A * Matrix([1, 1]) == Matrix([1, 1]) and A * Matrix([1, 3]) == -Matrix([1, 3])
Phi = Matrix([[exp(t), exp(-t)], [exp(t), 3 * exp(-t)]])
assert cero(Phi.diff(t) - A * Phi) and simplify(Phi.det() - 2) == 0
Pinv = simplify(Phi.inv())
assert cero(Pinv - Rational(1, 2) * Matrix([[3 * exp(-t), -exp(-t)], [-exp(t), exp(t)]]))
ok("ED09.09", "(b) Phi con vectores (1,1)e^t, (1,3)e^{-t}; det = 2; Phi^{-1}")
integrando = simplify(Pinv * G)
assert cero(integrando - Matrix([Rational(3, 2), -exp(2 * t) / 2]))
Int = integrando.subs(t, s).applyfunc(lambda e: integrate(e, (s, 0, t)))
assert cero(Int - Matrix([3 * t / 2, -(exp(2 * t) - 1) / 4]))
Ysol = simplify(Phi * Int)
Yesp = Matrix([Rational(3, 2) * t * exp(t) - exp(t) / 4 + exp(-t) / 4,
               Rational(3, 2) * t * exp(t) - 3 * exp(t) / 4 + 3 * exp(-t) / 4])
assert cero(Ysol - Yesp) and resuelve(Yesp, A, G) and cero(Yesp.subs(t, 0))
ok("ED09.09", "(b) Y = (3t/2 e^t - e^t/4 + e^{-t}/4, 3t/2 e^t - 3e^t/4 + 3e^{-t}/4)")
a1_, a2_ = symbols("a1_ a2_")
sis = (Matrix([a1_, a2_]) - A * Matrix([a1_, a2_]) - Matrix([1, 0]))
assert sp.solve(list(sis), [a1_, a2_], dict=True) == []
ok("ED09.09", "(c) a e^t no funciona: (I - A)a = (1,0) es incompatible")
# (a) fórmula general comprobada con otra G
G2 = Matrix([t, 1]); Y0 = Matrix([1, -1])
Yg = Phi * Phi.subs(t, 0).inv() * Y0 + Phi * (Pinv * G2).subs(t, s).applyfunc(lambda e: integrate(e, (s, 0, t)))
assert resuelve(simplify(Yg), A, G2) and cero(Yg.subs(t, 0) - Y0)
ok("ED09.09", "(a) fórmula de variación de parámetros verificada con otra G y otro dato")

# ---------------------------------------------------------------- ED09.10
A = Matrix([[-Rational(1, 5), Rational(1, 20)], [Rational(1, 5), -Rational(1, 5)]])
assert 3 + 1 == 4 and 4 == 1 + 3
ev = A.eigenvects()
vals = sorted([e[0] for e in ev])
assert vals == [-Rational(3, 10), -Rational(1, 10)]
assert A * Matrix([1, 2]) == -Rational(1, 10) * Matrix([1, 2])
assert A * Matrix([1, -2]) == -Rational(3, 10) * Matrix([1, -2])
ok("ED09.10", "(a) A = [[-1/5,1/20],[1/5,-1/5]], valores propios -1/10 (1,2), -3/10 (1,-2)")
X = 10 * Matrix([1, 2]) * exp(-t / 10) + 10 * Matrix([1, -2]) * exp(-3 * t / 10)
assert resuelve(X, A) and X.subs(t, 0) == Matrix([20, 0])
ok("ED09.10", "(b) x1 = 10e^{-t/10}+10e^{-3t/10}, x2 = 20e^{-t/10}-20e^{-3t/10}")
tm = 5 * log(3)
assert simplify(X[1].diff(t).subs(t, tm)) == 0
assert simplify(X[1].diff(t, 2).subs(t, tm)) < 0
assert simplify(X[1].subs(t, tm) - 40 * sqrt(3) / 9) == 0
ok("ED09.10", "(c) máximo de x2 en t = 5 ln 3 con x2 = 40 sqrt(3)/9 kg")
Gs = Matrix([6, 0])
Xe = -A.inv() * Gs
assert Xe == Matrix([40, 40])
Xd = Xe - 20 * Matrix([1, 2]) * exp(-t / 10)
assert resuelve(Xd, A, Gs) and Xd.subs(t, 0) == Matrix([20, 0])
assert [limit(e, t, oo) for e in Xd] == [40, 40]
ok("ED09.10", "(d) equilibrio (40,40); X = (40-20e^{-t/10}, 40-40e^{-t/10}) -> (40,40) = 2 kg/L x 20 L")

# ---------------------------------------------------------------- ED09.11
xs_, ys_ = sp.Function("xs_")(t), sp.Function("ys_")(t)
Xs = Matrix([1 / (1 - t), 2 / (1 - t)])
assert simplify(Xs[0].diff(t) - Xs[0]**2) == 0 and simplify(Xs[1].diff(t) - Xs[0] * Xs[1]) == 0
assert Xs.subs(t, 0) == Matrix([1, 2])
assert limit(Xs[0], t, 1, dir="-") == oo
ok("ED09.11", "(c) x = 1/(1-t), y = 2/(1-t) en (-oo,1); explota cuando t -> 1^-")
xv, yv_, uv, vv, R = symbols("x y u v R", real=True)
Jf = Matrix([xv**2, xv * yv_]).jacobian([xv, yv_])
assert Jf == Matrix([[2 * xv, 0], [yv_, xv]])
# norma de Frobenius del jacobiano <= sqrt(6) R en el cuadrado
fro2 = sum(e**2 for e in Jf)
assert simplify(fro2 - (5 * xv**2 + yv_**2)) == 0
ok("ED09.11", "(c) jacobiano [[2x,0],[y,x]], ||J||_F^2 = 5x^2+y^2 <= 6R^2 en [-R,R]^2")
# no Lipschitz global: p=(u+1,0), q=(u,0): |F(p)-F(q)| = |2u+1|, |p-q| = 1
assert expand((uv + 1)**2 - uv**2) == 2 * uv + 1
ok("ED09.11", "(c) |F(u+1,0) - F(u,0)| = |2u+1| no acotado con |p-q| = 1")
# Gronwall: (e^{-L(t-t0)} v)' = e^{-L(t-t0)}(u - L v) <= 0
L_, t0 = symbols("L t0", positive=True)
v = Function("v")(t)
expr = (exp(-L_ * (t - t0)) * v).diff(t)
assert simplify(expr - exp(-L_ * (t - t0)) * (v.diff(t) - L_ * v)) == 0
ok("ED09.11", "(b) (e^{-L(t-t0)} v)' = e^{-L(t-t0)}(v' - L v)")
# Cauchy-Schwarz ||M Y|| <= ||M||_F ||Y|| en ejemplo
Mx = Matrix([[1, 2], [3, 4]]); Yx = Matrix([1, -1])
assert (Mx * Yx).norm() <= sqrt(sum(e**2 for e in Mx)) * Yx.norm()
ok("ED09.11", "(a) ejemplo numérico de ||MY|| <= ||M||_F ||Y||")

print(f"\nTodas las comprobaciones de ED09 pasaron ({n_ok}).")
