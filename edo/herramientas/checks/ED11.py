#!/usr/bin/env python3
"""Comprobaciones con sympy de TODAS las cuentas del capítulo ED11
(Sistemas no lineales en el plano).

Ejecutar:
  /private/tmp/claude-501/-Users-axelcazaresreyes/7fab80df-a033-4c99-8890-8e7ecb80f581/scratchpad/venv-mate/bin/python herramientas/checks/ED11.py

Imprime "OK ED11.kk: <qué se comprobó>" por comprobación y falla con assert si algo no cuadra.
"""
import sympy as sp
from sympy import (symbols, Matrix, sqrt, exp, log, sin, cos, pi, Rational, simplify,
                   diff, integrate, solve, limit, oo, I, expand, Function, S)

x, y, t = symbols("x y t", real=True)
r, th = symbols("r theta", real=True)
mu, a = symbols("mu a", real=True)
n_ok = 0


def ok(id_, msg):
    global n_ok
    n_ok += 1
    print(f"OK {id_}: {msg}")


def cero(e):
    return simplify(e) == 0


def jac(F1, F2):
    return Matrix([[diff(F1, x), diff(F1, y)], [diff(F2, x), diff(F2, y)]])


def equilibrios(F1, F2):
    return solve([F1, F2], [x, y], dict=True)


def eig(M):
    return sorted([simplify(v) for v in M.eigenvals(multiple=True)], key=lambda z: (sp.re(z), sp.im(z)))


def polar(F1, F2):
    """Devuelve (r', theta') para r>0 a partir de r r' = x x' + y y', r^2 th' = x y' - y x'."""
    sub = {x: r * cos(th), y: r * sin(th)}
    rp = simplify((x * F1 + y * F2).subs(sub) / r)
    thp = simplify((x * F2 - y * F1).subs(sub) / r**2)
    return rp, thp


# ---------------------------------------------------------------- ED11.01
F1, F2 = y - x, x * y - 1
eqs = equilibrios(F1, F2)
assert {(e[x], e[y]) for e in eqs} == {(1, 1), (-1, -1)}
ok("ED11.01", "(a) equilibrios de x'=y-x, y'=xy-1: (1,1) y (-1,-1)")
J = jac(F1, F2)
assert J == Matrix([[-1, 1], [y, x]])
ok("ED11.01", "(b) jacobiana [[-1,1],[y,x]]")
J1 = J.subs({x: 1, y: 1})
assert J1.trace() == 0 and J1.det() == -2
assert set(J1.eigenvals()) == {sqrt(2), -sqrt(2)}
for lam, v in [(sqrt(2), Matrix([1, 1 + sqrt(2)])), (-sqrt(2), Matrix([1, 1 - sqrt(2)]))]:
    assert cero((J1 * v - lam * v).norm())
ok("ED11.01", "(c) J(1,1): tr 0, det -2, valores propios ±√2, vectores (1, 1±√2): silla")
J2 = J.subs({x: -1, y: -1})
assert J2.trace() == -2 and J2.det() == 2 and J2.trace()**2 - 4 * J2.det() == -4
assert set(J2.eigenvals()) == {-1 + I, -1 - I}
assert J2 * Matrix([0, 1]) == Matrix([1, -1])
ok("ED11.01", "(c) J(-1,-1): tr -2, det 2, disc -4, valores -1±i, foco estable; J(0,1)^T=(1,-1): horario")
# nulclinas: x'=0 en y=x, y'=0 en xy=1; signo de F1, F2 en puntos de prueba
assert F1.subs({x: 0, y: 1}) > 0 and F2.subs({x: 2, y: 2}) > 0 and F2.subs({x: 0, y: 0}) < 0
ok("ED11.01", "(d) signos de x' y y' en puntos de prueba de las nulclinas")

# ---------------------------------------------------------------- ED11.02
F1 = -y + a * x * (x**2 + y**2)
F2 = x + a * y * (x**2 + y**2)
assert cero(-y * F1 + x * F2 - (x**2 + y**2))
assert cero(x * F1 + y * F2 - a * (x**2 + y**2)**2)
ok("ED11.02", "(a) -yx'+xy' = r^2 y xx'+yy' = a r^4: único equilibrio el origen")
J0 = jac(F1, F2).subs({x: 0, y: 0})
assert J0 == Matrix([[0, -1], [1, 0]]) and set(J0.eigenvals()) == {I, -I}
ok("ED11.02", "(b) J(0,0) = [[0,-1],[1,0]], valores propios ±i para todo a")
rp, thp = polar(F1, F2)
assert cero(rp - a * r**3) and cero(thp - 1)
ok("ED11.02", "(c) en polares r' = a r^3, theta' = 1")
r0 = symbols("r0", positive=True)
R = r0 / sqrt(1 - 2 * a * r0**2 * t)
assert cero(diff(R, t) - a * R**3) and cero(R.subs(t, 0) - r0)
ok("ED11.02", "(d) r(t) = r0/sqrt(1-2a r0^2 t) resuelve r' = a r^3, r(0)=r0")
assert limit(R.subs(a, -1), t, oo) == 0
ok("ED11.02", "(d) con a<0 (a=-1) r(t) -> 0; con a>0 explota en t* = 1/(2 a r0^2)")
Jb = Matrix([[-1, 0], [0, -2]])
assert set(Jb.eigenvals()) == {-1, -2}
ok("ED11.02", "(e) ejemplo del inciso verdadero: valores propios -1, -2")

# ---------------------------------------------------------------- ED11.03
F1, F2 = x * (4 - 2 * y), y * (x - 3)
eqs = equilibrios(F1, F2)
assert {(e[x], e[y]) for e in eqs} == {(0, 0), (3, 2)}
ok("ED11.03", "(a) equilibrios de Lotka-Volterra: (0,0) y (3,2)")
J = jac(F1, F2)
assert J.subs({x: 0, y: 0}) == Matrix([[4, 0], [0, -3]])
J32 = J.subs({x: 3, y: 2})
assert J32 == Matrix([[0, -6], [2, 0]]) and set(J32.eigenvals()) == {2 * sqrt(3) * I, -2 * sqrt(3) * I}
ok("ED11.03", "(b) J(0,0)=diag(4,-3) silla; J(3,2)=[[0,-6],[2,0]] valores ±2√3 i")
xp, yp = symbols("xp yp", positive=True)
H = xp - 3 * log(xp) + 2 * yp - 4 * log(yp)
dH = diff(H, xp) * F1.subs({x: xp, y: yp}) + diff(H, yp) * F2.subs({x: xp, y: yp})
assert cero(dH)
assert solve([diff(H, xp), diff(H, yp)], [xp, yp], dict=True) == [{xp: 3, yp: 2}]
assert diff(H, xp, 2) == 3 / xp**2 and diff(H, yp, 2) == 4 / yp**2
ok("ED11.03", "(c) H = x - 3 ln x + 2y - 4 ln y es constante; único punto crítico (3,2), H convexa")
# signos en las cuatro regiones del cuadrante
for (px, py, sx, sy) in [(4, 1, 1, 1), (4, 3, -1, 1), (1, 3, -1, -1), (1, 1, 1, -1)]:
    assert sp.sign(F1.subs({x: px, y: py})) == sx and sp.sign(F2.subs({x: px, y: py})) == sy
ok("ED11.03", "(a) signos de (x',y') en las cuatro regiones: giro antihorario alrededor de (3,2)")
# promedio: (ln y)' = x - 3
assert cero(F2.subs({x: xp, y: yp}) / yp - (xp - 3))
assert cero(F1.subs({x: xp, y: yp}) / xp - (4 - 2 * yp))
ok("ED11.03", "(d) (ln y)' = x - 3 y (ln x)' = 4 - 2y: promedios 3 y 2")

# ---------------------------------------------------------------- ED11.04
F1, F2 = x * (3 - x - 2 * y), y * (2 - x - y)
eqs = equilibrios(F1, F2)
assert {(e[x], e[y]) for e in eqs} == {(0, 0), (3, 0), (0, 2), (1, 1)}
ok("ED11.04", "(a) equilibrios de competencia: (0,0), (3,0), (0,2), (1,1)")
J = jac(F1, F2)
assert J == Matrix([[3 - 2 * x - 2 * y, -2 * x], [-y, 2 - x - 2 * y]])
tab = {(0, 0): Matrix([[3, 0], [0, 2]]), (3, 0): Matrix([[-3, -6], [0, -1]]),
       (0, 2): Matrix([[-1, 0], [-2, -2]]), (1, 1): Matrix([[-1, -2], [-1, -1]])}
for (px, py), M in tab.items():
    assert J.subs({x: px, y: py}) == M
assert set(tab[(0, 0)].eigenvals()) == {3, 2}
assert set(tab[(3, 0)].eigenvals()) == {-3, -1}
assert set(tab[(0, 2)].eigenvals()) == {-1, -2}
J11 = tab[(1, 1)]
assert J11.det() == -1 and set(J11.eigenvals()) == {-1 + sqrt(2), -1 - sqrt(2)}
ok("ED11.04", "(b) jacobianas y valores propios: nodo inestable, nodos estables, silla en (1,1)")
for lam, v in [(-1 - sqrt(2), Matrix([sqrt(2), 1])), (-1 + sqrt(2), Matrix([sqrt(2), -1]))]:
    assert cero((J11 * v - lam * v).norm())
ok("ED11.04", "(b) vectores propios en (1,1): estable (√2,1), inestable (√2,-1)")
# vectores propios en los nodos
assert tab[(3, 0)] * Matrix([1, 0]) == -3 * Matrix([1, 0])
assert tab[(3, 0)] * Matrix([3, -1]) == -1 * Matrix([3, -1])
assert tab[(0, 2)] * Matrix([0, 1]) == -2 * Matrix([0, 1])
assert tab[(0, 2)] * Matrix([1, -2]) == -1 * Matrix([1, -2])
ok("ED11.04", "(b) vectores propios en (3,0): (1,0)->-3, (3,-1)->-1; en (0,2): (0,1)->-2, (1,-2)->-1")
# ejes invariantes: logísticas
assert cero(F2.subs(x, 0) - y * (2 - y)) and cero(F1.subs(y, 0) - x * (3 - x))
ok("ED11.04", "(c) sobre los ejes: y' = y(2-y), x' = x(3-x)")
# Dulac (para ED11.12) se revisa ahí

# ---------------------------------------------------------------- ED11.05
Sv, Iv = symbols("S I", real=True)
G1, G2 = -2 * Sv * Iv, 2 * Sv * Iv - Iv
Js = Matrix([[diff(G1, Sv), diff(G1, Iv)], [diff(G2, Sv), diff(G2, Iv)]])
s0 = symbols("s0", nonnegative=True)
Jline = Js.subs({Sv: s0, Iv: 0})
assert Jline == Matrix([[0, -2 * s0], [0, 2 * s0 - 1]])
assert set(Jline.eigenvals()) == {0, 2 * s0 - 1}
ok("ED11.05", "(a) J(s,0) = [[0,-2s],[0,2s-1]], valores 0 y 2s-1: no hiperbólico")
assert cero(expand(G1 + G2 + Iv))
ok("ED11.05", "(a) (S+I)' = -I: el triángulo S+I<=1 es invariante")
Sp_ = symbols("Sp", positive=True)
Vc = Iv + Sp_ - Rational(1, 2) * log(Sp_)
dV = diff(Vc, Sp_) * G1.subs(Sv, Sp_) + diff(Vc, Iv) * G2.subs(Sv, Sp_)
assert cero(dV)
assert cero(G2.subs(Sv, Sp_) / G1.subs(Sv, Sp_) - (-1 + 1 / (2 * Sp_)))
ok("ED11.05", "(c) dI/dS = -1 + 1/(2S) y I + S - (1/2) ln S es constante")
S0 = symbols("S0", positive=True)
Imax = (1) - Rational(1, 2) + Rational(1, 2) * log(Rational(1, 2) / S0)
assert cero(Imax - (Rational(1, 2) - Rational(1, 2) * log(2 * S0)))
assert cero(limit(Imax, S0, 1) - (1 - log(2)) / 2)
assert 0.15 < float((1 - log(2)) / 2) < 0.16
ok("ED11.05", "(d) I_max = 1/2 - (1/2) ln(2 S0) con S0+I0 = 1; límite (1 - ln 2)/2 ≈ 0.153")

# ---------------------------------------------------------------- ED11.06
F1, F2 = y + x**2, -x - 2 * x * y
assert cero(diff(F1, x) + diff(F2, y))
H = (x**2 + y**2) / 2 + x**2 * y
assert cero(diff(H, y) - F1) and cero(-diff(H, x) - F2)
ok("ED11.06", "(a) div = 0 y H = (x^2+y^2)/2 + x^2 y es hamiltoniano")
eqs = equilibrios(F1, F2)
pts = {(e[x], e[y]) for e in eqs}
assert pts == {(0, 0), (sqrt(2) / 2, -Rational(1, 2)), (-sqrt(2) / 2, -Rational(1, 2))}
ok("ED11.06", "(b) equilibrios (0,0), (±1/√2, -1/2)")
J = jac(F1, F2)
assert J == Matrix([[2 * x, 1], [-1 - 2 * y, -2 * x]])
assert set(J.subs({x: 0, y: 0}).eigenvals()) == {I, -I}
for sx in [1, -1]:
    M = J.subs({x: sx * sqrt(2) / 2, y: -Rational(1, 2)})
    assert M == Matrix([[sx * sqrt(2), 1], [0, -sx * sqrt(2)]])
    assert set(M.eigenvals()) == {sqrt(2), -sqrt(2)}
    assert H.subs({x: sx * sqrt(2) / 2, y: -Rational(1, 2)}) == Rational(1, 8)
ok("ED11.06", "(b) J(0,0) valores ±i; J(±1/√2,-1/2) = [[±√2,1],[0,∓√2]], sillas con H = 1/8")
Hs = sp.hessian(H, (x, y)).subs({x: 0, y: 0})
assert Hs == sp.eye(2)
# cota H >= x^2/4 + y^2/2 si y >= -1/4
assert cero(H - (x**2 / 4 + y**2 / 2) - x**2 * (y + Rational(1, 4)))
ok("ED11.06", "(c) Hess H(0,0) = I; H - (x^2/4 + y^2/2) = x^2 (y + 1/4) >= 0 si y >= -1/4")

# ---------------------------------------------------------------- ED11.07
Hf = Function("H")(x, y)
F1, F2 = diff(Hf, y), -diff(Hf, x)
assert cero(diff(F1, x) + diff(F2, y))
Jg = Matrix([[diff(F1, x), diff(F1, y)], [diff(F2, x), diff(F2, y)]])
assert cero(Jg.trace())
ok("ED11.07", "(a),(c) divergencia y traza de la jacobiana de un hamiltoniano son 0")
lam, dd = symbols("lambda d", real=True)
assert set(solve(lam**2 + dd, lam)) == {sqrt(-dd), -sqrt(-dd)}
ok("ED11.07", "(c) con traza 0 el polinomio es lambda^2 + det: valores ±sqrt(-det)")
# (d) construcción de H desde un campo con divergencia cero, ejemplo concreto
s_ = symbols("s", real=True)
P1 = x**2 * y + sin(y) + 3 * x
P2 = -x * y**2 - 3 * y + cos(x)
assert cero(diff(P1, x) + diff(P2, y))
Hc = integrate(P1.subs(y, s_), (s_, 0, y)) - integrate(P2.subs({x: s_, y: 0}), (s_, 0, x))
assert cero(diff(Hc, y) - P1) and cero(diff(Hc, x) + P2)
ok("ED11.07", "(d) fórmula H = int_0^y F1(x,s) ds - int_0^x F2(s,0) ds probada en un campo concreto")

# ---------------------------------------------------------------- ED11.08
F1, F2 = -x - 2 * y**2, x * y - y**3
eqs = equilibrios(F1, F2)
assert [(e[x], e[y]) for e in eqs if e[x].is_real and e[y].is_real] == [(0, 0)]
ok("ED11.08", "(a) único equilibrio real: el origen")
J0 = jac(F1, F2).subs({x: 0, y: 0})
assert J0 == Matrix([[-1, 0], [0, 0]]) and set(J0.eigenvals()) == {-1, 0}
ok("ED11.08", "(b) J(0,0) = [[-1,0],[0,0]]: valores -1 y 0, no hiperbólico")
A_, B_ = symbols("A B", positive=True)
V = A_ * x**2 + B_ * y**2
dV = expand(diff(V, x) * F1 + diff(V, y) * F2)
assert cero(dV - (-2 * A_ * x**2 + (2 * B_ - 4 * A_) * x * y**2 - 2 * B_ * y**4))
V = x**2 + 2 * y**2
dV = expand(diff(V, x) * F1 + diff(V, y) * F2)
assert cero(dV - (-2 * x**2 - 4 * y**4))
ok("ED11.08", "(c) V' = -2A x^2 + (2B-4A) x y^2 - 2B y^4; con B = 2A: V = x^2 + 2y^2, V' = -2x^2 - 4y^4")
# sistema lineal x'=-x, y'=0: el origen no es asintóticamente estable
cc = symbols("cc", real=True)
assert (J0 * Matrix([0, cc])) == Matrix([0, 0])
ok("ED11.08", "(e) la linealización x'=-x, y'=0 tiene la recta de equilibrios x=0")

# ---------------------------------------------------------------- ED11.09
F1, F2 = y, -sin(x) - y
V = y**2 / 2 + 1 - cos(x)
dV = simplify(diff(V, x) * F1 + diff(V, y) * F2)
assert cero(dV + y**2)
ok("ED11.09", "(c) péndulo amortiguado: V = y^2/2 + 1 - cos x, V' = -y^2")
J0 = jac(F1, F2).subs({x: 0, y: 0})
assert J0 == Matrix([[0, 1], [-1, -1]])
assert set(J0.eigenvals()) == {Rational(-1, 2) + sqrt(3) * I / 2, Rational(-1, 2) - sqrt(3) * I / 2}
ok("ED11.09", "(c) J(0,0) = [[0,1],[-1,-1]], valores (-1±i√3)/2: foco estable")
# V' = 0 en todo el eje y = 0 (no es negativa definida)
assert dV.subs(y, 0) == 0
ok("ED11.09", "(c) V' se anula en todo el eje y=0: no es definida negativa")

# ---------------------------------------------------------------- ED11.10
G = (x**2 - 1)**2 / 4 + (y - x)**2 / 2
F1, F2 = -diff(G, x), -diff(G, y)
assert cero(F1 - (y - x**3)) and cero(F2 - (x - y))
ok("ED11.10", "(d) -grad G = (y - x^3, x - y) para G = (x^2-1)^2/4 + (y-x)^2/2")
eqs = equilibrios(F1, F2)
assert {(e[x], e[y]) for e in eqs if e[x].is_real} == {(0, 0), (1, 1), (-1, -1)}
ok("ED11.10", "(d) equilibrios (0,0), (1,1), (-1,-1)")
J = jac(F1, F2)
assert J == -sp.hessian(G, (x, y)) and J == J.T
M0 = J.subs({x: 0, y: 0})
assert M0 == Matrix([[0, 1], [1, -1]]) and M0.det() == -1
assert set(M0.eigenvals()) == {(-1 + sqrt(5)) / 2, (-1 - sqrt(5)) / 2}
for p in [1, -1]:
    M = J.subs({x: p, y: p})
    assert M == Matrix([[-3, 1], [1, -1]]) and M.trace() == -4 and M.det() == 2
    assert set(M.eigenvals()) == {-2 + sqrt(2), -2 - sqrt(2)}
    assert G.subs({x: p, y: p}) == 0
assert G.subs({x: 0, y: 0}) == Rational(1, 4)
ok("ED11.10", "(d) origen silla (-1±√5)/2; (±1,±1) nodos estables -2±√2; G(±1,±1)=0, G(0,0)=1/4")
Gf = Function("G")(x, y)
dG = diff(Gf, x) * (-diff(Gf, x)) + diff(Gf, y) * (-diff(Gf, y))
assert cero(dG + diff(Gf, x)**2 + diff(Gf, y)**2)
ok("ED11.10", "(a) d/dt G(Y(t)) = -|grad G|^2")
# F/V: x'=y, y'=-x no es gradiente (F1_y = 1 != F2_x = -1); x'=2x+y, y'=x-4y sí
assert diff(y, y) != diff(-x, x)
Gb = -(x**2 + x * y - 2 * y**2)
assert cero(-diff(Gb, x) - (2 * x + y)) and cero(-diff(Gb, y) - (x - 4 * y))
ok("ED11.10", "(e) x'=y,y'=-x no es gradiente; x'=2x+y, y'=x-4y es -grad G con G = -x^2 - xy + 2y^2")

# ---------------------------------------------------------------- ED11.11
F1, F2 = mu - x**2, -y
mp = symbols("m", positive=True)  # m = sqrt(mu) > 0
J = jac(F1, F2)
assert J.subs({x: mp, y: 0}) == Matrix([[-2 * mp, 0], [0, -1]])
assert J.subs({x: -mp, y: 0}) == Matrix([[2 * mp, 0], [0, -1]])
assert J.subs({x: 0, y: 0}) == Matrix([[0, 0], [0, -1]])
ok("ED11.11", "(a) silla-nodo: (√mu,0) nodo estable, (-√mu,0) silla, mu=0: valores 0 y -1")
F1 = mu * x - y - x * (x**2 + y**2)
F2 = x + mu * y - y * (x**2 + y**2)
rp, thp = polar(F1, F2)
assert cero(rp - r * (mu - r**2)) and cero(thp - 1)
ok("ED11.11", "(b) Hopf en polares: r' = r(mu - r^2), theta' = 1")
J0 = jac(F1, F2).subs({x: 0, y: 0})
assert J0 == Matrix([[mu, -1], [1, mu]]) and set(J0.eigenvals()) == {mu + I, mu - I}
ok("ED11.11", "(b) J(0,0) = [[mu,-1],[1,mu]], valores mu ± i")
rho0 = symbols("rho0", positive=True)
rho = mu * rho0 / (rho0 + (mu - rho0) * exp(-2 * mu * t))
assert cero(diff(rho, t) - 2 * rho * (mu - rho)) and cero(rho.subs(t, 0) - rho0)
mpos = symbols("mpos", positive=True)
assert cero(limit(rho.subs(mu, mpos), t, oo) - mpos)
ok("ED11.11", "(b) rho = r^2 cumple rho' = 2 rho (mu - rho); rho -> mu si mu > 0")
th0 = symbols("th0", real=True)
X, Y = sqrt(mpos) * cos(t + th0), sqrt(mpos) * sin(t + th0)
assert cero(diff(X, t) - F1.subs({mu: mpos, x: X, y: Y})) and cero(diff(Y, t) - F2.subs({mu: mpos, x: X, y: Y}))
ok("ED11.11", "(b) (√mu cos(t+th0), √mu sin(t+th0)) es solución periódica de periodo 2 pi")
rho_c = rho0 / (1 + 2 * rho0 * t)
assert cero(diff(rho_c, t) + 2 * rho_c**2)
ok("ED11.11", "(c) mu = 0: rho = rho0/(1+2 rho0 t) -> 0 aunque la linealización sea centro")

# ---------------------------------------------------------------- ED11.12
# (b) Dulac en competencia
F1, F2 = x * (3 - x - 2 * y), y * (2 - x - y)
B = 1 / (x * y)
dv = simplify(diff(B * F1, x) + diff(B * F2, y))
assert cero(dv - (-1 / x - 1 / y))
ok("ED11.12", "(b) div(F/(xy)) = -1/x - 1/y < 0 en el primer cuadrante abierto")
# (c) Poincaré-Bendixson
F1, F2 = x - y - x**3, x + y - y**3
assert cero(x * F1 + y * F2 - (x**2 + y**2 - x**4 - y**4))
assert cero((x**2 + y**2)**2 - (x**4 + y**4) - 2 * x**2 * y**2)
assert cero(2 * (x**4 + y**4) - (x**2 + y**2)**2 - (x**2 - y**2)**2)
ok("ED11.12", "(c) r r' = r^2 - (x^4+y^4) y r^4/2 <= x^4+y^4 <= r^4")
u = symbols("u", real=True)
# equilibrios: y = x - x^3 en la segunda
e2 = expand((F2.subs(y, x - x**3)) / x)
assert cero(e2 - (2 - x**2 - x**2 * (1 - x**2)**3))
g = 2 - u - u * (1 - u)**3
# 0 <= u <= 1: u(1-u)^3 <= u(1-u) <= 1/4, así g >= 2 - 1 - 1/4 > 0
assert cero(sp.maximum(u * (1 - u), u, sp.Interval(0, 1)) - Rational(1, 4))
# u > 1: g = (2 - u) + u(u-1)^3; si 1<u<=2 ambos sumandos >= 0 y el segundo > 0; si u > 2, u(u-1)^3 > u > u - 2
assert cero(g - ((2 - u) + u * (u - 1)**3))
reales = [z for z in sp.Poly(expand(g), u).nroots() if abs(sp.im(z)) < 1e-12]
assert all(sp.re(z) < 0 for z in reales)
ok("ED11.12", "(c) único equilibrio el origen: g(u) = 2 - u - u(1-u)^3 > 0 para u = x^2 >= 0")
J0 = jac(F1, F2).subs({x: 0, y: 0})
assert J0 == Matrix([[1, -1], [1, 1]]) and set(J0.eigenvals()) == {1 + I, 1 - I}
ok("ED11.12", "(c) J(0,0) = [[1,-1],[1,1]], valores 1 ± i: foco inestable")
rr = symbols("rr", positive=True)
assert (rr**2 - rr**4).subs(rr, Rational(1, 2)) == Rational(3, 16)
assert (rr**2 - rr**4 / 2).subs(rr, 2) == -4
ok("ED11.12", "(c) en r=1/2: r r' >= 3/16 > 0; en r=2: r r' <= -4 < 0")
dv = diff(F1, x) + diff(F2, y)
assert cero(dv - (2 - 3 * x**2 - 3 * y**2))
assert Rational(1, 4) < Rational(2, 3) < 4
ok("ED11.12", "(d) div F = 2 - 3(x^2+y^2) > 0 si x^2+y^2 < 2/3; 1/4 < 2/3 < 4")

print(f"\nTodas las comprobaciones de ED11 pasaron ({n_ok}).")
