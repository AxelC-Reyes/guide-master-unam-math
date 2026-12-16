"""Comprobaciones con sympy de las cuentas de los simulacros SED1 y SED2."""
from sympy import (symbols, Function, exp, sin, cos, log, sqrt, pi, E, I, oo,
                   simplify, diff, Eq, solve, dsolve, checkodesol, integrate, limit,
                   factorial, Rational, Matrix, eye, zeros, Heaviside, laplace_transform,
                   inverse_laplace_transform, apart, series, factor, expand, Sum, nsimplify,
                   ln, together, Abs, Piecewise, cancel, summation, S)

x, t, s, tau, k, m, A0, D0, w = symbols('x t s tau k m A0 D0 omega', real=True)
n = symbols('n', integer=True, positive=True)
C1, C2 = symbols('C1 C2')
y = Function('y')


def ok(idx, msg):
    print(f"OK {idx}: {msg}")


def z(e):
    return simplify(e) == 0


# ======================= SED1.1 =======================
f = lambda Y: Y**2 - 2*Y - 3
assert factor(f(y(x))) == (y(x) - 3)*(y(x) + 1)
assert diff(f(y(x)), y(x)).subs(y(x), -1) == -4 and diff(f(y(x)), y(x)).subs(y(x), 3) == 4
# fracciones parciales
Y = symbols('Y')
assert z(apart(1/((Y - 3)*(Y + 1)), Y) - Rational(1, 4)*(1/(Y - 3) - 1/(Y + 1)))
ya = (3 - exp(4*x))/(1 + exp(4*x))
assert z(diff(ya, x) - f(ya)) and ya.subs(x, 0) == 1
assert limit(ya, x, oo) == -1 and limit(ya, x, -oo) == 3
yb = (15 + exp(4*x))/(5 - exp(4*x))
assert z(diff(yb, x) - f(yb)) and yb.subs(x, 0) == 4
xs = log(5)/4
assert z(exp(4*xs) - 5)
assert limit(yb, x, xs, '-') == oo and limit(yb, x, -oo) == 3
# y(0)=0: por completitud (estrictamente entre -1 y 3)
yc = (3 - 3*exp(4*x))/(1 + 3*exp(4*x))
assert z(diff(yc, x) - f(yc)) and yc.subs(x, 0) == 0
ok("SED1.1", "linea fase (-1 atractor, 3 repulsor); y=(3-e^{4x})/(1+e^{4x}); explosion en x=ln5/4")

# ======================= SED1.2 =======================
T = Function('T')
Aamb = 20 + 12*t
Tsol = 12*t - 4 + 24*exp(-t/2)
assert z(diff(Tsol, t) + Rational(1, 2)*(Tsol - Aamb)) and Tsol.subs(t, 0) == 20
sol = dsolve(Eq(T(t).diff(t), -Rational(1, 2)*(T(t) - Aamb)), T(t), ics={T(0): 20})
assert z(sol.rhs - Tsol)
# factor integrante: (e^{t/2} T)' = e^{t/2}(10 + 6t)
assert z(integrate(exp(tau/2)*(10 + 6*tau), (tau, 0, t)) - (exp(t/2)*(12*t - 4) + 4))
retraso = simplify(Aamb - Tsol)
assert z(retraso - 24*(1 - exp(-t/2)))
t1 = 2*log(2)
assert z(retraso.subs(t, t1) - 12)
assert limit(retraso, t, oo) == 24
# general: D = A - T cumple D' = m - kD
Dg = m/k + (D0 - m/k)*exp(-k*t)
assert z(diff(Dg, t) - (m - k*Dg)) and z(Dg.subs(t, 0) - D0)
ok("SED1.2", "T = 12t - 4 + 24e^{-t/2}; retraso 24(1-e^{-t/2}) = 12 en t=2ln2; D -> m/k")

# ======================= SED1.3 =======================
y1 = cos(2*log(x)); y2 = sin(2*log(x))
L3 = lambda u: x**2*diff(u, x, 2) + x*diff(u, x) + 4*u
assert z(L3(y1)) and z(L3(y2))
W3 = simplify(y1*diff(y2, x) - diff(y1, x)*y2)
assert z(W3 - 2/x)
# Abel con p = 1/x: W = W(1) exp(-int_1^x 1/s ds)
ss = symbols('ss', positive=True)
assert z(W3.subs(x, 1)*exp(-integrate(1/ss, (ss, 1, x))) - 2/x)
for kk in range(-2, 3):
    ceroy1 = exp(pi/4 + kk*pi/2)
    ceroy2a, ceroy2b = exp(kk*pi/2), exp((kk + 1)*pi/2)
    assert z(y1.subs(x, ceroy1)) and z(y2.subs(x, ceroy2a)) and z(y2.subs(x, ceroy2b))
    assert ceroy2a < ceroy1 < ceroy2b
    # y1 tiene ceros consecutivos exp(pi/4+kk pi/2), exp(3pi/4+kk pi/2); entre ellos y2 = 0 en exp((kk+1)pi/2)
    assert exp(pi/4 + kk*pi/2) < exp((kk + 1)*pi/2) < exp(3*pi/4 + kk*pi/2)
# derivada del cociente
q = y1/y2
assert z(diff(q, x) + W3/y2**2)
ok("SED1.3", "cos(2 ln x), sin(2 ln x): W=2/x (Abel), ceros entrelazados")

# ======================= SED1.4 =======================
L4 = lambda u: x**2*diff(u, x, 2) - x*diff(u, x) - 3*u
assert z(L4(x**3)) and z(L4(1/x))
W4 = simplify(x**3*diff(1/x, x) - diff(x**3, x)/x)
assert z(W4 + 4*x)
g = 8*x  # forma estandar
u1p = simplify(-(1/x)*g/W4); u2p = simplify(x**3*g/W4)
assert z(u1p - 2/x) and z(u2p + 2*x**3)
u1 = integrate(u1p, x); u2 = integrate(u2p, x)
yp = simplify(u1*x**3 + u2/x)
assert z(yp - (2*x**3*log(x) - x**3/2))
assert z(L4(2*x**3*log(x)) - 8*x**3)
# en t: y'' - 2y' - 3y = 8 e^{3t}; A t e^{3t}
Aa = symbols('Aa')
Lt = lambda u: diff(u, t, 2) - 2*diff(u, t) - 3*u
assert z(Lt(Aa*exp(3*t)))  # la propuesta sin t falla
assert z(Lt(Aa*t*exp(3*t)) - 4*Aa*exp(3*t))
# PVI
ysol = x**3 + 1/x + 2*x**3*log(x)
assert z(L4(ysol) - 8*x**3) and ysol.subs(x, 1) == 2 and diff(ysol, x).subs(x, 1) == 4
ok("SED1.4", "y_c = c1 x^3 + c2/x; y_p = 2x^3 ln x (VP y coef. indet. con x=e^t); y = x^3 + 1/x + 2x^3 ln x")

# ======================= SED1.5 =======================
q = Function('q')
L5 = lambda u: diff(u, t, 2) + 2*diff(u, t) + 5*u
qp = 2*cos(t) + sin(t)
assert z(L5(qp) - 10*cos(t))
qs = exp(-t)*(-2*cos(2*t) - Rational(3, 2)*sin(2*t)) + qp
assert z(L5(qs) - 10*cos(t)) and qs.subs(t, 0) == 0 and z(diff(qs, t).subs(t, 0))
sol = dsolve(Eq(L5(q(t)), 10*cos(t)), q(t), ics={q(0): 0, q(t).diff(t).subs(t, 0): 0})
assert z(sol.rhs - qs)
lz = symbols("lz"); assert set(solve(lz**2 + 2*lz + 5, lz)) == {-1 - 2*I, -1 + 2*I}
ip = diff(qp, t)
assert z(ip - (cos(t) - 2*sin(t)))
# amplitud en funcion de omega
a, b = symbols('a b')
sab = solve([(5 - w**2)*a + 2*w*b - 10, (5 - w**2)*b - 2*w*a], [a, b], dict=True)[0]
amp2 = simplify(sab[a]**2 + sab[b]**2)
assert z(amp2 - 100/((5 - w**2)**2 + 4*w**2))
den = (5 - w**2)**2 + 4*w**2
assert z(expand(den) - (w**4 - 6*w**2 + 25)) and z(expand(den - ((w**2 - 3)**2 + 16)))
crit = solve(diff(den, w), w)
assert set(crit) == {0, -sqrt(3), sqrt(3)}
assert z(sqrt(amp2.subs(w, sqrt(3))) - Rational(5, 2)) and z(sqrt(amp2.subs(w, 1)) - sqrt(5))
assert z(sqrt(amp2.subs(w, 0)) - 2)
ok("SED1.5", "q = e^{-t}(-2cos2t - 3/2 sin2t) + 2cos t + sin t; amplitud sqrt5; max 5/2 en omega=sqrt3")

# ======================= SED2.1 =======================
r = symbols('r')
# 2x^2 y'' - x y' + (1+x) y = 0
assert factor(2*r*(r - 1) - r + 1) == (r - 1)*(2*r - 1)
mm = symbols('mm')
assert z(expand(2*mm*(mm - 1) - mm + 1 - (2*mm - 1)*(mm - 1)))
cA = lambda N: (-1)**N*2**N/factorial(2*N + 1)
cB = lambda N: (-1)**N*2**N/factorial(2*N)
for N in range(1, 8):
    assert z((2*N + 1)*N*cA(N) + cA(N - 1))
    assert z(N*(2*N - 1)*cB(N) + cB(N - 1))
assert [cA(N) for N in range(4)] == [1, Rational(-1, 3), Rational(1, 30), Rational(-1, 630)]
assert [cB(N) for N in range(4)] == [1, -1, Rational(1, 6), Rational(-1, 90)]
L21 = lambda u: 2*x**2*diff(u, x, 2) - x*diff(u, x) + (1 + x)*u
xp = symbols('xp', positive=True)
Y1 = sqrt(xp/2)*sin(sqrt(2*xp)); Y2 = sqrt(xp)*cos(sqrt(2*xp))
L21p = lambda u: 2*xp**2*diff(u, xp, 2) - xp*diff(u, xp) + (1 + xp)*u
assert z(L21p(Y1)) and z(L21p(Y2))
sA = sum(cA(N)*xp**(N + 1) for N in range(5))
sB = sum(cB(N)*xp**(N + Rational(1, 2)) for N in range(6))
assert z(expand(series(Y1, xp, 0, 6).removeO() - sA))
assert z(expand(series(Y2/sqrt(xp), xp, 0, 6).removeO()*sqrt(xp) - sB))
assert limit(cA(n + 1)/cA(n), n, oo) == 0 and limit(cB(n + 1)/cB(n), n, oo) == 0
assert limit(Y1, xp, 0, '+') == 0 and limit(Y2, xp, 0, '+') == 0
ok("SED2.1", "r=1,1/2; (2n+2r-1)(n+r-1)c_n=-c_{n-1}; y1=sqrt(x/2)sin sqrt(2x), y2=sqrt(x)cos sqrt(2x)")

# ======================= SED2.2 =======================
tp = symbols('tp', positive=True)
h = 1 - 2*exp(-tp) + exp(-2*tp)
assert z(apart(2/(s*(s + 1)*(s + 2)), s) - (1/s - 2/(s + 1) + 1/(s + 2)))
assert z(laplace_transform(h, tp, s, noconds=True) - 2/(s*(s + 1)*(s + 2)))
L22 = lambda u: diff(u, tp, 2) + 3*diff(u, tp) + 2*u
assert z(L22(h) - 2) and h.subs(tp, 0) == 0 and diff(h, tp).subs(tp, 0) == 0
ytarde = h - h.subs(tp, tp - 1)
assert z(L22(ytarde))
assert z(ytarde - (2*(E - 1)*exp(-tp) - (E**2 - 1)*exp(-2*tp)))
# continuidad en t = 1
assert z(h.subs(tp, 1) - ytarde.subs(tp, 1))
assert z(diff(h, tp).subs(tp, 1) - diff(ytarde, tp).subs(tp, 1))
assert z(diff(ytarde, tp, 2).subs(tp, 1) - diff(h, tp, 2).subs(tp, 1) + 2)
assert limit(ytarde, tp, oo) == 0
# transformada de g con escalon
gL = laplace_transform(2 - 2*Heaviside(tp - 1), tp, s, noconds=True)
assert z(gL - 2*(1 - exp(-s))/s)
# convolucion: respuesta al impulso
himp = inverse_laplace_transform(1/((s + 1)*(s + 2)), s, tp)
assert z(himp - (exp(-tp) - exp(-2*tp)))
tau_ = symbols('tau_', positive=True)
conv0 = integrate((exp(-(tp - tau_)) - exp(-2*(tp - tau_)))*2, (tau_, 0, tp))
assert z(conv0 - h)
conv1 = integrate((exp(-(tp - tau_)) - exp(-2*(tp - tau_)))*2, (tau_, 0, 1))
assert z(conv1 - ytarde)
ok("SED2.2", "y = h(t) - u(t-1)h(t-1), h = 1 - 2e^{-t} + e^{-2t}; salto de y'' = -2; convolucion coincide")

# ======================= SED2.3 =======================
A = Matrix([[-3, 1], [-1, -1]])
assert factor((A - s*eye(2)).det()) == (s + 2)**2
N = A + 2*eye(2)
assert N**2 == zeros(2, 2)
Et = exp(-2*t)*(eye(2) + t*N)
assert z((Et - (A*t).exp()).norm())
assert z(Et.det() - exp(-4*t)) and A.trace() == -4
assert Et.subs(t, 0) == eye(2) and z((diff(Et, t) - A*Et).norm())
G = Matrix([0, exp(-2*t)])
integrando = simplify(Et.subs(t, -tau)*G.subs(t, tau))
assert z((integrando - Matrix([-tau, 1 - tau])).norm())
integral = integrando.applyfunc(lambda e: integrate(e, (tau, 0, t)))
Yp = simplify(Et*integral)
assert z((Yp - exp(-2*t)*Matrix([t**2/2, t + t**2/2])).norm())
Ysol = Et*Matrix([1, 0]) + Yp
assert z((Ysol - exp(-2*t)*Matrix([1 - t + t**2/2, t**2/2])).norm())
assert z((diff(Ysol, t) - A*Ysol - G).norm()) and Ysol.subs(t, 0) == Matrix([1, 0])
assert A.eigenvects()[0][0] == -2 and A.eigenvects()[0][1] == 2 and len(A.eigenvects()[0][2]) == 1
assert A.eigenvects()[0][2][0] == Matrix([1, 1])
c1s, c2s = symbols('c1 c2')
Yh = Et*Matrix([c1s, c2s])
assert z((Yh - exp(-2*t)*(Matrix([c1s, c2s]) + t*(c2s - c1s)*Matrix([1, 1]))).norm())
Tr, Dt = A.trace(), A.det()
assert Tr**2 - 4*Dt == 0 and Dt == 4
ok("SED2.3", "e^{At}=e^{-2t}(I+tN); det=e^{-4t}; Y=e^{-2t}(1-t+t^2/2, t^2/2); nodo impropio estable, tangencia a (1,1)")

# ======================= SED2.4 =======================
X, Yv = symbols('X Y', positive=True)
F1 = X*(3 - X - Yv); F2 = Yv*(X - 1)
xx, yy = symbols('xx yy')
eqs = solve([xx*(3 - xx - yy), yy*(xx - 1)], [xx, yy], dict=True)
assert {(e[xx], e[yy]) for e in eqs} == {(0, 0), (3, 0), (1, 2)}
Jf = Matrix([F1, F2]).jacobian([X, Yv])
J00 = Jf.subs({X: 0, Yv: 0}); J30 = Jf.subs({X: 3, Yv: 0}); J12 = Jf.subs({X: 1, Yv: 2})
assert J00 == Matrix([[3, 0], [0, -1]]) and J30 == Matrix([[-3, -3], [0, 2]])
assert J12 == Matrix([[-1, -1], [2, 0]])
assert J12.trace() == -1 and J12.det() == 2
assert set(J12.eigenvals()) == {Rational(-1, 2) + sqrt(7)*I/2, Rational(-1, 2) - sqrt(7)*I/2}
ev30 = {val: vecs[0] for val, mult, vecs in J30.eigenvects()}
assert J30*Matrix([1, 0]) == -3*Matrix([1, 0]) and J30*Matrix([3, -5]) == 2*Matrix([3, -5])
V = X - 1 - log(X) + Yv - 2 - 2*log(Yv/2)
Vdot = simplify(diff(V, X)*F1 + diff(V, Yv)*F2)
assert z(Vdot + (X - 1)**2)
assert V.subs({X: 1, Yv: 2}) == 0 and diff(V, X).subs(X, 1) == 0 and diff(V, Yv).subs(Yv, 2) == 0
assert limit(V.subs(Yv, 2), X, 0, '+') == oo and limit(V.subs(X, 1), Yv, 0, '+') == oo
B = 1/(X*Yv)
divBF = simplify(diff(B*F1, X) + diff(B*F2, Yv))
assert z(divBF + 1/Yv)
ok("SED2.4", "equilibrios (0,0),(3,0) sillas, (1,2) foco estable T=-1 D=2; Vdot=-(x-1)^2; div(F/(xy))=-1/y")

# ======================= SED2.5 =======================
xpos = symbols('xpos', positive=True)
v = x*(pi**2 - x**2)
assert z(diff(v, x, 2) + 6*x) and v.subs(x, 0) == 0 and z(v.subs(x, pi))
bn = simplify(2/pi*integrate(x*(pi**2 - x**2)*sin(n*x), (x, 0, pi)))
assert z(bn - 12*(-1)**(n + 1)/n**3)
u = Function('u')
wn = -12*(-1)**(n + 1)/n**3*exp(-n**2*t)*sin(n*x)
assert z(diff(wn, t) - diff(wn, x, 2))
uN = v + wn
assert z(diff(uN, t) - diff(uN, x, 2) - 6*x)
# serie de 1/n^3 acotada por 3/2 (comparacion con integral)
assert integrate(1/xpos**3, (xpos, 1, oo)) == Rational(1, 2)
# sin(n pi/2) para n impar
for kk in range(6):
    assert sin((2*kk + 1)*pi/2) == (-1)**kk
assert z(v.subs(x, pi/2)/12 - pi**3/32)
kk = symbols('kk', integer=True, nonnegative=True)
import mpmath
assert abs(mpmath.nsum(lambda j: (-1)**int(j)/(2*j + 1)**3, [0, mpmath.inf]) - mpmath.pi**3/32) < 1e-12
ok("SED2.5", "v = x(pi^2 - x^2); b_n = 12(-1)^{n+1}/n^3; |u-v| <= 18e^{-t}; sum (-1)^k/(2k+1)^3 = pi^3/32")
