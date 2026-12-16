"""Comprobaciones con sympy de las cuentas de ED06."""
from sympy import (symbols, Function, exp, sin, cos, tan, sec, log, atan, sqrt, pi,
                   simplify, diff, Eq, solve, dsolve, checkodesol, Integral, integrate,
                   limit, Poly, trigsimp, expand_trig, E, S, expand, Rational, oo)

x, t, s, lam = symbols('x t s lambda', real=True)
A, B, C, D, Ee = symbols('A B C D E')
c1, c2 = symbols('c1 c2')
y = Function('y')


def ok(k, msg):
    print(f"OK ED06.{k}: {msg}")


def coefs(L, yp, g, unknowns, var=x):
    """Resuelve L[yp] = g igualando coeficientes; devuelve dict."""
    r = expand(simplify(L(yp) - g))
    # evaluar en varios puntos para obtener sistema lineal
    eqs = [r.subs(var, v) for v in [0, 1, 2, -1, Rational(1, 3), 3, Rational(1, 2), -2]]
    sol = solve(eqs, unknowns, dict=True)
    assert sol, "sin solucion"
    sol = sol[0]
    assert simplify(L(yp.subs(sol)) - g) == 0
    return sol


# ---------- 01 ----------
La = lambda f: diff(f, x, 2) - 4*diff(f, x) + 4*f
sa = coefs(La, x**2*(A*x + B)*exp(2*x), x*exp(2*x), [A, B])
assert sa == {A: Rational(1, 6), B: 0}
# la propuesta sin x^2 no funciona
assert not solve([expand(simplify((La(x*(A*x+B)*exp(2*x)) - x*exp(2*x))*exp(-2*x))).coeff(x, k) for k in range(3)], [A, B])
Lb = lambda f: diff(f, x, 2) + 9*f
sb = coefs(Lb, x*((A*x+B)*cos(3*x) + (C*x+D)*sin(3*x)) + Ee*exp(3*x), x*cos(3*x) + exp(3*x), [A, B, C, D, Ee])
assert sb == {A: 0, B: Rational(1, 36), C: Rational(1, 12), D: 0, Ee: Rational(1, 18)}, sb
Lc = lambda f: diff(f, x, 2) - diff(f, x)
sc = coefs(Lc, x*(A*x**2 + B*x + C), x**2 + 3, [A, B, C])
assert sc == {A: Rational(-1, 3), B: -1, C: -5}, sc
assert not solve(Poly(expand(Lc(A*x**2+B*x+C) - x**2 - 3), x).coeffs(), [A, B, C])
Ld = lambda f: diff(f, x, 2) + 2*diff(f, x) + 5*f
sd = coefs(Ld, x*exp(-x)*(A*cos(2*x) + B*sin(2*x)) + C, exp(-x)*sin(2*x) + 4, [A, B, C])
assert sd == {A: Rational(-1, 4), B: 0, C: Rational(4, 5)}, sd
ok('01', "formas de y_p y coeficientes de control (a)-(d); propuestas sin x^s fallan")

# ---------- 02 ----------
L2 = lambda f: diff(f, x, 2) - 3*diff(f, x) + 2*f
assert simplify(L2(A*exp(2*x))) == 0
assert simplify(L2(x*exp(2*x)) - exp(2*x)) == 0
s2 = coefs(L2, C*cos(x) + D*sin(x), 10*sin(x), [C, D])
assert s2 == {C: 3, D: 1}
y2 = -exp(x) + 2*exp(2*x) + 4*x*exp(2*x) + 3*cos(x) + sin(x)
assert simplify(L2(y2) - 4*exp(2*x) - 10*sin(x)) == 0
assert y2.subs(x, 0) == 4 and simplify(diff(y2, x).subs(x, 0)) == 8
sol = dsolve(Eq(L2(y(x)), 4*exp(2*x) + 10*sin(x)), y(x), ics={y(0): 4, y(x).diff(x).subs(x, 0): 8})
assert simplify(sol.rhs - y2) == 0
ok('02', "y = -e^x + 2e^{2x} + 4xe^{2x} + 3cos x + sin x")

# ---------- 03 ----------
b, c, al = symbols('b c alpha')
h = Function('h')
Y = exp(al*x)*h(x)
Lg = diff(Y, x, 2) + b*diff(Y, x) + c*Y
p = lambda r: r**2 + b*r + c
rhs = exp(al*x)*(diff(h(x), x, 2) + diff(p(al), al)*diff(h(x), x) + p(al)*h(x))
assert simplify(Lg - rhs) == 0
# ejemplos: raiz simple y doble con P_2
a0, a1, a2 = symbols('a0 a1 a2')
# p(r)=(r-1)(r-3), alpha=1 simple: T(h)=h''-2h'
Q = a0 + a1*x + a2*x**2
Ls = lambda f: diff(f, x, 2) - 4*diff(f, x) + 3*f
ss = coefs(Ls, x*Q*exp(x), (x**2 + 1)*exp(x), [a0, a1, a2])
assert not solve(Poly(expand(simplify(Ls(Q*exp(x))*exp(-x)) - x**2 - 1), x).coeffs(), [a0, a1, a2])
# doble: (r-1)^2
Ld2 = lambda f: diff(f, x, 2) - 2*diff(f, x) + f
sd2 = coefs(Ld2, x**2*Q*exp(x), (x**2 + 1)*exp(x), [a0, a1, a2])
assert sd2 == {a0: Rational(1, 2), a1: 0, a2: Rational(1, 12)}
assert not solve(Poly(expand(simplify(Ld2(x*Q*exp(x))*exp(-x)) - x**2 - 1), x).coeffs(), [a0, a1, a2])
ok('03', "identidad L[e^{ax}h] = e^{ax}(h''+p'(a)h'+p(a)h); ejemplos raiz simple/doble")

# ---------- 04 ----------
y1, y2_ = cos(2*x), sin(2*x)
W = simplify(y1*diff(y2_, x) - diff(y1, x)*y2_)
assert W == 2
g4 = 4*sec(2*x)
u1p = simplify(-y2_*g4/W); u2p = simplify(y1*g4/W)
assert simplify(u1p + 2*tan(2*x)) == 0 and u2p == 2
assert simplify(diff(log(cos(2*x)), x) - u1p) == 0
yp4 = cos(2*x)*log(cos(2*x)) + 2*x*sin(2*x)
assert simplify(diff(yp4, x, 2) + 4*yp4 - g4) == 0
assert simplify(diff(yp4, x) - (-2*sin(2*x)*log(cos(2*x)) + 4*x*cos(2*x))) == 0
# derivada segunda de sec 2x
assert simplify(diff(sec(2*x), x, 2) - (4*sec(2*x)*tan(2*x)**2 + 4*sec(2*x)**3)) == 0
# formula general de Cramer
Y1, Y2, G = symbols('Y1 Y2 G'); Y1p, Y2p = symbols('Y1p Y2p'); U1, U2 = symbols('U1 U2')
sc4 = solve([U1*Y1 + U2*Y2, U1*Y1p + U2*Y2p - G], [U1, U2])
Wg = Y1*Y2p - Y1p*Y2
assert simplify(sc4[U1] + Y2*G/Wg) == 0 and simplify(sc4[U2] - Y1*G/Wg) == 0
ok('04', "W=2, u1'=-2tan2x, u2'=2, y_p = cos2x ln cos2x + 2x sin2x")

# ---------- 05 ----------
L5 = lambda f: diff(f, x, 2) - 2*diff(f, x) + f
g5 = exp(x)/(1 + x**2)
Y1, Y2 = exp(x), x*exp(x)
W5 = simplify(Y1*diff(Y2, x) - diff(Y1, x)*Y2)
assert simplify(W5 - exp(2*x)) == 0
assert simplify(-Y2*g5/W5 + x/(1+x**2)) == 0 and simplify(Y1*g5/W5 - 1/(1+x**2)) == 0
hh = x*atan(x) - log(1 + x**2)/2
assert simplify(diff(hh, x) - atan(x)) == 0
yp5 = exp(x)*hh
assert simplify(L5(yp5) - g5) == 0
y5 = exp(x)*(1 - x + x*atan(x) - log(1 + x**2)/2)
assert simplify(L5(y5) - g5) == 0
assert y5.subs(x, 0) == 1 and simplify(diff(y5, x).subs(x, 0)) == 0
ok('05', "y = e^x(1 - x + x arctan x - ln(1+x^2)/2)")

# ---------- 06 ----------
gf = Function('g')
yp6 = Integral(sin(x - s)*gf(s), (s, 0, x))
assert simplify(diff(yp6, x, 2) + yp6 - gf(x)) == 0
assert yp6.subs(x, 0).doit() == 0
assert simplify(diff(yp6, x).doit().subs(x, 0)) == 0
assert simplify(cos(s)*sin(x) - cos(x)*sin(s) - sin(x - s)) == 0
assert simplify(integrate(sin(x - s), (s, 0, x)) - (1 - cos(x))) == 0
# formula general con conjunto fundamental arbitrario de y''+y=0 (y1=cos+sin, y2=2cos-sin)
z1, z2 = cos(x) + sin(x), 2*cos(x) - sin(x)
Wz = simplify(z1*diff(z2, x) - diff(z1, x)*z2)
ker = simplify((z1.subs(x, s)*z2 - z1*z2.subs(x, s))/Wz)
assert simplify(ker - sin(x - s)) == 0
# formula general con coeficientes variables: y'' - (2/x)y' - (4/x^2)y = g, y1=x^4, y2=1/x, x0=1, g=x
sp = symbols('s', positive=True); xq = symbols('x', positive=True)
w1, w2 = xq**4, 1/xq
Wq = simplify(w1*diff(w2, xq) - diff(w1, xq)*w2)
ypq = integrate(simplify((w1.subs(xq, sp)*w2 - w1*w2.subs(xq, sp))/Wq.subs(xq, sp))*sp, (sp, 1, xq))
assert simplify(diff(ypq, xq, 2) - 2/xq*diff(ypq, xq) - 4/xq**2*ypq - xq) == 0
assert simplify(ypq.subs(xq, 1)) == 0 and simplify(diff(ypq, xq).subs(xq, 1)) == 0
ok('06', "formula integral resuelve y''+y=g con datos cero; nucleo sin(x-s) independiente del conjunto fundamental")

# ---------- 07 ----------
xp = symbols('x', positive=True)
k = symbols('k')
assert solve(k*(k-1) - 2*k - 4, k) == [-1, 4]
assert solve(4*k*(k-1) + 8*k + 1, k) == [Rational(-1, 2)]
assert set(solve(k*(k-1) + 3*k + 5, k)) == {-1 - 2*S.ImaginaryUnit, -1 + 2*S.ImaginaryUnit}
E1 = lambda f: xp**2*diff(f, xp, 2) - 2*xp*diff(f, xp) - 4*f
E2 = lambda f: 4*xp**2*diff(f, xp, 2) + 8*xp*diff(f, xp) + f
E3 = lambda f: xp**2*diff(f, xp, 2) + 3*xp*diff(f, xp) + 5*f
assert simplify(E1(c1*xp**4 + c2/xp)) == 0
assert simplify(E2(xp**Rational(-1, 2)*(c1 + c2*log(xp)))) == 0
assert simplify(E3((c1*cos(2*log(xp)) + c2*sin(2*log(xp)))/xp)) == 0
yd = xp**4 + 4/xp
assert simplify(E1(yd)) == 0 and yd.subs(xp, 1) == 5 and diff(yd, xp).subs(xp, 1) == 0
assert solve(k**2 + 2*k + 5, k, domain=None) and not [r for r in solve(k**2 + 2*k + 5, k) if r.is_real]
ok('07', "raices 4,-1; -1/2 doble; -1±2i; PVI y = x^4 + 4/x; (e) falso")

# ---------- 08 ----------
Yf = Function('Y')
yx = Yf(log(xp))
assert simplify(xp*diff(yx, xp) - Yf(t).diff(t).subs(t, log(xp))) == 0
assert simplify(xp**2*diff(yx, xp, 2) - (Yf(t).diff(t, 2) - Yf(t).diff(t)).subs(t, log(xp))) == 0
Lt = lambda f: diff(f, t, 2) - 4*diff(f, t) + 4*f
st = coefs(Lt, t**2*(A*t + B)*exp(2*t), t*exp(2*t), [A, B], var=t)
assert st == {A: Rational(1, 6), B: 0}
E8 = lambda f: xp**2*diff(f, xp, 2) - 3*xp*diff(f, xp) + 4*f
yg = xp**2*(c1 + c2*log(xp) + log(xp)**3/6)
assert simplify(E8(yg) - xp**2*log(xp)) == 0
y8 = xp**2*(1 + log(xp) + log(xp)**3/6)
assert simplify(E8(y8) - xp**2*log(xp)) == 0 and y8.subs(xp, 1) == 1 and diff(y8, xp).subs(xp, 1) == 3
ok('08', "cambio x=e^t; Y''-4Y'+4Y=te^{2t}; y = x^2(1 + ln x + (ln x)^3/6)")

# ---------- 09 ----------
kk = solve(Eq(16, symbols('k')*Rational(1, 2)))[0]
assert kk == 32 and sqrt(kk/2) == 4
x9 = 5*cos(4*t) + 5*sqrt(3)*sin(4*t)
assert simplify(diff(x9, t, 2) + 16*x9) == 0 and x9.subs(t, 0) == 5 and diff(x9, t).subs(t, 0) == 20*sqrt(3)
assert sqrt(25 + 75) == 10
assert simplify(x9 - 10*sin(4*t + pi/6)) == 0
t0 = 5*pi/24
assert simplify(x9.subs(t, t0)) == 0 and simplify(diff(x9, t).subs(t, t0)) == -40
# no hay cero antes: 4t+pi/6 in (pi/6, pi) para t in (0, t0)
assert simplify(4*t0 + pi/6 - pi) == 0
ok('09', "k=32, w=4, A=10, T=pi/2, x=10 sin(4t+pi/6), t=5pi/24, v=-40")

# ---------- 10 ----------
eta = symbols('eta', positive=True)
assert solve(eta**2 - 20, eta) == [2*sqrt(5)]
def osc(e, sol):
    assert simplify(diff(sol, t, 2) + e*diff(sol, t) + 5*sol) == 0
    assert sol.subs(t, 0) == 0 and simplify(diff(sol, t).subs(t, 0)) == 4
osc(2, 2*exp(-t)*sin(2*t))
osc(2*sqrt(5), 4*t*exp(-sqrt(5)*t))
osc(6, exp(-t) - exp(-5*t))
xc = 4*t*exp(-sqrt(5)*t)
tc = solve(diff(xc, t), t)
assert tc == [sqrt(5)/5]
assert simplify(xc.subs(t, tc[0]) - 4/(sqrt(5)*E)) == 0
ok('10', "eta_c = 2sqrt5; 2e^{-t}sin2t, 4te^{-sqrt5 t} (max en 1/sqrt5), e^{-t}-e^{-5t}")

# ---------- 11 ----------
x3 = cos(3*t) - cos(5*t)
assert simplify(diff(x3, t, 2) + 25*x3 - 16*cos(3*t)) == 0 and x3.subs(t, 0) == 0 and diff(x3, t).subs(t, 0) == 0
assert simplify(expand_trig(x3 - 2*sin(t)*sin(4*t))) == 0
x5 = Rational(8, 5)*t*sin(5*t)
assert simplify(diff(x5, t, 2) + 25*x5 - 16*cos(5*t)) == 0 and x5.subs(t, 0) == 0 and diff(x5, t).subs(t, 0) == 0
assert simplify(diff(A*cos(5*t) + B*sin(5*t), t, 2) + 25*(A*cos(5*t) + B*sin(5*t))) == 0
lp = symbols('lambda', positive=True)
xl = 16/(25 - lp**2)*(cos(lp*t) - cos(5*t))
assert simplify(diff(xl, t, 2) + 25*xl - 16*cos(lp*t)) == 0 and xl.subs(t, 0) == 0 and diff(xl, t).subs(t, 0) == 0
assert simplify(limit(xl, lp, 5) - x5) == 0
ok('11', "cos3t-cos5t = 2 sin t sin 4t; (8/5) t sin 5t; limite lambda->5")

# ---------- 12 ----------
rho, w, F, l = symbols('rho omega F lambda', positive=True)
a_, b_ = symbols('a b')
xp12 = a_*cos(l*t) + b_*sin(l*t)
res = expand(diff(xp12, t, 2) + 2*rho*diff(xp12, t) + w**2*xp12 - F*cos(l*t))
eqs = [res.coeff(cos(l*t)), res.coeff(sin(l*t))]
s12 = solve(eqs, [a_, b_])
D2 = (w**2 - l**2)**2 + 4*rho**2*l**2
assert simplify(s12[a_] - F*(w**2 - l**2)/D2) == 0 and simplify(s12[b_] - 2*rho*l*F/D2) == 0
Dd = sqrt(D2)
Amp = F/Dd
assert simplify(Amp*(w**2 - l**2)/Dd - s12[a_]) == 0 and simplify(Amp*2*rho*l/Dd - s12[b_]) == 0
u = symbols('u', positive=True)
f = (w**2 - u)**2 + 4*rho**2*u
us = solve(diff(f, u), u)
assert len(us) == 1 and simplify(us[0] - (w**2 - 2*rho**2)) == 0
assert simplify(f.subs(u, us[0]) - 4*rho**2*(w**2 - rho**2)) == 0
assert simplify(diff(f, u) - 2*(u - w**2 + 2*rho**2)) == 0
# (c)
q = Rational(5, 2)*cos(sqrt(3)*t) + 5*sqrt(3)/2*sin(sqrt(3)*t)
assert simplify(diff(q, t, 2) + 2*diff(q, t) + 5*q - 20*cos(sqrt(3)*t)) == 0
assert simplify(q - 5*cos(sqrt(3)*t - pi/3)) == 0
assert simplify(diff(q, t) + 5*sqrt(3)*sin(sqrt(3)*t - pi/3)) == 0
subs = {rho: 1, w: sqrt(5), F: 20}
assert sqrt(w**2 - 2*rho**2).subs(subs) == sqrt(3)
assert simplify((F/(2*rho*sqrt(w**2 - rho**2))).subs(subs)) == 5
assert simplify(Dd.subs(subs).subs(l, sqrt(3))) == 4
ok('12', "estado estacionario, lambda* = sqrt(w^2-2rho^2), A max; RLC: lambda*=sqrt3, q_p=5cos(sqrt3 t - pi/3)")
