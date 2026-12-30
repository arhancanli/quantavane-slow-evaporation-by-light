# Exact checks (computer algebra, sympy) of formulas in the paper "Slow loss of mass of a black hole by light".
# Controls are wrong statements; they must fail. The proofs in the paper are by hand and do not use this program.
# Notation: L = l(l+1), m = m(u) an arbitrary function, F = x^2 - 2 m x^3, x = 1/rho, psi = psi(u, x).
import sys
import sympy as sp
bad = 0
D = sp.diff
half = sp.Rational(1, 2)
def ok(name, e, want=True):
    global bad
    good = (sp.simplify(sp.expand(e)) == 0) == want
    bad += (not good)
    print(('OK      ' if good else 'FAILED  ') + ('' if want else 'control, must not vanish: ') + name, flush=True)
def yes(name, cond):
    global bad
    bad += (not cond)
    print(('OK      ' if cond else 'FAILED  ') + name, flush=True)

u, v, x, th, ph, r = sp.symbols('u v x theta phi r', positive=True)
a, p, L, M = sp.symbols('a p L M', positive=True)
m = sp.Function('m')(u); F = x**2 - 2*m*x**3; f = 1 - 2*m*x
ps = sp.Function('psi')(u, x); p1, p2, p3 = D(ps, x), D(ps, x, 2), D(ps, x, 3)

print('--- Maxwell\'s equations and scalar fields, metric -C du dv + r^2 dOmega^2 with arbitrary C(u,v), r(u,v), l = 1')
C, R = sp.Function('C')(u, v), sp.Function('r')(u, v); ch = sp.Function('chi')(u, v)
X = [u, v, th, ph]; G = sp.Matrix([[0, -C/2, 0, 0], [-C/2, 0, 0, 0], [0, 0, R**2, 0], [0, 0, 0, R**2*sp.sin(th)**2]]); Gi = G.inv(); vol = C/2*R**2*sp.sin(th)
A = [0, 0, 0, sp.sin(th)*D(ch*sp.cos(th), th)]
Fd = sp.Matrix(4, 4, lambda i, j: D(A[j], X[i]) - D(A[i], X[j])); Fu = Gi*Fd*Gi.T
div = [sp.simplify(sum(D(vol*Fu[i, j], X[i]) for i in range(4))) for j in range(4)]
eq = D(ch, u, v) + 2*C/(4*R**2)*ch                                             # Box of ghat = g/r^2, up to a factor
yes('the components of the divergence along u, v, theta vanish', all(div[j] == 0 for j in range(3)))
q = sp.simplify(div[3]/eq)
yes('the last component is a function without derivatives of chi times the scalar equation', q != 0 and not q.has(ch))
q2 = sp.simplify(div[3]/(eq + C*D(R, u, v)/R*ch))
yes('control: with a potential r_uv/r in the scalar equation it is not', q2.has(ch))

print('--- the equation for one l on outgoing Vaidya metrics')
g2 = sp.Matrix([[-F, 1], [1, 0]]); gi = g2.inv(); Y = [u, x]
box = sum(D(gi[i, j]*D(ps, Y[j]), Y[i]) for i in range(2) for j in range(2))
ok('wave operator of the surface: no m\'(u) in it', box - (2*D(ps, u, x) + D(F*p1, x)))
pux = sp.expand((-D(F*p1, x) + L*ps)/2)                                          # psi_ux from the equation
def on_shell(e):                                                                # replace u-derivatives of x-derivatives of psi
    for j in (3, 2, 1, 0):
        e = e.subs(D(ps, u, *([x]*(j + 1))), D(pux, x, j) if j else pux)
    return e
pr = -x**2*p1; prr = lambda e: -x**2*D(e, x)                                     # derivative with respect to rho at fixed u
U = L*x**2
expr = 2*x**(-p)*pr*(-x**2)*pux + prr(x**(-p)*(U*ps**2 - f*pr**2)/2) + half*(p*x**(1 - p)*f - 2*m*x**(2 - p))*pr**2 + half*(2 - p)*L*x**(3 - p)*ps**2
ok('identity with weight rho^p', expr); ok('the same with 3 - p', expr + half*L*x**(3 - p)*ps**2, False)
ok('commuted equation', 2*D(pux, x) - (-F*p3 - 4*x*(1 - 3*m*x)*p2 + (L - 2 + 12*m*x)*p1))
ident = 2*x**a*p2*D(pux, x) + D(F*x**a*p2**2 - (L - 2 + 12*m*x)*x**a*p1**2, x)/2 + x**(1 + a)*((6 - a)/2 - (9 - a)*m*x)*p2**2 + half*(a*(L - 2)*x**(a - 1) + 12*m*(a + 1)*x**a)*p1**2
ok('commuted identity with weight x^a, right-hand side zero', ident); ok('the same with 14 for 12 (scalar field)', ident + m*x*x**a*p1**2, False)
ok('equation commuted twice', 2*D(pux, x, 2) - (-F*D(ps, x, 4) - (6*x - 18*m*x**2)*p3 + (L - 6 + 36*m*x)*p2 + 12*m*p1))
ok('identity commuted twice', 2*x**a*p3*D(pux, x, 2) + D(F*x**a*p3**2 - (L - 6 + 36*m*x)*x**a*p2**2, x)/2 + x**(1 + a)*((10 - a)/2 - (15 - a)*m*x)*p3**2
   + half*(a*(L - 6)*x**(a - 1) + 36*m*(a + 1)*x**a)*p2**2 - 12*m*x**a*p1*p3)
lam = lambda e: on_shell(D(e, u) + F*D(e, x)/2)
ok('transport of x psi_x', lam(x*p1) - (-(x/2)*(1 - 4*m*x)*x*p1 + (x/2)*L*ps))
ok('transport of x^2 psi_xx', lam(x**2*p2) - (-x*(1 - 4*m*x)*x**2*p2 + (x/2)*(L - 2 + 12*m*x)*x*p1))
n = lambda e: D(e, u) + F*D(e, x)/2
ok('outgoing rays: D(n psi) = -U psi/2', on_shell(prr(n(ps))) + U*ps/2)
ok('ingoing rays: n(D psi) = m x^2 D psi - U psi/2', on_shell(n(pr)) - m*x**2*pr + U*ps/2)

print('--- response to a change of the mass')
m1, m2 = sp.symbols('m1 m2'); S0 = x**3*p2 + 3*x**2*p1
ok('source S_0', -D((x**2 - 2*m1*x**3)*p1, x) + D((x**2 - 2*m2*x**3)*p1, x) - 2*(m1 - m2)*S0)
ok('d_x S_0', D(S0, x) - (x**3*p3 + 6*x**2*p2 + 6*x*p1))

print('--- multiplier in bounded regions, m = 1, z = 1/rho')
z = sp.Symbol('z', positive=True); ff = 1 - 2*z; dy = lambda h: ff*(-z**2)*D(h, z); F0 = 1 - 3*z
cub = 4 - 33*z + 96*z**2 - 90*z**3
bulk = lambda V: -(F0*dy(V) + dy(dy(dy(F0)))/2)/ff/z**3
ok('light', bulk(ff*L*z**2) - (2*(L - 2)*F0**2 + cub))
ok('scalar field', bulk(ff*(L*z**2 + 2*z**3)) - (2*(L - 2)*F0**2 + 4 - 27*z + 62*z**2 - 42*z**3))
ok('light with the cubic of the scalar field', bulk(ff*L*z**2) - (2*(L - 2)*F0**2 + 4 - 27*z + 62*z**2 - 42*z**3), False)
Pz = sp.Poly(cub - sp.Rational(1, 10), z); end = sp.Rational(10, 19)
yes('the cubic is larger than 1/10 for 0 <= z <= 1/1.9', Pz.count_roots(0, end) == 0 and Pz.eval(0) > 0)
yes('its value at the end is 706/6859', cub.subs(z, end) == sp.Rational(706, 6859))
b, c = sp.symbols('b c'); ok('star: 2 a^2 - 6 a b + 6 b^2 as sums of squares', 2*(2*b**2 - 6*b*c + 6*c**2) - (6*(c - b/2)**2 + b**2/2 + 2*(b - 3*c/2)**2 + 3*c**2/2))

print('--- flat space: the terms that are singular for all angles cancel')
w, t1, t2, r1, r2, u1, u2, v1, v2 = sp.symbols('w t1 t2 r1 r2 u1 u2 v1 v2'); Z = sp.Symbol('Z')
Q0 = (sp.log(Z + 1) - sp.log(Z - 1))/2; g1 = sp.log(Z - w) + w*Q0 - (sp.log(Z - 1) + sp.log(Z + 1))/2      # (1 - w^2) h'(w)
ok('equation for h', D(g1, w) + 1/(Z - w) - Q0)
yes('h is regular at w = 1 and w = -1', all(sp.simplify(sp.expand_log(g1.subs(w, s_), force=True).subs(sp.log(Z + 1), 0*Z + sp.Symbol('lp')).subs(sp.log(Z - 1), sp.Symbol('lm'))) == 0 for s_ in (1, -1)))
ok('sum of the polarisations, (u,u\')', -D(g1, w) + g1/(1 + w) - ((sp.log(Z - w) - sp.log(Z + 1))/(1 + w) + 1/(Z - w)))
ok('sum of the polarisations, (u,v\')', D(g1, w) + g1/(1 - w) - ((sp.log(Z - w) - sp.log(Z - 1))/(1 - w) - 1/(Z - w)))
zz = (r1**2 + r2**2 - (t1 - t2)**2)/(2*r1*r2); uv = {t1: (u1 + v1)/2, r1: (v1 - u1)/2, t2: (u2 + v2)/2, r2: (v2 - u2)/2}; zz = zz.subs(uv)
ok('d_u d_u\' ln(z + 1) = 0', sp.cancel(sp.together(D(sp.log(zz + 1), u1, u2)))); ok('d_u d_v\' ln(z - 1) = 0', sp.cancel(sp.together(D(sp.log(zz - 1), u1, v2))))
ok('d_u d_u\' ln(z - 1)', sp.cancel(sp.together(D(sp.log(zz - 1), u1, u2))), False)

print('--- far from the hole, A = T(D,D), B = T(D,n), P the sphere part')
A_, B_ = sp.Function('A')(r), sp.Function('B')(r); fr = 1 - 2*M/r; tr = sp.Function('tr')(r)
P_ = (D(fr*r**2*A_, r)/2 - D(r**2*B_, r) + r**2*D(fr, r)*A_/2)/(2*r)
Bp = sp.solve(sp.Eq(2*P_ - 2*B_, tr), D(B_, r))[0]
ok('(rho^4 B)\' from conservation and trace', D(r**4*B_, r).subs(D(B_, r), Bp) - (r**2/(2*fr)*D(fr**2*r**2*A_, r) - r**3*tr))
a5 = sp.Symbol('a5'); y = r**2/(2*fr)*D(fr**2*r**2*a5/r**5, r)
yes('coefficient of rho^-5 in B is 3/2 of that in A', sp.limit(r**2*y, r, sp.oo) == -sp.Rational(3, 2)*a5)
a0 = 1/(160*sp.pi**2); yes('numbers -1/(10 pi^2), -3/(20 pi^2), and k_5 = -1728', -16*a0 == -1/(10*sp.pi**2) and -24*a0 == -3/(20*sp.pi**2) and sp.simplify(-24*a0/32*368640*sp.pi**2) == -1728)
yes('light: 18 - 31 = -13 on metrics with R_ab = 0', sp.Rational(18 - 31, 2880)*48 == -sp.Rational(13, 60))

print('--- lower bound for the luminosity: five intervals, 30 digits')
E_ = lambda al, be: (al/sp.cosh(1/(2*al))**2/(sp.exp(8*sp.pi*be) - 1)).evalf(30)
pts = [sp.Rational(k, 20) for k in range(3, 9)]; vals = [E_(pts[k], pts[k + 1]) for k in range(5)]
print('        integrand at least', ', '.join('%.3fe-6' % float(t*10**6) for t in vals)); tot = (3/sp.pi*sp.Rational(1, 20)*sum(vals)).evalf(20)
print('        lambda_1 >= %.4fe-6' % float(tot*10**6))
yes('the five numbers of the paper', all(t*10**6 >= b_ for t, b_ in zip(vals, (5.0, 9.9, 9.3, 6.0, 3.0)))); yes('lambda_1 >= 1.5e-6', tot > sp.Rational(15, 10**7))
print('RESULT ALL CHECKS PASSED' if bad == 0 else 'RESULT %d CHECKS DID NOT PASS' % bad)
sys.exit(1 if bad else 0)
