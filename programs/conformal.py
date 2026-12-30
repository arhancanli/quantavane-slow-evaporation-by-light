# Exact test of the lemma of Section 7 in the paper "Slow loss of mass of a black hole by light": the change of the stress tensor of light
# under a conformal change of an arbitrary metric. Standard library only; about one minute.
# A random metric in four dimensions and a random function w are given as power series at one point, with coefficients modulo
# the prime 2^61 - 1. The derivatives of the curvature at this point are then computed exactly modulo the prime.
# An identity that fails would pass such a test only with a negligible probability. Controls are wrong statements; they must fail.
# The proof in the paper is by hand and does not use this program. Usage: python3 conformal.py [seed]
import itertools, random, sys
p = (1 << 61) - 1
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
inv = lambda a: pow(a % p, p - 2, p)
N = 5; R4 = range(4)
MON = [e for e in itertools.product(range(N + 1), repeat=4) if sum(e) <= N]

class S:                                                            # power series in four variables, known up to the order o
    __slots__ = ('c', 'o')
    def __init__(s, c, o): s.c = {k: v % p for k, v in c.items() if v % p and sum(k) <= o}; s.o = o
    def __add__(a, b):
        c = dict(a.c)
        for k, v in b.c.items(): c[k] = c.get(k, 0) + v
        return S(c, min(a.o, b.o))
    def sc(a, t): return S({k: v*t for k, v in a.c.items()}, a.o)
    def __sub__(a, b): return a + b.sc(-1)
    def __mul__(a, b):
        o = min(a.o, b.o); c = {}
        for k, v in a.c.items():
            sk = sum(k)
            if sk > o: continue
            for l, w in b.c.items():
                if sk + sum(l) <= o:
                    m = (k[0] + l[0], k[1] + l[1], k[2] + l[2], k[3] + l[3]); c[m] = (c.get(m, 0) + v*w) % p
        return S(c, o)
    def d(a, i):
        c = {}
        for k, v in a.c.items():
            if k[i]: q = list(k); q[i] -= 1; c[tuple(q)] = v*k[i]
        return S(c, a.o - 1)
    def z(a): return a.c.get((0, 0, 0, 0), 0)                       # value at the point

O0 = (0, 0, 0, 0); zero = lambda o=N: S({}, o); one = lambda o=N: S({O0: 1}, o)
def rnd(const): return S({**{e: random.randrange(p) for e in MON if sum(e) > 0}, O0: const}, N)
def ssum(terms, o):
    r = zero(o)
    for t in terms: r = r + t
    return r
def recip(a):
    t = inv(a.z()); q = one(a.o) - a.sc(t); r = one(a.o); pw = one(a.o)
    for _ in range(a.o): pw = pw*q; r = r + pw
    return r.sc(t)
def inverse(g):
    A = [[g[i][j] for j in R4] + [one() if i == j else zero() for j in R4] for i in R4]
    for i in R4:
        q = recip(A[i][i]); A[i] = [t*q for t in A[i]]
        for k in R4:
            if k != i: f = A[k][i]; A[k] = [A[k][j] - f*A[i][j] for j in range(8)]
    return [r[4:] for r in A]

class Geo:                                                          # curvature of a metric g
    def __init__(s, g):
        s.g = g; s.gi = inverse(g); h = inv(2)
        dg = [[[g[a][b].d(c) for c in R4] for b in R4] for a in R4]
        low = [[[(dg[d][b][c] + dg[d][c][b] - dg[b][c][d]).sc(h) for c in R4] for b in R4] for d in R4]
        G = s.G = [[[ssum([s.gi[a][d]*low[d][b][c] for d in R4], 4) for c in R4] for b in R4] for a in R4]
        Ru = {}
        for a in R4:
            for b in R4:
                for c in R4:
                    for d in range(c + 1, 4):
                        t = G[a][d][b].d(c) - G[a][c][b].d(d) + ssum([G[a][c][e]*G[e][d][b] - G[a][d][e]*G[e][c][b] for e in R4], 3)
                        Ru[a, b, c, d] = t; Ru[a, b, d, c] = t.sc(-1)
                    Ru[a, b, c, c] = zero(3)
        s.Rm = {k: ssum([g[k[0]][e]*Ru[(e,) + k[1:]] for e in R4], 3) for k in itertools.product(R4, repeat=4)}
        s.Rc = [[ssum([Ru[a, b, a, d] for a in R4], 3) for d in R4] for b in R4]
        s.R = ssum([s.gi[a][b]*s.Rc[a][b] for a in R4 for b in R4], 3)
        P = [[(s.Rc[a][b] - (s.R*g[a][b]).sc(inv(6))).sc(h) for b in R4] for a in R4]
        s.C = {(a, b, c, d): s.Rm[a, b, c, d] - (g[a][c]*P[b][d] - g[a][d]*P[b][c] - g[b][c]*P[a][d] + g[b][d]*P[a][c]) for a, b, c, d in itertools.product(R4, repeat=4)}
        s.RcU = s.up2(s.Rc)
        s.Ric2 = ssum([s.RcU[a][b]*s.Rc[a][b] for a in R4 for b in R4], 3)
        s.C2 = s.sq(s.C); s.GB = s.sq(s.Rm) - s.Ric2.sc(4) + s.R*s.R                              # Weyl tensor squared, Gauss-Bonnet density
    def up2(s, T):
        M = [[ssum([s.gi[a][c]*T[c][b] for c in R4], 3) for b in R4] for a in R4]
        return [[ssum([M[a][c]*s.gi[c][b] for c in R4], 3) for b in R4] for a in R4]
    def sq(s, T):
        U = T
        for pos in range(4):
            U = {k: ssum([s.gi[k[pos]][e]*U[k[:pos] + (e,) + k[pos + 1:]] for e in R4], 1) for k in itertools.product(R4, repeat=4)}
        return ssum([U[k]*T[k] for k in T], 1)
    def cov(s, T, r):                                               # covariant derivative of a tensor with r lower indices; the new index is the last one
        out = {}
        for k in itertools.product(R4, repeat=r):
            for e in R4:
                t = T[k].d(e); o = t.o
                for pos in range(r):
                    for f in R4: t = t - s.G[f][e][k[pos]]*T[k[:pos] + (f,) + k[pos + 1:]]
                out[k + (e,)] = S(t.c, o)
        return out
    def tau(s, v):                                                  # nabla^c nabla^d (C_acbd v) + R^cd C_acbd v / 2
        X = {k: s.C[k]*v for k in s.C}; D = s.cov(X, 4)
        Y = {(a, c, b): ssum([s.gi[d][e]*D[a, c, b, d, e] for d in R4 for e in R4], 2) for a in R4 for b in R4 for c in R4}
        D = s.cov(Y, 3)
        return {(a, b): ssum([s.gi[c][e]*D[a, c, b, e] for c in R4 for e in R4], 1) + ssum([s.RcU[c][d]*X[a, c, b, d] for c in R4 for d in R4], 1).sc(inv(2)) for a in R4 for b in R4}
    def E(s):
        out = {}
        for a in R4:
            for b in R4:
                t = ssum([s.RcU[c][d]*s.C[a, c, b, d] for c in R4 for d in R4], 3).sc(4) + ssum([s.Rc[a][c]*s.gi[c][d]*s.Rc[d][b] for c in R4 for d in R4], 3).sc(2)
                out[a, b] = t - (s.R*s.Rc[a][b]).sc(4*inv(3)) - (s.Ric2 - (s.R*s.R).sc(inv(2)))*s.g[a][b]
        return out
    def tr(s, T): return ssum([s.gi[a][b]*T[a, b] for a in R4 for b in R4], 1).z()
    def div(s, T):
        D = s.cov(T, 2); return [ssum([s.gi[a][e]*D[a, b, e] for a in R4 for e in R4], 0).z() for b in R4]

bad = 0
def test(name, holds, want=True):
    global bad
    good = (holds == want); bad += (not good)
    print(('OK      ' if good else 'FAILED  ') + ('' if want else 'control, must not hold: ') + name, flush=True)

g = [[None]*4 for _ in R4]
for i in R4:
    for j in range(i, 4): g[i][j] = g[j][i] = rnd(random.randrange(p))
Om = rnd(1); q = Om - one(); w = one().sc(random.randrange(p)); pw = one()            # Om = e^w up to a constant factor; w = ln Om + a random constant
for k in range(1, N + 1): pw = pw*q; w = w + pw.sc(inv(k)*(1 if k % 2 else -1))
Gh = Geo(g); O2 = Om*Om; Gt = Geo([[g[a][b]*O2 for b in R4] for a in R4])
dw = [w.d(i).z() for i in R4]; T = Gh.tau(w); C2 = Gh.C2.z(); O4 = (O2*O2).z()
print('--- a random metric without symmetry, a random function w')
test('tau has no trace', Gh.tr(T) == 0)
test('tau is symmetric', all((T[a, b] - T[b, a]).z() == 0 for a in R4 for b in R4))
dT = Gh.div(T)
test('div tau[w] = -(1/8) C^2 dw', all((x + inv(8)*C2*y) % p == 0 for x, y in zip(dT, dw)))
test('div tau[w] = +(1/8) C^2 dw', all((x - inv(8)*C2*y) % p == 0 for x, y in zip(dT, dw)), False)
test('e^{4w} C^2 is invariant', (O4*Gt.C2.z() - C2) % p == 0)
Eh, Et = Gh.E(), Gt.E(); X = {k: O2*Et[k] - Eh[k] for k in Eh}
test('trace of E = Gauss-Bonnet density - C^2', (Gh.tr(Eh) - Gh.GB.z() + C2) % p == 0)
def change(a, b, A2, AG):                                           # S = -8 a tau[w] + b (e^{2w} E~ - E); the anomaly is A2 C^2 + AG GB
    Sx = {k: X[k].sc(b) - T[k].sc(8*a) for k in X}; new = O4*(A2*Gt.C2.z() + AG*Gt.GB.z()); old = A2*C2 + AG*Gh.GB.z()
    return (Gh.tr(Sx) - new + old) % p == 0, all((x - new*y) % p == 0 for x, y in zip(Gh.div(Sx), dw))
a, b = random.randrange(p), random.randrange(p); r = change(a, b, a, b)
test('trace of S for the anomaly a C^2 + b GB, random a, b', r[0]); test('divergence of S for this anomaly', r[1])
i2 = inv(2880); r = change(18*i2, -31*i2, 18*i2, -31*i2)
test('light, a_0 = 18, b_0 = -31 (over 2880 pi^2): trace', r[0]); test('light: divergence', r[1])
r = change(-13*i2, -31*i2, 18*i2, -31*i2)
test('light with -13 = 18 - 31 in place of a_0: divergence', r[1], False)
print('RESULT ALL CHECKS PASSED' if bad == 0 else 'RESULT %d CHECKS DID NOT PASS' % bad)
sys.exit(1 if bad else 0)
