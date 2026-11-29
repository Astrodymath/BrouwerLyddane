"""sy_lib.py -- common definitions of the sympy derivation (the mirror of maple/BL_lib.mpl).

Conventions (as in the Maple worksheets): mu = Re = 1 (lengths in Earth radii). Delaunay variables l, g, h, L, G, H
with L = sqrt(a), G = L*eta, H = G*c, eta = sqrt(1 - e^2), c = cos(i). Hamiltonian H = -1/(2 L^2) + V with the zonal
potential V = sum_n Jn / r^(n+1) * P_n(sin(latitude)), sin(latitude) = sin(i) sin(f + g). f is the true anomaly,
a function of (l, e): df/dl = rho^2/eta^3, df/de at fixed l = sin f (2 + e cos f)/eta^2, rho = 1 + e cos f.
Nothing here comes from a paper except the definition of the problem.

Here eta and sin(i) are sympy expressions sqrt(1 - e^2), sqrt(1 - c^2) (the Maple worksheets keep them as symbols and
use the chain rule; the results are compared numerically between the two systems, see BL_reference_values.mpl).
"""
import sympy as sp

a, e, c, f, g = sp.symbols('a e c f g', positive=True)
J2, J3, J4, J5 = sp.symbols('J2 J3 J4 J5')
lsym = sp.Symbol('l')
C, S = sp.symbols('C S')

eta = sp.sqrt(1 - e**2)
s = sp.sqrt(1 - c**2)
rho = 1 + e*sp.cos(f)
L = sp.sqrt(a)
n = a**sp.Rational(-3, 2)
G = L*eta
f_l = rho**2/eta**3
f_e = sp.sin(f)*(2 + e*sp.cos(f))/eta**2


def dl(X):
    """d/dl at fixed L, G, H, g for X(a, e, c, f, g) (no explicit l)."""
    return sp.diff(X, f)*f_l


def de_(X):
    """d/de at fixed l and c."""
    return sp.diff(X, e) + sp.diff(X, f)*f_e


def dL(X):
    """d/dL at fixed G, H, l, g (a = L^2 and e change)."""
    return sp.diff(X, a)*2*L + de_(X)*eta**2/(e*L)


def dG(X):
    """d/dG at fixed L, H, l, g (e and c change)."""
    return de_(X)*(-eta/(e*L)) + sp.diff(X, c)*(-c/G)


def dH(X):
    """d/dH at fixed L, G, l, g (c changes)."""
    return sp.diff(X, c)/G


def dg(X):
    return sp.diff(X, g)


r = a*eta**2/rho
sphi = s*sp.sin(f + g)


def V(nn, Jn):
    """Zonal term of degree nn: Jn / r^(nn+1) * P_nn(sin(latitude))."""
    return Jn/r**(nn + 1)*sp.legendre(nn, sphi)


def avg(X):
    """<X>_l = (1/2 pi) int X dl = (1/2 pi) int X eta^3/rho^2 df, for X a trigonometric polynomial in f times
    powers of rho (the mirror of AvgL in BL_lib.mpl): cos f -> C, sin f -> S, odd powers of S average to zero,
    S^2 -> 1 - C^2, C = (R - 1)/e with R = rho, and (1/2 pi) int rho^p df is tabulated."""
    Y = sp.expand(sp.expand_trig(sp.expand(X*eta**3/rho**2)))
    Y = Y.subs({sp.cos(f): C, sp.sin(f): S})
    Y = sp.cancel(sp.together(Y))
    num, den = sp.fraction(Y)
    num = sp.expand(num)
    P = sp.Poly(num, S)
    tot = 0
    for (k,), co in P.terms():
        if k % 2:
            continue
        tot += co*(1 - C**2)**(k//2)
    tot = sp.expand(tot)
    q = sp.cancel(tot/den)
    qn, qd = sp.fraction(q)
    k = sp.degree(qd, C)
    cst = sp.cancel(qd/(1 + e*C)**k)
    assert not cst.has(C), qd
    R = sp.Symbol('R')
    qr = sp.Poly(sp.expand(qn.subs(C, (R - 1)/e)), R)
    Jk = {0: 1, 1: 1/eta, 2: 1/eta**3}
    out = 0
    for (j,), co in qr.terms():
        p = j - k
        if p >= 0:
            out += co*sum(sp.binomial(p, m)*e**m*(sp.binomial(m, m//2)/2**m if m % 2 == 0 else 0)
                          for m in range(p + 1))
        else:
            out += co*Jk[-p]
    return sp.simplify(out/cst)


# ---- self-check tools (printed PASS/FAIL lines, as in the Maple worksheets) ----
NPASS = [0]
NFAIL = [0]


def check(label, ok, detail=''):
    if ok:
        NPASS[0] += 1
        print('PASS  %-58s %s' % (label, detail), flush=True)
    else:
        NFAIL[0] += 1
        print('FAIL  %-58s %s' % (label, detail), flush=True)


def summary(name):
    print('%s: %d PASS, %d FAIL' % (name, NPASS[0], NFAIL[0]), flush=True)
    if NFAIL[0]:
        raise SystemExit(1)


TEST_POINTS = [dict(a=sp.Rational(13, 7), e=sp.Rational(2, 7), c=sp.Rational(3, 11), f=sp.Rational(5, 9),
                    g=sp.Rational(7, 5), l=sp.Rational(1, 3)),
               dict(a=3, e=sp.Rational(3, 5), c=sp.Rational(-5, 8), f=-2, g=sp.Rational(1, 4), l=2),
               dict(a=sp.Rational(21, 10), e=sp.Rational(1, 20), c=sp.Rational(9, 10), f=3, g=-1,
                    l=-sp.Rational(1, 2))]
J_VALUES = dict(J2=sp.Rational(1, 1000), J3=sp.Rational(-2, 10**6), J4=sp.Rational(-3, 2*10**6),
                J5=sp.Rational(-2, 10**7))


def is_zero_num(X, digits=50, tol=sp.Float('1e-40')):
    """Numerical zero test at the three rational test points, 50 digits (used after a symbolic simplification
    that did not reach 0 syntactically)."""
    syms = {x.name: x for x in X.free_symbols}
    worst = 0
    for p in TEST_POINTS:
        sub = {syms[k]: v for k, v in list(p.items()) + list(J_VALUES.items()) if k in syms}
        val = sp.N(X.subs(sub), digits)
        worst = max(worst, abs(val))
    return worst < tol, worst


def canonical_zero(X):
    """Exact zero test for an expression rational in a, e, c, sqrt(1-e^2), sqrt(1-c^2) and polynomial in the
    sines and cosines of f, g (and their integer combinations): expand the trigonometric functions, replace
    cos f, sin f, cos g, sin g by symbols, the square roots by symbols, take the numerator, and reduce it modulo
    sin^2 = 1 - cos^2 (f and g), eta^2 = 1 - e^2, sI^2 = 1 - c^2. Zero after the reduction = identically zero."""
    Cf, Sf, Cg, Sg_, Et, Si = sp.symbols('Cf Sf Cg Sg_ Et Si')
    Y = sp.expand_trig(sp.expand(X))
    Y = Y.subs({sp.cos(f): Cf, sp.sin(f): Sf, sp.cos(g): Cg, sp.sin(g): Sg_})
    Y = Y.subs({sp.sqrt(1 - e**2): Et, sp.sqrt(1 - c**2): Si})
    if Y.has(sp.sin) or Y.has(sp.cos):          # a trigonometric argument that is not f or g alone
        return False
    num = sp.expand(sp.numer(sp.together(Y)))
    for x, x2 in ((Sf, 1 - Cf**2), (Sg_, 1 - Cg**2), (Et, 1 - e**2), (Si, 1 - c**2)):
        P = sp.Poly(num, x)
        num = sp.expand(sum(co*x2**(k//2)*x**(k % 2) for (k,), co in P.terms()))
    return num == 0


# ---- conditioning: cancel the factors eta^2 = 1 - e^2 hidden in a numerator (sy_4, sy_5) ----
ETA_S, SI_S, BETA_S = sp.symbols('eta sI beta', positive=True)   # symbols for eta, sin i, beta = 1/(1 + eta)
ONE_E2 = sp.Poly(1 - e**2, e)


def _cancel_groups(N, K, name):
    """step 3 of cancel_eta on the numerator N (reduced in eta) over eta^K: returns (out, Ks, finals)"""
    E_ = ETA_S
    groups = {}
    for t in sp.Add.make_args(sp.expand(N)):
        rest, ep = t.as_independent(e, E_, as_Add=False)
        co, mono = rest.as_coeff_Mul()
        groups[mono] = groups.get(mono, 0) + co*ep
    out = []
    Ks = []
    finals = []                                    # (K_m, mono_m, P_m) after the cancellation
    for mono in sorted(groups, key=sp.default_sort_key):
        pe = sp.expand(groups[mono])
        P, Q = pe.coeff(E_, 0), pe.coeff(E_, 1)
        assert sp.expand(pe - P - E_*Q) == 0, (name, 'numerator not reduced in eta')
        if P == 0 and Q == 0:
            continue
        k = K
        while k > 0 and sp.rem(sp.Poly(P, e), ONE_E2).is_zero:
            P, Q = Q, sp.expand(sp.quo(sp.Poly(P, e), ONE_E2).as_expr())
            k -= 1
        Ks.append(k)
        finals.append((k, mono, P))
        out.append(mono*sp.expand(P + E_*Q)/E_**k)
    return out, Ks, finals


def _lead(finals, Kmax):
    """coefficient of eta^-Kmax at e = 1 (beta = 1 there)"""
    return sp.Add(*[mono*P.subs(e, 1) for k, mono, P in finals if k == Kmax]).subs(BETA_S, 1)


def common_beta(N):
    """N = sum_m mono_m beta^j_m (P_m + eta Q_m)  ->  (Nt, b) with N = beta^b Nt, b = max_m j_m: every beta^j is written
    as beta^b (1 + eta)^(b - j) (exact, since beta (1 + eta) = 1), and Nt is reduced in eta again."""
    terms = sp.Add.make_args(sp.expand(N))
    b = max(t.as_powers_dict().get(BETA_S, 0) for t in terms)
    Nt = sp.expand(sp.Add(*[(t/BETA_S**t.as_powers_dict().get(BETA_S, 0))*(1 + ETA_S)**(b - t.as_powers_dict().get(BETA_S, 0))
                            for t in terms]))
    Nt = sp.expand(sp.rem(sp.Poly(Nt, ETA_S), sp.Poly(ETA_S**2 - (1 - e**2), ETA_S)).as_expr())
    return Nt, b


def cancel_eta(N, D, name):
    """Cancel the factors eta^2 = 1 - e^2 hidden in the numerator N against the denominator D (exact), group by group.
    N must be reduced in eta (every coefficient P + eta Q, P and Q polynomials in e; eta = the symbol ETA_S). A factor
    eta^2 then appears only as (1 - e^2)^j expanded in powers of e, and such a polynomial loses up to
    ((1 + e^2)/(1 - e^2))^j in relative precision in floating point (about 1e8 for j = 8 at e = 0.9), although the
    function itself is harmless; an expanded factor (1 - e^2)^j in D does the same.
    1. Every factor (1 - e^2) of D is written as eta^2, so that D = D0 eta^K.
    2. N is split into groups: N = sum_m mono_m (P_m + eta Q_m), mono_m a monomial in all symbols and functions
       other than e and eta (J's, c, sI, beta, T, cos/sin of the angles, ...).
    3. In each group, while K_m > 0 and (1 - e^2) divides P_m: N_m/eta = Q_m + eta P_m/(1 - e^2), i.e.
       (P_m, Q_m) -> (Q_m, P_m/(1 - e^2)), K_m -> K_m - 1 (K_m starts at K). In Q[e, eta]/(eta^2 + e^2 - 1), eta divides
       P + eta Q exactly when 1 - e^2 divides P, so every K_m is the smallest possible one.
    Result: sum_m mono_m (P_m + eta Q_m)/eta^K_m / D0. Returns (expression, Kmax, lead_ok) with Kmax = max_m K_m.
    Each K_m is minimal by construction (the loop stops only when 1 - e^2 no longer divides P_m), but that alone does
    not make Kmax a property of the function: the groups are not algebraically independent (beta = 1/(1 + eta),
    cos^2 + sin^2 = 1, sI^2 = 1 - c^2). lead_ok is the real test: the coefficient of eta^-Kmax at e = 1,
    sum over the groups with K_m = Kmax of mono_m P_m(e = 1) (beta = 1 there), does not vanish (checked numerically
    at three points, see lead_nonzero). Then eta^Kmax f has a nonzero limit as e -> 1, and no form of f with a
    lower power of eta exists: the cancellation is complete.
    4. (rc5) If the coefficient vanishes, the groups cancel across their powers of beta (the three dz functions in rc4,
       which kept one power of eta more than their pole order). The numerator is then written with one common power
       of beta (common_beta: beta^j = beta^b (1 + eta)^(b - j)), and step 3 is repeated on it; the result is
       beta^b sum_m mono_m (P_m + eta Q_m)/eta^K_m / D0, and lead_ok is tested again on it."""
    E_ = ETA_S
    j = 0
    while sp.rem(sp.Poly(D, e), ONE_E2).is_zero:
        D = sp.quo(sp.Poly(D, e), ONE_E2).as_expr()
        j += 1
    D = sp.factor(D)*E_**(2*j)
    K = sp.degree(D, E_)
    D0 = sp.cancel(D/E_**K)
    assert not D0.has(E_), (name, 'denominator not of the form D0*eta^K', D)
    out, Ks, finals = _cancel_groups(N, K, name)
    Kmax = max(Ks)
    lead_ok = Kmax == 0 or lead_nonzero(_lead(finals, Kmax))
    print('      %-8s %d factor(s) 1 - e^2 written as eta^2; eta^%d -> eta^%d (%d groups, eta^%d .. eta^%d)'
          % (name, j, K, Kmax, len(Ks), min(Ks), Kmax), flush=True)
    if lead_ok:
        return sp.Add(*out)/D0, Kmax, lead_ok
    Nt, b = common_beta(N)
    out, Ks, finals = _cancel_groups(Nt, K, name)
    Kmax2 = max(Ks)
    lead_ok = Kmax2 == 0 or lead_nonzero(_lead(finals, Kmax2))
    print('      %-8s coefficient of eta^-%d at e = 1 zero: common power beta^%d; eta^%d -> eta^%d (%d groups, eta^%d .. eta^%d)'
          % (name, Kmax, b, K, Kmax2, len(Ks), min(Ks), Kmax2), flush=True)
    return BETA_S**b*sp.Add(*out)/D0, Kmax2, lead_ok


LEAD_POINTS = [dict(a=sp.Rational(13, 7), c=sp.Rational(3, 11), f=sp.Rational(5, 9), g=sp.Rational(7, 5), l=sp.Rational(1, 3)),
               dict(a=3, c=sp.Rational(-5, 8), f=-2, g=sp.Rational(1, 4), l=2),
               dict(a=sp.Rational(21, 10), c=sp.Rational(9, 10), f=3, g=-1, l=sp.Rational(-1, 2))]
LEAD_J = dict(J2=sp.Rational(1, 1000), J3=sp.Rational(-2, 10**6), J4=sp.Rational(-3, 2*10**6), J5=sp.Rational(-2, 10**7))


def pole_order(X):
    """Order of the pole of X at e -> 1, measured numerically: X eta^q tends to a nonzero limit for q = the order.
    X is evaluated on the curve e = sqrt(1 - eta^2), beta = 1/(1 + eta), at eta = 1e-6 and 1e-8 (80 digits) and the
    first point of LEAD_POINTS; the order is the slope of log|X| against -log(eta). Independent of the form of X."""
    import mpmath as mp
    names = {s_.name: s_ for s_ in X.free_symbols}
    pt = LEAD_POINTS[0]
    cv = pt['c']
    base = dict(pt, sI=sp.sqrt(1 - cv**2), T=1/(1 - 5*cv**2), Tc=1/(1 - 5*cv**2), Tcp=10*cv/(1 - 5*cv**2)**2,
                phi=pt['f'] - pt['l'], **LEAD_J)
    keys = sorted(names)
    F = sp.lambdify([names[k] for k in keys], X, 'mpmath')
    with mp.workdps(80):
        logs = []
        for q in (6, 8):
            et = mp.mpf(10)**(-q)
            v = dict({k: mp.mpf(str(sp.N(x, 90))) for k, x in base.items()}, e=mp.sqrt(1 - et**2), eta=et,
                     beta=1/(1 + et))
            logs.append(mp.log10(abs(F(*[v[k] for k in keys]))))
        return float((logs[1] - logs[0])/2)


def lead_nonzero(X):
    """X (free of e, eta, beta) is not identically zero: |X| > 1e-30 at one of three points (50 digits), with
    sI = sqrt(1 - c^2), T = Tc = 1/(1 - 5c^2), Tcp = dT/dc, phi = f - l (the points of the Maple BL_assert)"""
    if X == 0:
        return False
    names = {s_.name: s_ for s_ in X.free_symbols}
    assert not ({'e', 'eta', 'beta'} & set(names)), names
    for pt in LEAD_POINTS:
        cv = pt['c']
        val = dict(pt, sI=sp.sqrt(1 - cv**2), T=1/(1 - 5*cv**2), Tc=1/(1 - 5*cv**2), Tcp=10*cv/(1 - 5*cv**2)**2,
                   phi=pt['f'] - pt['l'], **LEAD_J)
        sub = {names[k]: v for k, v in val.items() if k in names}
        assert set(names) <= set(val), (set(names) - set(val))
        if abs(sp.N(X.subs(sub), 50)) > sp.Float('1e-30'):
            return True
    return False


# ---- exact identity test by rational arithmetic (sy_4): no rounding, no symbolic reduction ----
EXACT_Q = 2**40          # every coordinate is drawn from a set of 2^40 rationals
EXACT_NPTS = 6


def exact_points(seed=20261125, n=EXACT_NPTS):
    """n random rational points of the rational parametrization of the problem:
         e = 2t/(1 + t^2), eta = (1 - t^2)/(1 + t^2) (0 < t < 1, so eta = +sqrt(1 - e^2)), beta = 1/(1 + eta),
         c = (1 - u^2)/(1 + u^2), sI = 2u/(1 + u^2) (0 < u < 1, so sI = +sqrt(1 - c^2)), T = Tc = 1/(1 - 5c^2),
         Tcp = dTc/dc, a = s^2 (1 < s < 4, so sqrt(a) = s), cos f, sin f and cos g, sin g from the same
         parametrization of the circle, J2 > 0, J3, J4, J5 of random sign,
       and independent random rationals for the angles where they appear outside a sine or cosine (f, l, and
       phi = f - l): a function polynomial in f is identically zero exactly when it is zero with f outside the
       trigonometric functions replaced by an independent variable, because f is transcendental over the
       functions of cos f and sin f. At such a point every square root in Brouwer's forms is the root of a
       rational square, so the value of every form is an exact rational number."""
    import random
    rng = random.Random(seed)

    def r01():
        return sp.Rational(rng.randrange(1, EXACT_Q), EXACT_Q)
    pts = []
    for _ in range(n):
        t, u, wf, wg, s_ = r01(), r01(), r01(), r01(), 1 + 3*r01()
        et = (1 - t**2)/(1 + t**2)
        cv = (1 - u**2)/(1 + u**2)
        F, Lr = 6*r01() - 3, 6*r01() - 3
        val = dict(a=s_**2, L=s_, e=2*t/(1 + t**2), eta=et, beta=1/(1 + et), c=cv, sI=2*u/(1 + u**2),
                   T=1/(1 - 5*cv**2), Tc=1/(1 - 5*cv**2), Tcp=10*cv/(1 - 5*cv**2)**2, f=F, l=Lr, phi=F - Lr,
                   J2=r01(), J3=r01()*rng.choice((-1, 1)), J4=r01()*rng.choice((-1, 1)), J5=r01()*rng.choice((-1, 1)))
        trig = ((1 - wf**2)/(1 + wf**2), 2*wf/(1 + wf**2), (1 - wg**2)/(1 + wg**2), 2*wg/(1 + wg**2))
        pts.append((val, trig))
    return pts


EXACT_PTS = exact_points()


def exact_value(X, pt):
    """Exact rational value of X at the point pt of exact_points: every cos(p f + q g), sin(p f + q g) (p, q
    integers) is replaced by the real or imaginary part of (cos f + i sin f)^p (cos g + i sin g)^q, then every
    symbol by its rational value."""
    val, (cf, sf, cg, sg) = pt
    rep = {}
    for at in X.atoms(sp.cos, sp.sin):
        A = sp.expand(at.args[0])
        p_, q_ = A.coeff(f), A.coeff(g)
        assert p_.is_Integer and q_.is_Integer and sp.expand(A - p_*f - q_*g) == 0, ('angle not p f + q g', at)
        z = sp.expand((cf + sp.I*sf)**int(p_)*(cg + sp.I*sg)**int(q_))
        rep[at] = sp.re(z) if at.func == sp.cos else sp.im(z)
    Y = X.xreplace(rep)
    names = {s_.name: s_ for s_ in Y.free_symbols}
    assert set(names) <= set(val), ('no value for', set(names) - set(val))
    Y = Y.xreplace({names[k]: val[k] for k in names})
    assert Y.is_Rational, ('not an exact rational number', str(Y)[:200])
    return Y


def exact_equal(X, Y):
    """X and Y are the same function: their exact rational values agree at the EXACT_NPTS points of exact_points.
    After clearing denominators X - Y is a polynomial of some degree d in the parameters; if it were not zero, the
    chance that it vanishes at one point is at most d/2^40 (Schwartz-Zippel), at all six at most (d/2^40)^6, below
    1e-36 for any d below 10^6. Exact: no rounding, and no symbolic reduction (which needs more than 14 GB of
    memory for LP_dz)."""
    return all(exact_value(X, pt) == exact_value(Y, pt) for pt in EXACT_PTS)
