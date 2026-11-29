"""sy_0_canonical.py -- the canonical tools and the Delaunay seed in the polar-nodal variables (Whittaker).
The mirror of maple/BL_0_canonical.mpl (same seed, same construction, same point, same five checks).

The Delaunay variables (l, g, h, L, G, H) are built from the polar-nodal variables Xi = (r, theta, nu, R, Theta, N)
exactly as in BL_0: p = Theta^2/mu, c = N/Theta, kappa = Theta^2/(mu r) - 1, sigma = Theta R/mu,
e = sqrt(kappa^2 + sigma^2), eta = sqrt(1 - e^2), f = atan2(sigma, kappa), E = atan2(eta sigma, e^2 + kappa),
g = theta - f, l = E - e sin E, L = mu/sqrt(2 mu/r - R^2 - Theta^2/r^2), G = Theta, h = nu, H = N.
The Poisson bracket is PB(a, b) = sum_i da/dXi_i db/dXi_(3+i) - da/dXi_(3+i) db/dXi_i.

Checks:
  1. {DEL, DEL} = JS (the Delaunay variables are canonical), exactly;
  2. the same at a point with 40 digits;
  3. the chain-rule operators of sy_lib.py (dl, dg, dL, dG, dH), which every other sy_*.py uses to differentiate,
     are the Poisson brackets with the Delaunay variables:
       dl F = {F, L},  dg F = {F, G},  dL F = {l, F},  dG F = {g, F},  dH F = {h, F},
     on the five independent symbols a, e, c, f, g of sy_lib (enough: the operators are derivations, so they agree on
     every expression in these symbols once they agree on the symbols themselves; sy_lib's dl, like its docstring
     says, is for expressions with no explicit l, and sy_1 adds the explicit l-derivative itself), exactly;
  4. the same at the point with 40 digits;
  5. a negative control: the same test sees a wrong df/de.
The operators are imported from sy_lib.py (not copied), so the test is of the code that the derivation runs.
sy_lib uses mu = 1 (a = L^2), so checks 3 to 5 take mu = 1; checks 1 and 2 keep mu symbolic, as BL_0 does.

How the exact checks are made (1 and 3). The brackets need only the gradients of the Delaunay variables. Every
gradient is rational in the polar-nodal variables and two square roots, the symbols Es = e and Ws, with
  Es^2 = kappa^2 + sigma^2,   Ws^2 = 2 mu r - R^2 r^2 - Theta^2,   so that  eta = Theta Ws/(mu r),  L = mu r/Ws,
(Es, Ws > 0 on the elliptic domain). The angles enter only through grad atan2(y, x) = (x grad y - y grad x)/(x^2 + y^2)
and sin E = eta sigma/(e (1 + kappa)) (cos E = (e^2 + kappa)/(e (1 + kappa))), both checked exactly below. A
residual is zero when the numerator of its rational form, reduced modulo the two relations, is the zero polynomial:
an exact test that does not depend on a simplifier. The 40-digit checks (2 and 4) use sympy's own atan2 and its own
differentiation instead, so they are independent of this construction.

Run:  python sy_0_canonical.py     (a few seconds; not called by run_all.py, because it writes no file)
Expected: sy_0: 7 PASS, 0 FAIL (the five checks of BL_0, and the two identities for E used by checks 1 and 3).
"""
import sympy as sp
from sy_lib import a, e, c, f, g, dl, dg, dL, dG, dH, check, summary

print('\n==== sy_0: canonical tools and the Delaunay seed (polar-nodal) ====', flush=True)

r, th, nu, R, Th, N, mu = sp.symbols('r theta nu R Theta N mu', positive=True)
Xi = [r, th, nu, R, Th, N]
nd = 3
PT = {r: sp.Rational(7, 5), th: sp.Rational(3, 7), nu: sp.Rational(2, 9), R: sp.Rational(1, 6),
      Th: sp.Rational(11, 10), N: sp.Rational(1, 3), mu: 1}            # e = 0.228, i = 72.4 deg (as in BL_0)
TOL40 = sp.Float('1e-30')


def PB(A, B):
    """Poisson bracket in the polar-nodal variables (BL_0, V. Martinusi's Poisson Brackets Processor)."""
    return sum(sp.diff(A, Xi[i])*sp.diff(B, Xi[nd + i]) - sp.diff(A, Xi[nd + i])*sp.diff(B, Xi[i]) for i in range(nd))


JS = sp.Matrix(sp.BlockMatrix([[sp.zeros(3), sp.eye(3)], [-sp.eye(3), sp.zeros(3)]]))


# ---------------- the exact construction: gradients rational in Xi, mu, Es, Ws ----------------
Es, Ws = sp.symbols('Es Ws', positive=True)


def seed(MU):
    """The classical elements and the gradients of the Delaunay variables, for mu = MU."""
    kap = Th**2/(MU*r) - 1
    sig = Th*R/MU
    E2 = kap**2 + sig**2                          # Es^2
    W2 = 2*MU*r - R**2*r**2 - Th**2               # Ws^2
    eta = Th*Ws/(MU*r)
    dEs = {x: (kap*sp.diff(kap, x) + sig*sp.diff(sig, x))/Es for x in Xi}
    dWs = {x: sp.diff(W2, x)/(2*Ws) for x in Xi}

    def D(F, x):                                  # total derivative: Es and Ws depend on Xi
        return sp.diff(F, x) + sp.diff(F, Es)*dEs[x] + sp.diff(F, Ws)*dWs[x]

    def grad(F):
        return [D(F, x) for x in Xi]

    def grad_atan2(y, x):
        gy, gx = grad(y), grad(x)
        return [(x*gy[k] - y*gx[k])/(x**2 + y**2) for k in range(6)]

    sinE = eta*sig/(Es*(1 + kap))
    cosE = (Es**2 + kap)/(Es*(1 + kap))
    gf = grad_atan2(sig, kap)
    gE = grad_atan2(eta*sig, Es**2 + kap)
    gl = [gE[k] - gs for k, gs in enumerate(grad(Es*sinE))]
    gg = [(1 if x == th else 0) - gf[k] for k, x in enumerate(Xi)]
    gL = grad(MU*r/Ws)
    gG, gh, gH = grad(Th), grad(nu), grad(N)
    return dict(kap=kap, sig=sig, E2=E2, W2=W2, eta=eta, sinE=sinE, cosE=cosE, grad=grad,
                DEL=[gl, gg, gh, gL, gG, gH], gf=gf, gg=gg, gl=gl)


def pbg(gA, gB):
    """Poisson bracket of two functions given by their gradients."""
    return sum(gA[i]*gB[nd + i] - gA[nd + i]*gB[i] for i in range(nd))


def exact_zero(X, sd):
    """Exact zero test: the numerator of X (rational in Xi, mu, Es, Ws), reduced modulo Es^2 = kappa^2 + sigma^2 and
    Ws^2 = 2 mu r - R^2 r^2 - Theta^2, is the zero polynomial."""
    num = sp.expand(sp.numer(sp.together(X)))
    for s_, s2 in ((Es, sd['E2']), (Ws, sd['W2'])):
        P = sp.Poly(num, s_)
        num = sp.expand(sum(co*s2**(k//2)*s_**(k % 2) for (k,), co in P.terms()))
        num = sp.expand(sp.numer(sp.together(num)))
    return num == 0


S = seed(mu)
# the two identities for E: sin E and cos E as above are sin, cos of atan2(eta sigma, e^2 + kappa), i.e.
# (e^2 + kappa)^2 + (eta sigma)^2 = (e (1 + kappa))^2 (the common positive denominator), and sin^2 + cos^2 = 1
check('E: (e^2 + kappa)^2 + (eta sigma)^2 = e^2 (1 + kappa)^2 (exact)',
      exact_zero((Es**2 + S['kap'])**2 + (S['eta']*S['sig'])**2 - (Es*(1 + S['kap']))**2, S))
check('E: sin^2 E + cos^2 E = 1 (exact)', exact_zero(S['sinE']**2 + S['cosE']**2 - 1, S))

# ---------------- check 1: {DEL, DEL} = JS, exact ----------------
PMx = sp.Matrix(6, 6, lambda i, j: pbg(S['DEL'][i], S['DEL'][j]))
bad = [(i, j) for i in range(6) for j in range(6) if not exact_zero(PMx[i, j] - JS[i, j], S)]
check('{DEL, DEL} = JS (exact)', not bad, '(36 entries)' if not bad else 'entries %s' % bad)

# ---------------- the same with sympy's own atan2 and differentiation (40 digits) ----------------
def seed_native(MU):
    kap = Th**2/(MU*r) - 1
    sig = Th*R/MU
    e_ = sp.sqrt(kap**2 + sig**2)
    eta_ = sp.sqrt(1 - e_**2)
    f_ = sp.atan2(sig, kap)
    E_ = sp.atan2(eta_*sig, e_**2 + kap)
    l_ = E_ - e_*sp.sin(E_)
    g_ = th - f_
    L_ = MU/sp.sqrt(2*MU/r - R**2 - Th**2/r**2)
    return dict(e=e_, eta=eta_, f=f_, l=l_, g=g_, L=L_, a=L_**2/MU, c=N/Th, DEL=[l_, g_, nu, L_, Th, N])


def ev40(X):
    return sp.N(X.subs(PT), 40)


Nt = seed_native(mu)
res = max(abs(ev40(PB(Nt['DEL'][i], Nt['DEL'][j]) - JS[i, j])) for i in range(6) for j in range(6))
check('{DEL, DEL} = JS (40 digits at the point)', res < TOL40, 'max |residual| %.1e' % float(res))

# ---------------- check 3: the sy_lib operators are Poisson brackets, exact (mu = 1) ----------------
S1 = seed(1)
gpn = {a: S1['grad'](r**2/Ws**2), e: S1['grad'](Es), c: S1['grad'](N/Th), f: S1['gf'], g: S1['gg']}
gl1, gg1, gh1, gL1, gG1 = S1['DEL'][0], S1['DEL'][1], S1['DEL'][2], S1['DEL'][3], S1['DEL'][4]
OPS = [('dl', dl, lambda gx: pbg(gx, gL1)), ('dg', dg, lambda gx: pbg(gx, gG1)), ('dL', dL, lambda gx: pbg(gl1, gx)),
       ('dG', dG, lambda gx: pbg(gg1, gx)), ('dH', dH, lambda gx: pbg(gh1, gx))]
eta1 = S1['eta']


def to_pn(X):
    """An expression of sy_lib (a, e, c, f, with sqrt(1 - e^2) and sqrt(a)) in the polar-nodal variables, mu = 1."""
    X = X.replace(lambda u: u.is_Pow and u.base == 1 - e**2, lambda u: eta1**(2*u.exp))
    X = X.replace(lambda u: u.is_Pow and u.base == a, lambda u: (r/Ws)**(2*u.exp))
    X = X.xreplace({sp.cos(f): S1['kap']/Es, sp.sin(f): S1['sig']/Es})
    X = X.xreplace({e: Es, c: N/Th})
    assert not (X.free_symbols & {a, e, c, f, g}) and not X.has(sp.sin, sp.cos), X
    return X


bad = []
for nm, op, br in OPS:
    for x in (a, e, c, f, g):
        if not exact_zero(to_pn(op(x)) - br(gpn[x]), S1):
            bad.append('%s(%s)' % (nm, x))
check('sy_lib operators = Poisson brackets with the Delaunay variables (exact)', not bad,
      '(25 identities)' if not bad else 'fail: %s' % ', '.join(bad))

# ---------------- check 4: the same at the point, 40 digits, sympy's own atan2 ----------------
N1 = seed_native(1)
pnv = {a: N1['a'], e: N1['e'], c: N1['c'], f: N1['f'], g: N1['g']}
nbr = [lambda X: PB(X, N1['L']), lambda X: PB(X, Th), lambda X: PB(N1['l'], X), lambda X: PB(N1['g'], X),
       lambda X: PB(nu, X)]
PT1 = dict(PT)


def lhs_native(X):
    return X.xreplace({sp.cos(f): sp.cos(N1['f']), sp.sin(f): sp.sin(N1['f'])}).xreplace({a: N1['a'], e: N1['e'], c: N1['c']})


res = 0
for k, (nm, op, br) in enumerate(OPS):
    for x in (a, e, c, f, g):
        res = max(res, abs(ev40(lhs_native(op(x)) - nbr[k](pnv[x]))))
check('sy_lib operators = Poisson brackets with the Delaunay variables (40 digits at the point)', res < TOL40,
      'max |residual| %.1e' % float(res))

# ---------------- check 5: negative control, df/de with the wrong sign of e cos f ----------------
eta_s = sp.sqrt(1 - e**2)
feW = sp.sin(f)*(2 - e*sp.cos(f))/eta_s**2
dLW = lambda X: sp.diff(X, a)*2*sp.sqrt(a) + (sp.diff(X, e) + sp.diff(X, f)*feW)*eta_s**2/(e*sp.sqrt(a))
ctl = abs(ev40(lhs_native(dLW(f)) - nbr[2](pnv[f])))
check('negative control: a wrong df/de is seen (40 digits at the point)', ctl > sp.Float('1e-10'),
      '|residual| %.3e' % float(ctl))

summary('sy_0')
