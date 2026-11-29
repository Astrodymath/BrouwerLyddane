"""1-day accuracy from an osculating start near the critical inclination and near 180 deg (blpy = package mirror,
truth = DOP853 J2-J5, package constants). Eight angle sets per case (the two of rc4-rc9 first, then six more drawn
with a fixed seed); max position error over 1 day and over the eight sets [m]. nan: the package raises an error
for at least one set (inside the critical band with 'brouwer', or above 179 deg mean inclination with 'classical').
Run: python near_singular.py (about 10 minutes)."""
import numpy as np, warnings
warnings.simplefilter("ignore")
import blpy as B, truth as T
o0 = B.default_options(); ts = np.linspace(0, 86400, 300)
ANG = [(0.3, 1.1, 0.4), (2.0, 4.0, 3.0)] + [tuple(x) for x in np.random.default_rng(20261126).uniform(0, 2*np.pi, (6, 3))]
def err(a, e, ideg, **kw):
    o = dict(o0, **kw); w = 0.0
    for O, om, f in ANG:
        x0, X0 = T.orbit(a, e, np.radians(ideg), O, om, f)
        xt, _ = T.integrate(x0, X0, ts, T.JJ)
        try:
            m, _ = B.osc2mean(B.rv2coe(x0, X0, T.MU), o)
            xb = np.array([B.coe2rv(k, T.MU)[0] for k in B.propagate(m, ts, o)])
            w = max(w, 1e3*np.max(np.linalg.norm(xb - xt, axis=1)))
        except Exception as ex:
            return float('nan')
    return w
print('near the critical inclination: brouwer / phipps [m]')
for name, a, e in (('LEO e=0.01', 7000.0, 0.01), ('E15', 8000.0, 0.15), ('MOL', 26600.0, 0.74)):
    for ideg in (55.0, 58.0, 60.0, 60.7, 61.5, 62.0, 62.5, 62.7, 63.0, 63.3, 63.4349, 63.6, 64.0, 64.2, 64.5, 65.0, 66.4, 70.0):
        x = 1 - 5*np.cos(np.radians(ideg))**2
        eb = err(a, e, ideg, critical='brouwer', crit_tol=1e-6) if abs(x) > 1e-6 else float('nan')
        ep = err(a, e, ideg, critical='phipps')
        print('  %-10s i %8.4f  x %+7.4f  brouwer %12.1f  phipps %12.1f' % (name, ideg, x, eb, ep))
print('near 180 deg: classical / mirror [m]')
for name, a, e in (('LEO e=0.01', 7000.0, 0.01), ('MOL-like', 26600.0, 0.7)):
    for ideg in (150.0, 160.0, 170.0, 175.0, 178.0, 179.0, 179.9, 179.99):
        ec = err(a, e, ideg, retrograde='classical'); em = err(a, e, ideg, retrograde='mirror')
        print('  %-10s i %7.2f  classical %12.1f  mirror %12.1f' % (name, ideg, ec, em))
