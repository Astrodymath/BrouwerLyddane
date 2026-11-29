"""phipps_option.py -- what the option critical = 'phipps' changes: (1) against Brouwer's divisor ('brouwer'), and
(2) against Orekit's Phipps option.

    python phipps_option.py        (about 6 minutes; prints four tables)

Table 1: T2 = (1 - exp(-100 x^2))/x against Brouwer's 1/x (x = 1 - 5 cos^2 i), and the derivative dT2/dc against
Brouwer's 10 c/x^2 (c = cos i), relative differences; and the largest distance between the osculating positions
of 'phipps' and 'brouwer' at equal mean elements over 200 angle sets, relative to the largest |osc - mean| distance
(the size of all the corrections) at the same states.
Tables 2 and 3 (package against Orekit). The two codes put Phipps' T2 = (1 - exp(-100 x^2))/x, x = 1 - 5 cos^2 i, in different places:
  * the package (blpy.py, the line-by-line Python mirror of bl_mean2osc.m) puts T2 into the long-period generating
    function, S* = Q + R T2(cos i), and derives the corrections from it exactly (with dT2/dc);
  * Orekit's BrouwerLyddanePropagator, transcribed in bl_numpy.py with t2 = 'phipps', puts T2 in place of
    1/(1 - 5 cos^2 i) in the printed correction formulas.
So the two are different maps inside 55.4-73.8 and 106.2-124.6 deg. Table 2 measures the difference at EQUAL MEAN elements:
the largest distance between the two osculating positions over 200 random angle sets (raan, argp, M uniform in
[0, 2 pi), fixed seed), for three orbits and inclinations from 50 to 75 deg (the map is symmetric under the
mirror i -> 180 - i). Table 3 (the 'brouwer' rows) does the same with critical = 'brouwer' / t2 = 'brouwer' as a
control: there the two codes implement the same map and must agree to rounding (bl_numpy with variant =
'corrected', the default). The two 'phipps' maps give comparable one-day accuracy from an osculating start; they
differ in the mean elements, so mean elements made with one cannot be used with the other in 55.4-73.8 deg.
Table 4: one-day accuracy from an osculating start, both 'phipps' maps against the numerical truth (truth.py,
DOP853 rtol 1e-13, J2-J5), worst over the eight angle sets of near_singular.py: each code converts the start to
its own mean elements (blpy.osc2mean; bl_numpy's fixed point, Orekit's converter) and propagates them.
Constants: EGM2008 J2-J5 and GM, Re of bl_options (blpy.default_options), passed to both codes.
Outside 55.4-73.8 deg (and 106.2-124.6 deg) T2 equals 1/x in double precision and both 'phipps' maps are 'brouwer'.
"""
import math
import warnings

import numpy as np

import blpy as B
import bl_numpy as BN
import truth as T

warnings.simplefilter('ignore')
O = B.default_options()
MU, RE = O['mu'], O['re']
J2, J3, J4, J5 = O['J2'], O['J3'], O['J4'], O['J5']


def pos_orekit(m, t2):
    c = BN.bl_coeffs(m[0], m[1], m[2], mu=MU, re=RE, j2=J2, j3=J3, j4=J4, j5=J5, t2=t2)
    o = BN.bl_mean_to_osc(c, np.array(m[5]), np.array(m[4]), np.array(m[3]))
    return B.coe2rv(np.array([float(v) for v in o]), MU)[0]


def pos_pkg(m, crit):
    return B.coe2rv(B.mean2osc(np.array(m), dict(O, critical=crit, crit_tol=1e-9)), MU)[0]


def table1(ang, orbits, incl):
    print('Table 1. phipps against brouwer')
    print('%-24s' % 'i [deg]' + ''.join('%10.6g' % i for i in incl))
    t2 = []; dt = []
    for ideg in incl:
        c = math.cos(math.radians(ideg)); x = 1 - 5*c*c
        t2.append(abs(B.T2_phipps(c)*x - 1)); dt.append(abs(B.T2_phipps_deriv(c)/(10*c/x**2) - 1))
    print('  %-22s' % '|T2 x - 1|' + ''.join('%10.2e' % v for v in t2))
    print('  %-22s' % '|dT2/dc / (10c/x^2) - 1|' + ''.join('%10.2e' % v for v in dt))
    for a, e in orbits:
        rel = []
        for ideg in incl:
            x = 1 - 5*math.cos(math.radians(ideg))**2
            if abs(x) < 0.05:          # Brouwer's divisor inside the default band: not a meaningful reference
                rel.append(float('nan')); continue
            d = big = 0.0
            for raan, argp, M in ang:
                m = [a, e, math.radians(ideg), raan, argp, M]
                rb = pos_pkg(m, 'brouwer'); rp = pos_pkg(m, 'phipps')
                r0 = B.coe2rv(np.array(m), MU)[0]
                d = max(d, np.linalg.norm(rp - rb)); big = max(big, np.linalg.norm(rb - r0))
            rel.append(d/big)
        print('  a %5.0f e %4.2f %-8s' % (a, e, 'pos.') + ''.join('%10.2e' % v for v in rel))
    print("  pos.: max |r_phipps - r_brouwer| / max |r_osc - r_mean| over 200 angle sets (nan: inside |x| < 0.05)")
    print()


def table4():
    ANG = [(0.3, 1.1, 0.4), (2.0, 4.0, 3.0)] + [tuple(x) for x in np.random.default_rng(20261126).uniform(0, 2*np.pi, (6, 3))]
    ts = np.linspace(0, 86400, 300)
    incl = [60.0, 62.0, 63.0, 63.4349, 64.0, 66.0]
    print()
    print('Table 4. one-day accuracy from an osculating start, worst of 8 angle sets [km]')
    print('%-26s' % 'i [deg]' + ''.join('%10.6g' % i for i in incl))
    for a, e in [(7000.0, 0.01), (8000.0, 0.15), (26600.0, 0.74)]:
        wp = []; wo = []
        for ideg in incl:
            p = q = 0.0
            for raan, argp, f in ANG:
                x0, X0 = T.orbit(a, e, math.radians(ideg), raan, argp, f)
                xt, _ = T.integrate(x0, X0, ts, T.JJ)
                o = dict(O, critical='phipps')
                m, _ = B.osc2mean(B.rv2coe(x0, X0, MU), o)
                xb = np.array([B.coe2rv(k, MU)[0] for k in B.propagate(m, ts, o)])
                p = max(p, np.max(np.linalg.norm(xb - xt, axis=1)))
                bo = BN.BL(x0, X0, j2=J2, j3=J3, j4=J4, j5=J5, mu=MU, re=RE, t2='phipps')
                xo = bo.state(ts)[0]
                q = max(q, np.max(np.linalg.norm(xo - xt, axis=1)))
            wp.append(p); wo.append(q)
        print('  a %5.0f e %4.2f  package  ' % (a, e) + ''.join('%10.2f' % v for v in wp))
        print('  %-24s' % '             Orekit   ' + ''.join('%10.2f' % v for v in wo))
    print()


def main():
    ang = np.random.default_rng(20261126).uniform(0, 2*np.pi, (200, 3))
    orbits = [(7000.0, 0.01), (8000.0, 0.15), (26600.0, 0.74)]
    incl = [50.0, 55.0, 58.0, 60.0, 62.0, 63.0, 63.4349, 64.0, 66.0, 66.7, 70.0, 73.0, 75.0]
    table1(ang, orbits, incl)
    print('Table 2. phipps: the package against Orekit (bl_numpy.py, t2 = phipps)')
    print('largest |r_package - r_orekit| over 200 angle sets, equal mean elements, J2-J5 [m]')
    print('%-16s' % 'i [deg]' + ''.join('%11.4g' % i for i in incl))
    for a, e in orbits:
        rows = {'phipps': [], 'brouwer': []}
        for ideg in incl:
            x = 1 - 5*math.cos(math.radians(ideg))**2
            dp = db = 0.0
            for raan, argp, M in ang:
                m = [a, e, math.radians(ideg), raan, argp, M]
                dp = max(dp, np.linalg.norm(pos_pkg(m, 'phipps') - pos_orekit(m, 'phipps')))
                if abs(x) > 1e-3:
                    db = max(db, np.linalg.norm(pos_pkg(m, 'brouwer') - pos_orekit(m, 'brouwer')))
            rows['phipps'].append(1e3*dp)
            rows['brouwer'].append(1e3*db if abs(x) > 1e-3 else float('nan'))
        print('a %5.0f e %4.2f' % (a, e))
        print('  %-14s' % "'phipps'" + ''.join('%11.4g' % v for v in rows['phipps']))
        print('  %-14s' % "'brouwer'" + ''.join('%11.2g' % v for v in rows['brouwer']))
    table4()
    print("'brouwer' rows = table 3, the control: with Brouwer's divisor the two codes implement the same map and")
    print("agree to rounding. nan: |1 - 5 cos^2 i| < 1e-3, no Brouwer value.")


if __name__ == '__main__':
    main()
