"""mirror_vs_classical.py -- how far the two retrograde branches (retrograde = 'classical' and 'mirror') are apart,
and that the difference is of second order (O(J2^2)), as bl_options.m states.

    python mirror_vs_classical.py        (about 2 minutes)

At equal mean elements, the largest distance between the osculating positions of the two branches over 200 random
angle sets (raan, argp, M uniform in [0, 2 pi), fixed seed), for i from 90 to 179 deg (the classical branch stops
with an error above 179 deg) and three orbits; critical = 'brouwer' with the band check off (crit_tol 1e-9; 116.57
deg is left out). Uses blpy.py, the line-by-line Python mirror of the package. The same is done with the field
scaled as J2 -> J2/2, J3..J5 -> J3..J5/4 (Brouwer's ordering): a second-order difference drops by 4 (ratio column).
Below 90 deg the two branches are the same code (mirror applies only for i > 90 deg): the 89 deg column must be 0.
"""
import math
import warnings

import numpy as np

import blpy as B

warnings.simplefilter('ignore')
O0 = B.default_options()


def opts(s, ret):
    return dict(O0, J2=s*O0['J2'], J3=s*s*O0['J3'], J4=s*s*O0['J4'], J5=s*s*O0['J5'], retrograde=ret,
                critical='brouwer', crit_tol=1e-9)


def worst(a, e, ideg, s, ang):
    w = 0.0
    oc, om = opts(s, 'classical'), opts(s, 'mirror')
    for raan, argp, M in ang:
        m = np.array([a, e, math.radians(ideg), raan, argp, M])
        rc = B.coe2rv(B.mean2osc(m, oc), O0['mu'])[0]
        rm = B.coe2rv(B.mean2osc(m, om), O0['mu'])[0]
        w = max(w, np.linalg.norm(rc - rm))
    return 1e3*w


def main():
    ang = np.random.default_rng(20261126).uniform(0, 2*np.pi, (200, 3))
    incl = [89.0, 90.0, 90.001, 95.0, 100.0, 110.0, 130.0, 150.0, 170.0, 175.0, 178.0, 179.0]
    print('largest |r_classical - r_mirror| over 200 angle sets, equal mean elements, J2-J5 [m]; ratio = value at')
    print('full field / value at half field (J2/2, J3..J5/4): 4 = second order')
    print('%-18s' % 'i [deg]' + ''.join('%10.6g' % i for i in incl))
    for a, e in [(7000.0, 0.01), (8000.0, 0.15), (26600.0, 0.74)]:
        full = [worst(a, e, i, 1.0, ang) for i in incl]
        half = [worst(a, e, i, 0.5, ang) for i in incl]
        print('a %5.0f e %4.2f' % (a, e))
        print('  %-16s' % 'difference [m]' + ''.join('%10.3g' % v for v in full))
        print('  %-16s' % 'ratio' + ''.join(('%10.3f' % (f/h)) if h > 0 else '%10s' % '-' for f, h in zip(full, half)))


if __name__ == '__main__':
    main()
