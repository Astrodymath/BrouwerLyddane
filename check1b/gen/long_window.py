"""long_window.py -- long-window physical test of the long-period terms and of the second-order secular rates.

    python long_window.py [JOBS]        (JOBS parallel processes, default 3; about 20 minutes with 3)

Why. The one-day accuracy test (C3.3, README "ratio" column) halves J2 and expects the error to drop by 4. Over one
day that sees the short-period terms and the first-order rates, but not the long-period terms or the second-order
rates: a long-period error eps*s*f(g) changes over a window T by eps*s*f'(g)*gdot*T, and gdot is itself O(s), so
over a fixed window the change scales like s^2, exactly like the truncation error. Over a window long enough for
the perigee to turn by a large angle (here 156 to 364 deg; 55 deg for PH58), and with the window scaled as T/s, the long-period
terms show in full. The physics review of rc9 proposed this test and ran a version of it on rc9; this script, with
its conditions fixed before its first run, is shipped from rc10 on.

What. For each orbit and field model (J2; J2+J3; J2+J4; J2+J5; J2-J5), with the field scaled J2 -> s J2,
Jn -> s^2 Jn (Brouwer's ordering) at s = 1 and s = 1/2 and the window T/s:
  * integrate the exact zonal motion (truth.py, DOP853, rtol 1e-13), 1500 epochs;
  * take the mean elements by the package mirror's osc2mean (blpy.py) at every epoch;
  * the spreads (max - min) of mean e and mean i must be O(J2^2): ratio E(1)/E(1/2) near 4, and the first-order
    part c1 = 4 E(1/2) - E(1) small compared with the long-period swing that the theory itself removes (the
    long-period part of the map, evaluated along the mean trajectory);
  * the mean node and perigee, fitted by straight lines, must advance at blpy.secular_rates: the error relative to
    the second-order part (J2^2 + J4) of the rate must halve when s halves (a third-order effect), i.e. its
    s-independent part (which a wrong J2^2 or J4 coefficient would leave) must be small.
Conditions (fixed before the run of rc10; the values of the rc9 review in brackets):
  T1  spread ratios of mean e and i in [3.5, 4.6] for every case              [3.81-4.26]
  T2  |c1| of the e spread at most 1 % of the long-period swing of e           [at most 4.3e-3]
  T3  s-independent part of the node and perigee rate errors at most 1 % of the second-order part of the rate
                                                                               [at most 1.1e-3]
Orbits: LEOe 7378 km / 0.05 / 40 deg (62 days), E15i20 8000 / 0.15 / 20 (45), E20i30 9000 / 0.2 / 30 (40),
E02i85 7200 / 0.02 / 85 (50), R130 7500 / 0.05 / 130 with the mirror (60), and PH58 8000 / 0.1 / 58 with the
Phipps option (where T2 = 1/x to 1e-7, so the order test applies; J2-J5 only, 60 days).
Start: osculating raan 0.3, argp 1.1, true anomaly 0.4 rad. The output is long_window.out.
"""
import json
import math
import sys
import warnings
from multiprocessing import Pool

import numpy as np

import blpy as B
import truth as T

warnings.simplefilter('ignore')
G = B.G
ORB = {'LEOe': (7378.137, 0.05, 40.0, 62.0, 'mirror', 'brouwer'), 'E15i20': (8000.0, 0.15, 20.0, 45.0, 'mirror', 'brouwer'),
       'E20i30': (9000.0, 0.2, 30.0, 40.0, 'mirror', 'brouwer'), 'E02i85': (7200.0, 0.02, 85.0, 50.0, 'mirror', 'brouwer'),
       'R130': (7500.0, 0.05, 130.0, 60.0, 'mirror', 'brouwer'), 'PH58': (8000.0, 0.1, 58.0, 60.0, 'mirror', 'phipps')}
FIELDS = ('2', '23', '24', '25', '2345')


def options(field, s, ret, crit):
    J = {n: ((s if n == 2 else s*s)*T.JJ[n] if str(n) in field else 0.0) for n in (2, 3, 4, 5)}
    return dict(B.default_options(), J2=J[2], J3=J[3], J4=J[4], J5=J[5], retrograde=ret, critical=crit), J


def lp_part(mean, o):
    """long-period part of the map at the mean elements: mean2osc minus mean2osc without the long-period terms"""
    saved = {n: getattr(G, n) for n in dir(G) if n.startswith('sy_lp')}
    x1 = B.mean2osc(mean, o)
    for n, f in saved.items():
        setattr(G, n, (lambda f: (lambda *a: 0.0*f(*a)))(f))
    try:
        x0 = B.mean2osc(mean, o)
    finally:
        for n, f in saved.items():
            setattr(G, n, f)
    return x1 - x0


def run(job):
    name, field, s = job
    a, e, ideg, Tdays, ret, crit = ORB[name]
    o, J = options(field, s, ret, crit)
    ts = np.linspace(0, Tdays*86400/s, 1500)
    x0, X0 = T.orbit(a, e, math.radians(ideg), 0.3, 1.1, 0.4)
    x, X = T.integrate(x0, X0, ts, J, rtol=1e-13, atol=1e-12)
    M = np.array([B.osc2mean(B.rv2coe(x[k], X[k], T.MU), o)[0] for k in range(len(ts))])
    rates = B.secular_rates(M[0], o)
    Om = np.unwrap(M[:, 3]); w = np.unwrap(M[:, 4])
    pO = np.polyfit(ts, Om, 1); pw = np.polyfit(ts, w, 1)
    lpe, lpi = [], []
    for k in range(0, len(ts), 8):
        m = M[0].copy(); m[3] += rates[2]*ts[k]; m[4] += rates[1]*ts[k]; m[5] = 0.0
        d = lp_part(m, o); lpe.append(d[1]); lpi.append(d[2])
    return dict(name=name, field=field, s=s, swing=math.degrees(rates[1]*ts[-1]), de=float(np.ptp(M[:, 1])),
                di=float(np.ptp(M[:, 2])), lpe=float(np.ptp(lpe)), lpi=float(np.ptp(lpi)),
                Om_fit=pO[0], Om_th=rates[2], w_fit=pw[0], w_th=rates[1])


def second_order_part(name, field):
    """the J2^2 + J4 part of the secular rates [l, g, h] of the theory at the orbit's elements, full field"""
    a, e, ideg, Tdays, ret, crit = ORB[name]
    o, J = options(field, 1.0, ret, crit)
    mean = [a, e, math.radians(ideg)]
    full = np.array(B.secular_rates(mean, o))
    o1 = dict(o, J4=0.0); r1 = np.array(B.secular_rates(mean, o1))
    r2 = np.array(B.secular_rates(mean, dict(o1, J2=2*o['J2'])))
    lin = 2*r1 - r2/2                    # the part linear in J2
    return full - lin


def main():
    jobs = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    cases = [(n, f, s) for n in ORB for f in (FIELDS if n != 'PH58' else ('2345',)) for s in (1.0, 0.5)]
    with Pool(jobs) as p:
        res = p.map(run, cases, chunksize=1)
    D = {(r['name'], r['field'], r['s']): r for r in res}
    print('orbit   field | swing  e spread  lp swing   ratio  c1/lp     | i spread  lp swing   ratio | '
          'node: err/2nd s=1, s=1/2, s-indep. | perigee: err/2nd s=1, s=1/2, s-indep.')
    w1 = w2 = w3 = 0.0; r_lo, r_hi = 9.0, 0.0
    for (name, field, s), r1 in D.items():
        if s != 1.0:
            continue
        r2 = D[(name, field, 0.5)]
        rat_e, rat_i = r1['de']/r2['de'], r1['di']/r2['di']
        c1e = 4*r2['de'] - r1['de']
        sec = second_order_part(name, field)
        eO1 = (r1['Om_fit'] - r1['Om_th'])/sec[2]; eO2 = (r2['Om_fit'] - r2['Om_th'])/(sec[2]/4)
        ew1 = (r1['w_fit'] - r1['w_th'])/sec[1]; ew2 = (r2['w_fit'] - r2['w_th'])/(sec[1]/4)
        sO, sw = 2*eO2 - eO1, 2*ew2 - ew1      # s-independent parts: err(s) = A + B s  ->  A = 2 err(1/2) - err(1)
        r_lo, r_hi = min(r_lo, rat_e, rat_i), max(r_hi, rat_e, rat_i)
        w2 = max(w2, abs(c1e)/r1['lpe']); w3 = max(w3, abs(sO), abs(sw))
        print('%-7s %-5s | %4.0f  %9.2e %9.2e  %6.3f %+9.1e | %9.2e %9.2e  %6.3f | %+9.2e %+9.2e %+9.2e | %+9.2e %+9.2e %+9.2e'
              % (name, field, r1['swing'], r1['de'], r1['lpe'], rat_e, c1e/r1['lpe'], r1['di'], r1['lpi'], rat_i,
                 eO1, eO2, sO, ew1, ew2, sw))
    print()
    print('T1 spread ratios of mean e and i: %.3f to %.3f (condition [3.5, 4.6])  %s'
          % (r_lo, r_hi, 'PASS' if 3.5 <= r_lo and r_hi <= 4.6 else 'FAIL'))
    print('T2 |c1| of the e spread / long-period swing of e: max %.2e (condition <= 1e-2)  %s'
          % (w2, 'PASS' if w2 <= 1e-2 else 'FAIL'))
    print('T3 s-independent part of the node and perigee rate errors / second-order part: max %.2e (condition <= 1e-2)  %s'
          % (w3, 'PASS' if w3 <= 1e-2 else 'FAIL'))
    with open('long_window_raw.json', 'w', newline='\n') as fh:
        json.dump(res, fh, indent=0)


if __name__ == '__main__':
    main()
