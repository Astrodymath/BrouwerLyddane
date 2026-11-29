"""accuracy_longer.py -- the accuracy table of the package README over longer spans and in radial / along-track /
cross-track components (the same ten orbits, start and constants as item C3 of check 1B and make_vectors_1b.py).

    python accuracy_longer.py        (about 2 minutes)

For each orbit, package defaults (Phipps for MOL and TUN), J2-J5: osc2mean of the osculating start, then
propagate, against the numerical truth (truth.py, DOP853, rtol 1e-13), sampled every 30 s (C3 uses 400 samples in
one day). Printed: the maximum position error over 1, 2, 3 and 5 days; the ratio of the 2-day to the 1-day maximum
(2 = an error that grows linearly with time); the orbital period; and, at the epoch of the 1-day maximum, the
radial (R), along-track (T) and cross-track (N) components of the error.
"""
import numpy as np

import blpy as B
import truth as T

opt0 = B.default_options()


def main():
    dt = 30.0
    spans = (1, 2, 3, 5)
    ts = np.arange(0, 5*86400 + dt/2, dt)
    print('%-5s %8s | %10s %10s %10s %10s | %6s | %9s %9s %9s  (1-day max, components [m])'
          % ('orbit', 'period h', '1 d [m]', '2 d', '3 d', '5 d', '2d/1d', 'R', 'T', 'N'))
    for name, (aa, ee, ideg) in T.CASES.items():
        ph = name in ('MOL', 'TUN')
        J = {2: T.J2, 3: T.J3, 4: T.J4, 5: T.J5}
        o = dict(opt0, critical='phipps' if ph else 'brouwer')
        x0, X0 = T.orbit(aa, ee, np.radians(ideg), 0.3, 1.1, 0.4)
        xt, vt = T.integrate(x0, X0, ts, J)
        m, _ = B.osc2mean(B.rv2coe(x0, X0, T.MU), o)
        xb = np.array([B.coe2rv(k, T.MU)[0] for k in B.propagate(m, ts, o)])
        d = np.linalg.norm(xb - xt, axis=1)
        mx = [1e3*np.max(d[ts <= s*86400 + 1e-6]) for s in spans]
        k1 = int(np.argmax(np.where(ts <= 86400 + 1e-6, d, -1)))
        r, v = xt[k1], vt[k1]
        eR = r/np.linalg.norm(r); h = np.cross(r, v); eN = h/np.linalg.norm(h); eT = np.cross(eN, eR)
        dv = xb[k1] - xt[k1]
        P = 2*np.pi*np.sqrt(aa**3/T.MU)/3600
        print('%-5s %8.2f | %10.1f %10.1f %10.1f %10.1f | %6.2f | %+9.1f %+9.1f %+9.1f'
              % (name, P, *mx, mx[1]/mx[0], 1e3*dv @ eR, 1e3*dv @ eT, 1e3*dv @ eN))
    print('C3 samples 400 epochs in one day; at 30 s the 1-day maximum can be slightly larger (for example GTO).')


if __name__ == '__main__':
    main()
