"""Reference vectors for check 1B of the BrouwerLyddane MATLAB package (bl_check1b.m).

Two independent Python codes:
  bl_numpy.py  our corrected Brouwer-Lyddane, transcribed from Orekit's BLModel (an independent code lineage);
  blpy.py      the line-by-line Python mirror of the MATLAB package (same sympy-generated functions);
plus truth.py (numerical integration of the J2..J5 problem, DOP853, rtol 1e-13, atol 1e-12, EGM2008 constants,
the package defaults).

Files written to ../vectors/ (CSV, one header line):
  c1_independent.csv  mean(6), osc_ref(6) from bl_numpy; critical='brouwer', retrograde='classical'
  c2_phipps_sweep.csv  mean(6), osc_ref(6) from blpy; critical='phipps', retrograde='mirror'; i sweeps across 63.43 and 116.57 deg
  c3_truth.csv         orbit, a, e, i_deg, phipps flag, r0(3), v0(3), err_J2J5_m, err_J2_m, err_J2half_m (1 day, 400 points)
  c3_traj.csv          orbit, field set (1 = J2-J5, 2 = J2, 3 = J2/2), t, truth position (3), blpy BL position (3)
  c7_rates.csv         mean (a, e, i), secular rates dM/dt, dargp/dt, draan/dt [rad/s] from bl_numpy (independent)
  c9_coe2rv.csv        elements (6), r (3), v (3) from blpy.coe2rv
  c4_osc2mean_<crit>_<retro>.csv   osc(6), mean_ref(6) from blpy, iterations
Run: python make_vectors_1b.py (about 10 seconds; numpy, scipy)."""
import os
import warnings
import numpy as np
warnings.simplefilter('ignore')
import blpy as B
import bl_numpy as R
import truth as T

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'vectors')
os.makedirs(OUT, exist_ok=True)
opt0 = B.default_options()
assert (opt0['mu'], opt0['re'], opt0['J2'], opt0['J3'], opt0['J4'], opt0['J5']) == (T.MU, T.RE, T.J2, T.J3, T.J4, T.J5)


def save(name, header, rows):
    with open(os.path.join(OUT, name), 'w', newline='\n') as f:   # Unix line endings on every platform
        f.write(','.join(header) + '\n')
        for r in rows:
            f.write(','.join('%.17g' % v for v in r) + '\n')
    print('wrote %-36s %5d rows' % (name, len(rows)))


EL = ['a', 'e', 'i', 'raan', 'argp', 'M']

# ---- C1: independent reference (bl_numpy), random mean states
rng = np.random.default_rng(7)
N = 2000
a = np.exp(rng.uniform(np.log(6700), np.log(50000), N))
e = np.where(rng.random(N) < 0.3, 10 ** rng.uniform(-6, -2, N), rng.uniform(0, 0.9, N))
e[:20] = 0.0
i = rng.uniform(0, 170, N)
i[20:40] = 0.0
x = 1 - 5 * np.cos(np.radians(i)) ** 2
keep = (np.abs(x) > 0.05) & (a * (1 - e) > 6500)
a, e, i = a[keep], e[keep], np.radians(i[keep])
O, w, M = rng.uniform(0, 2 * np.pi, (3, len(a)))
rows = []
for k in range(len(a)):
    c = R.bl_coeffs(a[k], e[k], i[k], mu=T.MU, re=T.RE, j2=T.J2, j3=T.J3, j4=T.J4, j5=T.J5, t2='brouwer')
    el = R.bl_mean_to_osc(c, np.array([M[k]]), np.array([w[k]]), np.array([O[k]]))
    o = [el[0][0], el[1][0], el[2][0], el[3][0], el[4][0], el[5][0]]   # (a, e, i, raan, argp, M)
    rows.append([a[k], e[k], i[k], O[k], w[k], M[k]] + o)
save('c1_independent.csv', ['m_' + s for s in EL] + ['o_' + s for s in EL], rows)

# ---- C2: Phipps option across the critical inclinations (blpy mirror)
opt = dict(opt0, critical='phipps', retrograde='mirror')
rows = []
for (aa, ee) in ((8000.0, 0.1), (26600.0, 0.74)):
    for ideg in np.r_[np.arange(55.0, 75.0001, 0.05), np.arange(105.0, 125.0001, 0.05)]:
        m = [aa, ee, np.radians(ideg), 0.3, 1.1, 0.4]
        rows.append(m + list(B.mean2osc(m, opt)))
save('c2_phipps_sweep.csv', ['m_' + s for s in EL] + ['o_' + s for s in EL], rows)

# ---- C3: accuracy against the numerical truth, 1 day (package defaults; Phipps for MOL and TUN)
rows = []
traj = []
ts = np.linspace(0, 86400, 400)
for k, (name, (aa, ee, ideg)) in enumerate(T.CASES.items()):
    ph = name in ('MOL', 'TUN')
    x0, X0 = T.orbit(aa, ee, np.radians(ideg), 0.3, 1.1, 0.4)
    errs = []
    for J in ({2: T.J2, 3: T.J3, 4: T.J4, 5: T.J5}, {2: T.J2}, {2: T.J2 / 2}):
        o = dict(opt0, J2=J.get(2, 0.0), J3=J.get(3, 0.0), J4=J.get(4, 0.0), J5=J.get(5, 0.0),
                 critical='phipps' if ph else 'brouwer')
        xt, _ = T.integrate(x0, X0, ts, J)
        m, _ = B.osc2mean(B.rv2coe(x0, X0, T.MU), o)
        osc = B.propagate(m, ts, o)
        xb = np.array([B.coe2rv(kk, T.MU)[0] for kk in osc])
        errs.append(1e3 * np.max(np.linalg.norm(xb - xt, axis=1)))
        for j in range(len(ts)):
            traj.append([k + 1, len(errs), ts[j]] + list(xt[j]) + list(xb[j]))
    rows.append([k + 1, aa, ee, ideg, 1.0 if ph else 0.0] + list(x0) + list(X0) + errs)
    print('   %-5s err J2-J5 %10.3f m   J2 %10.3f m   J2/2 %10.3f m   ratio %.3f' % (name, *errs, errs[1] / errs[2]))
save('c3_truth.csv', ['k', 'a', 'e', 'i_deg', 'phipps', 'x', 'y', 'z', 'vx', 'vy', 'vz', 'err_J2J5_m', 'err_J2_m',
                      'err_J2half_m'], rows)
save('c3_traj.csv', ['k', 'set', 't', 'xt', 'yt', 'zt', 'xb', 'yb', 'zb'], traj)

# ---- C4: osc -> mean on random osculating states (blpy), two option sets
rng = np.random.default_rng(11)
N = 600
a = np.exp(rng.uniform(np.log(6700), np.log(50000), N))
e = np.where(rng.random(N) < 0.3, 10 ** rng.uniform(-6, -2, N), rng.uniform(0, 0.85, N))
e[:10] = 0.0
i = rng.uniform(0, 180, N)
i[10:20] = 0.0
i[20:30] = 180.0
O, w, M = rng.uniform(0, 2 * np.pi, (3, N))
for crit, retro in (('phipps', 'mirror'), ('brouwer', 'classical')):
    opt = dict(opt0, critical=crit, retrograde=retro)
    rows = []
    for k in range(N):
        x = 1 - 5 * np.cos(np.radians(i[k])) ** 2
        if a[k] * (1 - e[k]) < 6500:
            continue
        if crit == 'brouwer' and abs(x) < 0.25:
            continue
        if retro == 'classical' and i[k] > 170:
            continue
        osc = [a[k], e[k], np.radians(i[k]), O[k], w[k], M[k]]
        m, it = B.osc2mean(osc, opt)
        rows.append(osc + list(m) + [it])
    save('c4_osc2mean_%s_%s.csv' % (crit, retro), ['o_' + s for s in EL] + ['m_' + s for s in EL] + ['iter'], rows)

# ---- C7: secular rates from the independent code (bl_numpy: Orekit lineage)
rng = np.random.default_rng(13)
N = 400
a = np.exp(rng.uniform(np.log(6700), np.log(50000), N))
e = np.where(rng.random(N) < 0.3, 10 ** rng.uniform(-6, -2, N), rng.uniform(0, 0.9, N))
e[:10] = 0.0
i = np.radians(rng.uniform(0, 180, N))
i[10:20] = 0.0
rows = []
for k in range(N):
    c = R.bl_coeffs(a[k], e[k], i[k], mu=T.MU, re=T.RE, j2=T.J2, j3=T.J3, j4=T.J4, j5=T.J5, t2='brouwer')
    rows.append([a[k], e[k], i[k], c.n0 * (1 + c.dsl), c.n0 * c.dsg, c.n0 * c.dsh])
save('c7_rates.csv', ['a', 'e', 'i', 'dM', 'dargp', 'draan'], rows)

# ---- C9: Keplerian elements -> Cartesian (blpy.coe2rv), incl. e = 0, i = 0, i = pi, e = 0.99
rng = np.random.default_rng(17)
N = 300
a = np.exp(rng.uniform(np.log(6700), np.log(400000), N))
e = rng.uniform(0, 0.99, N)
e[:10] = 0.0
e[10:20] = 0.99
i = rng.uniform(0, np.pi, N)
i[20:30] = 0.0
i[30:40] = np.pi
O, w = rng.uniform(0, 2 * np.pi, (2, N))
M = rng.uniform(-20, 20, N)
rows = []
for k in range(N):
    el = [a[k], e[k], i[k], O[k], w[k], M[k]]
    r, v = B.coe2rv(el, T.MU)
    rows.append(el + list(r) + list(v))
save('c9_coe2rv.csv', ['a', 'e', 'i', 'raan', 'argp', 'M', 'x', 'y', 'z', 'vx', 'vy', 'vz'], rows)
