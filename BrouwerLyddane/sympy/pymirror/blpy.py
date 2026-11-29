"""Python mirror of the MATLAB package (same algorithm, line by line), used to test it here.
Theory: Brouwer (1959) + Lyddane (1963), derived from scratch (von Zeipel); coefficient functions in bl_gen_sympy.py.
Units: km, s, rad. Elements: (a, e, i, raan, argp, M)."""
import numpy as np
import bl_gen_sympy as G

EPS = np.finfo(float).eps
TWO_PI = 2*np.pi

# EGM2008 (tide-free) fully normalised Cbar_n0, n = 2..5, and J_n = -sqrt(2n+1) Cbar_n0 (as bl_options.m)
CBAR = (-0.484165143790815e-3, 0.957161207093473e-6, 0.539965866638991e-6, 0.686702913736681e-7)
J_EGM2008 = tuple(-np.sqrt(2.0*n + 1)*cb for n, cb in zip((2, 3, 4, 5), CBAR))


def default_options():
    # GM and Re of EGM2008, J2..J5 from the Cbar_n0 of EGM2008 (identical doubles to bl_options.m)
    return dict(mu=398600.4415, re=6378.1363, J2=J_EGM2008[0], J3=J_EGM2008[1], J4=J_EGM2008[2],
                J5=J_EGM2008[3], critical='brouwer', crit_tol=0.05, retrograde='classical',
                tol=1e-13, maxit=200)

def wrap_pi(x):
    return (x + np.pi) % TWO_PI - np.pi

def kepler(M, e, maxit=10):
    """Eccentric anomaly: Mikkola (1987) cubic starter + Halley steps (see bl_kepler.m)."""
    k = np.floor((M + np.pi)/TWO_PI)*TWO_PI
    Mr = M - k
    alpha = (1 - e)/(4*e + 0.5); beta = 0.5*Mr/(4*e + 0.5)
    sgn = -1.0 if np.signbit(beta) else 1.0
    z = np.cbrt(beta + sgn*np.sqrt(beta*beta + alpha**3)); z2 = z*z
    s = 2*beta/(z2 + alpha + alpha*alpha/z2)
    s = s - 0.078*s**5/(1 + e)
    E = Mr + e*(3*s - 4*s**3)
    tol = 4*EPS*(1 + abs(Mr))
    for it in range(maxit + 1):
        se, ce = np.sin(E), np.cos(E)
        F = E - e*se - Mr; Fp = 1 - e*ce
        E = E - F/(Fp - 0.5*F*e*se/Fp)
        if abs(F) <= tol: return E + k
    raise RuntimeError('bl_kepler: no convergence')

def true_anomaly(M, e):
    E = kepler(M, e)
    f = 2*np.arctan2(np.sqrt(1 + e)*np.sin(E/2), np.sqrt(1 - e)*np.cos(E/2))
    return f

def mean_anomaly(f, e):
    E = 2*np.arctan2(np.sqrt(1 - e)*np.sin(f/2), np.sqrt(1 + e)*np.cos(f/2))
    return E - e*np.sin(E)

def T2_phipps(c):
    x = 1 - 5*c*c
    return 0.0 if x == 0 else -np.expm1(-100*x*x)/x

def T2_phipps_deriv(c):
    """dT2/dc for T2 = (1 - exp(-100 x^2))/x, x = 1 - 5 c^2."""
    x = 1 - 5*c*c
    if abs(x) < 1e-6:
        dTdx = 100 - 15000*x*x                      # series of T2 = 100 x - 5000 x^3 + ... (as bl_t2.m)
    else:
        ex = np.exp(-100*x*x)
        dTdx = (200*x*x*ex + np.expm1(-100*x*x))/(x*x)
    return dTdx*(-10*c)

def mean2osc(mean, opt=None, strict=True):
    """Osculating Keplerian elements from Brouwer mean elements (one state). strict=False is the iterate call of
    osc2mean (no critical-band and no output check), as private/bl_m2o_row.m."""
    opt = opt or default_options()
    a, e, i, raan, argp, M = [float(x) for x in mean]
    if not np.all(np.isfinite([a, e, i, raan, argp, M])): raise ValueError('bl: mean elements must be finite')
    if not a > 0: raise ValueError('bl: mean semi-major axis must be positive')
    if not (0 <= e < 1): raise ValueError('bl: mean eccentricity must be in [0,1)')
    if not (0 <= i <= np.pi): raise ValueError('bl: mean inclination must be in [0, pi]')
    if i > 179*np.pi/180 and opt['retrograde'] == 'classical':
        raise ValueError('bl: mean inclination above 179 deg with retrograde=classical; use retrograde=mirror')
    mirror = opt['retrograde'] == 'mirror' and i > np.pi/2
    if mirror:
        i = np.pi - i; raan = -raan
    re = opt['re']; A = a/re
    J2, J3, J4, J5 = opt['J2'], opt['J3'], opt['J4'], opt['J5']
    c = np.cos(i); sI = np.sin(i); eta = np.sqrt((1 - e)*(1 + e)); beta = 1/(1 + eta)
    x = 1 - 5*c*c
    if strict and opt['critical'] == 'brouwer' and abs(x) < opt['crit_tol']:
        raise ValueError('bl: mean inclination within the critical band |1-5cos^2 i| < crit_tol; use critical=phipps')
    T0 = 1/x if x != 0 else np.inf
    use_direct = False
    if opt['critical'] == 'phipps':
        Tc = T2_phipps(c); tau = Tc - T0
        use_direct = tau != 0                          # as bl_m2o_row.m: Tc == T0 exactly for |x| > 0.6118 (i < 55.4, 73.8-106.2, > 124.6 deg)
    f = true_anomaly(M, e)
    phi = wrap_pi(f - M)                    # equation of the centre, wrapped (the f - M trap)
    g = argp
    da  = G.sy_sp_da(A, e, c, eta, sI, beta, f, g, phi, J2)
    dsp = [fn(A, e, c, eta, sI, beta, f, g, phi, J2) for fn in (G.sy_sp_de, G.sy_sp_edl, G.sy_sp_dI, G.sy_sp_sdh, G.sy_sp_dz)]
    if use_direct:
        Tcp = T2_phipps_deriv(c)
        dlp = [fn(A, e, c, eta, sI, beta, Tc, Tcp, g, J2, J3, J4, J5) for fn in (G.sy_lpp_de, G.sy_lpp_edl, G.sy_lpp_dI, G.sy_lpp_sdh, G.sy_lpp_dz)]
    else:
        dlp = [fn(A, e, c, eta, sI, beta, T0, g, J2, J3, J4, J5) for fn in (G.sy_lp_de, G.sy_lp_edl, G.sy_lp_dI, G.sy_lp_sdh, G.sy_lp_dz)]
    de, edl, dI, sdh, dz = [x + y for x, y in zip(dsp, dlp)]
    # Lyddane recombination (Lyddane 1963, eq. 8)
    ep = e + de
    ao = a + re*da
    eo = np.hypot(ep, edl)
    Mo = np.arctan2(ep*np.sin(M) + edl*np.cos(M), ep*np.cos(M) - edl*np.sin(M))
    p = np.sin(i/2) + np.cos(i/2)*dI/2
    q = sdh/(2*np.cos(i/2))
    io = 2*np.arcsin(min(np.hypot(p, q), 1.0))
    raano = np.arctan2(p*np.sin(raan) + q*np.cos(raan), p*np.cos(raan) - q*np.sin(raan))
    z = M + argp + raan + dz
    argpo = z - Mo - raano
    if mirror:
        io = np.pi - io; raano = -raano
    # keep M on the revolution of the input
    Mo = M + wrap_pi(Mo - M)
    out = np.array([ao, eo, io, raano % TWO_PI, wrap_pi(argpo) % TWO_PI, Mo])
    if strict and not (np.all(np.isfinite(out)) and ao > 0 and eo < 1):
        raise ValueError('bl: the osculating result is not an ellipse')
    return out

def _equ(k):   # (a, e, i, raan, argp, M) -> (a, ex, ey, hx, hy, lambda_M)
    a, e, i, O, w, M = k
    t = np.tan(i/2)
    return np.array([a, e*np.cos(w + O), e*np.sin(w + O), t*np.cos(O), t*np.sin(O), O + w + M])

def _kep(q):
    a, ex, ey, hx, hy, lam = q
    e = np.hypot(ex, ey); i = 2*np.arctan(np.hypot(hx, hy)); O = np.arctan2(hy, hx); pa = np.arctan2(ey, ex)
    return np.array([a, e, i, O, pa - O, lam - pa])

def osc2mean(osc, opt=None):
    """Brouwer mean elements from osculating Keplerian elements: fixed-point iteration (equinoctial form).
    Returns (mean, iterations); same algorithm as bl_osc2mean.m (angle reduction, exit at the round-off level:
    best residual <= 1000 eps kappa and no gain of a factor 4 over 5 iterations; critical band checked on the
    converged mean)."""
    opt = opt or default_options()
    osc = np.array(osc, float)
    if not np.all(np.isfinite(osc)): raise ValueError('bl: osculating elements must be finite')
    if not (osc[0] > 0 and 0 <= osc[1] < 1): raise ValueError('bl: osculating orbit must be elliptic')
    mirror = opt['retrograde'] == 'mirror' and osc[2] > np.pi/2
    o = osc.copy()
    if mirror: o[2] = np.pi - o[2]; o[3] = -o[3]
    o[3] %= TWO_PI; o[4] %= TWO_PI; o[5] = wrap_pi(o[5])
    sub = dict(opt); sub['retrograde'] = 'classical'
    kap = 1/(1 - o[1])
    if o[2] > np.pi/2: kap = kap/(1 + np.cos(o[2]))
    flo = 1e3*EPS*kap
    qo = _equ(o); qm = qo.copy(); bres = np.inf; bq = qm.copy(); hist = []; status = -1
    for it in range(1, opt['maxit'] + 1):
        km = _kep(qm)
        if not km[1] < 1: raise RuntimeError('bl_osc2mean: iterate reached e >= 1')
        r = qo - _equ(mean2osc(km, sub, strict=False)); r[5] = wrap_pi(r[5])
        res = max(abs(r[0])/qo[0], np.max(np.abs(r[1:])))
        if res < bres: bres = res; bq = qm.copy()
        hist.append(bres)
        qm = qm + r
        if res <= opt['tol']: status = 0; break
        if it > 5 and bres <= flo and hist[-1] > hist[-6]/4: status = 1; break
    if status < 0 and bres <= flo: status = 1
    if status < 0: raise RuntimeError('bl_osc2mean: no convergence')
    if status == 1: qm = bq
    m = _kep(qm)
    if mirror: m[2] = np.pi - m[2]; m[3] = -m[3]
    if opt['critical'] == 'brouwer' and abs(1 - 5*np.cos(m[2])**2) < opt['crit_tol']:
        raise ValueError('bl: converged mean inclination inside the critical band; use critical=phipps')
    if opt['retrograde'] == 'classical' and m[2] > 179*np.pi/180:
        raise ValueError('bl: converged mean inclination above 179 deg with retrograde=classical')
    m[3] %= TWO_PI; m[4] %= TWO_PI; m[5] = osc[5] + wrap_pi(m[5] - osc[5])
    return m, it

def secular_rates(mean, opt=None):
    opt = opt or default_options()
    a, e, i = mean[0], mean[1], mean[2]
    if opt['retrograde'] == 'mirror' and i > np.pi/2:
        r = secular_rates([a, e, np.pi - i], opt); return np.array([r[0], r[1], -r[2]])
    A = a/opt['re']; c = np.cos(i); eta = np.sqrt((1 - e)*(1 + e))
    n0 = np.sqrt(opt['mu']/a**3)
    return n0*np.array([1 + G.sy_sec_dsl(A, e, c, eta, opt['J2'], opt['J4']), G.sy_sec_dsg(A, e, c, eta, opt['J2'], opt['J4']),
                        G.sy_sec_dsh(A, e, c, eta, opt['J2'], opt['J4'])])

def propagate(mean0, t, opt=None):
    """Osculating elements at times t [s] after the epoch of mean0."""
    opt = opt or default_options()
    rl, rg, rh = secular_rates(mean0, opt)
    out = []
    for tt in np.atleast_1d(t):
        m = np.array(mean0, float); m[5] += rl*tt; m[4] += rg*tt; m[3] += rh*tt
        out.append(mean2osc(m, opt))
    return np.array(out)

def coe2rv(k, mu):
    a, e, i, O, w, M = k
    E = kepler(M, e); cE, sE = np.cos(E), np.sin(E); eta = np.sqrt((1 - e)*(1 + e)); n = np.sqrt(mu/a**3)
    xp, yp = a*(cE - e), a*eta*sE; den = 1 - e*cE; vx, vy = -a*n*sE/den, a*n*eta*cE/den
    cO, sO, ci, si, cw, sw = np.cos(O), np.sin(O), np.cos(i), np.sin(i), np.cos(w), np.sin(w)
    P = np.array([cO*cw - sO*sw*ci, sO*cw + cO*sw*ci, sw*si]); Q = np.array([-cO*sw - sO*cw*ci, -sO*sw + cO*cw*ci, cw*si])
    return xp*P + yp*Q, vx*P + vy*Q

def rv2coe(r, v, mu):
    r = np.asarray(r, float); v = np.asarray(v, float)
    rn = np.linalg.norm(r); h = np.cross(r, v); hn = np.linalg.norm(h)
    a = 1/(2/rn - v @ v/mu); ev = np.cross(v, h)/mu - r/rn; e = np.linalg.norm(ev)
    i = np.arctan2(np.hypot(h[0], h[1]), h[2]); O = np.arctan2(h[0], -h[1])
    P = np.array([np.cos(O), np.sin(O), 0.0]); Q = np.cross(h/hn, P)
    u = np.arctan2(r @ Q, r @ P); w = np.arctan2(ev @ Q, ev @ P)
    return np.array([a, e, i, O % TWO_PI, w % TWO_PI, mean_anomaly(u - w, e) % TWO_PI])
