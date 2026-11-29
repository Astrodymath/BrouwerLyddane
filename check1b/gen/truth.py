"""Reference: Cartesian zonal problem J2..J5, DOP853 rtol 1e-13, atol 1e-12 (km, km/s); EGM2008 constants as in
the BL package (blpy.default_options).  Potential energy sign: P = +(mu/r) sum Jn (Re/r)^n Pn(z/r)."""
import numpy as np
from scipy.integrate import solve_ivp
MU=398600.4415; RE=6378.1363
# J_n = -sqrt(2n+1) Cbar_n0 from the EGM2008 (tide-free) fully normalised coefficients, as bl_options.m and blpy.py
CBAR={2:-0.484165143790815e-3,3:0.957161207093473e-6,4:0.539965866638991e-6,5:0.686702913736681e-7}
JJ={n:-np.sqrt(2.0*n+1)*CBAR[n] for n in (2,3,4,5)}
def _P(n,u):
    if n==2: return 0.5*(3*u*u-1), 3*u
    if n==3: return 0.5*(5*u**3-3*u), 0.5*(15*u*u-3)
    if n==4: return (35*u**4-30*u*u+3)/8, (140*u**3-60*u)/8
    if n==5: return (63*u**5-70*u**3+15*u)/8, (315*u**4-210*u*u+15)/8
def accel(x,J):
    r=np.linalg.norm(x); u=x[2]/r; a=-MU*x/r**3
    for n,Jn in J.items():
        if Jn==0: continue
        k=MU*Jn*RE**n/r**(n+1); Pn,dPn=_P(n,u)
        gu=-u/r*x/r; gu=gu+np.array([0,0,1/r])
        a=a-(Pn*(-(n+1)*k/r)*x/r+k*dPn*gu)
    return a
def potential(x,J):
    r=np.linalg.norm(x,axis=-1); u=x[...,2]/r
    return sum(MU/r*Jn*(RE/r)**n*_P(n,u)[0] for n,Jn in J.items())
def energy(x,X,J):
    return 0.5*np.sum(X*X,-1)-MU/np.linalg.norm(x,axis=-1)+potential(x,J)
def integrate(x0,X0,ts,J,rtol=1e-13,atol=1e-12):
    f=lambda t,y: np.concatenate([y[3:],accel(y[:3],J)])
    s=solve_ivp(f,(ts[0],ts[-1]),np.concatenate([x0,X0]),method='DOP853',t_eval=ts,rtol=rtol,atol=atol)
    return s.y[:3].T, s.y[3:].T
def orbit(a,e,i,Om,om,f):
    p=a*(1-e*e); r=p/(1+e*np.cos(f)); th=om+f
    cO,sO,ci,si=np.cos(Om),np.sin(Om),np.cos(i),np.sin(i)
    Pv=np.array([cO*np.cos(th)-sO*np.sin(th)*ci, sO*np.cos(th)+cO*np.sin(th)*ci, np.sin(th)*si])
    Qv=np.array([-cO*np.sin(th)-sO*np.cos(th)*ci, -sO*np.sin(th)+cO*np.cos(th)*ci, np.cos(th)*si])
    vr=np.sqrt(MU/p)*e*np.sin(f); vt=np.sqrt(MU/p)*(1+e*np.cos(f))
    return r*Pv, vr*Pv+vt*Qv
# test orbits (a km, e, i deg); osculating start Omega=0.3, omega=1.1, f=0.4 rad in every check
CASES={'LEO':(6878.137,0.001,51.6),'SSO':(7078.137,0.001,98.2),'LEOe':(7378.137,0.05,40.0),
       'EQ':(7000.0,1e-5,0.01),'GNSS':(26560.0,0.01,55.0),'GEO':(42164.0,2e-4,0.05),
       'GTO':(24396.0,0.7283,7.0),'MOL':(26600.0,0.74,63.4),'TUN':(42164.0,0.27,63.4),
       'HEO':(70000.0,0.9,30.0)}
EDGE={'E0':(7000.0,0.0,51.6),'I0':(7000.0,0.01,0.0),'E0I0':(7000.0,0.0,0.0),'R179':(7000.0,0.01,179.9),
      'R17999':(7000.0,0.01,179.99),'LYD':(7365.0,0.008,66.69),'R120':(7000.0,0.01,120.0)}
J2,J3,J4,J5=JJ[2],JJ[3],JJ[4],JJ[5]   # aliases (bl_numpy imports these names as defaults; all constants are passed explicitly)
# critical-inclination set (near and at the exact critical inclination)
CRIT={'LEO-63':(7000.0,1e-3,63.4),'LEO-63c':(7000.0,1e-3,63.4349488),'E15-63':(8000.0,0.15,63.0),
      'MOL':(26600.0,0.74,63.4),'TUN':(42164.0,0.27,63.4),'R116':(7000.0,1e-3,116.5650512)}
