"""Reference vectors for the MATLAB tests, from the Python mirror (blpy.py + sympy-generated functions)."""
import numpy as np, blpy as B, os, sys
out=sys.argv[1]; os.makedirs(out,exist_ok=True)
def save(name,rows):  # Unix line endings on every platform, so the file can match the shipped one byte for byte
    with open(os.path.join(out,name),'w',newline='\n') as fh:
        np.savetxt(fh,np.array(rows),delimiter=',',fmt='%.17g')
rng=np.random.default_rng(20261124)
cases=[]
while len(cases)<300:
    a=rng.uniform(6700,45000); e=rng.choice([0.0,rng.uniform(0,0.01),rng.uniform(0,0.85)])
    i=rng.choice([0.0,np.pi,rng.uniform(0,np.pi),rng.uniform(np.radians(60),np.radians(67)),rng.uniform(np.radians(179),np.pi)])
    if a*(1-e)<6650: continue
    cases.append([a,e,i]+list(rng.uniform(0,2*np.pi,3)))
cases=np.array(cases)
for crit in ('brouwer','phipps'):
    for retro in ('classical','mirror'):
        opt=B.default_options(); opt.update(critical=crit,retrograde=retro)
        rows=[]
        for m in cases:
            try: o=B.mean2osc(m,opt); flag=1
            except Exception: o=np.full(6,np.nan); flag=0
            if flag and not np.all(np.isfinite(o)): flag=0
            rows.append(np.concatenate([m,o,[flag]]))
        save('mean2osc_%s_%s.csv'%(crit,retro),rows)
        print(crit,retro,'valid',int(sum(r[-1] for r in rows)),'of',len(rows))
# osc -> mean (phipps + mirror: valid everywhere)
opt=B.default_options(); opt.update(critical='phipps',retrograde='mirror'); rows=[]
for m in cases[:120]:
    o=B.mean2osc(m,opt); mm,it=B.osc2mean(o,opt); rows.append(np.concatenate([o,mm,[it]]))
save('osc2mean_phipps_mirror.csv',rows)
rows=[]
for m in cases[:120]:
    rows.append(np.concatenate([m,B.secular_rates(m,opt)]))
save('rates_phipps_mirror.csv',rows)
rows=[]
for M in [0.0,1e-12,-1e-12,0.5,-0.5,3.0,np.pi-1e-12,-np.pi,10.0,-25.0,1e3]:
    for e in [0.0,1e-9,0.1,0.5,0.9,0.99,0.999999]:
        rows.append([M,e,B.kepler(M,e)])
save('kepler.csv',rows)
print('written to',out)
