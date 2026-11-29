"""Evaluate the rc6 and rc8 Maple-generated mp_*.m in 60-digit arithmetic (mpmath) and compare.
If the two files are the same mathematical expression, they agree to ~1e-55 relative;
their double-precision difference is then rounding only."""
import re, sys, os, random
import mpmath as mpm
mpm.mp.dps = 60
D6, D8 = sys.argv[1], sys.argv[2]
NUM = re.compile(r'(?<![A-Za-z_0-9])(\d+\.\d*e[-+]?\d+|\d+\.\d+|\d+)(?![A-Za-z_0-9])')
def load(path):
    src = open(path, newline='').read().replace('\r', '')
    head = src.splitlines()[0]
    args = [s.strip() for s in head[head.index('(')+1:head.index(')')].split(',')]
    body = []
    for ln in src.splitlines()[1:]:
        s = ln.strip()
        if not s or s.startswith('%') or s == 'end': continue
        s = s.rstrip(';').replace('.*', '*').replace('./', '/').replace('.^', '**')
        s = NUM.sub(lambda m: "mpf('%s')" % m.group(1), s)
        body.append('    ' + s)
    code = 'def F(%s):\n%s\n    return y\n' % (', '.join(args), '\n'.join(body))
    ns = {'mpf': mpm.mpf, 'cos': mpm.cos, 'sin': mpm.sin}
    exec(code, ns)
    return ns['F'], args
random.seed(1)
def point():
    a = mpm.mpf(random.uniform(1.02, 7)); e = mpm.mpf(random.uniform(0, 0.95)); I = mpm.mpf(random.uniform(0, 3.14159))
    eta = mpm.sqrt(1 - e**2)
    return dict(a=a, e=e, c=mpm.cos(I), sI=mpm.sin(I), eta=eta, beta=1/(1+eta),
                T=mpm.mpf(random.gauss(0, 1)), Tc=mpm.mpf(random.gauss(0, 1)), Tcp=mpm.mpf(random.gauss(0, 1)),
                f=mpm.mpf(random.uniform(0, 6.28)), g=mpm.mpf(random.uniform(0, 6.28)), phi=mpm.mpf(random.uniform(-6.28, 6.28)),
                J2=mpm.mpf('1.0826e-3'), J3=mpm.mpf('-2.53e-6'), J4=mpm.mpf('-1.62e-6'), J5=mpm.mpf('-2.3e-7'))
pts = [point() for _ in range(200)]
worst = mpm.mpf(0)
for fn in sorted(os.listdir(D6)):
    if not fn.endswith('.m'): continue
    F6, a6 = load(os.path.join(D6, fn)); F8, a8 = load(os.path.join(D8, fn))
    assert a6 == a8, fn
    r = mpm.mpf(0); ymax = mpm.mpf(0)
    for p in pts:
        y6 = F6(*[p[k] for k in a6]); y8 = F8(*[p[k] for k in a8])
        r = max(r, abs(y6 - y8)); ymax = max(ymax, abs(y6))
    rel = r / ymax
    worst = max(worst, rel)
    print('%-14s 60-digit max |rc6 - rc8| / max |f| = %s' % (fn, mpm.nstr(rel, 3)))
print('worst: %s  (double eps 2.2e-16; 60-digit working precision 1e-60)' % mpm.nstr(worst, 3))
