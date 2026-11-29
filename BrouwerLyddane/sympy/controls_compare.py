"""controls_compare.py -- controls of the comparison step of run_all.py (step 4: compare_products, with
compare_vectors.py for the seven double-precision vectors).

    python controls_compare.py            (a few seconds; the package is only read)

Each control copies the shipped products into a temporary folder, as if they had been regenerated, changes one
thing on purpose, runs the comparison, and checks the verdict: DIFF where the change must be seen, NEAR where it
is an allowed difference (an undefined angle split differently, one more osc2mean iteration, a revolution in raan).
The first control changes nothing and must give 0 DIFF and 0 NEAR. Prints one line per control and a summary;
exit code 0 when every control gives its expected verdict.
Controls 2-13 are the twelve controls written into README_sympy.md in rc8; controls 14-23 are the holes found by
the referees of rc9 (a shipped file that is not regenerated, Inf and negative a, e >= 1 that crashed the
comparison, a file with no finite row), which rc9 missed.
"""
import io
import os
import shutil
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from run_all import compare_products   # noqa: E402

VEC = os.path.join(PKG, 'tests', 'vectors')


def readnum(p):
    return np.array([[float(x) for x in ln.strip().split(',')] for ln in open(p) if ln.strip()])


def writenum(p, A):
    with open(p, 'w', newline='\n') as fh:
        np.savetxt(fh, A, delimiter=',', fmt='%.17g')


def fresh(tmp):
    """A copy of every shipped product: gen (symbolic/mpmath products) and vec (the seven vectors)."""
    gen, vec = os.path.join(tmp, 'gen'), os.path.join(tmp, 'vec')
    for d in (gen, vec):
        if os.path.isdir(d):
            shutil.rmtree(d)
        os.makedirs(d)
    for f in os.listdir(os.path.join(PKG, 'private')):
        if f.startswith('sy_') and f.endswith('.m'):
            shutil.copy(os.path.join(PKG, 'private', f), gen)
    shutil.copy(os.path.join(HERE, 'pymirror', 'bl_gen_sympy.py'), gen)
    shutil.copy(os.path.join(PKG, 'maple', 'BL_reference_values.mpl'), gen)
    for f in os.listdir(VEC):
        shutil.copy(os.path.join(VEC, f), gen if f.startswith('ref30_') else vec)
    return gen, vec


def edit(vec, name, fun):
    p = os.path.join(vec, name)
    A = readnum(p)
    fun(A)
    writenum(p, A)


def row_where(name, cond):
    A = readnum(os.path.join(VEC, name))
    return int(np.flatnonzero(cond(A))[0])


M2O, O2M, RAT, KEP = 'mean2osc_phipps_mirror.csv', 'osc2mean_phipps_mirror.csv', 'rates_phipps_mirror.csv', 'kepler.csv'
k62 = row_where(M2O, lambda A: (A[:, 7] > 0.5) & (A[:, 7] < 0.7))        # a row with osculating e near 0.62
ke0 = row_where(O2M, lambda A: A[:, 7] < 1e-15)                             # a row with mean e = 0 to rounding
kit = 0


def c_extra_it(n):
    def f(A):
        A[kit, 12] += n
    return f


CONTROLS = [  # (name, expected 'SAME'/'NEAR'/'DIFF', change(gen, vec))
    ('nothing changed', 'SAME', lambda g, v: None),
    ('osculating a x (1 + 1e-10), one row', 'DIFF', lambda g, v: edit(v, M2O, lambda A: A.__setitem__((5, 6), A[5, 6]*(1 + 1e-10)))),
    ('osculating M + 1e-9 rad, one row', 'DIFF', lambda g, v: edit(v, M2O, lambda A: A.__setitem__((5, 11), A[5, 11] + 1e-9))),
    ('argp + 1 and M - 1 at an osculating e in (0.5, 0.7)', 'DIFF',
     lambda g, v: edit(v, M2O, lambda A: (A.__setitem__((k62, 10), A[k62, 10] + 1), A.__setitem__((k62, 11), A[k62, 11] - 1)))),
    ('one rate x (1 + 1e-10)', 'DIFF', lambda g, v: edit(v, RAT, lambda A: A.__setitem__((3, 7), A[3, 7]*(1 + 1e-10)))),
    ('an input moved by one ulp', 'DIFF', lambda g, v: edit(v, M2O, lambda A: A.__setitem__((7, 0), np.nextafter(A[7, 0], np.inf)))),
    ('a valid flag flipped', 'DIFF', lambda g, v: edit(v, 'mean2osc_brouwer_classical.csv', lambda A: A.__setitem__((0, 12), 1 - A[0, 12]))),
    ('a row of elements made NaN', 'DIFF', lambda g, v: edit(v, M2O, lambda A: A.__setitem__((9, slice(6, 12)), np.nan))),
    ('Kepler E + 1e-11', 'DIFF', lambda g, v: edit(v, KEP, lambda A: A.__setitem__((20, 2), A[20, 2] + 1e-11))),
    ('two extra osc2mean iterations', 'DIFF', lambda g, v: edit(v, O2M, c_extra_it(2))),
    ('one extra osc2mean iteration (allowed)', 'NEAR', lambda g, v: edit(v, O2M, c_extra_it(1))),
    ('raan + 2 pi (allowed: same orbit)', 'NEAR', lambda g, v: edit(v, M2O, lambda A: A.__setitem__((5, 9), A[5, 9] + 2*np.pi))),
    ('argp + 0.5, M - 0.5 at mean e < 1e-15 (allowed: undefined split)', 'NEAR',
     lambda g, v: edit(v, O2M, lambda A: (A.__setitem__((ke0, 10), A[ke0, 10] + 0.5), A.__setitem__((ke0, 11), A[ke0, 11] - 0.5)))),
    ('a vector not regenerated (file deleted)', 'DIFF', lambda g, v: os.remove(os.path.join(v, KEP))),
    ('a ref30 file not regenerated (file deleted)', 'DIFF', lambda g, v: os.remove(os.path.join(g, 'ref30_t2.csv'))),
    ('a sy_*.m file not regenerated (file deleted)', 'DIFF', lambda g, v: os.remove(os.path.join(g, 'sy_lp_de.m'))),
    ('an extra regenerated vector', 'DIFF', lambda g, v: shutil.copy(os.path.join(v, KEP), os.path.join(v, 'extra.csv'))),
    ('osculating a -> -a', 'DIFF', lambda g, v: edit(v, M2O, lambda A: A.__setitem__((5, 6), -A[5, 6]))),
    ('osculating a -> +Inf', 'DIFF', lambda g, v: edit(v, M2O, lambda A: A.__setitem__((5, 6), np.inf))),
    ('osculating e -> +Inf', 'DIFF', lambda g, v: edit(v, M2O, lambda A: A.__setitem__((5, 7), np.inf))),
    ('osculating e -> 1.5 (crashed the rc9 comparison)', 'DIFF', lambda g, v: edit(v, M2O, lambda A: A.__setitem__((5, 7), 1.5))),
    ('mean a -> -a (osc2mean)', 'DIFF', lambda g, v: edit(v, O2M, lambda A: A.__setitem__((4, 6), -A[4, 6]))),
    ('mean raan -> -Inf (osc2mean)', 'DIFF', lambda g, v: edit(v, O2M, lambda A: A.__setitem__((4, 9), -np.inf))),
]


def main():
    nbad = 0
    tmp = tempfile.mkdtemp(prefix='bl_controls_')
    try:
        for j, (name, want, change) in enumerate(CONTROLS, 1):
            gen, vec = fresh(tmp)
            change(gen, vec)
            buf = io.StringIO()
            nd = compare_products(gen, vec, install=False, out=lambda s: buf.write(s + '\n'))
            lines = buf.getvalue().splitlines()
            nnear = sum(ln.startswith('NEAR') for ln in lines)
            got = 'DIFF' if nd > 0 else ('NEAR' if nnear > 0 else 'SAME')
            ok = got == want
            nbad += not ok
            why = [ln for ln in lines if ln.startswith(got)][:1] if got != 'SAME' else []
            print('%-4s %2d  %-62s expected %-4s got %-4s %s' % ('PASS' if ok else 'FAIL', j, name, want, got,
                                                                 ('| ' + why[0][:110]) if why else ''))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print('\ncontrols_compare: %d of %d controls give the expected verdict%s' % (
        len(CONTROLS) - nbad, len(CONTROLS), '' if nbad == 0 else ' -- %d FAIL' % nbad))
    sys.exit(0 if nbad == 0 else 1)


if __name__ == '__main__':
    main()
