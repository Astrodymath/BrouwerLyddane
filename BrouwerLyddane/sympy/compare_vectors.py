"""compare_vectors.py -- numerical comparison of the seven double-precision test vectors of the Python mirror,
../tests/vectors/{kepler, mean2osc_*, osc2mean_phipps_mirror, rates_phipps_mirror}.csv, with regenerated ones.

Used by run_all.py (step 4). Also runs on its own, on a folder of regenerated vectors:

    python compare_vectors.py NEWDIR [OLDDIR]        (OLDDIR: default ../tests/vectors)

numpy's sin, cos and exp may differ in the last bit between platforms, so these files are compared numerically,
column block by column block, with a criterion that means something for each kind of column (TOL = 1e-12):

  elements    six Keplerian elements (a, e, i, raan, argp, M), compared through the Cartesian state, as the MATLAB
              tests T2 and T3 do (their statediff): per row |[r1 - r2, (v1 - v2)|r2|/|v2|]| / |r2| <= TOL. At
              e = 0, i = 0 or i = pi the separate angles are undefined (only argp + M, or raan +- argp, are
              defined), and a last-bit difference can split them differently. Found in the first Windows run
              (26 Nov 2026): 59 of the 120 rows of osc2mean_phipps_mirror.csv, all with mean e = 0, i = 0 or
              i = pi, had other angles, and the same Cartesian states to 5.4e-15.
  rates       secular rates, relative: |new - old| / |old| <= TOL (0 against 0 passes).
  kepler E    eccentric anomaly [rad]: |new - old| / max(1, |old|) <= TOL.
  inputs      the inputs of the generator (fixed lists or numpy's seeded generator) and the valid flags: identical.
  iterations  osc2mean iteration counts: may differ by 1 (a last-bit difference can move the last residual across
              the tolerance; check 1B C4 allows the same between MATLAB and Python).

Every file: the same pattern of NaN values (a row of elements is either all NaN, for a state the generator marks
invalid, or all finite), no Inf anywhere, and in every finite row of elements a > 0 and 0 <= e < 1 on both sides.
The set of files is compared in both directions: each of the seven files must be regenerated and shipped, and no
other file may appear. A file whose comparison raises an exception is a DIFF. Prints one line per file, SAME
(byte-identical), NEAR or DIFF, and returns the number of DIFF files. Elements are turned into Cartesian states with
coe2rv of the Python mirror (pymirror/blpy.py, the same algorithm as bl_coe2rv.m; it does not use the generated
functions). The controls of this comparison (files changed on purpose, each of which must give DIFF or NEAR as
stated): controls_compare.py.
"""
import filecmp
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'pymirror'))
import blpy as B   # noqa: E402

TOL = 1e-12
MU = B.default_options()['mu']
LAYOUT = {   # file -> list of (kind, columns); 'elements' takes the six columns starting at the given one
    'kepler.csv': [('inputs', [0, 1]), ('kepler E', [2])],
    'osc2mean_phipps_mirror.csv': [('elements', 0), ('elements', 6), ('iterations', [12])],
    'rates_phipps_mirror.csv': [('inputs', list(range(6))), ('rates', [6, 7, 8])],
}
for crit in ('brouwer', 'phipps'):
    for retro in ('classical', 'mirror'):
        LAYOUT['mean2osc_%s_%s.csv' % (crit, retro)] = [('inputs', list(range(6))), ('elements', 6), ('inputs', [12])]


EXPECTED = sorted(LAYOUT)   # the seven files


def readnum(p):
    rows = [[float(x) for x in line.strip().split(',')] for line in open(p) if line.strip()]
    return np.array(rows)


def statediff_rows(K1, K2):
    """Per row |[r1 - r2, (v1 - v2)|r2|/|v2|]| / |r2| (rows finite and elliptic on both sides)."""
    d = np.zeros(len(K1))
    for k, (a, b) in enumerate(zip(K1, K2)):
        r1, v1 = B.coe2rv(a, MU)
        r2, v2 = B.coe2rv(b, MU)
        s = np.linalg.norm(r2)/np.linalg.norm(v2)
        d[k] = np.linalg.norm(np.concatenate([r1 - r2, (v1 - v2)*s]))/np.linalg.norm(r2)
    return d


def compare_file(new, old):
    """(ok, text) for one regenerated file against the shipped one; an exception is a DIFF, with its text."""
    try:
        return _compare_file(new, old)
    except Exception as ex:   # noqa: BLE001 -- any failure of the comparison must give a DIFF line, not a crash
        return False, 'the comparison failed: %s: %s' % (type(ex).__name__, ex)


def _compare_file(new, old):
    name = os.path.basename(new)
    if name not in LAYOUT:
        return False, 'no comparison rule for this file'
    A, Bm = readnum(new), readnum(old)
    if A.shape != Bm.shape:
        return False, 'shapes differ: %s against %s' % (A.shape, Bm.shape)
    if np.any(np.isinf(A)) or np.any(np.isinf(Bm)):
        return False, 'Inf in the %s file' % ('regenerated' if np.any(np.isinf(A)) else 'shipped')
    if not np.array_equal(np.isnan(A), np.isnan(Bm)):
        return False, 'NaN patterns differ'
    ok, parts = True, []
    for kind, cols in LAYOUT[name]:
        if kind == 'elements':
            c = list(range(cols, cols + 6))
            U, V = A[:, c], Bm[:, c]
            fin = np.all(np.isfinite(U), axis=1)
            if not np.array_equal(fin, ~np.all(np.isnan(U), axis=1)):
                return False, 'a row of elements %d-%d is partly NaN' % (c[0] + 1, c[-1] + 1)
            if not np.any(fin):
                return False, 'elements %d-%d: no finite row to compare' % (c[0] + 1, c[-1] + 1)
            for W, side in ((U, 'regenerated'), (V, 'shipped')):
                bad = fin & ~((W[:, 0] > 0) & (W[:, 1] >= 0) & (W[:, 1] < 1))
                if np.any(bad):
                    return False, 'elements %d-%d, %s file, row %d: not an ellipse (a = %g, e = %g)' % (
                        c[0] + 1, c[-1] + 1, side, np.argmax(bad) + 1, W[np.argmax(bad), 0], W[np.argmax(bad), 1])
            w = float(np.max(statediff_rows(U[fin], V[fin])))
            good = w <= TOL
            parts.append('elements %d-%d via the Cartesian state %.1e (%d rows)' % (c[0] + 1, c[-1] + 1, w, int(fin.sum())))
        elif kind == 'rates':
            u, v = A[:, cols], Bm[:, cols]
            if not np.all(np.isfinite(u)):
                return False, 'non-finite rates'
            q = np.where(v != 0, np.abs(u - v)/np.where(v != 0, np.abs(v), 1.0), np.where(u == 0, 0.0, np.inf))
            w = float(np.max(q))
            good = w <= TOL
            parts.append('rates relative %.1e' % w)
        elif kind == 'kepler E':
            u, v = A[:, cols], Bm[:, cols]
            if not np.all(np.isfinite(u)):
                return False, 'non-finite E'
            w = float(np.max(np.abs(u - v)/np.maximum(1.0, np.abs(v))))
            good = w <= TOL
            parts.append('E %.1e (absolute for |E| <= 1 rad, relative above)' % w)
        elif kind == 'inputs':
            good = np.array_equal(A[:, cols], Bm[:, cols], equal_nan=True)
            parts.append('inputs %s' % ('identical' if good else 'DIFFER'))
        elif kind == 'iterations':
            u, v = A[:, cols], Bm[:, cols]
            if not (np.all(np.isfinite(u)) and np.all(u == np.round(u))):
                return False, 'iteration counts not finite integers'
            w = float(np.max(np.abs(u - v)))
            good = w <= 1
            parts.append('iterations max |diff| %d' % w)
        ok = ok and good
    return ok, ', '.join(parts)


def compare_dir(newdir, olddir, pkg=None, out=print):
    """Compare the seven vectors of newdir with olddir, the sets in both directions; prints SAME/NEAR/DIFF lines;
    returns the number of DIFF files. In olddir the 30-digit references ref30_*.csv are not part of this set."""
    nbad = 0
    newn = {f for f in os.listdir(newdir) if f.endswith('.csv')}
    oldn = {f for f in os.listdir(olddir) if f.endswith('.csv') and not f.startswith('ref30_')}
    for name in sorted(newn | oldn | set(EXPECTED)):
        new, old = os.path.join(newdir, name), os.path.join(olddir, name)
        rel = os.path.relpath(old, pkg) if pkg else name
        if name not in newn:
            ok, text = False, 'not regenerated (the shipped file was not reproduced)'
        elif name not in oldn:
            ok, text = False, 'no shipped file'
        elif name not in LAYOUT:
            ok, text = False, 'not one of the seven vectors (no comparison rule)'
        elif filecmp.cmp(new, old, shallow=False):
            out('SAME  %s' % rel)
            continue
        else:
            ok, text = compare_file(new, old)
        out('%s  %s (numerically: %s)' % ('NEAR' if ok else 'DIFF', rel, text))
        nbad += 0 if ok else 1
    return nbad


if __name__ == '__main__':
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    olddir = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(HERE), 'tests', 'vectors')
    nb = compare_dir(sys.argv[1], olddir)
    print('\ncompare_vectors: %s' % ('every vector reproduced' if nb == 0 else '%d file(s) differ' % nb))
    sys.exit(0 if nb == 0 else 1)
