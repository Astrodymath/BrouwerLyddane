"""run_all.py -- regenerate, from scratch, every file of the package that the sympy derivation produces, and compare
it with the file shipped in the package.

Usage (from any folder):   python run_all.py [WORKDIR] [--install]
  WORKDIR    folder for the intermediate files (default: work/ next to this script); it is emptied first
  --install  copy the regenerated files over the shipped ones (only when every step passed), the NEAR vectors
             included

Steps
  1. sy_1 ... sy_7 in WORKDIR (each prints PASS/FAIL lines and a summary; a FAIL stops the run):
       sy_1 W1, sy_2 H2* and S*, sy_3 Lie-Hori-Deprit, sy_4 Lyddane quantities and conditioning,
       sy_5 generated code, sy_6 30-digit values for the Maple worksheets, sy_7 hand-written parts and the
       30-digit references of the MATLAB test T8.
  2. the Python mirror (pymirror/make_vectors.py, run with the regenerated bl_gen_sympy.py): the test vectors of
     the MATLAB tests T1 to T7.
  3. check_bl7_logic.py: the logic of the Maple worksheet BL_7 (Part 6), run on the regenerated references.
  4. comparison with the shipped files:
       byte for byte: ../private/sy_*.m (19), pymirror/bl_gen_sympy.py, ../maple/BL_reference_values.mpl,
                      ../tests/vectors/ref30_*.csv (13). These are exact symbolic or mpmath products; they do not
                      depend on the platform (their values come from sympy and mpmath, and every script writes them
                      with Unix line endings on every platform). The one use of the C library is in sy_7, which
                      calls math.cos and math.expm1 to make the package's direct/T-form decision for the states of
                      ref30_mean2osc_*.csv in double, as bl_m2o_row.m does; sy_7 checks that no state lies where
                      that decision could depend on the last bit (0.598 < |x| < 0.612).
       numerically:   ../tests/vectors/{kepler, mean2osc_*, osc2mean_*, rates_*}.csv (7), computed in double by
                      numpy, whose sin/cos/exp may differ in the last bit between platforms, by compare_vectors.py:
                      element columns through the Cartesian state (as the MATLAB tests T2, T3), rates relative,
                      each <= 1e-12; inputs and flags identical; osc2mean iteration counts within 1; same NaN
                      pattern (reported; byte-identical on the author's machine).
Every subprocess runs with PYTHONHASHSEED=0. Tested with Python 3.13, sympy 1.14.0, mpmath 1.3.0, numpy 2.5.
Exit code 0 when everything passed and every file is identical (or installed).
"""
import filecmp
import glob
import os
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.dirname(HERE)
env = dict(os.environ, PYTHONHASHSEED='0')


def run(script, argv, cwd, log):
    print('---- %s' % os.path.basename(script), flush=True)
    t = time.time()
    with open(log, 'w') as fh:
        p = subprocess.Popen([sys.executable, script] + argv, cwd=cwd, env=env, stdout=subprocess.PIPE,
                             stderr=subprocess.STDOUT, text=True)
        tail = []
        for line in p.stdout:
            fh.write(line)
            tail = (tail + [line.rstrip()])[-3:]
            if line.startswith('FAIL') or line.startswith('Traceback'):
                print(line.rstrip(), flush=True)
        p.wait()
    for line in tail:
        print('     ' + line, flush=True)
    print('     (%.0f s, log %s)' % (time.time() - t, log), flush=True)
    if p.returncode != 0:
        print('\n*** %s failed (exit code %d): see %s. Nothing compared, nothing installed.' % (script, p.returncode, log))
        sys.exit(1)


def compare_products(gen, vec, pkg=PKG, install=False, out=print):
    """Step 4: compare the regenerated products (gen: symbolic and mpmath products; vec: the seven double vectors)
    with the shipped ones. Every class is compared as a set, in both directions: a shipped file that the
    regeneration no longer writes is a DIFF, and so is a regenerated file without a shipped counterpart.
    Returns the number of DIFF lines. (Also used by controls_compare.py.)"""
    here = os.path.join(pkg, 'sympy')
    nbad = 0
    out('\n---- comparison with the shipped files')
    classes = [  # (regenerated folder, shipped folder, file pattern, expected number)
        (gen, os.path.join(pkg, 'private'), 'sy_*.m', 19),
        (gen, os.path.join(here, 'pymirror'), 'bl_gen_sympy.py', 1),
        (gen, os.path.join(pkg, 'maple'), 'BL_reference_values.mpl', 1),
        (gen, os.path.join(pkg, 'tests', 'vectors'), 'ref30_*.csv', 13)]
    for newdir, olddir, pat, n_exp in classes:
        newn = {os.path.basename(p) for p in glob.glob(os.path.join(newdir, pat))}
        oldn = {os.path.basename(p) for p in glob.glob(os.path.join(olddir, pat))}
        if len(newn) != n_exp or len(oldn) != n_exp:
            out('DIFF  %s: %d regenerated and %d shipped files, %d expected' % (pat, len(newn), len(oldn), n_exp))
            nbad += 1
        for name in sorted(newn | oldn):
            new, old = os.path.join(newdir, name), os.path.join(olddir, name)
            rel = os.path.relpath(old, pkg)
            if name not in newn:
                out('DIFF  %s (not regenerated: the shipped file was not reproduced)' % rel)
                nbad += 1
                continue
            same = name in oldn and filecmp.cmp(new, old, shallow=False)
            out('%s  %s%s' % ('SAME' if same else 'DIFF', rel, '' if name in oldn else ' (no shipped file)'))
            if not same:
                nbad += 1
                if install:
                    shutil.copy(new, old)
                    out('      installed')
    # the seven double-precision vectors: numerically, by compare_vectors.py (elements through the Cartesian state)
    sys.path.insert(0, here)
    from compare_vectors import compare_dir   # noqa: E402
    olddir = os.path.join(pkg, 'tests', 'vectors')
    nbad += compare_dir(vec, olddir, pkg=pkg, out=out)
    if install:   # a NEAR vector is installed too, so that the shipped set is exactly the regenerated one
        for new in sorted(glob.glob(os.path.join(vec, '*.csv'))):
            old = os.path.join(olddir, os.path.basename(new))
            if not (os.path.isfile(old) and filecmp.cmp(new, old, shallow=False)):
                shutil.copy(new, olddir)
                out('      installed %s' % os.path.basename(new))
    return nbad


def main():
    args = [x for x in sys.argv[1:] if not x.startswith('--')]
    install = '--install' in sys.argv
    work = os.path.abspath(args[0]) if args else os.path.join(HERE, 'work')
    gen = os.path.join(work, 'gen')
    mirror = os.path.join(work, 'mirror')
    vec = os.path.join(work, 'vectors')
    if os.path.isdir(work):
        shutil.rmtree(work)
    for d in (work, gen, mirror, vec):
        os.makedirs(d)
    t0 = time.time()
    # 1. the derivation
    for k, name in enumerate(['sy_1_shortperiod', 'sy_2_secondorder', 'sy_3_lhd', 'sy_4_lyddane', 'sy_5_codegen',
                              'sy_6_refvals', 'sy_7_assembly'], 1):
        run(os.path.join(HERE, name + '.py'), [gen] if k >= 5 else [], work, os.path.join(work, name + '.log'))
    # 2. the Python mirror, with the regenerated functions
    for f_ in ('blpy.py', 'make_vectors.py'):
        shutil.copy(os.path.join(HERE, 'pymirror', f_), mirror)
    shutil.copy(os.path.join(gen, 'bl_gen_sympy.py'), mirror)
    run(os.path.join(mirror, 'make_vectors.py'), [vec], mirror, os.path.join(work, 'make_vectors.log'))
    # 3. the logic of BL_7
    run(os.path.join(HERE, 'check_bl7_logic.py'), [gen, work], work, os.path.join(work, 'check_bl7_logic.log'))
    # 4. comparison
    nbad = compare_products(gen, vec, install=install)
    print('\nrun_all: %s in %.0f s' % ('every step passed, every shipped file reproduced' if nbad == 0 else
                                       '%d file(s) differ%s' % (nbad, ' (installed)' if install else ''), time.time() - t0))
    sys.exit(0 if nbad == 0 or install else 1)


if __name__ == '__main__':
    main()
