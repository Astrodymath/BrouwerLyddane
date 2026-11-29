"""sy_6_refvals.py -- 30-digit reference values of the sympy derivation at one test point, written as a Maple file
(BL_reference_values.mpl) that the Maple worksheets read for their cross-checks (Maple result = sympy result).

Usage: python sy_6_refvals.py OUTDIR
"""
import os
import pickle
import sys
import sympy as sp
from sy_lib import a, c, eta, dL, dG, dH, summary

outd = sys.argv[1] if len(sys.argv) > 1 else 'gen'
print('\n==== sy_6: reference values for the Maple worksheets -> %s ====' % outd, flush=True)
d1 = pickle.load(open('sy_1.pkl', 'rb'))
d2 = pickle.load(open('sy_2.pkl', 'rb'))
d3 = pickle.load(open('sy_3.pkl', 'rb'))
d4 = pickle.load(open('sy_4.pkl', 'rb'))
W = d1['W1']
syms = {}
for obj in [d2['H2s'], d2['Sst'], W] + list(d4['SP'].values()):
    for s_ in obj.free_symbols:
        syms[s_.name] = s_
R = sp.Rational
pt = {'a': 2, 'e': R(3, 10), 'c': R(1, 3), 'f': R(7, 10), 'g': R(11, 10), 'l': R(1, 2), 'J2': R(1, 1000),
      'J3': R(-2, 10**6), 'J4': R(-3, 2*10**6), 'J5': R(-2, 10**7)}
sub = {syms[k]: v for k, v in pt.items() if k in syms}


def val(x):
    return sp.N(x.subs(sub), 30)


P = d2['parts']
V2bar = d1['V2bar']
out = {'W1': val(W), 'H2s_J2sq': val(P['A'] + P['B'] + P['C']), 'avgV3': val(P['V3']), 'avgV4': val(P['V4']),
       'avgV5': val(P['V5']), 'H2sec': val(d2['H2sec']), 'Sst': val(d2['Sst']), 'K2_LHD': val(d3['K2_J2'])}
Hss = -1/(2*a) + V2bar + d2['H2sec']
n0 = a**R(-3, 2)
for k, v in dict(dsl=dL(Hss)/n0 - 1, dsg=dG(Hss)/n0, dsh=dH(Hss)/n0).items():
    out[k] = val(v.subs({syms['J3']: 0, syms['J5']: 0}) if 'J3' in syms else v)
for grp in ('SP', 'LP'):
    for k, v in d4[grp].items():
        out[grp + '_' + k] = val(v)
lines = ['# Reference values from the sympy derivation (sympy/sy_1 ... sy_4), 30 digits, at the test point',
         '# a = 2, e = 3/10, c = cos(i) = 1/3, f = 7/10, g = 11/10, l = 1/2, J2 = 1/1000, J3 = -2e-6, J4 = -1.5e-6, '
         'J5 = -2e-7 (mu = Re = 1)',
         'TP := [a = 2, e = 3/10, c = 1/3, f = 7/10, g = 11/10, l = 1/2, J2 = 1/1000, J3 = -2/10^6, J4 = -3/(2*10^6), '
         'J5 = -2/10^7]:']
for k, v in out.items():
    lines.append('REF_%s := %s:' % (k, sp.sstr(v)))
os.makedirs(outd, exist_ok=True)
open(os.path.join(outd, 'BL_reference_values.mpl'), 'w', newline='\n').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
summary('sy_6')
