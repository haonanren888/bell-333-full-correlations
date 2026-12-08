"""Replay the Bell witnesses and the two special-orbit proofs using Python 3."""
import csv
import hashlib
import json
import math
import statistics
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / 'data' / 'quantum'
REPS = ROOT / 'data' / 'classical' / 'reps.txt'
REPS_SHA = 'd7bdfe9a390eb3516e010f3e2795b1e4c7cb5bfd24d7c7f74a441251af27e0fb'
XYZ = list(product(range(3), repeat=3))
PHASE_COLUMNS = [f'{p}{i}' for p in 'abc' for i in range(3)]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(name):
    return json.loads((DATA / name).read_text(encoding='utf-8'))


def representatives():
    b = REPS.read_bytes()
    require(hashlib.sha256(b).hexdigest() == REPS_SHA, 'representative table hash')
    rows = [list(map(int, line.split())) for line in b.splitlines()]
    require([r[0] for r in rows] == list(range(1, 1192)), 'representative IDs')
    require(all(len(r) == 30 and r[1] > 0 for r in rows), 'representative format')
    return rows


def classical(row):
    return max(sum(c * v[x] * v[3+y] * v[6+z] for c, (x,y,z) in zip(row[3:], XYZ))
               for v in product((-1,1), repeat=9))


def numerical(rows):
    with (DATA / 'ghz-witnesses.csv').open(newline='', encoding='utf-8') as f:
        entries = list(csv.DictReader(f))
    require(len(entries) == len(rows), 'witness count')
    ratios, errors = [], []
    for row, w in zip(rows, entries):
        oid, local, _, *coeff = row
        a = [float(w[k]) for k in PHASE_COLUMNS]
        require(int(w['orbit']) == oid and int(w['local_bound']) == local, 'witness row')
        v = math.fsum(c * math.cos(a[x] + a[3+y] + a[6+z]) for c,(x,y,z) in zip(coeff, XYZ))
        ratio = v / local
        dv, dr = abs(v-float(w['ghz_value'])), abs(ratio-float(w['ratio']))
        require(dv < 5.1e-7 and dr < 5.1e-7, f'rounded GHZ value or ratio in orbit {oid}')
        ratios.append(ratio)
        errors.append(max(dv, dr))
    require(abs(ratios[0]-1) < 1e-6 and min(ratios[1:]) > 1+1e-6, 'GHZ violation count')
    return {'witnesses':len(ratios), 'violations_at_tolerance_1e-6':len(ratios)-1,
            'smallest_nontrivial_ratio':min(ratios[1:]), 'median_ratio':statistics.median(ratios),
            'ratios_within_1e-6_of_two':sum(abs(r-2) < 1e-6 for r in ratios),
            'largest_discrepancy_from_rounded_columns': max(errors)}


def orbit2(row, witness):
    # Expand U(C1+C2) + V(C1-C2), in the order of the classical table.
    oid, local, _, *coeff = row
    u = {(0,1):1, (2,1):1, (2,2):1, (0,2):-1}
    v = {(1,0):-2}
    expected = [int(z in (1,2))*u.get((x,y),0) + (int(z==1)-int(z==2))*v.get((x,y),0)
                for x,y,z in XYZ]
    require(oid == witness['orbit'] == 2 and coeff == expected, 'orbit 2 decomposition')
    require(classical(row) == local == 4, 'orbit 2 classical bound')
    phases = witness['phases']
    require(len(phases) == 3 and all(len(p) == 3 for p in phases), 'orbit 2 phases')
    for p in phases:
        for re, im, d in p:
            require(all(type(n) is int for n in (re,im,d)) and d>0 and abs(re)+abs(im)==d,
                    'non-unit algebraic phase')
    # Accumulate sqrt(6) times the GHZ score as a sum of integer multiples of
    # square-free radicals. The real part of a complex triple has four terms.
    total = Counter()
    for coef,(x,y,z) in zip(coeff,XYZ):
        p,q,r = phases[0][x],phases[1][y],phases[2][z]
        d = p[2]*q[2]*r[2]
        require(6 % d == 0, 'unexpected algebraic phase denominator')
        for i,j,k,s in [(0,0,0,1),(0,1,1,-1),(1,0,1,-1),(1,1,0,-1)]:
            n = p[i]*q[j]*r[k]*(6//d)
            if n:
                m = max(h for h in range(1,math.isqrt(abs(n))+1) if abs(n)%(h*h)==0)
                total[abs(n)//(m*m)] += coef*s*(1 if n>0 else -1)*m
    # 12 sqrt(2) / sqrt(6) = 4 sqrt(3). The operator inequality gives
    # the squared upper bound (8+4)*4 = 48, as derived in the accompanying text.
    require({r:c for r,c in total.items() if c} == {2:12}, 'orbit 2 exact GHZ score')
    require(F(12**2 * 2, 6) == (8+4)*4, 'orbit 2 upper and lower bounds differ')
    return {'local_bound':local, 'attained':'4*sqrt(3)', 'normalized_optimum':'sqrt(3)'}


def positive(matrix):
    require(len(matrix) == 12 and all(len(r)==12 for r in matrix), 'SOS matrix shape')
    require(all(type(x) is int for r in matrix for x in r), 'SOS matrix entries')
    require(all(matrix[i][j]==matrix[j][i] for i in range(12) for j in range(i)),
            'SOS matrix symmetry')
    # Exact symmetric elimination. Each positive pivot splits off a positive
    # square. The trailing block is the Schur complement of that pivot.
    a = [list(map(F,r)) for r in matrix]
    for k in range(12):
        require(a[k][k] > 0, 'SOS matrix not positive definite')
        for i in range(k+1,12):
            factor = a[i][k]/a[k][k]
            for j in range(k+1,12):
                a[i][j] -= factor*a[k][j]


def cut_words(site):
    p,q = [s for s in range(3) if s != site]
    return [[(site,x)] for x in range(3)] + [[(p,x),(q,y)] for x,y in product(range(3), repeat=2)]


def monomial(left,right):
    seq = [[],[],[]]
    for party, setting in left[::-1] + right:
        w = seq[party]
        if w and w[-1] == setting:
            w.pop()
        else:
            w.append(setting)
    return tuple(tuple(w) for w in seq)


def sos_upper(coeff, cert):
    den, blocks = cert['denominator'], cert['slack_numerators']
    require(cert['orbit']==3 and type(den) is int and den>0 and len(blocks)==3, 'SOS input')
    terms = Counter()
    for site, m in enumerate(blocks):
        positive(m)
        words = cut_words(site)
        for i,j in product(range(12), repeat=2):
            terms[monomial(words[i],words[j])] += m[i][j]
    identity = ((),(),())
    constant = terms.pop(identity)
    expected = {((x,),(y,),(z,)):-den*c for c,(x,y,z) in zip(coeff,XYZ) if c}
    require({w:v for w,v in terms.items() if v} == expected, 'SOS operator identity')
    return F(constant,den)


def rational_ghz(coeff, witness):
    nums, den = witness['half_tangent_numerators'], witness['half_tangent_denominator']
    require(witness['orbit']==3 and len(nums)==9 and all(type(i) is int for i in nums)
            and type(den) is int and den>0, 'GHZ rational witness format')
    phases = []
    for n in nums:
        t = F(n,den)
        a,b = (1-t*t)/(1+t*t), 2*t/(1+t*t)
        require(a*a+b*b==1, 'GHZ unit circle')
        phases.append((a,b))
    value = 0
    for c,(x,y,z) in zip(coeff,XYZ):
        a,b = phases[x]
        d,e = phases[3+y]
        f,g = phases[6+z]
        value += c*((a*d-b*e)*f-(a*e+b*d)*g)
    return value


def orbit3(row):
    oid, local, _, *coeff = row
    require(oid==3 and classical(row)==local==8, 'orbit 3 classical bound')
    lo = rational_ghz(coeff, read('orbit3-ghz.json')) / local
    hi = sos_upper(coeff, read('orbit3-sos.json')) / local
    reported = read('orbit3-bounds.json')
    require(reported['orbit']==oid and reported['classical_bound']==local, 'bound identification')
    require(lo==F(reported['lower_exact_normalized']) and hi==F(reported['upper_exact_normalized'])
            and hi-lo==F(reported['gap_exact_normalized']), 'published rational endpoints')
    require(0 < hi-lo < F(3,10**22), 'orbit 3 interval gap')
    lower,upper = map(F,reported['normalized_interval_outward_27'])
    require(lower<=lo<=hi<=upper and lo-lower<F(1,10**27) and upper-hi<F(1,10**27),
            'outward rounding')
    return {'local_bound':local, 'normalized_interval_outward_27':reported['normalized_interval_outward_27'],
            'normalized_gap_approx':float(hi-lo), 'strictly_positive_pivots':36}


def main():
    rows = representatives()
    print(json.dumps({'numerical_ghz':numerical(rows), 'orbit2':orbit2(rows[1], read('orbit2-ghz.json')),
                      'orbit3':orbit3(rows[2])}, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
