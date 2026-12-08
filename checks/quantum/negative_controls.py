"""Small in-memory perturbations that should break each special-orbit proof."""
import copy
import runpy
from fractions import Fraction as F
from pathlib import Path

q = runpy.run_path(str(Path(__file__).with_name('verify.py')))
rows = q['representatives']()
read = q['read']


def rejected(f, *args):
    try:
        f(*args)
    except ValueError:
        return
    raise RuntimeError('negative control was accepted')


row = list(rows[1])
row[3] += 1
rejected(q['orbit2'], row, read('orbit2-ghz.json'))
c = rows[2][3:]
cert = read('orbit3-sos.json')
bad = copy.deepcopy(cert)
bad['slack_numerators'][0][0][0] = -1
rejected(q['sos_upper'], c, bad)
bad = copy.deepcopy(cert)
bad['denominator'] *= 2
rejected(q['sos_upper'], c, bad)
# Positive semidefinite addition on one block. It preserves positivity but
# changes a nonconstant monomial.
bad = copy.deepcopy(cert)
for i in (0,3):
    for j in (0,3):
        bad['slack_numerators'][0][i][j] += 1
rejected(q['sos_upper'], c, bad)
w = read('orbit3-ghz.json')
w['half_tangent_numerators'][4] *= -1
lo = F(read('orbit3-bounds.json')['lower_exact_normalized'])
if lo - q['rational_ghz'](c,w)/8 <= F(1,100):
    raise RuntimeError('wrong-phase witness did not separate')
print('PASS: five negative controls')
