r"""
Independent check of the heights: the period formula against the Chowla-Selberg formula.

For every discriminant with |Delta| <= bound, the script compares the certified enclosure
of h_F(E_Delta) computed from the reduced forms (functions height() and approximations()
in faltings_heights.py) with the value given by the Chowla-Selberg formula (1.1), evaluated
with Lerch's formula and the Gamma function, together with (1.2) when Delta is not
fundamental (function height_chowla_selberg()).  It prints the largest difference.

Usage:  sage -python crosscheck.py [bound] [prec]     (defaults: 2000 and 128 bits)
"""
import sys
from sage.all import RealIntervalField
from faltings_heights import height, height_chowla_selberg

bound = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
prec = int(sys.argv[2]) if len(sys.argv) > 2 else 128
R = RealIntervalField(prec)

worst, worst_Delta, count = 0.0, None, 0
for n in range(3, bound + 1):
    if n % 4 not in (0, 3):
        continue
    Delta = -n
    hp = height(Delta, R)
    hc = height_chowla_selberg(Delta, prec)
    dif = hp - R(hc)                     # interval containing h_F - (Chowla-Selberg value)
    d = max(abs(float(dif.lower())), abs(float(dif.upper())))
    count += 1
    if d > worst:
        worst, worst_Delta = d, Delta
print("%d discriminants with |Delta| <= %d, precision %d bits" % (count, bound, prec))
print("largest difference between the two formulas: %.3e (at Delta = %s)" % (worst, worst_Delta))
