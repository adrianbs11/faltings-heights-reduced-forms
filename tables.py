r"""
Tables 1 and 2 of the paper.

Table 1: four discriminants of similar size, with sqrt|Delta|, h(Delta), the main term
         pi sqrt|Delta| / (12 h(Delta)) of Corollary 1.4, and the height.
Table 2: heights and the bounds T_N -+ eps_N of Theorem 1.1 for N = 0 and N = 1.

All quantities are computed in interval arithmetic (RealIntervalField(128)).  Heights are
rounded to the nearest decimal (the rounding is certified), and the bounds of Theorem 1.1
are rounded outward, so the printed intervals are guaranteed to contain the heights.
The script also prints the rows of Table 2 in LaTeX.

Usage:  sage -python tables.py
"""
from sage.all import RealIntervalField
from faltings_heights import (reduced_forms, fundamental_part, approximations, height,
                              round_down, round_up, round_nearest)

R = RealIntervalField(128)

TABLE1 = [-159, -163, -164, -167]
TABLE2 = [-3, -4, -23, -163, -199, -163 * 7**2, -1000003, -4 * 1000**2, -100000007]


def latex_label(Delta):
    D, f = fundamental_part(Delta)
    return "$%d$" % Delta if f == 1 else r"$%d\cdot %d^2$" % (D, f)


def table1():
    print("Table 1")
    print("%8s %8s %5s %10s %10s" % ("Delta", "sqrt|D|", "h", "main term", "h_F"))
    for Delta in TABLE1:
        forms = reduced_forms(Delta)
        h = len(forms)
        sq = R(-Delta).sqrt()
        main = R.pi() * sq / (12 * h)
        hF = height(Delta, R, forms)
        print("%8d %8s %5d %10s %10s" % (Delta, round_nearest(sq, 2), h,
                                          round_nearest(main, 2), round_nearest(hF, 4)))
    print()


def table2():
    print("Table 2")
    print("%11s %5s %12s | %12s %12s | %12s %12s | %s" % (
        "Delta", "h", "h_F", "T0-eps0", "T0+eps0", "T1-eps1", "T1+eps1", "eps0/eps1"))
    latex = []
    for Delta in TABLE2:
        forms = reduced_forms(Delta)
        h = len(forms)
        hF = height(Delta, R, forms)
        ap = approximations(Delta, [0, 1], R, forms)
        cols = [round_nearest(hF, 8)]
        for N in (0, 1):
            T, e = ap[N]
            low, up = T - e, T + e
            # Theorem 1.1: the certified height must lie in the certified interval
            assert low.lower() <= hF.upper() and hF.lower() <= up.upper()
            cols += [round_down(low, 8), round_up(up, 8)]
        ratio = ap[0][1] / ap[1][1]
        print("%11d %5d %12s | %12s %12s | %12s %12s | %.3g" % (
            Delta, h, cols[0], cols[1], cols[2], cols[3], cols[4], float(ratio.center())))
        latex.append(latex_label(Delta) + " & %d & " % h
                     + " & ".join("$%s$" % c for c in cols) + r"\\")
    print()
    print("LaTeX rows of Table 2:")
    for row in latex:
        print(row)


if __name__ == "__main__":
    table1()
    table2()
