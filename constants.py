r"""
The numerical constants stated in the paper, recomputed in interval arithmetic.

Each line prints a certified enclosure (rounded to 12 decimals, or in scientific notation
for small numbers), followed by the place in the paper where the constant appears.

Usage:  sage -python constants.py
"""
from sage.all import RealIntervalField, RealField
from faltings_heights import (r0, eta, approximations, height, reduced_forms, round_nearest)

R = RealIntervalField(256)


def show(name, x, where):
    lo, hi = float(x.lower()), float(x.upper())
    mid = (lo + hi) / 2
    if abs(mid) < 1e-4:
        text = "%.6e" % mid
    else:
        for digits in range(12, 3, -1):          # as many decimals as are certified, up to 12
            try:
                text = round_nearest(x, digits)
                break
            except ValueError:
                pass
    print("%-44s %22s   %s" % (name, text, where))


r = r0(R)
print("Constants of Theorem 1.1 and of the introduction")
show("r_0 = exp(-pi sqrt 3)", r, "(1.10)")
show("exp(pi sqrt 3)", 1 / r, "Section 1.3")
for N in range(4):
    show("eta_%d" % N, eta(N, R), "Theorem 1.1")
show("eta_12", eta(12, R), "Section 1.3 (below 4e-31)")
assert all((eta(N, R) / r**(N + 1)).upper() < 2.02 for N in range(60))
print("eta_N < 2.02 r_0^(N+1) for N < 60: checked")
print()

print("Theorem 1.2 and Corollary 1.3")
forms3, forms4 = reduced_forms(-3), reduced_forms(-4)
h3 = height(-3, R, forms3)
h4 = height(-4, R, forms4)
show("h_F(E_-3) (Deligne's minimum)", h3, "(1.3)")
RF = RealField(256)
deligne = -(((RF(1) / 3).gamma() / (RF(2) / 3).gamma())**3 / RF(3).sqrt()).log() / 2
print("%-44s %22.15f   %s" % ("  closed form with Gamma values", float(deligne), "(1.3), floating point"))
ap3 = approximations(-3, range(11), R, forms3)
checked = -1
for N in range(11):
    C = h3 - ap3[N][0]
    if C.upper() < 0:
        C = -C
    if C.lower() <= 0 or C.upper() - C.lower() > C.lower() / 1000:
        break                                   # the working precision is exhausted
    assert (C / eta(N, R)).lower() > 0.98, N
    checked = N
    if N < 4:
        show("C_%d = |h_F(E_-3) - T_%d(-3)|" % (N, N), C, "Theorem 1.2")
print("C_N > 0.98 eta_N for N <= %d: checked" % checked)
show("2 (1 - r_0)^2", 2 * (1 - r)**2, "proof of Theorem 1.2")
lowest = h3 - ap3[0][0]
highest = h4 - approximations(-4, [0], R, forms4)[0][0]
show("h_F(E_-3) - T_0(-3)", lowest, "Corollary 1.3")
show("h_F(E_-4) - T_0(-4)", highest, "Corollary 1.3")
show("  midpoint", (lowest + highest) / 2, "Corollary 1.3")
show("  half the difference", (highest - lowest) / 2, "Corollary 1.3")
print()

print("Lemma 3.2")
B = 1 / (1 - r)**3 - 1
show("B = (1 - r_0)^(-3) - 1", B, "(3.6)")
show("sqrt(17) B / (1 - B)", R(17).sqrt() * B / (1 - B), "part (a), < 0.06")
show("2 pi (1 + B)", 2 * R.pi() * (1 + B), "part (b), < 6.4")
print()

print("Corollary 1.4")
pi = R.pi()
y0 = 3 / pi
t = pi * y0 / 6 - y0.log() / 2 - (2 * pi.sqrt()).log()
show("t(3/pi)", t, "proof of Corollary 1.4")
show("(1/2) log(2 pi) + t(3/pi)", (2 * pi).log() / 2 + t, "rounded up to 0.1765")
show("eta_0 - t(3/pi)", eta(0, R) - t, "rounded up to 0.7512")
for Delta in (-163, -159):
    forms = reduced_forms(Delta)
    h = len(forms)
    n = R(-Delta)
    bound = (pi * n.sqrt() / 12 - n.log() / 4 - R(1765) / 10000) / h - R(7512) / 10000
    show("bound (1.11) for Delta = %d" % Delta, bound, "discussion after Corollary 1.4")
    show("h_F(E) for Delta = %d" % Delta, height(Delta, R, forms), "")
