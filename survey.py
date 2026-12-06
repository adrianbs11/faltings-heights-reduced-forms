r"""
All 5000 discriminants -10^4 <= Delta <= -3: the statistics quoted in the introduction,
numerical checks of Theorems 1.1 and 1.2 and Corollary 1.3, and the data of Figure 1.

For every Delta the script computes R_Delta, a certified enclosure of h_F(E_Delta), and
T_N(Delta), eps_N(Delta) for N = 0, 1, 2, 3, in interval arithmetic (RealIntervalField(80)).
It writes
  output/heights_up_to_1e4.csv   Delta, h(Delta), h_F, T_0, eps_0  (interval centers)
  output/fig_intro.dat           the data of Figure 1 (|Delta| <= 200): absD, h_F, T_0 - eps_0, T_0 + eps_0

Usage:  sage -python survey.py [bound]      (default bound 10000)
"""
import os
import sys
from statistics import median
from math import log as flog
from sage.all import RealIntervalField
from faltings_heights import reduced_forms, approximations, auto_N, r0, eta

R = RealIntervalField(80)
bound = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
os.makedirs("output", exist_ok=True)

eta0 = float(eta(0, R).center())
rows = []
nforms = 0
for n in range(3, bound + 1):
    if n % 4 not in (0, 3):
        continue
    Delta = -n
    forms = reduced_forms(Delta)
    nforms += len(forms)
    Nh = auto_N(Delta, R, forms)
    ap = approximations(Delta, [0, 1, 2, 3, Nh], R, forms)
    T, e = ap[Nh]
    hF = R((T - e).lower(), (T + e).upper())
    row = {"Delta": Delta, "h": len(forms), "hF": hF}
    for N in range(4):
        TN, eN = ap[N]
        # Theorem 1.1: [T_N - eps_N, T_N + eps_N] must meet the enclosure of h_F
        assert (TN - eN).lower() <= hF.upper() and hF.lower() <= (TN + eN).upper(), (Delta, N)
        # Theorem 1.1: eps_N(Delta) <= eta_N
        assert eN.lower() <= eta(N, R).upper(), (Delta, N)
        row["T%d" % N], row["e%d" % N] = TN, eN
        row["err%d" % N] = float((hF - TN).center())
    # Section 1.4: eps_{N+1}(Delta) <= r_0 eps_N(Delta)
    for N in range(3):
        assert row["e%d" % (N + 1)].lower() <= (r0(R) * row["e%d" % N]).upper(), (Delta, N)
    rows.append(row)

print("%d discriminants, %d reduced forms" % (len(rows), nforms))
print("Theorem 1.1 (h_F in [T_N - eps_N, T_N + eps_N], eps_N <= eta_N) for N <= 3: checked")
print("eps_(N+1) <= r_0 eps_N for N <= 2: checked")
for N in range(4):
    worst = max(rows, key=lambda r: abs(r["err%d" % N]))
    print("N = %d: largest |h_F - T_N| at Delta = %d (Theorem 1.2)" % (N, worst["Delta"]))
lo = min(rows, key=lambda r: r["err0"])
hi = max(rows, key=lambda r: r["err0"])
print("smallest and largest h_F - T_0 at Delta = %d and %d (Corollary 1.3)" % (lo["Delta"], hi["Delta"]))

diff = [float(r["hF"].center()) - flog(-r["Delta"]) / 4 for r in rows]
print("length of the range of h_F - (1/4) log|Delta|: %.4f" % (max(diff) - min(diff)))
share = sum(float(r["e0"].center()) < eta0 / 10 for r in rows) / len(rows)
print("share of Delta with eps_0 < eta_0/10: %.4f" % share)
print("median of |h_F - T_0|: %.4e" % median(abs(r["err0"]) for r in rows))

with open("output/heights_up_to_1e4.csv", "w") as f:
    f.write("Delta,h,hF,T0,eps0\n")
    for r in rows:
        f.write("%d,%d,%.15f,%.15f,%.15e\n" % (r["Delta"], r["h"], float(r["hF"].center()),
                                               float(r["T0"].center()), float(r["e0"].center())))
with open("output/fig_intro.dat", "w") as f:
    f.write("absD h low up\n")
    for r in rows:
        if -r["Delta"] <= 200:
            T, e = r["T0"], r["e0"]
            f.write("%d %.9f %.9f %.9f\n" % (-r["Delta"], float(r["hF"].center()),
                                            float((T - e).center()), float((T + e).center())))
print("wrote output/heights_up_to_1e4.csv and output/fig_intro.dat")
