r"""
Faltings heights of CM elliptic curves and reduced binary quadratic forms.

SageMath code accompanying the paper of the same title by Adrian Barquero-Sanchez.
This module contains the functions; the scripts in this folder use them to reproduce
every number, table and figure of the paper (see README.md).

Notation (as in the paper).  Delta < 0 is a discriminant, R_Delta is the set of reduced
primitive positive definite forms [a,b,c] of discriminant Delta, h(Delta) = |R_Delta|,
r_a = exp(-pi*sqrt|Delta|/a), r_0 = exp(-pi*sqrt(3)), and for N >= 0

  T_N(Delta)   = (1/h) sum_{[a,b,c]} ( pi*sqrt|Delta|/(12a) + (1/2) log a - S_N(a,b) )
                 - (1/4) log|Delta| - (1/2) log(2 pi),                                  (1.7)
  S_N(a,b)     = sum_{m=1}^N log(1 - 2 r_a^m cos(pi m b/a) + r_a^{2m}),                  (1.8)
  eps_N(Delta) = (2/h) sum_{[a,b,c]} r_a^{N+1} / ((1 - r_a)(1 - r_a^{N+1})),             (1.9)
  eta_N        = 2 r_0^{N+1} / ((1 - r_0)(1 - r_0^{N+1})).                               (1.10)

Theorem 1.1 of the paper says that |h_F(E_Delta) - T_N(Delta)| <= eps_N(Delta) <= eta_N.

All functions that take a field R expect R = RealIntervalField(prec).  Every quantity is
then computed in interval arithmetic, so the intervals returned contain the exact values.
"""
from sage.all import RealIntervalField, RealField, kronecker_symbol, floor, ceil
from math import gcd, isqrt, log as _flog, pi as _fpi, sqrt as _fsqrt


# ---------------------------------------------------------------------------
# Discriminants and reduced forms
# ---------------------------------------------------------------------------

def is_discriminant(Delta):
    """True if Delta is the discriminant of an imaginary quadratic order."""
    return Delta < 0 and Delta % 4 in (0, 1)


def reduced_forms(Delta):
    """The list R_Delta of reduced primitive forms (a, b, c) of discriminant Delta < 0.

    A form is reduced if |b| <= a <= c, and b >= 0 whenever |b| = a or a = c.
    Since |Delta| >= 3a^2 for reduced forms, a runs up to sqrt(|Delta|/3).
    """
    assert is_discriminant(Delta), Delta
    n = -Delta
    forms = []
    a = 1
    while 3 * a * a <= n:
        b = -a + 1
        if (b - Delta) % 2:          # b must have the parity of Delta
            b += 1
        while b <= a:
            if (b * b - Delta) % (4 * a) == 0:
                c = (b * b - Delta) // (4 * a)
                if c >= a and not (b < 0 and a == c) and gcd(gcd(a, abs(b)), c) == 1:
                    forms.append((a, b, c))
            b += 2
        a += 1
    return forms


def fundamental_part(Delta):
    """(D, f) with Delta = D f^2 and D a fundamental discriminant."""
    assert is_discriminant(Delta), Delta
    m, s = -Delta, 1                 # write |Delta| = m s^2 with m squarefree
    p = 2
    while p * p <= m:
        while m % (p * p) == 0:
            m //= p * p
            s *= p
        p += 1
    d = -m
    if d % 4 == 1:
        return d, s
    return 4 * d, s // 2


# ---------------------------------------------------------------------------
# The approximations T_N and the radii eps_N (Theorem 1.1)
# ---------------------------------------------------------------------------

def r0(R):
    """r_0 = exp(-pi sqrt 3)."""
    return (-R.pi() * R(3).sqrt()).exp()


def eta(N, R):
    """The uniform constant eta_N of (1.10)."""
    r = r0(R)
    return 2 * r**(N + 1) / ((1 - r) * (1 - r**(N + 1)))


def approximations(Delta, Ns, R, forms=None):
    """Return {N: (T_N(Delta), eps_N(Delta))} for every N in the list Ns.

    One pass over R_Delta computes all of them: the m-th factor of the eta product
    is added to S_N(a, b) for every N >= m.
    """
    if forms is None:
        forms = reduced_forms(Delta)
    h = len(forms)
    Ns = sorted(set(Ns))
    Nmax = Ns[-1]
    n = -Delta
    pi = R.pi()
    sq = R(n).sqrt()
    main = R(0)                                   # sum of pi sqrt|Delta|/(12a) + (1/2) log a
    S = {N: R(0) for N in Ns}                     # sum over forms of S_N(a, b)
    E = {N: R(0) for N in Ns}                     # sum over forms of the terms of eps_N
    for a, b, c in forms:
        r = (-pi * sq / a).exp()
        main += pi * sq / (12 * a) + R(a).log() / 2
        partial = R(0)
        rm = R(1)
        for m in range(1, Nmax + 1):
            rm = rm * r
            partial += (1 - 2 * rm * (pi * m * b / a).cos() + rm * rm).log()
            if m in S:
                S[m] += partial
        for N in Ns:
            E[N] += 2 * r**(N + 1) / ((1 - r) * (1 - r**(N + 1)))
    const = -R(n).log() / 4 - (2 * pi).log() / 2
    return {N: ((main - S[N]) / h + const, E[N] / h) for N in Ns}


def bounds(Delta, N, R, forms=None):
    """The interval [T_N - eps_N, T_N + eps_N] of Theorem 1.1, computed rigorously."""
    T, e = approximations(Delta, [N], R, forms)[N]
    return R((T - e).lower(), (T + e).upper())


def auto_N(Delta, R, forms=None):
    """An N for which eps_N(Delta) is below about 2^(-prec) (used to compute heights)."""
    if forms is None:
        forms = reduced_forms(Delta)
    amax = max(a for a, b, c in forms)
    rate = _fpi * _fsqrt(-Delta) / amax           # -log r_a >= rate for every form
    return int(ceil((R.prec() + 8) * _flog(2) / rate))


def height(Delta, R, forms=None):
    """A certified enclosure of the stable Faltings height h_F(E_Delta).

    This is the interval of Theorem 1.1 for an N so large that its radius is negligible
    at the working precision; it is a rigorous enclosure of the value given by the
    period formula (Proposition 2.1).
    """
    if forms is None:
        forms = reduced_forms(Delta)
    return bounds(Delta, auto_N(Delta, R, forms), R, forms)


# ---------------------------------------------------------------------------
# Independent check: Chowla-Selberg (1.1) and Nakkajima-Taguchi (1.2)
# ---------------------------------------------------------------------------

def height_chowla_selberg(Delta, prec):
    """h_F(E_Delta) from the Chowla-Selberg formula and its extension to orders.

    For fundamental D, (1.1) together with Lerch's formula gives
        h_F(E_D) = (1/4) log|D| - (w/(4 h(D))) sum_{a=1}^{|D|-1} chi_D(a) log Gamma(a/|D|),
    where w is the number of roots of unity in Q(sqrt D).  For Delta = D f^2 we then add
    the correction (1.2).  This uses no reduced forms except to count them, and serves
    as an independent check of the period formula.  Floating point (RealField), not
    interval arithmetic.
    """
    RF = RealField(prec)
    D, f = fundamental_part(Delta)
    n = -D
    w = 6 if D == -3 else (4 if D == -4 else 2)
    hD = len(reduced_forms(D))
    S = RF(0)
    for a in range(1, n):
        c = kronecker_symbol(D, a)
        if c:
            S += c * (RF(a) / n).log_gamma()
    value = RF(n).log() / 4 - w * S / (4 * hD)
    value += RF(f).log() / 2
    m, p = f, 2
    while m > 1:
        if m % p == 0:
            e = 0
            while m % p == 0:
                m //= p
                e += 1
            c = kronecker_symbol(D, p)
            value -= (RF(1 - c) / (p - c)) * (1 - RF(p)**(-e)) / (1 - RF(1) / p) * RF(p).log() / 2
        p += 1
    return value


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------

def _fixed(k, digits):
    """The decimal string of the rational number k / 10^digits (k an integer)."""
    k = int(k)
    sign = "-" if k < 0 else ""
    k = abs(k)
    s = str(k).rjust(digits + 1, "0")
    return f"{sign}{s[:-digits]}.{s[-digits:]}"


def round_down(x, digits):
    """The endpoint x.lower() rounded down to the given number of decimals (exactly)."""
    return _fixed(floor(x.lower().exact_rational() * 10**digits), digits)


def round_up(x, digits):
    """The endpoint x.upper() rounded up to the given number of decimals (exactly)."""
    return _fixed(ceil(x.upper().exact_rational() * 10**digits), digits)


def round_nearest(x, digits):
    """The exact value enclosed by x, rounded to the nearest multiple of 10^-digits.

    Raises ValueError if the two endpoints of x round differently, so that the result is
    guaranteed to be the correct rounding of every number in x.
    """
    def nearest(q):
        return floor(2 * q * 10**digits + 1) // 2      # = floor(q*10^digits + 1/2)
    k_lo = nearest(x.lower().exact_rational())
    k_hi = nearest(x.upper().exact_rational())
    if k_lo != k_hi:
        raise ValueError("interval too wide to round to %d decimals; increase the precision" % digits)
    return _fixed(k_lo, digits)
