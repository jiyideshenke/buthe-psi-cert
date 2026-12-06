"""Büthe's modified Chebyshev function psi_{c,eps} (self-produced pipeline).

Definitions taken verbatim from J. Büthe, "Estimating pi(x) and related
functions under partial RH assumptions", arXiv:1410.7015 (Math. Comp. 85
(2016)), source files modified-PsiX.tex and explicit-formula.tex:

  Logan kernel (sharp cutoff filter, ref. Logan 1988):

      ell_{c,eps}(xi) = c/sinh(c) * sin(sqrt((xi eps)^2 - c^2))/sqrt((xi eps)^2 - c^2)

  its Fourier transform

      eta_{c,eps}(t) = chi*_{[-eps,eps]}(t) * c/(2 eps sinh c)
                        * I_0(c sqrt(1-(t/eps)^2))

  lambda_{c,eps} = ell_{c,eps}(i/2)

  explicit formula (Proposition p:exp-form):

      psi_{c,eps}(x) = x - sum_rho a_{c,eps}(rho) (x^rho - 1)/rho
                       + C_1 - (1/2) log(1 - x^{-2}) + Theta(8 eps |log eps|)
      a_{c,eps}(rho) = ell_{c,eps}(rho/i - 1/(2i)) / lambda_{c,eps}
      C_1 = -gamma/2 - 1 - log(pi)/2

  relation to psi (Proposition p:psi-psice):

      psi(x) = psi_{c,eps}(x) - sum_{e^{-eps}x < p^m < e^{eps}x} M_{x,c,eps}(p^m)/m

For a zero on the critical line rho = 1/2 + i gamma we have
rho/i - 1/(2i) = gamma, so a_{c,eps} is real and the symmetric sum over
+/- gamma becomes 2 Re(...).

The zero sum is evaluated in float64 with pairwise (numpy) summation; the
M-sum (a handful of prime powers) is evaluated in mpmath.
"""

import math

import numpy as np

TWO_PI = 2.0 * math.pi


def logan_ell(c, eps, xi):
    """Logan kernel ell_{c,eps}(xi) for real xi (vectorised).

    For |xi| eps < c the square root is imaginary and
    sin(i y)/(i y) = sinh(y)/y; at |xi| eps = c the value is the limit 1.
    """
    xi = np.asarray(xi, dtype=np.float64)
    c = float(c)
    eps = float(eps)
    w = (xi * eps) ** 2 - c * c
    out = np.empty_like(xi)
    neg = w < 0.0
    y = np.sqrt(-w[neg])
    out[neg] = np.where(y > 0.0, np.sinh(y) / np.where(y > 0.0, y, 1.0), 1.0)
    pos = ~neg
    if np.any(pos):
        z = np.sqrt(w[pos])
        out[pos] = np.where(z > 0.0, np.sin(z) / np.where(z > 0.0, z, 1.0), 1.0)
    return (c / math.sinh(c)) * out


def lambda_ce(c, eps):
    """lambda_{c,eps} = ell_{c,eps}(i/2) (real, > 1)."""
    y = math.sqrt(c * c + (eps * eps) / 4.0)
    return (c / math.sinh(c)) * (math.sinh(y) / y)


def eta_part(c, eps, t):
    """The continuous factor of eta_{c,eps} (the I_0 part), zero outside.

    eta_{c,eps} = chi*_{[-eps,eps]} * eta_part.  The characteristic function
    jumps at +-eps, so any integral of eta must be split at the support
    endpoints; integrating the continuous factor over the support avoids
    that entirely.
    """
    import mpmath as mp
    t = mp.mpf(t)
    if abs(t) > eps:
        return mp.mpf(0)
    arg = c * mp.sqrt(max(mp.mpf(0), 1 - (t / eps) ** 2))
    return (mp.mpf(c) / (2 * mp.mpf(eps) * mp.sinh(mp.mpf(c)))) * mp.besseli(0, arg)


def eta_ce(c, eps, t):
    """eta_{c,eps}(t) (compact support on [-eps, eps], 1/2 at the boundary)."""
    import mpmath as mp
    t = mp.mpf(t)
    if abs(t) > eps:
        return mp.mpf(0)
    val = eta_part(c, eps, t)
    if abs(t) == eps:
        val = val / 2
    return val


def M_x_ce(x, c, eps, t):
    """M_{x,c,eps}(t) (Proposition p:psi-psice, eq. (e:M-def))."""
    import mpmath as mp
    mp.mp.dps = 30
    x = mp.mpf(x)
    t = mp.mpf(t)
    lam = mp.mpf(lambda_ce(c, eps))
    chi_hi = 1 if t >= x else 0          # chi*_[x, e^eps x]
    chi_lo = 1 if t <= x else 0          # chi*_[e^-eps x, x]
    lt = mp.log(t / x)
    lo1 = max(mp.mpf(-eps), lt)
    hi1 = min(mp.mpf(eps), lt)
    i1 = mp.mpf(0)
    if hi1 > lo1:
        i1 = mp.quad(lambda tau: eta_part(c, eps, tau) * mp.exp(-tau / 2), [lo1, hi1])
    i2 = mp.mpf(0)
    if eps > lt:
        i2 = mp.quad(lambda tau: eta_part(c, eps, tau) * mp.exp(-tau / 2),
                     [lt, eps])
    return (mp.log(t) / lam) * (chi_hi * i1 - chi_lo * i2)


def psi_ce_from_zeros(x, c, eps, gammas, T=None):
    """psi_{c,eps}(x) from the explicit formula, using zeros 1/2 +- i gamma.

    gammas : array of positive ordinates of the zeros on the critical line
    T      : truncation height; zeros with |gamma| > T are dropped (their
             contribution is bounded by Proposition s:psi-zsum-remainder)
    """
    import mpmath as mp
    mp.mp.dps = 30
    g = np.asarray(gammas, dtype=np.float64)
    if T is not None:
        g = g[g <= T]
    lam = lambda_ce(c, eps)
    a = logan_ell(c, eps, g) / lam               # a_{c,eps}(rho), real
    lx = math.log(x)
    ph = g * lx
    # x^{1/2+i gamma} = sqrt(x) e^{i gamma log x}
    cr = np.cos(ph)
    sr = np.sin(ph)
    # (x^rho - 1)/rho with rho = 1/2 + i gamma
    num_re = math.sqrt(x) * cr - 1.0
    num_im = math.sqrt(x) * sr
    den_re = 0.5
    den_im = g
    dnorm = den_re * den_re + den_im * den_im
    term_re = (num_re * den_re + num_im * den_im) / dnorm
    term_im = (num_im * den_re - num_re * den_im) / dnorm
    pair_re = 2.0 * (a * term_re)
    zsum = float(np.sum(pair_re, dtype=np.float64))
    C1 = -mp.euler / 2 - 1 - mp.log(mp.pi) / 2
    tail = mp.mpf(0)
    if T is not None:
        # Proposition s:psi-zsum-remainder (e:rem1), for |Im(rho)| > c/eps
        S = (mp.mpf(0.16) * (mp.mpf(x) + 1) / mp.sinh(mp.mpf(c))
             * mp.exp(mp.mpf(0.71) * mp.sqrt(mp.mpf(c) * mp.mpf(eps)))
             * mp.log(3 * mp.mpf(c)) * mp.log(mp.mpf(c) / mp.mpf(eps)))
        tail = S
    val = (mp.mpf(x) - mp.mpf(zsum) + C1
           - mp.mpf(1) / 2 * mp.log(1 - mp.mpf(x) ** -2))
    return val, tail, len(g)


def buthe_params(x):
    """Büthe's parameters: c = log(x)/2 + 5, eps = log(x)^{3/2}/(8 sqrt(x))."""
    lx = math.log(x)
    c = 0.5 * lx + 5.0
    eps = lx ** 1.5 / (8.0 * math.sqrt(x))
    return c, eps
