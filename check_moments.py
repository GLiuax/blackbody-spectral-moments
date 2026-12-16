"""Independent quadrature and exact rational checks for blackbody spectral moments.

Run with Python 3.9 or later and mpmath 1.3 or later. No network or input data needed.
Numerical checks do not test algebraic independence.
"""
from fractions import Fraction as Q
from math import comb, factorial
import mpmath as mp


def bernoulli(n):
    values = [Q(1)]
    for j in range(1, n + 1):
        values.append(-sum(comb(j + 1, k) * values[k] for k in range(j)) / (j + 1))
    return values[n]


def even_zeta_ratio(n):
    """zeta(n) / pi**n for even n >= 2."""
    assert n >= 2 and n % 2 == 0
    return 2**(n-1) * abs(bernoulli(n)) / factorial(n)


def c(r):
    return Q(factorial(2*r+3), 6) * even_zeta_ratio(2*r+4) / even_zeta_ratio(4)


def coefficient(r):
    return c(r) / c(1)**r


def real(q):
    return mp.mpf(q.numerator) / q.denominator


def integral(j):
    def density(y):
        return y**(j+2) / mp.expm1(y) if y else mp.mpf(0)
    return mp.quad(density, [0, 1, 4, 12, 30, 80, mp.inf])


def check():
    assert [coefficient(i) for i in range(4)] == [1, 1, Q(441, 200), Q(9261, 1100)]
    mp.mp.dps = 70
    tol = mp.mpf("1e-55")
    moments = [integral(j) for j in range(12)]
    m = [a / moments[0] for a in moments]
    for j, a in enumerate(m):
        ref = factorial(j+2) * mp.zeta(j+3) / (2*mp.zeta(3))
        assert abs(a/ref-1) < tol
    print("Mean dimensionless photon energy:", mp.nstr(m[1], 17))
    for r in range(1, 6):
        j = 2*r + 1
        ratio = m[j] * m[1]**(r-1) / m[3]**r
        assert abs(ratio/real(coefficient(r))-1) < tol
        print("Order", j, "coefficient", coefficient(r))

    # Equal photon fractions from scales 1 and 2.
    def temp(j):
        return Q(1 + 2**j, 2)
    mixed = [a*real(temp(j)) for j, a in enumerate(m)]
    D = [Q(1)]
    for r in range(1, 6):
        j = 2*r + 1
        D.append(temp(j) * temp(1)**(r-1) / temp(3)**r)
        ratio = mixed[j]*mixed[1]**(r-1)/mixed[3]**r/real(coefficient(r))
        assert abs(ratio/real(D[r])-1) < tol
    assert D[2] == Q(11, 9)
    # The biased law of Z has atoms 1/3 and 4/3 with weights 1/3 and 2/3.
    for r in range(len(D)):
        assert D[r] == Q(1, 3)*Q(1, 3)**r + Q(2, 3)*Q(4, 3)**r
    # Recover its monic annihilating polynomial from D[0] through D[3].
    a1 = -(D[3]-D[1]*D[2])/(D[2]-D[1]**2)
    a0 = -D[2]-a1*D[1]
    assert (a0, a1) == (Q(4, 9), Q(-5, 3))
    for j in range(len(D)-2):
        assert D[j+2] + a1*D[j+1] + a0*D[j] == 0
    print("Two temperatures: D2 =", D[2], "and excess =", D[2]-1)
    print("Recovered polynomial coefficients (ascending):", str(a0), str(a1), "1")
    print("All checks passed.")


if __name__ == "__main__":
    check()
