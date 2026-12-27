"""Exact identities for the three logarithms, in two different coordinates.
Requires SymPy. No numerical quadrature or precomputed constants.
"""
from sympy import (I, Rational as Q, atan, conjugate, diff, expand, factorial,
                   im, pi, re, simplify, sqrt, symbols)


def equal(lhs, rhs):
    err = simplify(lhs - rhs)
    if err != 0:
        raise ArithmeticError(str(err))


def phase_chart():
    h = symbols("h", real=True, positive=True)
    c = sqrt(3)/(8*pi)
    J = 2*sqrt(h/3)*atan(sqrt(3)*h**2)

    def dt(f):
        return -h**2*diff(f, h)/(3*h**4 + 1)

    def jet(f, n):
        for _ in range(n):
            f = dt(f)
        return f.subs(h, 1)

    alpha = [c**Q(j-1, 2)*jet(h**3, j)/16 for j in range(4)]
    beta = [-c**Q(j+1, 2)*jet(h**Q(3,2)*dt(J), j)/2 for j in range(2)]
    for value, expected in zip(alpha, [1/(16*sqrt(c)), -Q(3,64), 3*sqrt(c)/256, 3*c/256]):
        equal(value, expected)
    equal(beta[0], sqrt(c)*(sqrt(3)*pi+9)/72)
    equal(beta[1], c/64)
    w = (sqrt(3)+I)/2
    g = 7*conjugate(w)**4/12
    cut = c*(re(g) + im(g)/sqrt(3))
    equal(cut, -7*c/12)
    # Coefficients of log n in degrees 0,2,4 of the Taylor polynomial.
    return (2*cut, 4*beta[1]/factorial(2), 4*alpha[3]/factorial(4))


def angle_chart():
    s = symbols("s", real=True)
    w = (sqrt(3)+I)/2
    f = w + conjugate(w)*s + w*s**3/3 - conjugate(w)*s**4/3

    def coeff(p, j):
        return expand(p).coeff(s, j)

    for k in range(5):
        equal(coeff(f**3-3*s*f-I, k), 0)
    j0 = re(f)*re(expand(f**4/4-s*f**2/2))
    # Change of log Re f and log(f^2-s), through degree two.
    x = expand(re(f)/re(w)-1)
    z = expand((f**2-s)*conjugate(w)**2-1)
    zlog = expand(z-z*z/2)
    j1 = re(f)*(x-x*x/2 - re(zlog)/2) - im(f)*im(zlog)/2
    j2 = 7*re(conjugate(w)**5)/12
    a0 = coeff(j0, 4)
    a1 = coeff(j1, 2)
    equal(a0, sqrt(3)/8)
    equal(a1, sqrt(3)/8)
    equal(j2, -7*sqrt(3)/24)
    return (-j2/pi, -a1/(16*pi), -a0/(256*pi))


if __name__ == "__main__":
    center = phase_chart()
    sector = angle_chart()
    for n, a, b in zip((0,2,4), center, sector):
        equal(a, -b/2)
        print("degree", n, "center", simplify(a), "sector", simplify(b))
