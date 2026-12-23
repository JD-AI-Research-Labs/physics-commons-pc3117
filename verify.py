"""Exact finite coefficient checks for the analytic identity (5) in PC-3117."""

from fractions import Fraction as F
from math import comb, factorial


def laguerre(j, g):
    return [F((-1)**r * comb(j+g, j-r), factorial(r)) for r in range(j+1)]


def add_square(result, polynomial, scale, shift):
    """Add scale times t**shift times polynomial(t)**2 up to the retained order."""
    for r, x in enumerate(polynomial):
        for s, y in enumerate(polynomial):
            if shift+r+s >= len(result):
                break
            result[shift+r+s] += scale*x*y


def response(m, order):
    """Taylor coefficients of t exp(t) Q_m from (4)."""
    coeff = [F(0)] + [F(m, factorial(i-1)) for i in range(1, order+1)]
    for j in range(m):
        for g in range(m-j, order+1):
            poly = laguerre(j, g)
            b = [F(0)]*(len(poly)+1)
            for r, c in enumerate(poly):
                b[r] += (g+2*r)*c
                b[r+1] -= c
            add_square(coeff, b, -F(factorial(j), g*factorial(j+g)), g)
    return coeff


def positive_form(m, order):
    """Taylor coefficients of t exp(t) Q_m from the squares in (5)."""
    coeff = [F(0)]*(order+1)
    add_square(coeff, laguerre(m-1, 1), F(2), 2)
    for g in range(2, order-1):
        for r in range(min(m, g)):
            j = m-1-r
            weight = F((g-1-2*r)**2, g*(g*g-1))
            norm = F(factorial(j), factorial(j+g))
            add_square(coeff, laguerre(j, g), weight*norm, g+2)
    return coeff


def main():
    order = 32
    fillings = (1, 2, 3, 4, 5, 6, 8, 10, 12, 16)
    for m in fillings:
        a = response(m, order)
        b = positive_form(m, order)
        if a != b or a[:3] != [0, 0, 2*m*m]:
            raise ArithmeticError(f"Coefficient check failed at m={m}")
    print("Exact rational Taylor checks of t exp(t) Q_m(t)")
    print("Fillings:", *fillings)
    print(f"Equations (4) and (5) agree through degree {order} at every tested filling.")
    print("All tested leading terms are 2 m^2 t^2.")
    print("The proof for all fillings and positive frequencies is analytic.")


if __name__ == "__main__":
    main()
