"""Exact check of the pair lower bound for small n (one extra worker).
E[S^2] >= (n+1)! * sum_m C(n,m) d2(m) J_m,
J_m = int Phi(x,y) prod_{i<=m} x_i y_i,  Phi = prod_{i!=j}(1-x_i y_j) prod_i (1-x_i).
"""
import sympy as sp, math, sys
from fractions import Fraction

def d2(m):
    # sum over derangements of [m] of 2^{cycles} = m! [z^m] e^{-2z}/(1-z)^2
    return sum(sp.Rational((-2)**l, math.factorial(l)) * (m + 1 - l) for l in range(m + 1)) * math.factorial(m)

def J(n, m):
    x = sp.symbols(f'x0:{n}'); y = sp.Symbol('y')
    f = sp.Integer(1)
    for j in range(n):
        g = sp.Integer(1)
        for i in range(n):
            if i != j: g *= (1 - x[i]*y)
        if j < m: g *= y
        f = sp.expand(f * sp.integrate(sp.expand(g), (y, 0, 1)))
    for i in range(n):
        w = (1 - x[i]) * (x[i] if i < m else 1)
        f = sp.integrate(sp.expand(f*w), (x[i], 0, 1))
    return f

exact2 = {2: sp.Rational(9, 8), 3: sp.Rational(40657, 31104), 4: sp.Rational(3652990993, 2388787200)}
exact1 = {2: sp.Rational(25, 24), 3: sp.Rational(4277, 3888), 4: sp.Rational(290303809, 248832000)}
for n in map(int, sys.argv[1:]):
    Js = [J(n, m) for m in range(n + 1)]
    ES = math.factorial(n + 1) * Js[0]
    LB = math.factorial(n + 1) * sum(math.comb(n, m) * d2(m) * Js[m] for m in range(n + 1))
    print(n, 'd2', [d2(m) for m in range(n+1)])
    print('  E[S] from J_0:', ES, 'known', exact1.get(n), ES == exact1.get(n))
    print('  lower bound  :', LB, float(LB), ' exact E[S^2]:', exact2.get(n), float(exact2[n]), ' ok:', LB <= exact2[n])
    print('  off-diagonal part: bound', float(LB - ES), 'exact', float(exact2[n] - ES))
