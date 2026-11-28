# exact class totals (from exact_pair_sr.py) against the class bound of Theorem U without e^21
import math, mpmath as mp
def d(k): return sum((-1)**l/math.factorial(l) for l in range(k+1))
def c(n,a,b): return math.exp(math.lgamma(n+1)-math.lgamma(n-a-b+1)+math.lgamma(n-a)+math.lgamma(n-b)-2*math.lgamma(n))
ex = {4: {(2,0):0.1431497583,(3,0):0.0310562182,(4,0):0.0061701918,(2,2):0.0018058797},
      5: {(2,0):0.1937441529,(3,0):0.0547054256,(4,0):0.0187943683,(5,0):0.0030252795,(2,2):0.0059183439,(3,2):0.0004419197}}
ES = {4:1.1666658991, 5:1.2378026665}
for n in (4,5):
    I0 = float(mp.quad(lambda s:(1-mp.exp(-s))**n*mp.exp(-s)/s,[0,1,5,mp.inf]))
    print("n=%d  I0=%.6f  (n+1) n I0 = %.4f  E[S] = %.4f" % (n, I0, (n+1)*n*I0, ES[n]))
    for (a,b),t in ex[n].items():
        if a <= n-1:
            U = (n+1)*n*I0*d(a)*d(b)*c(n,a,b)
            print("   T(%d,%d) exact %.6f   U(a,b) %.6f   ratio %.4f" % (a,b,t,U,t/U))
        else:
            print("   T(%d,%d) exact %.6f   (class (n,0): separate bound)" % (a,b,t))
