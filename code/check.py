"""Deterministic checks of the explicit constants and the overlap calculation."""
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import product
from math import exp, pi, sqrt


def constants():
    getcontext().prec = 55
    algebraic = F(2**(96*7//4),2**180)
    assert algebraic == F(1,2**12)
    reward = F((2**96)**2,8*2**180)
    assert reward == 512
    r = (3/(4*pi))**(1/3)
    print(f'Poisson chaos ratio={9/pi*float(algebraic):.12g}')
    print(f'confinement reward={float(reward):.9f} cost={9*pi*pi/(r*r):.9f}'
          f' net={float(reward)-9*pi*pi/(r*r):.9f}')
    assert r > .5 and pi*pi < 10 and reward > 360


def two_path_check():
    # Independent Poisson counts at each time and site of a two-site Markov chain.
    # Compare a transfer on two replicas with a full environment sum.
    T=3
    lam, intensity = .8, .14
    q = [[.72,.28],[.31,.69]]
    paths = list(product(range(2),repeat=T))
    def weight(path):
        p,old=1,0
        for x in path:
            p*=q[old][x]
            old=x
        return p
    replica = sum(weight(a)*weight(b)*exp(intensity*lam**2*
                  sum(x==y for x,y in zip(a,reversed(b))))
                  for a in paths for b in paths)
    # Each individual site contributes one of three moment factors (0,1,2 copies).
    # Evaluate those moments by summing independent single-site Poisson probabilities.
    probs=[exp(-intensity)]
    for j in range(1,25):
        probs.append(probs[-1]*intensity/j)
    table=[sum(w*(1+lam)**(j*k)*exp(-k*intensity*lam)
               for j,w in enumerate(probs)) for k in (0,1,2)]
    environmental=0
    for a,b in product(paths, repeat=2):
        term=weight(a)*weight(b)
        for x,y in zip(a,reversed(b)):
            for site in (0,1):
                term*=table[int(x==site)+int(y==site)]
        environmental+=term
    assert abs(environmental-replica)<1e-13
    print(f'two-replica finite chain product={replica:.12f}'
          f' independent Poisson-site sum={environmental:.12f}')


def gaussian_slice_check():
    # Independent convolution check in one spatial coordinate.
    # Two diffusive endpoints subtract to N(0,1-delta).
    for delta in (.23,.1,.031):
        step=.001
        ratio=0
        for i in range(-9000,9001):
            y=step*i
            ratio+=exp(-y*y/(2*delta))/sqrt(delta)*exp(-y*y/(2*(1-delta)))/sqrt(2*pi*(1-delta))*step
        assert abs(ratio-1)<2e-13
        print(f'erased-slice Gaussian ratio at delta={delta}: {ratio:.12f}')


if __name__=='__main__':
    constants()
    two_path_check()
    gaussian_slice_check()
