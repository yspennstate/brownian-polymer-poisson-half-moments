# Scripts for "Directional half moments for the Brownian polymer in a Poisson environment"

Repository: https://github.com/yspennstate/brownian-polymer-poisson-half-moments

## check.py

Pure Python 3 (standard library only), runs in well under a minute:

    python3 -I check.py

It runs three checks, asserts each, and prints six lines:

| printed line | what it is | paper |
|---|---|---|
| `Poisson chaos ratio=0.000699411371009` | 2·ν·λ^{7/4}·J = (9/π)·2^{-12} for d=3, r=1, λ=2^96, ν=2^-180, J=9/(2π). The paper's ratio ς = 2^{1/4}νλ^{7/4}J is smaller than this, and both are < 1. | Thm 1.5 (explicit point), Prop. 6.5 |
| `confinement reward=512.000000000 cost=230.817107515 net=281.182892485` | νλ²/8 = 512, 9π²/ϱ² with ϱ=(3/(4π))^{1/3}, and the growth rate c = 512 − 9π²/ϱ² | Thm 1.5, Prop. 6.6 |
| `two-replica finite chain product=1.155721284251 independent Poisson-site sum=1.155721284251` | A discrete analogue of the two-replica identity E[f(A)f(A')] = exp(νλ²\|A∩A'\|): a two-site Markov chain, a forward path and a reversed path, independent Poisson counts per site and time. The replica formula and a direct sum over Poisson counts agree to 1e-13. | Lemma 2.1(b), Prop. 6.6 |
| `erased-slice Gaussian ratio at delta=0.23: 1.000000000000` (and for delta=0.1, 0.031) | Quadrature in dimension one of (2π)^{1/2}∫ρ(δ,w)ρ(1−δ,w)dw = 1, the limit of the multiplier Φ_t | Lemma 5.2 |

The output is identical to `src/data/check.txt`.
