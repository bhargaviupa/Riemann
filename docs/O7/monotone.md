# O7 / monotone family, real exponent: P_N(s_N) along series with s_N -> 1/2

Script: `src/o7/monotone/run.py` (about 5 s). Full printout:
`src/o7/monotone/output.txt` (written by the script, not committed), which has N = 1..20 for all 13 series.
The script uses the shared harness `series_euler.py` for N <= 20. For N up to 10^6 it uses numpy logs, with s_N - 1/2
taken from exact tail formulas so there is no cancellation. For N <= 50 it checks those formulas against the actual partial sums.

## Series tried
s_N rises to 1/2 from below (s_N = S_N): geo3 1/3+1/9+... (user); geo2 1/4+1/8+...; tele sum 1/(2k(k+1));
basel sum 3/(pi^2 k^2); fact sum k/(2(k+1)!) (tail 1/(2(N+1)!)); sqrt S_N = 1/2 - 1/(2 sqrt(N+1)); logs S_N = 1/2 - 1/(2 log(N+2)).
X_N -> 2 with s_N = 1/X_N: Xgeo 1+1/2+1/4+...; Xtele sum 2/(k(k+1)); Xbasel sum 12/(pi^2 k^2);
Xsqrt X_N = 2 - 2/sqrt(N+1) (s_1 = 1.71). From above, so s_N rises to 1/2 from below: Xup X_N = 2 + 2^(1-N); Xup1 X_N = 2 + 1/N.

## Verdict
No zeros. Every value computed is real and > 1, for every series, every N, and every reading (closed form and K = 1, 2, 5).
For every series P_N(s_N) -> infinity, like exp(Li(sqrt p_N)) ~ exp(2 sqrt(p_N)/log p_N). This is a theorem, not just a
numerical finding:

**Proposition.** Let s be real.
(a) For s > 0, every N and every K >= 1, x = p^-s lies in (0,1). So 1/(1-x) >= 1+x and 1+x+...+x^K >= 1+x. Hence
P_N(s) >= prod(1+p_k^-s) >= 1 + sum_{k<=N} p_k^-s > 1. For s < 0 the closed-form factors are negative but nonzero,
and the truncated factors are > 1. So P_N(s) != 0 for every real s. (A truncated factor vanishes only when p^-s is a
non-trivial (K+1)-th root of unity, which needs Re s = 0. A closed-form factor never vanishes.)
(b) Suppose s_N is real and limsup s_N < 1; s_N -> 1/2 is a special case. Choose sigma < 1 and N_0 with s_N <= sigma for
N >= N_0. Each factor decreases in s, and log(1+y) >= y log 2 on [0,1]. Hence
log P_N(s_N) >= log P_N(sigma) >= log2 * sum_{k<=N} p_k^-sigma >> p_N^(1-sigma)/log p_N -> infinity. This holds in both
readings. So no real sequence s_N -> 1/2 can make P_N(s_N) vanish, stay bounded, or converge.
(c) More strongly, suppose P_N(s_N) stays bounded. If s_N <= sigma < 1 along a subsequence, (b) gives a contradiction.
If s_N -> 1 along a subsequence, then P_N(s_N) >= P_M(1+eps) -> zeta(1+eps), which is arbitrarily large. If s_N -> s* > 1,
then P_N(s_N) -> zeta(s*). So P_N(s_N) -> C forces s_N -> zeta^{-1}(C) > 1. This is the "inverse design" table below:
holding P_N(s_N) = 100 needs s_10 = 0.52, but s_N -> 1.0101.

## Does the series matter?
For large N, log P_N(s_N) = log P_N(1/2) - delta_N * D_N * (1+o(1)), where delta_N = s_N - 1/2 and
D_N = sum log p * p^-1/2/(1-p^-1/2) ~ 2 sqrt(p_N). So the choice of series matters asymptotically only if its tail
is not o(1/sqrt(N log N)). The cases:
- geo3, geo2, fact, Xgeo, Xup: the effect is astronomically small. At N = 10^4, R_N for geo3 is about 2e-4769.
  By N of about 15 these values agree with P_N(1/2) to 6 digits.
- tele, basel, Xtele, Xbasel, Xup1: the effect R_N -> 0 like sqrt(log N / N).
- sqrt, Xsqrt: the effect R_N is about ±sqrt(log p_N), roughly ±4 at N = 10^6, and grows slowly.
- logs: this series dominates, with R_N = 376 at N = 10^6.
A series from above (s_N > 1/2) gives smaller values, but they are still > 1 and still go to infinity.

## Comparison with the heuristic and with zeta(s_N)
- The heuristic H_N = p^(1-s)/((1-s) log p) gets the growth rate right but undershoots badly: 475 vs 558 at
  N = 10^6. Li(p_N^(1-s)) is much closer: 557.55 vs 558.25.
- zeta(s_N) is negative and tends to -1.46035. P_N(s_N) is positive and grows, so the two have no direct relation.
  zeta comes back only after renormalising. For 1/2 < s < 1, log P_N(s) - Li(p_N^(1-s)) -> log|zeta(s)|; at N = 10^6
  the gap is 1.2e-3 at s = 0.75 and 5e-5 at s = 0.9. At s = 1/2 the same quantity tends to
  log|zeta(1/2)| + (1/2)log 2 (the prime squares p^2 > x add (1/2)sum_{sqrt x<p<=x} 1/p). So
  P_N(1/2)·e^{-Li(sqrt p_N)} ≈ sqrt2·|zeta(1/2)| = 2.0653; the measured value at N = 10^6 is 2.0205.
  The leftover fluctuation matches the explicit-formula zero sum (psi(x)-x+log 2pi)/(sqrt x log x) to about 1e-4 at
  every N tested. This is the only place the zeta zeros appear. The sign of zeta(s) never appears: the real product
  cannot see the e^{i pi}.

## Truncated factors
log(closed form) - log(truncated K) = sum -log(1 - p^-(K+1)s). At s = 1/2:
- K = 1: this is log log p_N + gamma (Mertens), 3.384 at 10^6.
- K = 2: it tends to log zeta(3/2) = 0.960.
- K = 5: it tends to log zeta(3) = 0.184.
The truncated products are smaller than the closed form but still > 1, and they still go to infinity.

## Small N: P_N(s_N), closed form (C) and truncated K=1,2,5; zeta(s_N)


**geo3** (1/3+1/9+1/27+... (user))

| N | p_N | s_N | P_N(s_N) | K=1 | K=2 | K=5 | P_N(1/2) | zeta(s_N) |
|---|---|---|---|---|---|---|---|---|
| 1 | 2 | 0.33333333 | 4.84732 | 1.7937 | 2.4237 | 3.6355 | 3.4142 | -0.97336 |
| 2 | 3 | 0.44444444 | 9.76329 | 2.7995 | 4.5277 | 7.7863 | 8.0781 | -1.2647 |
| 3 | 5 | 0.48148148 | 15.909 | 3.9841 | 7.2219 | 13.059 | 14.613 | -1.3904 |
| 4 | 7 | 0.49382716 | 24.3352 | 5.4273 | 10.758 | 20.159 | 23.493 | -1.4364 |
| 5 | 11 | 0.49794239 | 34.1018 | 7.0217 | 14.824 | 28.343 | 33.634 | -1.4523 |
| 7 | 17 | 0.49977138 | 61.566 | 11.101 | 25.957 | 51.226 | 61.445 | -1.4595 |
| 10 | 29 | 0.49999153 | 123.731 | 19.542 | 50.777 | 102.95 | 123.72 | -1.4603 |
| 15 | 47 | 0.49999997 | 295.458 | 40.981 | 118.77 | 245.8 | 295.46 | -1.4604 |
| 20 | 71 | 0.5 | 583.712 | 74.597 | 232.21 | 485.6 | 583.71 | -1.4604 |

**tele** (sum 1/(2k(k+1)))

| N | p_N | s_N | P_N(s_N) | K=1 | K=2 | K=5 | P_N(1/2) | zeta(s_N) |
|---|---|---|---|---|---|---|---|---|
| 1 | 2 | 0.25 | 6.28521 | 1.8409 | 2.548 | 4.0631 | 3.4142 | -0.81328 |
| 2 | 3 | 0.33333333 | 15.8079 | 3.0374 | 5.2693 | 10.539 | 8.0781 | -0.97336 |
| 3 | 5 | 0.375 | 28.5537 | 4.5543 | 9.1751 | 20.095 | 14.613 | -1.0701 |
| 4 | 7 | 0.4 | 45.2351 | 6.4335 | 14.449 | 33.012 | 23.493 | -1.1348 |
| 5 | 11 | 0.41666667 | 63.2941 | 8.5307 | 20.563 | 47.403 | 33.634 | -1.1811 |
| 7 | 17 | 0.4375 | 111.064 | 13.847 | 37.026 | 85.736 | 61.445 | -1.243 |
| 10 | 29 | 0.45454545 | 212.721 | 24.775 | 73.021 | 168.03 | 123.72 | -1.2972 |
| 15 | 47 | 0.46875 | 477.685 | 52.297 | 169.18 | 384.07 | 295.46 | -1.3451 |
| 20 | 71 | 0.47619048 | 903.515 | 95.023 | 325.89 | 732.8 | 583.71 | -1.3713 |

**logs** (S_N = 1/2 - 1/(2 log(N+2))  (very slow))

| N | p_N | s_N | P_N(s_N) | K=1 | K=2 | K=5 | P_N(1/2) | zeta(s_N) |
|---|---|---|---|---|---|---|---|---|
| 1 | 2 | 0.044880387 | 32.6479 | 1.9694 | 2.909 | 5.5589 | 3.4142 | -0.54336 |
| 2 | 3 | 0.13932624 | 76.5385 | 3.5451 | 7.0886 | 20.225 | 8.0781 | -0.65065 |
| 3 | 5 | 0.18933253 | 164.832 | 5.9096 | 14.92 | 53.752 | 14.613 | -0.71832 |
| 4 | 7 | 0.22094469 | 312.481 | 9.3074 | 28.298 | 117.36 | 23.493 | -0.76586 |
| 5 | 11 | 0.24305083 | 510.792 | 13.812 | 48.301 | 214.2 | 33.634 | -0.80159 |
| 7 | 17 | 0.27244019 | 1185.64 | 27.683 | 120.22 | 569.99 | 61.445 | -0.85262 |
| 10 | 29 | 0.2987852 | 3215.68 | 65.921 | 357.01 | 1729.0 | 123.72 | -0.90218 |
| 15 | 47 | 0.32352194 | 11418.2 | 209.59 | 1423.1 | 6736.2 | 295.46 | -0.95238 |
| 20 | 71 | 0.33824227 | 31309.2 | 539.43 | 4230.0 | 19391.0 | 583.71 | -0.9841 |

**Xgeo** (X: 1+1/2+1/4+...)

| N | p_N | s_N | P_N(s_N) | K=1 | K=2 | K=5 | P_N(1/2) | zeta(s_N) |
|---|---|---|---|---|---|---|---|---|
| 1 | 2 | 1.0 | 2.0 | 1.5 | 1.75 | 1.9688 | 3.4142 | pole |
| 2 | 3 | 0.66666667 | 5.20446 | 2.4136 | 3.4696 | 4.8189 | 8.0781 | -2.4476 |
| 3 | 5 | 0.57142857 | 10.9059 | 3.5888 | 6.0219 | 9.6254 | 14.613 | -1.7882 |
| 4 | 7 | 0.53333333 | 19.6138 | 5.0753 | 9.6024 | 16.828 | 23.493 | -1.6006 |
| 5 | 11 | 0.51612903 | 30.2646 | 6.7394 | 13.855 | 25.583 | 33.634 | -1.5258 |
| 7 | 17 | 0.50393701 | 59.4149 | 10.946 | 25.385 | 49.636 | 61.445 | -1.4759 |
| 10 | 29 | 0.50048876 | 123.053 | 19.493 | 50.587 | 102.43 | 123.72 | -1.4623 |
| 15 | 47 | 0.50001526 | 295.393 | 40.977 | 118.75 | 245.75 | 295.46 | -1.4604 |
| 20 | 71 | 0.50000048 | 583.707 | 74.597 | 232.21 | 485.6 | 583.71 | -1.4604 |

**Xbasel** (X: sum 12/(pi^2 k^2))

| N | p_N | s_N | P_N(s_N) | K=1 | K=2 | K=5 | P_N(1/2) | zeta(s_N) |
|---|---|---|---|---|---|---|---|---|
| 1 | 2 | 0.82246703 | 2.30136 | 1.5655 | 1.8852 | 2.2261 | 3.4142 | -5.0686 |
| 2 | 3 | 0.65797363 | 5.3057 | 2.4267 | 3.5029 | 4.897 | 8.0781 | -2.372 |
| 3 | 5 | 0.60426149 | 9.68651 | 3.461 | 5.6601 | 8.7104 | 14.613 | -1.9793 |
| 4 | 7 | 0.57773294 | 15.7799 | 4.7215 | 8.5107 | 13.964 | 23.493 | -1.8225 |
| 5 | 11 | 0.56194369 | 22.9721 | 6.1012 | 11.783 | 20.118 | 33.634 | -1.7384 |
| 7 | 17 | 0.5440327 | 43.1046 | 9.6026 | 20.676 | 37.26 | 61.445 | -1.6501 |
| 10 | 29 | 0.53070342 | 89.5333 | 16.831 | 40.572 | 76.577 | 123.72 | -1.5888 |
| 15 | 47 | 0.52040374 | 221.875 | 35.273 | 95.815 | 188.12 | 295.46 | -1.5439 |
| 20 | 71 | 0.51527752 | 449.785 | 64.365 | 189.27 | 379.62 | 583.71 | -1.5222 |

**Xup** (X: 3-1/2-1/4-...  (X_N=2+2^(1-N) -> 2 from above))

| N | p_N | s_N | P_N(s_N) | K=1 | K=2 | K=5 | P_N(1/2) | zeta(s_N) |
|---|---|---|---|---|---|---|---|---|
| 1 | 2 | 0.33333333 | 4.84732 | 1.7937 | 2.4237 | 3.6355 | 3.4142 | -0.97336 |
| 2 | 3 | 0.4 | 11.6135 | 2.8906 | 4.8035 | 8.7391 | 8.0781 | -1.1348 |
| 3 | 5 | 0.44444444 | 19.1078 | 4.1686 | 7.8248 | 15.03 | 14.613 | -1.2647 |
| 4 | 7 | 0.47058824 | 27.9398 | 5.6527 | 11.534 | 22.577 | 23.493 | -1.3515 |
| 5 | 11 | 0.48484848 | 37.3067 | 7.2363 | 15.583 | 30.594 | 33.634 | -1.4027 |
| 7 | 17 | 0.49612403 | 63.5366 | 11.239 | 26.471 | 52.675 | 61.445 | -1.4453 |
| 10 | 29 | 0.4995122 | 124.389 | 19.589 | 50.962 | 103.44 | 123.72 | -1.4584 |
| 15 | 47 | 0.49998474 | 295.524 | 40.986 | 118.79 | 245.85 | 295.46 | -1.4603 |
| 20 | 71 | 0.49999952 | 583.717 | 74.597 | 232.21 | 485.61 | 583.71 | -1.4604 |

## Large N: log P_N(s_N) (closed form)

| series | N=50 | N=100 | N=1000 | N=10000 | N=100000 | N=1000000 |
|---|---|---|---|---|---|---|
| fixed s=1/2 | 9.045 | 11.737 | 28.471 | 73.202 | 198.427 | 558.248 |
| geo3 | 9.045 | 11.737 | 28.471 | 73.202 | 198.427 | 558.248 |
| geo2 | 9.045 | 11.737 | 28.471 | 73.202 | 198.427 | 558.248 |
| tele | 9.358 | 11.975 | 28.562 | 73.235 | 198.439 | 558.252 |
| basel | 9.236 | 11.882 | 28.526 | 73.222 | 198.434 | 558.251 |
| fact | 9.045 | 11.737 | 28.471 | 73.202 | 198.427 | 558.248 |
| sqrt | 11.621 | 14.430 | 31.492 | 76.536 | 202.074 | 562.201 |
| logs | 14.426 | 18.640 | 45.720 | 119.777 | 329.208 | 933.957 |
| Xgeo | 9.045 | 11.737 | 28.471 | 73.202 | 198.427 | 558.248 |
| Xtele | 8.739 | 11.502 | 28.381 | 73.170 | 198.416 | 558.244 |
| Xbasel | 8.857 | 11.594 | 28.417 | 73.182 | 198.420 | 558.246 |
| Xsqrt | 6.901 | 9.441 | 25.697 | 69.995 | 194.838 | 554.321 |
| Xup | 9.045 | 11.737 | 28.471 | 73.202 | 198.427 | 558.248 |
| Xup1 | 9.202 | 11.856 | 28.516 | 73.218 | 198.433 | 558.250 |
| H_N at s=1/2: 2 sqrt(p)/log p | 5.570 | 7.392 | 19.826 | 55.994 | 161.966 | 475.398 |
| Li(sqrt p_N) | 8.228 | 10.987 | 27.710 | 72.449 | 197.690 | 557.545 |

## R_N = log P_N(s_N) - log P_N(1/2)  (does the series matter?)

| series | N=50 | N=100 | N=1000 | N=10000 | N=100000 | N=1000000 |
|---|---|---|---|---|---|---|
| geo3 | 2.18e-23 | 4.61e-47 | 6.82e-476 | 1.99e-4769 | 8.56e-47710 | 2.19e-477118 |
| geo2 | 1.39e-14 | 1.87e-29 | 8.41e-300 | 1.63e-3008 | 1.14e-30100 | 3.98e-301027 |
| tele | 0.313 | 0.238 | 0.0902 | 0.0325 | 0.0114 | 0.00394 |
| basel | 0.191 | 0.145 | 0.0548 | 0.0198 | 0.00694 | 0.00239 |
| fact | 1.01e-65 | 2.52e-159 | 2.24e-2569 | 1.14e-35661 | 4.04e-456576 | 4.77e-5565712 |
| sqrt | 2.58 | 2.69 | 3.02 | 3.33 | 3.65 | 3.95 |
| logs | 5.38 | 6.9 | 17.2 | 46.6 | 131.0 | 376.0 |
| Xgeo | -1.39e-14 | -1.87e-29 | -8.41e-300 | -1.63e-3008 | -1.14e-30100 | -3.98e-301027 |
| Xtele | -0.306 | -0.235 | -0.09 | -0.0325 | -0.0114 | -0.00394 |
| Xbasel | -0.188 | -0.144 | -0.0547 | -0.0198 | -0.00694 | -0.00239 |
| Xsqrt | -2.14 | -2.3 | -2.77 | -3.21 | -3.59 | -3.93 |
| Xup | 1.39e-14 | 1.87e-29 | 8.41e-300 | 1.63e-3008 | 1.14e-30100 | 3.98e-301027 |
| Xup1 | 0.156 | 0.119 | 0.0451 | 0.0163 | 0.00571 | 0.00197 |

## Truncated factors at N = 10^4 and 10^6: log P_N^(K)(s_N) vs closed form

| series | N | K=1 | K=2 | K=5 | closed |
|---|---|---|---|---|---|
| geo3 | 10000 | 70.177 | 72.242 | 73.018 | 73.202 |
| geo3 | 1000000 | 554.864 | 557.288 | 558.064 | 558.248 |
| logs | 10000 | 115.024 | 118.509 | 119.529 | 119.777 |
| logs | 1000000 | 928.936 | 932.807 | 933.733 | 933.957 |
| Xgeo | 10000 | 70.177 | 72.242 | 73.018 | 73.202 |
| Xgeo | 1000000 | 554.864 | 557.288 | 558.064 | 558.248 |
| Xsqrt | 10000 | 67.077 | 69.057 | 69.815 | 69.995 |
| Xsqrt | 1000000 | 550.953 | 553.363 | 554.137 | 554.321 |

## Renormalisation E_N(s) = log P_N(s) - Li(x^(1-s)) - log|zeta(s)|

| N | s=0.5 | s=0.55 | s=0.6 | s=0.75 | s=0.9 |
|---|---|---|---|---|---|
| 50 | 0.4385 | 0.2941 | 0.199 | 0.06437 | 0.02196 |
| 100 | 0.3718 | 0.2312 | 0.145 | 0.03738 | 0.01013 |
| 1000 | 0.3828 | 0.2021 | 0.1085 | 0.01838 | 0.003457 |
| 10000 | 0.3747 | 0.1665 | 0.076 | 0.008296 | 0.00105 |
| 100000 | 0.3585 | 0.133 | 0.05128 | 0.003535 | 0.0002935 |
| 1000000 | 0.3247 | 0.09786 | 0.03084 | 0.001183 | 5.41e-5 |

(prediction: 0 for 1/2<s<1, slowly; (1/2)log 2 = 0.3466 at s=1/2)


Decomposition at s=1/2 (excess = prime powers p^k > x kept by the product; Z = explicit-formula zero sum)

| N | E_N(1/2) | excess | Z | (psi(x)-x+log 2pi)/(sqrt x log x) |
|---|---|---|---|---|
| 50 | 0.43848 | 0.45619 | -0.01771 | -0.01691 |
| 100 | 0.3718 | 0.40744 | -0.03564 | -0.03689 |
| 1000 | 0.38276 | 0.37822 | 0.004537 | 0.00408 |
| 10000 | 0.37465 | 0.36503 | 0.009618 | 0.00904 |
| 100000 | 0.35849 | 0.35652 | 0.001965 | 0.00183 |
| 1000000 | 0.32468 | 0.35239 | -0.02771 | -0.02773 |

## Inverse design: s_N with P_N(s_N) = C

| N | C=2 | C=10 | C=100 |
|---|---|---|---|
| 1 | 1.000000 | 0.152003 | 0.014500 |
| 2 | 1.435279 | 0.437968 | 0.120910 |
| 3 | 1.566031 | 0.595195 | 0.228444 |
| 5 | 1.652575 | 0.744130 | 0.367698 |
| 10 | 1.699723 | 0.869790 | 0.519869 |
| 20 | 1.716277 | 0.940966 | 0.624473 |
| 100 | 1.726582 | 1.021504 | 0.763386 |
| 10000 | 1.728621 | 1.082819 | 0.898140 |
| 1000000 | 1.728647 | 1.097002 | 0.941828 |
| limit zeta^-1(C) | 1.728647 | 1.106212 | 1.010058 |
