# Catalogue: modified N-prime Euler products that do vanish

Script: `run.py` in this folder (runs in about 2 minutes). Raw output: `output.txt` in this folder.
Notation: P_N(s) = prod_{k<=N} 1/(1-p_k^-s), chi(s) = 2^s pi^(s-1) sin(pi s/2) Gamma(1-s)
= (2 pi)^s / (2 cos(pi s/2) Gamma(s)), theta = Riemann-Siegel theta, chi(1/2+it) = e^{-2i theta(t)}.
Reference values: zeta(1/2) = -1.4604, zeta < 0 on (0,1); gamma_1..6 = 14.135, 21.022, 25.011, 30.425, 32.935, 37.586.

"A series that hits a zero at every step" means a series whose N-th partial sum s_N is an exact zero of F_N.

---------------------------------------------------------------------------------------------------

## 1. Truncated factors F_N^K(s) = prod (1 + p^-s + ... + p^-Ks), K = 1, 2, 3

**Proof.** With x = p^-s each factor is (1 - x^{K+1})/(1 - x). It vanishes iff x^{K+1} = 1 and x != 1. Then
|x| = p^-sigma = 1, so sigma = 0, and s = 2 pi i n /((K+1) log p) with (K+1) not dividing n. Two primes never
share a zero (q^n = p^m is impossible), so every zero is simple. For real s every term is positive, so the
factor is > 1 and there is **no real zero anywhere**.

**Numerics.** The argument principle on [-1,1] x [-40,40] counts exactly the predicted number of zeros for
every (K, N) tested: 8, 42, 128 (K=1); 18, 86, 260 (K=2); 26, 128, 392 (K=3). |F| at the predicted zeros
is below 1e-12. The minimum of F on the real interval [-5,5] is 1.03 or more.

**Series.** Take s_N to be a zero of the newest factor: s_N = 2 pi i n_N /((K+1) log p_N).
- With n_N = 1 the series converges to **0**.
- Choosing n_N by rounding, it converges to **any point i t0 of the imaginary axis**, for example i gamma_1:
  t_N = 13.93, 14.45, ... for K=1. The error is at most pi/((K+1) log p_N): 0.11 even at N = 10^5.
- Re s_N = 0 at every step, so a limit of 1/2 is impossible.

**Zeta?** No. Each lattice belongs to a single prime, with spacing 2 pi/((K+1) log p). For Re s > 1 the
infinite product equals zeta(s)/zeta((K+1)s). The zeros of the finite products stay on Re s = 0 for every N
and never move toward the zeros of that limit.

## 2. Reciprocal R_N(s) = prod (1 - p^-s) and alternating A_N(s) = prod 1/(1 + p^-s)

**R_N.** A factor vanishes iff p^-s = 1, i.e. s = 2 pi i m/log p. So all zeros lie on Re s = 0, and **s = 0 is
a real zero of order N** (1 - p^0 = 0). Numerics: winding numbers 9, 43, 132 match the predictions, and
R_N(eps)/eps^N = prod log p (checked).

R_N(s_N) does tend to 0 along s_N -> 1/2. For example log R_N(1/2) = -198.4 at N = 10^5, which matches
-li(sqrt p_N) - (1/2) loglog p_N = -199.0. Along 1/3 + 1/9 + ... we get R_60(s_60) = 6e-5. But this happens at
**every** real s in (0,1]: the Euler product diverges there. In fact 1/zeta(1/2) = -0.685.

**A_N.** It has no zeros at all, since |A_N(s)| >= prod 1/(1+p^-sigma) > 0. Its poles lie at
s = i(2m+1) pi/log p.

**Series.** For R_N: the trivial series 0 + 0 + ..., or a complex series steered to any point i t0, as in 1.
For A_N: none is possible.

**Zeta?** No. (1/zeta has no zeros; its zero at s = 1 is only approached, via R_N(1) ~ e^{-gamma}/log p_N.)

## 3. Twisted factors prod (1 - a_p p^-s)^{±1}

**Proof.** 1 - a_p p^-s = 0 iff p^s = a_p iff s = (log|a_p| + i(arg a_p + 2 pi m))/log p. So the zeros lie on
Re s = log|a_p|/log p, which is checked to 1e-30 for arbitrary complex a_p. With exponent -1 the same points
are poles, and there are no zeros.

**a_p = sqrt p.** Here Q_N(s) = prod (1 - p^{1/2-s}) = R_N(s - 1/2). Its zeros lie exactly on Re s = 1/2, and
s = 1/2 is a zero of order N at every step. This is a pure relabelling: it is the "1 - p^0 = 0" zero of
item 2, shifted by 1/2. The infinite product converges only for Re s > 3/2, and its continuation
1/zeta(s - 1/2) equals 1/zeta(0) = **-2** at s = 1/2. So the zero does not survive.

**Series.**
- The trivial series 1/2 + 0 + 0 + ...
- A non-trivial complex series s_N = 1/2 + 2 pi i/log p_N, which converges to **1/2** (|Q_N(s_N)| < 1e-29).
- The same construction can be steered to 1/2 + i t for **any** t. It reaches gamma_1 and 17 equally well
  (t_N = 14.28 and 16.96 at N = 10^5). So the zeros carry no information.

**Fitted twist.** Put a_{p_k} = p_k^{s_k}, where s_k is the user's own series. Then
F_N(s) = prod_k (1 - p_k^{s_k - s}) vanishes at s_N for every N. Checked for 1/3 + 1/9 + ..., where F_N(s_N) = 0
exactly. This works for any series, so it means nothing: the zero always comes from the newest factor alone.
As s_N -> 1/2 the twist tends to a_p = sqrt p.

## 4. Antisymmetric D_N(s) = P_N(s) - chi(s) P_N(1-s)

**Proof of the forced zero.** Because chi(s) chi(1-s) = 1, we have D_N(s) = -chi(s) D_N(1-s). Since
chi(1/2) = 1, this gives D_N(1/2) = -D_N(1/2) = 0 for every N.

**No other real zero in (0,1).** On (0,1), D_N = P_N(1-sigma) [f(sigma) - chi(sigma)], where
f = P_N(sigma)/P_N(1-sigma) is strictly decreasing with f(1/2) = 1. chi is strictly increasing, because
(log chi)' = log 2 pi + (pi/2) cot(pi sigma/2) - psi(1-sigma) > 0. Hence 1/2 is the only real zero in (0,1), and
it is simple. Numerics: D_N'(1/2) = -29.8, -94.7, -631, -2.4e4, -1.2e6 for N = 1, 2, 5, 20, 60.

**Other real zeros (scan of [-12.5, 13.5]).**
- Zeros converge super-exponentially to the trivial zeros -2k. This comes from chi(-2k) = 0 together with
  P_N(-2k) -> 0. At N >= 10 they equal -2, -4, ..., -12 to 30 digits.
- Their mirrors 1 - r sit right beside the poles 3, 5, 7, ... of chi. For N >= 10 they are too close to the
  poles to resolve.
- For odd N there is one drifting zero z_N in (-1,0), and its mirror lies in (1,2). The values are
  z_N = -0.61, -0.46, -0.34, -0.245, -0.188 for N = 5, 7, 11, 21, 41. So z_N -> 0 slowly, and the mirror -> 1,
  which is the **pole** of zeta.

**Critical line.** There D_N = 2i e^{-i theta} |P_N| sin(phi_N), where phi_N = theta(t) + arg P_N(1/2+it).
So D_N vanishes where phi_N is in pi Z, while Gonek's form vanishes where phi_N is in pi/2 + pi Z.
- *Cluster at 1/2.* The slope phi_N'(0) = theta'(0) - sum log p/(sqrt p - 1) is about -2 sqrt p_N. This
  produces zeros at 1/2 ± i k pi/|phi_N'(0)|. The first one is t_1 = 0.0638, 0.0172, 0.00481, 0.00137 for
  N = 10^2, 10^3, 10^4, 10^5, against pi/(2 sqrt p_N) = 0.0675, 0.0177, 0.00485, 0.00138. This is the
  divergence of P_N at 1/2 (the earlier growth exp(2 sqrt p/log p)), seen through the phase. It also
  accounts for the excess zeros of Gonek-type models.
- *Higher up.* D_N has far more zeros than zeta: 12, 33, 84, 148 in (0,40] for N = 1, 5, 100, 1000, against
  6 for zeta. They are spread uniformly across the gaps between zeta zeros (relative positions u range over
  0.05..0.95). The distance from gamma_1..6 to the nearest D-zero is 0.3-0.9, whereas for Gonek zeros it is
  0.001-0.09 (N = 10-100). The D-zeros are where phi_N wobbles across a multiple of pi on the plateau between
  jumps. The pi/2-crossings (Gonek) are the jumps, and those sit near zeta zeros.
- *Off the line.* The argument principle on [0.1,0.9] x [-30,30] gives 4, 8, 16, 20, 24, 32 off-line zeros
  for N = 1, 2, 3, 5, 10, 30, and 136 for N = 100 on |t| < 20. Examples: 0.2103 ± 26.748i and 0.7897 ± 26.748i
  (N = 1); 0.1367 + 9.322i and 0.8633 + 9.322i (N = 5).

**Series.**
- The trivial series 1/2 + 0 + 0 + ...
- A non-trivial complex series s_N = 1/2 + i t_1(N), which converges to **1/2** like pi/(2 sqrt p_N). It starts
  at 1/2 + 1.855i, then 1/2 + 0.985i, 1/2 + 0.665i, ...
- No non-constant real series exists.

**Zeta?** No. zeta(s) - chi(s) zeta(1-s) = 0 identically, so D_N approximates the zero function. Its zeros
are the sign changes of the approximation error, plus the 1/2-cluster. In L-function language D_N is the
"root number -1" combination; zeta has root number +1 (see 6c).

## 5. chi(s) P_N(1-s), G_N(s) = P_N(s) + chi(s) P_N(1-s), and Gonek's P_N(s) + chi(s) P_N(conj s), on the real axis

**chi(s) P_N(1-s).** Its zeros are **exactly 0, -2, -4, ...** for every N. P_N(1-s) never vanishes. In the
form (2 pi)^s / (2 cos(pi s/2) Gamma(s)), chi vanishes only at the poles of Gamma, s = 0, -1, -2, ..., and
the zeros of cos cancel the odd ones. For Re s < 0 it converges to zeta(s): at s = -1 the values are
-0.0815, -0.0832, -0.08329 against -1/12. So -2, -4, ... are the genuine trivial zeros, but they come from
chi and not from the primes. The zero at 0 is spurious, since zeta(0) = -1/2 (the pole of zeta(1-s) has
been truncated away). On (0,1) the function is positive. The series is the constant -2 + 0 + 0 + ...

**G_N.** It satisfies G_N(1-s) = chi(1-s) G_N(s). On (0,1) both terms are positive, so there is **no zero
there**: G_N(1/2) = 2 P_N(1/2) -> +inf, whereas zeta(1/2) < 0.
- Its real zeros r_N converge super-exponentially to -2k, with mirrors beside 3, 5, 7, ...
- For even N there is a drifting z_N -> 0 (-0.52, -0.36, -0.25, -0.165 at N = 6, 10, 20, 60), with
  mirror -> 1.
- **Real series with an exact zero at every step (N >= 3), converging to the trivial zero -2:** s_N = r_N, with
  r_N + 2 = -5.0e-2, +1.2e-3, -9.9e-6, +5.9e-8, +5.7e-13, +1.3e-18 for N = 3, 4, 5, 6, 8, 10.

**Gonek's form (harness `symmetrised`).** On the real axis it equals P_N(sigma)(1 + chi(sigma)). Its zeros are
exactly the points where chi(sigma) = -1, **independent of N**: 17.406, 18.921, 21.007, then pinned next to
every odd integer >= 23. The mirrors are -16.406, -17.921, -20.007, -21.9994, -24.00005, ..., which
approach -2k. There are none in (-16.4, 17.4), and zeta(17.406) = 1.0000058. This is a chi artifact.

**Persisting real zeros near 1/2:** none in any of the three.

## 6. Further modifications with a real zero at 1/2 at every step

- **(a) Insert one factor:** (1 - 2^{1/2-s}) P_N(s). It is 0 at 1/2 for every N, and at 1/2 + 9.0647 i m
  (a single-prime lattice). The limit (1 - 2^{1/2-s}) zeta(s) also vanishes at 1/2, but only because we
  multiplied by that factor.
- **(a2) Twist plus truncation:** prod (1 + p^{1/2-s}). All its zeros lie exactly on Re s = 1/2, at
  1/2 + i(2m+1) pi/log p. There is no real zero: the value at 1/2 is 2^N.
- **(b) Eta type:** (1 - 2^{1-2s}) P_N(2s) = 0 at s = 1/2 for every N. Yet the limit is eta(2s), which equals
  eta(1) = log 2 = 0.693 at s = 1/2. So a zero at every step need not survive the limit. At s = 0.501 the
  value is only 0.0087 (N = 10) and 0.034 (N = 10^5): convergence needs log p_N of about 500.
- **(c) Arithmetic analogue: elliptic-curve L-functions.**
  - 37a1 has root number -1 and rank 1. Its central zero is forced by antisymmetry, exactly as for D_N, but
    here it is genuine (Birch and Swinnerton-Dyer conjecture).
  - Its partial Euler products at the centre never vanish but decay like C/log x. Product times log x =
    0.147, 0.147, 0.120, 0.1214 at x = 10^2..10^5, against Goldfeld's constant L'(1)/(sqrt2 e^gamma) = 0.1215.
  - 11a1 (rank 0) gives 0.1797, against L(1)/sqrt2 = 0.1795.
  - zeta has root number +1, and its products at 1/2 diverge to +inf instead.

## Summary table

| object | where zeros lie | real zero near 1/2 every step? | constructed series and limit | related to zeta zeros? |
|---|---|---|---|---|
| prod(1+...+p^-Ks), K=1,2,3 | Re s=0 only, at 2 pi i n/((K+1) log p) with (K+1) not dividing n; no real zero | no (F > 1 on R) | complex s_N = 2 pi i n_N/((K+1) log p_N) -> 0 or any i t0 | no: single-prime lattices |
| prod(1-p^-s) | 2 pi i m/log p; s=0 has order N | real zero at 0, not 1/2 | 0+0+...; complex -> any i t0 | no |
| prod 1/(1+p^-s) | none (poles only) | no | impossible | no |
| prod(1-p^{1/2-s}) (a_p = sqrt p) | 1/2 + 2 pi i m/log p; order N at 1/2 | yes, exactly 1/2 | 1/2+0+...; complex 1/2 + 2 pi i/log p_N -> 1/2, or -> 1/2+it for any t | no: equals R_N(s-1/2); limit at 1/2 is -2 |
| fitted twist a_{p_k} = p_k^{s_k} | s_k + 2 pi i m/log p_k | yes, by construction | any series, e.g. 1/3+1/9+... -> 1/2 | no |
| P_N(s) - chi(s) P_N(1-s) | 1/2; -> -2k; beside 2k+1; z_N -> 0 (odd N); 1/2 ± i k pi/(2 sqrt p_N); dense on the line; off-line zeros | yes, forced by symmetry | 1/2+0+...; complex 1/2 + i t_1(N), t_1 ~ pi/(2 sqrt p_N) -> 1/2 | no: approximates the zero function; line zeros fall between zeta zeros |
| chi(s) P_N(1-s) | exactly 0, -2, -4, ... | no (> 0 on (0,1)) | -2+0+... -> -2 | trivial zeros only (from chi); 0 is spurious |
| P_N(s) + chi(s) P_N(1-s), real axis | r_N -> -2k; beside 2k+1; z_N -> 0 (even N); none in (0,1) | no | real r_N -> -2 super-exponentially | trivial zeros only, via chi |
| Gonek form on R: P_N(1+chi) | chi = -1: 17.406, 18.921, 21.007, ...; -16.406, ... -> -2k | no (nearest at ±17) | constant 17.406 | no (zeta(17.406) = 1.000006) |
| (1-2^{1/2-s}) P_N(s) | 1/2 + 9.0647 i m | yes, inserted by hand | 1/2+0+... | no |
| (1-2^{1-2s}) P_N(2s) | 1/2 + i pi m/log 2 | yes | 1/2+0+... | no: limit eta(1) = log 2 |
| L(E,s), 37a1 (root number -1) | genuine central zero; products ~ 0.12/log x | antisymmetrised version: forced | — | arithmetic (rank 1), not zeta |

## Verdict

No modification found has a real zero at 1/2 at every step that also reflects something true about zeta.
Every such zero has one of three sources:

1. **Symmetry.** D_N, through D(s) = -chi(s) D(1-s) and chi(1/2) = 1.
2. **A single factor.** The shifted "1 - p^0 = 0" zero, an inserted (1 - 2^{1/2-s}) or (1 - 2^{1-2s}), or the
   fitted twist.
3. **The divergence of the Euler product at 1/2.** This gives the complex cluster 1/2 ± i k pi/(2 sqrt p_N).

zeta itself has zeta(1/2) = -1.4604 and no zero on (0,1). Example 6b shows that a zero at every finite stage
can disappear in the limit.

The only real zeros that reflect true zeta facts are the trivial zeros -2, -4, ..., which come from chi.
Complex zeros of the pure product variants are single-prime lattices on vertical lines. They become dense as
N grows, so a series can be steered to any point of the line, which is exactly why they carry no information.
The only construction whose zeros track zeta zeros is Gonek's symmetrised model (its pi/2-crossings), which
another agent is handling.
