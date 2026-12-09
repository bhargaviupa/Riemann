> Update: the mean square of ζ and the Hardy–Littlewood theorem N₀(T)≫T are now proved in full in
> `H5-mean-square-and-hardy-littlewood.md`. The outlines below remain outlines for Selberg, Levinson, Conrey.

# H3. How many zeros are on the line? (outline — statements and mechanisms, not proofs)

Status: **PARTIAL (outline)**. Proved in this repo: Hardy's theorem (file H2). Verified numerically
here: all zeros up to height 1419.7 are on the line and simple. Everything else in this file is a
statement with the idea of its proof; constants are quoted from memory (conf M).

N₀(T)=#{0<γ≤T: ζ(½+iγ)=0}; N(T)~(T/2π)log T (file 04).

| year | result | new idea |
|---|---|---|
| 1914 Hardy | N₀(T)→∞ | Z(t) real; theta function vanishes to infinite order at x=i (file H2, proved) |
| 1921 Hardy–Littlewood | N₀(T)≥cT | compare ∫_t^{t+H}Z with ∫_t^{t+H}|Z| on average over t |
| 1942 Selberg | N₀(T)≥cT log T | **mollifier**: damp the large values of ζ by |φ(½+it)|², φ²≈1/ζ |
| 1974 Levinson | >1/3 of zeros | zeros of ζ on the line ↔ argument of ζ+ζ'/L on the line; Littlewood's lemma + mollified mean square |
| 1989 Conrey | >2/5 | longer mollifier (length T^{4/7−ε}) via Kloosterman-sum estimates |
| 2011–2020 | 0.4105 (Bui–Conrey–Young), 0.4128 (Feng), >5/12 (Pratt–Robles–Zaharescu–Zeindler) | better mollifiers |

## Mechanisms in one paragraph each
**Hardy–Littlewood.** If Z has no zero in (t,t+H) then |∫_t^{t+H}Z|=∫_t^{t+H}|Z|. One shows, in
mean square over t∈[T,2T], that the left side is much smaller than the right for a positive
proportion of t (H a large constant). Each such t gives a zero; this yields ≫T zeros. The loss of
the factor log T comes from the occasional large values of |ζ|, which dominate the mean values.

**Selberg.** Replace Z by Z·|φ(½+it)|² with φ(s)=Σ_{n≤X}β_nn^{-s}, β chosen so that φ² imitates
1/ζ. The mollified function has the same sign changes but bounded moments on intervals of length
H≈c/log T, which is the mean spacing. Hence a positive proportion.

**Levinson.** Let h(s)=π^{-s/2}Γ(s/2), so hζ is real on the line. Zeros on the line are detected by
the argument of G(s)=ζ(s)+ζ'(s)/L(s) (L≈log(t/2π)) on σ=½; the number missed is controlled by the
number of zeros of G to one side, which Littlewood's lemma bounds by ∫log|ψG| ≤ ½T log((1/T)∫|ψG|²)
on a line σ=½−R/log T, with mollifier ψ of length T^θ. The mean square can be evaluated
asymptotically for θ<½ (Levinson), θ<4/7 (Conrey), giving the proportions above.

**What stops at 5/12.** Only the length of the mollifier for which the mollified mean square can be
evaluated. Farmer's "θ=∞ conjecture" says the same asymptotic holds for every θ, which would give
100% (as a density statement — still not RH).

## What would be needed to *prove* these here
Mean-value theorems for Dirichlet polynomials (Montgomery–Vaughan), the approximate functional
equation with error terms (file 07, Part B), and the mollified second-moment asymptotics. None is
beyond Level 0 in principle; each is long. Tracked as H.afe, H.hl, H.sel, H.lev, H.con.

## Numerical verification (`python3 src/line_check.py`)
Z(t) changes sign exactly 1000 times on [10, 1419.72], so there are at least 1000 zeros on the line
there. Independently, the argument principle (file 04: arg ζ followed numerically along the contour)
gives S(1419.72)=0.3255 and N(1419.72)=999.6745+0.3255=1000.0000. The two counts agree, so the first
1000 zeros are all on the line and simple (floating-point numerics, not interval arithmetic) (known far beyond: ~10¹³ zeros, Gourdon; Platt–Trudgian
to height 3·10¹²).


**Update (H8).** Levinson's theorem (κ>0.34, simple zeros) is now proved in full in `H8-levinson.md`; Selberg's
statement N₀(T)≥cT log T follows from it. The outlines above of Selberg's own method and of Conrey's 2/5 remain outlines.

**Update (H9).** General weights P, Q are treated in `H9-levinson-general-weights.md` (0.3658 with θ<½). Conrey's 2/5 is cited.
