# Q1. The spectral / quantum side: dictionary, statistics, and experiments on our own zeros

Status: **dictionary and numerics are done and reproducible; the deep theorems (Montgomery,
Selberg trace formula, Berry–Keating, Connes) are stated, not proved here.** A proof of RH was announced on 20 November 2026 (see P1), unrelated to this file; nothing
below supports it beyond the known numerical facts.

## 1. The dictionary (every line is already a theorem in files 02–05)
| quantum chaos | zeta | where proved |
|---|---|---|
| energy levels E_n | ordinates γ_n (zeros ρ=½+iγ_n, if RH) | file 02: ξ(½+it)=ξ(½)∏(1−t²/α²) = "det(1−t²H⁻²)" |
| smooth counting (Weyl law) N̄(T) | (T/2π)log(T/2π)−T/2π+7/8 | file 04, Thm 7 |
| fluctuation of the count | S(T)=(1/π)arg ζ(½+iT), |S|=O(log T) | file 04 |
| trace formula (Gutzwiller) | Ψ(x)=x−Σ_ρ x^ρ/ρ−… (von Mangoldt) | file 05, Thm 8 |
| periodic orbits | prime powers p^k, length k·log p | explicit formula |
| orbit amplitude (hyperbolic: 1/√|det(M−1)|~e^{−L/2}) | log p / p^{k/2} | explicit formula |
| classical dynamics has no time-reversal symmetry ⇒ GUE | zeros ~ GUE (Dyson/Montgomery/Odlyzko) | experiment §3 (theorem: Montgomery, restricted range) |
| Hilbert–Pólya | RH ⇔ the γ_n are real | file 02: "RH ⇔ every α real" |

The explicit formula *is* a trace formula: spectral side Σ_ρ(·) = geometric side Σ_{p^k}(·). The
only part of the quantum-chaos analogy that is missing is the **operator**.

Where the 7/8 comes from (our proof, file 04): +1 from the factor s(s−1) (its argument rotates by π
along the contour), and −1/8 from the phase of Γ(¼+iT/2), i.e. (σ−½)π/2 with σ=¼. Berry–Keating's
phase-space count for H=xp reproduces the log terms; the constant needs a Maslov-type correction.

## 2. What is *not* established (be careful with headlines)
* Montgomery (1973), under RH: for the pair-correlation function F(α) one has
  F(α)=(1+o(1))T^{−2α}log T+α+o(1) for 0≤α≤1, i.e. the GUE form 1−(sin πu/πu)² is proved only
  against test functions with Fourier support in (−1,1). Consequence: ≥2/3 of the zeros are simple
  (under RH). Full GUE statistics for all n-point functions (Rudnick–Sarnak) are known for
  *restricted* support only. Proof uses Thm 8 with x=T^α and Montgomery–Vaughan/Gallagher mean values;
  not reproduced here (conf M on exact constants — check before citing).
* Berry–Keating (1999) H=xp: semiclassics gives N̄(E) but the classical flow is not chaotic/bounded;
  the quantization needs boundary conditions that are the open problem. Connes (1999): a trace
  formula on the adèle class space reproduces the zeros as an absorption spectrum; positivity (Weil)
  is equivalent to RH. Bender–Brody–Müller (2017): a PT-symmetric operator whose eigenvalues would be
  the γ_n *if* boundary conditions hold; its self-adjointness argument was disputed in the literature.
  None of these is a proof.
* Function fields: RH is a **theorem** (Hasse, Weil, Deligne); the zeros are Frobenius eigenvalues
  on étale cohomology, so a genuine "Hilbert–Pólya operator" exists there. What is missing over Q is
  the analogue of Frobenius/the curve.

## 3. Experiments on our own zeros (reproduce: `python3 src/spectral_stats.py`, `src/orbit_sum.py`)
Data: first 1000 zeros, 14.13…1419.42 (`data/zeros_1000.txt`, computed with mpmath).
Unfolded by x_n=N̄(γ_n) so the mean spacing is 1 (measured 1.0000).

| statistic | computed zeros | GUE | Poisson |
|---|---|---|---|
| variance of spacing | 0.144 | 0.178 (surmise) / 0.180 | 1.000 |
| P(spacing<0.5) | 0.073 | 0.112 | 0.393 |
| KS distance | 0.043 (to GUE surmise) | – | 0.322 |
| min spacing | 0.138 | – | ~0.001 |

* **Level repulsion is unmistakable** (Poisson is excluded decisively). The variance (0.144) is
  *below* the asymptotic GUE value: expected at low height from arithmetic corrections that decay
  like 1/log T (Bogomolny–Keating), not a contradiction.
* Pair correlation R₂(u): empirical 0.26/0.82/1.16/0.94 at u=0.35/0.65/0.95/1.25 vs 1−sinc²:
  0.34/0.81/1.00/0.97 — correct shape with the characteristic overshoot near u≈1 (Odlyzko).
* Number variance Σ²(L): 0.30, 0.34, 0.35, 0.30, 0.27 for L=1,2,3,5,8 versus GUE asymptotic
  0.22, 0.29, 0.33, 0.38, 0.43: Σ² *saturates* near 0.3 instead of growing like (1/π²)log L —
  Berry's saturation, caused by the shortest orbit (prime 2, length log 2) — a signature of the
  prime-orbit structure and **absent in pure GUE**.

### Gutzwiller test: is S(T) a sum over primes?
S(T)≈−(1/π)Σ_{n≤X}w(n)Λ(n)sin(T log n)/(√n log n), w(n)=1−log n/log X (a smoothed cutoff). Over
500 midpoints between consecutive zeros (heights up to 1419), correlation with the true S(T):

| orbits (prime powers ≤X) | sharp cutoff | smooth cutoff |
|---|---|---|
| 50 | 0.952 | 0.998 |
| 300 | 0.971 | 0.999 |
| 2000 | 0.982 | 0.999 |
| 20000 | 0.988 | 1.000 |

### "Zeros from primes" (blind): predicted zeros = upward half-integer crossings of
θ(t)/π+1+S_X(t) on [12,400] — no zeros used as input. All **202 of 202** zeros below 400 are found,
no false crossings, rms position error 0.038 / 0.019 / 0.012 mean spacings for X=50/300/2000.
Heisenberg-length rule: resolving individual zeros needs orbit lengths up to ≈log(T/2π)
(=4.15 at T=400; log 50=3.9).
(Known phenomenon — Berry & Keating, Keating; here reproduced from scratch. Caveat: the sum is
regularized by the smooth cutoff; with a sharp cutoff the convergence is only conditional.)

## 4. Exploratory directions (not claims)
1. **Orbit count vs height — first result** (`src/orbit_scaling.py`, zeros #10000–10150 in
   `data/zeros_10000_10150.txt`). Blind prediction (no zeros used as input) in three windows; rms
   position error in units of the local mean spacing, smooth cutoff at X:

   | X / (T/2π) | T≈300 (94 zeros) | T≈1350 (102 zeros) | T≈9940 (151 zeros) |
   |---|---|---|---|
   | no primes (θ only) | 0.243 | 0.267 | 0.261 |
   | 0.1 | 0.145 (4 orbits) | 0.137 (12) | 0.103 (50) |
   | 0.25 | 0.100 (8) | 0.097 (24) | 0.078 (96) |
   | 0.5 | 0.064 (14) | 0.076 (38) | 0.064 (161) |
   | 1 | 0.042 (23) | 0.060 (61) | 0.053 (277) |
   | 3 | 0.026 (49) | 0.044 (140) | 0.040 (680) |

   In every run the number of predicted crossings equals the number of true zeros (no missing or
   spurious zeros), even with a handful of orbits. Reading: (a) at fixed X/(T/2π) the accuracy is
   roughly height-independent (0.04–0.06 spacings at X=T/2π), consistent with the Heisenberg-length
   rule; (b) accuracy improves only slowly with X — roughly halving per decade — as expected from a
   conditionally convergent sum; (c) the one-to-one matching is **not** guaranteed in general: it
   must fail near close pairs of zeros (Lehmer phenomena), none of which lie in these windows.
   **Close pair, done** (`src/lehmer_pair.py`, zeros #6690–6730 in `data/zeros_6690_6730.txt`). The
   pair at 7005.0629, 7005.1006 has gap 0.042 mean spacings. Predicted positions of the two crossings,
   in mean spacings relative to the first zero (true values 0 and 0.042):

   | X | orbits | predicted positions | predicted gap | steepest rise of the count (levels per spacing) | 2·log X / log(T/2π) |
   |---|---|---|---|---|---|
   | 10² | 35 | −0.295, 0.437 | 0.73 | 1.5 | 1.31 |
   | 1115 = T/2π | 212 | −0.216, 0.300 | 0.52 | 2.1 | 2.00 |
   | 10⁴ | 1280 | −0.163, 0.231 | 0.39 | 2.7 | 2.63 |
   | 10⁵ | 9700 | −0.134, 0.192 | 0.33 | 3.3 | 3.28 |
   | 10⁶ | 78734 | −0.109, 0.163 | 0.27 | 4.0 | 3.94 |

   The prime sum sees the pair as one smeared double step. Its steepest slope follows
   2·log X/log(T/2π) closely: orbits of period up to log X resolve height differences of about
   2π/log X and no finer (Fourier uncertainty). Consequence: a gap of δ mean spacings needs
   log X ≈ log(T/2π)/δ, i.e. **X ≈ (T/2π)^{1/δ}**. Typical zeros (δ≈1) need X≈T/2π, the Heisenberg
   length; this pair would need X≈1115^{24}≈10^{72}. So the prime side locates typical zeros cheaply
   but is exponentially blind to near-collisions, which is exactly where a violation of RH would
   have to show up (two zeros meeting and leaving the line). One pair, one height: an observation
   consistent with the standard resolution heuristic, not a theorem.
2. **Corrections to GUE.** Fit the variance deficit 0.180−0.144 against the Bogomolny–Keating
   formula to see whether the arithmetic correction predicts it quantitatively at T~1400.
3. **Where does Σ² saturate** as a function of T? Berry predicts a height-dependent plateau from the
   shortest orbits; with more zeros we can test the plateau law.
4. **Positivity formulations.** Weil's quadratic form from the explicit formula (a "Gram matrix over
   the primes") is PSD iff RH: study its smallest eigenvalues numerically as the prime cutoff grows.
5. **An honest operator search.** For a finite-dimensional truncation of any proposed H (xp with
   boundary conditions, BBM), compare its spectrum against our 1000 zeros using exactly the
   statistics above (spacing, Σ², and S(T) via orbit sum). This gives a quantitative scoreboard
   for proposed Hilbert–Pólya operators.


**Update.** The quantum-side items are now in their own files: Selberg trace formula (S1, proved for compact
surfaces), Gutzwiller (S2, exact cases proved, general formula outlined), Berry–Keating (Q3), Keating–Snaith (Q4).
