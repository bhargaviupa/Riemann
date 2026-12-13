# Q5. Models that tie the zeros to a spacetime: what the papers actually claim

**Status.** Reading report plus one numerical experiment. No result here bears on the truth of RH.

**How the papers were read.** All five were downloaded from arXiv in source form on 2026-12-13.
I read the first third of the main paper (arXiv:1404.4252, set-up and mirror construction) directly.
The rest of that paper and the other four were read in full by four separate reader agents, each
reporting with line numbers; I then checked the decisive quotations against the source myself.
The summaries below are therefore **second-hand for most of the text**, and the "assessment"
paragraphs are judgements, not theorems.

| Paper | What it is |
|---|---|
| Sierra, Rodríguez-Laguna, arXiv:1102.5356 | H = x(p + ℓ_p²/p) on a half line |
| Molina-Vilaplana, Sierra, arXiv:1212.2436 | "An xp model on AdS₂ spacetime" |
| Sierra, arXiv:1404.4252 | Dirac fermion in Rindler spacetime with moving mirrors |
| Sierra, arXiv:1601.01797 (Symmetry 2019) | Review and revised version of the above |
| Hartnoll, Yang, arXiv:2502.02661 | "The conformal primon gas at the end of time" |

## Q5.1 The chain of models (Sierra and co-authors)

1. **H = x(p + ℓ_p²/p), x ≥ ℓ_x** (1102.5356). The extra term closes the classical orbits.
   Eigenfunctions are K-Bessel functions; eigenvalue equation
   e^{−iϑ/2} K_{1/2+iE/2}(h) + e^{iϑ/2} K_{1/2−iE/2}(h) = 0 with h = ℓ_x ℓ_p.
   With h = 2π the counting function matches the smooth part of N(T) in its two leading terms.
   The constant 7/8 is fitted through ϑ, the fluctuation term is absent, primes do not appear.
   The authors: the "spectrum coincides with the average Riemann zeros". Self-adjointness
   (deficiency indices 1,1) is asserted, not computed.
2. **Geometry** (1212.2436, 1601.01797 §VI). H = U(x)p + ℓ_p²V(x)/p is the Hamiltonian of a
   relativistic particle of mass ℓ_p in the 1+1 metric ds² = 4V(−U dt² + dt dx). For the model
   in 1 the metric is flat: a region of Rindler spacetime bounded by the world line of a
   uniformly accelerated observer. For U = V = cosh the metric is AdS₂ and the spectrum is an
   equally spaced ladder; the authors say it "is not connected with the spectral interpretation
   of the Riemann zeros". No horizons or black holes are discussed.
3. **Dirac version** (1404.4252 §II, read directly). The Rindler Hamiltonian of a massive
   Dirac fermion is H_R = √ρ p̂ √ρ σ^z + mρ σ^x: two copies of Berry–Keating's xp with opposite
   signs, coupled by the mass, with a boundary phase e^{iϑ} at ρ = ℓ₁. Same Bessel
   eigenvalue equation; average zeros only; 7/8 not reproduced.
4. **Moving mirrors** (1404.4252 §III, read directly). Mirrors with accelerations 1/ℓ_n,
   ℓ_n = ℓ₁√n. A light ray going from the observer to mirror n and back takes observer time
   log n. A path whose total time is log p for a prime p is unique (elementary divisibility
   argument, correct). This realises Berry's "primitive orbits of period log p" classically.
5. **Quantum mirrors** (1404.4252 §IV, 1601.01797 §X–XII). Massless fermion, delta potentials
   at ℓ_n with reflection amplitudes ε μ(n)/√n (Möbius function put in by hand). Amplitudes
   on successive intervals are related by
   T_n = (1−ϱ²)⁻¹ [[1+ϱ², 2ϱ n^{−iE}], [2ϱ n^{iE}, 1+ϱ²]], starting from (1, e^{iϑ}).
   To first order in ε the product is governed by the partial sums M(k) = Σ_{n≤k} μ(n) n^{−1/2−iE}.
   Claim: for generic ϑ the spectrum is continuous; at a zero γ of ζ, M(k) ~ log k / ζ′(ρ), and
   if ϑ is tuned to the phase of ζ at that zero the state decays like a power of k and is
   normalisable: a bound state embedded in the continuum.

## Q5.2 What is and is not claimed about RH

- 1404.4252: an off-line zero would make every formal eigenfunction grow faster than any
  power, so that "H_R does not have eigenstates", contradicting self-adjointness.
  "This result seems to provide a proof of the Riemann hypothesis, but one must be very cautious
  since it relies on several unproven assumptions." (checked in source.)
- 1601.01797: "The model suggests a proof of the Riemann hypothesis in the limit where the
  potentials vanish" and, at the end, "an argument likely to be persuasive to physicists for the
  truth of the Riemann hypothesis". (checked in source.) The author lists the gaps himself:
  first-order truncation, simple zeros assumed, an unestimated sum over zeros, sufficiency of the
  tuning condition not shown. An acknowledged error in the first version was corrected.
- Not a Hilbert–Pólya operator, by the author's statement: each zero needs its own boundary
  phase, so there is "no single Hamiltonian encompassing all the zeros at once".

**Assessment (mine and the reader agents', not the papers').**
(a) ζ is built in twice: μ(n) in the mirrors, and the phase of ζ in the boundary condition.
(b) The RH argument compares growth of a *first-order approximation* with a property of the
exact operator; the neglected terms are not controlled in the limit n → ∞ that decides
normalisability. (c) The explicit formula for M(k) with 1/ζ′(ρ) is used without convergence
control; boundedness of the zero sum is not known even under RH. (d) "Non-normalisable
formal solutions contradict self-adjointness" is not a theorem as stated. So: a suggestive
physical picture with honest caveats, no proof.

## Q5.3 Experiment: the exact transfer-matrix product (new here, small)

The papers report no computation with the exact model, only with the first-order formula.
`src/sierra_mirrors.py` multiplies the exact T_n up to k = 10⁶ at the first zero γ₁ and at
E = 17, 24, and for each k finds in closed form the boundary phase ϑ*(k) that minimises |A_k|².

| ε | E | ϑ*(k) for k = 10², 10³, 10⁴, 10⁵, 10⁶ | min over ϑ of \|A_k\|² at those k |
|---|---|---|---|
| 0.25 | γ₁ | 0.2433, 0.2414, 0.2415, 0.2415, 0.2415 | 9.6e-3, 6.2e-4, 2.5e-5, 1.7e-6, 6.7e-8 |
| 0.25 | 17 | 2.96, 3.62, 3.38, 3.66, 3.32 | 1.2, 0.85, 1.5, 1.0, 1.7 |
| 0.25 | 24 | 4.45, 3.10, 0.54, 4.37, 3.82 | 0.49, 0.85, 1.6, 0.51, 0.56 |
| 0.05 | γ₁ | 0.2182, 0.1712, 0.1837, 0.1800, 0.1811 | 0.69, 0.40, 0.21, 0.12, 0.065 |
| 0.05 | 17 | 2.86, 4.06, 2.30, 2.84, 2.17 | 1.8, 1.9, 1.8, 2.0, 1.7 |

Observed (one zero, k ≤ 10⁶, double precision):

1. At the zero the optimal phase **converges** and the tuned amplitude decays as a power of k.
   Measured exponent between 10³ and 10⁶: −1.32 (ε = 0.25) and −0.265 (ε = 0.05).
   First-order prediction −4ε/|ζ′(ρ₁)| with |ζ′(ρ₁)| = 0.79316: −1.26 and −0.252.
   (The 4 instead of the papers' 2 is my normalisation of ε.) With the opposite phase the
   amplitude grows with the same exponent.
2. Away from the zero the optimal phase wanders and nothing decays: consistent with a continuum.
3. So the exact model does show what the first-order analysis predicts at γ₁, including at
   ε = 0.25 where the first-order *formula with a fixed phase* is wrong by many orders
   (it gives 8·10⁴ where the exact value is 7·10⁻⁸): the limiting phase is shifted at second
   order (0.2415 against 0.1811), so the tuning is not given by the phase of ζ alone.
4. A structural remark that explains 1 without number theory: every T_n preserves |a|² − |b|².
   A decaying solution must therefore have |a| = |b|, which is exactly the form (1, e^{iϑ}).
   So *whenever* the product has a contracting direction, some boundary phase selects it.
   The arithmetic content is only in *where* the product is hyperbolic, i.e. where M(k) → ∞.

What this does **not** test: the RH argument. That concerns the hypothetical effect of an
off-line zero as k → ∞, which no finite computation with the true ζ can probe.

## Q5.4 Hartnoll–Yang (2025): gravity near a singularity

Set-up: four-dimensional Einstein gravity near a spacelike singularity (BKL regime). The
dynamics at each spatial point reduces to a billiard in half of the fundamental domain of
SL(2,ℤ) in the hyperbolic plane (a slice of the space of metrics, not of spacetime).
Quantised, the wavefunctions are odd Maass cusp forms.

Where number theory enters: the L-function of the Maass form, L(s) = Σ c_n n^{−s}, with its
Euler product. (i) The Mellin transform of the boundary wavefunction is proportional to the
completed L-function on the critical line, so it vanishes at that L-function's zeros; the
authors: the zeros "are not, however, related to the density of states of the dilatation
operator" — they are nodes of one wavefunction, "loosely" Connes's absorption picture.
(ii) Each Euler factor is rewritten as the partition function of charged oscillators of
frequency log p: a "conformal primon gas". (iii) ζ itself appears only as a Gram matrix and,
after averaging over Maass forms, through factors of 1/ζ.

Status: the zeros of the Riemann zeta function never appear. The objects are degree-2
L-functions, their Riemann hypothesis is "believed", the Ramanujan conjecture is assumed, and
nothing is claimed about RH. Assessment: classical Maass-form theory restated in physics
language, on a physically interesting stage; it is an analogy to the Hilbert–Pólya programme,
not progress on it.

## Q5.5 Bottom line for this repository

- None of these papers gives an operator whose spectrum is the zeros, and none proves or
  claims to prove RH. The strongest claim (Sierra) is an explicitly heuristic "route".
- "Spacetime" enters as a stage (flat Rindler space with accelerated mirrors; AdS₂; the space
  of metrics near a singularity). No property of gravity or of quantum gravity is used to
  constrain the zeros.
- The scoreboard in O2.5 gains one row: Sierra's mirror model — self-adjoint (argued), primes
  put in by hand through μ(n), zeros appear one at a time under tuning, not a single operator.
- Small new observation here: Q5.3 (exact product agrees with the first-order prediction at
  γ₁; tuning phase shifts with ε; invariant |a|²−|b|² explains why a tuned phase exists).
