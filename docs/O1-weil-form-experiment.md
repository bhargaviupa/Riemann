# O1. Open item "RH": the Weil quadratic form on a short interval — what is proved, what is observed

Status. A proof of RH was announced on 20 November 2026 (see P1); this file predates it, has no connection to it, and nothing below is a proof or progress toward one.
* **Proved here** (compressed proof, not independently reviewed): Weil's explicit formula for the test
 functions used (Theorem W); RH ⇒ the quadratic form is non-negative (W2); the algebra of the "zero
 operator" (O1.4, following the paper).
* **Observed numerically, not proved** (EXPLORATORY): everything in O1.3–O1.5.
* **Cited**: Weil's criterion in the converse direction (positivity for all test functions ⇒ RH).
* **Source**: A. Connes, C. Consani, H. Moscovici, *Zeta Spectral Triples*, arXiv:2511.22755 (preprint,
 2025), read in full in source form on 2026-12-10. The construction below **is theirs**: same basis
 (Fourier modes on an interval of length L=2 log λ; they use [0,L], here [−L/2,L/2], which changes
 the coefficients by the signs (−1)^j), same matrix, same minimal eigenvector. This file reproduces it
 independently with smaller dimension; it contains no new result. An earlier version of this file
 said the reality of the spectrum in O1.4 was unexplained. That was wrong: it is a theorem of the
 paper, now stated and checked in O1.4.
Numerics: `python3 src/weil_form.py` (about 6 minutes).

## O1.1 The form
Let L>0, f∈L²[−L/2,L/2] of bounded variation, f̂(z)=∫f(u)e^{izu}du (entire), and
g(u)=∫f(u+v)·conj(f(v))dv, so g is supported in [−L,L] and ĝ(z)=f̂(z)·conj(f̂(z̄)). Write the nontrivial
zeros as ρ=½+iγ (γ complex if RH fails). Define
 **Q_W(f)=Σ_ρ ĝ(γ_ρ)=Σ_ρ f̂(γ_ρ)·conj(f̂(conj γ_ρ))** (absolutely convergent: ĝ(z)=O(e^{L|Im z|}/|z|²)).

**Theorem W (explicit formula).**
 Q_W(f)=ĝ(i/2)+ĝ(−i/2) − Σ_nΛ(n)n^{-½}[g(log n)+g(−log n)] − g(0)·log π + ∫_0^∞[g(0)e^{-2u}/u − (g(u)+g(−u))·e^{-u/2}/(1−e^{-2u})]du.
Only prime powers n≤e^L occur.
*Proof.* Put Φ(s)=∫g(u)e^{(s−½)u}du=ĝ((s−½)/i). Integrate (ξ′/ξ)(s)Φ(s) over the rectangle −1≤Re s≤2,
|Im s|≤T_m with the heights T_m of file 05 (Thm 8′), where ξ′/ξ≪log²T_m; since Φ≪|s|^{-2} the horizontal
sides vanish in the limit and Σ_ρΦ(ρ) is the difference of the two vertical integrals. By
ξ′/ξ(1−s)=−ξ′/ξ(s) the left one equals minus the right one with Φ(s) replaced by Φ(1−s):
 Σ_ρΦ(ρ)=(1/2πi)∫_{Re s=2}(ξ′/ξ)(s)[Φ(s)+Φ(1−s)]ds, ξ′/ξ(s)=1/s+1/(s−1)−½log π+½ψ(s/2)+ζ′/ζ(s).
(i) ζ′/ζ=−ΣΛ(n)n^{-s} and Fourier inversion give −ΣΛ(n)n^{-½}[g(log n)+g(−log n)].
(ii) For 1/s+1/(s−1) move the line to Re s=½: the pole at s=1 gives Φ(1)+Φ(0)=ĝ(−i/2)+ĝ(i/2), and on
Re s=½ the integrand is odd under s↦1−s, so the integral vanishes.
(iii) For the remaining two terms move to Re s=½ (no poles): −g(0)log π+(1/2π)∫ĝ(r)Re ψ(¼+ir/2)dr, and
Gauss's formula ψ(z)=∫_0^∞(e^{-t}/t−e^{-zt}/(1−e^{-t}))dt with t=2u turns the last integral into the one
stated. ∎

**W2 (the easy half of Weil's criterion).** If RH holds, every γ is real and Q_W(f)=Σ_γ|f̂(γ)|²≥0; indeed
Q_W(f)>0 for f≠0 (f̂ has exponential type L/2 and cannot vanish at all zeros, whose density grows).
So **a single f with Q_W(f)<0, computed from the primes ≤e^L by Theorem W, would disprove RH.**
The converse (Q_W≥0 for all L and f implies RH) is Weil's criterion; cited. Li's criterion (E1, proved
there in both directions) is a discrete instance of it.

## O1.2 The matrix
Basis φ_j(u)=L^{-½}e^{2πiju/L} (|j|≤n) of functions on [−L/2,L/2]; ω_j=2πj/L; f̂_j(r)=√L·sinc((r+ω_j)L/2),
real on the real axis. In this basis Q_W is a real symmetric (2n+1)×(2n+1) matrix Q. With
w(u)=e^{-u/2}/(1−e^{-2u}), a_j=2(−1)^j sinh(L/4)/(√L(½+iω_j)), and sums over prime powers m≤e^L:
 Q_jk=2Re(a_ja_k) − (−1)^{j−k}[(P_k−P_j)+(S_k−S_j)]/(π(j−k)) (j≠k),
 Q_jj=2Re(a_j²) − C_j − log π + D_j,
 P_a=ΣΛ(m)m^{-½}sin(ω_a log m), S_a=∫_0^L sin(ω_au)w(u)du, C_j=ΣΛ(m)m^{-½}·2(1−log m/L)cos(ω_j log m),
 D_j=∫_0^L[e^{-2u}/u−2(1−u/L)cos(ω_ju)w(u)]du+E₁(2L).
(These follow from g_jk(u)+conj(g_kj(u))=(−1)^{j−k}[sin ω_ku−sin ω_ju]/(π(j−k)) for u≥0, j≠k, and
2(1−u/L)cos ω_ju for j=k.) No zero of ζ enters.
Check of Theorem W: for L=log 14, n=3 the matrix agrees with Σ over the first 1000 zeros (and their
negatives) of f̂_j(γ)f̂_k(γ) to 1.1·10⁻³, the size of the neglected tail.

## O1.3 Observation 1 (EXPLORATORY): the smallest eigenvalue is positive and extremely small, and its eigenvector "knows" the zeros
c=unit eigenvector of the smallest eigenvalue λ_min (it is even: c_j=c_{−j}), f_c=Σc_jφ_j.

| primes used | dimension 2n+1 | λ_min | next eigenvalue | largest | error of the zero of f̂_c nearest γ₁ | … nearest γ₁₀ |
|---|---|---|---|---|---|---|
| ≤13 (L=log 14) | 21 | 4.4·10⁻²⁷ | 3.2·10⁻²⁴ | 2.94 | 8.4·10⁻²² | not reproduced |
| ≤13 | 41 | 6.2·10⁻⁴¹ | 9.7·10⁻³⁸ | 3.71 | 1.1·10⁻³⁶ | ≈4·10⁻⁷ |
| ≤13 | 61 | 5.9·10⁻⁵⁰ | 1.5·10⁻⁴⁶ | 4.16 | 5.9·10⁻⁴⁶ | 2.7·10⁻²⁵ |
| ≤5 (L=log 6) | 41 | 1.9·10⁻²² | 2.8·10⁻¹⁹ | 3.54 | 6.6·10⁻¹⁹ | 9.1·10⁻⁵ |

With primes up to 13 and a 61-dimensional space, the first ten zeros of ζ are reproduced with errors
between 10⁻⁴⁶ and 10⁻²⁵ (computed with 60 digits). The paper uses dimension 241 (N=120) and 200 digits:
for λ²=14 (our L=log 14) it reports errors from 1.07·10⁻⁶⁰ (first zero) through 2.96·10⁻⁴² (tenth) to
4.8·10⁻⁶ (fiftieth); for λ²=13, 2.44·10⁻⁵⁵ for the first. Our smaller dimension gives larger errors,
as expected; the two computations are consistent but ours does not reach theirs.
**What explains part of this (proved, conditional on RH).** λ_min=Σ_γ|f̂_c(γ)|², hence |f̂_c(γ)|≤√λ_min at
every zero: a nearly null vector must nearly vanish at all zeros simultaneously.
**What the paper says about the size of λ_min.** For fixed λ the smallest eigenvalue of the truncation
decreases to a limit μ_λ, the bottom of the spectrum of the full form on [λ⁻¹,λ] (which has discrete
spectrum; theorem in their §3.2), and μ_λ decreases in λ. So λ_min does not tend to 0 as the dimension
grows; it tends to μ_λ. Numerically μ_λ is close to 1−χ(λ), the defect of a prolate spheroidal
eigenvalue, which decays like exp(−4πλ²) (their Figure 4; not proved). For λ²=14 that scale is about
10⁻⁶⁵, so our 5.9·10⁻⁵⁰ at dimension 61 is still far from the limit. Their corollary in §3.2: if μ_λ→0
(rather than to a negative number) as λ→∞, RH follows; this is Weil's criterion again.
**What is not proved, by them or here.** That the zeros of f̂_c converge to the zeros of ζ. The paper
names two missing steps: (1) the smallest eigenvalue of the full form is simple with even
eigenvector; (2) that eigenvector is approximated well enough by an explicit function k_λ built from
prolate spheroidal wave functions, whose transform they show converges to Riemann's Ξ. They state
that step (2) "is the main remaining obstacle" and that the strategy may "face significant obstacles".
**Caution.** This does not contradict the "blindness" of short prime sums noted in the overview: Q is not
an approximation. Theorem W is exact for band-limited test functions, so the full zero set is
encoded in the pole, Gamma and prime terms with n≤e^L. The primes ≤13 are not "enough to know the
zeros"; the archimedean term and the functional equation carry most of the information.

## O1.4 The zero operator: real spectrum is a theorem (Connes–Consani–Moscovici, after Connes–van Suijlekom)
f̂_c(r)=(2/√L)·sin(rL/2)·Σ_jw_j/(r−d_j), d_j=−ω_j, w_j=(−1)^jc_j. Besides the trivial zeros r=2πm/L
(|m|>n), the zeros of f̂_c are the 2n roots of R(r)=Σ_jw_j/(r−d_j).
**Theorem (the key lemma of their §5.2 and their Theorem 5.10 = Theorem 1.1; proof reproduced).** Work in their gauge τ=SQS,
S=diag((−1)^j), ξ=Sc normalised by Σ_jξ_j=1, D=diag(j), η=(1,…,1). Assume the smallest eigenvalue ε of τ
is simple with even eigenvector ξ, and put T=τ−ε (so T≥0, ker T=ℂξ). Then D′=D−|Dξ⟩⟨η| satisfies
TD′=(TD′)^T: it is self-adjoint for the positive semi-definite inner product ⟨f,g⟩_T=f^TTg, it kills ξ,
and the induced operator on E/ℂξ is self-adjoint with characteristic polynomial
det(D−s)·Σ_jξ_j/(j−s). **Hence all zeros of f̂_c are real.** No hypothesis on ζ is used.
*Proof.* The matrix has the form τ_ij=(b_i−b_j)/(i−j) for i≠j with b odd (O1.2), so
Dτ−τD=|β⟩⟨η|−|η⟩⟨β|, β=(b_j). Apply this to ξ: since Tξ=0 and ⟨β,ξ⟩=0 (odd against even), −TDξ=β.
Then TD′=TD+|β⟩⟨η|=DT+|η⟩⟨β| by the commutator identity, and (TD′)^T=DT+|η⟩⟨β| as well. The
determinant formula follows from the rank-one perturbation formula. ∎
Check (`ccm_selfadjoint_check`, dimension 21, 50 digits): the commutator identity holds to 4·10⁻³⁸,
TD′ is symmetric to 7·10⁻³⁹, and T≥0 to rounding.
**What I got wrong before reading the paper.** I looked for self-adjointness with respect to the form
diag(w_j), which is indefinite (12 negative weights of 21), and reported the real spectrum as
unexplained. The right inner product is the Weil form itself, shifted by its smallest eigenvalue.
That it is positive is automatic for the truncation; this is the role positivity plays.
**Numbers.** Positive eigenvalues in dimension 40 (n=20, primes ≤13):
14.1347251, 21.0220396, 25.0108576, 30.4248761, 32.9350616, 37.5861782, 40.9187190, 43.3270733, 48.0051509,
49.7738329, 52.9703874, 56.4529529, 60.7758721, 65.898, 74.249, 85.390, 104.19, 147.24, 242.25, 780.54.
The first eleven are zeros of ζ (γ₁₁=52.9703215 already differs in the fifth decimal); the rest drift
away and spread out.
So for every λ and N (given the simple-even condition, which holds numerically) there is a genuinely
self-adjoint operator, built from the primes ≤λ², whose spectrum is real and numerically close to the
low zeros. What is missing for RH is only the convergence, and that is the whole difficulty.

## O1.5 Observation 3 (EXPLORATORY): how an off-line zero would show, and how it would hide
Calibration: replace the pair ±γ_k (counted twice) by the quadruple ±γ_k±iδ in the zero side, i.e. add
the corresponding matrix to Q, and recompute λ_min (dimension 21, primes ≤13, unperturbed 4.4·10⁻²⁷):

| zero moved | δ | λ_min |
|---|---|---|
| γ₁ | 10⁻⁶ | −1.2·10⁻¹³ |
| γ₁ | 10⁻¹⁰ | −1.2·10⁻²⁶ |
| γ₁ | 10⁻¹⁴ | +4.4·10⁻²⁷ (unchanged) |
| γ₅ | 10⁻⁶ | +4.4·10⁻²⁷ (unchanged) |
| γ₃₀ | 10⁻² | +4.4·10⁻²⁷ (unchanged) |

A zero inside the resolved range would be detected at a displacement of 10⁻¹⁰, because the margin
λ_min is so small. A zero outside the resolved range is invisible even at displacement 10⁻²: the
truncated form stays positive. Detecting a violation at height γ needs dimension of order γL/π and
working precision of order λ_min, which is no cheaper than computing the zeros directly. A finite
positivity check therefore says nothing beyond the heights it resolves — the same conclusion as for
Li's criterion.

## O1.6 Where this leaves the open problem
* Exact obstruction: RH ⇔ Q_W≥0 for **all** L. For each fixed L and n positivity is a finite
 computation (done above for two values of L); no argument is known that controls λ_min>0 uniformly.
 Positivity for very short intervals (no primes involved) is a known theorem (Yoshida; from memory,
 not checked), and each prime entering makes the form harder.
* After reading the paper: of the three questions an earlier version listed, (1) the decay of λ_min is
 addressed there heuristically (limit μ_λ>0, comparable to a prolate eigenvalue defect, about
 exp(−4πλ²)); (2) the real spectrum is their theorem (O1.4). Only (3) — the smallest displacement of a
 zero that a truncation of given size can detect, O1.5 — is not in the paper, and it is a calibration
 remark, not a research result.
* The two steps the authors call missing (simple-even for the full form; closeness of the minimal
 eigenvector to the prolate-based function k_λ) are the real open problems. Neither is attempted here.
