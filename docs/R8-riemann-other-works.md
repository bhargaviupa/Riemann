# R8. Riemann's other writings: is there a link we are missing?

**Status.** Survey with numerical checks. Nothing here is a proof of RH or a step toward one.
**Honest answer up front: no missed link was found that changes the status of anything.**
One link is real, exact and checked here (R8.1); it is already the stated programme of
Connes–Consani–Moscovici. The others are known analogies or are too vague to carry content.

**What could actually be read.** Riemann's papers themselves could not be read in this session
(the two public editions I tried are blocked by the session's network policy). What was read
in source form:

- C. L. Siegel, *Über Riemanns Nachlass zur analytischen Zahlentheorie* (1932), in the English
  translation arXiv:1810.05198 — introduction, §3, §4 in full; §1–§2 (the asymptotic series) skimmed.
- Connes–Consani–Moscovici, arXiv:2511.22755 (read in full earlier; see O1).

Everything said below about the 1851 dissertation, the 1854 habilitation paper, and the two 1857
papers is **from memory, not checked against the texts**, and is marked so.

Code: `src/riemann_links.py`. All numbers below were produced by it (or, for n=20, by the same
code run once at 60 digits).

---

## R8.1 The 1859 paper already contains a null vector of the Weil form

In the 1859 paper Riemann writes ξ as a cosine transform of a theta-function expression.
In the variable u (with x = u² in Riemann's notation) this reads

    h(u) = (π/2) u² (2π u² − 3) e^{−π u²},      k(u) = u^{1/2} Σ_{n≥1} h(n u),

    Ξ(z) := ξ(½ + i z) = 4 ∫_{−∞}^{∞} k(e^x) e^{−i z x} dx,       k(u) = k(1/u).

(Convention: ξ(s) = ½ s(s−1) π^{−s/2} Γ(s/2) ζ(s). The factor 4 is for this convention.
This is the formula of file 01 after two integrations by parts; CCM write k = E(h).)

*Checks.* 4·FT k versus Ξ: 0.497120778188 = 0.497120778188 at z=0; 0.275549997344 both at z=5;
k(2) − k(½) = 2·10⁻⁴² at 40 digits.

**Observation (exact, trivial on the zero side).** The Weil form on the zero side is
W(f,f) = Σ_ρ f̂(γ_ρ) · conj f̂(conj γ_ρ), where ρ = ½ + iγ_ρ. For f(x) = k(e^x) the transform
f̂ = Ξ/4 vanishes at every γ_ρ, so **every term is zero: W(k,k) = 0, unconditionally.**
So Riemann's own function is a null vector of the form whose positivity is equivalent to RH.
(That the zero-side expression equals the prime-side expression for this non-compactly-supported
f is standard but is **not proved in this repository**; file O1 proves it for band-limited tests only.)

**What the experiment adds.** k is not supported in [−L/2, L/2], so cut it off there
(L = log 14, primes ≤ 13) and project on the cosine basis of file O1 (dimension 2n+1):

| n | λ_min of the form | Rayleigh quotient of cut-off k | overlap ⟨k_cut, ξ_min⟩ | error of γ₁ from cut-off k | error of γ₁ from ξ_min (O1) |
|---|---|---|---|---|---|
| 6  | 1.4·10⁻¹⁹ | 6.1·10⁻⁸  | 0.98636  | 2.5·10⁻² | — |
| 8  | 1.5·10⁻²³ | 1.3·10⁻¹⁰ | 0.99371  | 3.6·10⁻⁵ | — |
| 10 | 4.4·10⁻²⁷ | 9.7·10⁻¹³ | 0.99687  | 3.3·10⁻⁶ | see O1.3 table (much smaller) |
| 20 | 6.2·10⁻⁴¹ | 6.0·10⁻²⁹ | 0.999952 | 1.8·10⁻¹⁴ | see O1.3 table (much smaller) |

Reading:

1. The cut-off of Riemann's k is a near-null vector and its overlap with the minimal
   eigenvector tends to 1 in these four runs. Four data points; no rate is claimed.
2. The minimal eigenvector is **not** the cut-off k: its Rayleigh quotient is smaller by
   10¹¹–10¹⁵, and it locates γ₁ far more accurately than the cut-off k does (the cut-off k
   stalls at ~10⁻¹⁴, the size of k at the cut-off point). The minimisation *corrects* the cut-off.
3. This is exactly the second missing step listed by CCM in their §7: show that the minimal
   vector is close to k_λ = E(h_λ), with h_λ built from prolate functions instead of
   Hermite functions. So the link "1859 → truncated Weil form" is real, but it is **their
   programme, not a new idea**, and the hard part (a proof of closeness with a rate) is untouched.

## R8.2 The Nachlass: Riemann's second representation of ζ (read in Siegel)

Siegel reports that the notes contain, besides the asymptotic series now called the
Riemann–Siegel formula (file 07), an integral representation. With the path 0↙1 crossing
the real axis between 0 and 1 from upper right to lower left,

    𝔣(s) = ∫_{0↙1} x^{−s} e^{πi x²} / (e^{πi x} − e^{−πi x}) dx,     φ(s) = 2 π^{−s/2} Γ(s/2) 𝔣(s),

    π^{−s/2} Γ(s/2) ζ(s) = Re φ(s)   on Re s = ½.

*Check here* (t, left side, φ): t=5: −0.0218257423639, φ = −0.0218257423639 + 0.0163i;
t=20: 1.83162662114·10⁻⁷ both real parts; t=30: 3.33610052314·10⁻¹¹ both. Agreement to 12 digits.

What Siegel says about its use (paraphrased from the translation):

- The notes contain **no approach to a proof of RH and none for infinitely many zeros on the line**.
  Riemann's remark in 1859 that the number of real zeros of Ξ is "about" the full count was most
  likely a heuristic reading of the leading cos ϑ term.
- Zeros on the line are the points where arg φ ≡ π/2 (mod π). By the argument principle this is
  governed by the zeros of 𝔣 to one side of the line. Riemann tried to get at them through a
  double integral for |𝔣(σ+it)|² and "this led to no useful result".
- Siegel's own use of 𝔣 gives N₀(T) > (3/(8π)) e^{−3/2} T + o(T) — a positive constant times T,
  the same order as Hardy–Littlewood 1921 (H5) and far below Selberg's T log T (file H3).
- Siegel's verdict: with 𝔣 "apparently nothing is gained".

*Here:* one zero of 𝔣 was located numerically at s ≈ −1.5729 + 22.4229 i (left of the line).
No systematic search was made. From memory, not checked: Arias de Reyna has studied the zeros
of this auxiliary function numerically in recent years; I do not know of any result that makes
this route competitive with Levinson's method (H8, H9).

Also in the notes (per Siegel): Riemann computed γ₁ ≈ 14.1386, γ₃ ≈ 25.31 and the value
Σ 1/(γ² + ¼) = 0.0230957089…. The closed form 1 + γ_E/2 − ½ log 4π (from the Hadamard
product, file 02) gives 0.0230957089661 — Riemann's digits are all correct.

**Link to this repository:** file 07 (Riemann–Siegel) and H3. **Missing link?** No. The idea
"real part of an analytic function on the line, count zeros through the argument" is the same
skeleton as Levinson's method; the Nachlass version has no mollifier and nobody has made it give more.

## R8.3 Other papers (from memory; texts not read here)

| Riemann's work | Possible link | Status |
|---|---|---|
| 1851 dissertation; Dirichlet principle | "Minimise a quadratic form that is bounded below, the minimiser solves the problem" is the shape of the CCM construction (minimal eigenvector of the Weil form). | Analogy only. In CCM the existence of the minimiser is not the difficulty (the spectrum is discrete); the difficulty is its *limit*. No content. |
| 1854 habilitation paper on trigonometric series | CCM cite it; the boundary evaluation in O1 is a Dirichlet-kernel sum. | A tool, already used. |
| 1857 Abelian functions; bilinear relations, Im τ > 0 | This positivity (Hodge index / Rosati positivity in later language) is what proves RH for curves over finite fields (Weil). Weil's positivity criterion for ζ is the conjectural number-field analogue. | Real and well known since Weil (1940s–1952). In this repository the function-field files F1–F3 use elementary routes (Gauss sums, Manin), so this link is *not* built here. Building it would need intersection theory on a surface — a separate project. |
| 1857 hypergeometric (P-function) paper | Equations with three regular singular points. The prolate spheroidal operator used by Connes et al. is of confluent Heun type (more singular data), so it lies just outside Riemann's class. | Weak. No statement to prove. |
| Theta functions (1857, and the 1859 use of Jacobi's inversion) | h above is the combination of the Hermite functions h₀, h₄ with vanishing integral (CCM); theta inversion is Poisson summation (L0-3). | Already the basis of file 01. |
| Fragment on limiting values of elliptic modular functions (edited by Dedekind) | Behaviour of theta/eta near rational points; later Dedekind sums. | I know of no use for zeros of ζ. |

## R8.4 What this adds up to

- The one precise link is R8.1: **Riemann's 1859 kernel k is an exact null vector of the Weil
  form, and the finite Weil form built from the primes ≤ 13 finds a corrected version of it.**
  This reframes file O1 — the minimal eigenvector is "Riemann's k, repaired for the cut-off" —
  but it is CCM's own framing, and the open step is the same as before.
- The Nachlass route (zeros of 𝔣) was tried by Riemann and by Siegel and is a dead end so far.
- The positivity in Riemann's theory of Abelian functions is the historical source of the Weil
  approach; it is known, and it has not transferred to number fields in seventy years.
- A possible small follow-up inside this repository (not done): replace the Gaussian-based h by
  the prolate-based h_λ of CCM and measure whether the overlap with the minimal vector
  improves from 1 − 5·10⁻⁵ toward the size of λ_min. That would test CCM's step 2
  numerically; it would not prove it.
