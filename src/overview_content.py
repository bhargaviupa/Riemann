"""Hand-written content of the overview. Rendered by src/overview.py to docs/OVERVIEW.md and site/index.html.
Each chapter: id, years, title, nodes (claim ids from claims.json), lead, steps, checked, gap."""

CHAPTERS = [
 dict(id="memoir", years="1859", title="Riemann's memoir: continuation and the functional equation",
  nodes=["R.01"], files=["docs/01-continuation-and-functional-equation.md"],
  lead="Riemann extends ζ(s) = Σ n^−s from Re s > 1 to the whole plane and finds its symmetry. Everything later rests on this.",
  steps=[
   "For Re s > 1, Γ(s/2) π^(−s/2) n^(−s) = ∫₀^∞ x^(s/2−1) e^(−πn²x) dx. Sum over n: π^(−s/2) Γ(s/2) ζ(s) = ∫₀^∞ ψ(x) x^(s/2−1) dx with ψ(x) = Σ e^(−πn²x).",
   "Poisson summation applied to the Gaussian gives the theta relation 2ψ(x) + 1 = x^(−1/2) (2ψ(1/x) + 1).",
   "Split the integral at x = 1 and use the theta relation on (0,1): π^(−s/2) Γ(s/2) ζ(s) = 1/(s(s−1)) + ∫₁^∞ ψ(x) (x^(s/2−1) + x^(−(1+s)/2)) dx.",
   "The integral converges for every s and is unchanged by s ↔ 1−s. So ξ(s) = ½ s(s−1) π^(−s/2) Γ(s/2) ζ(s) is entire and ξ(s) = ξ(1−s).",
   "Consequences: one simple pole of ζ at s = 1 with residue 1; trivial zeros at −2, −4, …; every other zero lies in the strip 0 ≤ Re s ≤ 1, symmetric about Re s = ½."],
  checked="Integral representation against direct evaluation: agreement to 10^−31.",
  gap="Riemann's text skips the justification of interchanging sum and integral and the Poisson step; both are written out (Level 0 files P1–P4, G1–G8)."),

 dict(id="hadamard", years="1859 → 1893", title="The product over zeros (Riemann asserts, Hadamard proves)",
  nodes=["L0.jensen", "L0.hadamard", "R.02"], files=["docs/02-order-one-and-hadamard-product.md", "docs/L0-8-hadamard.md"],
  lead="Riemann writes ξ as a product over its zeros with a one-line justification. The proof took 34 years and created the theory of entire functions of finite order.",
  steps=[
   "Growth: from the integral representation and Stirling's formula, |ξ(s)| ≤ exp(C |s| log |s|), and this is sharp on the real axis. So ξ has order exactly 1.",
   "Jensen's formula turns growth into zero counting: the number of zeros with |ρ| ≤ R is O(R log R), hence Σ |ρ|^(−1−ε) < ∞.",
   "Hadamard's factorization theorem (proved in full at Level 0): ξ(s) = ξ(0) e^(Bs) Π (1 − s/ρ) e^(s/ρ).",
   "Pairing ρ with 1−ρ and using ξ(s) = ξ(1−s) fixes the constant: B = −Σ Re(1/ρ) and Σ Re(1/ρ) = 1 + γ/2 − ½ log 4π = 0.0230957…",
   "Logarithmic derivative: ζ′/ζ(s) = B − 1/(s−1) + ½ log π − ½ Γ′/Γ(s/2 + 1) + Σ (1/(s−ρ) + 1/ρ). This partial-fraction formula drives every later chapter."],
  checked="B = ξ′/ξ(0) to 30 digits; the sum over the first zeros with a tail correction matches 0.0230957.",
  gap="None internal. This was the largest gap in the 1859 paper."),

 dict(id="counting", years="1859 → 1905", title="Counting zeros: N(T)",
  nodes=["R.04"], files=["docs/04-zero-counting-N-of-T.md"],
  lead="Riemann states how many zeros have height up to T. Von Mangoldt proved it.",
  steps=[
   "Apply the argument principle to ξ on the rectangle −1 ≤ Re s ≤ 2, 0 ≤ Im s ≤ T. The functional equation halves the work.",
   "The Γ-factor contributes the smooth part through Stirling: θ(T)/π + 1 with θ(T) = (T/2) log(T/2π) − T/2 − π/8 + O(1/T).",
   "The ζ-factor contributes S(T) = (1/π) arg ζ(½ + iT). Jensen's formula on a disc centred at 2 + iT bounds the number of sign changes of Re ζ, giving S(T) = O(log T) (Backlund's argument).",
   "Result: N(T) = (T/2π) log(T/2π) − T/2π + 7/8 + S(T) + O(1/T). Corollary: N(T+1) − N(T) = O(log T), the bound that controls every sum over zeros."],
  checked="S(T) computed by contour integration agrees with direct zero counts to about 10^−4; at T = 1419.72, S = 0.3255 and the formula gives N = 1000.0000.",
  gap="The true size of S(T) is unknown: O(log T) is proved, RH gives O(log T / log log T), and the conjectured order is about √(log T · log log T)."),

 dict(id="explicit", years="1859 → 1895", title="The explicit formula: primes from zeros",
  nodes=["L0.mellin", "R.05", "R.05t", "R.05b"], files=["docs/05-explicit-formula.md", "docs/05b-truncated-explicit-formula-and-J.md"],
  lead="The centre of the memoir: an exact formula for the prime counting function in terms of the zeros. Von Mangoldt gave the first proof, in the cleaner Chebyshev form.",
  steps=[
   "Euler product ⇒ −ζ′/ζ(s) = Σ Λ(n) n^(−s). Perron's formula recovers Ψ(x) = Σ_{n≤x} Λ(n) as (1/2πi) ∫ (−ζ′/ζ(s)) x^s/s ds over a vertical line.",
   "Move the line to the left. Residues: x from the pole at 1, −x^ρ/ρ from each zero, −log 2π from s = 0, and −½ log(1 − x^(−2)) from the trivial zeros.",
   "Moving the contour needs |ζ′/ζ| = O(log² T) on horizontal segments that avoid zeros. This comes from the partial fractions of the previous chapter plus N(T+1) − N(T) = O(log T).",
   "Result (x not a prime power): Ψ(x) = x − Σ_ρ x^ρ/ρ − log 2π − ½ log(1 − x^(−2)), the sum taken symmetrically in |Im ρ| ≤ T as T → ∞.",
   "Truncated form with explicit remainder: Ψ(x) = x − Σ_{|γ|≤T} x^ρ/ρ + O(x log²(xT)/T). This is the version used for error terms.",
   "Riemann's own form: J(x) = Li(x) − Σ_ρ Li(x^ρ) − log 2 + ∫_x^∞ dt/(t(t²−1) log t), and π(x) = Σ μ(n)/n · J(x^(1/n))."],
  checked="With 1000 zeros, π(1000.5) from the formula is 167.99 (true value 168). Truncated sums converge to Ψ(x) at the predicted rate.",
  gap="None internal. The constant −log 2 is log ξ(0): it is obtained by transforming each term of the formula, matching it against the Hadamard product, and continuing the resulting identity of entire functions to s = 0 (Theorem 11′)."),

 dict(id="pnt", years="1896 – 1899", title="The prime number theorem and the zero-free region",
  nodes=["R.03", "R.06", "H.zfree", "R.06b"], files=["docs/03-no-zeros-on-re-s-equals-1.md", "docs/06-prime-number-theorem.md", "docs/H1-zero-free-region.md"],
  lead="Hadamard and de la Vallée Poussin prove π(x) ~ x/log x. The whole proof reduces to one fact: ζ has no zero on the line Re s = 1.",
  steps=[
   "The inequality 3 + 4 cos θ + cos 2θ = 2(1 + cos θ)² ≥ 0, applied to log ζ, gives ζ(σ)³ |ζ(σ+it)|⁴ |ζ(σ+2it)| ≥ 1 for σ > 1.",
   "If ζ(1+it) = 0, the left side would tend to 0 as σ → 1 (a triple pole against a quadruple zero). So ζ(1+it) ≠ 0.",
   "Newman's Tauberian argument: analyticity of −ζ′/ζ(s) − 1/(s−1) on Re s ≥ 1 implies ∫₁^∞ (ϑ(x) − x)/x² dx converges, which forces ϑ(x) ~ x. That is the prime number theorem.",
   "Quantitative version: the same inequality applied to −ζ′/ζ with the partial fractions gives no zeros for σ > 1 − c/log(|t|+2).",
   "Feeding this region into the truncated explicit formula: Ψ(x) = x + O(x exp(−c √log x))."],
  checked="The convergent integral in Newman's proof: −2.3311 numerically against −2.3326 predicted.",
  gap="Vinogradov–Korobov (1958), the best zero-free region known, needs exponential-sum estimates and is not yet built here. No region of the form σ > 1 − δ is known for any fixed δ > 0."),

 dict(id="equivalences", years="1901 – 1997", title="What the Riemann hypothesis is equivalent to",
  nodes=["E.rh", "E.psi", "E.psi_conv", "E.mert", "E.mert_conv", "E.lh", "H.lind", "E.li", "E.robin"],
  files=["docs/E1-rh-equivalences.md", "docs/E2-mertens-and-lindelof-under-RH.md", "docs/H4-convexity-and-lindelof.md"],
  lead="RH is a statement about the size of error terms. Each equivalence below is proved in both directions unless marked otherwise.",
  steps=[
   "Von Koch: RH ⇔ Ψ(x) − x = O(√x log² x). Forward: put T = √x in the truncated explicit formula. Converse: s ∫ (Ψ(x) − x) x^(−s−1) dx is analytic wherever the bound makes it converge, so −ζ′/ζ has no poles there.",
   "Littlewood: RH ⇔ M(x) = Σ_{n≤x} μ(n) = O(x^(½+ε)). Converse from 1/ζ(s) = s ∫ M(x) x^(−s−1) dx. Forward needs the next step.",
   "Under RH, log ζ(σ+it) = o(log t) for σ > ½ (Borel–Carathéodory plus Hadamard's three circles). This gives 1/ζ = O(t^ε) and hence the bound for M(x), and also the Lindelöf hypothesis ζ(½+it) = O(t^ε).",
   "Unconditionally only the convexity bound ζ(½+it) = O(t^(¼+ε)) is proved here (Phragmén–Lindelöf). The best published exponents are near 0.155.",
   "Li's criterion: λ_n = Σ_ρ (1 − (1 − 1/ρ)^n) ≥ 0 for all n ⇔ RH. The map s ↦ 1 − 1/s sends Re s > ½ to the unit disc, and positivity is the statement that a function has no poles there.",
   "The stronger Mertens conjecture |M(x)| < √x is false (Odlyzko and te Riele, 1985; cited, not reproved)."],
  checked="Li coefficients λ_n from the zeros match those from derivatives of log ξ at s = 1. sup |ζ(½+it)| t^(−¼) over the ranges tested: 1.40, 1.65, 1.81, 1.87 (still slowly increasing at these heights).",
  gap="Robin's criterion (σ(n) < e^γ n log log n for n > 5040) is stated but not yet proved here."),

 dict(id="hardy", years="1914", title="Hardy: infinitely many zeros on the line",
  nodes=["H.Z", "H.hardy"], files=["docs/H2-hardy-1914.md"],
  lead="The first theorem that puts infinitely many zeros where Riemann said they are.",
  steps=[
   "Z(t) = e^(iθ(t)) ζ(½+it) is real for real t and |Z(t)| = |ζ(½+it)|. Zeros on the line are exactly the real zeros of Z; equivalently of Ξ(t) = ξ(½+it).",
   "Ξ is the cosine transform of an explicit kernel Φ built from the theta function. Inverting and continuing to imaginary argument: Φ(iα) = (1/π) ∫₀^∞ Ξ(t) cosh(αt) dt for |α| < π/4, and 2n differentiations in α insert a factor t^(2n).",
   "With x = e^(2iα), Φ(iα) = 4 x^(9/4) ψ″(x) + 6 x^(5/4) ψ′(x). As α → π/4, x → i, and the theta relation forces this combination and every α-derivative of it to tend to 0.",
   "Suppose Ξ changed sign only finitely often. Choose an even polynomial Q with Ξ(t) Q(t) ≥ 0 for all t ≥ 0. Then ∫₀^∞ Ξ(t) Q(t) cosh(αt) dt is a combination of those derivatives, so it tends to 0. But the integrand is non-negative and increases with α, so Ξ Q ≡ 0, contradicting Ξ(0) = ξ(½) ≠ 0."],
  checked="The identity holds to working precision; the boundary quantity is 3·10^−9 at α = 0.775 (π/4 = 0.7854). The first 1000 zeros are found as 1000 sign changes of Z, all simple.",
  gap="Hardy's method gives no count. The count is the next chapter but one."),

 dict(id="littlewood", years="1903 – 1914", title="Littlewood: π(x) − li(x) changes sign infinitely often",
  nodes=["H.lit"], files=["docs/H6-littlewood-oscillation.md"],
  lead="Every table shows π(x) < li(x). Littlewood proved the inequality reverses infinitely often. Proved here in full, with no hypothesis.",
  steps=[
   "Landau's theorem: a Mellin integral of an eventually non-negative function has a singularity at the real point of its abscissa of convergence.",
   "If RH fails, let Θ > ½ be the supremum of the real parts of zeros. Assuming Ψ(x) − x ≤ x^(Θ−ε) for large x, Landau's theorem makes ζ′/ζ analytic in Re s > Θ − ε, which is false. So the error oscillates with amplitude x^(Θ−ε) in both directions (Schmidt), and the same for π(x) − li(x).",
   "If RH holds, average the explicit formula over a short window: the mean of Ψ(y) − y near x = e^u is −2√x · [S(u) + O(1)], where S(u) = Σ_γ (sin γδ / γδ) · sin(γu)/γ.",
   "Near u = 0 the sum is large: S(±δ) is about ±¼ log(1/δ), because all terms have the same sign there.",
   "Dirichlet's box principle gives a huge u₀ at which every γu₀, for γ up to K/δ, is nearly a multiple of 2π. Then S(u₀ ± δ) is close to S(±δ). This gives Ψ(x) − x = Ω±(√x · log log log x).",
   "π(x) − li(x) = (Ψ(x) − x)/log x − (1 + o(1)) √x/log x + smaller. The triple logarithm beats the constant bias −1, so the sign changes infinitely often."],
  checked="The averaged formula against direct computation from primes: at x = 10^6 and δ = 0.05, −112.70 from 1000 zeros and −112.77 from the primes.",
  gap="The x produced is astronomically large. The first actual sign change is believed to be near 1.4·10^316 (cited, not verified here)."),

 dict(id="meansquare", years="1918 – 1921", title="Hardy and Littlewood: the mean square and a positive density of zeros",
  nodes=["H.afe", "H.hl"], files=["docs/H5-mean-square-and-hardy-littlewood.md"],
  lead="How large is ζ on the critical line on average, and how often does Z change sign? Both are now proved here in full. The route uses an exact smoothed functional equation instead of Hardy and Littlewood's approximate one; the final sign-change argument is theirs.",
  steps=[
   "Exact equation for a product. With Λ(s) = π^(−s/2) Γ(s/2) ζ(s), integrate Λ(s₁+w) Λ(s₂+w) e^(w²)/w over a vertical line and move the line across w = 0. The functional equation turns the far side into the same integral at (1−s₁, 1−s₂). Result: ζ(s₁)ζ(s₂) is a rapidly converging double sum over m, n plus a second one multiplied by χ(s₁)χ(s₂).",
   "Take s₁ = ½ + i(t+a), s₂ = ½ − i(t+b) and integrate over T ≤ t ≤ 2T. The terms m = n give a contour integral containing ζ(1 + i(a−b) + 2w), whose residues are the main term. Two extra residues, one from each sum, cancel exactly.",
   "The terms m ≠ n oscillate like (m/n)^(it). One integration by parts and a count of pairs bound them by √T log T.",
   "Theorem MS: ∫ ζ(½+i(t+a)) ζ(½−i(t+b)) dt = ∫ [ζ(1+iα) + χχ·ζ(1−iα)] dt + O(T^(3/4)), α = a − b, uniformly in bounded shifts and with a slowly varying weight. At a = b this is ∫₀^T |ζ(½+it)|² dt = T log(T/2π) + (2γ−1)T + O(T^(3/4)).",
   "Short averages, H a large constant. With I(t) = ∫₀^H Z(t+a) da: the mean of |I|² is at most 8H (the main term is a sine-integral kernel). With D(t) = ∫₀^H ζ(½+i(t+a)) da − H: the mean of |D|² is at most a constant independent of H.",
   "If Z keeps one sign on (t, t+H) then |I(t)| = ∫|Z| ≥ H − |D(t)|. By Cauchy–Schwarz the set of such t in [T, 2T] has measure at most CT/H. Take H large: at least half of all t see a sign change within H, so N₀(T) ≥ cT."],
  checked="Shifted moments at T = 100 agree with the main term to about √T. At T = 20000 the mean of |I|² is 11.7 for H = 2 and 36.7 for H = 6 (limit 2πH); the mean of |D|² is 4.4 and 4.8 (bound 8.44).",
  gap="The argument needs H to be a large constant, while zeros are 2π/log T apart, so it gives cT instead of cT log T. Closing that factor of log T is exactly what Selberg's mollifier does."),

 dict(id="proportion", years="1932 – 2020", title="A positive proportion of zeros on the line",
  nodes=["R.07a", "R.07", "H.sel", "H.lev", "H.con", "H.num_line"],
  files=["docs/07-approximate-functional-equation-and-riemann-siegel.md", "docs/H3-zeros-on-the-line-outline.md"],
  lead="From a positive density to a positive proportion to more than 5/12. These proofs are long; here they are still outlines with the mechanism identified, not complete proofs.",
  steps=[
   "Tool: the approximate functional equation, ζ(½+it) ≈ Σ_{n≤N} n^(−½−it) + χ(½+it) Σ_{n≤N} n^(−½+it) with N = √(t/2π). A smoothed exact version is proved here (Theorem 12). The sharp Riemann–Siegel form with its first correction is verified numerically, not proved.",
   "Selberg 1942: multiply Z by a mollifier, a short Dirichlet polynomial approximating ζ^(−½), which flattens the large values. The Hardy–Littlewood comparison then works on intervals of length about 1/log T and gives N₀(T) ≥ c T log T, a positive proportion.",
   "Levinson 1974: relate zeros on the line to zeros of ζ′ to the left of it, and count those with a mollified mean square on a line just left of ½. Result: more than 1/3.",
   "Conrey 1989: longer mollifiers (length T^θ with θ up to 4/7, using Kloosterman-sum estimates) give more than 2/5. Later refinements reach 41% and then just over 5/12."],
  checked="Smoothed AFE identity verified by contour integration to 10^−23. Riemann–Siegel with the C₀ term: error 1.3·10^−4 at t = 1000. The first 1000 zeros are on the line and simple.",
  gap="Full proofs of the Selberg, Levinson and Conrey theorems are the largest unbuilt block. The next step is the mollified version of Theorem MS. The mollifier method has a known ceiling well below 100% without new input."),

 dict(id="functionfields", years="1924 – 1974", title="Where the Riemann hypothesis is a theorem",
  nodes=["F.weil"], files=["docs/F1-function-fields.md"],
  lead="For curves over finite fields the analogue of RH was proved by Hasse (genus 1), Weil (all curves) and Deligne (all varieties). The proof mechanism is positivity.",
  steps=[
   "For a curve C over F_q: Z(C,u) = P(u) / ((1−u)(1−qu)) with P of degree 2g. RH says every inverse root of P has absolute value √q.",
   "Genus 1: #E(F_p) = 1 − a_p + p where a_p is the trace of the Frobenius endomorphism φ.",
   "The degree of an endomorphism is a positive-definite quadratic form: deg(m + nφ) = m² + m n a_p + n² p ≥ 0 for all integers m, n.",
   "A non-negative quadratic form has non-positive discriminant: a_p² ≤ 4p. That is RH for the curve.",
   "Weil's general proof replaces this with the Hodge index theorem (a positivity statement) on the surface C × C."],
  checked="Point counts on elliptic curves over F_p: the largest observed |a_p| / (2√p) is 0.9917.",
  gap="For ζ itself there is no known Frobenius, no surface on which to do intersection theory, and no proof of the corresponding positivity (Weil's criterion). This is the precise thing that does not transfer."),

 dict(id="montgomery", years="1973", title="Montgomery: pair correlation of zeros (assuming RH)",
  nodes=["Q.pair"], files=["docs/Q2-montgomery-pair-correlation.md"],
  lead="The theorem behind the statement that zeros behave like eigenvalues of random Hermitian matrices. Proved here in full, assuming RH, in the range where it is a theorem.",
  steps=[
   "Explicit formula with a Lorentzian kernel: 2 Σ_γ x^(iγ)/(1 + (t−γ)²) equals a smoothly weighted sum of Λ(n) n^(−it) over n near x, plus x^(−1+it) log t, plus small terms. It comes from one contour integral of ζ′/ζ against x^w · 2/(1−w²).",
   "Integrate the squared modulus over 0 ≤ t ≤ T with x = T^α. The zero side becomes Σ over pairs of zeros of T^(iα(γ−γ′)) w(γ−γ′), which is F(α) · T log T.",
   "On the prime side the diagonal terms give T log x by the prime number theorem. The off-diagonal terms are O(x log² x), negligible exactly when x < T, that is α < 1.",
   "The term log t contributes T^(1−2α) log² T. The cross term vanishes by one integration by parts.",
   "Result: F(α) = α + T^(−2α) log T + o(1) for 0 ≤ α < 1. Against test functions with Fourier transform supported in (−1, 1), the pair correlation of zeros is 1 − (sin πu/πu)², the GUE form.",
   "Corollary: at least 2/3 of the zeros are simple."],
  checked="The explicit formula with 1000 zeros matches the prime side to 4 digits. F(α) from the first 1000 zeros against the main terms of the proof: 2.854 vs 2.856 at α = 0, 0.326 vs 0.326 at α = 0.2, 0.454 vs 0.466 at α = 0.5.",
  gap="For α ≥ 1 nothing is proved by anyone. There the prime sum is longer than T and correlations between primes (twin-prime type conjectures) take over. That is the precise arithmetic content behind GUE statistics. Our data at α = 1 to 2 give F ≈ 0.6, still well below the conjectured 1 at this height."),

 dict(id="dbn", years="1950 – 2018", title="de Bruijn–Newman: RH is at best barely true",
  nodes=["E.dbn"], files=["docs/E3-de-bruijn-newman.md"],
  lead="Deform Ξ by a heat flow with time t. There is a constant Λ such that all zeros are real exactly when t ≥ Λ. RH is the statement Λ ≤ 0.",
  steps=[
   "Ξ is a cosine transform: Ξ(z) = ∫ Φ(u) cos(zu) du with Φ an explicit rapidly decaying sum from the theta function. Define H_t(z) = ∫ e^(tu²) Φ(u) cos(zu) du.",
   "H_t solves a backward heat equation, and its zeros move by dz_k/dt = 2 Σ_{j≠k} 1/(z_k − z_j): real zeros repel each other (derived here).",
   "de Bruijn 1950: once all zeros are real they stay real; real for t ≥ ½. Newman 1976: there is a threshold Λ, and he conjectured Λ ≥ 0.",
   "Rodgers and Tao 2018: Λ ≥ 0 (cited). Published upper bounds are near 0.2 (cited; check the constant before quoting).",
   "So RH ⇔ Λ = 0. There is no room: any deformation backward in time creates non-real zeros."],
  checked="Zero velocities under the flow, computed by finite differences on H_t, match the formula to 5 digits.",
  gap="The lower and upper bounds for Λ are cited, not proved here."),
]

QUANTUM = dict(
 lead="The idea attributed to Hilbert and Pólya: the heights γ of the zeros might be the eigenvalues of a self-adjoint operator. Eigenvalues of such an operator are real, so that would prove RH. No such operator is known. What exists is a precise dictionary and strong statistical evidence.",
 dictionary=[
  ("Zero heights γ_n", "Energy levels E_n of a quantum system"),
  ("Smooth part of N(T): θ(T)/π + 1", "Weyl term: mean density of states"),
  ("S(T) = (1/π) arg ζ(½+iT)", "Oscillating part of the level counting function"),
  ("Primes p", "Primitive periodic orbits of period log p"),
  ("Prime powers p^k, weight log p / p^(k/2)", "k-fold repetitions with stability amplitude"),
  ("Explicit formula", "Trace formula (Selberg exactly, Gutzwiller semiclassically)"),
  ("GUE spacing statistics", "Chaotic dynamics without time-reversal symmetry"),
  ("Overall sign of the prime sum is negative", "Opposite to Gutzwiller; Connes reads the zeros as an absorption spectrum"),
 ],
 history=[
  "1956, Selberg: an exact trace formula on hyperbolic surfaces. Its zeta function satisfies an analogue of RH because the Laplacian is self-adjoint. This is the model case in which the operator exists.",
  "1971, Gutzwiller: the semiclassical density of states of a chaotic system is a sum over classical periodic orbits.",
  "1973, Montgomery and Dyson: the pair correlation of zeros (proved under RH for a restricted class of test functions) equals that of eigenvalues of large random Hermitian matrices. Odlyzko's computations in the 1980s confirmed it at great heights.",
  "1985, Berry: the number variance must saturate at long range, at a level set by the shortest orbits, the smallest primes.",
  "1999, Berry and Keating: the classical Hamiltonian H = xp, suitably regularized, reproduces the smooth zero count. Connes: a trace formula in noncommutative geometry whose validity is equivalent to RH.",
  "2000, Keating and Snaith: moments of |ζ(½+it)| modelled by characteristic polynomials of random unitary matrices.",
  "2017, Bender, Brody and Müller: a PT-symmetric operator whose formal eigenvalues are the zeros. Its self-adjointness is not established and has been disputed.",
 ],
 experiments=[
  ("Nearest-neighbour spacings, first 1000 zeros", "Kolmogorov–Smirnov distance 0.043 from the GUE surmise, 0.32 from Poisson. Spacing variance 0.144 against 0.178 for GUE."),
  ("S(T) as a sum over prime powers", "Using prime powers up to 50 with a smooth cutoff, correlation with the true S(T) at 500 points is 0.998."),
  ("Zeros predicted from primes alone", "All 202 zeros below height 400 located with no zeros used as input. Root-mean-square error 0.038, 0.019, 0.012 mean spacings for prime powers up to 50, 300, 2000."),
  ("A close pair of zeros (gap 0.042 mean spacings near t = 7005.08)", "The prime sum does not separate the pair: predicted gap 0.52 with prime powers up to T/2π and still 0.27 with prime powers up to 10⁶."),
  ("How many primes are needed at height T", "With prime powers up to T/2π the error is 0.04 to 0.06 mean spacings at T ≈ 300, 1350 and 9940. Accuracy at a fixed multiple of T/2π is roughly independent of height, and it improves only slowly beyond that."),
 ],
 caveats=[
  "The statistics are evidence about a model, not a proof of anything about ζ.",
  "The prime sums converge only conditionally; the experiments use a smooth cutoff.",
  "Samples are small (1000 zeros, plus 151 near height 10⁴). Odlyzko's data, not ours, is the real evidence for GUE.",
 ])

IDEAS = [
 ("Primes are exponentially blind to near-collisions of zeros",
  "Result of a first experiment. At the closest early pair of zeros (t ≈ 7005.08, gap 0.042 mean spacings) the prime sum shows one smeared double step, even with 78,734 prime powers. Its sharpness follows 2·log X / log(T/2π) to within a few percent, so separating a gap of δ mean spacings needs prime powers up to about (T/2π)^(1/δ): roughly 10^72 for this pair. A failure of RH would begin as exactly such a collision, so explicit-formula methods with short prime sums cannot see it. Open question: is there a weighting of the prime sum, or extra arithmetic input, that beats this Fourier-uncertainty limit?",
  "observed here, one pair; consistent with known heuristics"),
 ("The variance deficit",
  "Spacing variance at height up to 1419 is 0.144, below the GUE value 0.178. Bogomolny and Keating give an arithmetic correction to the GUE pair correlation. Test whether it predicts 0.144 quantitatively at this height.",
  "check of a published prediction"),
 ("Lehmer pairs and Λ",
  "Under the heat flow, close zeros move apart at a rate set by their gap. Each close pair therefore gives a lower bound for Λ (the Csordas–Smith–Varga method). Reproduce the bound from our own zeros using the dynamics we derived.",
  "reproduction, connects two chapters"),
 ("Weil positivity as a matrix",
  "Weil's criterion says a quadratic form built from the explicit formula is non-negative exactly when RH holds. Truncate to test functions supported on primes up to X and track the smallest eigenvalue as X grows.",
  "numerical exploration"),
 ("How blind is Li's criterion",
  "A hypothetical zero off the line by ε at height γ₀ would make λ_n negative only for n of order γ₀²/ε. Quantify this with an artificial off-line zero, to state exactly how little a finite check of λ_n can say.",
  "calibration of a criterion"),
 ("A scoreboard for proposed operators",
  "For any proposed operator (regularized xp, the Bender–Brody–Müller construction), compute a finite truncation and score its spectrum against our zeros with the same three tests: spacings, number variance, and the prime-sum form of S(T).",
  "infrastructure for the quantum thread"),
]

HONEST = [
 "The Riemann hypothesis is open. Nothing here claims progress toward a proof.",
 "Proofs in this repository were written and checked by the same author and have not been independently reviewed. Numerical agreement is a sanity check, not a proof.",
 "Timeline entries marked M are from memory and should be checked against the original papers before being cited.",
 "Chapters marked outline give statements and mechanisms. They are not proofs.",
]

STILL_OPEN_INTERNAL = [
 ("R.07", "Prove the Riemann–Siegel formula with its first correction term (saddle-point analysis)."),
 ("H.sel, H.lev, H.con", "Selberg, Levinson and Conrey: full proofs. Next step is the mollified mean square, built on Theorem MS."),
 ("E.robin", "Robin's criterion."),
 ("S.sel, S.gutz", "Selberg trace formula on a compact hyperbolic surface; Gutzwiller's formula as a stationary-phase statement."),
 ("H.zfree", "Vinogradov–Korobov zero-free region."),
]
