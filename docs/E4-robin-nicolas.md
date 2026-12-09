# E4. Mertens, Grönwall, Nicolas and Robin: RH as an inequality for σ(n) and φ(n)

Status. **Proved here** (not independently reviewed): Mertens' theorems with the constant e^γ; Grönwall's
theorem; Nicolas' criterion in *eventual* form — (a) RH ⇒ the inequality for all large primorials,
(b) the converse when ½<Θ<1 (Θ=sup Re ρ). **Not proved here, cited**: the case Θ=1 of (b); Nicolas'
statement for *all* primorials; Robin's explicit threshold n>5040. Robin's criterion in eventual form
(RH ⇔ the inequality for all large n) is **proved in file E5**. Numerics: `python3 src/robin.py`.

Notation: ϑ(x)=Σ_{p≤x}log p, R(x)=ϑ(x)−x, N_k=p₁⋯p_k (so log N_k=ϑ(p_k)), γ Euler's constant,
w(t)=(1+log t)/(t²log²t)=−(d/dt)(1/(t log t)), H=Σ_pΣ_{k≥2}1/(kp^k).

## E4.1 Mertens' theorems
**Theorem M.** (i) Σ_{p≤x}1/p=log log x+B+R(x)/(x log x)−J(x), J(x):=∫_x^∞R(t)w(t)dt, with a constant B.
(ii) B+H=γ. (iii) Π_{p≤x}(1−1/p)^{-1}=e^γ log x·(1+o(1)).
*Proof.* (i) Σ_{p≤x}1/p=∫_{2⁻}^xdϑ(t)/(t log t)=∫_2^xdt/(t log t)+[R/(t log t)]_{2⁻}^x+∫_2^xR(t)w(t)dt. By the prime
number theorem with error (05b, Cor. B) R(t)≪t/log²t, so ∫_2^∞Rw converges; B=−log log 2+1/log 2+∫_2^∞Rw.
(ii) Let P(t)=Σ_{p≤t}1/p=log log t+B+ε(t), ε(t)→0. For δ>0, log ζ(1+δ)=Σ_pp^{-1−δ}+H(δ) with H(δ)→H, and
log ζ(1+δ)=−log δ+o(1). By partial summation and t=e^u,
 Σ_pp^{-1−δ}=δ∫_1^∞P(t)t^{-1−δ}dt=δ∫_0^∞e^{-δu}(log u+B+ε(e^u))du=−γ−log δ+B+o(1),
since ∫_0^∞e^{-v}log v dv=Γ′(1)=−γ (L0-4). Compare. (iii) −Σ_{p≤x}log(1−1/p)=P(x)+H−E₁(x), where
E₁(x)=Σ_{p>x}Σ_{k≥2}1/(kp^k)∈(0,1/x); use (i), (ii). ∎
Check: the ratio Π(1−1/p)^{-1}/(e^γlog x) is 1.003882, 1.000304, 1.000010 at x=10³, 10⁵, 10⁷.

## E4.2 Grönwall's theorem (1913): limsup σ(n)/(n log log n)=e^γ
*Proof.* *Upper bound.* σ(n)/n=Π_{p^a‖n}(1−p^{-a−1})/(1−p^{-1})<Π_{p|n}(1−1/p)^{-1}≤Π_{p≤p_k}(1−1/p)^{-1}, k=ω(n)
(replace the primes of n by the first k primes). If k stays bounded the right side is bounded. Otherwise
N_k≤n gives ϑ(p_k)≤log n, and ϑ(x)~x gives log p_k≤log log n+o(1); by Theorem M(iii) the right side is
≤e^γ log log n(1+o(1)). *Lower bound.* n_x=Π_{p≤x}p^{a}, a=⌊log x⌋: σ(n_x)/n_x≥ζ(a+1)^{-1}Π_{p≤x}(1−1/p)^{-1}
=(1+o(1))e^γlog x, and log n_x=aϑ(x)≤2x log x, so log log n_x≤(1+o(1))log x. ∎

## E4.3 The exact identity behind Nicolas' criterion
Put f(x)=e^γ·log ϑ(x)·Π_{p≤x}(1−1/p). Then N_k/φ(N_k)>e^γ log log N_k ⇔ f(p_k)<1.
**Lemma N.** For x≥3: log f(x)=J(x)+E₁(x)+E₂(x), where J and E₁>0 are as above and
 E₂(x)=log log ϑ(x)−log log x−R(x)/(x log x)∈[−C·R(x)²/(x²log x), 0].
*Proof.* Theorem M(i)–(iii) (the terms R/(x log x) cancel); for E₂ use log(1+y)≤y twice and
log(1+y)≥y−y² for |y|≤½. ∎

## E4.4 Theorem N (Nicolas 1983, eventual form)
(a) **If RH holds**, then log f(x)=−(2+τ(x))/(√x·log x) with limsup|τ(x)|≤0.24. In particular
 N_k/φ(N_k)>e^γ log log N_k for all k≥k₀.
(b) **If ½<Θ<1**, then f(p_k)≥1 for infinitely many k: the inequality fails infinitely often.
*Proof of (a).* By RH and E1 (von Koch), R(x)≪√x log²x, so E₁+|E₂|≪log⁴x/x. Next
ψ(t)−ϑ(t)=ϑ(√t)+O(t^{1/3})=√t+O(√t/log t), so R(t)=(ψ(t)−t)−√t+O(√t/log t) and
 J(x)=J₁(x)−∫_x^∞√t·w(t)dt+O(1/(√x log²x)), J₁(x)=∫_x^∞(ψ(t)−t)w(t)dt, ∫_x^∞√t·w dt=(2+o(1))/(√x log x).
For J₁ integrate by parts with G(t)=∫_2^t(ψ(y)−y)dy: J₁(x)=−G(x)w(x)−∫_x^∞G(t)w′(t)dt. By the formula in
H6.3, G(t)=−Σ_ρt^{ρ+1}/(ρ(ρ+1))+O(t); under RH |G(t)|≤c·t^{3/2}+O(t) with
c=Σ_ρ1/|ρ(ρ+1)|≤Σ_ρ1/|ρ|²=Σ_ρ(1/ρ+1/(1−ρ))=2+γ−log 4π=0.0462 (file 02). Since w(x)~1/(x²log x) and
−w′(t)~2/(t³log t)>0: |J₁(x)|≤(c+4c+o(1))/(√x log x), and 5c<0.24. ∎
*Proof of (b).* Fix 0<ε<(1−Θ)/2 and put a=2−2Θ−2ε>0. From the truncated explicit formula (05b, Thm 8′
with T=x), ψ(x)−x≪x^{Θ}log²x, so R(x)≪x^{Θ+ε}, J(x)≪x^{Θ−1+ε}, |E₂(x)|≤Kx^{-a}. Suppose f(x)<1 for all
x≥x₀. By Lemma N, J(x)<|E₂(x)|, so A(x):=Kx^{-a}−J(x)≥0 for x≥x₀ (A:=0 on [1,2)). Consider
 F(s)=∫_2^∞A(x)x^{-s-1}dx=K2^{-s−a}/(s+a)−M₀(s), M₀(s)=∫_2^∞J(x)x^{-s-1}dx (Re s>Θ−1+ε).
Integrating by parts (J′=−Rw): −sM₀(s)+J(2)2^{-s}=∫_2^∞R(x)x^{-s-2}(1/log x+1/log²x)dx=T₁(s+1)+T₂(s+1), where
 T(z)=∫_2^∞R(x)x^{-z-1}dx, T₁(z)=∫_z^∞T, T₂(z)=∫_z^∞T₁ (horizontal rays; |T(z)|≤C2^{-Re z}).
Now ∫_2^∞ϑ(x)x^{-z-1}dx=z^{-1}Σ_plog p·p^{-z} and Σ_plog p·p^{-z}=−ζ′/ζ(z)+ζ′/ζ(2z)+U(z), U analytic in
Re z>1/3. So
 T(z)=z^{-1}[−ζ′/ζ(z)+ζ′/ζ(2z)+U(z)]−2^{1−z}/(z−1)
is meromorphic in Re z>½, its poles there are exactly the zeros ρ with Re ρ>½ (simple poles, residue
−m_ρ/ρ; the poles at z=1 cancel), and it is analytic on the real ray z>½ because ζ has no zeros in
(0,1) (H6.2). Hence Y:=T₁+T₂ is analytic near that ray, M₀ is analytic near the real ray s>−½ (at s=0
the integral converges, since Θ−1+ε<0), and F is analytic near the real ray s>σ₀:=max(−a,−½).
By Landau's theorem (H6.1) F is analytic in Re s>σ₀. Then Y(z)=−(z−1)M₀(z−1)+J(2)2^{1−z} is analytic in
Re z>1+σ₀=max(2Θ−1+2ε,½), and so is Y″=T−T′. But 2Θ−1+2ε<Θ, so there is a zero ρ with
Re ρ>max(2Θ−1+2ε,½); there T has a simple pole and T′ a double pole, so T−T′ is not analytic.
Contradiction. Finally f is constant on [p_k,p_{k+1}), so f(x)≥1 for some x≥x₀ means f(p_k)≥1. ∎

Remarks. The case Θ=1 is not covered: the remainder E₂ then has no power saving and the argument
above does not separate it from J. Nicolas proves the full statement (RH ⇔ the inequality for **all**
k≥1), using explicit estimates; that is cited, not reproduced.
Check (`nicolas`): f(p_k)<1 for all 3≤p_k≤2·10⁷, and √x·log x·log f(x) lies in [−2.292,−2.237],
[−2.110,−2.072], [−2.055,−2.013], [−2.017,−1.981] for x in [10³,2·10³), [10⁵,2·10⁵), [10⁶,2·10⁶),
[10⁷,2·10⁷): the predicted −2 with a small oscillation.

## E4.5 Robin's criterion (1984) — statement and tests; eventual form proved in E5
**Theorem (Robin, cited).** RH ⇔ σ(n)<e^γ·n·log log n for all n>5040.
What connects it to the above: σ(n)/n<n/φ(n), the extremal n for σ(n)/n are the *colossally abundant*
numbers (maximisers of σ(n)/n^{1+ε}), which have the shape Πp^{a_p} with slowly decreasing exponents, so
that σ(n)/(n log log n) is governed by Π_{p≤x}(1−1/p)^{-1}/log ϑ(x), i.e. by 1/f(x); the sign of log f
decides. File E5 makes this precise and proves both directions for all sufficiently large n. The
threshold 5040 needs explicit bounds in place of the o(1) in Theorem N(a) and a finite computation
up to the point where they apply; that part is cited.
Checks (`robin`, `colossally_abundant`):
* All exceptions n≤2·10⁶ (with n≥3): 3, 4, 5, 6, 8, 9, 10, 12, 16, 18, 20, 24, 30, 36, 48, 60, 72, 84, 120,
  180, 240, 360, 720, 840, 2520, 5040. None above 5040.
* Largest σ(n)/(n log log n) for 5040<n≤2·10⁶: 1.755814 at n=10080 (e^γ=1.781072).
* Along colossally abundant numbers with log n from 56 to 2·10⁶ the ratio increases to 1.781002 and
  stays below e^γ (consistent with the gap ≍1/(√log n·log log n) expected under RH).
These checks say nothing about RH: a violation, if one exists, would occur at n far beyond any such
computation.
