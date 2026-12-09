# E5. Robin's criterion, eventual form: RH ⇔ σ(n) < e^γ·n·log log n for all large n

Status. **Proved here** (not independently reviewed), on top of file E4 (Mertens, Lemma N, Theorem N(a)),
H6.1 (Landau) and H6.2 (no real zeros in (0,1)):

**Theorem R.** Let G(n)=σ(n)/(n·log log n) for n≥3.
(a) If RH holds, there is n₀ with G(n)<e^γ for all n≥n₀.
(b) If RH fails, then G(n)>e^γ for infinitely many n.
Hence RH ⇔ "G(n)<e^γ for all sufficiently large n", and Robin's inequality for all n>5040 **implies** RH.

**Not proved here, cited** (Robin 1984): that under RH one may take n₀=5041. That needs explicit
constants in every o(1) below and a finite computation; neither is done here.
Numerics: `python3 src/robin.py` (functions `robin`, `colossally_abundant`, `ca_scaled`).

Notation as in E4: ϑ(x)=Σ_{p≤x}log p, ψ(x)=Σ_{p^k≤x}log p, f(x)=e^γ·log ϑ(x)·Π_{p≤x}(1−1/p),
log f=J+E₁+E₂ (Lemma N) with 0<E₁(x)<1/x and E₂(x)≤0. Recall
 σ(n)/n=Π_{p^a‖n}(1−p^{-a−1})/(1−1/p).

## E5.1 Proof of (b): a zero off the line produces violations
Let Θ=sup Re ρ>½ and fix b with 1−Θ<b<½.

**Step 1. log f(x)<−x^{-b} for arbitrarily large x.** Suppose instead log f(x)≥−x^{-b} for all x≥x₀.
Since E₂≤0 and E₁<1/x≤x^{-b}, Lemma N gives J(x)=log f−E₁−E₂≥−2x^{-b}, so
 A(x):=J(x)+2x^{-b}≥0 for x≥x₀ (put A=0 on [1,2)).
Unconditionally R(t)=ϑ(t)−t≪t/log²t (05b, Cor. B), hence J(x)=∫_x^∞Rw≪1/log²x, and
 M₀(s):=∫_2^∞J(x)x^{-s-1}dx converges absolutely for Re s≥0 (because ∫_2^∞dx/(x log²x)<∞).
So F(s):=∫_2^∞A(x)x^{-s-1}dx=M₀(s)+2^{1−s−b}/(s+b) for Re s>0.
As in E4.4(b), integration by parts (J′=−Rw) gives, for Re s>0,
 −sM₀(s)+J(2)2^{-s}=Y(s+1), Y:=T₁+T₂, T(z)=∫_2^∞R(x)x^{-z-1}dx, T₁(z)=∫_z^∞T, T₂(z)=∫_z^∞T₁,
and T(z)=z^{-1}[−ζ′/ζ(z)+ζ′/ζ(2z)+U(z)]−2^{1−z}/(z−1) is meromorphic in Re z>½, analytic near the real
ray z>½ (H6.2), with a simple pole of residue −m_ρ/ρ≠0 at every zero ρ with Re ρ>½. So Y is analytic
near the real ray z>½. Letting s→0⁺ in the displayed identity (M₀ is bounded on [0,1]) gives J(2)=Y(1);
therefore M₀(s)=[J(2)2^{-s}−Y(s+1)]/s has a removable singularity at s=0 and is analytic near the real
ray s>−½. Since b<½, F is analytic near the real ray s>−b. By Landau's theorem (H6.1) the integral F
converges, and F is analytic, in Re s>−b. Then M₀ is analytic there, and
 Y(z)=J(2)2^{1−z}−(z−1)M₀(z−1) is analytic in Re z>1−b, hence so is Y″=T−T′
(T₁′=−T, T₂′=−T₁). But 1−b<Θ, so there is a zero ρ with Re ρ>1−b>½; there T has a simple pole and T′ a
double pole, so T−T′ is not analytic. Contradiction. ∎

**Step 2. The numbers n_x=lcm(1,…,⌊x⌋)=Π_{p≤x}p^{a_p}, a_p=⌊log x/log p⌋.** Here p^{a_p+1}>x and
log n_x=ψ(x).
* Σ_{p≤x}p^{-a_p−1}≤3/√x: for p>√x the term is p^{-2} and Σ_{m>√x}m^{-2}≤2/√x; for p≤√x each term is <1/x and
 there are at most √x of them. With −log(1−u)≤2u (0≤u≤½):
 log(σ(n_x)/n_x)≥−Σ_{p≤x}log(1−1/p)−6/√x.
* ψ(x)−ϑ(x)=Σ_{k≥2}ϑ(x^{1/k})≤(log x/log 2)·√x·log x and ϑ(x)≥x/2 for large x, so
 log log ψ(x)−log log ϑ(x)≤log(ψ/ϑ)/log ϑ≤(ψ−ϑ)/(ϑ log ϑ)≤C·x^{-½}log²x.
Together, by the definition of f:
 log G(n_x)−γ≥−log f(x)−C′x^{-½}log²x.
At the points x of Step 1 the right side exceeds x^{-b}−C′x^{-½}log²x, which is positive once x is large
(b<½). So G(n_x)>e^γ for arbitrarily large x, and n_x→∞. ∎

Remark. Unlike Nicolas' converse E4.4(b), no assumption Θ<1 is needed: the term E₂ has the helpful
sign here. (For Nicolas' inequality the violation needs log f>0 and E₂≤0 works against it.)

## E5.2 Colossally abundant numbers
For a prime p and an integer a≥1 put
 F(p,a)=log[(p^{a+1}−1)/(p(p^a−1))]/log p=log(1+(p−1)/(p^{a+1}−p))/log p>0.
F(p,a) decreases strictly in a, tends to 0 as a→∞, and F(p,a)<2/(p^a log p); so for every δ>0 only
finitely many pairs (p,a) have F(p,a)≥δ. Let ε₁>ε₂>…→0 be the distinct values of F ("critical values").

**R1.** Fix ε>0 and h_ε(n)=σ(n)/n^{1+ε} (multiplicative). For a≥1,
h_ε(p^a)/h_ε(p^{a−1})=(p^{a+1}−1)/((p^a−1)p^{1+ε})=p^{F(p,a)−ε}. So a↦h_ε(p^a) increases while F(p,a)≥ε and
decreases afterwards: it is maximal exactly at a=#{j≥1: F(p,j)>ε} and also at a=#{j≥1: F(p,j)≥ε}
(these differ by at most 1). Hence h_ε attains its maximum over all n≥1, the maximisers ("colossally
abundant numbers for ε") are the numbers Πp^{a_p} with each a_p one of these two values, and for every
maximiser N and every n:
 σ(n)/n≤(σ(N)/N)·(n/N)^ε.
**R2.** For ε_{i+1}<ε<ε_i the maximiser is unique; call it N_i (N₀=1 for ε>ε₁). By R1 the maximisers for
ε=ε_i are the numbers N_{i−1}·Π_{p∈S′}p, S′⊂S_i:={p: F(p,a)=ε_i for some a}; in particular N_{i−1} and
N_i=N_{i−1}Π_{p∈S_i}p **both maximise h_{ε_i}**. So 1=N₀<N₁<N₂<…→∞ and every n≥1 lies in some interval
[N_{i−1},N_i] whose endpoints are maximisers for a common ε.
**R3.** If 3≤N≤n≤N′ and N, N′ both maximise h_ε, then G(n)≤max(G(N),G(N′)).
*Proof.* Put u=log n and L(u)=c+εu with c=log h_ε(N)=log h_ε(N′). By R1, log(σ(n)/n)≤L(log n), with
equality at N and N′. The function u↦L(u)−log log u is convex on u>1, so on [log N,log N′] it is at most
its larger endpoint value: log G(n)≤L(u)−log log u≤max(log G(N),log G(N′)). ∎

**Consequence.** If G(N_i)<e^γ for all i≥i₀ (and N_{i₀}≥3), then G(n)<e^γ for all n≥N_{i₀}.

**Shape of a maximiser.** For real t>1 let F(t,1)=log(1+1/t)/log t and F(t,2)=log(1+1/(t²+t))/log t (the
same formulas; both decrease strictly from ∞ to 0). Define x=x(ε) and y=y(ε) by F(x,1)=ε=F(y,2).
Let N be a maximiser for ε. Then: p|N ⇒ p≤x; p<x ⇒ p|N; p<y ⇒ p²|N; p>y ⇒ p²∤N.
Let z be the largest prime factor of N. Then the primes dividing N are exactly the primes ≤z, z≤x, and
z is at least the largest prime below x, so z~x as ε→0 (prime number theorem).
From F(x,1)=F(y,2): (y²+y)log y=(1+o(1))x log x, hence log y=½log x+O(log log x) and
 **y=(√2+o(1))·√x=(√2+o(1))·√z.**

## E5.3 Proof of (a)
Assume RH. Let N be a maximiser for ε with x, y, z as above. Dropping factors ≤1,
 σ(N)/N≤Π_{p≤z}(1−1/p)^{-1}·Π_{y<p<z}(1−p^{-2}), log N≥ϑ(z)+Σ_{p<y}log p=:ϑ(z)+ϑ⁻(y).
By the definition of f and log(1−u)≤−u:
 log G(N)−γ≤−log f(z)−[log log(ϑ(z)+ϑ⁻(y))−log log ϑ(z)]−Σ_{y<p<z}p^{-2}. (★)
Now let ε→0, so z→∞.
1. By Theorem N(a) (E4.4; this is where RH is used): −log f(z)=(2+τ(z))/(√z·log z), limsup|τ|≤0.24.
2. ϑ(z)~z and ϑ⁻(y)~y~√(2z), so the bracket equals
 log(1+log(1+ϑ⁻(y)/ϑ(z))/log ϑ(z))=(√2+o(1))/(√z·log z).
3. By partial summation and ϑ(t)~t: Σ_{p>y}p^{-2}=−ϑ(y)/(y²log y)+∫_y^∞ϑ(t)(2log t+1)/(t³log²t)dt
 =(1+o(1))/(y log y), and Σ_{p≥z}p^{-2}≤2/z. With y~√(2z), log y~½log z:
 Σ_{y<p<z}p^{-2}=(√2+o(1))/(√z·log z).
So
 **log G(N)−γ≤(2+0.24−2√2+o(1))/(√z·log z)=(−0.588…+o(1))/(√z·log z)<0**
for all maximisers N with z large, i.e. for all N_i with i≥i₀. By the Consequence in E5.2, G(n)<e^γ for
all n≥N_{i₀}. ∎

Remarks.
* The margin is real but thin: 2√2−2=0.83, against the oscillation bound 0.24 from the zeros. The same
 computation without the inequality signs gives log G(N)−γ=(2−2√2+τ+o(1))/(√z log z) along colossally
 abundant N; this is Robin's asymptotic e^γ−G(N)≍1/(√log N·log log N) under RH.
* Where the proof is not explicit: τ (E4.4), the o(1) in y~√(2z), ϑ(t)~t in items 2–3. Robin's theorem
 with the threshold 5040 replaces each by an explicit inequality (Rosser–Schoenfeld type bounds) and
 checks the remaining range by computer. Cited, not done here.
* (b) used no explicit estimate at all; it is a pure Landau-type oscillation argument.

## Checks (`ca_scaled`)
For the colossally abundant N with largest prime x: the scaled gap (log G(N)−γ)·√x·log x and the three
terms of (★), each multiplied by √x·log x (limits 2, √2, √2; convergence is slow, with relative errors
of order 1/log x), and y/√(2x):

| x | y | y/√(2x) | scaled gap | −log f | log-log term | Σp^{-2} |
|---|---|---|---|---|---|---|
| 9973 | 131 | 0.928 | −0.846 | 2.176 | 1.688 | 1.146 |
| 99991 | 433 | 0.968 | −0.823 | 2.104 | 1.626 | 1.176 |
| 999983 | 1381 | 0.977 | −0.792 | 2.055 | 1.552 | 1.217 |
| 9999991 | 4373 | 0.978 | −0.781 | 2.013 | 1.496 | 1.242 |

(The gap lies below column 5 − column 6 − column 7, by 0.19 at x≈10⁴ and 0.06 at x≈10⁷, because the
primes with exponent ≥2 contribute further factors 1−p^{-a−1}<1 and further terms of log N that (★)
drops.) Consistent with the limit 2−2√2=−0.83 up to the expected
1/log x corrections. As always, these numbers say nothing about RH.
