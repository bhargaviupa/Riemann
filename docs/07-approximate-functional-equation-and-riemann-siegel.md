# 07. Approximate functional equations and the Riemann–Siegel formula (R12)

*Historical context.* Riemann computed zeros with an asymptotic formula he never published;
Siegel reconstructed it from the Nachlass (1932). Hardy–Littlewood (1921) found the approximate
functional equation independently. Part A below is an *exact* smoothed version (the modern form,
e.g. Iwaniec–Kowalski §5.2) proved completely; Part B states the sharp Riemann–Siegel formula,
which we verify numerically but do not prove here (status PARTIAL).

## Part A — exact smoothed functional equation (proved)

### Lemma 7.1 (ratio of Gamma values)
If Re z≥¼ and Re(z+w)≥¼ then |Γ(z+w)/Γ(z)|≤C|z+w|^{Re w}e^{16|w|}.
*Proof.* By G7 (remainder ≤1 in this region),
log|Γ(z+w)/Γ(z)|=Re[(z−½)log((z+w)/z)]+Re[w log(z+w)]−Re w+O(1).
(i) Re[w log(z+w)]=Re w·log|z+w|−Im w·arg(z+w)≤Re w·log|z+w|+(π/2)|w|.
(ii) Re[(z−½)log(1+w/z)]=(Re z−½)log|1+w/z|−Im z·(arg(z+w)−arg z). If Re z≥½ the first part is
≤|z−½||w|/|z|≤3|w|; if ¼≤Re z<½ it is ≤¼·log(|z|/|z+w|)≤¼log(1+4|w|)≤|w|. For the second part the
angle between z and z+w is ≤(π/2)|w|/|z| when |w|≤|z|/2 and ≤π otherwise, so it is ≤2π|w|. ∎

### Theorem 12 (smoothed approximate functional equation)
For s=½+it,
 ζ(s)=Σ_{n≥1}n^{-s}V_s(n)+χ(s)Σ_{n≥1}n^{s−1}V_{1−s}(n)+R(s),
 V_s(y)=(1/2πi)∫_{(3)}[Γ((s+u)/2)/Γ(s/2)](√π·y)^{-u}e^{u²}du/u,
 R(s)=−[e^{(1−s)²}/(1−s)+e^{s²}/s]/(π^{-s/2}Γ(s/2)),  |R(s)|≤Ce^{-t²+πt/4+1}.
Moreover, with Q=|s|^{1/2}: V_s(y)≪_A(Q/y)^A for every A>0, and V_s(y)=1+O_A((y/Q)^A) for 0<A<½.
*Proof.* Let I(s)=(1/2πi)∫_{(3)}Λ(s+u)e^{u²}du/u. On Re u=3 the Dirichlet series converges
absolutely: I(s)=π^{-s/2}Γ(s/2)Σ_nn^{-s}V_s(n). Move the line to Re u=−3 (Λ is bounded in vertical
strips away from its poles and e^{u²} decays like e^{-(Im u)²}). Poles crossed: u=0 (residue
Λ(s)); u=1−s (Λ(w)~1/(w−1): residue e^{(1−s)²}/(1−s)); u=−s (Λ(w)~−1/w: residue e^{s²}/s). On
Re u=−3 substitute u→−u and use Λ(s−u)=Λ(1−s+u): that integral is −I(1−s). Hence the exact identity
 Λ(s)=I(s)+I(1−s)−e^{(1−s)²}/(1−s)−e^{s²}/s.
Divide by π^{-s/2}Γ(s/2), using Λ(1−s)/Λ-normalisation χ(s)=π^{s−½}Γ((1−s)/2)/Γ(s/2).
Size of R: |e^{s²}|=e^{¼−t²}, |Γ(s/2)|^{-1}≪e^{πt/4}t^{1/4} (G8).
Weights: on Re u=A>0, Lemma 7.1 (z=s/2, w=u/2) gives the integrand ≪|s+u|^{A/2}e^{8|u|}y^{-A}e^{A²−(Im u)²}/|u|,
so V_s(y)≪_A(Q/y)^A. Moving to Re u=−A, 0<A<½, crosses only u=0 (residue 1; the poles of Γ((s+u)/2)
are at Re u≤−½); there Γ(z+w)=Γ(z+w+1)/(z+w) with |z+w|≥¼−A/2 and Lemma 7.1 give the bound
(y/Q)^A. ∎
**Numerical note.** The identity Λ(s)=I(s)+I(1−s)−… is verified directly from the contour integrals
(`check_exact_smooth_identity`). With the weight e^{u²} the cutoff is only log-normal
(|V_s(y)|=0.80, 0.62, 0.41, 0.23, 0.11, 0.04 at y=1,2,4,8,16,32 for t=40), so at small t the sums must be
taken far beyond √(t/2π); the bound V≪(Q/y)^A is what makes them of length t^{1/2+ε} asymptotically.

**Consequences.** (i) Both sums are effectively of length t^{1/2+ε}: a second proof of the convexity
bound ζ(½+it)≪t^{1/4+ε} (file H4). (ii) Multiplying by e^{iθ(t)}: Z(t)=2Re[e^{iθ(t)}Σn^{-s}V_s(n)]+O(e^{-t²/2})
— the two sums are complex conjugates up to the tiny R, since χ(s)=e^{-2iθ} and V_{1−s}(n)=conj V_s(n).

## Part B — the Riemann–Siegel formula (stated; verified numerically; proof not yet written)
For t>0, N=⌊√(t/2π)⌋, p=√(t/2π)−N:
 Z(t)=2Σ_{n=1}^{N}n^{-1/2}cos(θ(t)−t log n)+(−1)^{N−1}(t/2π)^{-1/4}C₀(p)+O(t^{-3/4}),
 C₀(p)=cos(2π(p²−p−1/16))/cos(2πp).
The proof (Siegel 1932; Titchmarsh §4.16–4.17; Edwards ch. 7) is a saddle-point evaluation of
Riemann's contour integral ζ(s)=Σ_{n≤N}n^{-s}+χ(s)Σ_{n≤N}n^{s−1}+(contour integral through the saddle).
It needs no new idea beyond L0 but is long; tracked as R.07 (PARTIAL).

**Duality worth noticing (used in Q1):** Riemann–Siegel writes Z(t) as a sum over *integers*
n≤√(t/2π); the explicit formula writes the zero-counting fluctuation as a sum over *primes*
p^k up to about t/2π ("Heisenberg length" log(t/2π)). Berry–Keating observed the first is a
resummation of the second; we tested the second numerically in Q1.
