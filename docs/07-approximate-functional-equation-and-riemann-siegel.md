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

## Part B — the Riemann–Siegel formula with its first correction (proved; not independently reviewed)
**Theorem RS.** For t≥t₀, a=√(t/2π), N=⌊a⌋, p=a−N:
 Z(t)=2Σ_{n=1}^{N}n^{-1/2}cos(θ(t)−t log n)+(−1)^{N−1}(t/2π)^{-1/4}C₀(p)+O(t^{-3/4}),
 C₀(p)=cos(2π(p²−p−1/16))/cos(2πp) (an entire function of p; the zeros of cos 2πp cancel).
Notation: s=½+it, η=2πa=√(2πt) (so t/η=a and t/η²=1/2π), η₁=2π(N+½), c=¼.

**B1. Contour formula.** Let C come from +∞, encircle 0 once counter-clockwise and return to +∞, with
w^{s−1}=e^{(s−1)log w}, 0≤arg w≤2π. For σ>1, Σ_{n>N}n^{-s}=Γ(s)^{-1}∫_0^∞x^{s−1}e^{-Nx}(e^x−1)^{-1}dx, and
collapsing C onto the real axis gives ∫_C=(e^{2πis}−1)∫_0^∞; since (e^{2πis}−1)Γ(s)=2πie^{iπs}/Γ(1−s),
 ζ(s)−Σ_{n≤N}n^{-s}=(e^{-iπs}Γ(1−s)/2πi)∫_Cw^{s−1}e^{-Nw}(e^w−1)^{-1}dw
for all s (both sides are analytic). Deform C outwards to C′=C₁+C₂+C₃+C₄:
 C₁: Im w=(1+c)η₁, Re w from +∞ to cη₁; C₂: the segment w=iη₁+re^{iπ/4}, r from √2cη₁ to −√2cη₁;
 C₃: Re w=−cη₁, Im w from (1−c)η₁ down to −(2N+1)π; C₄: Im w=−(2N+1)π, Re w from −cη₁ to +∞.
C′ encloses the poles 2πin, 1≤|n|≤N (C₂ crosses the imaginary axis at 2π(N+½)). Their residues are
(2π|n|)^{s−1}e^{iπ(s−1)/2} and (2π|n|)^{s−1}e^{3iπ(s−1)/2}; with χ(s)=2^sπ^{s−1}sin(πs/2)Γ(1−s) (reflection
and duplication, L0-4) the residue terms sum to χ(s)Σ_{n≤N}n^{s−1}. Hence
 R(s):=ζ(s)−Σ_{n≤N}n^{-s}−χ(s)Σ_{n≤N}n^{s−1}=(e^{-iπs}Γ(1−s)/2πi)∫_{C′}w^{s−1}e^{-Nw}(e^w−1)^{-1}dw.
By Stirling (H5.1(a)) |e^{-iπs}Γ(1−s)|≤Ce^{πt/2}, and |w^{s−1}|=|w|^{-½}e^{-t·arg w}.

**B2. C₁, C₃, C₄ are exponentially small: each contributes O(e^{-πt/2−δt}), δ>0 absolute.**
*C₁.* w=u+i(1+c)η₁, |e^w−1|≥e^u/2. The exponent is −φ(u)+log 2, φ(u)=t·arctan((1+c)η₁/u)+(N+1)u.
φ′(u)=N+1−t(1+c)η₁/(u²+(1+c)²η₁²)≥N+1−(t/η₁)(1+c)/(c²+(1+c)²)≥N+1−0.77(a+1)>a/5 for u≥cη₁ (t/η₁≤a+1).
And φ(cη₁)=t(π/2−arctan(c/(1+c)))+(N+1)cη₁≥πt/2−tc/(1+c)+ac(η−π)=πt/2+tc²/(1+c)−πac.
*C₃.* |e^w−1|≥½, |e^{-Nw}|=e^{Ncη₁}≤e^{ct+πac}, arg w≥π/2+arctan(c/(1−c))=π/2+0.3217: exponent
≤−πt/2−(0.3217−0.25)t+πac. *C₄.* e^w=−e^u, so |e^w−1|≥max(1,e^u); arg w≥π for u≤0 (exponent ≤−πt+ct+πac)
and arg w≥3π/2 for u≥0 (exponent ≤−3πt/2−(N+1)u). The lengths are O(t). ∎

**B3. The saddle segment C₂.** Write w=iη+λ; on C₂, λ=iδ+re^{iπ/4} with δ=η₁−η=2π(½−p)∈(−π,π]. Since
e^{iη}=e^{2πip},
 w^{s−1}e^{-Nw}=(iη)^{s−1}e^{-iNη}·exp[(s−1)log(1+λ/(iη))−Nλ],
and with ω=λ/(iη): it(ω−ω²/2)=ηλ/2π+iλ²/4π, (η/2π−N)λ=pλ, so
 (s−1)log(1+ω)−Nλ=iλ²/4π+pλ+ρ(λ), |ρ(λ)|≤C(|λ|+|λ|³)/η for |λ|≤η/2.
(a) *Lower bound for the denominator.* C₂ lies on the line through 2πi(N+½) of slope 1, whose distance
from every pole 2πin is ≥π/√2; so |e^w−1|≥c₀>0 on C₂.
(b) *Global bound on C₂.* With x=r/(√2η₁), |x|≤¼: arg(w/(iη₁))=−arctan(x/(1+x)), and
arctan(x/(1+x))=∫_0^xdu/(1+2u+2u²), 1/(1+2u+2u²)=(1−2u+2u²)/(1+4u⁴), which gives
arctan(x/(1+x))≤x−0.8x² for |x|≤¼. Hence
 Re[(s−1)log w−Nw]≤−πt/2−½log(η₁/2)+(t−Nη₁)x−0.8tx², (t−Nη₁)x=O(|r|), tx²=r²/4π·(η/η₁)²,
so |w^{s−1}e^{-Nw}|≤Cη^{-½}e^{-πt/2}e^{C|r|−r²/(6π)} on all of C₂.
(c) *Inner part |r|≤η^{1/3}.* There |ρ|≤C and |e^ρ−1|≤C(|λ|+|λ|³)/η, and Re(iλ²/4π+pλ)≤C|r|−r²/4π. So
 ∫_{C₂}w^{s−1}e^{-Nw}(e^w−1)^{-1}dw=(iη)^{s−1}e^{-iNη}·[𝓘+O(1/η)]+O(η^{-½}e^{-πt/2}e^{-η^{2/3}/20}),
 𝓘:=∫e^{iλ²/4π+pλ}(e^{λ+2πip}−1)^{-1}dλ over the full line λ=iδ+re^{iπ/4}, r from +∞ to −∞
(the tails |r|>η^{1/3} of 𝓘 and, by (b), of the integral over C₂ are O(e^{-η^{2/3}/20})).

**B4. The integral 𝓘 in closed form.** Put μ=λ+2πip: iλ²/4π+pλ=iμ²/4π+2pμ−3πip², and μ runs over the line
ℒ through πi of slope 1. So 𝓘=−e^{-3πip²}Ψ(2p), Ψ(b):=∫_{ℒ↗}e^{iμ²/4π+bμ}(e^μ−1)^{-1}dμ.
*Two relations.* (R1) Ψ(b+1)−Ψ(b)=∫_ℒe^{iμ²/4π+bμ}dμ=2πe^{iπ/4}e^{iπb²} (complete the square:
iμ²/4π+bμ=(i/4π)(μ−2πib)²+iπb²). (R2) Shift ℒ to ℒ+2πi: the pole μ=2πi has residue −e^{2πib}, and
i(μ+2πi)²/4π=iμ²/4π−μ−iπ, so the integral over ℒ+2πi is −e^{2πib}Ψ(b−1); hence
Ψ(b)+e^{2πib}Ψ(b−1)=−2πie^{2πib}. Eliminating Ψ(b−1) with (R1):
 Ψ(b)=−π[e^{i(π/4+πb²−πb)}+ie^{iπb}]/cos(πb).
(Checked by numerical integration at b=0.3, 0.9, 1.7 to 19 digits.) For b=2p, with A=π/4+πp²−2πp,
B=π/2+2πp−3πp²: e^{iA}+e^{iB}=2e^{i(A+B)/2}cos((A−B)/2), (A−B)/2=2π(p²−p−1/16), (A+B)/2=3π/8−πp². So
 𝓘=2π·e^{i(3π/8−πp²)}·C₀(p).

**B5. Assembly.** From B1–B4, using (iη)^{s−1}=η^{s−1}e^{iπ(s−1)/2}:
 R(s)=−(2π)^{-1}Γ(1−s)e^{-iπs/2}η^{s−1}e^{-iNη}·[𝓘+O(1/η)]+O(e^{-δt}).
From χ(s)=2^sπ^{s−1}sin(πs/2)Γ(1−s) and sin(πs/2)=(i/2)e^{-iπs/2}(1+O(e^{-πt})):
Γ(1−s)e^{-iπs/2}=−2πi·χ(s)(2π)^{-s}(1+O(e^{-πt})), and χ(s)=e^{-2iθ(t)}. Also (2π)^{-s}η^{s−1}=(2π)^{-3/4}t^{-1/4}
(t/2π)^{it/2}. Therefore
 e^{iθ}R(s)=i·(2π)^{-3/4}t^{-1/4}·exp(i[−θ(t)+(t/2)log(t/2π)−Nη])·[𝓘+O(1/η)]+O(e^{-δt}).
With θ(t)=(t/2)log(t/2π)−t/2−π/8+O(1/t) (H2) and 𝓘 from B4 the total phase is
π/2+t/2+π/8−Nη+3π/8−πp²=π+π(N+p)²−2πN(N+p)−πp²=π−πN², so
 e^{iθ}R(s)=(−1)^{N−1}(t/2π)^{-1/4}[C₀(p)+O(t^{-½})].
Finally Z(t)=e^{iθ}ζ(s), and e^{iθ}[Σn^{-s}+χ(s)Σn^{s−1}]=2Σn^{-½}cos(θ−t log n). ∎
Numerical check (earlier): error 1.3·10⁻⁴ at t=1000, consistent with O(t^{-3/4}).
Not proved here: the higher correction terms C₁, C₂, … of the full Riemann–Siegel expansion.

**Duality worth noticing (used in Q1):** Riemann–Siegel writes Z(t) as a sum over *integers*
n≤√(t/2π); the explicit formula writes the zero-counting fluctuation as a sum over *primes*
p^k up to about t/2π ("Heisenberg length" log(t/2π)). Berry–Keating observed the first is a
resummation of the second; we tested the second numerically in Q1.
