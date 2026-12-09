# S2. Gutzwiller's trace formula: statement, the two cases where it is exact, and the Riemann zeros

Status. Gutzwiller's formula is a **semiclassical approximation**, not a theorem in general; below it
is stated with its derivation in outline only. **Proved here**: the two exact instances (circle/flat
torus via Poisson summation; compact hyperbolic surfaces, where it is the Selberg trace formula of S1,
matched term by term). The comparison with the Riemann zeros is formal. Not independently reviewed.
Numerics: `python3 src/quantum_checks.py`.

## S2.1 Statement (Gutzwiller 1971)
For a quantum Hamiltonian Ĥ with classical limit H(q,p) whose periodic orbits at energy E are isolated
and unstable, the density of states d(E)=Σ_nδ(E−E_n) satisfies, as ħ→0,
 d(E)≈d̄(E)+(1/πħ)Σ_pΣ_{m≥1}T_p·cos(m(S_p(E)/ħ−μ_pπ/2))/|det(M_p^m−I)|^{½}.
Here p runs over primitive periodic orbits; T_p is the period, S_p=∮p·dq the action, M_p the linearised
return map (monodromy matrix) transverse to the orbit, μ_p the Maslov index; d̄ is the Weyl term
(phase-space volume of the energy shell divided by (2πħ)^n).
**Derivation in outline (not a proof).** d(E)=−(1/π)Im Tr(E+i0−Ĥ)^{-1}. The Green function G(q,q′;E) is
the Laplace transform of the propagator; semiclassically (Van Vleck) it is a sum over classical paths
from q′ to q of amplitude×exp(iS/ħ−iνπ/2). Taking the trace ∫G(q,q;E)dq by stationary phase selects paths
that close smoothly in phase space, i.e. periodic orbits; the Gaussian integral transverse to the
orbit gives |det(M−I)|^{-½}, the integral along it gives T_p; zero-length paths give d̄.
What is not controlled in general: the sum over orbits diverges (their number grows like e^{hT}/T while
amplitudes decay like e^{-hT/2}), so the formula has a meaning only after smoothing in E.

## S2.2 Exact case 1: the circle (Poisson summation)
On a circle of length L the operator −d²/dx² has eigenfunctions e^{2πinx/L}, n∈ℤ, wavenumbers k_n=2πn/L.
**Proposition.** For h even with ĝ decay as in L0-3 and g(u)=(1/2π)∫h(k)e^{-iku}dk:
 Σ_{n∈ℤ}h(2πn/L)=L·g(0)+2LΣ_{m≥1}g(mL).
*Proof.* Poisson summation (L0-3) for x↦h(2πx/L). ∎
Reading: L·g(0)=(L/2π)∫h is the Weyl term; the periodic orbits are the m-fold windings in both
directions, of length mL, with amplitude L=T_p (no instability: det-factor absent, orbits come in
families). For flat tori ℝ^n/Λ the same proof gives a sum over the dual lattice (Berry–Tabor type).

## S2.3 Exact case 2: compact hyperbolic surfaces (Selberg = Gutzwiller)
Geodesic motion on M=Γ\H, Ĥ=Δ, ħ=1, energy λ=¼+r²; use the momentum variable r.
* Periodic orbits: closed geodesics, primitive length ℓ₀, action S=rℓ, "period" in the variable
 conjugate to r: ℓ₀.
* Monodromy: for curvature −1 the Jacobi equation is J″=J, so M=[[cosh ℓ, sinh ℓ],[sinh ℓ, cosh ℓ]],
 eigenvalues e^{±ℓ}, and |det(M^m−I)|^{½}=|(e^{mℓ₀}−1)(e^{-mℓ₀}−1)|^{½}=2 sinh(mℓ₀/2). Maslov index 0.
* So Gutzwiller predicts d(r)≈d̄(r)+(1/π)Σ_{γ₀}Σ_mℓ₀cos(mrℓ₀)/(2 sinh(mℓ₀/2)).
**Proposition.** This is exactly Theorem S1 of file S1: for the test function h(r′)=φ(r′−r)+φ(r′+r) (φ an
even bump with Fourier transform φ̌), g(u)=2cos(ru)φ̌(u), and the trace formula reads
 Σ_j[φ(r_j−r)+φ(r_j+r)]=(Area/4π)∫h(r′)r′tanh(πr′)dr′+Σ_{γ₀,m}ℓ₀·2cos(mrℓ₀)φ̌(mℓ₀)/(2 sinh(mℓ₀/2)),
which is the Gutzwiller formula smoothed by φ (φ→δ gives φ̌→1/2π), with d̄(r)=(Area/2π)r tanh(πr). ∎
So on these surfaces the semiclassical formula has no error term at all.
Check on the Bolza surface (Gaussian φ of width 0.8, geodesics of length ≤8), against the literature
eigenvalues 0, 3.8389(×3), 5.3536(×4), 8.2496(×2), 14.726(×4), 15.049(×3) (from memory):
| r | from geodesics | from eigenvalues |
|---|---|---|
| 0.0 | 2.95115 | 2.95115 |
| 0.5 | 2.93772 | 2.93766 |
| 1.0 | 3.72234 | 3.72141 |
| 1.5 | 5.98808 | 5.97747 (higher eigenvalues missing from the list) |

## S2.4 The Riemann zeros read as a Gutzwiller formula (formal)
From N(T)=θ(T)/π+1+S(T) (file 04) and, formally, S(T)=(1/π)Im log ζ(½+iT)=−(1/π)Σ_pΣ_m sin(mT log p)/(m p^{m/2}):
 d(T)=dN/dT "=" (1/2π)log(T/2π)−(1/π)Σ_pΣ_{m≥1}(log p/p^{m/2})cos(mT log p).
(The series diverges; smoothed versions are theorems — the explicit formulas of files 05 and Q2.1 —
and truncated versions were tested on our zeros in Q1 §3.) Term by term against S2.1 with ħ=1:
| Gutzwiller | zeros of ζ |
|---|---|
| primitive orbit, period T_p | prime p, T_p=log p |
| action S_p(E) | T·log p (so E=T and S=E·T_p: the dynamics would have to be scaling, cf. Q3) |
| |det(M^m−I)|^{-½}≈e^{-mλT_p/2} | p^{-m/2}: instability exponent λ=1, as on a surface of curvature −1 (2 sinh(mℓ/2) vs p^{m/2}, the difference is the factor 1−p^{-m}) |
| Maslov phase | overall sign −1 for **every** m, which no Maslov index gives (cos(m(S−μπ/2)) would alternate) |
| d̄: Weyl term | (1/2π)log(T/2π) |
The minus sign is the main obstruction to a naive Hilbert–Pólya operator; Connes' interpretation is
that the zeros are an absorption spectrum (missing lines), see Q3.4. No periodic orbit sum is being
claimed for ζ: this table is a dictionary.

## What is and is not claimed
* Exact cases S2.2, S2.3: proved (given L0-3 and S1). General Gutzwiller formula: outline only.
* Nothing here bears on RH.
