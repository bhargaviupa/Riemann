# L0.7 Jensen's formula, Borel–Carathéodory, zero counting

## J1 Jensen's formula
f holomorphic on |z|≤R, f(0)≠0, no zeros on |z|=R, zeros a_1..a_m in |z|<R (with multiplicity):
 log|f(0)|=−Σ_klog(R/|a_k|)+(1/2π)∫_0^{2π}log|f(Re^{iθ})|dθ.
*Proof.* Put
 g(z)=f(z)∏_k(R²−ā_kz)/(R(z−a_k)).
Zeros cancel, so g is holomorphic and zero-free on a neighbourhood of |z|≤R. For |z|=R,
R²=z z̄ so |R²−ā z|=|z||z̄−ā|=R|z−a|: each factor has modulus 1, |g|=|f| on |z|=R.
log|g|=Re log g is harmonic (disc simply connected, g≠0); mean value property:
log|g(0)|=(1/2π)∫log|f(Re^{iθ})|dθ, and |g(0)|=|f(0)|∏R/|a_k|. ∎
(Zeros on the boundary: let R'↑R along radii avoiding zeros; the formula is continuous.)

## J2 Counting zeros
n(r)=#{zeros in |z|≤r}, M(R)=max_{|z|=R}|f|. For 0<r<R (all Jensen terms log(R/|a_k|) are ≥0):
 n(r)log(R/r)≤Σ_{|a_k|≤r}log(R/|a_k|)≤log M(R)−log|f(0)|.
Consequently, if log M(R)≤C(1+R^λ) for all R, then n(r)≤C'(1+r^λ) (take R=2r) and
 Σ_k|a_k|^{-μ}<∞ for every μ>λ
(since Σ|a_k|^{-μ}=μ∫_0^∞n(r)r^{-μ-1}dr, Stieltjes/Abel, and n=0 near 0).

## J3 Borel–Carathéodory
f holomorphic on |z|≤R, A(R)=max_{|z|=R}Re f. For 0<r<R:
 max_{|z|=r}|f|≤(2r/(R−r))A(R)+((R+r)/(R−r))|f(0)|.
*Proof.* First f(0)=0 (then A≥0; if A=0 Re f≤0 is harmonic with max 0 at the interior point 0
⇒ Re f≡0 ⇒ f≡0, trivial). With A>0 put g=f/(2A−f): Re(2A−f)≥A>0 so |2A−f|≥A>0, g is
holomorphic, and |f|≤|2A−f| (as Re f≤A) gives |g|≤1, g(0)=0. Schwarz: |g(z)|≤|z|/R. Since
f=2Ag/(1+g), |f(z)|≤2A|g|/(1−|g|)≤2A(r/R)/(1−r/R)=2Ar/(R−r) on |z|=r. General f: apply to
f−f(0), A'≤A+|f(0)|, and add |f(0)|. ∎

## J4 Corollary (growth ⇒ polynomial)
If h is entire and there are R_j→∞ and λ≥0, C with Re h(z)≤CR_j^λ on |z|=R_j, then h is a
polynomial of degree ≤λ.
*Proof.* J3 with r=R_j/2: max_{|z|=R_j/2}|h|≤2CR_j^λ+3|h(0)|. Cauchy: |c_m|≤(R_j/2)^{-m}
(2CR_j^λ+3|h(0)|)→0 for m>λ. ∎
