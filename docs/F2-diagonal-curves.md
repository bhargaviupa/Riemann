# F2. RH proved from scratch for a family of curves: x^a+y^b=1 over finite fields (Weil 1949)

Status: **full elementary proof below** (not independently reviewed), using only finite-field basics:
F_q^× is cyclic; F_{q^k}/F_q has norm and trace; an irreducible polynomial of degree d|k over F_q has d
distinct roots in F_{q^k}. Hasse's bound for all elliptic curves is proved in file F3; Weil 1948 for all
curves and Deligne 1974 are **cited** (file F1). Numerics: `python3 src/fermat_curves.py`.

Setting: F=F_q, a,b≥2 with a|q−1, b|q−1, d=gcd(a,b). For k≥1 let
N_k=#{(x,y)∈F_{q^k}²: x^a+y^b=1}. Fix a nontrivial additive character e(·)=exp(2πi·tr_{F/F_p}(·)/p).
Characters χ of F^× are extended by χ(0)=0, except the trivial one χ₀(0)=1.

## Theorem F2
There are numbers ε₁..ε_{d−1}∈{±1} and J₁..J_{2g}, 2g=(a−1)(b−1)−(d−1), with **|J_i|=√q**, such that
 N_k=q^k−Σ_jε_j^k−Σ_i(−J_i)^k for all k≥1.
Hence |N_k−q^k|≤(d−1)+2g·q^{k/2}, and
 exp(Σ_kN_kT^k/k)=Π_j(1−ε_jT)·Π_i(1+J_iT)/(1−qT):
the 2g "nontrivial" zeros lie on |T|=q^{-½}, i.e. on Re s=½ for T=q^{-s}; the zeros with |T|=1 come from
the points at infinity of the affine model. For a=2, b=3 (d=1; the elliptic curve Y²=X³+1, q≡1 mod 6,
one point at infinity) this is Hasse's theorem: #E(F_{q^k})=q^k+1−(−J)^k−(−J̄)^k, |J|=√q.

## Proof
**(1) Gauss sums.** g(χ)=Σ_{t∈F}χ(t)e(t). For χ≠χ₀: |g(χ)|²=q.
*Proof.* g·ḡ=Σ_{s,t≠0}χ(s/t)e(s−t)=Σ_{u≠0}χ(u)Σ_{t≠0}e(t(u−1))=Σ_uχ(u)(q·1_{u=1}−1)=q. ∎
**(2) Jacobi sums.** J(χ,ψ)=Σ_{u+v=1}χ(u)ψ(v). Then J(χ₀,χ₀)=q; J(χ₀,ψ)=J(χ,χ₀)=0 for χ,ψ≠χ₀;
J(χ,χ^{-1})=−χ(−1) for χ≠χ₀; and if χ,ψ,χψ≠χ₀: J(χ,ψ)=g(χ)g(ψ)/g(χψ), so |J|=√q.
*Proof.* The first two are orthogonality. Third: u↦u/(1−u) maps F∖{0,1} onto F∖{0,−1}, so
J=Σ_{c≠0,−1}χ(c)=−χ(−1). Fourth: g(χ)g(ψ)=Σ_wΣ_{s+t=w}χ(s)ψ(t)e(w); w=0 gives ψ(−1)Σ_sχψ(s)=0; for w≠0
put s=wu, t=wv: χψ(w)e(w)J(χ,ψ). ∎
**(3) Counting.** For a|q−1: #{x: x^a=u}=Σ_{χ^a=χ₀}χ(u) (F^× cyclic). So over F
 N₁=Σ_{u+v=1}Σ_{χ^a=1}χ(u)Σ_{ψ^b=1}ψ(v)=Σ_{χ,ψ}J(χ,ψ)=q−Σ_{χ≠χ₀, χ^a=χ^b=1}χ(−1)+Σ′J(χ,ψ),
Σ′ over the (a−1)(b−1)−(d−1) pairs with χ,ψ,χψ nontrivial.
**(4) Hasse–Davenport.** For χ≠χ₀ let g_k(χ) be the Gauss sum over F_{q^k} of χ∘Norm with e∘Trace. Then
 −g_k(χ)=(−g(χ))^k.
*Proof.* For monic f=x^n−c₁x^{n−1}+…+(−1)^nc_n∈F[x] put λ(f)=χ(c_n)e(c₁), λ(1)=1; λ(fh)=λ(f)λ(h). Unique
factorisation gives Σ_fλ(f)t^{deg f}=Π_P(1−λ(P)t^{deg P})^{-1} (P monic irreducible). The left side is
1+g(χ)t: degree 1 gives Σ_cχ(c)e(c); for degree n≥2 each (c₁,c_n) occurs q^{n−2} times and
Σ_{c₁}e(c₁)=0. Taking t·d/dt log: Σ_PΣ_{m≥1}deg P·λ(P)^mt^{m deg P}=g t/(1+g t), so
 Σ_{deg P|k}deg P·λ(P)^{k/deg P}=(−1)^{k−1}g^k.
If α∈F_{q^k} has minimal polynomial P of degree r|k, then Norm(α)=c_n(P)^{k/r}, Trace(α)=(k/r)c₁(P), so
χ(Norm α)e(Trace α)=λ(P)^{k/r}, and P has r roots: g_k(χ)=Σ_{r|k}Σ_{deg P=r}r·λ(P)^{k/r}=(−1)^{k−1}g(χ)^k. ∎
**(5) Extension fields.** The characters of F_{q^k}^× of order dividing a are exactly the χ∘Norm with χ^a=χ₀
(Norm is onto; there are a of them). By (2) and (4), for a generic pair
 J_k(χ∘N,ψ∘N)=g_k(χ)g_k(ψ)/g_k(χψ)=−(−J(χ,ψ))^k, and (χ∘N)(−1)=χ(−1)^k.
Insert in (3) over F_{q^k}: N_k=q^k−Σ_jχ_j(−1)^k−Σ′(−J(χ,ψ))^k. ∎

## Numerical check (brute-force counts over F_p and F_{p²} against the formula)
| curve | field | N₁ | N₂ | 2g |
|---|---|---|---|---|
| x²+y³=1 | F₇ | 11 | 47 | 2 |
| x²+y³=1 | F₁₃ | 11 | 191 | 2 |
| x⁴+y⁴=1 | F₁₃ | 8 | 136 | 6 |
| x⁵+y³=1 | F₃₁ | 38 | 848 | 8 |
| x⁵+y⁵=1 | F₃₁ | 60 | 960 | 12 |
| x⁴+y⁶=1 | F₃₇ | 34 | 1474 | 14 |
All agree exactly with the formula, and ||J_i|−√p|<10⁻¹³.

## What this does and does not give
* It is a complete proof of the Riemann hypothesis for these curves, by an explicit "spectrum": the
 numbers −J_i are the eigenvalues of Frobenius. The proof that |J_i|=√q is the two-line identity (1).
* It does not prove Hasse–Weil for general curves; there the eigenvalues are not explicit and one
 needs the positivity argument sketched in F1 (cited).
* No analogue of (1) is known for ζ.
