# E3. The de Bruijn–Newman constant (E.dbn)

Status: **PARTIAL** — definitions and dynamics derived and tested here; the main theorems are cited.

Ξ_τ(x)=2∫_0^∞e^{τu²}Φ(u)cos(xu)du, Φ as in file H2 (so Ξ_0=Ξ). Polymath normalisation:
H_t(z)=Ξ_{t/4}(z/2)/8.

## Derived here
* **Backward heat equation**: ∂_τΞ_τ=−∂_x²Ξ_τ (differentiate under the integral).
* **Zero dynamics**: at a simple zero, ẋ_j=Ξ''/Ξ'(x_j)=2Σ'_{k≠j}1/(x_j−x_k) (Hadamard product in x,
  symmetric summation). For the j-th positive zero: ẋ_j=1/x_j+4x_jΣ_{k≠j}1/(x_j²−x_k²).
  Zeros *repel* as τ increases and attract as τ decreases.
* **Test** (`src/debruijn_newman.py`): finite-difference velocities of the first three zeros at τ=0
  are −1.15926, −1.50999, −1.17167; the repulsion law with our 1000 zeros (+tail) gives
  −1.15928, −1.51001, −1.17169.

## Cited theorems (constants checked against sources, see SOURCES.md)
* de Bruijn (1950): if Ξ_τ has only real zeros then so does Ξ_τ' for τ'>τ; real-rooted for t_PM≥½.
* Newman (1976): there is Λ with real-rootedness ⇔ t≥Λ; conjectured Λ≥0 ("RH, if true, is barely true").
* **RH ⇔ Λ≤0.** Rodgers–Tao (2018): Λ≥0. Polymath 15 (2019): Λ≤0.22; Platt–Trudgian (2021): Λ≤0.2.
  So RH ⇔ Λ=0.

## Why it matters for the programme
The flow is the Dyson-Brownian-motion-like deterministic dynamics of the zeros. RH says the zeros
at τ=0 are *already* real, but any backward evolution, however small, pushes some pair together
into the complex plane (Rodgers–Tao). So no proof of RH can be "robust" under this deformation: an
argument that would also apply to Ξ_τ for small τ<0 must fail. This is a useful filter for
proposed proof strategies (including operator constructions).
