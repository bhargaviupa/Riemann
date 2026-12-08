# Plan: the full view, 1859 → now (with the quantum side)

Deliverable = one navigable document (generated from `claims.json` + `timeline.json`): for every
breakthrough, the statement, the dependency chain, the worked proof, a numerical check, and
"what was left open". Built chronologically and by dependency.

## Status (what exists now)
Level 0 (8 files) ✓; Riemann 1859: files 01–04 ✓ (continuation, Hadamard product, Re s=1, N(T)).
Each is machine-linked in `docs/claims.json` and numerically checked (`src/*_checks.py`).

## Remaining build order
05 explicit formula (needs ζ'/ζ partial fractions + symmetric truncation: closes R10) →
06 PNT (two routes: via 03+05, and Newman's short proof) → 07 Riemann–Siegel →
H.zfree → Hardy Z & 1914 → Hardy–Littlewood 1921 → Selberg 1942 → Levinson/Conrey →
Equivalences (Mertens, Robin, Li, Weil positivity, de Bruijn–Newman) →
Spectral side: Selberg trace formula, function-field RH (Weil/Deligne, outline with the
Frobenius-eigenvalue mechanism), Montgomery pair correlation, GUE comparison with *our own*
computed zeros, Gutzwiller, Berry–Keating xp, Connes, Keating–Snaith moments.

## Quantum / spectral thread (how it ties to the proofs)
* Hilbert–Pólya: RH ⇔ zeros γ_n are real ⇔ a self-adjoint H with spec={γ_n} would suffice.
  Our Hadamard product (02) already says ξ(½+it)=ξ(½)∏(1−t²/α²): "det(1−H^{-2}t²)"-shaped.
* N(T) (04) is the Weyl law of that spectrum: smooth part (T/2π)log(T/2π)−T/2π+7/8 and
  fluctuation S(T) — the exact analogue of a counting function plus Gutzwiller oscillations
  (the explicit formula 05, read backwards, is a trace formula with primes as periodic orbits,
  log p as orbit lengths).
* Function fields: the analogue of RH is a theorem and the zeros *are* Frobenius eigenvalues.
  The missing object over Q is the "arithmetic site"/Frobenius flow.
* Montgomery–Dyson–Odlyzko: pair correlation of zeros = GUE (time-reversal-broken quantum chaos).
  We can test this on zeros we compute, and test the Berry–Keating prediction for S(T) variance.

## Gaps/directions worth exploring (research directions, not claims)
1. **Weil positivity** (RH ⇔ a quadratic form from the explicit formula is ≥0): we can compute
   its leading eigenvalues from our zeros/primes and see how tightly RH is encoded.
2. **Li coefficients λ_n**: compute from zeros and from the Taylor data of ξ; check positivity
   and growth (λ_n ~ (n/2)log n + … iff RH).
3. **Explicit-formula error control**: a clean, fully explicit statement of the symmetric-truncation
   remainder (R10) is a mildly open bookkeeping gap; worth stating with explicit constants.
4. **Sign/size of S(T)**: moments of S(T) vs random-matrix predictions (Selberg CLT for log ζ).
5. **de Bruijn–Newman flow**: Λ≥0 is a theorem (Rodgers–Tao); RH ⇔ Λ≤0. Numerically evolve ξ_t.
6. **Spectral model tests**: build finite-dimensional xp-type regularizations with N(T)-matching
   spectra; measure how far their spacings are from GUE and from the true zeros.
Expectation set honestly: these are exploratory; RH remains open.
