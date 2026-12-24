# O6. A self-adjoint matrix from Gonek's model, and the condition for it to exist

**Status.** EXPLORATORY numerical experiment with a heuristic explanation. Nothing here is proved,
and nothing bears on ζ itself. Code: `src/gonek_operator.py`. Background: file O5.

## O6.1 What "building the system" means here

Zeros of Gonek's model on the line are the solutions of h(t) ≡ π/2 (mod π), where
h(t) = F_X(t)/2 = θ(t) − f_X(t) is a smooth phase (θ from the Gamma factor) minus a sum over prime
powers (O5.2). Call these the *a-levels*. The companion condition h(t) ≡ 0 (mod π) gives the
*b-levels*.

A list of real numbers is always the spectrum of some diagonal matrix, so "a self-adjoint operator
with these eigenvalues" is empty unless the operator has structure. The structure asked for here is
the standard one for a phase condition (de Branges' theory, or a particle on a loop with two
different boundary conditions): **the a-levels and b-levels are the spectra of two self-adjoint
operators that differ by a rank-one term.** Concretely, in a window with levels
b₁ < a₁ < b₂ < … < b_N < a_N,

  H = diag(b₁,…,b_N) + v vᵀ,  v_k² = ∏_j (a_j − b_k) / ∏_{j≠k} (b_j − b_k),

has eigenvalues exactly a₁,…,a_N. The v_k² are all positive **if and only if the two sets
interlace**, and they interlace whenever the phase h is increasing. If h decreases somewhere, extra
levels appear in pairs, interlacing fails, and no such real symmetric matrix exists.

So the question becomes: **is the phase of the model increasing?**

## O6.2 Result: with Gonek's weights, no; with Fejér weights, yes

Window 100 ≤ t ≤ 160 (29 zeros of ζ). "min h′" is the smallest value of the derivative of the phase
on a grid of step 0.004.

| weights | X | a-levels | b-levels | min h′ | interlace | matrix H |
|---|---|---|---|---|---|---|
| Gonek | 2 | 29 | 29 | +0.673 | yes | exists; eigenvalues match to 10⁻¹³ |
| Gonek | 10 | 29 | 63 | −1.079 | no | none |
| Gonek | 30 | 29 | 99 | −1.566 | no | none |
| Gonek | 100 | 29 | 117 | −2.114 | no | none |
| Gonek | 300 | 29 | 144 | −1.905 | no | none |
| Fejér | 2 | 29 | 29 | +1.049 | yes | exists |
| Fejér | 10 | 29 | 29 | +0.064 | yes | exists; all v_k² ≥ 0.048 |
| Fejér | 30 | 29 | 29 | +0.048 | yes | exists |
| Fejér | 100 | 29 | 29 | +0.042 | yes | exists |
| Fejér | 300 | 29 | 29 | +0.032 | yes | exists; eigenvalues match to 10⁻¹³ |

"Fejér weights" means replacing Gonek's Λ_X(n) by Λ(n)(1 − log n/log Y) for n ≤ Y = X².

* **Gonek's model.** The a-levels (his zeros) are fine: 29 of them, one per zero of ζ. But the
  phase is a smoothed staircase that wiggles on its flat parts, and the flat parts sit exactly at
  the b-levels, so the companion spectrum is polluted (63 to 144 levels in place of 29). This is
  the behaviour Gonek describes in his section 10 ("oscillations along the flat part of the
  steps"). His model has real zeros, but it is not the phase of a self-adjoint boundary problem.
* **Fejér model.** The phase is increasing throughout the window for every X tried, the two
  spectra interlace, and H exists with all couplings positive. Its eigenvalues are within 0.087,
  0.045, 0.030, 0.018 of the zeros of ζ for X = 10, 30, 100, 300. It converges more slowly than
  Gonek's model (the price of the smoother weights), but it is a self-adjoint system at every stage.

## O6.3 Why (heuristic, assuming RH; not proved here)

Integrating −ζ′/ζ against the Fejér weight gives, on the line and up to terms that are small for
large t,

  Σ_{n≤Y} Λ(n)(1 − log n/log Y) cos(t log n)/√n = ½ log(t/2π) − Σ_γ K_Y(t − γ),
  K_Y(v) = (1 − cos(v log Y)) / (v² log Y) ≥ 0,

so h′(t) = Σ_γ K_Y(t − γ) + (small): a sum of non-negative bumps, one at each zero. The phase climbs
by π through each zero and is nearly flat, but never falling, in between. With Gonek's weights the
kernel is (cos(v log X) − cos(2v log X))/(v² log X), which changes sign; hence the wiggles.

If a zero were off the line, its bump would be replaced by a term of size Y^{β−½} with oscillating
sign, and for large Y the phase would have to decrease somewhere. So, heuristically,

  **the Fejér model is a self-adjoint system for every Y (at large height) exactly when RH holds.**

This is not a new criterion: it is Weil's positivity criterion (file O1) restricted to Fejér-type
test functions, read as monotonicity of a phase. What the experiment adds is the concrete object: a
real symmetric matrix, built from the Gamma phase and the primes up to Y, whose existence is the
positivity statement and whose eigenvalues approach the zeros.

## O6.4 What this is and is not

* It **is** a finite self-adjoint system built from primes, with real levels at every stage, with a
  structural reason for self-adjointness (a non-negative kernel), converging numerically to the
  zeros in the window tested.
* It is **not** a Hilbert–Pólya operator: the matrix is assembled from the levels in a window, the
  monotonicity is observed on a grid in one window (100–160) for X ≤ 300, and its explanation
  assumes RH. The limit Y → ∞ at fixed t is not controlled.
* Given any two interlacing lists, the formula for H produces a matrix; the content is in the
  interlacing, not in the formula.
* Not checked: other windows, larger X, whether Lagarias's and de Branges' work on Hilbert spaces of
  entire functions already contains this model (likely related; not looked up).
