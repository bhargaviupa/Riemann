# Gap registry for Riemann (1859)

Numbering follows the order of the memoir. "Ed." = Edwards, *Riemann's Zeta Function*.

| ID | Claim in the paper | Status | Who / where | Our file |
|----|--------------------|--------|-------------|----------|
| R1 | Euler product ζ(s)=∏(1-p^-s)^-1, Re s>1 | PROVED-R (classical) | Euler | 01 |
| R2 | Meromorphic continuation of ζ, only pole s=1; functional equation | PROVED-R | Riemann (theta + Mellin) | 01 |
| R3 | ξ(s)=½s(s-1)π^{-s/2}Γ(s/2)ζ(s) is entire, ξ(s)=ξ(1-s) | PROVED-R | Riemann | 01 |
| R4 | No zeros on Re s=1 (so nontrivial zeros are in 0<β<1) | GAP-CLOSED | Hadamard, de la Vallée Poussin 1896 | 03 (todo) |
| R5 | ξ has Hadamard product ξ(s)=ξ(0)∏(1-s/ρ) (Riemann: "very probably") | GAP-CLOSED | Hadamard 1893 (order 1 growth) | 02 (done; cites Hadamard factorization thm) |
| R6 | N(T)=(T/2π)log(T/2π)-T/2π+O(log T) ("approximately") | GAP-CLOSED | von Mangoldt 1905 | 04 (todo) |
| R7 | Explicit formula for J(x)=Σ π(x^{1/n})/n via zeros | GAP-CLOSED (Riemann's J formula) | von Mangoldt 1895 (ψ form), Landau | 05 (todo) |
| R8 | π(x) = Σ μ(n)/n J(x^{1/n}) and Li(x) main term | PROVED-R modulo R7 | Riemann | 05 (todo) |
| R9 | Prime number theorem π(x)~x/log x | Not claimed by Riemann; follows from R4 | Hadamard, dlVP 1896 | 06 (todo) |
| R10| Series over zeros converges (order of summation, pairing ρ,1-ρ) | GAP-OURS (need careful statement) | von Mangoldt: symmetric truncation | 02 (seed), 05 |
| R11| All nontrivial zeros have Re ρ = 1/2 | **ANNOUNCED** (RH) | Riemann: "very probable". Proof announced 20 Nov 2026 (Alpöge with Claude), reported verified in Lean; not proved or checked here | P1 |
| R12| Riemann–Siegel asymptotic formula for Z(t) | From Nachlass, not in memoir | Siegel 1932 | 07 (todo) |
| R13| Numerical: first zeros on the line | verification only | Riemann (Nachlass), Gram, etc. | src |

Order of work: 01 ✓ → 02 ✓ → 03 (zero-free on Re s=1) → 04 (N(T)) → 05 (explicit formula) → 06 (PNT) → 07, then extensions.
