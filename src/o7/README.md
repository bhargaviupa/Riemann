# O7 scripts

Experiment O7 (`docs/O7-euler-products-along-series.md`): partial Euler products evaluated at exponents taken
from a series converging to 1/2. Every script imports the shared harness `src/series_euler.py` and writes its
output next to itself (ignored by git; snapshots of the reports are in `docs/O7/`). Run from the script's folder:
`cd src/o7/<part> && python3 run.py`.

| folder | part | report | runtime |
|---|---|---|---|
| `monotone` | real s_N, monotone series (O7.2) | `docs/O7/monotone.md` | ~10 s |
| `oscillating` | real s_N, oscillating series, adversarial s (O7.2) | `docs/O7/oscillating.md` | ~1 min |
| `complex` | s_N + it, minima vs zeta zeros, truncated brackets (O7.3) | `docs/O7/complex.md` | ~4 min |
| `minloc` | minimum near gamma_1 up to 10^5 primes, raw and pole-corrected (O7.3) | `docs/O7/minimum-near-gamma1.txt` | ~2 min |
| `search` | series families searched for small min_t abs P_N (O7.4) | `docs/O7/series-search.txt` | ~1 min |
| `catalogue` | modified products that do vanish (O7.5) | `docs/O7/catalogue.md` | ~2 min |
| `symmetrised` | P_N(s) + chi(s) P_N(conj s) along the series (O7.5) | `docs/O7/symmetrised.md` | ~4 min |
| `gonek_series` | zero-tracking series from Gonek's smoothed model (O7.5) | `docs/O7/gonek-series.md` | ~3 min |
| `powers` | one prime-power term added per step, series starting from zero (O7.8) | `docs/O7/one-term-per-step.txt` | ~2 s |
| `powers` (`alternating.py`) | the same products along alternating series started from zero (O7.8b) | `docs/O7/one-term-per-step-alternating.txt` | ~7 s |
| `powers` (`shifted.py`) | brackets moved to 1/2: 1 + p^(1/2-s) + ... (O7.8c) | `docs/O7/one-term-per-step-shifted.txt` | ~7 s |
| `from_above` | series converging to 1/2 from above, in all four settings (O7.9) | `docs/O7/from-above.txt` | ~20 s |
| `oscillate` | series oscillating around 1/2 from both sides, in all four settings (O7.10) | `docs/O7/oscillate.txt` | ~30 s |
