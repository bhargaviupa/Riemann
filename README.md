# Riemann: a consistent, gap-annotated development of the zeta function theory

Goal: rebuild the theory starting from Riemann's 1859 memoir
*Über die Anzahl der Primzahlen unter einer gegebenen Grösse*, filling every
gap with a self-contained proof, and then see what can be extended.

Honest status: a proof of the Riemann Hypothesis (RH) was **announced on 20 November 2026** (Alpöge with Claude) and is reported as formally verified in Lean. Nothing in this repository proves RH, contributed to that proof, or has checked it; see `docs/P1-alpoge-claude-proof.md`.

Formal verification: file 01 and the first half of file 02 have a Lean counterpart (`lean/`, status in `docs/LEAN.md`); `docs/LEAN-MAP.md` lists which write-ups are already formalised in other public libraries and which are not. Everything else is unverified prose and numerical checks.
Every statement carries a status tag (see `docs/00-registry.md`):

| tag | meaning |
|-----|---------|
| `PROVED-R`  | proved in Riemann's paper itself |
| `GAP-CLOSED`| stated by Riemann without proof; proved later (cite) and re-derived here |
| `GAP-OURS`  | gap we still have to write a proof for |
| `OPEN`      | unresolved in the literature |

Layout: `docs/` proofs and registry, `src/riemann_checks.py` numerical checks,
`tests/` pytest wrappers. Run `python3 src/riemann_checks.py`.

## From-scratch rule and dependency graph
`docs/claims.json` is the single source of truth: every theorem lists the earlier
results it uses. `python3 src/claims_graph.py` rejects cycles/dangling deps, prints a
build order and regenerates `docs/GRAPH.md`. A node may be `CITED` (standard theorem
used but not yet re-derived) only until its Level-0 foundation is written; the script
prints this "debt list". Levels: 0 foundations, 1 Riemann's memoir, 2 Hardy-Littlewood
and successors (critical-line results, zero-free regions), 3 RH equivalences/extensions.

## History
`docs/timeline.json` (rendered to `docs/TIMELINE.md`) lists the papers and breakthroughs
chronologically and links each to the claim nodes it feeds. Each proof file will open with a
"Historical context" note from this timeline. Dates are from memory until checked (conf flag).
Level 0 (done): baseline, Abel/E–M, Euler, Poisson, Γ, Mellin/Perron, Phragmén–Lindelöf,
Jensen/Borel–Carathéodory, Hadamard — `src/level0_checks.py` checks them numerically.
