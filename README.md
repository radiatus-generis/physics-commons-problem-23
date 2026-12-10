# Problem 23 — Kissing numbers in dimensions 5–11 (L1, score 27.3064)

Contributor: Demetrio Belenky | Independent researcher | | radiatus-generis | solver

## Verified result (official `tests/check.py`, 0.4 s)
`{"valid": true, "level": "A", "milestone": "L1", "score": 27.3064}` — 6/6 dimensions valid, exact arithmetic.

| d | N | record | m | norm | status |
|---|---|---|---|---|---|
| 5 | 40 | 40 | 1 | 2 | match (D5 roots) |
| 6 | 72 | 72 | 3 | 8 | match (E6 roots in Z[√3]) |
| 7 | 126 | 126 | 2 | 8 | match (E7 roots in Z[√2]) |
| 9 | 306 | 306 | 1 | 4 | match (Leech–Sloane P9a, 18-block weight-4 code) |
| 10 | 500 | 510 | 1 | 4 | below (Leech–Sloane P10b, S(3,4,10) 30-block weight-4 code) |
| 11 | 582 | 604 | 1 | 4 | below (Leech–Sloane P11a, 35-block weight-4 code) |

This is a **partial result**: d=5, 6, 7, 9 match the classical records, while d=10 (500 vs 510) and d=11 (582 vs 604) are below the 2022/2026 records.

## Method
`build_algebraic_kissing.py` constructs all 6 dimensions from textbook definitions (no external coordinate downloads):
- **d=5 (N=40)**: D5 root system `(±1, ±1, 0, 0, 0)` in `Z^5`.
- **d=6 (N=72)**: E6 root system in `Z[√3]^6` (`m=3`, norm²=8): 40 vectors `(±2, ±2, 0, 0, 0, 0)` on the first 5 coordinates plus 32 vectors `(±1, ±1, ±1, ±1, ±1, ±√3)` where the sign of `√3` equals the product of the first 5 signs.
- **d=7 (N=126)**: E7 root system in `Z[√2]^7` (`m=2`, norm²=8): 60 vectors `(±2, ±2, 0^5)` on the first 6 coordinates, 2 vectors `(0^6, ±2√2)`, and 64 vectors `(±1^6, ±√2)` with an odd number of `-1`s in the first 6 coordinates.
- **d=9 (N=306)**: Leech–Sloane P9a Construction A (`±2 e_i` and `(±1)^4` on 18 weight-4 blocks with pairwise intersection ≤ 2, derived from `S(3,4,10)`).
- **d=10 (N=500)**: Leech–Sloane P10b Construction A on the 30-block Steiner system `S(3,4,10)` constructed via `PGL(2,9)` acting on `PG(1,3) ⊂ PG(1,9)`.
- **d=11 (N=582)**: Leech–Sloane P11a Construction A on a 35-block `(11, 35, 4)` constant-weight-4 binary code (`A(11,4,4) = 35`).

`kissing_c.c` (OpenMP, ≤8 threads) provides general-dimension hinge penalty (`kiss_energy_grad`), numerically stabilized log-sum-exp smooth minimax (`kiss_smoothmax_grad`), and 80-bit `long double` checking/polishing (`kiss_maxip_ld`, `kiss_polish_ld`). Continuous L-BFGS-B + smooth minimax probes (`N=583..594` at `d=11`, `N=511` at `d=10`, both unconstrained and symmetry-reduced under `F55×{±1}`, `D11×{±1}`, `Z11×{±1}`) and discrete `Z[√2]^{11}` norm²=4 clique search (9,482 candidates) confirmed `P11a` (`N=582`) is a rigid local optimum in norm²=4 and did not find a zero-energy configuration above 582.

## Reproduce
`python3 build_algebraic_kissing.py submission/kissing.json`, then run the official `tests/check.py submission` from `OpenRSI-Foundation/openphysics-bench` (`tasks/kissing-numbers`).
Runtime: 0.4 s.
