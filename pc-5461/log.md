# Work log (Dec 31, 2026, CST)

- 11:50 Read PC-5461, the accepted #7427 (early-time expansion; fixed-α long-time limit, lifetime and unbinding left open) and arXiv:2507.16042 (single hole; J = 5t, 8t; authors expect pairing to survive weak exchange).
- 12:10 Wrote ladder.py (squeezed basis, matrix-free, Chebyshev, typicality). verify_dense.py: agrees with an independent full-basis exact evolution to 1.8e-14.
- 12:30 verify_early.py: exact trace on L = 7 reproduces C0 = J²(1+2α²)s⁶/48 (−0.5% at s = 0.05, error ∝ s²).
- 13:10 J = 2t on L = 8 is box-dominated (edge weight ≈ 0.45); moved to J = 5t (paper's value).
- 13:35 ising_large.py: exact α = 0 dynamics per spin configuration on long ladders; agrees with ladder.py at L = 6. L = 12–40: persistent excess.
- 13:50–15:30 α and J scans on L = 6, 7, 8. Single-exponential fits drift with L, so we switched to the model-free t½. Late-time remainders: concentrated on the start and mirror rungs, shrinking with L for α > 0 and not at α = 0. α = 1 (SU(2) point) shows an enhanced remainder.
- 15:30 Unfinished: an L = 8, α = 0.1 run (more than an hour on the loaded machine), stopped. Data for α ≥ 2 on L = 6 are kept but not interpreted (the remainder grows late).
