# PC-15502 work log (Dec 31, 2026)

1. Wrote tjcyl.py (TeNPy DMRG for the t-t'-J model on tilted cylinders, circumference W·(1,−1), so every pitch q = (θ,θ) fits) and ed.py (independent ED on the same cylinder). Agreement to 1e-8 on 12 sites.
2. Wrote ed_torus.py (matrix-free Lanczos on 2D tori, total spin and S(q) averaged over the degenerate ground manifold). Checked the Heisenberg limits.
3. Infinite U: 12-site (δ = 1/12) and 18-site (δ = 1/18) tori, W = 3 L = 8 and W = 2 L = 12/24 cylinders. All show ferromagnet → intermediate pitch → 120°-like.
4. Discarded a 16-site 2-hole torus (S = 0 at U = ∞, t' = 0: no Nagaoka state).
5. W = 3 at finite U did not converge (energy still moving by ≥ 1e-2 at χ = 700); dropped beyond the U = ∞ points.
6. Calibrated the W = 2 cylinder at t' = 0.8 and 1: its 120°-like pitch is 0.58–0.64π, not 2π/3.
7. Finite-U scans: W = 2 L = 12 at U = 200, 100, 50, 20 (χ up to 600); L = 24 length checks; 18-site torus at U = 1000, 400, 200, 100; 12-site fine grid at U = 1000 … 20.
8. Fitted the 12-site window centre against J: t'_c = 0.297 − 3.31 J, max residual 0.010.
9. Assembled tables (make_tables.py) and ran verify.sh (exit 0).
