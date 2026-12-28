# Results Summary — PC-91240 (3-to-1 Qutrit QRAC)

## Comparison Against Prior Literature

| Setting | Bound | Method | Source |
| :--- | :---: | :--- | :--- |
| **General POVMs** (unconditional) | $p \le 0.71823376$ | Analytic: $(1 + 2/\sqrt{3})/3$ | FMT (2025), Corollary 1 |
| **General POVMs** (unconditional) | **$p \le \frac{629160673}{900000000} \approx 0.69906741$** | **Exact rational degree-3 homogeneous simplex SOS** | **Theorem 1 (this work)** |
| **Projective** (rank-1) | $p \le 0.69888279$ | Hypothetical UTP ceiling $L_0/3$ ($L_0^3 - 3L_0^2 + 2L_0 - 2/9 = 0$) | FMT (2025), Table 1 Levels $1+\rho M, 2, 2+MMM$ |
| **Projective** (rank-1) | $p \le 0.69853$ | Numerical QDimSum SDP (Level $2+MMM+\rho MM$) | FMT (2025), Table 1 best |
| **Projective** (rank-1) | **$p \le \frac{56577444049273}{81000000000000} \approx 0.69848696$** | **Exact rational Level-4 $F \ge \frac{769}{500}$ + Zero-Sum + deg-6 SOS** | **Theorems 2 & 3 (this work)** |
| **Projective type $(2,1,0)$** | **$p \le \frac{156002191}{225000000} \approx 0.69334307 < p_{\mathrm{MUB}}$** | **Exact rational defect from Theorem 1** | **Theorem 4 (this work)** |
| **Projective type $(3,0,0)$** | **$p \le \frac{4+\sqrt{3}}{9} < \frac{287}{450} \approx 0.63777778 < p_{\mathrm{MUB}}$** | **Exact reduction to 2-to-1 qutrit QRAC** | **Theorem 4 (this work)** |
| **MUB Lower Bound** | $p_{\mathrm{MUB}} = \frac{4+2r}{9} \approx 0.69714623$ | Weyl-Heisenberg MUBs over $\mathbb{Q}(\omega)$ ($3r^3 - 3r - 1 = 0$) | FMT (2025) & Theorem 5 (this work) |

## Exact Verification Status

- Standalone pure-Python standard-library verifier: `verify_certificate.py` (zero external dependencies, zero floats, pure `int`/`Fraction` arithmetic).
- Executed cleanly under `python3 -I -B verify_certificate.py > check_output.txt` (CPU time ~4 seconds).
- Verified fail-closed under `python3 -I -B -O verify_certificate.py` (exit code `2`).
- All 4 adversarial negative controls rejected as expected.

## What Remains Open

1. Closing the remaining projective gap between our exact rational bound $0.69848696$ and $p_{\mathrm{MUB}} \approx 0.69714623$ (for example, proving $F(P, Q, R) \ge 2$ globally — where Level 5 numerics hit $2.0000$ and the exact MUB Hessian of $F$ has eigenvalues $[0^8, 16^6, 32^2, 48^2]$ — together with higher-order cyclic-phase constraints).
2. Ruling out the single remaining non-projective extremal POVM rank type $(2,1,1)$ ($1 \oplus$ rank-1 qubit POVM) below $p_{\mathrm{MUB}}$ to reduce the full general-POVM problem to rank-1 projective measurements.
