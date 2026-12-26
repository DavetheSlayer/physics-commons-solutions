# Research and Verification Log: `PC-90861` ($\nu = 1$ Quantum Hall Bilayer Interlayer Coherence)

## 1. RMPR Startup Receipt
- **Skill / Runtime:** `rmpr4-alpha`, verified executing version `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Project path:** `/workspace/yang-mills/rmpr4/pc90861` (`project_id: 2233cd24-58d3-416b-a98d-cad331774ddd`).
- **Source policy:** `literature_enabled` (`STANDING_OWNER_DEFAULTS`); TheoremSearch standing policy active; learned bank untouched.
- **Target statement:** Physics Commons `PC-90861` (issue `#7205`) on the square-torus LLL bilayer Hamiltonian $H_N(d)$ at total filling $\nu_T = 1/2 + 1/2$.

## 2. Primary Literature Inspection
Opened and inspected arXiv primary records (all returning HTTP 200) for:
- `arXiv:cond-mat/9407031` (Moon--Mori--Yang--Girvin--MacDonald--Zheng--Yoshioka--Zhang, 1995)
- `arXiv:cond-mat/9601112` (Bonesteel--McDonald--Nayak, 1996)
- `arXiv:cond-mat/0601625` (Shibata--Yoshioka, 2006)
- `arXiv:0804.1286` (Möller--Simon--Rezayi, 2008)
- `arXiv:1203.0426` (Doretto--Morais Smith--Caldeira, 2012)
- `arXiv:1609.08616` (Sodemann--Kimchi--Wang--Senthil, 2017)
- `arXiv:1703.08463` (Zhu--Fu--Sheng, 2017)
- `arXiv:1810.02809` (Zhang--Kimchi, 2018)
- `arXiv:2106.00690` (Wagner--Nguyen--Simon--Halperin, 2021)
- `arXiv:2306.03746` (Predin--Milovanović, 2023)
- `arXiv:2309.08329` (Lotrič--Simon, 2024)
- `arXiv:2310.04316` (Deng--Mendoza--Bonesteel, 2024)
- `arXiv:2610.22037` (Das Sarma--Chou, 2026)
- Plus Lieb (1989) *Phys. Rev. Lett.* **62**, 1201--1204 (spin-reflection positivity method re-derived in full for this model).

## 3. Exploratory Finite-Size Probes & Model Calibration
- Built exact diagonalization probes for $N = 2, 4, 6$ in `_scratch/` to cross-check every phase, sign, and normalization against the problem statement.
- **Exact 3-digit match with `PC-90861` benchmark table for $N = 6$:**
  - $d = 1.0$: computed `0.968675` vs. statement `0.969`
  - $d = 1.5$: computed `0.844796` vs. statement `0.845`
  - $d = 2.0$: computed `0.695548` vs. statement `0.696`
- Observed that for $N = 2$, $W_{2,d} = I_2/\sqrt{2}$ is exact for all $d > 0$, and for $N = 4$, $W_{4,d}$ commutes with $K_4$ to $2.8 \times 10^{-17}$ and has only two distinct eigenvalues (multiplicities $4$ and $2$), leading directly to the exact rational projector reduction onto $\mathrm{span}\{P_4, P_2\}$ and the exact $2 \times 2$ matrix $M_4(d)$ (matching full $36 \times 36$ ED to $\le 1.1 \times 10^{-16}$ in energy and $\le 4.4 \times 10^{-15}$ in $\langle X^\dagger X \rangle$).
- Discovered and proved the exact finite-torus LLL Pauli sum rule $\frac{1}{N}\sum'_{q_0} w_N(q_0; 0) A_{q_0}^\dagger A_{q_0} = \frac{N}{4} w_N(0; 0) I_D$, verified numerically to $1.1 \times 10^{-16}$ ($N=2$), $2.2 \times 10^{-16}$ ($N=4$), and $1.3 \times 10^{-15}$ ($N=6$), and proved algebraically via 2D Poisson summation and parity of the Gaussian factor.

## 4. Pure-Rational Certificate Verification
- Implemented `verify_certificate.py` using exact cyclotomic arithmetic over $\mathbb{Q}(\zeta_8) = \mathbb{Q}(i, \sqrt{2})$ with `fractions.Fraction` only (zero floats, zero `math` imports, `if not __debug__: sys.exit(2)` guard).
- First run passed all 15 positive checks (P1--P15) and caught an overly weak unitary choice in negative control N3 (`U2_swap` vs `U2_sigz` on $W = \sigma_z/\sqrt{2}$) plus a raw-docstring escape warning; fixed both.
- Final verification run:
  - `python3 -I -B verify_certificate.py > check_output.txt`: exit code `0`, `15/15` positive checks passed, `12/12` negative controls passed in `21927 ms`, ending with `ALL_CHECKS_PASSED`.
  - `python3 -O -I -B verify_certificate.py`: exit code `2`.
- Removed `_scratch/` and `__pycache__/` and checked all markdown deliverables for hygiene (zero literal tabs, zero guillemets, zero stripped LaTeX backslashes).
