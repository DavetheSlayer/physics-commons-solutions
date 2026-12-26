# RMPR 4.0.0-alpha.5 Research & Hostile Self-Audit Log — PC-90896

- **Runtime identity:** `rmpr4-alpha` version `4.0.0-alpha.5`, manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`, project directory `/workspace/yang-mills/rmpr4/pc90896`.
- **Target problem:** [PC-90896](https://github.com/OpenRSI-Foundation/physics-commons/issues/7742) — *Concavity of the null-slab modular Hamiltonian kernel in interacting $d$-dimensional CFTs ($d \ge 3$)*.
- **Honest scope:** Rigorous **Partial progress** (5 unconditional theorems + Exact Conditional Reduction Theorem). No unconditional proof or disproof of $G''(s) \le 0$ for all unitary twist-gap CFTs ($d \ge 3$) is claimed.

## 1. Primary Source Verification

Every cited primary source was directly opened and verified via `webFetch` before formulating any theorem or equation:

1. **Bousso, Casini, Fisher, Maldacena (2015)**, *Phys. Rev. D* **91**, 084030, `arXiv:1406.4545` — verified Sec. 3 (eqs. (14)–(30): boundary values, CPT symmetry, full modular Hamiltonian monotonicity $\hat{K}_V - \hat{K}_W \ge 0$, $|g'| \le 1$), Sec. 4 (eqs. (31)–(40): holographic $\mathrm{AdS}_{d+1}$ parametric kernel), and Sec. 6 (concavity conjecture).
2. **Fliss, Rolph (2026)**, `arXiv:2510.26247v2` (revised 16 Apr 2026) — verified Sec. 3.2 (eqs. (83)–(112): twist-defect OPE, $\mathcal{G}(s) = G(s) - s G'(s)$, vacuum strip entropy eq. (99), QNEI smearing weight $\mathcal{M}(v)$ eq. (110), and two-sided enclosure eq. (111)).
3. **Casini, Testé, Torroba (2017)**, `arXiv:1703.10656v4` — verified null-plane modular Hamiltonians and vacuum Markov property for semi-infinite null cuts.
4. **Balakrishnan, Faulkner, Khandker, Li (2019)**, `arXiv:1706.09432v2` — verified general QNEC proof context.
5. **Ceyhan, Faulkner (2019)**, `arXiv:1812.04683v2` — verified relative modular flow / ANEC-to-QNEC context.
6. **Hofman, Maldacena (2008)**, `arXiv:0803.1467` — verified conformal collider energy one-point function parametrization $(t_2, t_4)$.
7. **Buchel, Myers (2009)**, `arXiv:0906.2922v3` & **Buchel, Escobedo, Myers, Paulos, Sinha (2009)**, `arXiv:0911.4257` — verified exact $d \ge 4$ tensor, vector, and scalar conformal-collider positivity inequalities (eqs. (40)–(42) of `arXiv:0911.4257`).

## 2. Key Hostile Self-Audit Catches & Refinements

Following `rmpr4-alpha` hostile verification discipline, every candidate claim was tested against exact rational witnesses and adversarial negative controls:

1. **Catch 1 — Fliss–Rolph Eq. (111) Does *Not* Require Concavity!**
   - *Initial heuristic:* We initially expected the Fliss–Rolph two-sided QNEI enclosure $g(v) \le \mathcal{M}_G(v) \le g(\zeta^{-1}(v))$ (eq. (111) of `arXiv:2510.26247v2`) to be equivalent to concavity $G'' \le 0$.
   - *Hostile audit finding:* Testing on the non-concave degree-4 obstruction $G_{\mathrm{ob}}(s) = s(1-s) - \frac{5}{2}s^2(1-s)^2$ ($G''_{\mathrm{ob}}(\frac{1}{2}) = +\frac{1}{2} > 0$) revealed that $0 \le \mathcal{G}_{\mathrm{ob}}(s) \le 1$ everywhere on $[0, 1]$, so eq. (111) STILL holds for $G_{\mathrm{ob}}$!
   - *Resolution & upgrade:* Proved **unconditionally** in Theorem 1(2)–(3) that **(A1)–(A4)** already force $0 \le \mathcal{G}(s) \le \frac{G(s)}{1-s} \le 1$, which proves Fliss–Rolph eq. (111) directly from the first line of eq. (110) *without* integrating by parts and *without* assuming $G'' \le 0$! Recorded as positive certificate `P04` and negative control `N11`.

2. **Catch 2 — Exact Sign of the Overlapping-Slab Mixed-Derivative Identity (Supermodularity vs Submodularity):**
   - *Initial heuristic:* We initially wrote $\Phi_G = -\int_a^b \int_c^d \partial_{a'}\partial_{d'} f$ with a minus sign, expecting submodularity $\Phi_G \ge 0$ for concave $G$.
   - *Hostile audit finding:* Exact rational evaluation in `P05` on $G_{\mathrm{free}}(s) = s(1-s)$ at $(a,b,c,d; x) = (0, \frac{1}{4}, \frac{3}{4}, 1; \frac{1}{2})$ immediately gave $\Phi_{\mathrm{free}} = \frac{1}{6} + \frac{1}{6} - \frac{1}{8} - \frac{1}{4} = -\frac{1}{24} < 0$!
   - *Resolution & upgrade:* Checked the exact fundamental theorem of calculus sign: $\int_a^b da' \int_c^d dd'\, \partial_{a'}\partial_{d'} f = [f(b,d) - f(b,c)] - [f(a,d) - f(a,c)] = +\Phi_G$. Hence concavity $G'' \le 0$ is strictly equivalent to **global supermodularity** $\Delta K_{A\cap B} + \Delta K_{A\cup B} \ge \Delta K_A + \Delta K_B$ (matching the exterior sign on $(a, b) \cup (c, d)$ as well!). Recorded in `P05` and negative control `N07`.

3. **Catch 3 — Sharp Endpoint Check in Negative Control `N02`:**
   - For $\alpha = \frac{3}{2} > 1$, $\mathcal{G}_{3/2}(s)$ is negative near $s = 0$ (where $(1-s)(3s-1) \to -1$) but already positive at $s = \frac{1}{10}$. Tightened the adversarial witness to $s = \frac{1}{20}$, where $\mathcal{G}_{3/2}(\frac{1}{20}) = -\frac{169}{320000} < 0$.

4. **Catch 4 — Pure-Rational Certification of Holographic Enclosures (Zero Floats):**
   - Instead of relying on floating-point `math.gamma` or numerical quadrature for Theorem 4, we derived the exact rational telescoping tail bracket $\frac{1}{p} R_N \le \sum_{n \ge N} \frac{c_n}{np+1} \le \frac{N+1}{Np+1} R_N$ using $I(1) = 2$, certifying disjoint strictly-increasing $\mathbb{Q}$ intervals for $G_d(\frac{1}{2})$ at $d = 3, 4, 5, 6$ inside $(\frac{1}{4}, \frac{113}{355}) \subset (\frac{1}{4}, \frac{1}{\pi})$ with zero floating-point arithmetic.

## 3. Verification Receipt

- Command: `python3 -I -B /workspace/yang-mills/rmpr4/pc90896/verify_certificate.py`
- Outcome: `18/18` positive certificates PASSED, `12/12` adversarial negative controls PASSED in `38.331 ms` (zero floating-point checks).
- Guard check: `python3 -I -B -O /workspace/yang-mills/rmpr4/pc90896/verify_certificate.py` exits with status `2` as required.
