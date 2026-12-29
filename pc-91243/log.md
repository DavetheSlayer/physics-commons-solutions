# PC-91243 Research & Audit Log

## 1. RMPR Runtime & Startup Receipt

- **Runtime:** RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Project workspace:** `/workspace/yang-mills/rmpr4/pc91243_work/` (initialized and activated via `activate.py`).
- **Deliverables directory:** `/workspace/yang-mills/rmpr4/pc91243/` (6 final files only).
- **Baseline inspected:** Pinned proposer repository `https://github.com/DelicateNorman/convex-coulomb-drop-tip/tree/1493f1277952d5e212ff244cc4e0d95d7a96266c` (`proof.md`, `README.md`, `angle.py`, `profiles.py`).
- **Literature verified:** Opened arXiv pages for Goldman-Ruffini (2017, `1709.04660`), Goldman-Novaga-Ruffini (2018, `1603.01240`), Prunier (2024, `2304.12157`), Lamboley-Prunier (2024, `2204.09317`), and verified Sperner (1973, Math. Z. 134, 317-328) and Rayleigh (1882, Phil. Mag. 14, 184-186).

## 2. Derivation & Hostile-Audit Chronology

### Stage 1: Non-Circular Solid-Angle Ceiling (Theorem 1)
- **Observation:** The problem statement allows arbitrary non-circular pointed tangent cones $C_x$, whereas the baseline only derived an explicit geometric bound for circular cones ($\theta \le \theta_*$) using `python-flint`.
- **Advance:** Applying Sperner's spherical symmetrization theorem (spherical Faber-Krahn inequality on $S^2$) to $\Lambda = S^2 \setminus C_x$ converts $\lambda_1(\Lambda) \le 3/4$ into the universal solid-angle ceiling $\Omega(C_x) \le \Omega_* = 2\pi(1 - \cos\theta_*)$, with equality if and only if $C_x$ is congruent to the circular Taylor cone.
- **Polyhedral exclusions:** Derived exact closed-form solid angles for rectangular pyramids ($4\arcsin(t_1 t_2 / \sqrt{(1+t_1^2)(1+t_2^2)})$) and regular $n$-gonal pyramids via Girard's spherical excess theorem ($2\pi - 2n\arcsin(\cos\alpha\sin(\pi/n))$), checking agreement at $n=4, \alpha=45^\circ$ ($2\pi/3$).
- **Pure-Python exact rational certification:** Replaced `python-flint` with pure-Python `fractions.Fraction` interval arithmetic (`verify_certificate.py`), sharpening $\theta_*$ from 11 digits to 20 digits.

### Stage 2: Sub-Taylor Tip Rigidity & Hostile Self-Audit (Theorem 2)
- **Initial idea:** Test outward convex-hull perturbations $K_h^+ = \operatorname{conv}(K \cup \{-he\})$ at a pointed tip $0 \in \partial K$ with $\lambda_1(\Lambda) = \sigma(\sigma+1) < 3/4$ ($0 < \sigma < 1/2$).
- **Audit Catch 1 (Axis choice):** A naive choice $e \in \operatorname{int}(C)$ may fail to lie in $\operatorname{int}(C^*)$ for wide non-circular cones. Resolved by **Lemma 2.1**: the circumcenter $e_c$ of the minimal enclosing geodesic cap of $C \cap S^2$ (which has radius $< \pi/2$ by pointedness) lies in $C \cap \operatorname{int}(C^*)$, so a small perturbation lies in $\operatorname{int}(C) \cap \operatorname{int}(C^*)$.
- **Audit Catch 2 (Hopf barrier Laplacian sign):** An initial candidate barrier $b_n(\omega) = c_0 (n \cdot \omega)$ on a supporting hemisphere $H_n \subset \Lambda$ has $-\Delta_{S^2}(n \cdot \omega) = 2(n \cdot \omega) > \lambda_1 (n \cdot \omega)$ (wrong sign for a subsolution). Replaced by the exact spherical harmonic barrier $b_n(\omega) = \frac{m_1}{\ln(1+\sqrt{2})} \ln\cot(\theta/2)$ on the annulus $H_n \setminus \overline{B_{\pi/4}(n)}$ (**Lemma 2.2**), giving the uniform linear lower bound $\phi(\omega) \ge c_0 \operatorname{dist}_{S^2}(\omega, \partial\Lambda)$ with zero smoothness assumptions on $C$.
- **Audit Catch 3 (Area bound convexity):** An initial comparison replacing the visible cap $S_h$ by an inner cone $S_h^0$ risked non-convexity of the intermediate body. Replaced by a 4-line exact proof via **Cauchy's surface area formula** (**Lemma 2.4(1)**), yielding $P(K_h^+) - P(K) \le 4 h r_{\max}(h)$ with explicit constant $4$, plus a 2-line divergence-theorem volume bound $3|K_h^+ \setminus K| \le h \mathcal{H}^2(S_h^+)$ (**Lemma 2.4(2)**).
- **Audit Catch 4 (Vertical segment length & capacity gain):** Using the exact $\dot{H}^1$ orthogonality identity $4\pi(\operatorname{Cap}(K_h^+) - \operatorname{Cap}(K)) = \int |\nabla(u_h - u)|^2\,dx$ and convexity of $\psi_\omega(\rho)$ gave a universal vertical segment length bound $\ell = g - g_h < \frac{3}{2} h$ on $[0, \frac{1}{2}\rho_1(\omega)]$ (**Lemma 2.5**).
- **Audit Catch 5 (Removing regularity assumptions):** For axisymmetric minimizers, **Lemma 2.6** (logarithmic integrability of $\frac{d}{d\rho}\ln(\psi(\rho)/\rho)$) eliminates every smoothness assumption, proving unconditionally that any strictly sub-Taylor axisymmetric tip must contain a straight conical frustum. In general 3D, two-sided power-law detachment $c_1 |y|^{1+\alpha} \le g - g_0 \le c_2 |y|^{1+\alpha}$ forces exact $\lambda_1(\Lambda) = 3/4$.

### Stage 3: Rayleigh Instability & Subcritical Symmetry Breaking (Theorem 3)
- Computed exact spherical-harmonic second-variation thresholds $Q_\ell^2 = \frac{\ell+2}{2}\pi$ ($Q_{\mathrm{Rayleigh}}^2 = 2\pi$ at $\ell = 2$).
- Expanded $P(E_e)/P(B_R)$ and $I(E_e)/I(B_R)$ in exact rational power series in $u = e^2$, obtaining $Q_{\mathrm{sph}}^2(e)/(2\pi) = 1 - \frac{2}{21}e^2 - \frac{59}{2646}e^4 - \frac{7330}{916839}e^6 + O(e^8)$, proving strict subcriticality.
- Certified $Q_{\mathrm{ball}}^2 \le Q_{\mathrm{sph}}^2(189/200) \in (5.649028358648, 5.649028358649) < 2\pi$ in exact rational arithmetic.
- Derived the exact 3-axis volume-preserving affine virial identity.

### Stage 4: Verifier Optimization & Final Hygiene
- Initial naive `Fraction` recursion in `legendre_half_deg` blew up denominator sizes; resolved by exact outward-rounded interval accumulation (`iv_round` to denominator $10^{30}$), preserving 100% rigorous interval containment while reducing runtime to `261 ms`.
- Verified `python3 -I -B verify_certificate.py` exits `0` with `133/133` positive checks and `10/10` negative controls rejected, and `python3 -I -B -O verify_certificate.py` fails closed with exit code `2`.

## 3. Revision 2 (2026-12-28)

Response to the review by @Schuture on issue #12154. Earlier entries above are retained as the historical record.

- **Startup receipt:** RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`), verified with `activate.py --runtime-info`; hostile revision of the existing package, with no new project initialised.
- **Point 1 (fixed):** Confirmed that the former choice $h_k=\rho_k\psi'_-(\rho_k)-\psi(\rho_k)$ can fail on the maintainer's piecewise affine profile. Added Lemma 2.7, which selects $h_k$ directly so that the required inequality holds at the actual horizon $\rho_{h_k}$. Also added the justification $h_k/\rho_1(h_k)\to0$ for discarding the subtracted term in Lemma 2.5. The statement of Theorem 2 is unchanged.
- **Point 2 (fixed):** Opened Kantor and Kardar, arXiv:cond-mat/9409003, Appendix B, and checked Eq. (B3) and the surrounding text. Presented the prolate-spheroid transition below the Rayleigh charge as a known result, crediting Ailam and Gallily (1962) as cited there. Described the exact series coefficients and rational certification as additions.
- **Point 3 (weakened):** Withdrew the unrestricted summary statements about strictly sub-Taylor tips. These are restricted only in the locally axisymmetric case and under two-sided power-law detachment; other non-axisymmetric sub-Taylor tips are not excluded.
- **Verifier:** Replaced `math.isqrt` with an exact integer square root and removed timing output. Current verifier uses only `sys` and `fractions`: 174/174 positive checks and 15/15 negative controls; exits 2 under `-O`.
