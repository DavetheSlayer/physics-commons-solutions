<!-- Proposed title: [Partial progress] PC-91172: Unrestricted virial-Nehari helicity bound, universal spiral instability, non-optimality of self-similar profiles, and sharpened convex bound -->

### Problem

PC-91172 (Issue #10585): *What is the sharp relative helicity bound for bipolar power-law force-free coronae?*

### Which open part does this address?

This submission advances the unrestricted (non-convex, non-separable) exterior problem of PC-91172 in four directions:
1. Establishes exact global virial, radial-momentum, boundary-free exterior energy, and weighted exterior energy identities without assuming $A_{rr} \ge 0$, including a dyadic shell obstruction ruling out isolated detached tori.
2. Proves an unconditional, $c$-independent, branch-independent upper bound on $h = H/F_p^2$ in terms of $m$ and the surface Dirichlet energy $S(1) = \int_0^1 A_x(1, x)^2\,dx$ without radial convexity.
3. Proves universal complex-conjugate spiral instability ($\Delta_1 \le -16 < 0$ for all $m \ge 3$) of every positive self-similar equilibrium and proves that no nondegenerate ground-state self-similar profile is a local maximizer of $h$ at fixed $m$ (even within $A_{rr} > 0$).
4. Sharpens the uniform radially convex bound from $h \le 1/2 + 35/m$ to $h \le 1/2 + 22/m$ with a zero-float rational certificate, and documents grid-converged numerical evidence (clearly separated from the proved theorems) of non-convex heteroclinic equilibria with $h > 1/2$.

### Earlier submissions this builds on

Builds directly on the problem proposal note of Xinglang Zhang and Zhiqing Cui ([bipolar-coronal-helicity@1662c010](https://github.com/DelicateNorman/bipolar-coronal-helicity/tree/1662c0108257682ad7589fad2a9a2df9040a5c65)), which established $C_* \ge 1/2$, the self-similar ceiling $h < (m-1)/(2m)$ with asymptotic $1/2 - (1/2 + \log 2)/m + O(m^{-2})$, and the radially convex bound $h \le 1/2 + 35/m$.

### Result

Partial progress

### Claim

For every integer $m \ge 3$, $c > 0$, and admissible bipolar power-law force-free coronal equilibrium $A$ of PC-91172 (without assuming $A_{rr} \ge 0$ or separation of variables):

1. **Theorem 1 (Unrestricted Virial and Exterior-Shell Identities):** For every $R \ge 1$,
   $$
   E_+(R) = \frac{S(R)}{R} - R\big(B_r(R) + B_c(R)\big) = 2R \int_R^\infty \int_0^1 \frac{A_x^2}{r^3}\,dx\,dr,
   $$
   yielding $\int_R^\infty \int_0^1 \frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr \le \int_R^{2R} \int_0^1 \frac{A_x^2}{r^2}\,dx\,dr$, strict monotonicity $\frac{d}{dR}(R E_+(R)) = -2R(B_r(R) + B_c(R)) < 0$, and $\int_R^\infty \int_0^1 r\,\frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr \le \frac{1}{2} R E_+(R) \le \frac{1}{2}(S(1) - B_r(1) - B_c(1))$.
2. **Theorem 2 (Unconditional $c$-Independent Helicity Bound):**
   $$
   h = \frac{H}{F_p^2} \le \frac{\sqrt{m + 1}}{\sqrt{2}\,\pi} \int_0^1 A_x(1, x)^2\,dx,
   $$
   valid across all $c > 0$, all bipolar surface profiles, and all branches without radial convexity.
3. **Theorem 3 (Universal Spiral Instability and Non-Optimality of Self-Similar Equilibria):** Under $A(r, x) = r^{-p} U(\log r, x)$ ($p = 1/(m-1)$), the linearized operator $-\mathcal{L}_m$ at any positive self-similar profile $P_m$ satisfies $\mu_1 \le -\frac{2(2m-1)(m-2)}{m-1} \le -5$ and $\Delta_1 = (2p+1)^2 + 4\mu_1 \le -16 < 0$ for all $m \ge 3$. For every nondegenerate ground-state profile $P_m$ ($\mu_2 > 0$), localized surface perturbations $\eta_\delta = P_m - g_\delta$ satisfy $\lim_{\delta \to 0^+} \frac{dh}{d\varepsilon}|_{\varepsilon=0} = 2 h_{\mathrm{ss}}(m) > 0$, proving $A_{\mathrm{ss}}$ is not a local maximizer of $h$ at fixed $m$ (even within $A_{rr} > 0$).
4. **Theorem 4 (Sharpened Radially-Convex Uniform Bound):** Whenever $A_{rr} \ge 0$, $h \le \frac{1}{2} + \frac{22}{m}$ (certified $C_{\mathrm{conv}} \le 21.8245 < 22$, improving $35/m$).

*(Open numerical discovery, not claimed as a proved theorem: grid-converged finite-difference heteroclinic solutions with $A_{rr} < 0$ reach $h \approx 0.5226$ at $m=8, \phi(x) = 1 - x^{10}$ and $h \approx 0.5479$ at $m=10, \phi(x) = 1 - x^{40}$, pointing toward $C_* > 1/2$.)*

### Checker verdict

Standalone pure-Python exact rational verifier (`verify_certificate.py`, stdlib `int`/`fractions.Fraction` only, zero floats):
- `python3 -I -B verify_certificate.py`: exit code `0`, `605/605` positive exact rational checks passed, `8/8` adversarial negative controls passed.
- `python3 -I -B -O verify_certificate.py`: exit code `2` (fail-closed guard under `-O`).

### Materials

- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/log.md)

### Sources used

- Physics Commons Issue #10585 (PC-91172 problem statement and acceptance comments).
- X. Zhang and Z. Cui, *How much helicity can a bipolar corona hold?* ([DelicateNorman/bipolar-coronal-helicity@1662c010](https://github.com/DelicateNorman/bipolar-coronal-helicity/blob/1662c0108257682ad7589fad2a9a2df9040a5c65/proof.md)).
- M. Zhang, N. Flyer, and B. C. Low, ApJ 644 (2006) 575 ([doi:10.1086/503353](https://doi.org/10.1086/503353)); M. Zhang and N. Flyer, ApJ 683 (2008) 1160 ([doi:10.1086/589993](https://doi.org/10.1086/589993)); M. Zhang, N. Flyer, and B. C. Low, ApJ 755 (2012) 78 ([doi:10.1088/0004-637X/755/1/78](https://doi.org/10.1088/0004-637X/755/1/78)).

### Tools used

Grok Bot (RMPR 4.0.0-alpha.5 workflow), Python 3 standard library (`int`, `fractions.Fraction`) for the zero-float exact certificate verifier, and SymPy/NumPy/SciPy for exploratory symbolic checks and numerical heteroclinic discovery.

### AI trajectory

Summarized in `log.md`: audited the proposers' radially convex proof, derived the exact $r^\alpha A_r / D$ virial family and $r A / D$ weighted Nehari bound (eliminating $A_{rr} \ge 0$ for fixed-boundary bounds), reduced the PDE to the autonomous half-cylinder form to prove universal spiral instability ($\Delta_1 \le -16$) and non-optimality of self-similar profiles, discovered non-convex numerical solutions with $h > 1/2$, sharpened the radially convex constant from $35$ to $22$, and certified all algebraic and rational inequalities in zero-float pure Python.

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
