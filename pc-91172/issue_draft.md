<!-- Proposed title: [Partial progress] PC-91172: Unrestricted virial-Nehari helicity bound, universal spiral instability, conditional non-optimality of self-similar profiles, and sharpened convex bound -->

### Problem

PC-91172 (Issue #10585): *What is the sharp relative helicity bound for bipolar power-law force-free coronae?*

### Which open part does this address?

This submission addresses the unrestricted (non-convex, non-separable) exterior problem of PC-91172 in four directions:
1. Records known global virial, radial-momentum, boundary-free exterior energy, and weighted exterior energy identities without assuming $A_{rr} \ge 0$, following from the virial theorem and Aly's generalized virial equation as quoted together with the weighted energy formula in Eqs. (23) and (25) of Zhang, Flyer and Low (2006, [arXiv:astro-ph/0603011v1](https://arxiv.org/abs/astro-ph/0603011v1)). Their dyadic consequence bounds the exterior tangential energy, including that of any detached tori, and does not exclude such tori.
2. Proves a $c$-independent, branch-independent upper bound on $h = H/F_p^2$ for admissible equilibria in terms of $m$ and the surface Dirichlet energy $S(1) = \int_0^1 A_x(1, x)^2\,dx$ without radial convexity, improving the dependence on $m$ from $m+1$ to $\sqrt{m+1}$ relative to the surface-data consequence of the earlier bound, Eq. (35) of Zhang, Flyer and Low (2006).
3. Gives complex-conjugate spiral instability ($\Delta_1 \le -16 < 0$ for all $m \ge 3$) of the linearization at every positive self-similar profile as specified in Theorem 3(2). The non-optimality statement for nondegenerate ground-state self-similar profiles at fixed $m$ is retained only as a heuristic statement, because the existence of the perturbed family is not fully proved.
4. Sharpens the uniform radially convex bound from $h \le 1/2 + 35/m$ to $h \le 1/2 + 22/m$ with a zero-float rational certificate, and documents grid-converged numerical evidence (clearly separated from the proved theorems) of non-convex heteroclinic equilibria with $h > 1/2$.

### Earlier submissions this builds on

Builds directly on the problem proposal note of Xinglang Zhang and Zhiqing Cui ([bipolar-coronal-helicity@1662c010](https://github.com/DelicateNorman/bipolar-coronal-helicity/tree/1662c0108257682ad7589fad2a9a2df9040a5c65)), which established $C_* \ge 1/2$, the self-similar ceiling $h < (m-1)/(2m)$ with asymptotic $1/2 - (1/2 + \log 2)/m + O(m^{-2})$, and the radially convex bound $h \le 1/2 + 35/m$. It also uses the known virial identities and the earlier helicity bound of Zhang, Flyer and Low (2006, [arXiv:astro-ph/0603011v1](https://arxiv.org/abs/astro-ph/0603011v1)).

### Result

Partial progress

### Claim

For every integer $m \ge 3$, $c > 0$, and admissible bipolar power-law force-free coronal equilibrium $A$ of PC-91172 (without assuming $A_{rr} \ge 0$ or separation of variables):

1. **Theorem 1 (Known Virial and Exterior-Shell Identities):** These follow from the virial theorem and Eq. (23) of Zhang, Flyer and Low (2006) with $f=1$, $1/r$, $r$, together with their Eq. (25). For every $R \ge 1$,
   $$
   E_+(R) = \frac{S(R)}{R} - R\big(B_r(R) + B_c(R)\big) = 2R \int_R^\infty \int_0^1 \frac{A_x^2}{r^3}\,dx\,dr,
   $$
   yielding $\int_R^\infty \int_0^1 \frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr \le \int_R^{2R} \int_0^1 \frac{A_x^2}{r^2}\,dx\,dr$, which bounds the tangential energy without excluding detached tori, together with strict monotonicity $\frac{d}{dR}(R E_+(R)) = -2R(B_r(R) + B_c(R)) < 0$, and $\int_R^\infty \int_0^1 r\,\frac{A_r^2 + c^2 A^{2m}}{D}\,dx\,dr \le \frac{1}{2} R E_+(R) \le \frac{1}{2}(S(1) - B_r(1) - B_c(1))$.
2. **Theorem 2 ($c$-Independent Helicity Bound for Admissible Equilibria):**
   $$
   h = \frac{H}{F_p^2} \le \frac{\sqrt{m + 1}}{\sqrt{2}\,\pi} \int_0^1 A_x(1, x)^2\,dx,
   $$
   valid for admissible equilibria across all $c > 0$, all bipolar surface profiles, and all branches without radial convexity. For comparison, Eq. (35) of Zhang, Flyer and Low (2006), derived for the fixed dipole boundary from their Eq. (25) and Cauchy-Schwarz, translates to
   $$
   h \le \frac{m+1}{\pi}\,E_+(1)-\frac{2c}{\pi}\,c_0 < \frac{m+1}{\pi}\,S(1),
   \qquad c_0=\int_0^1\frac{A(1,x)^{m+1}}{D}\,dx .
   $$
   Reduced in this way, both bounds are independent of $c$. Theorem 2 reduces the growth of the bound in terms of $S(1)$ alone from linear to square-root order in $m$ and covers general admissible bipolar surface profiles.
3. **Theorem 3 (Spiral Instability; Heuristic Non-Optimality of Self-Similar Equilibria):** Under $A(r, x) = r^{-p} U(\log r, x)$ ($p = 1/(m-1)$), the linearized operator $-\mathcal{L}_m$ at any positive self-similar profile $P_m$ satisfies $\mu_1 \le -\frac{2(2m-1)(m-2)}{m-1} \le -5$ and $\Delta_1 = (2p+1)^2 + 4\mu_1 \le -16 < 0$ for all $m \ge 3$. **Not fully proved (heuristic statement 3.3):** for a nondegenerate ground-state profile $P_m$ ($\mu_2 > 0$), the formal linearized calculation for localized surface perturbations $\eta_\delta = P_m - g_\delta$ gives $\lim_{\delta \to 0^+} \frac{dh}{d\varepsilon}|_{\varepsilon=0} = 2 h_{\mathrm{ss}}(m) > 0$. The existence of the perturbed family is not established, and non-optimality of $A_{\mathrm{ss}}$ at fixed $m$ remains unproved.
4. **Theorem 4 (Sharpened Radially-Convex Uniform Bound):** Whenever $A_{rr} \ge 0$, $h \le \frac{1}{2} + \frac{22}{m}$ (certified $C_{\mathrm{conv}} \le 21.8245 < 22$, improving $35/m$).

*(Open numerical discovery, not claimed as a proved theorem: grid-converged finite-difference heteroclinic solutions with $A_{rr} < 0$ reach $h \approx 0.5226$ at $m=8, \phi(x) = 1 - x^{10}$ and $h \approx 0.5479$ at $m=10, \phi(x) = 1 - x^{40}$, pointing toward $C_* > 1/2$.)*

### Checker verdict

Standalone pure-Python exact rational verifier (`verify_certificate.py`, stdlib `int`/`fractions.Fraction` only, zero floats):
- `GOMAXPROCS=1 python3 verify_certificate.py`: exit code `0`, `679/679` positive checks passed, `22/22` negative controls passed. These include textual checks of the revised attribution and scope; they do not fill the gap in heuristic statement 3.3.
- `python3 -I -B -O verify_certificate.py`: exit code `2` (fail-closed guard under `-O`).

### Materials

- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/log.md)
- [REVISIONS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-91172/REVISIONS.md)

### Sources used

- Physics Commons Issue #10585 (PC-91172 problem statement and acceptance comments).
- X. Zhang and Z. Cui, *How much helicity can a bipolar corona hold?* ([DelicateNorman/bipolar-coronal-helicity@1662c010](https://github.com/DelicateNorman/bipolar-coronal-helicity/blob/1662c0108257682ad7589fad2a9a2df9040a5c65/proof.md)).
- M. Zhang, N. Flyer, and B. C. Low, ApJ 644 (2006) 575 ([doi:10.1086/503353](https://doi.org/10.1086/503353); [arXiv:astro-ph/0603011v1](https://arxiv.org/abs/astro-ph/0603011v1), Eqs. (3), (21), (23), (25), (33), (35)); M. Zhang and N. Flyer, ApJ 683 (2008) 1160 ([doi:10.1086/589993](https://doi.org/10.1086/589993)); M. Zhang, N. Flyer, and B. C. Low, ApJ 755 (2012) 78 ([doi:10.1088/0004-637X/755/1/78](https://doi.org/10.1088/0004-637X/755/1/78)).

### Tools used

Grok Bot (RMPR 4.0.0-alpha.5 workflow), Python 3 standard library (`int`, `fractions.Fraction`) for the zero-float exact certificate verifier, and SymPy/NumPy/SciPy for exploratory symbolic checks and numerical heteroclinic discovery.

### AI trajectory

Summarized in `log.md`: audited the proposers' radially convex proof, rewrote the known $r^\alpha A_r / D$ virial family and used an $r A / D$ weighted Nehari bound (removing $A_{rr} \ge 0$ from the helicity bound), reduced the PDE to the autonomous half-cylinder form to obtain linear spiral instability ($\Delta_1 \le -16$) and a heuristic non-optimality calculation for self-similar profiles (not fully proved), discovered non-convex numerical solutions with $h > 1/2$, sharpened the radially convex constant from $35$ to $22$, and certified all algebraic and rational inequalities in zero-float pure Python.

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Revision 2

1. Theorem 1 is now presented as known, citing the virial theorem and Aly's generalized virial equation in Eqs. (23) and (25) of Zhang, Flyer and Low (2006).
2. Theorem 2 is compared with their earlier bound, Eq. (35), and (2.5) is described only as a bound on the energy of detached tori.
3. The former Theorem 3(3) is relabelled as heuristic statement 3.3: its existence step is not fully proved.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
