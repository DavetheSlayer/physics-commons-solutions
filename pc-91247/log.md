# RMPR Research and Verification Log — PC-91247

## Runtime and Project Binding

- Skill / runtime: `rmpr4-alpha` (`4.0.0-alpha.5`, `manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- Project directory: `/workspace/yang-mills/rmpr4/pc91247_work`
- Deliverable directory: `/workspace/yang-mills/rmpr4/pc91247`
- Target: Physics Commons **PC-91247** (Issue #11157: *Can kites and isosceles triangles maximize added rotational inertia at prescribed translational added masses?*)

## Research Trajectory

1. **Problem ingestion and conformal-map formulation.** Read the full problem statement and proposer analysis (Zhang & Cui, `isotropic-added-inertia`). Identified the exterior Schwarz-Christoffel / Herglotz representation $D(z) = \exp(2\int \log(1 - e^{-i\theta}z)\,d\mu(\theta))$ and the finite Blaschke product correspondence $w(z) = z^2 B_{m-2}(z)$ for convex $m$-gons.
2. **Global numerical survey ($r \in (0, 0.99)$).** Computed the kite + isosceles upper envelope across $r \in (0, 0.99)$ and searched scalene triangles, general quadrilaterals, symmetric/general pentagons, and centrally symmetric hexagons:
   - For $0 < r \lesssim 0.605$, sharp isosceles triangles dominate the kite family.
   - For $0.605 \lesssim r \lesssim 0.68$, strict convex kites dominate (matching the proposer's $r = 5/8$ separation).
   - For $r \gtrsim 0.68$, thin rhombi ($w(z) = z^2(p+z^2)/(1+pz^2)$) dominate all kites and isosceles triangles, with $R$ rising above $1/2$ (peaking near $0.531$ around $r \approx 0.974$) before approaching $1/2$ as $r \to 1^-$.
   - Rectangles ($w(z) = z^2(p-z^2)/(1-pz^2)$) perform strictly worse than rhombi.
3. **Discovery of the high-anisotropy counterexample ($r \to 1^-$).** Expanded $R(K) - 1/2$ and $1 - r(K)$ as $h = 1 - \delta \to 1^-$, finding $R - 1/2 = \operatorname{Re} b_4 + O(\delta^2)$ and $1 - r = (\delta^2 + E_3)/H$. Solving the exact limiting quadratic maximization over symmetric Herglotz measures $\nu$ on $S^1$ revealed that the rhombus ($\nu = \frac{1}{2}(\delta_{\pi/2} + \delta_{-\pi/2})$, exact limit $C_{\mathrm{rhomb}} = \frac{1}{3\sqrt{\ln 2}} \approx 0.40037415$) is **not** optimal: splitting the two obtuse side atoms to $\pm(\pi/2 \pm \varepsilon)$ (a chamfered rhombus / centrally symmetric convex hexagon) reduces the denominator $D_{\mathrm{hex}}$ by $O(\varepsilon^2 \ln(1/\varepsilon))$ while reducing $b_4$ by only $O(\varepsilon^2)$, yielding $C_{\mathrm{hex}} \approx 0.400440 > C_{\mathrm{rhomb}}$.
4. **Finite-$r$ confirmation.** Verified numerically at $N = 400$ and $N = 800$ modes that chamfered rhombi already strictly beat the optimal rhombus for $r \gtrsim 0.969$ (e.g., $+1.25 \times 10^{-6}$ at $r \approx 0.99821$), while non-rhombus kites fall strictly below the rhombus.
5. **Hostile referee audit and rigorous closure of all gaps.**
   - Proved the universal convexity budget $\sum_{n \ge 2}(n-1)^3|b_n|^2 \le 1$ in 6 lines from Parseval on $-z D' = w(2D - zD')$.
   - Proved the universal high-anisotropy inequality $\frac{R - 1/2}{\sqrt{1-r}} \le \frac{4 h^2 \operatorname{Re} b_4}{H^{3/2}\sqrt{\delta^2 + E_3}} + \frac{20}{H^{3/2}}\sqrt{\delta^2 + E_3}$ without any assumption relating $E_3$ to $\delta^2$, instantly eliminating Regime 2 ($\cos\phi \ge 1/\sqrt{2}$, where $b_4 \le 0$).
   - Handled Regime 3 ($h \to -1^+$) via $\pi/2$ rotation, showing the even coefficients match the rhombus identically while odd coefficients are purely imaginary.
   - Eliminated infinite-series convergence requirements for kites by using finite-mode truncation $E_3 \ge \sum_{n=3}^{80} (n-1)|b_n|^2$ and exact division-free Chebyshev $U_m$ polynomial identities in $\mathbb{Q}[c]$.
   - Closed the hexagon $H^2(\mathbb{D})$ convergence and proved an exact telescoping tail bound $\sum_{m > M} g_m^2/(2m-1) < 1/(M-1)^2$.
6. **Exact verification.** Built `verify_certificate.py` using 128-bit outward-rounded dyadic rational intervals and $O(\log m)$ binary Chebyshev doubling (avoiding exponential interval blowup in linear 3-term recurrences). All 12 exact checks and 6 adversarial negative controls passed in 35 ms; `-O` exited with code 2.
