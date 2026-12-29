# PC-91253 Research Log

- **Runtime:** RMPR `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`), `literature_enabled`.
- **Sources opened and verified:**
  - Problem statement: Physics Commons Issue #11221 (PC-91253) and pinned proposer materials at commit `449ba0f8a6fee2221e72cb37cae88444323966f1` (`README.md`, `proof.md`, `log.md`).

## Chronology of Routes, Dead Ends, and Pivots

1. **Initial hypothesis check (counterexample vs. convergence):**
   - Noted the exact finite plateaus $[5, 7], [13, 15], [18, 20]$ near Fibonacci numbers $F_n$ and tested whether Fibonacci-scale oscillations persist as $R \to \infty$.
   - Ran fast local-cell and thin-annulus diagnostics in C up to $R = 1597$ (target circle $\partial B(0, 1/8)$ at Fibonacci transitions $F_n - 1 \to F_n$, 6,000 samples per radius) and up to $R = 2584$ (generic $U \in \mathbb{T}^2$, 10,000 samples per radius, first four factorial moments $f_1, f_2, f_3, f_4$ and void probability $P(N = 0)$).
   - **Finding:** Fibonacci jumps decay steadily ($0.119$ at $88 \to 89$, $0.065$ at $143 \to 144$, $0.018$ at $1596 \to 1597$), mean cell area approaches $\pi/8 \approx 0.3927$, $M p_R$ approaches $C_* \approx 0.950$, and all four factorial moments plus $P(N = 0) = 0.0439$ match $\mathrm{Poisson}(\pi)$ ($e^{-\pi} = 0.04321$). Disproof via Fibonacci plateaus was ruled out.

2. **Direct attack on $k \ge 3$ factorial moments (dead end turned into Theorem 4):**
   - Attempted to extend Proposition 6 ($k = 1, 2$) to $k = 3$ via 2D Fourier expansion on $\mathbb{T}^2$ and via 1D coordinate conditioning on $U_1$ exploiting the Cartesian product $S_R \times S_R$.
   - Discovered the exact Palm reduction: the transverse $k$-th factorial moment of $\Xi_R$ is the $(k-1)$-point correlation at scale $1/M$ of the 1D crossing-angle set $\Theta_R = \{\theta_\pm(c_v)\} \subset S^1$.
   - Discovered a structural barrier for fixed $\alpha = (\sqrt{5}-1)/2$: the dual lattice has $\ge R^2/64$ resonant Fibonacci frequencies $\xi = (h_{m_1}, h_{m_2})$ at scale $R^2$ with $\|\alpha \xi_a\| < 1/(4R)$, causing the absolute Fourier sum over nonzero modes to diverge as $\Omega(R^{k-2})$ for every $k \ge 3$. Formalized this rigorously as **Theorem 4**.

3. **Pivot to exact certified analytic bounds (Theorems 1, 2, 3):**
   - **Theorem 1 ($C_*$):** Computed $\mathbb{E}[U(C)] = \pi^2/4$ and $\mathbb{E}[w_1(C)] = \pi/4$ from first principles (Mecke + Cauchy). Proved the sharp concave-density inequality $\frac{1}{6} w \le \mathrm{MAD}(f) \le \frac{1}{4} w$ via the exact Dirichlet Green's-function mixture $f(s) = \int_{[0, 1]} T_p(s)\, d\rho(p)$, discovering the exact perfect-square identity $\mathrm{MAD}(T_p) - \frac{1}{6} = \frac{(1 - \sqrt{2(1-p)})^2}{6}$ and the exact rational identity $\int_0^1 |s - \frac{1}{2}| T_p(s)\, ds = \frac{1}{4} - \frac{p(3-4p)}{12(1-p)}$ on $[0, 1/2]$. This gave $\frac{\pi^2}{12} \le C_* \le \frac{\pi^2}{8}$.
   - **Theorem 2 (lower bound):** First obtained $\liminf M p_R \ge 1/4$ using nearest-circle ball protection (intensity $4\pi t$), then sharpened it by the exact factor $\pi/2$ to $\liminf M p_R \ge \pi/8$ (and $\liminf p_R/e_M \ge 1/\pi$) using the maximal symmetric radial protection tube (intensity $8t$).
   - **Theorem 3 (upper bound):** Eliminated all unquantified constants and logarithmic factors in the $L^2$ Dirichlet sum ($S_2(K; L) \le 342 K^2 L^2$), derived an explicit $C^3$ sector bump with $C_{\mathrm{FT}} = 76$ (catching and fixing the exact $|w'''| \le 96$ derivative bound and verifying monotonicity of $(1+sx)^2/x^{5/2}$), and proved the one-line dyadic sum bound $\sum_{m \ge 0} \frac{s 2^m}{(1 + s 2^m)^4} \le \frac{2}{3}$, yielding $\limsup M p_R \le 175$ and $\limsup p_R/e_M \le 213$.

4. **Exact rational verification:**
   - First run of `verify_certificate.py` caught an off-by-one in the Fibonacci resonant mode construction ($F_{n+4}$ overshot $R^2$ at $n = 7, m = 2$); replaced with $h_m = m F_{n+3} + \lfloor m \alpha \rfloor F_{n+2}$ ($1 \le m \le F_{n-4}$), which passed all checks cleanly.
   - Final run: `python3 -I -B verify_certificate.py` exited `0` with **3,474 main checks** and **8/8 adversarial negative controls rejected** in `0.101 s`; `python3 -I -B -O verify_certificate.py` exited `2`.

## 2026-12-28 — Revision 2

- Addressed both points of @Schuture's review on issue #12136. The entries above are retained as the historical record; the earlier descriptions of Theorem 4 are superseded as detailed in [REVISIONS.md](REVISIONS.md).
- Reopened the pinned problem analysis (Propositions 5–6 and the definition of $h_i$) to verify the angle convention and the intensity $1/4$.
- Corrected the prefactor to $R^2/M$, the argument of $\Phi_j$, the crossing angles, and retained the overlap weights. The previous claim of an unweighted correlation for unit spatial weights is withdrawn.
- Restricted Theorem 4(2) to fixed radial profiles with nonzero integral and stated the support condition $\operatorname{supp}\psi_j\subseteq[-1/(4k),1/(4k)]^2$. Replaced the previous unproved passage on Bessel oscillations by a detailed proof on a positive proportion of resonant tuples, including the dependent frequency $\xi_1$. Recorded why angular tests supported in $(\pi/2,\pi)$ fail.
- Removed timing output and the \`math\` and \`time\` imports from the verifier. Final run: exit 0, **3,821 main checks** and **18/18 negative controls rejected**; optimized run: exit 2.
