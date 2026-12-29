# Research Log — PC-91257

## 1. Initialization and Problem Intake
- Loaded `rmpr4-alpha` runtime `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`) and initialized project state in `/workspace/yang-mills/rmpr4/scratch-pc91257`.
- Read full problem statement from `/workspace/yang-mills/rmpr4/pc-91257_problem.md` (Physics Commons Issue `#11253`).
- Fetched and read the proposer's complete `proof.md` and `README.md` at pinned commit `5fe6d76ebfa9dfa3d89954694cff74b70f536b8a` (`DelicateNorman/circular-line-resolution`).

## 2. Structural Diagnosis of the $N^{-2/3}$ vs. $N^{-1}$ Gap
Dissected the proposer's upper bound $\omega(\varepsilon) \le C'/N^{2/3}$ and identified **two independent bottlenecks**:
1. **Bottleneck 1 (Cutoff $m \asymp K^{1/3}$):** Replacing $E_n(\mu), E_n(\nu)$ by $-1/n^2$ introduces error $O(B_n) = \exp(-4n\log n + O(n))$ in the $n$-th moment. Combined with degree-$K$ polynomial coefficient bounds $|p_{2n-3}| \le (CK/n)^{2n}$, this forces $n \ge m \asymp K^{1/3}$ and blind spot $b \asymp m/K = K^{-2/3}$.
2. **Bottleneck 2 (Unweighted $r^2 |H|$ recovery & coupled step size):** Even with $b = 0$, the unweighted bound $\int_0^1 r^2 |H(r)|\,dr \le C K^{-2}$ cannot imply $W \ll K^{-2/3}$: the explicit witness $\sigma = \frac{1}{2}\delta_0 - \frac{1}{2}\delta_b$ at $b = K^{-2/3}$ has $\int_0^1 r^2 |H|\,dr = \frac{1}{12} K^{-2}$ while $W = \frac{1}{2} K^{-2/3}$. Moreover, the proposer coupled the finite-difference step size to the blind-spot radius $b$.

## 3. Routes Tested, Dead Ends, and Pivots
- **Route A (Weighted $L^1$ regularity & decoupled step-size interpolation — SUCCEEDED, Theorem 1):**
  - Tested replacing $F = r^2 H$ by $F_1 = r H$: failed at weight $a = 0$ because $\|J\|_a = 4/a^2$ diverges as $a \to 0^+$.
  - Pivoted to keeping $F = r^2 H$ ($y^3$ weight) while testing $T''$ against $z^{-(1-\epsilon)}$ ($\epsilon > 0$), which leaves weight $y^\epsilon$ where $\|J\|_\epsilon = 4/\epsilon^2 < \infty$.
  - Verified that $G'(\phi)$ has zero jump at $\phi = \pi/2$ ($z = 0$) by oddness of $g_{\mathrm{odd}}$, so weighted Jackson approximation holds with no boundary singularity.
  - Certified explicit weighted contraction parameters at weight $a = 2$ ($r_0 = 1/13$, $a_* = 68$, $\eta = 1/100$, $\lambda = 6500$), uniform in $\epsilon \in (0, 1)$.
  - Decoupling the finite-difference step $\delta$ from $b$ and optimizing $\epsilon = (30/\log K)^{1/3}$ broke Bottleneck 2 completely, proving $\int_b^1 |\sigma([0,r])|\,dr \le C \exp(c(\log N)^{2/3}) / N$ and $\int_{r_0}^1 |\sigma([0,r])|\,dr \le C r_0^{-1/2} N^{-1} + C r_0^{-2} N^{-2}$.
- **Route B (Exact $n=1$ core bound + Sturm comparison — SUCCEEDED, Theorem 2):**
  - Plugged the new weighted outer bound $\int_b^1 r^{1+\epsilon}|H|\,dr \le C_\epsilon K^{-2}$ into the exact $n=1$ eigenvalue identity, obtaining $|\int_0^b r w_{\mu,1} w_{\nu,1} H\,dr| \le C_\epsilon K^{-2 + 2\epsilon/3}$, improving the trivial $O(b^2) = O(K^{-4/3})$ core bound by $K^{2/3 - o(1)}$.
  - Proved the uniform Sturm comparison bound $w_{\mu,1}(r) \ge 5/18$ (sharper: $191/675$) via the exact zero-energy Coulomb series $w_{\mathrm{low}}(r) = \sum (-2r)^k/(k!(k+1)!)$, yielding near-sharp global resolution whenever $H$ does not change sign on $(0, b)$.
- **Route C (Numerical LP exploration of the exact linearized problem — INFORMATIVE):**
  - Solved exact dual Chebyshev-approximation LPs for the linearized circular-state operator on $[0, 1]$ for both uniform ball ($V = -3 + r^2$) and a shell potential ($s_0 = \sqrt{3/5}$) for $M = 2, 4, 6, 8, 10, 12$.
  - Observed that plugging the unperturbed $E = -1/n^2$ optimal coefficients into the exact $E_n$ basis blew up to error $22.2$ at $M = 12$, whereas optimizing directly in the exact $E_n$ basis achieved $t_E \cdot M \approx 0.116$ (matching the linear moment model to 4 significant digits) via an upper-triangular shift of $c_2$ absorbing $c_1 \, d\Phi_1$.
- **Route D (Rescaling $r = \alpha_n \tilde{r}$ to eliminate $\delta_n$ — DEAD END, rejected):**
  - Absorbs $\delta_n$ into the energy, but shifts the potential to $\alpha_n^2 V_\mu(\alpha_n \tilde{r})$, introducing an $O(n^2 \delta_n)$ error (worse by $n^2$).
- **Route E (Barrier theorem for the $E_n \mapsto -1/n^2$ substitution — SUCCEEDED, Theorem 3):**
  - Proved elementarily that any odd polynomial $p(z) = \sum_{n=2}^K c_n z^{2n-3}$ with $\|p\|_{[-1,1]} \le 1$ and $\sum |c_n| B_n \le 1$ satisfies $|p(z)| \le \theta(K) = O(K^{-2/3})$ on $|z| \le \frac{1}{12} K^{-2/3}$, and deduced the dual Hahn–Banach measure witness.
- **Route F (Exact $\delta_n$-series and upper-triangular back-substitution — SUCCEEDED, Theorem 4):**
  - Derived the exact recursive measure family $P_r^{\mu,(k)}$ with exact Gronwall bound $\|P_r^{\mu,(k)}\|_a \le \frac{r^{2k}}{2^k k! \prod_{j=1}^k(a+2j-1)} e^{C_a r}$ and proved that upper-triangular back-substitution $(I+M)^{-T}$ has strictly sub-exponential growth $\exp(O(K^{2/3}))$.
  - Checked analytic-class specialization and rejected claiming a fixed-radius analytic class as a main resolution (triviality audit: fixed-radius analytic differences with $K^{1/3}$ matching moments already have exponentially small $W$).

## 4. Exact Rational Verification
- Built standalone pure-Python verifier `verify_certificate.py` (stdlib only, zero floats, fail-closed under `-O`).
- Ran `python3 -I -B verify_certificate.py`: **586 positive checks + 8/8 adversarial negative controls = 594 checks PASSED in 0.029 s** (exit code 0).
- Ran `python3 -I -B -O verify_certificate.py`: exited with code `2` as required.
- Captured exact stdout to `check_output.txt`.

## 5. 2026-12-28 — Revision 2 (review on issue #12127)

- Point 1: restated Theorem 4(3) as a conditional lemma and withdrew the claim that the perturbed moment system of Theorem 4(2) has sub-exponential back-substitution. This supersedes the corresponding conclusion in Route F above. Replaced the false bound $B_n \le C'(e/(2n^2))^{2n}$ by $B_n \le (e/n^2)^{2n}$ and proved the estimate for all terms with $n > (C_0 K)^{1/3}$.
- Point 2: corrected the proof of Theorem 3(1) by expanding $p$ up to degree $2K-3$, obtaining $|c_n| \le 2K(2eK/j)^j$. Combined with $|z| \le \frac1{12} j/K$, this gives the same high-order estimate and the same $\theta(K)$.
- Removed the \`math\` and \`time\` imports and the timing output from \`verify_certificate.py\`; added checks for the corrected statements and negative controls for the superseded ones.
- Ran \`GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt\`: **830 positive checks + 14/14 adversarial negative controls = 844 checks PASSED** (exit code 0). A rerun produced identical output; \`python3 -O verify_certificate.py\` exited with code \`2\`. See \`REVISIONS.md\`.
