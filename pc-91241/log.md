# Research Log — PC-91241

## 1. Initial Problem Ingestion and Proposer Analysis
- Read PC-91241 problem statement and all 20 sections of Zhang & Cui's pinned `proof.md` (`bbe423a04e613ec564bc125fb73500963980c164`) plus `axes.json`.
- Verified the proposer's main open obstructions in §§11–15:
  1. Thin intervening plates ($t_j < \eta/R$) break adjacent-pair thick-plate dissipation in §12 and $q_j \le \mu^2/32$ in §13.
  2. Near-orthogonal jumps ($|\cos(\theta_{j+1}-\theta_j)| < \mu$) break the expanding-component induction $a_{j+1}/a_j \ge c_j - s_j r_j$ in §13.

## 2. Dead Ends and Pivots
- **Dead end 1 (Monotonicity of $\Delta(y) = y U_0 - \log\|U(iy)\|$):** Tested 500 random stacks in `probe_mono.py`; 238/500 were non-monotone (max drop $-4.38$). Pivoted to analyzing *why* $\Delta(y)$ can drop as $y$ increases.
- **Dead end 2 (High-order positive-thickness Magnus/Suzuki splitting):** Checked whether matching $\Omega_1, \Omega_2, \Omega_3$ on blocks of length $h \sim 1/R$ could beat $O(1/R^2)$. Fails at $T \to \infty$ at fixed $R$ because local operator-norm error $O(T h^4)$ swamps exponentially small $E \sim e^{-\alpha T}$.
- **Dead end 3 (Global Phragmén–Lindelöf on $h(z) - A_0$):** Proved $|h(z) - A_0| \le \frac{3}{2} e^{-2 t_{\min} \operatorname{Im} z}$ for $h(z) = e^{i U_0 z} f(z)$, which is exact and angle-free, but fails at $T \to \infty$ because $|A_0| = e^{-T\Sigma}$ is exponentially small in $T$ while $e^{-2 t_{\min} y}$ is $O(1)$ in $T$.
- **Dead end 4 (Greedy merging of small-$|\Delta\theta|$ plates in `axes.json`):** Merging even 2 pairs with $|\Delta\theta| \approx 0.004$ jumped $E$ from $2.18 \times 10^{-6}$ to $5.36 \times 10^{-3}$ due to exponential sensitivity of $E$.
- **Dead end 5 (Centered half-wave $h = \pi/2$ unequal-thickness test):** For $m = 3, 5$ at $T = m\pi/2$, symmetric unequal thicknesses did not beat Dolph–Chebyshev $1/T_m(\sqrt{2})$ (ratio $1.0000$). By contrast, for $h < \pi/2$ (e.g. $m=3, T=3$), unequal thicknesses strictly beat equal thicknesses by $> 8.6\%$, leading to Theorem 5.

## 3. Breakthroughs
- **Exact $SL(2,\mathbb{R})$ / $\mathbb{H}^2$ equivalence (Theorem 2):** Conjugating $U(iy)$ by $e^{i\theta\sigma_z} H_{\mathrm{Had}} \operatorname{diag}(1, i)$ turns $U(iy)$ into a real $SL(2,\mathbb{R})$ product $\mathcal{M}(y)$ whose doubled deficit is the exact hyperbolic polygonal-path deficit in $\mathbb{H}^2$.
- **Exact 3-plate obstruction families (Theorem 3):** Numerical optimization (`probe_ratio.py`, `test_no_angle.py`) immediately surfaced two exact 3-plate counter-mechanisms (thin-plate bridge and near-orthogonal destructive interference), both of which simplified to exact closed-form $SL(2,\mathbb{R})$ matrices.
- **Cluster-Bridging Inverse-Square Lower Bound (Theorem 4):** Discovered that the linear $O(\tau Y)$ perturbation of a thin-plate cluster cancels identically against $e^{-\tau Y}$ when expressed via the exact midpoint misalignment identity $e^{i\Delta\theta}\langle u_B, P_r u_A\rangle = \sin^2\psi_r - \sin^2(\Delta\theta/2)$! Combined with an exact $2\times 2$ contraction norm lemma ($15/64$) and a Cauchy–Schwarz remainder bound on $P_{r_n} \cdots P_{r_1}$, this completely eliminates the minimum-thickness condition for arbitrary intervening thin-plate clusters of total thickness $\tau_p \le \beta_{\eta,\mu}/R$ (with unrestricted angles inside every thin cluster) and yields 100% explicit rational constants.

## 4. Verification and Audit
- Built standalone pure-Python verifier `verify_certificate.py` using only `sys`, `time`, `fractions.Fraction` (zero floats, zero external dependencies).
- Caught and fixed three exact-arithmetic edge details during verification:
  1. `C4_exact = 34.71...` (needed $C_4 = 35$, $y_0 = 8$, $Y_0 = 16$).
  2. Exact 10-digit enclosure of $\alpha\kappa/3$ is $(0.1002280479, 0.1002280480)$.
  3. Bridge witness needed $e^{\epsilon y} = 1 + 2^{-110}$ for $e^{Ly} = 2^{50}$ so $\cosh(4Ly)\sinh^2(\epsilon y) \ll 1$.
- Final run: `python3 -I -B verify_certificate.py` passed all 5 theorems + 6/6 adversarial negative controls in `524 ms`; `python3 -I -B -O verify_certificate.py` failed closed with exit code `2`.

## 5. 2026-12-28 Revision 2
- Addressed the maintainer's review on #12034 concerning Theorem 3(1). The previous fixed-scale statement was incorrect: as $\epsilon\to0$ with $L,y,Y$ fixed, the bridge deficit ratio tends to $Y/y$.
- Restated the bridge result for a joint limit with $Ly\to\infty$ and $Y/y$ growing faster than $e^{2Ly}$. Proved that the same bridge satisfies a uniform positive comparison at every fixed ratio $Y=My$.
- Added Theorem 3(3): the cancellation construction of Theorem 3(2), with a vanishing middle plate and angles tending to $\pi/4$, defeats the comparison at $Y=2y$ while retaining $|\cos\phi_j|>3/5$.
- Withdrew the claim of a sharp classification. Earlier log entries are retained as history. Theorems 1, 2, 4 and 5 are unchanged apart from wording.
- Removed timing from the verifier and its output; added 14 exact Revision 2 checks and four negative controls. See `REVISIONS.md`.
