# PC-91217 Research Trajectory and Verification Log

## 1. Intake and Literature Verification

- Loaded `rmpr4-alpha` (`4.0.0-alpha.5`, manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`) and read `/workspace/yang-mills/rmpr4/pc-91217_problem.md`.
- Fetched and verified the pinned proposal materials at `hmyuuu/OP` commit `2a335fa9d037cc48a27f8f11e381520494b3ea6d` (`verify_proposal.py`, `sources.md`), and downloaded and verified both cited peer-reviewed papers:
  - Sisi Zhou, *Phys. Rev. Lett.* **133**, 170801 (2024), arXiv:2402.18765v2 (checked Theorem 2, Theorem 3, Discussion, and Supplement Section E.4 Theorem S3, Eqs. (E58)-(E66)).
  - Qiushi Liu and Yuxiang Yang, *Quantum* **8**, 1571 (2024), arXiv:2403.09519v3 (checked Sec. 3.1, Eq. (21), Fig. 3, and p. 9 discussion).

## 2. Converse Exploration and Discovery of the Sharp-Ancilla Upper Bound

- **Diagnosis of the prior bound ($c_1 \le 18$):** The proposal conditioned on the error string $e \in \{0,1\}^N$, bounded $\frac{1}{4}\mathrm{Tr}(M_1) \le 9N$ (where $M_k = \mathbb{E}[G_k^2]$), and then bounded $\mathrm{Var}_{|\psi\rangle}(G_1) \le \frac{1}{2}\mathrm{Tr}(G_1^2)$, losing a factor of $2$ in dimension $d = 4$.
- **Exact conditional-variance recurrence:** Subtracting $A_k^2$ from $M_k = \mathcal{D}_\eta((Y_S + B_k)^2 + U_k^\dagger V_{k+1} U_k)$ cancelled the cross term $\eta\{X_{k,P}, X_{k,Q}\}$ identically, yielding the exact finite-$N$ recurrence
  $$V_k = \mathcal{D}_\eta(U_k^\dagger V_{k+1} U_k) + (1 - \eta^2)(Y_S + B_{k,Q})^2.$$
- **Dead end (matrix potential $\lambda_{\max}(V_k + c A_k^2)$):** Tested whether $A_k^2 - \mathcal{D}_\eta(B_k^2)$ could be bounded as a matrix; the cross term $\eta\{B_{k,P}, Y_S\}$ is $O(\sqrt{N})$ and only vanishes under the trace.
- **Breakthrough (Lyapunov potential $\Phi_k(u) = \lambda_{\max}(V_k) + \frac{u}{2}\mathrm{Tr}(A_k^2)$):** Observing that $\mathrm{Tr}(B_{k,P}^2)$ cancels identically in $\mathrm{Tr}(A_k^2) - \mathrm{Tr}(A_{k+1}^2)$ and that every $Q$-matrix $Y_S + B_{k,Q}$ has doubled singular values $(\sigma_1, \dots, \sigma_m)$ on its $m \times m$ off-diagonal block, von Neumann's trace inequality reduced the stepwise increment to $m$ decoupled strictly concave quadratics for every $u > 1$. Optimizing over $u > 1$ produced the closed-form unconditional bound
  $$c_{n_A} \le \frac{(1 + \eta\sqrt{m})^2}{1 - \eta^2}, \qquad m = 2^{n_A},$$
  which recovers the exact ancilla-free optimum $9$ at $n_A = 0$ and yields $c_1 \le \frac{57 + 40\sqrt{2}}{9} \approx 12.61872694$ at $n_A = 1, p = 1/10$.
- **Crucial sign/omission catch during diffusive-limit ODE verification:** Initial derivation of the diffusive $(m(t), a(t))$ ODE omitted the $O(\sqrt{N})$ fast $Q$-component $m_Q = 4(\{Y_S, a\} - [B, m])$ of $M_k$, causing a mismatch against finite-$N$ ($N=900$: $10.3505$ vs $9.3063$, even though $\mathrm{Tr}(m)/4$ matched). Restoring $-4[B, \{Y_S, a\}]$ gave exact 4-digit agreement ($10.3462$ vs $10.3505$) and immediately revealed the exact identity $\frac{d}{dt}(m - a^2) = \mathcal{L}^\dagger(m - a^2) + 9(Y_S - [B, a])^2$.

## 3. Lower-Bound Exploration and Exact Parity Decoupling

- Verified the proposal's 3-block diffusive witness (`10.33307447` parity FI, `10.33311873` SLD QFI).
- Observed that in the 4-parameter parity-preserving family ($B = v T_{12} + w T_{03}$, $D = i(y P_2 + z P_3)$), the $b_0 \to 0^+$ parity FI equals $2 q''(0)$ and decouples exactly into a 7-dimensional linear ODE on $(p_0, p_3, \mathrm{Re}\,c_{01}, \mathrm{Im}\,c_{01}, \mathrm{Re}\,c_{23}, \mathrm{Im}\,c_{23}, \frac{1}{2}q'')$.
- Optimized 3-, 6-, and 12-block protocols in this family (`10.4750`, `10.6745`, `10.7259`), rounded the 6-block solution to clean integers, and certified both the fixed-bias ($b_0 = 1/1000$) regular Bernoulli FI (`[10.67397112, 10.67397113)`) and the $b_0 \to 0^+$ 7-dimensional limit (`[10.67411325, 10.67411326)`) in pure rational arithmetic.
- Constructed an exact rational finite-$N$ witness at $N = 180$ ($6$ blocks of $30$ calls, Weierstrass gates) certifying parity FI per call in `[10.33521599, 10.33521600)` (initially tested $N = 120$, which gave `9.9885` due to finite-$N$ boundary loss and larger $h^2 D$ step size in block 6; scaling to $N = 180$ cleanly exceeded `10.335`).

## 4. Verification Log

- Ran `python3 -I -B verify_certificate.py > check_output.txt`: exit code `0`, all positive certificates and all 5 adversarial negative controls passed in `43.61 s` (pure Python 3 stdlib, zero floats).
- Ran `python3 -I -B -O verify_certificate.py`: fail-closed exit code `2` confirmed.
- Removed all scratch scripts, temporary reference files, and `__pycache__` so only the 6 required clean UTF-8 files remain.
