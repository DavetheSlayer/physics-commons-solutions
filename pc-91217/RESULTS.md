# PC-91217 Results Summary

**Classification:** Partial progress (unconditional upper and lower bounds narrowing the certified interval by $74.6\%$, plus exact structural reductions).

## Certified Interval for $c_1$

| Quantity | Prior Best Known (Proposal) | This Work (Pure-Rational Certified) | Improvement |
|---|---:|---:|---|
| Lower bound on $c_1$ | $10.33307446$ | **$10.67397112$** | $+0.34089666$ |
| Upper bound on $c_1$ | $18$ | **$\frac{57 + 40\sqrt{2}}{9} < 12.61872695$** | $-5.38127305$ |
| Certified gap width | $7.66692554$ | **$1.94475583$** | **$-74.6\%$** |
| Finite-$N$ rational witness | $10.14536098$ ($N=100$) | **$10.33521599$** ($N=180$) | $+0.18985501$ |

## Proved Theorems

1. **Theorem 1 (Exact Conditional-Variance Recurrence):** For any $N \ge 1$, $n_A \ge 0$ noiseless ancilla qubits, $p \in (0, 1/2)$ ($\eta = 1 - 2p$), and arbitrary $U_1, \dots, U_{N-1} \in \mathrm{U}(2^{n_A+1})$, the conditional variance $V_k = \mathbb{E}[G_k^2] - (\mathbb{E}[G_k])^2 \succeq 0$ satisfies $V_k = \mathcal{D}_\eta(U_k^\dagger V_{k+1} U_k) + (1 - \eta^2)(Y_S + B_{k,Q})^2$ with $V_{N+1} = 0$, and $F_Q(\rho_\theta)|_{\theta=0} \le \lambda_{\max}(V_1) + \frac{1}{2}\mathrm{Tr}(A_1^2)$ without rank assumptions.
2. **Theorem 2 (Unconditional Sharp-Ancilla Upper Bound):** Using the Lyapunov potential $\Phi_k(u) = \lambda_{\max}(V_k) + \frac{u}{2}\mathrm{Tr}(A_k^2)$ ($u > 1$), we prove
   $$
   F_Q(\rho_\theta)\big|_{\theta=0} \le \frac{(1 + \eta\cdot 2^{n_A/2})^2}{1 - \eta^2}\,N
   $$
   for all $N \ge 1$, $n_A \ge 0$, complex time-dependent unitaries, and rank-deficient outputs. At $n_A = 0$ this recovers the exact ancilla-free constant $(1-p)/p = 9$. At $n_A = 1, p = 1/10$ this proves $c_1 \le \frac{57 + 40\sqrt{2}}{9} < 12.61872695$ (certified in pure rational arithmetic at $u = 1883883/1000000$).
3. **Theorem 3 (Improved 6-Block Diffusive Lower Bound):** A 6-block diffusive protocol with rational bias $b_0 = 1/1000$ and odd-parity readout certifies $c_1 \ge 10.67397112$ (Taylor order $190$, multinomial remainder $< 10^{-25}$), accompanied by an exact rational $N = 180$ witness achieving parity FI per call in $[10.33521599, 10.33521600)$.
4. **Theorem 4 (Exact 7-Dimensional Parity-Decoupled $b_0 \to 0^+$ Limit):** Within the 4-parameter parity-preserving diffusive family, $\lim_{b_0\to 0^+} F_{\mathrm{parity}}(b_0) = 2q''(0)$ decouples into an exact 7-dimensional linear ODE, certified in $[10.67411325, 10.67411326)$ for the 6-block witness.
5. **Theorem 5 (Exact Conditional Reduction Theorem):** Isolates the two remaining obstructions to determining the exact constant $c_1$: (a) joint anisotropy-dissipation contraction of $\mathcal{D}_\eta \circ \mathrm{Ad}_{U_k^\dagger}$ on $V_k$, and (b) exact continuous-time optimal control of the diffusive limit vs. potential advantage of strong $O(1)$ unitaries.

## Verification

- `python3 -I -B verify_certificate.py`: **ALL CHECKS PASSED in 43.61 s** (100% Python 3 stdlib `int`/`Fraction`/`math`, zero floats in certification, 5 adversarial negative controls rejected).
- `python3 -I -B -O verify_certificate.py`: **Fail-closed exit code 2** confirmed.
