# PC-91245 Results Summary

## Status: Certified Partial Progress

We establish four unconditional theorems for Physics Commons problem **PC-91245** (Issue #11141: *Can buried heat stores increase diurnal Yarkovsky recoil at matched storage response?*), completely closing the entire infinite high-inertia half-line $B \ge 10$ for all finite buried-store networks and all internal losses $A > 0$, and establishing an explicit universal large-loss exclusion across all $B > 0$ (including the open low-inertia regime $0 < B < 5/4$ and the remaining intermediate band $4 < B < 10$).

## Proved Theorems

1. **Theorem 1 (Universal Admittance, Recoil, and Energy-Dissipation Bounds -- all $B > 0$, all $A > 0$, all finite networks):**
   - Exact first-harmonic recoil identity $J = \frac{1}{2}(B a_1 - A b_1)$, $J_0(B) = \frac{1}{2} B a_1(S)$, and exact linearized-plus-remainder formula around $S_0 = \pi^{-1/4}$, $\ell = 4\pi^{-3/4}$ with phase-shifted cosine amplitude $\alpha_c^2 + \alpha_s^2 = 1 - \frac{\ell(\ell+2A)}{(\ell+A)^2+B^2} < 1$.
   - Exact universal admittance bounds for all $k \ge 1$: $A \le A_k \le k^2 A$, $B/k \le B_k \le kB$, $|\widehat{\Delta L}(k)| \le k^2 A$ (via $r(k^2-1) + ik(1+r^2) = (kr+i)(k+ir)$), and $A_k + B_k > 2B$ for all $k \ge 2$, yielding $|Y(ik)|^2 > \max(A^2, 2B^2) \ge \frac{2}{3}(A^2+B^2)$.
   - Exact $T$-accretivity identity $\langle LT, T^4 \rangle \ge 0$, yielding $\|LT\|_{L^2}^2 + \|T^4 - S_0^4\|_{L^2}^2 \le \|\tilde q\|_{L^2}^2 = \frac{1}{4} - \frac{1}{\pi^2}$ and $|J| \le \frac{2\sqrt{2}\|\tilde q\|_{L^2}}{A} < \frac{11}{10 A}$.
   - Exact closed-form Parseval bound $\sum_{n=1}^{\infty} \frac{n^2}{(4n^2-1)^2} = \frac{\pi^2}{64}$, giving $\|\Delta L (L_0+\ell)^{-1} q^{(\ge 2)}\|_{L^2} \le \frac{A}{2\sqrt{2}\,B}$.

2. **Theorem 2 (Universal Inverse-Positivity $L^\infty$ Enclosure -- all $B \ge 4$):**
   - For every finite network with $B \ge 4$ and $A \ge 0$, $\|T - S_0\|_{L^\infty} \le M_{\mathrm{lin}}(B) + h(-M_{\mathrm{lin}}(B)) = O(1/B)$, with certified bounds $U_\infty(4) \le 0.32868312$ and $U_\infty(10) \le 0.08502201$.

3. **Theorem 3 (Unconditional High-Inertia Exclusion -- all $B \ge 10$, all $A > 0$, all finite networks):**
   - $J < J_0(B)$ holds unconditionally for every $B \in [10, +\infty)$, every $A > 0$, and every finite buried-store network.
   - Certified by 11 contiguous bounded rational cells on $[10, 15]$ ($\alpha = 9/20$, max Regime-1 ratio $\le 0.980580 < 1$, max Regime-2 ratio $\le 0.599979 < 1$) plus 1 uniform unbounded tail cell on $[15, +\infty)$ ($\alpha = 3/5$, Regime-1 ratio $\le 0.975121 < 1$, Regime-2 ratio $\le 0.574265 < 1$).

4. **Theorem 4 (Universal All-$B$ Lower Bound on $J_0(B)$ and Large-Loss Exclusion -- all $B > 0$):**
   - Using $q(t) - q(t+\pi) = \cos t$, $J_0(B) \ge J_{0,\mathrm{lb}}(B) := \frac{B}{16(1 + B/(2\sqrt{\nu_{\min}(B)}))^2} > 0$ with $\nu_{\min}(B) = \frac{4B}{\pi^{3/4}B + 6\pi}$, matching both the $O(B)$ small-$B$ scaling and the exact leading $\frac{\ell}{4B}$ large-$B$ constant.
   - Consequently, $J < J_0(B)$ holds for every $B > 0$ whenever $A > A_{\max}(B) := 2\sqrt{2}\|\tilde q\|_{L^2} / J_{0,\mathrm{lb}}(B)$ (e.g., $A > 112$ at $B = 1/2$, $A > 81$ at $B = 1$, $A > 59$ at $B = 4$).

## Exact Certified Constants (96-bit Dyadic Rational Intervals)

- $\pi \in [3.1415926535, 3.1415926536]$
- $S_0 = \pi^{-1/4} \in [0.7511255444, 0.7511255445]$
- $\ell = 4\pi^{-3/4} \in [1.6951088324, 1.6951088325]$
- $\|\tilde q\|_{L^2} = \sqrt{1/4 - 1/\pi^2} \in [0.3855889214, 0.3855889215]$
- $\|q^{(\ge 2)}\|_{L^2} = \sqrt{1/8 - 1/\pi^2} \in [0.1538792265, 0.1538792266]$
- $2\sqrt{2}\|\tilde q\|_{L^2} \in [1.0906101644, 1.0906101645] < 11/10$

## Verification

- `python3 -I -B verify_certificate.py`: **exit 0** -- **179/179** exact checks passed and **8/8** adversarial negative controls properly rejected (pure Python stdlib, zero floats, deterministic output in `check_output.txt`).
- `python3 -I -B -O verify_certificate.py`: **exit 2** (fail-closed guard against disabled assertions).

## What Remains Open

Combined with the proposer's certified band $5/4 \le B \le 4$, the universal inequality $J \le J_0(B)$ is now open only on the bounded compact parameter subsets:
1. $0 < B < 5/4$ with $0 < A \le A_{\max}(B)$, and
2. $4 < B < 10$ with $0 < A \le A_{\max}(B)$.
