# Research Log — PC-91256

## 1. Initial Analysis and Counterexample Search
- Read the full problem statement for PC-91256 (Issue #11235) and fetched the proposer's pinned materials (`DelicateNorman/causal-tidal-floor@498ea2bcfb68d135f4faa314ed2db0da33c70c20`: `README.md`, `proof.md`, `models.py`).
- Verified the stiff linear sequence $\rho = 1 + p$ across $p_c \in [0.1, 10^5]$: compactness peaks at $p_c \approx 5.2100$ ($C_{\max} \approx 0.36376045$, $a_{\max} \approx 1.335003$, $\Lambda \approx 1.19803$), while $\Lambda$ attains its global linear minimum at $p_c^* \approx 8.7335825$ ($C \approx 0.36163400$, $Y(R) \approx 5.8527248$, $\Lambda \approx 1.11335867$).
- Ran wide numerical searches for counterexamples: 441 single-jump models across $(p_c, f, \Delta\rho)$, constant-slope models $\rho = 1 + s p$ ($s \in [1, 3]$ with re-optimized $p_c$), 200 random 4-layer piecewise-linear models with jumps, and core-crust models with large jumps ($\Delta\rho \in \{1, 10, 100\}$). None beat $\Lambda \approx 1.11335867$.
- Computed numerical first variations $d\Lambda / d(\Delta\rho)$ at $p_c^* \approx 8.73358$ across $f \in [10^{-4}, 0.999]$: every single derivative was strictly positive (peaking near $+0.653$ at $f \approx 0.1$).

## 2. Structural Discovery 1: Exact 4D Autonomous System $(a, b, X, Y)$
- Starting from the proposer's $(a, b)$ variables in Lemma 1, computed $\dot X$ for $X = u/(u + v) \in (0, 1]$ and discovered the exact closed autonomous equation $\dot X = \frac{1 + 2X}{1 + b}(a X - b(1 - X))$, with $u = aX/(1 + 2aX)$ and $\dot b = a + (2a - 3)b + \sigma a(1 + b)$ ($\sigma = d\rho/dp - 1 \ge 0$).
- Key insight: $(a, X, Y)$ are continuous across all density jumps while $b$ only jumps upward, and $X = 1$ is an exit boundary ($\dot X|_{X=1} = 3a/(1 + b) > 0$).
- Tested the 2D $(a, b)$ projection ($X \equiv 1$): exact peak is $a_{\max}^{\text{2D}} \approx 1.54536$, $u_{\max}^{\text{2D}} \approx 0.37777$ (already beating the proposer's $a < 1.8$, $u < 9/23 \approx 0.39130$).
- Pivoted to a full **3D barrier** $a \le H(b, X)$ on $[0, b_*] \times [0, 1]$: marching the hyperbolic envelope PDE forward in $b$ (after fixing an initial upwind sign bug that caused CFL blowup!) yielded $\max H \approx 1.33515$, $u_{\max} \approx 0.36377$, matching the linear maximum compactness $0.363760$ to 4 decimal places!
- Used sequential linear programming to construct a 15-term degree-$(6, 2)$ rational polynomial $H(b, X)$ (denominator $500$, $b_* = 21/25 = 0.84$), extended constantly in $b$ for $b \ge b_*$. Certified all five barrier inequalities ($H_b > 0$, $R/b^2 > 0$, $A(X) > 0$, $B(X) > 0$, $H(21/25, X) < 13401/10000$) via exact 2D and 1D rational Bernstein polynomials.

## 3. Structural Discovery 2: Vacuum-Corrected Tidal Flow $\dot Q$
- Noticed that the proposer's Theorem 1 discarded $H Y$, $Z^2$, and the vacuum integral $J(C)$.
- Defined $Q = 1/W - J(u) = u^5/(D^3 Z) - J(u)$ ($Q(0+) = 0$, $Q(R) = 1/(15\Lambda)$, $\dot Q = 0$ in vacuum). Computing $\dot Q$ inside the star (and catching an initial missing factor of $D$ by checking against numerical $\dot Q$ to $10^{-15}$!) revealed an exact cancellation of the $u^5/D^3$ terms, leaving a pure quadratic in $\widetilde Z = D Z$.
- Combined with the exact identity $(w + 3v)u - w(u + v) = v(3u - w) \ge 0$ (giving $\frac{u}{w} H \ge 2 - a$) and the positive-term Taylor lower bound $J_{30}(u) \le J(u)$, this yielded a 1-box exact rational Bernstein proof of $\Lambda > 297/500 = 0.594$ ($> 3.79\times$ the proposer's $0.15649$).
- Applied the same lemma to obtain stratified floors ($a \le 109/100 \implies \Lambda > 57/50 = 1.14 > 1.11336$; $a \le 1 \implies \Lambda > 3/2$; $a \le 1/2 \implies \Lambda > 18$).

## 4. Sub-Luminal Elimination ($c_s^2 \le 1/2$) and Adjoint Sensitivity
- Checked 2D barriers for $d\rho/dp \ge s_0$. Caught the sign flip of $\partial \dot a / \partial X = 2a(a - b)/(1 + b)$ when $b > a$; designed $g_2(a) = \frac{2}{5}a + \frac{3}{20}a^2 + \frac{9}{20}a^5$ satisfying $g_2(a) < a$ on $(0, 1)$ and $g_2(1) = 1$, where $\dot a|_{a=1} < 0$ for all $X \in [0, 1]$, proving $a < 1$, $u < 1/3$, and $\Lambda > 3/2$ for all $c_s^2 \le 1/2$ EOSs.
- Derived the exact 4D autonomous Pontryagin adjoint sensitivity formula (Theorem 5) and verified numerically along $p_c^* \approx 8.73358$ that $\lambda_b(t) > 0$ throughout $(-\infty, t_R)$.

## 5. Final Verification
- Wrote standalone zero-float verifier `verify_certificate.py` (stdlib only: `fractions.Fraction`, `int`, `math.comb`).
- Ran `python3 -I -B verify_certificate.py` (exit 0: 11 main exact rational checks + 6/6 adversarial negative controls passed in 3.042 s) and `python3 -I -B -O verify_certificate.py` (exit 2: fail-closed).
