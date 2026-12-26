# Results Summary — PC-90867

- **Problem:** PC-90867 (`#7220`): *Can the surface code survive every uniform coherent rotation short of the maximal one? Prove or disprove that optimal Pauli decoding succeeds at large distance for each angle $\theta < \pi/4$.*
- **Status:** Unconditional partial progress (five theorems directly on the exact $d \times d$ rotated surface code and optimal Pauli fidelity $P(d, \theta)$). The full Task and Milestone ($\theta \in [0.15\pi, \pi/4)$) remain open.

## Proved Theorems

1. **Theorem 1 (Exact $\mathbb{F}_2$-Symplectic Structure, Even–Odd Parity Dichotomy, $\pi/4$ Symmetry, and Complete $\theta = \pi/4$ Endpoint Dichotomy):**
   - Exact stabilizer counts ($|F_X| = |F_Z| = \frac{d^2-1}{2}$ for odd $d$; $|F_X| = \frac{d^2}{2}$, $|F_Z| = \frac{d^2-2}{2}$ for even $d$) and exact row-spanning identity $\ell_X^{(a)} \triangle \ell_X^{(a+1)} \in \mathcal{S}_X$.
   - Exact phase-parity law for all $d \ge 2$ and $\theta \in (0, \pi/2)$: $A_{s,0}^* A_{s,1} \in i\mathbb{R}$ (odd $d$, zero $Z_L$-leakage) vs. $A_{s,0}^* A_{s,1} \in \mathbb{R}$ (even $d$).
   - Exact $\pi/4$ reflection symmetry $A_{s,\mu}(d, \frac{\pi}{2}-\theta) = i^{d^2} A_{s, \mu \oplus (d \bmod 2)}(d, \theta)^*$ and $P(d, \frac{\pi}{2}-\theta) = P(d, \theta)$.
   - Complete self-contained proof of $P(d, \pi/4) = \frac{1}{2}$ for **all** $d \ge 2$ in the PC-90867 orientation (even $d$: $|\ell_Z \cap f| \equiv 0 \pmod 2$ for all $f \in F_Z$; odd $d$: explicit block-tridiagonal bidiagonal proof that the $\mathbb{F}_2$ alternating form $B(g,h) = |g \cap h| \bmod 2$ is non-degenerate, yielding exact uniform $p(s) = 2^{-(d^2-1)/2}$), and $P^{\mathrm{swap}}(d, \pi/4) = 1$ for **all even** $d \ge 2$ in the swapped orientation via the explicit radical column $r = \bigoplus_{k=1}^{d/2} f_{2k-1,0} \in \ker_{\mathbb{F}_2}(B^{\mathrm{swap}})$ with $|r \cap \ell_Z^{\mathrm{swap}}| = 1$.

2. **Theorem 2 (Exact Walsh–Hadamard Disorder-Free Polymer Representation, Trivial-Decoder Exact Law, Parseval / Rényi-2 Sandwich, and Complex Ising Identity):**
   - Exact syndrome-group Fourier transforms $\widehat{p}(\alpha)$, $\widehat{\Delta}(\alpha)$, $\widehat{2\operatorname{Re}(A_{s,0}^* A_{s,1})}(\alpha)$, and $\widehat{2i\operatorname{Im}(A_{s,0}^* A_{s,1})}(\alpha)$ as disorder-free polymer sums with complex activity $i\tan(2\theta)$.
   - Exact closed-form syndrome-averaged logical bias $\widehat{\Delta}(0) = (\cos 2\theta)^{d - 2m} (\cos 4\theta)^m$ ($m = \lfloor (d-1)/2 \rfloor$) for all $d \ge 2$, proving $P_{\mathrm{triv}}(d, \pi/8) = \frac{1}{2}$ for all $d \ge 3$ and exponential decay to $\frac{1}{2}$ for every $\theta \in (0, \pi/4)$.
   - Exact Parseval identity $\sum_s 4|A_{s,0}|^2 |A_{s,1}|^2 = 2^{-|F_X|} \sum_\alpha (\widehat{p}(\alpha)^2 - \widehat{\Delta}(\alpha)^2)$, universal fidelity sandwich $(2P - 1)^2 \le \mathbb{E}_p[r(s)^2] \le 2P - 1$, and exact 2D complex-coupling Ising partition function identity.

3. **Theorem 3 (Coherent Cylinder-Resummation Lemma, Universal Near-$\pi/4$ Ceiling, and Phase-Blind Ising No-Go):**
   - Exact Hilbert-space cylinder-resummation inequality $\sqrt{1 - P(d,\theta)} \le \sum_\alpha (\cos\theta)^{|S_\alpha|-|A_\alpha|} (\sin\theta)^{|A_\alpha|}$ for any disjoint cylinder cover of any Pauli decoder's failure set, yielding $\sqrt{1 - P(d,\theta)} \le \sum_{j=t}^{d^2} \binom{j-1}{t-1} c^{j-t} s^t \le (2 e d \sin\theta)^{d/2}$ ($t = \lceil d/2 \rceil$).
   - Exact phase-blind Ising bound $1 - P(d,\theta) \le \frac{1}{2} Z_{\mathrm{Ising}}^{(1)}(\sin 2\theta)$ together with the quantitative triangle-inequality no-go $\sum_{s,\mu} B_{s,\mu}^2 = Z_{\mathrm{Ising}}^{(0)}(\sin 2\theta) \ge (1 + \sin^4 2\theta)^{\lfloor d/2 \rfloor^2}$ via $\lfloor d/2 \rfloor^2$ pairwise disjoint odd-odd bulk $Z$-faces.
   - Universal near-$\pi/4$ ceiling $P(d, \theta) \le \frac{1}{2} + d^2 \sin(\frac{\pi}{4} - \theta)$ for all $d \ge 2$ and $\theta \in (0, \pi/4)$.

4. **Theorem 4 (Exact $d = 2$ Closed Form, Pure-Rational Non-Monotonicity, and Coherent-vs-Incoherent Crossover):**
   - Exact closed form $P(2, \theta) = \frac{1 + \cos^2(2\theta)}{2} = P_{\mathrm{inc}}(2, \sin^2\theta)$ for all $\theta$.
   - Pure-rational certificates at Pythagorean angles proving non-monotonicity in $\theta$ at $d = 3$, non-monotonicity in $d$ at $\theta = \arctan(5/12)$, and both signs of the coherent-vs-incoherent comparison ($P(3, \arctan\frac{5}{12}) < P_{\mathrm{inc}}(3, \frac{25}{169})$ vs. $P(3, \arctan\frac{3}{4}) > P_{\mathrm{inc}}(3, \frac{9}{25})$ and $P(4, \arctan\frac{3}{4}) > P_{\mathrm{inc}}(4, \frac{9}{25})$).

5. **Theorem 5 (Optimal CPTP Recovery Dichotomy and Quantitative Coherent-Information Sandwich):**
   - Unconditional proof of $P_{\mathrm{opt\ CPTP}}(d, \theta) = P(d, \theta)$ for all even $d \ge 2$ vs. $P_{\mathrm{opt\ CPTP}}(d, \theta) = 1$ for all odd $d \ge 3$ via polar decomposition and trace-norm duality.
   - Exact quantitative coherent-information equivalence $(2P(d,\theta) - 1)^2 \le I_c(d,\theta) / \ln 2 \le 2P(d,\theta) - 1$ for all even $d \ge 2$.

## Verification
- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Result: **15/15 positive checks passed**, **12/12 negative controls passed** (`ALL_CHECKS_PASSED`) in **0.2284s**, pure `fractions.Fraction` (zero floats, zero `math` imports).
- Optimized-mode guard: `python3 -O -I -B verify_certificate.py` exits with code **2**.
