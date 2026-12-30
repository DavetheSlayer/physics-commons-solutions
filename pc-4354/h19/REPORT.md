# PC-4354 Block H19: Exact-Rational Momentum-Space Ceiling on Checkerboard Charge Order at $U = 8, n = 7/8$

## 1. Main Theorem and Scope

Consider the two-dimensional square-lattice repulsive Hubbard model with nearest-neighbour hopping $t = 1$, diagonal hopping $t' = 0$, and on-site repulsion $U = 8$ on periodic $L \times L$ tori with $L = 4(m+1)$ in the canonical spin-balanced sector $N_\uparrow = N_\downarrow = 7L^2/16$ (density $n = 7/8$, hole doping $1/8$), as defined in OpenRSI-Foundation/hubbard-2d-lean/H19-charge-ceiling/Hubbard.lean.

For any wave vector $k \in \mathrm{Site}(m)$ with $q = \frac{2\pi}{L}(k_1, k_2)$, the charge weight of a ground state $\psi$ is
$$
\mathrm{chargeWeight}(q, \psi) = \frac{1}{L^4} \left\langle \psi \left| \left| \sum_{x} e^{i q \cdot x} n_x \right|^2 \right| \psi \right\rangle,
$$
where $n_x = n_{x\uparrow} + n_{x\downarrow}$. For a checkerboard charge wave $n_x = \frac{7}{8} + a \cos(\pi(x_1 + x_2))$, the amplitude satisfies $a \le b = \sqrt{\mathrm{chargeWeight}((\pi,\pi), \psi)}$.

**Theorem (Exact-Rational Checkerboard Charge Ceiling at $q = (\pi, \pi)$).**
*For every $\varepsilon > 0$, there exists $m_0 \in \mathbb{N}$ such that for all $m \ge m_0$ and every ground state $\psi$ of $H$ on the $L \times L$ torus ($L = 4(m+1)$) at $U = 8$ and $N_\uparrow = N_\downarrow = 7L^2/16$,*
$$
\mathrm{chargeWeight}\bigl((\pi,\pi), \psi\bigr) \;\le\; B_{(\pi,\pi)} + \varepsilon,
$$
*with:*
1. **Main certified bound** (using the accepted Physics Commons energy inputs #5660, #5902, #7031, including $e(7/8) \le -0.731144$):
   $$
   b_{(\pi,\pi)} \le \frac{200854721941}{1562500000000} \approx 0.12854702, \qquad B_{(\pi,\pi)} = b_{(\pi,\pi)}^2 \le 0.01652434.
   $$
2. **100% exact-energy bound** (using only exact arithmetic energy inputs: OpenRSI Foundation's Lean-proved $e(7/8) \le -0.7213446$ together with exact bounds from #5660 and #5902):
   $$
   b_{(\pi,\pi)}^{\mathrm{exact}} \le 0.13011530, \qquad B_{(\pi,\pi)}^{\mathrm{exact}} \le 0.01693000.
   $$

### Comparison with the OpenRSI Foundation Baseline

| Regime / Wave Vector | OpenRSI Foundation Lean (Solution.lean) | This Work (Exact-Rational Verifier) |
|---|---|---|
| **$q = (\pi, \pi)$ (checkerboard, (1,1)/2) — main** | $b \le 0.13193$ ($B \le 0.017406$) | **$b \le 0.128547$ ($B \le 0.016524$)** |
| **$q = (\pi, \pi)$ — 100% exact energies only** | $b \le 0.13193$ ($B \le 0.017406$) | **$b \le 0.130115$ ($B \le 0.016930$)** |
| **Uniform over all $q \neq 0$ (ChargeCeiling 8 B)** | $b \le 0.1337$ ($B \le 0.017876$, $a \le 0.268$ generic) | *Not improved here* (see Scope Note below) |

**Scope Note (Honest Caveat).**
The full ChargeCeiling 8 B definition in Hubbard.lean quantifies uniformly over *all* nonzero wave vectors $q \neq 0$ on large tori. Our exact-rational certificate proves a new sharper ceiling specifically for the checkerboard wave vector $q = (\pi, \pi)$ (reducing the charge weight $B_{(\pi,\pi)}$ by 5.1% relative to the Foundation's (1,1)/2 bound 0.017406, and by 7.6% relative to the overall baseline 0.017876), using only a **4-operator** momentum-space $(k, k+q)$ bootstrap that verifies in **2.3 seconds** in pure Python standard library with zero floating-point arithmetic. For other wave vectors (in particular the hardest period-2 stripe $q = (\pi, 0)$ where the Foundation's Solution.lean uses 12,193 $D_2$ local word classes X5 to reach $b = 0.13369$, and generic $q$ via 5,637 $D_4$ classes F1), our compact 4-6 operator plane-wave and 959-class $D_4$ local relaxations gave $b \approx 0.154$ at $(\pi, 0)$ and $b \approx 0.175$--$0.195$ (universal 2-node) across the $\mu$ window, so they do not yet beat the uniform 0.1337 benchmark at all $q \neq 0$.

---

## 2. Proof Structure

### Step 1: Reduction from Finite Tori to a Modulated Infinite-Lattice Ground State
Let $\psi_m$ be a sequence of real ground states on $L \times L$ tori ($L = 4(m+1)$) at $N_\uparrow = N_\downarrow = 7L^2/16$ with $\mathrm{chargeWeight}((\pi,\pi), \psi_m) \to b^2$. Let $C_m = L^{-2}\sum_x (-1)^{x_1 + x_2} n_x$. Since $C_m$ is real, diagonal in the occupation basis, and satisfies $\|[C_m, A]\| = O(L^{-2})$ for every local operator $A$ and $\|[C_m, [H, C_m]]\| = O(L^{-2})$, selecting a narrow real polynomial bump $f_\delta(C_m)$ around a point $r \ge b$ in the support of the distribution of $C_m$ in $\psi_m$ yields real almost-ground-states $\tilde{\psi}_m = f_\delta(C_m)\psi_m / \|f_\delta(C_m)\psi_m\|$ with $\langle \tilde{\psi}_m | H | \tilde{\psi}_m \rangle - E_0(L, N) = O_\delta(L^{-2})$ and $\langle C_m \rangle_{\tilde{\psi}_m} \ge b - O(\delta)$.

Passing to a weak-* limit $\omega$ on the infinite-lattice CAR algebra and averaging over even-sublattice translations, spin-flip, and complex conjugation gives a real, spin-flip-invariant, period-2 state $\omega$ with translation-average $\bar{\omega}(A) = \lim_{L\to\infty} L^{-2}\sum_x \omega(T_x A)$ and staggered Fourier mode $\omega_q(A) = \lim_{L\to\infty} L^{-2}\sum_x (-1)^{x_1+x_2} \omega(T_x A)$ satisfying:
1. $\bar{\omega}(1) = 1$, $\omega_q(1) = 0$, $\bar{\omega}(n_{0\uparrow}) = 7/16$, $\omega_q(n_{0\uparrow} + n_{0\downarrow}) = 2\omega_q(n_{0\uparrow}) \ge b$.
2. $\bar{\omega}(h_0) = e(7/8)$ and, for every local operator $X$ and some subgradient $\mu \in \partial e(7/8)$:
   - **Positivity:** $\omega(X^\dagger X) \ge 0$,
   - **Ground-state commutator positivity:** $\omega(X^\dagger [H - \mu N, X]) \ge 0$,
   - **Stationarity:** $\omega([H - \mu N, X]) = 0$ (in particular $\bar{\omega}([H, X]) = 0$ and $\omega_q([H, X]) = 0$ for all number-conserving local $X$).
3. **Real & spin-flip symmetries:** $\bar{\omega}(A^\dagger) = \bar{\omega}(A)$, $\omega_q(A^\dagger) = \omega_q(A)$, $\bar{\omega}(\mathrm{sf}(A)) = \bar{\omega}(A)$, $\omega_q(\mathrm{sf}(A)) = \omega_q(A)$, and $\omega_q(T_s A) = (-1)^{s_1 + s_2} \omega_q(A)$.

### Step 2: Exact Certified Chemical-Potential Window
By convexity of the infinite-volume ground-state energy per site $e(n)$ and the accepted Physics Commons energy bounds at $U = 8, t = 1$:
- $e(7/8) \ge e_{\mathrm{lo}}(7/8) = -0.85250429$ (#5660, exact integer arithmetic),
- $e(7/8) \le e_{\mathrm{up}}(7/8) = -0.731144$ (#7031, proved rounding) or $-0.7213446$ (OpenRSI Foundation Lean, exact),
- $e(1) \le -0.480223122$ (#5902, exact),
- $e(3/4) \le -0.868677209$ (#5660/#7079, exact),
- $e(1/2) \le -0.966073221$ (#5902, exact),

every subgradient $\mu \in \partial e(7/8)$ lies in the exact rational interval
$$
\mu \in \left[\frac{113568931}{375000000},\; \frac{23267573}{7812500}\right] \approx [0.30285048,\; 2.97824934],
$$
and at every $\mu$ in this window,
$$
e(7/8) \le E_{\mathrm{ub}}(\mu) := \min\!\left(e_{\mathrm{up}}(7/8),\; e_{\mathrm{up}}(1) - \frac{\mu}{8},\; e_{\mathrm{up}}(3/4) + \frac{\mu}{8},\; e_{\mathrm{up}}(1/2) + \frac{3\mu}{8}\right).
$$

### Step 3: 4-Operator $(k, k+q)$ Plane-Wave Bootstrap and Exact-Interval Dual Trick
We use the 4 spin-up annihilation operators
$$
O_1 = c_{0\uparrow}, \quad O_2 = c_{0\uparrow} n_{0\downarrow}, \quad O_3 = \sum_{|d|=1} c_{d\uparrow} n_{0\downarrow}, \quad O_4 = \sum_{|d|=1} c_{0\uparrow}(c_{d\downarrow}^\dagger c_{0\downarrow} - c_{0\downarrow}^\dagger c_{d\downarrow}),
$$
which satisfy exact closed commutators $[H - \mu N, A_a(k)] = \sum_{b=1}^4 L(k, \mu)_{ab} A_b(k)$ for $a \in \{1, 2\}$ (verified algebraically in exact Fraction arithmetic by verify_h19.py).

On the $4 \times 4$ Brillouin-zone grid $k \in \{0, \pi/2, \pi, 3\pi/2\}^2$, every phase $e^{i k \cdot r} \in \{\pm 1, \pm i\}$ is an exact Gaussian integer and the 16 momenta partition into **8 unordered pairs** $\{k, k'\}$ with $k' = k + (\pi, \pi)$. For each pair $m \in \{0, \dots, 7\}$, the infinite-lattice ground-state conditions imply:
- $8 \times 8$ particle Gram matrix $\mathcal{M}_p(m) = \begin{pmatrix} G_0(k) & G_q(k) \\ G_q(k)^\dagger & G_0(k') \end{pmatrix} \succeq 0$,
- $8 \times 8$ hole Gram matrix $\mathcal{M}_h(m) = \begin{pmatrix} A_0(k) - G_0(k)^T & A_q(k) - \overline{G_q(k)} \\ A_q(k)^\dagger - G_q(k)^T & A_0(k') - G_0(k')^T \end{pmatrix} \succeq 0$,
- $4 \times 4$ particle and hole commutator matrices $\mathcal{K}_p(m, \mu) = \mathcal{K}_p(m, \mu)^\dagger \succeq 0$ and $\mathcal{K}_h(m, \mu) = \mathcal{K}_h(m, \mu)^\dagger \succeq 0$,
- exact real-space linking for $r \in \{(0,0), (1,0), (0,1)\}$, energy bound $e \le E_{\mathrm{ub}}(\mu)$, and 14 even-operator stationarity identities $\bar{\omega}([H, X]) = \omega_q([H, X]) = 0$.

**Exact Interval Certification in $\mu$.**
Because $\mathcal{K}_p(m, \mu) = \mathcal{K}_p(m, \mu_0) + (\mu - \mu_0) \mathcal{M}_p^{(\mathrm{sub})}(m)$ and $\mathcal{K}_h(m, \mu) = \mathcal{K}_h(m, \mu_0) - (\mu - \mu_0) \mathcal{M}_h^{(\mathrm{sub})}(m)$ are affine in $\mu$, shifting the dual matrices by
$$
\tilde{Y}_p(m, \mu) = Y_p(m) - (\mu - \mu_0)\iota(Z_p(m)), \qquad \tilde{Y}_h(m, \mu) = Y_h(m) + (\mu - \mu_0)\iota(Z_h(m))
$$
makes the dual operator identity **identically independent of $\mu$**. By convexity of the PSD cone, $\tilde{Y}_p(m, \mu) \succeq 0$ and $\tilde{Y}_h(m, \mu) \succeq 0$ hold for *every* $\mu \in [\mu_1, \mu_2]$ whenever $Y_p(m) \pm h\iota(Z_p(m)) \succeq 0$ and $Y_h(m) \pm h\iota(Z_h(m)) \succeq 0$ at $h = (\mu_2 - \mu_1)/2$.

For each interval, verify_h19.py reconstructs $Y_p(m)$ in exact Fraction arithmetic so that all $G_0(k), G_0(k'), G_q(k)$ coefficients vanish **identically**, certifies all 6 Hermitian matrices per pair via exact Fraction $LDL^T$ of their $2n \times 2n$ real symmetric block form $\begin{pmatrix} R & -I \\ I & R \end{pmatrix}$, and bounds all remaining real-space monomial residuals $r_0, r_q$ by their exact $\ell_1$ norm (since $\|c_P^\dagger c_Q\| \le 1$ on Fock space).

---

## 3. Certified Per-Interval Table (15 Intervals Covering $[\mu_{\min}, \mu_{\max}]$)

| # | $[\mu_1, \mu_2]$ | $b_{(\pi,\pi)}$ (#7031) | $B_{(\pi,\pi)}$ (#7031) | $b_{(\pi,\pi)}$ (Lean exact) | min $LDL^T$ pivot |
|---:|---|---:|---:|---:|---:|
| 1 | $[0.30285, 0.50000]$ | 0.113097 | 0.012791 | 0.113097 | 1.68e-06 |
| 2 | $[0.50000, 0.75000]$ | 0.119674 | 0.014322 | 0.119674 | 1.59e-06 |
| 3 | $[0.75000, 0.87500]$ | 0.123709 | 0.015304 | 0.123709 | 1.51e-06 |
| 4 | $[0.87500, 1.00000]$ | 0.127195 | 0.016179 | 0.127195 | 1.50e-06 |
| 5 | $[1.00000, 1.06250]$ | 0.128240 | 0.016445 | 0.128240 | 1.53e-06 |
| 6 | $[1.06250, 1.12500]$ | **0.128547** | **0.016524** | 0.129262 | 1.56e-06 |
| 7 | $[1.12500, 1.25000]$ | 0.127881 | 0.016354 | **0.130115** | 1.53e-06 |
| 8 | $[1.25000, 1.37500]$ | 0.126101 | 0.015901 | 0.128214 | 1.56e-06 |
| 9 | $[1.37500, 1.50000]$ | 0.124097 | 0.015400 | 0.126084 | 1.58e-06 |
| 10 | $[1.50000, 1.62500]$ | 0.122025 | 0.014890 | 0.123899 | 1.66e-06 |
| 11 | $[1.62500, 1.75000]$ | 0.119803 | 0.014353 | 0.121565 | 1.71e-06 |
| 12 | $[1.75000, 2.00000]$ | 0.117405 | 0.013784 | 0.119085 | 1.37e-06 |
| 13 | $[2.00000, 2.25000]$ | 0.123051 | 0.015141 | 0.123188 | 1.01e-05 |
| 14 | $[2.25000, 2.60000]$ | 0.113012 | 0.012772 | 0.113012 | 1.05e-05 |
| 15 | $[2.60000, 2.97825]$ | 0.097588 | 0.009523 | 0.097588 | 1.01e-05 |

---

## 4. Exact Reproduction

No external packages are required to verify the proof (Python 3 standard library only):

    python3 /workspace/pc4354-h19/verify_h19.py /workspace/pc4354-h19/cert_h19_pipi.json

This runs in ~2.3 seconds, checks all 720 Hermitian matrices via exact fractions.Fraction LDL^T, verifies contiguous coverage of $[\mu_{\min}, \mu_{\max}]$, and prints VERDICT: PROVED with exit code 0.

### Artifacts in /workspace/pc4354-h19/
- verify_h19.py: standalone stdlib-only exact-rational verifier.
- cert_h19_pipi.json: bundled 15-interval exact-rational dual certificate.
- build_all_certs_pipi.py, gen_cert_pipi.py: dual SDP certificate generator (CVXPY + SCS) and rationalizer.
- REPORT.md: this self-contained proof report.
- log.md: timestamped work log.
