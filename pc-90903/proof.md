# PC-90903: Exact Spectral, Plaquette, Superexchange, and Thermodynamic-Limit Bounds for the Undoped Three-Band CuO2 Emery-Hubbard Model

**Problem:** Physics Commons **PC-90903** (Issue #7942): *What is the charge gap of the undoped three-band copper-oxide plane at three parameter sets with the same magnon energy?*  
**Status:** **Partial progress** (5 unconditional exact theorems + 1 Exact Conditional Reduction Theorem, all verified in pure rational arithmetic by `verify_certificate.py`). The main target — certifying the thermodynamic-limit charge gap $\Delta_c$ at P1, P2, P3 to $0.10\text{ eV}$ and deciding compatibility with $2.0 \pm 0.1\text{ eV}$ — remains **OPEN**.

---

## 1. Frozen Model, Conventions, and Exact Rational Parameters

We adopt the exact hole-language three-band Hubbard (Emery) Hamiltonian of PC-90903 (#7942) and its reference implementation `one_body` in `gap.py`. On an $L \times L$ square lattice with periodic boundary conditions ($L \ge 2$ even), each unit cell $\mathbf{r} = (x, y) \in (\mathbb{Z}/L\mathbb{Z})^2$ carries three orbitals: one Cu $d$ orbital at $\mathbf{r}$, one O $p_x$ orbital at $\mathbf{r} + (\tfrac{1}{2}, 0)$, and one O $p_y$ orbital at $\mathbf{r} + (0, \tfrac{1}{2})$. With Fourier convention $o_{\mathbf{k}} = L^{-1}\sum_{\mathbf{r}} e^{-i\mathbf{k}\cdot\mathbf{r}} o_{\mathbf{r}}$ and $\psi_{\mathbf{k}\sigma} = (d_{\mathbf{k}\sigma}, p_{x\mathbf{k}\sigma}, p_{y\mathbf{k}\sigma})^T$:

$$H = \sum_{\mathbf{k}\sigma} \psi_{\mathbf{k}\sigma}^\dagger h(\mathbf{k}) \psi_{\mathbf{k}\sigma} + U_d \sum_{\mathbf{r}} n_{\mathbf{r}\uparrow}^d n_{\mathbf{r}\downarrow}^d,$$

$$h(\mathbf{k}) = \begin{pmatrix} 0 & -t_{pd}(1 - e^{-ik_x}) & -t_{pd}(1 - e^{-ik_y}) \\ -t_{pd}(1 - e^{ik_x}) & \Delta - 2t'_{pp}\cos k_x & -t_{pp}(1 - e^{ik_x})(1 - e^{-ik_y}) \\ -t_{pd}(1 - e^{ik_y}) & -t_{pp}(1 - e^{-ik_x})(1 - e^{ik_y}) & \Delta - 2t'_{pp}\cos k_y \end{pmatrix}.$$

There is no on-site oxygen repulsion ($U_p = 0$) and no intersite repulsion ($V_{pd} = 0$). In real space, $t'_{pp}$ hops between $p_x(\mathbf{r})$ and $p_x(\mathbf{r}+\hat{x})$ (and between $p_y(\mathbf{r})$ and $p_y(\mathbf{r}+\hat{y})$) **across** a Cu site with amplitude $-t'_{pp}$. The three exact rational parameter sets (in eV) are:

| Set | $U_d$ | $t_{pd}$ | $t_{pp}$ | $t'_{pp}$ | $\Delta$ | $\varepsilon_L = \Delta - 2t_{pp} + t'_{pp}$ |
|---|---:|---:|---:|---:|---:|---:|
| P1 | $65429/10000 = 6.5429$ | $1335/1000 = 1.335$ | $654/1000 = 0.654$ | $126/1000 = 0.126$ | $60019/10000 = 6.0019$ | $48199/10000 = 4.8199$ |
| P2 | $65429/10000 = 6.5429$ | $1500/1000 = 1.500$ | $654/1000 = 0.654$ | $126/1000 = 0.126$ | $71079/10000 = 7.1079$ | $59259/10000 = 5.9259$ |
| P3 | $94000/10000 = 9.4000$ | $1500/1000 = 1.500$ | $654/1000 = 0.654$ | $126/1000 = 0.126$ | $65480/10000 = 6.5480$ | $53660/10000 = 5.3660$ |

Let $E_L(N)$ be the ground-state energy of $H$ with $N$ holes on the periodic $L \times L$ torus (minimized over all spin and momentum sectors), and for even $L$:

$$\Delta_c(L) = E_L(L^2 + 1) + E_L(L^2 - 1) - 2E_L(L^2), \qquad \Delta_c = \lim_{L \to \infty} \Delta_c(L), \qquad e_0(n_h) = \lim_{L \to \infty} \frac{E_L(n_h L^2)}{L^2}.$$

---

## 2. Theorem 1: Exact Gauge Equivalence and Complete Analytical 3-Band Bloch Spectrum ($U_d = 0$)

### Statement
Let $s_x = \sin(k_x/2)$, $s_y = \sin(k_y/2)$, $u = s_x^2 \in [0, 1]$, $v = s_y^2 \in [0, 1]$, and define the momentum-dependent diagonal unitary $U(\mathbf{k}) = \mathrm{diag}(1, i e^{ik_x/2}, i e^{ik_y/2})$.

1. **Exact Real-Symmetric Gauge Equivalence & Symmetries:** For all $\mathbf{k} \in \mathbb{T}^2$,
   $$\tilde{h}(\mathbf{k}) := U(\mathbf{k})^\dagger h(\mathbf{k}) U(\mathbf{k}) = \begin{pmatrix} 0 & 2t_{pd} s_x & 2t_{pd} s_y \\ 2t_{pd} s_x & \Delta - 2t'_{pp}(1 - 2u) & -4t_{pp} s_x s_y \\ 2t_{pd} s_y & -4t_{pp} s_x s_y & \Delta - 2t'_{pp}(1 - 2v) \end{pmatrix}.$$
   The spectrum $\varepsilon_1(\mathbf{k}) \le \varepsilon_2(\mathbf{k}) \le \varepsilon_3(\mathbf{k})$ depends only on $(u, v) \in [0, 1]^2$, is invariant under $C_{4v}$ ($u \leftrightarrow v$, sign flips of $s_x, s_y$), and is invariant under $t_{pd} \mapsto -t_{pd}$ via the local unitary $d_{\mathbf{r}\sigma} \mapsto -d_{\mathbf{r}\sigma}$ (which commutes with $U_d \sum_{\mathbf{r}} n_{\mathbf{r}\uparrow}^d n_{\mathbf{r}\downarrow}^d$, so the full interacting spectrum is invariant under $t_{pd} \mapsto -t_{pd}$).

2. **Exact High-Symmetry Eigenvalues:** Let $\mu := \Delta - 2t'_{pp}$, $a_X := \Delta + 2t'_{pp}$, $a_M := \Delta + 2t'_{pp} - 4t_{pp}$, and $\Lambda := \Delta + 2t'_{pp} + 4t_{pp}$. Then:
   - At $\Gamma = (0, 0)$: $\{0,\; \mu,\; \mu\}$.
   - At $X = (\pi, 0)$: $\{\tfrac{1}{2}(a_X - \sqrt{a_X^2 + 16t_{pd}^2}),\; \mu,\; \tfrac{1}{2}(a_X + \sqrt{a_X^2 + 16t_{pd}^2})\}$.
   - At $M = (\pi, \pi)$: $\{\tfrac{1}{2}(a_M - \sqrt{a_M^2 + 32t_{pd}^2}),\; \tfrac{1}{2}(a_M + \sqrt{a_M^2 + 32t_{pd}^2}),\; \Lambda\}$.

3. **Exact Global Band Edges over All $\mathbf{k} \in \mathbb{T}^2$:** For any parameter set with $t_{pd}, t_{pp}, t'_{pp}, \mu > 0$ satisfying the four exact algebraic inequalities
   $$(i)\; \frac{t_{pd}^2}{-\varepsilon_1(M)} > t'_{pp}, \quad (ii)\; 2t_{pd}^2 > \mu(t_{pp} - t'_{pp}), \quad (iii)\; 0 < \varepsilon_2(M) - \mu < 4t'_{pp} + \frac{4t_{pd}^2}{\varepsilon_2(M)}, \quad (iv)\; \frac{t_{pd}^2}{\Lambda} < t_{pp},$$
   all six global band edges are attained at $\Gamma$ and $M$:
   - **Band 1 ($d$-$p$ bonding):** $\min \varepsilon_1 = \varepsilon_1(M)$ (unique at $M$), $\max \varepsilon_1 = 0$ (unique at $\Gamma$), bandwidth $W_1 = -\varepsilon_1(M)$.
   - **Band 2 (lower oxygen):** $\min \varepsilon_2 = \mu = \Delta - 2t'_{pp}$ (attained on the entire cross $k_x = 0$ or $k_y = 0$), $\max \varepsilon_2 = \varepsilon_2(M)$ (unique at $M$), bandwidth $W_2 = \varepsilon_2(M) - \mu$.
   - **Band 3 (upper oxygen):** $\min \varepsilon_3 = \mu$ (at $\Gamma$, touching Band 2), $\max \varepsilon_3 = \Lambda = \Delta + 2t'_{pp} + 4t_{pp}$ (unique at $M$), universal bandwidth $W_3 = 4(t_{pp} + t'_{pp})$.
   - **Interband gap:** $\Delta_{\mathrm{CT}}^{(0)} = \min \varepsilon_2 - \max \varepsilon_1 = \Delta - 2t'_{pp}$, while the $U_d = 0$ undoped ($N = L^2$) charge gap vanishes (Band 1 is half-filled).

All four conditions $(i)$–$(iv)$ hold strictly for P1, P2, and P3 (certificates `P01`–`P06`), giving $W_3 = \frac{78}{25} = 3.12\text{ eV}$ identically for all three sets.

### Proof
**Part 1.** Using $1 - e^{-ik_\alpha} = 2i s_\alpha e^{-ik_\alpha/2}$ and $1 - e^{ik_\alpha} = -2i s_\alpha e^{ik_\alpha/2}$, direct entrywise multiplication of $U(\mathbf{k})^\dagger h(\mathbf{k}) U(\mathbf{k})$ gives:
- $(0,1)$: $(-t_{pd})(2i s_x e^{-ik_x/2})(i e^{ik_x/2}) = 2t_{pd} s_x$, and similarly $(0,2) = 2t_{pd} s_y$;
- $(1,2)$: $(-i e^{-ik_x/2})(-t_{pp})(-2i s_x e^{ik_x/2})(2i s_y e^{-ik_y/2})(i e^{ik_y/2}) = -4t_{pp} s_x s_y$;
- $(1,1)$ and $(2,2)$: $\Delta - 2t'_{pp}\cos k_\alpha = \Delta - 2t'_{pp}(1 - 2s_\alpha^2)$.
Conjugation by $\mathrm{diag}(1, -1, 1)$ flips $s_x \mapsto -s_x$, conjugation by $\mathrm{diag}(1, 1, -1)$ flips $s_y \mapsto -s_y$, swapping coordinates $1 \leftrightarrow 2$ exchanges $s_x \leftrightarrow s_y$, and conjugation by $\mathrm{diag}(-1, 1, 1)$ flips $t_{pd} \mapsto -t_{pd}$.

**Part 2.** Substituting $(s_x, s_y) = (0, 0)$, $(1, 0)$, and $(1, 1)$ yields diagonal ($Gamma$), $2\times 2 \oplus 1\times 1$ ($X$), and $(d, \frac{p_x+p_y}{\sqrt{2}}) \oplus \frac{p_x-p_y}{\sqrt{2}}$ ($M$) block reductions with the stated eigenvalues.

**Part 3.** We prove all six global bounds analytically on $(u, v) \in [0, 1]^2$:

- **Band 1 maximum ($\varepsilon_1(\mathbf{k}) \le 0$):** By Rayleigh-Ritz with $e_1 = (1, 0, 0)^T$, $\varepsilon_1(\mathbf{k}) \le e_1^T \tilde{h}(\mathbf{k}) e_1 = 0$. If $(s_x, s_y) \neq (0, 0)$, then $\tilde{h}(\mathbf{k}) e_1 = (0, 2t_{pd}s_x, 2t_{pd}s_y)^T \neq 0$, so $e_1$ is not an eigenvector and $\varepsilon_1(\mathbf{k}) < 0$.

- **Band 1 minimum ($\varepsilon_1(\mathbf{k}) \ge \lambda := \varepsilon_1(M)$):** Since $-\lambda > 0$, $\tilde{h}(\mathbf{k}) - \lambda I \succeq 0$ holds if and only if the $2 \times 2$ Schur complement on the $(1, 1)$ entry $-\lambda > 0$ is positive semidefinite:
  $$S(\mathbf{k}; \lambda) = \begin{pmatrix} \mu - \lambda - \alpha u & -\beta s_x s_y \\ -\beta s_x s_y & \mu - \lambda - \alpha v \end{pmatrix}, \qquad \alpha := \frac{4t_{pd}^2}{-\lambda} - 4t'_{pp}, \quad \beta := 4t_{pp} + \frac{4t_{pd}^2}{-\lambda}.$$
  At $M$ ($u = v = 1$), $\lambda = \varepsilon_1(M)$ satisfies $\Delta + 2t'_{pp} - 4t_{pp} - \lambda = \frac{8t_{pd}^2}{-\lambda}$, i.e. $\mu - \lambda - \alpha = \beta$. Hence $S_{11} = \beta + \alpha(1-u)$ and $S_{22} = \beta + \alpha(1-v)$. By hypothesis $(i)$, $\alpha > 0$ and $\beta > 0$, so for all $u, v \in [0, 1]$, $S_{11} \ge \beta > 0$, $S_{22} \ge \beta > 0$, and
  $$\det S = \big(\beta + \alpha(1-u)\big)\big(\beta + \alpha(1-v)\big) - \beta^2 uv \ge \beta^2(1 - uv) \ge 0,$$
  with equality if and only if $u = v = 1$ (i.e., $\mathbf{k} = M$).

- **Band 2 minimum ($\varepsilon_2(\mathbf{k}) \ge \mu = \Delta - 2t'_{pp}$):** Direct expansion of $P_{\mathbf{k}}(\mu) := \det(\mu I - \tilde{h}(\mathbf{k}))$ using $d_1 - \mu = 4t'_{pp} u$ and $d_2 - \mu = 4t'_{pp} v$ yields the exact identity
  $$P_{\mathbf{k}}(\mu) = 16 u v (t_{pp} + t'_{pp})\big[2t_{pd}^2 - \mu(t_{pp} - t'_{pp})\big].$$
  By hypothesis $(ii)$, $P_{\mathbf{k}}(\mu) \ge 0$ for all $(u, v) \in [0, 1]^2$, with $P_{\mathbf{k}}(\mu) = 0$ if and only if $uv = 0$ (the cross $k_x = 0$ or $k_y = 0$). Since $\varepsilon_1(\mathbf{k}) \le 0 < \mu$, we have $\mu - \varepsilon_1(\mathbf{k}) > 0$. If $\varepsilon_2(\mathbf{k}) < \mu < \varepsilon_3(\mathbf{k})$, then $P_{\mathbf{k}}(\mu) = (\mu - \varepsilon_1)(\mu - \varepsilon_2)(\mu - \varepsilon_3) < 0$, contradiction. Moreover, on the connected torus $\mathbb{T}^2$, $\varepsilon_3(\mathbf{k})$ cannot drop below $\mu$ without crossing $\mu$ (which only happens on $uv = 0$, where the explicit eigenvalues are $\mu$ and $\tfrac{1}{2}(d_\alpha \pm \sqrt{d_\alpha^2 + 16t_{pd}^2 s_\alpha^2})$ with upper root $\ge \mu$). Hence $\varepsilon_2(\mathbf{k}) \ge \mu$ and $\varepsilon_3(\mathbf{k}) \ge \mu$ everywhere, with equality for $\varepsilon_2$ on $uv = 0$ and for $\varepsilon_3$ at $\Gamma$.

- **Band 2 maximum ($\varepsilon_2(\mathbf{k}) \le \Lambda_2 := \varepsilon_2(M)$):** By Sylvester's law of inertia on $\Lambda_2 I - \tilde{h}(\mathbf{k})$ (with $\Lambda_2 > 0$), $\varepsilon_2(\mathbf{k}) > \Lambda_2$ holds if and only if the $2 \times 2$ Schur complement
  $$T(u, v) = \begin{pmatrix} A - B u & C s_x s_y \\ C s_x s_y & A - B v \end{pmatrix}, \quad A := \Lambda_2 - \mu, \; B := 4t'_{pp} + \frac{4t_{pd}^2}{\Lambda_2}, \; C := 4t_{pp} - \frac{4t_{pd}^2}{\Lambda_2}$$
  is strictly negative definite ($T \prec 0$). By hypothesis $(iii)$, $0 < A < B$, and the defining equation $\Lambda_2^2 - a_M \Lambda_2 - 8t_{pd}^2 = 0$ is equivalent to $B - A = C > 0$. If $T(u, v) \prec 0$, then necessarily $T_{11} = A - Bu < 0$ and $T_{22} = A - Bv < 0$, forcing $(u, v) \in (A/B, 1]^2$. On the closed rectangle $[A/B, 1]^2$, using $B^2 - C^2 = 2AB - A^2$,
  $$\det T(u, v) = A^2 - AB(u + v) + (2AB - A^2)uv$$
  is bilinear in $(u, v)$, hence attains its maximum at the four corners: $\det T(1, 1) = 0$, $\det T(A/B, 1) = \det T(1, A/B) = -C^2 (A/B) < 0$, and $\det T(A/B, A/B) = -C^2(A/B)^2 < 0$. Thus $\det T(u, v) \le 0$ on $[A/B, 1]^2$, contradicting $T \prec 0$ (which requires $\det T > 0$). Hence $\varepsilon_2(\mathbf{k}) \le \varepsilon_2(M)$ everywhere, with strict inequality for $(u, v) \neq (1, 1)$.

- **Band 3 maximum ($\varepsilon_3(\mathbf{k}) \le \Lambda = \Delta + 2t'_{pp} + 4t_{pp}$):** By Schur complement on the $(1, 1)$ entry $\Lambda > 0$, $\Lambda I - \tilde{h}(\mathbf{k}) \succeq 0$ holds iff
  $$D(u, v) = \begin{pmatrix} \gamma + \delta(1-u) & \gamma s_x s_y \\ \gamma s_x s_y & \gamma + \delta(1-v) \end{pmatrix} \succeq 0, \quad \gamma := 4\Big(t_{pp} - \frac{t_{pd}^2}{\Lambda}\Big), \; \delta := 4t'_{pp} + \frac{4t_{pd}^2}{\Lambda}.$$
  By hypothesis $(iv)$, $\gamma > 0$ and $\delta > 0$, so $D_{11}, D_{22} \ge \gamma > 0$ and $\det D \ge \gamma^2(1 - uv) \ge 0$ with equality iff $u = v = 1$ ($M$). $\square$

---

## 3. Theorem 2: Exact Atomic-Limit ZSA Classification and Oxygen-Hopping Regime Crossover

### Statement
In the atomic limit ($t_{pd} = t_{pp} = t'_{pp} = 0$) with $U_p = V_{pd} = 0$ on any $L \times L$ torus:
1. $E_L^{\mathrm{at}}(L^2) = 0$, $E_L^{\mathrm{at}}(L^2 - 1) = 0$, and $E_L^{\mathrm{at}}(L^2 + 1) = \min(\Delta, U_d)$, so the exact atomic charge gap is
   $$\Delta_c^{\mathrm{at}} = \min(\Delta, U_d).$$
2. For the three PC-90903 parameter sets (certificate `P07`):
   - **P1:** $\Delta = 6.0019 < U_d = 6.5429 \implies$ atomic **charge-transfer** insulator, $\Delta_c^{\mathrm{at}}(\mathrm{P1}) = 6.0019\text{ eV}$.
   - **P2:** $U_d = 6.5429 < \Delta = 7.1079 \implies$ atomic **Mott-Hubbard** side ($\Delta - U_d = +0.5650\text{ eV}$), $\Delta_c^{\mathrm{at}}(\mathrm{P2}) = 6.5429\text{ eV}$.
   - **P3:** $\Delta = 6.5480 < U_d = 9.4000 \implies$ atomic **charge-transfer** insulator, $\Delta_c^{\mathrm{at}}(\mathrm{P3}) = 6.5480\text{ eV}$.
3. Turning on oxygen-oxygen hopping $(t_{pp}, t'_{pp})$ lowers the $B_{1g}$ ligand energy by $2t_{pp} - t'_{pp} = 1.1820\text{ eV}$ to $\varepsilon_L = \Delta - 2t_{pp} + t'_{pp}$, moving **P2 across the Zaanen-Sawatzky-Allen (ZSA) boundary** into the renormalized charge-transfer regime ($\varepsilon_L(\mathrm{P2}) = 5.9259 < U_d(\mathrm{P2}) = 6.5429\text{ eV}$), while keeping P1 ($4.8199 < 6.5429$) and P3 ($5.3660 < 9.4000$) deep in the charge-transfer regime.

### Proof
At $t_{pd} = t_{pp} = t'_{pp} = 0$, $H_{\mathrm{at}} = \Delta \sum_{\mathbf{r}} (n_{\mathbf{r}}^{p_x} + n_{\mathbf{r}}^{p_y}) + U_d \sum_{\mathbf{r}} n_{\mathbf{r}\uparrow}^d n_{\mathbf{r}\downarrow}^d \succeq 0$ is diagonal in the occupation basis. For $N \le L^2$, placing at most one hole on each of the $L^2$ Cu $d$ orbitals achieves $E_L^{\mathrm{at}}(N) = 0$. For $N = L^2 + 1$, by the pigeonhole principle either at least one oxygen orbital is occupied (cost $\ge \Delta$) or some Cu $d$ orbital is doubly occupied (cost $\ge U_d$); both values are attained, giving $E_L^{\mathrm{at}}(L^2 + 1) = \min(\Delta, U_d)$. The rational comparisons for P1, P2, P3 follow directly. $\square$

---

## 4. Theorem 3: Exact 5-Orbital Single-CuO4-Plaquette Diagonalization, Zhang-Rice Singlet Binding, and Exact Plaquette Charge Gap

### Statement
Consider a single $\mathrm{CuO}_4$ plaquette with central Cu orbital $d$ and four surrounding oxygen orbitals $(p_{x,R}, p_{x,L}, p_{y,U}, p_{y,D})$ inheriting the exact PC-90903 couplings $(-t_{pd}, +t_{pd}, -t_{pd}, +t_{pd})$, nearest-neighbor O-O hops $\pm t_{pp}$, across-Cu O-O hops $-t'_{pp}$ between $(p_{x,L}, p_{x,R})$ and $(p_{y,D}, p_{y,U})$, oxygen diagonal $\Delta$, and Cu repulsion $U_d n_{d\uparrow} n_{d\downarrow}$ ($U_p = 0$).

1. **Exact $C_{4v}$ Decoupling:** In the orthonormal $C_{4v}$ ligand basis
   $$|L\rangle = \tfrac{1}{2}(|p_{x,R}\rangle - |p_{x,L}\rangle + |p_{y,U}\rangle - |p_{y,D}\rangle) \; (B_{1g}), \qquad |A\rangle = \tfrac{1}{2}(|p_{x,R}\rangle - |p_{x,L}\rangle - |p_{y,U}\rangle + |p_{y,D}\rangle) \; (A_{1g}),$$
   $$|E_x\rangle = \tfrac{1}{\sqrt{2}}(|p_{x,R}\rangle + |p_{x,L}\rangle), \qquad |E_y\rangle = \tfrac{1}{\sqrt{2}}(|p_{y,U}\rangle + |p_{y,D}\rangle) \; (E_u),$$
   the 5-orbital interacting plaquette Hamiltonian decomposes **exactly** (in all hole sectors $N_h \in \{0, \dots, 10\}$) as
   $$H_{\mathrm{plaq}} = H_{dL} + \varepsilon_{A_{1g}} n_A + \varepsilon_{E_u}(n_{E_x} + n_{E_y}),$$
   where $\varepsilon_L = \Delta - 2t_{pp} + t'_{pp}$, $\varepsilon_{E_u} = \Delta - t'_{pp}$, $\varepsilon_{A_{1g}} = \Delta + 2t_{pp} + t'_{pp}$, and $H_{dL}$ is the 2-orbital interacting $(d, L)$ Hubbard dimer:
   $$H_{dL} = \sum_\sigma \big(\varepsilon_L n_{L\sigma} - 2t_{pd}(d_\sigma^\dagger L_\sigma + L_\sigma^\dagger d_\sigma)\big) + U_d n_{d\uparrow} n_{d\downarrow}.$$

2. **Exact Ground States for $N_h = 0, 1, 2$ and Excited-State Hierarchy:**
   - $E_0^{\mathrm{plaq}}(0) = 0$.
   - $E_0^{\mathrm{plaq}}(1) = \tfrac{1}{2}(\varepsilon_L - \sqrt{\varepsilon_L^2 + 16t_{pd}^2}) < 0 < \varepsilon_{E_u} < \varepsilon_{A_{1g}}$.
   - For $N_h = 2$, the $(d, L)$ spin-singlet ($S=0$) sector is governed by the $3 \times 3$ matrix
     $$M_{S=0}^{(d,L)} = \begin{pmatrix} U_d & -2\sqrt{2}\,t_{pd} & 0 \\ -2\sqrt{2}\,t_{pd} & \varepsilon_L & -2\sqrt{2}\,t_{pd} \\ 0 & -2\sqrt{2}\,t_{pd} & 2\varepsilon_L \end{pmatrix},$$
     whose characteristic polynomial is the exact rational cubic
     $$P_{\mathrm{ZR}}(\lambda) = \lambda^3 - (U_d + 3\varepsilon_L)\lambda^2 + (3U_d\varepsilon_L + 2\varepsilon_L^2 - 16t_{pd}^2)\lambda - \big(2U_d\varepsilon_L^2 - 8t_{pd}^2(U_d + 2\varepsilon_L)\big).$$
     For all three PC-90903 sets, $P_{\mathrm{ZR}}$ has three distinct real roots, and its unique lowest root $E_{\mathrm{ZR}}$ satisfies the strict hierarchy
     $$E_{\mathrm{ZR}} < E_0^{\mathrm{plaq}}(1) + \varepsilon_{E_u} < \varepsilon_L = E_{S=1}^{(d,L)} < 2\varepsilon_{E_u}.$$
     In particular, the Zhang-Rice singlet is the unique $N_h = 2$ ground state, while (because $U_p = 0$) the **first excited state** in $N_h = 2$ is the non-bonding $E_u$ excitation ($S=0, 1$ degenerate), lying $0.13$–$0.29\text{ eV}$ below the $(d, L)$ spin-triplet $\varepsilon_L$.

3. **Certified Plaquette Charge Gaps & Strict Ordering:** Defining $\Delta_c^{\mathrm{plaq}} = E_0^{\mathrm{plaq}}(2) + E_0^{\mathrm{plaq}}(0) - 2E_0^{\mathrm{plaq}}(1)$ (certificates `P08`–`P12`):
   - **P1:** $E_0(1) \approx -1.186821\text{ eV}$, $E_{\mathrm{ZR}} \approx 0.752994\text{ eV}$, $\Delta_c^{\mathrm{plaq}}(\mathrm{P1}) \in (3.126635, 3.126637)\text{ eV}$, $E_{\mathrm{nb}} - E_{\mathrm{ZR}} > 3.936\text{ eV}$, $E_T - E_{\mathrm{ZR}} > 4.066\text{ eV}$.
   - **P2:** $E_0(1) \approx -1.253574\text{ eV}$, $E_{\mathrm{ZR}} \approx 1.011374\text{ eV}$, $\Delta_c^{\mathrm{plaq}}(\mathrm{P2}) \in (3.518520, 3.518522)\text{ eV}$, $E_{\mathrm{nb}} - E_{\mathrm{ZR}} > 4.716\text{ eV}$, $E_T - E_{\mathrm{ZR}} > 4.914\text{ eV}$.
   - **P3:** $E_0(1) \approx -1.341735\text{ eV}$, $E_{\mathrm{ZR}} \approx 1.256169\text{ eV}$, $\Delta_c^{\mathrm{plaq}}(\mathrm{P3}) \in (3.939637, 3.939639)\text{ eV}$, $E_{\mathrm{nb}} - E_{\mathrm{ZR}} > 3.824\text{ eV}$, $E_T - E_{\mathrm{ZR}} > 4.109\text{ eV}$.
   Hence $\Delta_c^{\mathrm{plaq}}(\mathrm{P1}) < \Delta_c^{\mathrm{plaq}}(\mathrm{P2}) < \Delta_c^{\mathrm{plaq}}(\mathrm{P3})$, with certified differences $\Delta_c^{\mathrm{plaq}}(\mathrm{P2}) - \Delta_c^{\mathrm{plaq}}(\mathrm{P1}) \in (0.39188, 0.39189)\text{ eV}$ and $\Delta_c^{\mathrm{plaq}}(\mathrm{P3}) - \Delta_c^{\mathrm{plaq}}(\mathrm{P1}) \in (0.81300, 0.81301)\text{ eV}$.

### Proof
Direct rational matrix conjugation $Q^T H_0^{\mathrm{plaq}} Q$ with the integer orthogonal matrix $Q$ whose columns represent $(2d, 2L, 2A, \sqrt{2}E_x, \sqrt{2}E_y)$ yields exact block diagonalization into the $2 \times 2$ $(d, L)$ block and three diagonal entries $\varepsilon_{A_{1g}}, \varepsilon_{E_u}, \varepsilon_{E_u}$ (verified entrywise in `P08`). Because $U_d n_{d\uparrow} n_{d\downarrow}$ acts solely on $d$, the modes $A, E_x, E_y$ commute with $H_{dL}$ and remain exact free fermions for every $N_h$. Exhausting all partitions $N_h = n_{dL} + n_{\mathrm{nb}} = 2$:
- $(2, 0)$: lowest singlet root $E_{\mathrm{ZR}}$ of $P_{\mathrm{ZR}}(\lambda) = \det(\lambda I - M_{S=0}^{(d,L)})$, and unique triplet $|d_\uparrow L_\uparrow\rangle$ of energy $\varepsilon_L$;
- $(1, 1)$: lowest energy $E_0^{\mathrm{plaq}}(1) + \varepsilon_{E_u}$;
- $(0, 2)$: lowest energy $2\varepsilon_{E_u}$.
Exact Sturm-chain root counting and rational bisection (`P09`–`P12`) certify all brackets and strict inequalities. $\square$

---

## 5. Theorem 4: Exact Non-Perturbative Cu2O Superexchange, 4th-Order Algebraic Identity, and Magnon-Scale Clustering

### Statement
Consider the 3-orbital $\mathrm{Cu}_2\mathrm{O}$ bridge $(d_1, p, d_2)$ with $N_h = 2$ holes, oxygen energy $\Delta$, hopping $-t_{pd}$ on $(d_1, p)$ and $+t_{pd}$ on $(p, d_2)$ (unitarily equivalent via $d_2 \mapsto -d_2$ to $(-t_{pd}, -t_{pd})$), and Cu repulsion $U_d$ on $d_1, d_2$.

1. **Exact Fock-Space Block Reduction:** Under reflection $P: d_1 \leftrightarrow d_2, p \mapsto p$ and spin $SU(2)$, the $S=1$ ground state lies in the $2 \times 2$ odd-parity block with exact characteristic polynomial
   $$Q_2(\lambda) = \lambda(\lambda - \Delta) - 2t_{pd}^2, \qquad E_T = \frac{\Delta - \sqrt{\Delta^2 + 8t_{pd}^2}}{2},$$
   and the $S=0$ ground state lies in the $4 \times 4$ even-parity singlet block spanned by $\{|d_{1\uparrow}d_{2\downarrow}\rangle + |d_{2\uparrow}d_{1\downarrow}\rangle,\; |d_{1\uparrow}d_{1\downarrow}\rangle + |d_{2\uparrow}d_{2\downarrow}\rangle,\; |d_{1\uparrow}p_\downarrow\rangle + |p_\uparrow d_{1\downarrow}\rangle + |d_{2\uparrow}p_\downarrow\rangle + |p_\uparrow d_{2\downarrow}\rangle,\; |p_\uparrow p_\downarrow\rangle\}$ with exact rational quartic characteristic polynomial
   $$Q_4(\lambda) = \lambda(\lambda - U_d)(\lambda - \Delta)(\lambda - 2\Delta) - 2t_{pd}^2\big[4\lambda^2 - (3U_d + 4\Delta)\lambda + 2U_d\Delta\big].$$

2. **Exact Algebraic Derivation of 4th-Order Superexchange:** Expanding $E_T$ and $E_S$ in powers of $s := t_{pd}^2$ directly from $Q_2(E_T) = 0$ and $Q_4(E_S) = 0$ yields the exact identities
   $$E_T = -\frac{2t_{pd}^2}{\Delta} + \frac{4t_{pd}^4}{\Delta^3} + O(t_{pd}^6), \qquad E_S = -\frac{2t_{pd}^2}{\Delta} - \frac{4t_{pd}^4}{U_d\Delta^2} + O(t_{pd}^6),$$
   whence the $O(t_{pd}^2)$ terms cancel identically and the exact 4th-order superexchange coupling is
   $$J^{(4)} = E_T - E_S + O(t_{pd}^6) = \frac{4t_{pd}^4}{\Delta^2}\left(\frac{1}{U_d} + \frac{1}{\Delta}\right).$$

3. **Certified Non-Perturbative Superexchange Clustering Across P1, P2, P3:** Via exact Sturm bisection of $Q_2$ and $Q_4$ (certificates `P13`–`P14`):
   - **P1:** $J_{\mathrm{Cu}_2\mathrm{O}}(\mathrm{P1}) \in (94.249, 94.251)\text{ meV}$ ($J^{(4)} = 112.671\text{ meV}$);
   - **P2:** $J_{\mathrm{Cu}_2\mathrm{O}}(\mathrm{P2}) \in (100.323, 100.325)\text{ meV}$ ($J^{(4)} = 117.649\text{ meV}$);
   - **P3:** $J_{\mathrm{Cu}_2\mathrm{O}}(\mathrm{P3}) \in (100.906, 100.908)\text{ meV}$ ($J^{(4)} = 122.371\text{ meV}$).
   In particular, P2 and P3 agree non-perturbatively to better than $0.67\%$, and all three lie within $7.1\%$ of one another, explaining algebraically why increasing $t_{pd}$ (P1 $\to$ P2) is compensated by larger $\Delta$, and increasing $U_d$ (P2 $\to$ P3) is compensated by smaller $\Delta$, keeping the magnetic exchange scale nearly invariant while splitting the charge gap by $0.81\text{ eV}$ at the plaquette level.

### Proof
Constructing the full $3 \times 3$ ($S_z = 1$) and $9 \times 9$ ($S_z = 0$) Fock-space matrices and verifying $H_0 W = W M_{\mathrm{sim}}$ in exact rational arithmetic proves both invariant-subspace reductions (`P13`). Substituting $E_T = a_1 s + a_2 s^2 + O(s^3)$ into $Q_2$ gives $-\Delta a_1 - 2 = 0 \implies a_1 = -2/\Delta$ and $a_1^2 - \Delta a_2 = 0 \implies a_2 = +4/\Delta^3$. Substituting $E_S = a_1 s + b_2 s^2 + O(s^3)$ into $Q_4$ gives $s^1$-coefficient $-2U_d\Delta^2 a_1 - 4U_d\Delta = 0$ and $s^2$-coefficient
$$-2U_d\Delta^2 b_2 + (3U_d\Delta + 2\Delta^2)a_1^2 + 2(3U_d + 4\Delta)a_1 = -2U_d\Delta^2 b_2 - 8 = 0 \implies b_2 = -\frac{4}{U_d\Delta^2}.$$
Subtracting $a_2 - b_2 = \frac{4}{\Delta^2}(\frac{1}{U_d} + \frac{1}{\Delta})$ yields $J^{(4)}$. Sturm bisection of $Q_2$ and $Q_4$ certifies the non-perturbative brackets (`P14`). $\square$

---

## 6. Theorem 5: Exact Thermodynamic-Limit Bounds on the Ground-State Energy per Unit Cell $e_0(1)$

### Statement
For every even $L \ge 2$ and every $U_d \ge 0$:

1. **Exact Zero-Overlap Plaquette-Sum Decomposition & Anderson Lower Bound:** The full periodic-torus Hamiltonian decomposes identically as
   $$H = \sum_{\mathbf{r}} H_{\mathrm{cell}}(\mathbf{r}),$$
   where $H_{\mathrm{cell}}(\mathbf{r})$ is the exact single-$\mathrm{CuO}_4$-plaquette Hamiltonian centered at $\mathbf{r}$ with **halved** oxygen on-site energy $\Delta/2$ (and full $U_d, t_{pd}, t_{pp}, t'_{pp}$). Consequently, for every chemical potential $\mu \in \mathbb{R}$ and every hole number $N$,
   $$\frac{E_L(N)}{L^2} \ge \mu \frac{N}{L^2} + E_0\!\left(H_{\mathrm{cell}}(\mathbf{r}) - \mu n_{\mathbf{r}}^d - \frac{\mu}{2}\sum_{o \in \partial\mathbf{r}} n^o\right).$$
   Evaluating at certified rational $\mu^*$ (certificate `P16`) gives unconditional lower bounds for all $L \ge 2$:
   - **P1** ($\mu^* = -27/50$): $e_0(1) \ge -2.0061\text{ eV/cell}$;
   - **P2** ($\mu^* = -17/50$): $e_0(1) \ge -2.0951\text{ eV/cell}$;
   - **P3** ($\mu^* = -11/50$): $e_0(1) \ge -2.1685\text{ eV/cell}$.

2. **Monotonicity Lower Bound:** Since $U_d \sum_{\mathbf{r}} n_{\mathbf{r}\uparrow}^d n_{\mathbf{r}\downarrow}^d \succeq 0$, $e_0(1; U_d) \ge e_0(1; 0) \ge \varepsilon_1(M)$ for all $U_d \ge 0$.

3. **Exact $U_d$-Independent Ferromagnetic Variational Upper Bound:** For every even $L \ge 4$, every $U_d \ge 0$ (including $U_d = \infty$), and every $c \in \big(0,\; \frac{4t_{pd}}{\Delta + 2t'_{pp}}\big]$,
   $$\frac{E_L(L^2; U_d)}{L^2} \le \frac{1}{L^2}\sum_{\mathbf{k} \in \mathrm{BZ}} \varepsilon_1(\mathbf{k}) \le \frac{-4t_{pd} c + c^2 \varepsilon_L}{1 + 2c^2}.$$
   Evaluating at certified rational $c$ (certificate `P17`) gives unconditional thermodynamic-limit upper bounds valid for all $U_d \ge 0$:
   - **P1** ($c = 39/100$): $e_0(1) \le -1.0347\text{ eV/cell}$;
   - **P2** ($c = 37/100$): $e_0(1) \le -1.1059\text{ eV/cell}$;
   - **P3** ($c = 39/100$): $e_0(1) \le -1.1684\text{ eV/cell}$.

### Proof
**Part 1.** Each Cu $d_{\mathbf{r}}$ site, each $d$-$p$ bond, each $p_x$-$p_y$ bond, and each across-Cu $p_x$-$p_x$ or $p_y$-$p_y$ bond belongs to **exactly one** Cu plaquette, while each O site $p_{x,\mathbf{r}}, p_{y,\mathbf{r}}$ is shared by **exactly two** adjacent Cu plaquettes (verified entrywise on $L=2$ and $L=4$ in `P15`). Thus $H - \mu N_{\mathrm{tot}} = \sum_{\mathbf{r}} K_{\mathrm{cell}}(\mathbf{r}; \mu)$, and taking the ground-state expectation yields the Anderson lower bound. By Theorem 3's $C_{4v}$ decoupling, $K_{\mathrm{cell}}(\mathbf{r}; \mu)$ splits into a 2-orbital $(d, L)$ dimer (checked across all $N_{dL} \in \{0, 1, 2, 3, 4\}$) plus three decoupled modes with energies $\tfrac{\Delta}{2} - t'_{pp} - \tfrac{\mu}{2} > 0$ and $\tfrac{\Delta}{2} + 2t_{pp} + t'_{pp} - \tfrac{\mu}{2} > 0$.

**Part 3.** Consider the fully spin-polarized Slater determinant $|\Psi_{\mathrm{FM}}\rangle = \prod_{\mathbf{k} \in \mathrm{BZ}} \gamma_{1,\mathbf{k},\uparrow}^\dagger |0\rangle$ filling all $L^2$ Band-1 momentum states with spin $\uparrow$. Since $n_{\mathbf{r}\downarrow}^d |\Psi_{\mathrm{FM}}\rangle = 0$, the interaction energy vanishes identically for all $U_d \ge 0$, so $E_L(L^2; U_d) \le \sum_{\mathbf{k}} \varepsilon_1(\mathbf{k})$. At each $\mathbf{k}$, the trial Bloch vector $w(\mathbf{k}) = (1, -c s_x, -c s_y)^T$ gives
$$\varepsilon_1(\mathbf{k}) \le \frac{w(\mathbf{k})^T \tilde{h}(\mathbf{k}) w(\mathbf{k})}{\|w(\mathbf{k})\|^2} = \frac{-4t_{pd}c(u+v) + c^2\big[(\Delta - 2t'_{pp})(u+v) + 4t'_{pp}(u^2+v^2) - 8t_{pp}uv\big]}{1 + c^2(u+v)}.$$
Since $u^2 + v^2 \le u + v$ and $-8t_{pp}uv \le 0$, the numerator is bounded above by $c(u+v)[-4t_{pd} + c(\Delta + 2t'_{pp})] \le 0$ for all $0 < c \le \frac{4t_{pd}}{\Delta + 2t'_{pp}}$. Replacing the denominator $1 + c^2(u+v)$ by its uniform upper bound $1 + 2c^2$ therefore preserves the inequality pointwise at every $\mathbf{k}$. Averaging over the $L \times L$ Brillouin zone (for any even $L \ge 4$, $\langle u \rangle = \frac{1}{2}$, $\langle u^2 \rangle = \frac{3}{8}$, $\langle uv \rangle = \frac{1}{4}$, verified in `P17`) gives numerator average $-4t_{pd} c + c^2[(\Delta - 2t'_{pp}) + 3t'_{pp} - 2t_{pp}] = -4t_{pd} c + c^2 \varepsilon_L$. $\square$

---

## 7. Theorem 6: Exact Conditional Reduction Theorem for PC-90903

### Statement
Let $S \in \{\mathrm{P1}, \mathrm{P2}, \mathrm{P3}\}$. Because $\Delta_c = \lim_{L \to \infty} [E_L(L^2 + 1) + E_L(L^2 - 1) - 2E_L(L^2)]$ is an $O(1)$ second difference of $O(L^2)$ energies, intensive energy-per-site bounds of the form Theorem 5 alone cannot certify $\Delta_c$ to $O(1)$ accuracy. To resolve PC-90903 unconditionally, it is **necessary and sufficient** to establish:

1. **(Main target to $0.10\text{ eV}$):** A certified numerical or analytical estimator $\widehat{\Delta}_c(S)$ with rigorous method error $\delta_{\mathrm{meth}}(S)$ (covering truncation/bond dimension, sign/constraint bias, or time-step discretization) and rigorous thermodynamic-limit finite-size error $\delta_{\mathrm{FS}}(S)$ satisfying
   $$|\Delta_c(S) - \widehat{\Delta}_c(S)| \le \delta_{\mathrm{meth}}(S) + \delta_{\mathrm{FS}}(S) =: \delta_{\mathrm{tot}}(S) \le 0.10\text{ eV}.$$
   Then $S$ is **compatible** with $2.0 \pm 0.1\text{ eV}$ if $[\widehat{\Delta}_c(S) - \delta_{\mathrm{tot}}(S),\; \widehat{\Delta}_c(S) + \delta_{\mathrm{tot}}(S)] \subseteq [1.8, 2.2]\text{ eV}$, **incompatible** if the interval is disjoint from $[1.8, 2.2]\text{ eV}$, and **undecided** otherwise (verified in `P18`).
2. **(Partial credit #2, differences to $0.06\text{ eV}$):** Establishing $|(\Delta_c(S) - \Delta_c(\mathrm{P1})) - (\widehat{\Delta}_c(S) - \widehat{\Delta}_c(\mathrm{P1}))| \le 0.06\text{ eV}$ for $S \in \{\mathrm{P2}, \mathrm{P3}\}$.
3. **(Partial credit #3, $L \times 4$ tori/cylinders to $0.05\text{ eV}$):** Establishing $\Delta_c^{(W=4)}(S) = \lim_{L\to\infty}[E_{L\times 4}(4L+1) + E_{L\times 4}(4L-1) - 2E_{L\times 4}(4L)]$ to $0.05\text{ eV}$, together with the non-edge-binding condition $\lim_{L\to\infty} [\mu_\pm^{\mathrm{open}}(L) - \mu_\pm^{\mathrm{PBC}}(L)] = 0$ if open ends along $L$ are used.

All three quantitative many-body obligations (1)–(3) remain **OPEN**.

---

## 8. Computational Certificate Map and Audit Summary

Every algebraic identity, Schur-complement PSD inequality, Sturm root count, rational bisection bracket, Fock-space invariant-subspace check, and torus plaquette-sum identity in Theorems 1–6 is independently verified by `verify_certificate.py` (Python 3 standard library only, `fractions.Fraction` / `math.isqrt`, zero floats in any mathematical check, `-O` guard returning exit code `2`):
- `python3 -I -B verify_certificate.py`: **18/18 positive certificates PASSED**, **12/12 adversarial negative controls PASSED** (`ALL_CHECKS_PASSED`, exit code `0`, verbatim log in `check_output.txt`).
- `python3 -I -B -O verify_certificate.py`: exits with code `2`.
