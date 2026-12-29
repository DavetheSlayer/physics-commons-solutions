# Compactness and Hilbert-Schmidt Regularity of the Pair-Density Operator $T_\Psi = S''_\Psi - 1$ for Molecular Coulombic Ground States (PC-90887)

**Status:** Partial progress (complete unconditional resolution for all neutral two-electron molecules $N = 2$ and positive two-electron ions $\sum_{A=1}^M Z_A > 1$; universal symmetric Agmon $\mathcal{H}^2$-decay and weighted $L^p$ ($1 \le p \le 3$) pair-density regularity for all $N \ge 2$; Exact Conditional Reduction Theorem isolating the sharp remaining obstructions for $N \ge 3$; a smooth $\mathcal{H}^\infty$ version, with $\rho_\Psi > 0$ a.e., of the non-compactness example of [CDGLLOT26, App. D]; and a pointwise pair-density bound for Chandrasekhar singlets, with an exact characterization of when its constant is attained).

> **Revision 2 (2026-12-28).** In response to the maintainer's review of Issue #8582: (1) the sharpness claim of Theorem 6 is restricted: the bound $\rho_{2,\Psi} \le (1+s^2)\rho_\Psi \otimes \rho_\Psi$ is unchanged, but $1+s^2$ is the supremum of the ratio exactly when $\phi_2/\phi_1$ has essential infimum $0$ and essential supremum $\infty$; it is not attained for identical orbitals ($s = 1$, ratio $\equiv 1/2$) or for the $1s$ pair, where we now give the exact supremum. (2) Theorem 5 is repaired: the Revision 1 construction had $\rho_\Psi = 0$ on open sets, violating the standing assumption $\rho_\Psi > 0$ a.e. under which $T_\Psi$ is defined (here and in [CDGLLOT26, eq. (162)]). Following the maintainer's suggestion, the cubes now tile $\mathbb{R}^3$ and the orbitals are smooth, positive on the two halves of each cube and flat on their boundaries, so $\rho_\Psi > 0$ a.e. The decay-insensitivity and the remark that the example extends to general $N$ are due to [CDGLLOT26, App. D]; what is added is smoothness ($\Psi \in \bigcap_k \mathcal{H}^k$, $\rho_\Psi \in C^\infty$). See `REVISIONS.md`.

---

## 1. Setup and Main Results

We work in atomic units ($\hbar = m_e = e = 1$) on $\mathbb{R}^3$ with spin-$1/2$ electrons. Let $N \ge 2$ and $M \ge 1$ be integers, let $\mathbf{R}_1, \dots, \mathbf{R}_M \in \mathbb{R}^3$ be pairwise distinct clamped nuclear positions, and let $Z_1, \dots, Z_M > 0$ be positive nuclear charges with $Z_{\mathrm{tot}} := \sum_{A=1}^M Z_A$. The neutral molecular setting of PC-90887 corresponds to $Z_{\mathrm{tot}} = N$; several of our results hold for every binding charge $Z_{\mathrm{tot}} > N - 1$.

Define the external nuclear potential
$$V_{\mathrm{ext}}(\mathbf{r}) := -\sum_{A=1}^M \frac{Z_A}{|\mathbf{r} - \mathbf{R}_A|}$$
and the $N$-electron Coulomb Hamiltonian
$$H := \sum_{i=1}^N \left(-\frac{1}{2}\Delta_{\mathbf{r}_i} + V_{\mathrm{ext}}(\mathbf{r}_i)\right) + \sum_{1 \le i < j \le N} \frac{1}{|\mathbf{r}_i - \mathbf{r}_j|}$$
on the antisymmetric Hilbert space $\mathcal{H} := \bigwedge^N L^2(\mathbb{R}^3 \times \{\uparrow, \downarrow\}; \mathbb{C})$. By Kato's theorem [Kato51], $H$ is essentially self-adjoint on $C_c^\infty(\mathbb{R}^{3N}; \mathbb{C}^{2^N}) \cap \mathcal{H}$ and self-adjoint with domain $\mathcal{D}(H) = \mathcal{H}^2 := H^2(\mathbb{R}^{3N}; \mathbb{C}^{2^N}) \cap \mathcal{H}$. Let $\Psi \in \mathcal{H}^2$ be a normalized bound ground-state eigenfunction, $H\Psi = E_0 \Psi$, $E_0 = E_0^{\mathrm{ferm}}(N) := \inf \sigma(H|_{\mathcal{H}})$, $\|\Psi\|_{\mathcal{H}} = 1$.

The spin-summed one-electron density and two-electron pair density are
$$\rho_\Psi(\mathbf{r}) := N \sum_{\sigma_1,\dots,\sigma_N} \int_{\mathbb{R}^{3(N-1)}} |\Psi(\mathbf{r},\sigma_1,\mathbf{r}_2,\sigma_2,\dots,\mathbf{r}_N,\sigma_N)|^2\,d\mathbf{r}_2\cdots d\mathbf{r}_N,$$
$$\rho_{2,\Psi}(\mathbf{r},\mathbf{r}') := N(N-1) \sum_{\sigma_1,\dots,\sigma_N} \int_{\mathbb{R}^{3(N-2)}} |\Psi(\mathbf{r},\sigma_1,\mathbf{r}',\sigma_2,\mathbf{r}_3,\sigma_3,\dots,\mathbf{r}_N,\sigma_N)|^2\,d\mathbf{r}_3\cdots d\mathbf{r}_N,$$
normalized so that $\int_{\mathbb{R}^3} \rho_\Psi = N$, $\iint_{\mathbb{R}^6} \rho_{2,\Psi} = N(N-1)$, and $\int_{\mathbb{R}^3} \rho_{2,\Psi}(\mathbf{r},\mathbf{r}')\,d\mathbf{r}' = (N-1)\rho_\Psi(\mathbf{r})$. By many-body unique continuation [Gar20], $\rho_\Psi(\mathbf{r}) > 0$ Lebesgue-a.e. on $\mathbb{R}^3$, so the symmetric nonnegative kernel
$$k_\Psi(\mathbf{r},\mathbf{r}') := \frac{\rho_{2,\Psi}(\mathbf{r},\mathbf{r}')}{\sqrt{\rho_\Psi(\mathbf{r})\,\rho_\Psi(\mathbf{r}')}}$$
is well-defined a.e. on $\mathbb{R}^3 \times \mathbb{R}^3$, and defines the bounded self-adjoint integral operator $T_\Psi := S''_\Psi - 1$ on $L^2(\mathbb{R}^3)$ via $(T_\Psi \tilde{w})(\mathbf{r}) = \int_{\mathbb{R}^3} k_\Psi(\mathbf{r},\mathbf{r}')\tilde{w}(\mathbf{r}')\,d\mathbf{r}'$.

Cancès, Duez, van Gog, Lauritsen, Lewin, Oldenburg, and Toulouse [CDGLLOT26, Sec. 4.1.3] proved that $T_\Psi$ is compact for finite-rank wave functions (Theorem 3) and for $\mathcal{H}^2$ wave functions with strictly positive density on the torus $\mathbb{T}^d$ (Theorem 4), while noting that exact Coulombic ground states for $N \ge 2$ have infinite rank [Fri03, HeaSob23] and live on unbounded $\mathbb{R}^3$; they conjectured that $T_\Psi$ is nevertheless compact for every exact $N$-electron molecular Coulombic ground state.

### Summary of Main Theorems

- **Theorem 1 (Spectral Structure, Perron-Frobenius Deflation, and Exact Slater-Determinant Bounds).** For any normalized $\Psi \in \mathcal{H}$ with $\rho_\Psi > 0$ a.e., $-1 \le T_\Psi \le N - 1$, $v_0 := N^{-1/2}\sqrt{\rho_\Psi}$ is an exact normalized eigenfunction with eigenvalue $N - 1 = \|T_\Psi\|_{L^2\to L^2}$, and $T_\Psi = (N-1)|v_0\rangle\langle v_0| + T_\Psi^\perp$ with $\|T_\Psi\|_{\mathrm{HS}}^2 = (N-1)^2 + \|T_\Psi^\perp\|_{\mathrm{HS}}^2$. For any single collinear Slater determinant with $(N_\uparrow, N_\downarrow)$ spin-orbitals, $0 \le k_{\Psi_{\mathrm{SD}}} \le \sqrt{\rho \otimes \rho}$, $\|T_{\Psi_{\mathrm{SD}}}\|_{\mathrm{HS}}^2 \le N^2$, and $\operatorname{rank}(T_{\Psi_{\mathrm{SD}}}) \le N_\uparrow^2 + N_\downarrow^2$ (improving the general $K^2 = (N_\uparrow + N_\downarrow)^2$ bound of [CDGLLOT26, Thm. 3]; for closed-shell $N = 2m$, $\operatorname{rank}(T_{\Psi_{\mathrm{SD}}}) \le m^2$).
- **Theorem 2 (Universal Symmetric Agmon $\mathcal{H}^2$-Decay and Weighted $L^p$ Pair-Density Regularity for All $N \ge 2$).** For every molecular Coulombic ground state with $Z_{\mathrm{tot}} > N - 1$ (in particular every neutral molecule $Z_{\mathrm{tot}} = N \ge 2$), letting $I_1 := E_0^{\mathrm{ferm}}(N-1) - E_0^{\mathrm{ferm}}(N) > 0$ and $\kappa_1 := \sqrt{2 I_1}$, we prove that for every $\alpha \in (0, \kappa_1)$,
  $$e^{\alpha\sqrt{1 + \sum_{i=1}^N |\mathbf{r}_i|^2}} \Psi \in \mathcal{H}^2 \qquad \text{and} \qquad e^{\sqrt{2}\alpha (|\mathbf{r}| + |\mathbf{r}'|)} \rho_{2,\Psi}(\mathbf{r},\mathbf{r}') \in L^p(\mathbb{R}^3 \times \mathbb{R}^3) \quad \forall p \in [1, 3].$$
  In particular, for every measurable $\Omega \subset \mathbb{R}^3$ with $\operatorname{ess\,inf}_\Omega \rho_\Psi > 0$, $\mathbf{1}_\Omega T_\Psi \mathbf{1}_\Omega$ is Hilbert-Schmidt.
- **Theorem 3 (Unconditional Resolution of PC-90887 for All $N = 2$ Neutral Molecules and Positive Ions).** For every $N = 2$ molecular Coulombic ground state with $Z_{\mathrm{tot}} > 1$ (in particular every neutral 2-electron molecule, including $\mathrm{He}$ and $\mathrm{H}_2$), $\rho_\Psi(\mathbf{r}) > 0$ everywhere on $\mathbb{R}^3$ and satisfies the self-contained Dirichlet-projection / Yukawa-barrier lower bound
  $$\rho_\Psi(\mathbf{r}) \ge c_\varepsilon (1 + |\mathbf{r}|)^{-2} e^{-2(\kappa_1 + \varepsilon)|\mathbf{r}|} \qquad \forall \varepsilon > 0.$$
  Because $\kappa_1 < \sqrt{2}\kappa_1$ (leaving a strict multiplicative headroom factor of $\sqrt{2}$), combining this lower bound with Theorem 2 ($p = 2$) proves unconditionally that $T_\Psi = S''_\Psi - 1$ is **Hilbert-Schmidt**, hence **compact**, on $L^2(\mathbb{R}^3)$, with $\sigma_{\mathrm{ess}}(S''_\Psi) = \{1\}$, $\ker(S''_\Psi) = \{0\}$, and strictly positive spectral gap $g_S = \min\sigma(S''_\Psi) > 0$.
- **Theorem 4 (Exact Conditional Reduction Theorem for General $N \ge 3$).** For every $N \ge 3$ neutral molecular ground state, $T_\Psi$ is Hilbert-Schmidt (hence compact) if either (a) $\rho_\Psi(\mathbf{r}) \ge c(1+|\mathbf{r}|)^{-m} e^{-2\beta|\mathbf{r}|}$ a.e. for some $\beta < \sqrt{2}\kappa_1$, or (b) $e^{-2\sqrt{2}\alpha|\mathbf{r}|}\rho_\Psi(\mathbf{r})^{-1} \in L^r(\mathbb{R}^3)$ for some $\alpha \in (0, \kappa_1)$ and $r \in [3, \infty]$ (allowing isolated zeros of $\rho_\Psi$ of order $|\mathbf{r} - \mathbf{r}_0|^{2\gamma}$ with $\gamma < 1/2$). Moreover, whenever $\rho_\Psi > 0$ everywhere on $\mathbb{R}^3$, $T_\Psi$ is compact if and only if $\lim_{R\to\infty} \|\mathbf{1}_{B_R^c} T_\Psi\|_{L^2\to L^2} = 0$.
- **Theorem 5 (Smooth $\mathcal{H}^\infty$ Non-Compactness Example with $\rho_\Psi > 0$ a.e.; Revision 2).** For every $N \ge 2$ and every positive nonincreasing profile $w$ on $[0,\infty)$, there exists $\Psi \in \bigcap_{k\ge 0} \mathcal{H}^k$ with $\rho_\Psi \in C^\infty(\mathbb{R}^3)$, $\rho_\Psi > 0$ almost everywhere on $\mathbb{R}^3$, and $\rho_\Psi(\mathbf{r}) \le C w(|\mathbf{r}|)$, for which $T_\Psi$ is non-compact, with explicit orthonormal eigenvector sequences and essential spectrum independent of the decay weights. This is a smooth version of the example of [CDGLLOT26, App. D], whose orbitals are indicator functions (so $\Psi \notin \mathcal{H}^1$); the construction (tiling of $\mathbb{R}^3$ by cubes, insensitivity to the weights $p_n$, extension to general $N$) is theirs, and only the smoothness is new. (Revision 1 stated this with compactly supported bumps; that density vanished on open sets, so $T_\Psi$ was not defined. Repaired as suggested by the maintainer.)
- **Theorem 6 (Pointwise Pair-Density Bound for Chandrasekhar Radially Correlated Singlets; sharpness restricted in Revision 2).** For every Chandrasekhar-type correlated two-electron singlet $\Phi(\mathbf{r}_1,\mathbf{r}_2) = \frac{1}{\sqrt{2(1+s^2)}}(\phi_1(\mathbf{r}_1)\phi_2(\mathbf{r}_2) + \phi_2(\mathbf{r}_1)\phi_1(\mathbf{r}_2))$ with positive normalized orbitals $\phi_1, \phi_2 > 0$ and overlap $s = \langle \phi_1, \phi_2 \rangle \in (0, 1]$: (a) $\rho_{2,\Psi}(\mathbf{r}_1,\mathbf{r}_2) \le (1 + s^2)\rho_\Psi(\mathbf{r}_1)\rho_\Psi(\mathbf{r}_2)$ everywhere, so $\|T_\Psi\|_{\mathrm{HS}}^2 \le 4(1 + s^2)^2$; (b) the constant $1+s^2$ equals $\operatorname{ess\,sup}\, \rho_{2,\Psi}/(\rho_\Psi\otimes\rho_\Psi)$ if and only if $\phi_2/\phi_1$ has essential infimum $0$ and essential supremum $\infty$ (e.g. equal-width Gaussians with different centres, which realize every $s \in (0,1)$); otherwise the supremum is strictly smaller. In particular, for identical orbitals ($s = 1$) the ratio is identically $1/2$; (c) for the $1s$ pair $\phi_\alpha, \phi_\beta$ ($\alpha > \beta > 0$) the supremum is exactly $(1+s^2)/(1 + 2sm + m^2)$ with $m = (\beta/\alpha)^{3/2}$. The bound in (a) is not claimed to be sharp for every such singlet (Revision 1 claimed this; withdrawn).

---

## 2. Proof of Theorem 1: Spectral Structure, Deflation, and Slater Determinants

### Proof of Theorem 1

Let $\Psi \in \mathcal{H}$ be normalized with $\rho_\Psi > 0$ a.e.

1. **Boundedness, positivity of $S''_\Psi$, and Perron-Frobenius eigenfunction.**
   Because $k_\Psi(\mathbf{r},\mathbf{r}') = k_\Psi(\mathbf{r}',\mathbf{r}) \ge 0$ and
   $$\int_{\mathbb{R}^3} k_\Psi(\mathbf{r},\mathbf{r}') \sqrt{\rho_\Psi(\mathbf{r}')}\,d\mathbf{r}' = \frac{1}{\sqrt{\rho_\Psi(\mathbf{r})}} \int_{\mathbb{R}^3} \rho_{2,\Psi}(\mathbf{r},\mathbf{r}')\,d\mathbf{r}' = (N-1)\sqrt{\rho_\Psi(\mathbf{r})},$$
   Schur's test with weight $\sqrt{\rho_\Psi}$ implies that $T_\Psi$ is bounded and self-adjoint on $L^2(\mathbb{R}^3)$ with $\|T_\Psi\|_{L^2\to L^2} \le N - 1$. Setting $v_0 := N^{-1/2}\sqrt{\rho_\Psi}$, we have $\|v_0\|_{L^2}^2 = N^{-1}\int \rho_\Psi = 1$ and $T_\Psi v_0 = (N-1)v_0$, so $N - 1 \in \sigma_p(T_\Psi)$ and $\|T_\Psi\|_{L^2\to L^2} = N - 1$.

   To show $T_\Psi \ge -1$ (i.e. $S''_\Psi = 1 + T_\Psi \ge 0$), take any bounded measurable $w \in L^\infty(\mathbb{R}^3; \mathbb{R})$ and set $\tilde{w} := \sqrt{\rho_\Psi}\,w \in L^2(\mathbb{R}^3)$ (such functions are dense in $L^2(\mathbb{R}^3)$ because $\rho_\Psi > 0$ a.e.). Expanding $\left(\sum_{i=1}^N w(\mathbf{r}_i)\right)^2 = \sum_{i=1}^N w(\mathbf{r}_i)^2 + \sum_{i\neq j} w(\mathbf{r}_i)w(\mathbf{r}_j)$ and taking the expectation value in $\Psi$ gives
   $$0 \le \left\langle \Psi, \left(\sum_{i=1}^N w(\mathbf{r}_i)\right)^2 \Psi \right\rangle = \int_{\mathbb{R}^3} w(\mathbf{r})^2 \rho_\Psi(\mathbf{r})\,d\mathbf{r} + \iint_{\mathbb{R}^6} w(\mathbf{r})w(\mathbf{r}')\rho_{2,\Psi}(\mathbf{r},\mathbf{r}')\,d\mathbf{r}\,d\mathbf{r}' = \langle \tilde{w}, (1 + T_\Psi)\tilde{w}\rangle_{L^2}.$$
   By density and boundedness of $T_\Psi$, $1 + T_\Psi \ge 0$ on $L^2(\mathbb{R}^3)$.

2. **Orthogonal deflation.**
   Since $T_\Psi$ is self-adjoint and $T_\Psi v_0 = (N-1)v_0$, the subspaces $\mathbb{C} v_0$ and $v_0^\perp$ reduce $T_\Psi$. Setting $T_\Psi^\perp := T_\Psi - (N-1)|v_0\rangle\langle v_0|$, its integral kernel is
   $$k_\Psi^\perp(\mathbf{r},\mathbf{r}') = k_\Psi(\mathbf{r},\mathbf{r}') - (N-1)v_0(\mathbf{r})v_0(\mathbf{r}') = \frac{\rho_{2,\Psi}(\mathbf{r},\mathbf{r}') - \frac{N-1}{N}\rho_\Psi(\mathbf{r})\rho_\Psi(\mathbf{r}')}{\sqrt{\rho_\Psi(\mathbf{r})\rho_\Psi(\mathbf{r}')}}.$$
   Because $(N-1)|v_0\rangle\langle v_0|$ has rank $1$ and is orthogonal to $T_\Psi^\perp$ in the Hilbert-Schmidt inner product $\langle A, B \rangle_{\mathrm{HS}} = \operatorname{Tr}(A^* B)$ (since $T_\Psi^\perp v_0 = 0$), we obtain $\|T_\Psi\|_{\mathrm{HS}}^2 = (N-1)^2 + \|T_\Psi^\perp\|_{\mathrm{HS}}^2$ (finite or infinite simultaneously), and $T_\Psi$ is compact iff $T_\Psi^\perp$ is compact.

3. **Collinear Slater determinants.**
   Let $\Psi_{\mathrm{SD}} = \phi_1^\uparrow \wedge \cdots \wedge \phi_{N_\uparrow}^\uparrow \wedge \phi_1^\downarrow \wedge \cdots \wedge \phi_{N_\downarrow}^\downarrow$ be a single Slater determinant built from orthonormal spin-up orbitals $\{\phi_a^\uparrow\}_{a=1}^{N_\uparrow}$ and orthonormal spin-down orbitals $\{\phi_b^\downarrow\}_{b=1}^{N_\downarrow}$ ($N_\uparrow + N_\downarrow = N$). By Wick's theorem for Slater determinants,
   $$\rho_{2,\Psi_{\mathrm{SD}}}(\mathbf{r},\mathbf{r}') = \rho(\mathbf{r})\rho(\mathbf{r}') - |\gamma_\uparrow(\mathbf{r},\mathbf{r}')|^2 - |\gamma_\downarrow(\mathbf{r},\mathbf{r}')|^2,$$
   where $\gamma_\sigma(\mathbf{r},\mathbf{r}') = \sum_{a=1}^{N_\sigma} \phi_a^\sigma(\mathbf{r})\overline{\phi_a^\sigma(\mathbf{r}')}$ and $\rho(\mathbf{r}) = \gamma_\uparrow(\mathbf{r},\mathbf{r}) + \gamma_\downarrow(\mathbf{r},\mathbf{r})$. Since $|\gamma_\sigma|^2 \ge 0$, we have $0 \le \rho_{2,\Psi_{\mathrm{SD}}}(\mathbf{r},\mathbf{r}') \le \rho(\mathbf{r})\rho(\mathbf{r}')$, hence
   $$0 \le k_{\Psi_{\mathrm{SD}}}(\mathbf{r},\mathbf{r}') \le \sqrt{\rho(\mathbf{r})\rho(\mathbf{r}')} \implies \|T_{\Psi_{\mathrm{SD}}}\|_{\mathrm{HS}}^2 \le \iint_{\mathbb{R}^6} \rho(\mathbf{r})\rho(\mathbf{r}')\,d\mathbf{r}\,d\mathbf{r}' = N^2.$$
   Moreover, expanding $|\gamma_\sigma(\mathbf{r},\mathbf{r}')|^2 = \sum_{a,b=1}^{N_\sigma} (\phi_a^\sigma\overline{\phi_b^\sigma})(\mathbf{r}) (\overline{\phi_a^\sigma}\phi_b^\sigma)(\mathbf{r}')$ and noting that $\rho(\mathbf{r}) = \sum_{a=1}^{N_\uparrow} |\phi_a^\uparrow(\mathbf{r})|^2 + \sum_{b=1}^{N_\downarrow} |\phi_b^\downarrow(\mathbf{r})|^2$ already lies in the linear span of the $N_\uparrow^2 + N_\downarrow^2$ functions
   $$\left\{\frac{\phi_a^\uparrow \overline{\phi_{a'}^\uparrow}}{\sqrt{\rho}}\right\}_{1\le a,a'\le N_\uparrow} \cup \left\{\frac{\phi_b^\downarrow \overline{\phi_{b'}^\downarrow}}{\sqrt{\rho}}\right\}_{1\le b,b'\le N_\downarrow} \subset L^2(\mathbb{R}^3)$$
   (each square-integrable since $|\phi_a^\sigma \overline{\phi_{a'}^\sigma}|^2 / \rho \le |\phi_a^\sigma|^2 |\phi_{a'}^\sigma|^2 / (|\phi_a^\sigma|^2 + |\phi_{a'}^\sigma|^2) \le |\phi_a^\sigma|^2 \in L^1$), the range of $T_{\Psi_{\mathrm{SD}}}$ has dimension at most $N_\uparrow^2 + N_\downarrow^2$. For a closed-shell determinant ($N = 2m$, $\phi_a^\uparrow = \phi_a^\downarrow = \varphi_a$), the two spin families coincide, so $\operatorname{rank}(T_{\Psi_{\mathrm{SD}}}) \le m^2$ (strictly improving $K^2 = 4m^2$). For $m = 1$ ($N = 2$), $\rho_2 = \frac{1}{2}\rho\otimes\rho$, so $T_{\Psi_{\mathrm{SD}}} = |v_0\rangle\langle v_0|$ has rank $1$, $\sigma(S''_{\Psi_{\mathrm{SD}}}) = \{1, 2\}$, and $g_S = 1$. $\blacksquare$

---

## 3. Proof of Theorem 2: Universal Symmetric Agmon $\mathcal{H}^2$-Decay and Weighted $L^p$ Pair-Density Bounds

### Proof of Theorem 2

Let $N \ge 2$ and $Z_{\mathrm{tot}} = \sum_{A=1}^M Z_A > N - 1$ (which holds for every neutral molecule $Z_{\mathrm{tot}} = N$). By Zhislin's theorem [Zhi60] and the HVZ theorem, the bottom of the essential spectrum of $H|_{\mathcal{H}}$ is $E_0^{\mathrm{ferm}}(N-1)$ (the $(N-1)$-electron fermionic ground-state energy for the same nuclei), and $E_0 = E_0^{\mathrm{ferm}}(N) < E_0^{\mathrm{ferm}}(N-1)$. Set $I_1 := E_0^{\mathrm{ferm}}(N-1) - E_0 > 0$ and $\kappa_1 := \sqrt{2 I_1} > 0$.

#### Part (a): Symmetric Agmon $\mathcal{H}^2$ bound

Fix $\alpha \in (0, \kappa_1)$, so $\frac{1}{2}\alpha^2 < I_1$. Define the smooth, permutation-symmetric weight on $\mathbb{R}^{3N}$ by
$$f_\alpha(X) := \alpha \sqrt{1 + |X|^2}, \qquad X = (\mathbf{r}_1, \dots, \mathbf{r}_N) \in \mathbb{R}^{3N},\quad |X|^2 = \sum_{i=1}^N |\mathbf{r}_i|^2.$$
Then $f_\alpha \in C^\infty(\mathbb{R}^{3N})$ is symmetric under all permutations of particle coordinates, and satisfies globally
$$|\nabla_X f_\alpha(X)| = \alpha \frac{|X|}{\sqrt{1 + |X|^2}} < \alpha, \qquad |\Delta_X f_\alpha(X)| = \alpha \frac{3N + (3N-1)|X|^2}{(1 + |X|^2)^{3/2}} \le 3N\alpha.$$
For each integer $n \ge 1$, define the bounded Lipschitz truncation $f_n(X) := \min(f_\alpha(X), n)$. Since $f_n$ is symmetric and bounded with $|\nabla_X f_n| \le |\nabla_X f_\alpha| < \alpha$ a.e., both $e^{f_n}\Psi$ and $e^{2f_n}\Psi$ lie in $\mathcal{H}^1 := H^1(\mathbb{R}^{3N}; \mathbb{C}^{2^N}) \cap \mathcal{H}$.

**Agmon identity.** Testing the weak eigenvalue equation $\langle \Phi, (H - E_0)\Psi \rangle = 0$ with $\Phi = e^{2f_n}\Psi \in \mathcal{H}^1$ and using the pointwise identity (valid a.e. for real $f_n$ and complex $\Psi$)
$$\operatorname{Re}\big(\overline{\nabla_X(e^{2f_n}\Psi)} \cdot \nabla_X \Psi\big) = |\nabla_X(e^{f_n}\Psi)|^2 - |\nabla_X f_n|^2 |e^{f_n}\Psi|^2,$$
we obtain for $\psi_n := e^{f_n}\Psi \in \mathcal{H}^1$:
$$\langle \psi_n, (H - E_0)\psi_n \rangle = \frac{1}{2}\int_{\mathbb{R}^{3N}} |\nabla_X f_n(X)|^2 |\psi_n(X)|^2\,dX \le \frac{1}{2}\alpha^2 \|\psi_n\|_{\mathcal{H}}^2.$$

**IMS localization and uniform $L^2$/$H^1$ bound.** Choose $\delta > 0$ small enough that $2\delta < I_1 - \frac{1}{2}\alpha^2$. By Persson's characterization of $\inf \sigma_{\mathrm{ess}}(H|_{\mathcal{H}}) = E_0 + I_1$, there exists $R > 0$ such that for every $\phi \in \mathcal{H}^1$ supported in $\{|X| \ge R\}$,
$$\langle \phi, (H - E_0)\phi \rangle \ge (I_1 - \delta)\|\phi\|_{\mathcal{H}}^2.$$
Choose a smooth radial partition of unity $\chi_1, \chi_2 \in C^\infty(\mathbb{R}^{3N}; [0,1])$ (hence permutation-symmetric!) such that $\chi_1^2 + \chi_2^2 = 1$, $\operatorname{supp}(\chi_1) \subset B_{2R}(0)$, $\operatorname{supp}(\chi_2) \subset \{|X| \ge R\}$, and $\frac{1}{2}(|\nabla_X \chi_1|^2 + |\nabla_X \chi_2|^2) \le \delta$ everywhere (taking $R$ sufficiently large). Since $\chi_1, \chi_2$ are symmetric, $\chi_1\psi_n, \chi_2\psi_n \in \mathcal{H}^1$. By the IMS localization formula,
$$\langle \psi_n, (H - E_0)\psi_n \rangle = \langle \chi_1\psi_n, (H - E_0)\chi_1\psi_n \rangle + \langle \chi_2\psi_n, (H - E_0)\chi_2\psi_n \rangle - \frac{1}{2}\int_{\mathbb{R}^{3N}} (|\nabla_X\chi_1|^2 + |\nabla_X\chi_2|^2)|\psi_n|^2\,dX.$$
Because $E_0 = \inf\sigma(H|_{\mathcal{H}})$, we have $\langle \chi_1\psi_n, (H - E_0)\chi_1\psi_n \rangle \ge 0$. Combining the three estimates yields
$$\frac{1}{2}\alpha^2 \|\psi_n\|^2 \ge (I_1 - \delta)\|\chi_2\psi_n\|^2 - \delta\|\psi_n\|^2.$$
Substituting $\|\psi_n\|^2 = \|\chi_1\psi_n\|^2 + \|\chi_2\psi_n\|^2$ and rearranging gives
$$\left(I_1 - 2\delta - \frac{1}{2}\alpha^2\right)\|\chi_2\psi_n\|_{\mathcal{H}}^2 \le \left(\frac{1}{2}\alpha^2 + \delta\right)\|\chi_1\psi_n\|_{\mathcal{H}}^2 \le \left(\frac{1}{2}\alpha^2 + \delta\right) e^{2\alpha\sqrt{1+4R^2}}\|\Psi\|_{\mathcal{H}}^2.$$
The right-hand side is finite and independent of $n$. Letting $n \to \infty$ via monotone convergence gives $e^{f_\alpha}\Psi \in \mathcal{H}$. Since the Coulomb potential $V$ is $(-\frac{1}{2}\Delta_X)$-form-bounded with relative bound $0$ (Kato-Rellich/KLMN), $\langle \psi_n, (H - E_0)\psi_n \rangle \le \frac{1}{2}\alpha^2 \|\psi_n\|^2$ implies a uniform $n$-independent bound on $\|\nabla_X \psi_n\|_{L^2}$, so $e^{f_\alpha}\Psi \in \mathcal{H}^1$ (cf. [Agm82, Ch. 4]).

**Upgrade from $\mathcal{H}^1$ to $\mathcal{H}^2$.** Set $\widetilde{\Psi} := e^{f_\alpha}\Psi \in \mathcal{H}^1$. In the sense of distributions on $\mathbb{R}^{3N}$, the Leibniz rule gives
$$H\widetilde{\Psi} = e^{f_\alpha}(H\Psi) - \nabla_X f_\alpha \cdot \nabla_X \widetilde{\Psi} + \frac{1}{2}\big(|\nabla_X f_\alpha|^2 - \Delta_X f_\alpha\big)\widetilde{\Psi} = E_0 \widetilde{\Psi} - \nabla_X f_\alpha \cdot \nabla_X \widetilde{\Psi} + \frac{1}{2}\big(|\nabla_X f_\alpha|^2 - \Delta_X f_\alpha\big)\widetilde{\Psi}.$$
Since $\widetilde{\Psi} \in \mathcal{H}^1$ and $\nabla_X f_\alpha, |\nabla_X f_\alpha|^2, \Delta_X f_\alpha \in L^\infty(\mathbb{R}^{3N})$, we have $H\widetilde{\Psi} \in \mathcal{H}$. Because $H$ is essentially self-adjoint on $C_c^\infty(\mathbb{R}^{3N}; \mathbb{C}^{2^N}) \cap \mathcal{H}$ with $\mathcal{D}(H) = \mathcal{H}^2$ [Kato51], we conclude that $\widetilde{\Psi} \in \mathcal{D}(H^*) = \mathcal{D}(H) = \mathcal{H}^2$.

#### Part (b): Weighted $L^p$ pair-density regularity ($1 \le p \le 3$)

For every $X = (\mathbf{r}_1, \dots, \mathbf{r}_N) \in \mathbb{R}^{3N}$,
$$\sqrt{1 + \sum_{i=1}^N |\mathbf{r}_i|^2} \ge \sqrt{|\mathbf{r}_1|^2 + |\mathbf{r}_2|^2} \ge \frac{|\mathbf{r}_1| + |\mathbf{r}_2|}{\sqrt{2}},$$
so $e^{2 f_\alpha(X)} \ge e^{\sqrt{2}\alpha (|\mathbf{r}_1| + |\mathbf{r}_2|)}$. Integrating over $(\mathbf{r}_3, \dots, \mathbf{r}_N)$ and summing over spins yields the pointwise inequality
$$e^{\sqrt{2}\alpha(|\mathbf{r}_1| + |\mathbf{r}_2|)} \rho_{2,\Psi}(\mathbf{r}_1,\mathbf{r}_2) \le \rho_{2,\widetilde{\Psi}}(\mathbf{r}_1,\mathbf{r}_2).$$
Fix $p \in [1, 3]$. In dimension $d = 6$, the critical Sobolev exponent for $H^2(\mathbb{R}^6)$ is $p^* = \frac{6 \cdot 2}{6 - 2 \cdot 2} = 6$, so $H^2(\mathbb{R}^6) \hookrightarrow L^{2p}(\mathbb{R}^6)$ continuously with constant $C_{\mathrm{Sob}, 2p} < \infty$. For fixed $\sigma = (\sigma_1, \dots, \sigma_N)$ and $Y = (\mathbf{r}_3, \dots, \mathbf{r}_N) \in \mathbb{R}^{3(N-2)}$, define $g_{\sigma, Y}(\mathbf{r}_1, \mathbf{r}_2) := \widetilde{\Psi}(\mathbf{r}_1,\sigma_1,\mathbf{r}_2,\sigma_2,Y,\sigma_3,\dots,\sigma_N)$. By Minkowski's integral inequality in $L^p(\mathbb{R}^6)$ and the Sobolev embedding,
$$\|\rho_{2,\widetilde{\Psi}}\|_{L^p(\mathbb{R}^6)} \le N(N-1) \sum_\sigma \int_{\mathbb{R}^{3(N-2)}} \||g_{\sigma,Y}|^2\|_{L^p(\mathbb{R}^6)}\,dY = N(N-1) \sum_\sigma \int_{\mathbb{R}^{3(N-2)}} \|g_{\sigma,Y}\|_{L^{2p}(\mathbb{R}^6)}^2\,dY$$
$$\le N(N-1) C_{\mathrm{Sob}, 2p}^2 \sum_\sigma \int_{\mathbb{R}^{3(N-2)}} \left(\|g_{\sigma,Y}\|_{L^2(\mathbb{R}^6)}^2 + \|(-\Delta_{\mathbf{r}_1} - \Delta_{\mathbf{r}_2})g_{\sigma,Y}\|_{L^2(\mathbb{R}^6)}^2\right) dY \le N(N-1) C_{\mathrm{Sob}, 2p}^2 \|\widetilde{\Psi}\|_{\mathcal{H}^2}^2 < \infty.$$
Combining this with the pointwise domination gives $e^{\sqrt{2}\alpha(|\mathbf{r}|+|\mathbf{r}'|)}\rho_{2,\Psi} \in L^p(\mathbb{R}^6)$ for every $p \in [1, 3]$.

#### Part (c): Unconditional local Hilbert-Schmidt compactness

If $\Omega \subset \mathbb{R}^3$ is measurable with $m_\Omega := \operatorname{ess\,inf}_{\mathbf{r}\in\Omega} \rho_\Psi(\mathbf{r}) > 0$, then taking $p = 2$ in part (b) gives
$$\|\mathbf{1}_\Omega T_\Psi \mathbf{1}_\Omega\|_{\mathrm{HS}}^2 = \iint_{\Omega \times \Omega} \frac{\rho_{2,\Psi}(\mathbf{r},\mathbf{r}')^2}{\rho_\Psi(\mathbf{r})\rho_\Psi(\mathbf{r}')}\,d\mathbf{r}\,d\mathbf{r}' \le \frac{1}{m_\Omega^2} \|\rho_{2,\Psi}\|_{L^2(\mathbb{R}^6)}^2 < \infty. \quad \blacksquare$$

---

## 4. Proof of Theorem 3: Complete Resolution of PC-90887 for $N = 2$

### Proof of Theorem 3

Let $N = 2$ and $Z_{\mathrm{tot}} = \sum_{A=1}^M Z_A > 1$ (covering every neutral 2-electron molecule $Z_{\mathrm{tot}} = 2$ and every 2-electron positive ion).

#### Step 1: Spin-singlet structure, continuity, and strict positivity everywhere

The Hamiltonian $H = -\frac{1}{2}\Delta_{\mathbf{r}_1} - \frac{1}{2}\Delta_{\mathbf{r}_2} + V_{\mathrm{ext}}(\mathbf{r}_1) + V_{\mathrm{ext}}(\mathbf{r}_2) + |\mathbf{r}_1 - \mathbf{r}_2|^{-1}$ is spin-independent. By Zhislin's theorem [Zhi60], $E_0 = \inf\sigma(H|_{L^2(\mathbb{R}^6)}) < E_0^{(1)} := \inf\sigma(h_1) < 0$, where $h_1 := -\frac{1}{2}\Delta + V_{\mathrm{ext}}$ on $L^2(\mathbb{R}^3)$. Since the Coulomb potential belongs to the Kato class $K_6$ on $\mathbb{R}^6$, the semigroup $e^{-tH}$ is positivity-improving on $L^2(\mathbb{R}^6)$ and every eigenfunction is continuous on $\mathbb{R}^6$ and satisfies the local Harnack inequality [Sim82, Thms. B.1.1, C.1.1]. Consequently, $E_0$ is a simple eigenvalue of $H$ on $L^2(\mathbb{R}^6)$ with a unique normalized ground state $\Phi \in H^2(\mathbb{R}^6) \cap C(\mathbb{R}^6)$ satisfying $\Phi(\mathbf{r}_1,\mathbf{r}_2) > 0$ **everywhere** on $\mathbb{R}^6$. Since $H$ commutes with particle exchange $(\mathbf{r}_1,\mathbf{r}_2) \mapsto (\mathbf{r}_2,\mathbf{r}_1)$ and $\Phi > 0$, $\Phi$ is symmetric: $\Phi(\mathbf{r}_1,\mathbf{r}_2) = \Phi(\mathbf{r}_2,\mathbf{r}_1)$. Pairing $\Phi$ with the antisymmetric spin singlet $\frac{1}{\sqrt{2}}(\alpha(\sigma_1)\beta(\sigma_2) - \beta(\sigma_1)\alpha(\sigma_2))$ produces the unique normalized antisymmetric ground state $\Psi \in \mathcal{H}^2$. Its densities are
$$\rho_{2,\Psi}(\mathbf{r}_1,\mathbf{r}_2) = 2\Phi(\mathbf{r}_1,\mathbf{r}_2)^2, \qquad \rho_\Psi(\mathbf{r}) = 2\int_{\mathbb{R}^3} \Phi(\mathbf{r},\mathbf{r}')^2\,d\mathbf{r}'.$$
By [CDGLLOT26, Thm. 2] (or directly from $\Phi > 0$ everywhere), $\rho_\Psi \in H^2(\mathbb{R}^3) \cap C(\mathbb{R}^3)$ and $\rho_\Psi(\mathbf{r}) > 0$ everywhere on $\mathbb{R}^3$.

#### Step 2: Self-contained Dirichlet-projection / Yukawa-barrier lower bound on $\rho_\Psi$

Set $a := \max_{1\le A\le M} |\mathbf{R}_A|$, $I_1 := E_0^{(1)} - E_0 > 0$, and $\kappa_1 := \sqrt{2 I_1} > 0$. Fix any $\varepsilon > 0$. For any radius $R_1 > a + 1$, let $h_{1,R_1}$ be the Friedrichs extension of $-\frac{1}{2}\Delta + V_{\mathrm{ext}}$ on $H_0^1(B_{R_1}(0))$. Because $B_{R_1}(0)$ is bounded and $V_{\mathrm{ext}}$ is $(-\frac{1}{2}\Delta)$-form-bounded with relative bound $0$, $h_{1,R_1}$ has compact resolvent and a unique normalized strictly positive Dirichlet ground state $\varphi_{0,R_1} \in H_0^1(B_{R_1}(0))$ with eigenvalue $E_0^{(1)}(R_1) \downarrow E_0^{(1)}$ as $R_1 \to \infty$ (since $\bigcup_{R_1} C_c^\infty(B_{R_1})$ is a form core for $h_1$). Choose $R_1 > a + 1$ sufficiently large that
$$\beta := \sqrt{2\big(E_0^{(1)}(R_1) - E_0\big)} < \kappa_1 + \varepsilon.$$
Since $R_1 > a + 1$, $V_{\mathrm{ext}}$ is $C^\infty$ in a neighborhood of $\partial B_{R_1}(0)$, so elliptic boundary regularity yields $\varphi_{0,R_1} \in C^\infty$ near $\partial B_{R_1}(0)$ with $\varphi_{0,R_1} = 0$ and outward normal derivative $\partial_n \varphi_{0,R_1} \le 0$ on $\partial B_{R_1}(0)$.

Define the projection
$$u(\mathbf{r}) := \int_{B_{R_1}(0)} \Phi(\mathbf{r},\mathbf{r}')\,\varphi_{0,R_1}(\mathbf{r}')\,d\mathbf{r}'.$$
Then $u \in H^1(\mathbb{R}^3) \cap C(\mathbb{R}^3)$, $u(\mathbf{r}) > 0$ everywhere on $\mathbb{R}^3$, and by Cauchy-Schwarz (since $\|\varphi_{0,R_1}\|_{L^2(B_{R_1})} = 1$),
$$\rho_\Psi(\mathbf{r}) = 2\int_{\mathbb{R}^3} \Phi(\mathbf{r},\mathbf{r}')^2\,d\mathbf{r}' \ge 2\int_{B_{R_1}(0)} \Phi(\mathbf{r},\mathbf{r}')^2\,d\mathbf{r}' \ge 2 u(\mathbf{r})^2 \qquad \forall \mathbf{r} \in \mathbb{R}^3.$$

Now choose $R_2 > \frac{Z_{\mathrm{tot}} + 1}{Z_{\mathrm{tot}} - 1} R_1$ (for neutral molecules $Z_{\mathrm{tot}} = 2$, any $R_2 > 3 R_1$ suffices). For every $|\mathbf{r}| \ge R_2$ and every $\mathbf{r}' \in B_{R_1}(0)$, the triangle inequality gives $|\mathbf{r} - \mathbf{R}_A| \le |\mathbf{r}| + a < |\mathbf{r}| + R_1$ and $|\mathbf{r} - \mathbf{r}'| \ge |\mathbf{r}| - R_1$, hence
$$V_{\mathrm{ext}}(\mathbf{r}) + \frac{1}{|\mathbf{r} - \mathbf{r}'|} \le -\frac{Z_{\mathrm{tot}}}{|\mathbf{r}| + R_1} + \frac{1}{|\mathbf{r}| - R_1} = \frac{(Z_{\mathrm{tot}} + 1)R_1 - (Z_{\mathrm{tot}} - 1)|\mathbf{r}|}{(|\mathbf{r}| + R_1)(|\mathbf{r}| - R_1)} < 0.$$
Let $\eta \in C_c^\infty(\{|\mathbf{r}| > R_2\})$ with $\eta \ge 0$. Testing $H\Phi = E_0\Phi$ against $\eta(\mathbf{r}_1)\varphi_{0,R_1}(\mathbf{r}_2) \in H^1(\mathbb{R}^6)$ (extending $\varphi_{0,R_1}$ by $0$ outside $B_{R_1}$) and applying Green's first identity in $\mathbf{r}_2$ on $B_{R_1}(0)$ gives
$$\frac{1}{2}\int_{\mathbb{R}^3} \nabla u \cdot \nabla \eta\,d\mathbf{r} + \int_{\mathbb{R}^3} \big(E_0^{(1)}(R_1) - E_0 + V_{\mathrm{ext}}(\mathbf{r})\big) u(\mathbf{r})\eta(\mathbf{r})\,d\mathbf{r} + \int_{\mathbb{R}^3} \eta(\mathbf{r}) \int_{B_{R_1}} \frac{\Phi(\mathbf{r},\mathbf{r}')\varphi_{0,R_1}(\mathbf{r}')}{|\mathbf{r} - \mathbf{r}'|}\,d\mathbf{r}'\,d\mathbf{r}$$
$$= -\frac{1}{2}\int_{\mathbb{R}^3} \eta(\mathbf{r}) \int_{\partial B_{R_1}} \Phi(\mathbf{r},\mathbf{r}')\,\partial_n \varphi_{0,R_1}(\mathbf{r}')\,dS(\mathbf{r}')\,d\mathbf{r} \ge 0,$$
where the right-hand side is $\ge 0$ because $\eta \ge 0$, $\Phi > 0$, and $\partial_n \varphi_{0,R_1} \le 0$. Since $V_{\mathrm{ext}}(\mathbf{r}) + |\mathbf{r} - \mathbf{r}'|^{-1} < 0$ on $\operatorname{supp}(\eta) \times B_{R_1}(0)$, dropping those nonpositive terms and multiplying by $2$ yields the weak supersolution inequality
$$\int_{\{|\mathbf{r}| > R_2\}} \big(\nabla u \cdot \nabla \eta + \beta^2 u \eta\big)\,d\mathbf{r} \ge 0 \qquad \forall \eta \in C_c^\infty(\{|\mathbf{r}| > R_2\}),\ \eta \ge 0.$$
By continuity and strict positivity of $u$ on the compact sphere $\partial B_{R_2}(0)$, $m := \min_{|\mathbf{r}| = R_2} u(\mathbf{r}) > 0$. Define the Yukawa barrier
$$w(\mathbf{r}) := m R_2 e^{\beta R_2} \frac{e^{-\beta |\mathbf{r}|}}{|\mathbf{r}|} \in H^1(\{|\mathbf{r}| > R_2\}),$$
which satisfies $(-\Delta + \beta^2)w = 0$ on $\{|\mathbf{r}| > R_2\}$ and $w = m \le u$ on $\partial B_{R_2}(0)$. Hence $(w - u)_+ \in H_0^1(\{|\mathbf{r}| > R_2\})$, and testing the weak inequality $\int (\nabla(w-u)\cdot\nabla\eta + \beta^2(w-u)\eta) \le 0$ with $\eta = (w - u)_+$ (approximated by nonnegative $C_c^\infty$ functions) yields
$$\int_{\{|\mathbf{r}| > R_2\}} \big(|\nabla(w - u)_+|^2 + \beta^2 (w - u)_+^2\big)\,d\mathbf{r} \le 0 \implies u(\mathbf{r}) \ge w(\mathbf{r}) \quad \forall |\mathbf{r}| \ge R_2.$$
Combined with $\min_{|\mathbf{r}| \le R_2} \rho_\Psi(\mathbf{r}) > 0$ and $\rho_\Psi \ge 2 u^2$, there exists $c_\varepsilon > 0$ such that
$$\rho_\Psi(\mathbf{r}) \ge c_\varepsilon (1 + |\mathbf{r}|)^{-2} e^{-2(\kappa_1 + \varepsilon)|\mathbf{r}|} \qquad \forall \mathbf{r} \in \mathbb{R}^3.$$
*(Cf. [HOHA79, CS81] for related atomic lower bounds via comparison and path integrals; the proof above is self-contained and applies to arbitrary clamped-nuclei $N=2$ molecules.)*

#### Step 3: Hilbert-Schmidt compactness and spectral gap

Choose explicit rational parameters $\alpha := \frac{4}{5}\kappa_1 \in (0, \kappa_1)$ and $\varepsilon := \frac{1}{10}\kappa_1 > 0$. Then
$$(\kappa_1 + \varepsilon)^2 = \frac{121}{100}\kappa_1^2 < \frac{128}{100}\kappa_1^2 = 2\alpha^2 \implies \sqrt{2}\alpha - (\kappa_1 + \varepsilon) > \frac{3}{100}\kappa_1 > 0.$$
Consequently, the weight $(1 + |\mathbf{r}|)^2 (1 + |\mathbf{r}'|)^2 e^{-2(\sqrt{2}\alpha - \kappa_1 - \varepsilon)(|\mathbf{r}| + |\mathbf{r}'|)}$ is uniformly bounded on $\mathbb{R}^3 \times \mathbb{R}^3$ by a finite constant $M_0 < \infty$. Applying Step 2 and Theorem 2(b) with $p = 2$,
$$\|T_\Psi\|_{\mathrm{HS}}^2 = \iint_{\mathbb{R}^6} \frac{\rho_{2,\Psi}(\mathbf{r},\mathbf{r}')^2}{\rho_\Psi(\mathbf{r})\rho_\Psi(\mathbf{r}')}\,d\mathbf{r}\,d\mathbf{r}' \le \frac{M_0}{c_\varepsilon^2} \iint_{\mathbb{R}^6} e^{2\sqrt{2}\alpha(|\mathbf{r}|+|\mathbf{r}'|)} \rho_{2,\Psi}(\mathbf{r},\mathbf{r}')^2\,d\mathbf{r}\,d\mathbf{r}' < \infty.$$
Therefore $T_\Psi = S''_\Psi - 1$ is Hilbert-Schmidt, hence compact, on $L^2(\mathbb{R}^3)$, so $\sigma_{\mathrm{ess}}(S''_\Psi) = \{1\}$. Since $\Psi \in \mathcal{H}^2$ and $\rho_\Psi > 0$ everywhere on $\mathbb{R}^3$, [CDGLLOT26, Thm. 2] gives $\ker(S''_\Psi) = \{0\}$. Because $S''_\Psi \ge 0$ and its spectrum can accumulate only at $1$, $0 \notin \sigma(S''_\Psi)$, whence $g_S = \min\sigma(S''_\Psi) > 0$. $\blacksquare$

---

## 5. Proof of Theorem 4: Exact Conditional Reduction Theorem for General $N \ge 3$

### Proof of Theorem 4

Let $N \ge 3$ and $\Psi \in \mathcal{H}^2$ be a normalized neutral molecular ground state with $I_1 = E_0^{\mathrm{ferm}}(N-1) - E_0^{\mathrm{ferm}}(N) > 0$ and $\kappa_1 = \sqrt{2 I_1}$.

- **(a) Pointwise exponential lower bound.** If $\rho_\Psi(\mathbf{r}) \ge c(1+|\mathbf{r}|)^{-m} e^{-2\beta|\mathbf{r}|}$ a.e. with $\beta < \sqrt{2}\kappa_1$, pick $\alpha \in (\beta/\sqrt{2}, \kappa_1)$. Then $\sqrt{2}\alpha - \beta > 0$, so $(1+|\mathbf{r}|)^m (1+|\mathbf{r}'|)^m e^{-2(\sqrt{2}\alpha - \beta)(|\mathbf{r}|+|\mathbf{r}'|)} \le M_1 < \infty$, and Theorem 2(b) ($p = 2$) gives
  $$\|T_\Psi\|_{\mathrm{HS}}^2 \le \frac{M_1}{c^2} \|e^{\sqrt{2}\alpha(|\mathbf{r}|+|\mathbf{r}'|)}\rho_{2,\Psi}\|_{L^2(\mathbb{R}^6)}^2 < \infty.$$
- **(b) $L^r$-integrability criterion.** Suppose $e^{-2\sqrt{2}\alpha|\mathbf{r}|}\rho_\Psi(\mathbf{r})^{-1} \in L^r(\mathbb{R}^3)$ for some $\alpha \in (0, \kappa_1)$ and $r \in [3, \infty]$. For $r = \infty$ this reduces to part (a) with $m = 0, \beta = \sqrt{2}\alpha$. For $r \in [3, \infty)$, set $q := \frac{2r}{r-1} \in (2, 3]$, so $\frac{1}{q/2} + \frac{1}{r} = 1$. By Theorem 2(b), $e^{\sqrt{2}\alpha(|\mathbf{r}|+|\mathbf{r}'|)}\rho_{2,\Psi} \in L^q(\mathbb{R}^6)$, hence its square lies in $L^{q/2}(\mathbb{R}^6)$. Applying Hölder's inequality with conjugate pair $(q/2, r)$ yields
  $$\|T_\Psi\|_{\mathrm{HS}}^2 = \iint_{\mathbb{R}^6} \big(e^{2\sqrt{2}\alpha(|\mathbf{r}|+|\mathbf{r}'|)}\rho_{2,\Psi}^2\big) \cdot \left(\frac{e^{-2\sqrt{2}\alpha(|\mathbf{r}|+|\mathbf{r}'|)}}{\rho_\Psi(\mathbf{r})\rho_\Psi(\mathbf{r}')}\right) d\mathbf{r}\,d\mathbf{r}' \le \|e^{\sqrt{2}\alpha(|\mathbf{r}|+|\mathbf{r}'|)}\rho_{2,\Psi}\|_{L^q(\mathbb{R}^6)}^2 \left\|\frac{e^{-2\sqrt{2}\alpha|\cdot|}}{\rho_\Psi}\right\|_{L^r(\mathbb{R}^3)}^2 < \infty.$$
  In particular, at $r = 3$, an isolated zero $\rho_\Psi(\mathbf{r}) \asymp |\mathbf{r} - \mathbf{r}_0|^{2\gamma}$ in $\mathbb{R}^3$ has $\rho_\Psi^{-3} \asymp |\mathbf{r} - \mathbf{r}_0|^{-6\gamma}$, which is locally integrable iff $6\gamma < 3$, i.e. $\gamma < 1/2$.
- **(c) Necessary and sufficient tail-compactness equivalence.** Assume $\rho_\Psi > 0$ everywhere on $\mathbb{R}^3$. Since $\Psi \in \mathcal{H}^2$, $\rho_\Psi \in H^2(\mathbb{R}^3) \cap C(\mathbb{R}^3)$ [CDGLLOT26, Thm. 2], so for every $R > 0$, $\min_{\overline{B_R}} \rho_\Psi > 0$ and Theorem 2(c) implies that $P_R T_\Psi P_R$ (with $P_R := \mathbf{1}_{B_R}$) is Hilbert-Schmidt, hence compact. Set $Q_R := I - P_R = \mathbf{1}_{B_R^c}$.
  - ($\Rightarrow$) If $T_\Psi$ is compact, then because $Q_R \to 0$ strongly as $R \to \infty$, a standard property of compact operators gives $\|Q_R T_\Psi\|_{L^2\to L^2} \to 0$.
  - ($\Leftarrow$) Conversely, if $\|Q_R T_\Psi\|_{L^2\to L^2} \to 0$, then writing $T_\Psi - P_R T_\Psi P_R = Q_R T_\Psi + P_R T_\Psi Q_R$ and using self-adjointness $\|P_R T_\Psi Q_R\| \le \|T_\Psi Q_R\| = \|Q_R T_\Psi\|$, we obtain $\|T_\Psi - P_R T_\Psi P_R\| \le 2\|Q_R T_\Psi\| \to 0$. Thus $T_\Psi$ is the operator-norm limit of compact operators $P_R T_\Psi P_R$, hence compact. $\blacksquare$

---

## 6. Proof of Theorem 5: Smooth $\mathcal{H}^\infty$ Non-Compactness Example with $\rho_\Psi > 0$ a.e. (Revision 2)

**Credit.** The mechanism is that of [CDGLLOT26, App. D]: there, $\mathbb{R}^3$ is tiled by disjoint cubes $C_n$ of volume $2$, a two-electron Slater determinant built from indicator functions of the two halves $A_1, A_2$ of the cube is placed in each $C_n$ with probability $p_n$ ([CDGLLOT26, eqs. (310)-(315)]), the $p_n$ cancel from the kernel ([CDGLLOT26, eqs. (317)-(318)]), and $\sigma(S''_\Psi) = [0,1] \cup \{2\}$ for $t_n$ dense ([CDGLLOT26, eq. (319)]); the authors also note that the example is insensitive to the decay of $\rho_\Psi$ and "can of course be adapted to a general electron number $N$". Their density is $\sum_n p_n \mathbb{1}_{C_n} > 0$ a.e., but $\Psi \notin \mathcal{H}^1$. The only new point below is smoothness. The Revision 1 version of this proof used bumps with compact support inside non-tiling cubes; its density vanished on open sets, so it violated the standing assumption $\rho_\Psi > 0$ a.e. under which $T_\Psi$ is defined (Section 1 and [CDGLLOT26, eq. (162)]). The repair below follows the maintainer's suggestion.

### Proof of Theorem 5

*Smooth half-cube orbitals.* Let $g(x) := \exp\!\big(-1/(x(1/2 - x))\big)$ for $x \in (0, 1/2)$ and $g(x) := 0$ otherwise, and $h(y) := \exp\!\big(-1/(y(1-y))\big)$ for $y \in (0,1)$ and $h(y) := 0$ otherwise. Both are $C^\infty$ on $\mathbb{R}$, strictly positive on their open intervals, and vanish to all orders at the endpoints. Put $\chi_1(x,y,z) := c\,g(x)h(y)h(z)$ and $\chi_2(x,y,z) := \chi_1(x - 1/2, y, z)$, with $c > 0$ chosen so that $\|\chi_1\|_{L^2} = \|\chi_2\|_{L^2} = 1$. Then $\chi_1, \chi_2 \in C_c^\infty(\mathbb{R}^3)$, $\chi_j > 0$ exactly on the open half-cube $H_1 := (0,1/2)\times(0,1)^2$, resp. $H_2 := (1/2,1)\times(0,1)^2$, and $\chi_1\chi_2 \equiv 0$.

*Tiling.* Enumerate $\mathbb{Z}^3 = \{\mathbf{z}_n\}_{n \ge 1}$, let $Q_n := \mathbf{z}_n + (0,1)^3$ and $\chi_{n,j} := \chi_j(\cdot - \mathbf{z}_n)$. The open cubes $Q_n$ are pairwise disjoint and cover $\mathbb{R}^3$ up to the null set of their faces, and every point of $\mathbb{R}^3$ (resp. $\mathbb{R}^6$) has a neighbourhood meeting only finitely many closed cubes $\overline{Q_n}$ (resp. $\overline{Q_n}\times\overline{Q_n}$). For $t_n \in [0,1]$ set $\varphi_{n,1} := \sqrt{t_n}\,\chi_{n,1} + \sqrt{1-t_n}\,\chi_{n,2}$, $\varphi_{n,2} := \sqrt{t_n}\,\chi_{n,2} - \sqrt{1-t_n}\,\chi_{n,1}$ (orthonormal, since $\chi_{n,1}\chi_{n,2} \equiv 0$), and $\Psi_n := (\varphi_{n,1}\alpha)\wedge(\varphi_{n,2}\beta)$, the smooth analogue of [CDGLLOT26, eq. (310)]. Each $\Psi_n \in C_c^\infty$ is supported in $\overline{Q_n}\times\overline{Q_n}$ and is a translate of a fixed function of $t_n$ whose coefficients lie in $[-1,1]$, so $\|\Psi_n\|_{\mathcal{H}^k} \le B_k$ uniformly in $n$ for every $k \ge 0$.

*Weights.* Given a positive nonincreasing $w$, put $\tilde p_n := \min(2^{-n}, w(|\mathbf{z}_n| + 2))$ and $p_n := \tilde p_n / \sum_m \tilde p_m$; then $p_n > 0$, $\sum_n p_n = 1$ and $p_n \le c_w\, w(|\mathbf{z}_n| + 2)$ with $c_w := (\sum_m \tilde p_m)^{-1}$. Define
$$\Psi := \sum_{n \ge 1} \sqrt{p_n}\,\Psi_n .$$
At every point of $\mathbb{R}^6$ off a null set at most one term is non-zero, so $\|\Psi\|^2 = \sum_n p_n = 1$, $\partial^\gamma \Psi = \sum_n \sqrt{p_n}\,\partial^\gamma \Psi_n$ (a locally finite sum of $C^\infty$ functions) and $\|\Psi\|_{\mathcal{H}^k}^2 = \sum_n p_n \|\Psi_n\|_{\mathcal{H}^k}^2 \le B_k^2$. Hence $\Psi \in \bigcap_{k \ge 0} \mathcal{H}^k$.

*Density and pair density.* With $q_{n,1} := |\varphi_{n,1}|^2 = t_n\chi_{n,1}^2 + (1-t_n)\chi_{n,2}^2$ and $q_{n,2} := |\varphi_{n,2}|^2 = (1-t_n)\chi_{n,1}^2 + t_n\chi_{n,2}^2$, on $Q_n$ (resp. $Q_n \times Q_n$)
$$\rho_\Psi = p_n\big(\chi_{n,1}^2 + \chi_{n,2}^2\big), \qquad \rho_{2,\Psi} = p_n\big(q_{n,1}\otimes q_{n,2} + q_{n,2}\otimes q_{n,1}\big),$$
and $\rho_{2,\Psi}(\mathbf{r},\mathbf{r}') = 0$ if $\mathbf{r}, \mathbf{r}'$ lie in different cubes. Thus $\rho_\Psi = \sum_n p_n(\chi_{n,1}^2 + \chi_{n,2}^2)$ is a locally finite sum of $C^\infty$ functions, so $\rho_\Psi \in C^\infty(\mathbb{R}^3)$; it is strictly positive on every open half-cube $\mathbf{z}_n + H_j$, hence $\rho_\Psi > 0$ outside the null set $\bigcup_n \partial(\mathbf{z}_n + H_1) \cup \partial(\mathbf{z}_n + H_2)$, i.e. **almost everywhere**, and $T_\Psi$ is well defined. For $\mathbf{r} \in Q_n$ we have $|\mathbf{r}| \le |\mathbf{z}_n| + \sqrt{3}$ and, $\chi_{n,1}, \chi_{n,2}$ having disjoint supports, $\rho_\Psi(\mathbf{r}) \le p_n \|\chi_1\|_\infty^2 \le c_w \|\chi_1\|_\infty^2\, w(|\mathbf{r}|)$, since $w$ is nonincreasing.

*Block structure.* Let $e_{n,j} := \chi_{n,j}$ ($j = 1,2$), an orthonormal pair in $L^2(Q_n)$. Because the supports are disjoint, $\sqrt{\rho_\Psi} = \sqrt{p_n}(e_{n,1} + e_{n,2})$ on $Q_n$, and a.e. on $Q_n$
$$\frac{q_{n,1}}{\sqrt{\rho_\Psi}} = p_n^{-1/2}\big(t_n e_{n,1} + (1-t_n)e_{n,2}\big), \qquad \frac{q_{n,2}}{\sqrt{\rho_\Psi}} = p_n^{-1/2}\big((1-t_n)e_{n,1} + t_n e_{n,2}\big).$$
The factor $p_n$ cancels in $k_\Psi$ (as in [CDGLLOT26, eq. (317)]), so $T_\Psi = \bigoplus_n T_n$ on $L^2(\mathbb{R}^3) = \bigoplus_n L^2(Q_n)$, where $T_n = |f_n\rangle\langle g_n| + |g_n\rangle\langle f_n|$ with $f_n = t_n e_{n,1} + (1-t_n)e_{n,2}$, $g_n = (1-t_n)e_{n,1} + t_n e_{n,2}$. In the basis $(e_{n,1}, e_{n,2})$ this is the matrix [CDGLLOT26, eq. (313)]
$$M(t_n) = \begin{pmatrix} 2 t_n(1-t_n) & t_n^2 + (1-t_n)^2 \\ t_n^2 + (1-t_n)^2 & 2 t_n(1-t_n) \end{pmatrix},$$
with eigenvalues $1$ (eigenvector $v_n := \frac{1}{\sqrt{2}}(e_{n,1} + e_{n,2})$) and $-(1-2t_n)^2$ (eigenvector $u_n := \frac{1}{\sqrt{2}}(e_{n,1} - e_{n,2})$), and $T_n = 0$ on the orthogonal complement of $\operatorname{span}\{e_{n,1}, e_{n,2}\}$ in $L^2(Q_n)$. The $v_n$ are orthonormal with $T_\Psi v_n = v_n$, so $1$ is an eigenvalue of infinite multiplicity, $1 \in \sigma_{\mathrm{ess}}(T_\Psi)$, and $T_\Psi$ is not compact, for every choice of $(t_n)$ and $(p_n)$. Choosing $t_n \equiv t_0 \ne 1/2$ gives $\sigma_{\mathrm{ess}}(T_\Psi) = \{-(1-2t_0)^2, 0, 1\}$; choosing $(t_n)$ dense in $[0,1]$ gives $\sigma(S''_\Psi) = \sigma_{\mathrm{ess}}(S''_\Psi) = [0,1] \cup \{2\}$, exactly as in [CDGLLOT26, eq. (319)].

*General $N \ge 3$ (the adaptation indicated in [CDGLLOT26, App. D]).* Split $(0,1)^3$ into the $N$ open slabs $P_j := ((j-1)/N, j/N)\times(0,1)^2$ and let $\chi^{(N)}_j \in C_c^\infty(\mathbb{R}^3)$ be $L^2$-normalized, strictly positive exactly on $P_j$ and flat on $\partial P_j$ (built from $g$ rescaled to $((j-1)/N, j/N)$ and $h$ as above). Let $\Psi^{(N)}_0$ be the Slater determinant of $\chi^{(N)}_1\alpha, \dots, \chi^{(N)}_N\alpha$ (orthonormal since the supports are disjoint), $\Psi^{(N)}_n$ its translate to $Q_n$, and $\Psi := \sum_n \sqrt{p_n}\,\Psi^{(N)}_n$ with $p_n$ as above. As before $\Psi \in \bigcap_k \mathcal{H}^k$, $\rho_\Psi = \sum_n p_n \sum_j (\chi^{(N)}_{j}(\cdot - \mathbf{z}_n))^2 \in C^\infty$ is positive a.e. and bounded by $C w(|\mathbf{r}|)$, and $T_\Psi = \bigoplus_n T_{\Psi^{(N)}_n}$ with $p_n$ cancelling. By the sum rule $\int \rho_{2}(\mathbf{r},\mathbf{r}')d\mathbf{r}' = (N-1)\rho(\mathbf{r})$ (Theorem 1), $v_n := N^{-1/2}\sqrt{\rho_{\Psi^{(N)}_n}}$ are orthonormal with $T_\Psi v_n = (N-1)v_n$, so $N - 1$ is an eigenvalue of infinite multiplicity and $T_\Psi$ is non-compact for every $N \ge 2$. $\blacksquare$

*Scope.* Like [CDGLLOT26, App. D], this is a statement about general smooth wave functions, not about Coulombic ground states; it shows that smoothness, a.e. positivity and fast decay of $\rho_\Psi$ do not by themselves imply compactness of $T_\Psi$.

---

## 7. Proof of Theorem 6: Pointwise Bound for Chandrasekhar Correlated Singlets and When It Is Attained (Revision 2)

### Proof of Theorem 6

Let $\phi_1, \phi_2 \in L^2(\mathbb{R}^3)$ be normalized, strictly positive orbitals with overlap $s := \langle \phi_1, \phi_2 \rangle$; since both orbitals are strictly positive, $s \in (0, 1]$, and $s = 1$ if and only if $\phi_1 = \phi_2$ (equality in Cauchy-Schwarz), and consider the radially correlated spin-singlet wave function [Cha44]
$$\Phi(\mathbf{r}_1,\mathbf{r}_2) := \frac{1}{\sqrt{2(1+s^2)}}\big(\phi_1(\mathbf{r}_1)\phi_2(\mathbf{r}_2) + \phi_2(\mathbf{r}_1)\phi_1(\mathbf{r}_2)\big).$$
Direct integration verifies $\|\Phi\|_{L^2(\mathbb{R}^6)}^2 = 1$,
$$\rho_{2,\Psi}(\mathbf{r}_1,\mathbf{r}_2) = 2\Phi(\mathbf{r}_1,\mathbf{r}_2)^2 = \frac{1}{1+s^2}\big(\phi_1(\mathbf{r}_1)\phi_2(\mathbf{r}_2) + \phi_2(\mathbf{r}_1)\phi_1(\mathbf{r}_2)\big)^2,$$
and
$$\rho_\Psi(\mathbf{r}) = \frac{1}{1+s^2}\big(\phi_1(\mathbf{r})^2 + 2s\phi_1(\mathbf{r})\phi_2(\mathbf{r}) + \phi_2(\mathbf{r})^2\big).$$
Setting $u := \phi_2(\mathbf{r}_1)/\phi_1(\mathbf{r}_1) > 0$ and $v := \phi_2(\mathbf{r}_2)/\phi_1(\mathbf{r}_2) > 0$, we obtain
$$\frac{\rho_{2,\Psi}(\mathbf{r}_1,\mathbf{r}_2)}{\rho_\Psi(\mathbf{r}_1)\rho_\Psi(\mathbf{r}_2)} = (1 + s^2)\frac{(u + v)^2}{(1 + 2su + u^2)(1 + 2sv + v^2)}.$$
Expanding the difference of denominator and numerator yields the exact sum-of-squares algebraic identity
$$(1 + 2su + u^2)(1 + 2sv + v^2) - (u + v)^2 = (1 - uv)^2 + 2s(u + v)(1 + uv) + 4s^2 uv \ge 0$$
for all $u, v > 0$ and $s \ge 0$. Write $f(u,v) := (u+v)^2/\big((1+2su+u^2)(1+2sv+v^2)\big)$, so that the ratio is $(1+s^2) f(u,v)$ and the identity says $f \le 1$. Hence $\rho_{2,\Psi}(\mathbf{r}_1,\mathbf{r}_2) \le (1 + s^2)\rho_\Psi(\mathbf{r}_1)\rho_\Psi(\mathbf{r}_2)$ everywhere on $\mathbb{R}^3 \times \mathbb{R}^3$, which implies $\|T_\Psi\|_{\mathrm{HS}}^2 \le (1 + s^2)^2 N^2 = 4(1 + s^2)^2$. This proves part (a). (The HS bound uses $k_\Psi \le (1+s^2)\sqrt{\rho_\Psi\otimes\rho_\Psi}$ and $\iint \rho_\Psi \otimes \rho_\Psi = N^2 = 4$.)

**Part (b): when is $1+s^2$ the supremum? (Revision 2; corrects the Revision 1 sharpness claim.)** Revision 1 asserted that $1+s^2$ is attained (as a supremum) for every such singlet, by letting $u \to 0$ and $v \to \infty$. That limit is available only if $u = \phi_2/\phi_1$ takes arbitrarily small and arbitrarily large values; the claim is withdrawn and replaced by the following characterization. Let $m := \operatorname{ess\,inf} \phi_2/\phi_1 \in [0,\infty)$ and $M := \operatorname{ess\,sup} \phi_2/\phi_1 \in (0,\infty]$; $u$ and $v$ range independently over the essential range of $\phi_2/\phi_1$.

- If $m = 0$ and $M = \infty$: for every $\varepsilon \in (0,1)$ the sets $\{u < \varepsilon\}$ and $\{v > 1/\varepsilon\}$ have positive measure, and on their product $(u+v)^2 \ge v^2$, $1 + 2su + u^2 \le 1 + 2s\varepsilon + \varepsilon^2$ and $1 + 2sv + v^2 \le v^2(1 + 2s\varepsilon + \varepsilon^2)$, so $f(u,v) \ge (1 + 2s\varepsilon + \varepsilon^2)^{-2} \to 1$ as $\varepsilon \to 0$; e.g. $f(\varepsilon, 1/\varepsilon) = \big((1+\varepsilon^2)/(1+2s\varepsilon+\varepsilon^2)\big)^2 \ge 1 - 4s\varepsilon$. So $\operatorname{ess\,sup}\, \rho_{2,\Psi}/(\rho_\Psi\otimes\rho_\Psi) = 1 + s^2$.
- If $m > 0$: for $u, v \ge m$ with, say, $u \le v$, $(1+uv)/(u+v) \ge (1+uv)/(2v) \ge u/2 \ge m/2$, hence the deficit $D := (1-uv)^2 + 2s(u+v)(1+uv) + 4s^2uv \ge s m (u+v)^2$ and $f = (u+v)^2/((u+v)^2 + D) \le 1/(1 + sm) < 1$.
- If $M < \infty$: for $u \le v \le M$, $(1+uv)/(u+v) \ge 1/(2v) \ge 1/(2M)$, so likewise $f \le 1/(1 + s/M) < 1$.

Hence $1 + s^2$ is the essential supremum of the ratio **if and only if** $m = 0$ and $M = \infty$. Examples:
- *Identical orbitals* ($s = 1$, $\phi_1 = \phi_2$): $u \equiv v \equiv 1$, so $f \equiv 4/16$ and the ratio is identically $2 \cdot 4/16 = 1/2$, not $1 + s^2 = 2$ (the maintainer's example).
- *Equal-width Gaussians with different centres*: $\phi_{\mathbf{0}}(\mathbf{r}) = \pi^{-3/4}e^{-|\mathbf{r}|^2/2}$ and $\phi_{\mathbf{d}}(\mathbf{r}) = \phi_{\mathbf{0}}(\mathbf{r} - \mathbf{d})$ have $s = e^{-|\mathbf{d}|^2/4}$ and $\phi_{\mathbf{d}}/\phi_{\mathbf{0}} = e^{\mathbf{r}\cdot\mathbf{d} - |\mathbf{d}|^2/2}$ with range $(0,\infty)$. So for every $s \in (0,1)$ the constant $1+s^2$ cannot be lowered as a function of $s$ alone; at $s = 1$ it can (the ratio is then $1/2$).

**Part (c): the $1s$ pair.** Let $\phi_1 = \phi_\alpha$, $\phi_2 = \phi_\beta$ with $\phi_\gamma(\mathbf{r}) = (\gamma^3/\pi)^{1/2}e^{-\gamma|\mathbf{r}|}$, $\alpha > \beta > 0$, $\tau := \beta/\alpha \in (0,1)$. Then $s = 8(\alpha\beta)^{3/2}/(\alpha+\beta)^3 = 8\tau^{3/2}/(1+\tau)^3$ and $u = \tau^{3/2}e^{(\alpha-\beta)|\mathbf{r}|}$ ranges continuously over $[m, \infty)$ with $m := \tau^{3/2} \in (0,1)$ (the maintainer's lower bound $(\beta/\alpha)^{3/2}$). Since $(1+\tau)^3 < 8$, $m < s$. We claim
$$\sup_{u, v \ge m} f(u,v) = \frac{1}{c}, \qquad c := 1 + 2sm + m^2,$$
so that $\sup \rho_{2,\Psi}/(\rho_\Psi\otimes\rho_\Psi) = (1+s^2)/(1+2sm+m^2) < 1 + s^2$ (not attained; approached as $|\mathbf{r}_1| = 0$, $|\mathbf{r}_2| \to \infty$). More generally this holds whenever $0 < m < 1$, $m \le s$ and the essential range of $\phi_2/\phi_1$ has infimum $m$ and is unbounded above. Proof: write $u = m + a$, $v = m + b$ with $a, b \ge 0$ and $p := 2(s+m)$. Direct expansion gives the polynomial identity
$$(1+2su+u^2)(1+2sv+v^2) - c\,(u+v)^2 = K + L(a+b) + \mu\, ab + p\, ab(a+b) + a^2b^2,$$
with $K := c(c - 4m^2)$, $L := 2c(s-m)$, $\mu := p^2 - 2c = 4s^2 + 4sm + 2m^2 - 2$. Here $L \ge 0$ and $p > 0$. Since $s \ge m$, $c \ge 1 + 3m^2$ and $c - 4m^2 \ge 1 - m^2 > 0$, so $K \ge (1+3m^2)(1-m^2) = 1 + 2m^2 - 3m^4 > 0$. If $\mu < 0$ then, as $\mu \ge 10m^2 - 2$, $\mu^2 \le (2 - 10m^2)^2 = 4 - 40m^2 + 100m^4 \le 4 + 8m^2 - 12m^4 \le 4K$ (the middle step is $112m^4 \le 48m^2$, true because $\mu < 0$ forces $m^2 < 1/5 < 3/7$). Hence $K + \mu x + x^2 \ge 0$ for all $x \ge 0$, and with $x = ab$ the right-hand side is $\ge 0$, i.e. $f \le 1/c$ on $[m,\infty)^2$. Conversely $1/c - f(m, v) = (1 + 2(s-m)v - m^2)/\big(c(1+2sv+v^2)\big) \to 0$ as $v \to \infty$. $\blacksquare$

For example $(\alpha,\beta) = (4,1)$ gives $m = 1/8$, $s = 64/125$ and supremum $1262144/1143625 \approx 1.104$, below $1+s^2 = 19721/15625 \approx 1.262$; all four $1s$ cases of `verify_certificate.py` (P22) check the identity on a $3\times 3$ grid (which determines a polynomial of bidegree $(2,2)$) and the conditions $K > 0$, $L \ge 0$, $p > 0$, $\mu \ge 0$ or $\mu^2 \le 4K$ in exact arithmetic. Consequently the HS bound improves to $\|T_\Psi\|_{\mathrm{HS}}^2 \le 4(1+s^2)^2/c^2$ for the $1s$ pair.

---

## 8. Primary References

- **[Agm82]** S. Agmon, *Lectures on Exponential Decay of Solutions of Second-Order Elliptic Equations: Bounds on Eigenfunctions of N-Body Schrödinger Operators*, Mathematical Notes 29, Princeton University Press, 1982 (MR0745286).
- **[CDGLLOT26]** É. Cancès, T. Duez, J. van Gog, A. B. Lauritsen, M. Lewin, J. Oldenburg, and J. Toulouse, *Variational and geometric time-dependent density-functional theory of electronic systems*, arXiv:2611.21431v1 (Nov 16, 2026), https://arxiv.org/abs/2611.21431.
- **[Cha44]** S. Chandrasekhar, *Some Remarks on the Negative Hydrogen Ion and its Absorption Coefficient*, Astrophys. J. 100 (1944), 176-180, https://doi.org/10.1086/144654.
- **[CS81]** R. Carmona and B. Simon, *Pointwise bounds on eigenfunctions and wave packets in N-body quantum systems. V. Lower bounds and path integrals*, Comm. Math. Phys. 80 (1981), 59-98, https://doi.org/10.1007/BF01213596.
- **[Fri03]** G. Friesecke, *On the infinitude of non-zero eigenvalues of the single-electron density matrix for atoms and molecules*, Proc. R. Soc. Lond. A 459 (2003), 47-52, https://doi.org/10.1098/rspa.2002.1027.
- **[Gar20]** L. Garrigue, *Unique Continuation for Many-Body Schrödinger Operators and the Hohenberg-Kohn Theorem. II: The Pauli Hamiltonian*, Doc. Math. 25 (2020), 869-898, https://doi.org/10.4171/DM/765.
- **[HeaSob23]** P. Hearnshaw and A. V. Sobolev, *The diagonal behaviour of the one-particle Coulombic density matrix*, Probab. Math. Phys. 4 (2023), No. 4, 935-964, https://doi.org/10.2140/pmp.2023.4.935.
- **[HOHA78]** T. Hoffmann-Ostenhof, M. Hoffmann-Ostenhof, and R. Ahlrichs, *"Schrödinger inequalities" and asymptotic behavior of many-electron densities*, Phys. Rev. A 18 (1978), 328-334, https://doi.org/10.1103/PhysRevA.18.328.
- **[HOHA79]** M. Hoffmann-Ostenhof, T. Hoffmann-Ostenhof, and R. Ahlrichs, *Lower and upper bounds to the decay of the ground state one-electron density of helium-like systems*, J. Phys. A: Math. Gen. 12 (1979), 1185-1201, https://doi.org/10.1088/0305-4470/12/8/012.
- **[AHHM81]** R. Ahlrichs, M. Hoffmann-Ostenhof, T. Hoffmann-Ostenhof, and J. D. Morgan, *Bounds on the decay of electron densities with screening*, Phys. Rev. A 23 (1981), 2106-2117, https://doi.org/10.1103/PhysRevA.23.2106.
- **[Kato51]** T. Kato, *Fundamental properties of Hamiltonian operators of Schrödinger type*, Trans. Amer. Math. Soc. 70 (1951), 195-211, https://doi.org/10.1090/S0002-9947-1951-0041010-X.
- **[Sim82]** B. Simon, *Schrödinger semigroups*, Bull. Amer. Math. Soc. (N.S.) 7 (1982), 447-526, https://doi.org/10.1090/S0273-0979-1982-15041-8.
- **[Zhi60]** G. M. Zhislin, *A study of the spectrum of the Schrödinger operator for a system of several particles*, Trudy Moskov. Mat. Obshch. 9 (1960), 81-120.
