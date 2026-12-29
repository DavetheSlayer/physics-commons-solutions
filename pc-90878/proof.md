# Rigorous Bounds, Derived RKKY Structure, Rare-Ball Free-Spin Windows, and a Limitation of the Single-Ball Falk–Bruch Estimate for PC-90878

> **Revision 2 (2026-12-28).** Following the maintainer review on issue #8009: (1) the RKKY kernel is now defined once, as $\chi_{xy} = \beta (s_x^z, s_y^z)_{\beta, H_0(v)} = X/2$ with $X = -\frac{1}{\beta}\sum_n G(x, y; i\omega_n)^2$, and used consistently in Theorems 3 and 5 (the previous text equated $2(s_x^z, s_y^z) = X/\beta$ with $X/2$, which is false); (2) Theorem 2(c) is restated as a limitation of our particular single-ball estimate only; it no longer claims that bare Falk–Bruch with the true $c_0$ cannot establish Milestone 1 or the Task. See `REVISIONS.md`.

## 1. Model, Observables, and Scope of Results

Let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^3$ with $L \ge 3$ be the three-dimensional discrete torus (degree $d = 6$ at every vertex), equipped with canonical spin-$1/2$ fermion operators $c_{x,s}, c^\dagger_{x,s}$ ($x \in \Lambda_L$, $s \in \{\uparrow, \downarrow\}$), local number operator $n_x = c^\dagger_{x,\uparrow} c_{x,\uparrow} + c^\dagger_{x,\downarrow} c_{x,\downarrow}$, and conduction-electron spin operator $\mathbf{s}_x = \frac{1}{2} \sum_{s,s'} c^\dagger_{x,s} \boldsymbol{\sigma}_{ss'} c_{x,s'}$. Let $(v_x)_{x \in \Lambda_L}$ be i.i.d. standard Gaussian random variables $\mathcal{N}(0,1)$, and let $(\eta_x)_{x \in \Lambda_L}$ be i.i.d. $\mathrm{Bernoulli}(c)$ random variables ($0 < c \le 1$) independent of $v$. At each site $x$ with $\eta_x = 1$, an impurity spin-$1/2$ operator $\mathbf{S}_x = \frac{1}{2} \boldsymbol{\sigma}_x$ acts on its own factor $\mathbb{C}^2_x$. For $J > 0$, $W > 0$, $0 < c \le 1$, and $\mu \in (-6, 6)$, the exact Hamiltonian of **PC-90878** on $\mathcal{H}_L(\eta) = \mathcal{F}(\ell^2(\Lambda_L) \otimes \mathbb{C}^2) \otimes \bigotimes_{x : \eta_x = 1} \mathbb{C}^2_x$ is

$$
H = H_0(v) + J \sum_{x \in \Lambda_L} \eta_x \, \mathbf{S}_x \cdot \mathbf{s}_x, \qquad H_0(v) = -\sum_{\langle x,y \rangle, s} \bigl(c^\dagger_{x,s} c_{y,s} + c^\dagger_{y,s} c_{x,s}\bigr) + \sum_{x \in \Lambda_L} (W v_x - \mu) n_x.
$$

For fixed $(v, \eta)$ with $\eta_0 = 1$ and $\beta > 0$, let $\langle \cdot \rangle_{\beta, H} = \mathrm{Tr}(\cdot \, e^{-\beta H}) / \mathrm{Tr}(e^{-\beta H})$, $\mathbf{S}_0(\tau) = e^{\tau H} \mathbf{S}_0 e^{-\tau H}$, and

$$
m_L(\beta; v, \eta) := \frac{1}{\beta} \int_0^\beta \langle \mathbf{S}_0(\tau) \cdot \mathbf{S}_0 \rangle_{\beta, H} \, d\tau, \qquad m_L(\beta) := \mathbb{E}\bigl[m_L(\beta; v, \eta) \;\big|\; \eta_0 = 1\bigr],
$$

$$
M(J, W, c, \mu) := \liminf_{\beta \to \infty} \liminf_{L \to \infty} m_L(\beta), \qquad \chi_{\mathrm{loc}, L}(\beta) := \frac{\beta}{3} m_L(\beta).
$$

**Honest scope statement.** The full resolution of **PC-90878** (deciding whether $M(J, W, c, \mu) > 0$ throughout a box $0 < W < W_0, 0 < J < J_0, 0 < c < c_0$ for every $\mu \in (-6, 6)$) and both Milestones 1 and 2 remain **OPEN**. In this document we prove **five theorems** directly for the exact Hamiltonian $H$ and observable $m_L(\beta)$—respecting the exact order of limits ($L \to \infty$ before $\beta \to \infty$), identifying the RKKY kernel by a formal second-order expansion of $H$ in $J$, and keeping all rare configurations of $(v, \eta)$:

1. **Theorem 1** establishes the exact $SU(2)$-Duhamel spectral representation of $m_L(\beta; v, \eta)$, the exact Kondo double-commutator identity $c_0(\beta; v, \eta) = -\frac{2}{3} J \langle \mathbf{S}_0 \cdot \mathbf{s}_0 \rangle_{\beta, H} \ge 0$, strict antiferromagnetic sign $\langle \mathbf{S}_0 \cdot \mathbf{s}_0 \rangle_{\beta, H} \le 0$, and the sharp rational Falk–Bruch lower bound $m_L(\beta; v, \eta) \ge \frac{3/4}{1 + \beta c_0}$, attaining exact asymptotic equality on the $2$-spin Kondo singlet.
2. **Theorem 2** proves an unconditional, **uniform-in-$L$ and uniform-in-$\eta$** many-body discrete subharmonic tunneling bound on $\langle n_0 \rangle_{\beta, H}$ inside any high-potential $\ell^1$-ball $B_R = \{x \in \Lambda_L : \|x\|_1 \le R\}$ with $W v_x - \mu \ge V > 6 + \frac{3}{4} J$, yielding an **exponentially long free-spin thermal window** $0 < \beta \le \frac{1}{2J} \bigl(\frac{V - \frac{3}{4}J}{6}\bigr)^{2R+2}$ in which $\liminf_{L \to \infty} m_L(\beta; v, \eta)$ stays strictly macroscopic. As a corollary (**Theorem 2(c)**), we show a **limitation of this particular estimate**: the single-ball lower bound obtained by inserting the upper bound of part (a) on $\langle n_0 \rangle$ into Falk–Bruch, restricted to one event $\{W v_x - \mu \ge V \ \forall x \in B_R\}$ at a time, gives a contribution to $\beta m_L(\beta)$ with a finite ceiling uniformly in $\beta$, $R$ and $V$. This does **not** bound the Falk–Bruch estimate with the true $c_0$ (for which no lower bound on $c_0$ is proved here), nor the average over all disorder configurations, so it does not show that Falk–Bruch cannot establish Milestone 1 or the Task.
3. **Theorem 3** identifies, by a formal second-order expansion of the free energy of $H$ in $J$, the RKKY spin-susceptibility kernel $\chi_{xy}(\beta; v) = \beta (s_x^z, s_y^z)_{\beta, H_0(v)} = -\frac{1}{2\beta} \sum_{\omega_n} G(x, y; i\omega_n)^2$ (Revision 2 normalization), proves it is real symmetric positive semidefinite for every $(v, \beta)$, proves the exact bipartite unfrustrated sign law $(-1)^{|x|-|y|} \chi_{xy}(\beta; 0) \ge 0$ at $W = 0, \mu = 0$ ($L$ even), and proves a Combes–Thomas discrete maximum-principle exponential suppression bound $(6/V)^{2R+2}$ on the derived RKKY coupling out of any high-potential ball $B_R$.
4. **Theorem 4** proves the exact $SU(2)$ Wigner–Eckart static moment formula $m_L(\infty; v, \eta) = \alpha_0^2 S(S+1)$ for irreducible spin-$S$ ground-state multiplets (giving $m_N(\infty) = \frac{1}{4} + \frac{1}{2N} \to \frac{1}{4}$ for a symmetric $N$-spin ferromagnet and $m(\infty) = 0$ for any $S=0$ singlet), and computes the exact bipartite sublattice-imbalance variance $\mathbb{E}[(N_A - N_B)^2 \mid \eta_0 = 1] = (1 - c)(1 + (L^3 - 2)c)$, showing that finite-volume sublattice imbalance contributes $O(L^{-3/2})$ per impurity and vanishes as $L \to \infty$.
5. **Theorem 5** constructs exact finite-cluster realizations of the PC-90878 Hamiltonian ($2$-spin Kondo singlet, $6$-site bipartite ring $C_6$ at $\mu = 0$ and $\mu = 3/2$, $3$-site triangle $C_3$, and $4$-site rare-ball chain), providing closed-form rational certificates for sharpness, sign-flip frustration away from $\mu = 0$, and the AF-singlet ($m = 0$) vs. FM-triplet ($m = 1/2$) RKKY dichotomy.

---

## 2. Theorem 1: Spectral Representation, Kondo Double-Commutator Identity, and Sharp Rational Falk–Bruch Bound

### Lemma 1.1 (Rational Falk–Bruch Kernel Inequality)
For every real $x \ge 0$,
$$
\frac{\tanh x}{x} \ge \frac{1}{1 + x \tanh x},
$$
with the convention $(\tanh 0)/0 = 1$, and with equality if and only if $x = 0$.

**Proof.** At $x = 0$, both sides equal $1$. For $x > 0$, multiplying both sides by $x(1 + x \tanh x) > 0$ shows the inequality is equivalent to
$$
\tanh x + x \tanh^2 x \ge x \iff \sinh x \cosh x + x \sinh^2 x \ge x \cosh^2 x.
$$
Using $\cosh^2 x - \sinh^2 x = 1$ and $\sinh x \cosh x = \frac{1}{2} \sinh(2x)$, this is equivalent to
$$
\frac{1}{2} \sinh(2x) \ge x \iff \sum_{k=1}^{\infty} \frac{(2x)^{2k+1}}{(2k+1)!} \ge 0,
$$
which holds strictly for all $x > 0$. $\square$

### Theorem 1 (Exact $SU(2)$-Duhamel Representation and Kondo Susceptibility Bound)
Let $L \ge 3$, $J > 0$, $W > 0$, $\mu \in \mathbb{R}$, $\beta > 0$, and let $(v, \eta)$ be any realization with $\eta_0 = 1$.

**(a) Exact spectral representation and zero-temperature limit.** The Hamiltonian $H$ commutes with the global spin generator $\mathbf{S}_{\mathrm{tot}} = \sum_{x \in \Lambda_L} (\mathbf{s}_x + \eta_x \mathbf{S}_x)$. Consequently,
$$
m_L(\beta; v, \eta) = 3 (S_0^z, S_0^z)_{\beta, H} = \frac{3}{4} \sum_{m,n} \tilde{w}_{mn} \frac{\tanh(x_{mn})}{x_{mn}},
$$
where $\{|m\rangle\}$ is an orthonormal eigenbasis of $H$ with eigenvalues $E_m$, $Z = \sum_m e^{-\beta E_m}$, $x_{mn} := \frac{\beta(E_n - E_m)}{2}$, and $\tilde{w}_{mn} := 4 \cdot \frac{e^{-\beta E_m} + e^{-\beta E_n}}{2Z} |\langle m | S_0^z | n \rangle|^2 \ge 0$ satisfies $\sum_{m,n} \tilde{w}_{mn} = 1$. In particular, $0 \le m_L(\beta; v, \eta) \le \frac{3}{4}$, and letting $P_0$ be the orthogonal projection onto the ground-state eigenspace of $H$,
$$
m_L(\infty; v, \eta) := \lim_{\beta \to \infty} m_L(\beta; v, \eta) = \frac{1}{\mathrm{Tr}(P_0)} \mathrm{Tr}\!\left((P_0 \mathbf{S}_0 P_0)^2\right).
$$

**(b) Exact Kondo double-commutator identity and strict antiferromagnetic alignment.** Define $c_0(\beta; v, \eta) := \langle [S_0^z, [H, S_0^z]] \rangle_{\beta, H}$. Then
$$
[S_0^z, [H, S_0^z]] = -J (S_0^x s_0^x + S_0^y s_0^y),
$$
and by $SU(2)$ invariance of the Gibbs state,
$$
0 \le c_0(\beta; v, \eta) = -\frac{2}{3} J \langle \mathbf{S}_0 \cdot \mathbf{s}_0 \rangle_{\beta, H} \le \frac{1}{2} J \langle n_0 (2 - n_0) \rangle_{\beta, H} \le \frac{1}{2} J \langle n_0 \rangle_{\beta, H}.
$$
In particular, $\langle \mathbf{S}_0 \cdot \mathbf{s}_0 \rangle_{\beta, H} \le 0$ for every $J > 0$, $\beta > 0$, $L \ge 3$, and $(v, \eta)$.

**(c) Sharp rational Falk–Bruch lower bound.** For every $L \ge 3$, $\beta > 0$, and $(v, \eta)$ with $\eta_0 = 1$,
$$
m_L(\beta; v, \eta) \ge \frac{3/4}{1 + \beta c_0(\beta; v, \eta)} \ge \frac{3/4}{1 + \frac{1}{2} \beta J \langle n_0(2 - n_0) \rangle_{\beta, H}} \ge \frac{3/4}{1 + \frac{1}{2} \beta J \langle n_0 \rangle_{\beta, H}}.
$$
Moreover, on the $2$-spin Kondo singlet $H_{\mathrm{2s}} = J \mathbf{S}_0 \cdot \mathbf{s}_0$ ($n_0 = 1$), $\lim_{\beta \to \infty} \beta m(\beta) = \frac{3}{2J} = \frac{3}{4 c_0(\infty)}$, so the bound is asymptotically exact.

**Proof.**
**(a)** By $SU(2)$ invariance, $\langle S_0^\alpha(\tau) S_0^\alpha \rangle_{\beta, H}$ is independent of $\alpha \in \{x, y, z\}$, so $m_L(\beta; v, \eta) = 3 (S_0^z, S_0^z)_{\beta, H}$. In the eigenbasis $\{|m\rangle\}$,
$$
(S_0^z, S_0^z)_{\beta, H} = \frac{1}{\beta Z} \sum_{m,n} |\langle m | S_0^z | n \rangle|^2 \int_0^\beta e^{-(\beta - \tau) E_m - \tau E_n} \, d\tau = \frac{1}{Z} \sum_{m,n} |\langle m | S_0^z | n \rangle|^2 \frac{e^{-\beta E_m} - e^{-\beta E_n}}{\beta(E_n - E_m)},
$$
where the ratio equals $e^{-\beta E_m}$ when $E_n = E_m$. Writing $\frac{e^{-\beta E_m} - e^{-\beta E_n}}{e^{-\beta E_m} + e^{-\beta E_n}} = \tanh(x_{mn})$ gives $(S_0^z, S_0^z)_{\beta, H} = \frac{1}{4} \sum_{m,n} \tilde{w}_{mn} \frac{\tanh(x_{mn})}{x_{mn}}$, and $\sum_{m,n} \tilde{w}_{mn} = 4 \langle (S_0^z)^2 \rangle_{\beta, H} = 1$ since $(S_0^z)^2 = \frac{1}{4} I$. Because $0 < \frac{\tanh x}{x} \le 1$, we have $0 \le m_L(\beta; v, \eta) \le \frac{3}{4}$. As $\beta \to \infty$, $\frac{\tanh(x_{mn})}{x_{mn}} \to 0$ whenever $E_n \ne E_m$ and equals $1$ when $E_n = E_m = E_0$, yielding $m_L(\infty; v, \eta) = \frac{3}{\mathrm{Tr}(P_0)} \mathrm{Tr}((P_0 S_0^z P_0)^2) = \frac{1}{\mathrm{Tr}(P_0)} \mathrm{Tr}((P_0 \mathbf{S}_0 P_0)^2)$ by $SU(2)$ symmetry.

**(b)** Since $S_0^z$ commutes with $H_0(v)$ and with $\mathbf{S}_x \cdot \mathbf{s}_x$ for all $x \ne 0$, using $[S_0^x, S_0^z] = -i S_0^y$ and $[S_0^y, S_0^z] = i S_0^x$ gives
$$
[H, S_0^z] = J \bigl(-i S_0^y s_0^x + i S_0^x s_0^y\bigr), \qquad [S_0^z, [H, S_0^z]] = -J (S_0^x s_0^x + S_0^y s_0^y).
$$
By $SU(2)$ invariance, $\langle S_0^x s_0^x \rangle = \langle S_0^y s_0^y \rangle = \frac{1}{3} \langle \mathbf{S}_0 \cdot \mathbf{s}_0 \rangle$, so $c_0(\beta; v, \eta) = -\frac{2}{3} J \langle \mathbf{S}_0 \cdot \mathbf{s}_0 \rangle_{\beta, H}$. In the eigenbasis $\{|m\rangle\}$,
$$
c_0(\beta; v, \eta) = \frac{1}{Z} \sum_{m,n} (e^{-\beta E_m} - e^{-\beta E_n})(E_n - E_m) |\langle m | S_0^z | n \rangle|^2 = \frac{1}{\beta} \sum_{m,n} \tilde{w}_{mn} \, x_{mn} \tanh(x_{mn}) \ge 0.
$$
(Equivalently, $F_L(\beta; J_0) = -\frac{1}{\beta} \ln \mathrm{Tr}\, e^{-\beta H(J_0)}$ is concave in the site-$0$ coupling $J_0$ with $F_L'(\beta; 0) = \langle \mathbf{S}_0 \cdot \mathbf{s}_0 \rangle_{J_0=0} = 0$, so $F_L'(\beta; J) = \langle \mathbf{S}_0 \cdot \mathbf{s}_0 \rangle_{\beta, H} \le 0$.) On the local Fock space at site $0$, $\mathbf{s}_0 = 0$ on $n_0 \in \{0, 2\}$ while on $n_0 = 1$ the operator $\mathbf{S}_0 \cdot \mathbf{s}_0$ has eigenvalues $-\frac{3}{4}$ (singlet) and $+\frac{1}{4}$ (triplet). Since $n_0(2 - n_0) = \mathbf{1}_{\{n_0 = 1\}} \le n_0$, we have the exact operator inequality
$$
-\frac{3}{4} n_0 (2 - n_0) \le \mathbf{S}_0 \cdot \mathbf{s}_0 \le \frac{1}{4} n_0 (2 - n_0),
$$
from which $c_0(\beta; v, \eta) = -\frac{2}{3} J \langle \mathbf{S}_0 \cdot \mathbf{s}_0 \rangle_{\beta, H} \le \frac{1}{2} J \langle n_0(2 - n_0) \rangle_{\beta, H} \le \frac{1}{2} J \langle n_0 \rangle_{\beta, H}$.

**(c)** By Lemma 1.1 and Jensen's inequality applied to the convex function $\phi(y) = (1 + y)^{-1}$ on $[0, \infty)$ with respect to the probability weights $\tilde{w}_{mn}$,
$$
m_L(\beta; v, \eta) = \frac{3}{4} \sum_{m,n} \tilde{w}_{mn} \frac{\tanh(x_{mn})}{x_{mn}} \ge \frac{3}{4} \sum_{m,n} \tilde{w}_{mn} \frac{1}{1 + x_{mn} \tanh(x_{mn})} \ge \frac{3/4}{1 + \sum_{m,n} \tilde{w}_{mn} x_{mn} \tanh(x_{mn})} = \frac{3/4}{1 + \beta c_0(\beta; v, \eta)}.
$$
Substituting part (b) yields the remaining inequalities. On $H_{\mathrm{2s}} = J \mathbf{S}_0 \cdot \mathbf{s}_0$, the ground state is the unique singlet $|S\rangle$ with $E_S = -\frac{3}{4} J$, the triplet has $E_T = \frac{1}{4} J$ ($\Delta = J$), $S_0^z |S\rangle = \frac{1}{2} |T_0\rangle$, $c_0(\infty) = \frac{1}{2} J$, and $\lim_{\beta \to \infty} \beta m(\beta) = 3 \cdot 2 \cdot \frac{1/4}{J} = \frac{3}{2J} = \frac{3}{4 c_0(\infty)}$. $\square$

---

## 3. Theorem 2: Many-Body Discrete Subharmonic Tunneling Bound, Exponential Free-Spin Window, and a Limitation of the Single-Ball Estimate

### Lemma 2.1 (Rational Thermal-Activation Bound)
For every $u \ge 0$, $u e^{-u} \le \frac{1}{2}$. Consequently, for every site $x \in \Lambda_L$, every $\beta > 0$, and every realization $(v, \eta)$,
$$
\sum_{s \in \{\uparrow, \downarrow\}} \langle c^\dagger_{x,s} [H, c_{x,s}] \rangle_{\beta, H} \ge -\frac{1}{2\beta} \langle 2 - n_x \rangle_{\beta, H} \ge -\frac{1}{\beta},
$$
and for any ground state $|0\rangle$ of $H$ (with energy $E_0 = \min \mathrm{spec}(H)$ on the full grand-canonical Hilbert space $\mathcal{H}_L(\eta)$),
$$
\sum_{s \in \{\uparrow, \downarrow\}} \langle 0 | c^\dagger_{x,s} [H, c_{x,s}] | 0 \rangle \ge 0.
$$

**Proof.** For all $u \ge 0$, $e^u \ge 1 + u + \frac{1}{2} u^2$, and
$$
\bigl(1 + u + \tfrac{1}{2} u^2\bigr) - 2u = \frac{1}{2}(u - 1)^2 + \frac{1}{2} \ge \frac{1}{2} > 0,
$$
so $e^u > 2u$, i.e. $u e^{-u} \le \frac{1}{2}$. In the eigenbasis $\{|m\rangle\}$ of $H$,
$$
\langle c^\dagger_{x,s} [H, c_{x,s}] \rangle_{\beta, H} = \frac{1}{Z} \sum_{m,n} e^{-\beta E_m} (E_n - E_m) |\langle n | c_{x,s} | m \rangle|^2.
$$
Terms with $E_n \ge E_m$ are non-negative. For $E_n < E_m$, setting $u = \beta(E_m - E_n) > 0$ gives
$$
e^{-\beta E_m} (E_n - E_m) = -\frac{1}{\beta} u e^{-u} e^{-\beta E_n} \ge -\frac{1}{2\beta} e^{-\beta E_n}.
$$
Summing over $m, n$ and $s \in \{\uparrow, \downarrow\}$ yields
$$
\sum_s \langle c^\dagger_{x,s} [H, c_{x,s}] \rangle_{\beta, H} \ge -\frac{1}{2\beta} \sum_s \langle c_{x,s} c^\dagger_{x,s} \rangle_{\beta, H} = -\frac{1}{2\beta} \langle 2 - n_x \rangle_{\beta, H} \ge -\frac{1}{\beta}.
$$
In a ground state $|0\rangle$, $\langle 0 | c^\dagger_{x,s} [H, c_{x,s}] | 0 \rangle = \langle 0 | c^\dagger_{x,s} (H - E_0) c_{x,s} | 0 \rangle \ge 0$ since $H - E_0 \ge 0$ on $\mathcal{H}_L(\eta)$. $\square$

### Theorem 2 (Uniform-in-$L$ Many-Body Tunneling Bound, Free-Spin Window, and Ceiling of the Single-Ball Estimate)
Let $L \ge 3$, $R \in \{0, 1, \dots, \lfloor (L-1)/2 \rfloor\}$, $J > 0$, $V > 6 + \frac{3}{4} J$, and set $\gamma := \frac{6}{V - \frac{3}{4} J} \in (0, 1)$. Let $B_R := \{x \in \Lambda_L : \|x\|_1 \le R\}$ (where $\|x\|_1$ is the graph distance on $\Lambda_L$), and suppose $(v, \eta)$ satisfies
$$
W v_x - \mu \ge V \qquad \text{for all } x \in B_R,
$$
with arbitrary $v_y \in \mathbb{R}$ for $y \notin B_R$ and arbitrary $\eta_y \in \{0, 1\}$ for all $y \in \Lambda_L$.

**(a) Many-body exponential tunneling bound.** For every $\beta > 0$,
$$
\langle n_0 \rangle_{\beta, H} \le 4 \gamma^{2R+2} + \frac{2}{\beta \bigl(V - \frac{3}{4} J\bigr)(1 - \gamma)^2},
$$
and for every ground state $|0\rangle$ of $H$, $\langle 0 | n_0 | 0 \rangle \le 2 \gamma^{2R+2}$. Both bounds are completely uniform in $L > 2R$, $\eta$, and $v|_{\Lambda_L \setminus B_R}$.

**(b) Uniform-in-$L$ exponential free-spin thermal window.** If in addition $\eta_0 = 1$, then for every $L > 2R$ and every $\beta > 0$,
$$
m_L(\beta; v, \eta) \ge \frac{3/4}{1 + \frac{J}{(V - \frac{3}{4} J)(1 - \gamma)^2} + 2 \beta J \gamma^{2R+2}}.
$$
In particular, throughout the exponentially long thermal window $0 < \beta \le \beta_{\mathrm{free}}(R, V, J) := \frac{1}{2J} \gamma^{-(2R+2)}$,
$$
\liminf_{L \to \infty} m_L(\beta; v, \eta) \ge \frac{3/4}{2 + \frac{J}{(V - \frac{3}{4} J)(1 - \gamma)^2}} > 0,
$$
and $\liminf_{\beta \to \infty} \liminf_{L \to \infty} \chi_{\mathrm{loc}, L}(\beta; v, \eta) \ge \frac{1}{8 J} \gamma^{-(2R+2)}$.

**(c) Ceiling of the single-ball estimate (a limitation of this estimate only).** Let $\mathcal{E}_{R, V} := \{\forall x \in B_R,\; W v_x - \mu \ge V\}$. For every $W > 0$, $J > 0$, and $\mu \in (-6, 6)$, the exact $3$D $\ell^1$-ball cardinality is $|B_R| = \frac{4}{3} R^3 + 2 R^2 + \frac{8}{3} R + 1$, and
$$
\sup_{\beta > 0} \sup_{R \ge 0} \sup_{V > 6 + \frac{3}{4} J} \mathbb{P}(\mathcal{E}_{R, V}) \cdot \frac{\frac{3}{4} \beta}{1 + 2 \beta J \gamma^{2R+2}} \le \sup_{R \ge 0,\; V > 6 + \frac{3}{4} J} \frac{3}{8 J} \left(\frac{V - \frac{3}{4} J}{6}\right)^{2R+2} \exp\!\left(-\frac{(V + \mu)^2}{2 W^2} |B_R|\right) < \infty.
$$
Here the middle factor is $\beta$ times the lower bound of part (b) (with the harmless term $\frac{J}{(V - 3J/4)(1-\gamma)^2}$ dropped), i.e. the Falk–Bruch bound with the **upper bound** of part (a) on $\langle n_0 \rangle$ inserted for $c_0$, used on one event $\mathcal{E}_{R,V}$ at a time. Thus *this* single-ball estimate yields a contribution to $\beta m_L(\beta)$ that stays bounded as $\beta \to \infty$, so it cannot by itself establish Milestone 1.

*Scope (Revision 2).* Part (c) is a statement about our estimate only. It does **not** show that the Falk–Bruch bound $\frac{3/4}{1 + \beta c_0}$ with the true $c_0(\beta; v, \eta)$ stays bounded after averaging: the true $c_0$ can be strictly smaller than the inserted bound (see negative control `N15`), we prove no lower bound on $c_0$, and we do not control the average over all disorder configurations (rather than one pair $(R, V)$ at a time). Whether bare Falk–Bruch with the true $c_0$ can establish Milestone 1 is left open.

**Proof.**
**(a)** Using $[c^\dagger_{x,s} c_{y,s}, c_{x,s}] = -c_{y,s}$, the exact commutator of $H$ with $c_{x,s}$ is
$$
[H, c_{x,s}] = \sum_{y \sim x} c_{y,s} - (W v_x - \mu) c_{x,s} - \frac{J \eta_x}{2} \sum_{s'} (\mathbf{S}_x \cdot \boldsymbol{\sigma}_{s s'}) c_{x, s'}.
$$
Multiplying on the left by $c^\dagger_{x,s}$, summing over $s \in \{\uparrow, \downarrow\}$, and using $\frac{1}{2} \sum_{s, s'} c^\dagger_{x,s} (\mathbf{S}_x \cdot \boldsymbol{\sigma}_{s s'}) c_{x, s'} = \mathbf{S}_x \cdot \mathbf{s}_x$ gives the exact operator identity
$$
(W v_x - \mu) n_x + J \eta_x \mathbf{S}_x \cdot \mathbf{s}_x + \sum_s c^\dagger_{x,s} [H, c_{x,s}] = \sum_{y \sim x} \sum_s c^\dagger_{x,s} c_{y,s}.
$$
Taking the thermal expectation $\langle \cdot \rangle_{\beta, H}$ for any $x \in B_R$, using $W v_x - \mu \ge V$, the exact operator bound $J \eta_x \mathbf{S}_x \cdot \mathbf{s}_x \ge -\frac{3}{4} J n_x$, Lemma 2.1 on the commutator term, and Cauchy–Schwarz on the right-hand side with $a_x(\beta) := \sqrt{\langle n_x \rangle_{\beta, H}} \in [0, \sqrt{2}]$, we obtain
$$
\bigl(V - \tfrac{3}{4} J\bigr) a_x(\beta)^2 \le a_x(\beta) \sum_{y \sim x} a_y(\beta) + \frac{1}{\beta} \qquad (\forall x \in B_R).
$$
By the elementary quadratic inequality ($u, \alpha, \epsilon \ge 0$ and $u^2 \le \alpha u + \epsilon \implies u \le \alpha + \sqrt{\epsilon}$, proved by contrapositive: if $u = \alpha + d$ with $d > \sqrt{\epsilon}$, then $u^2 - \alpha u = (\alpha + d)d > \epsilon$), we get
$$
a_x(\beta) \le \frac{1}{V - \frac{3}{4} J} \sum_{y \sim x} a_y(\beta) + \delta_\beta, \qquad \delta_\beta := \frac{1}{\sqrt{\beta (V - \frac{3}{4} J)}}.
$$
Set $M_r(\beta) := \max_{\|x\|_1 \le r} a_x(\beta)$ for $0 \le r \le R + 1$. Since every $x \in B_R$ has degree $6$ and all neighbors $y \sim x$ satisfy $\|y\|_1 \le \|x\|_1 + 1$,
$$
M_r(\beta) \le \gamma M_{r+1}(\beta) + \delta_\beta \qquad (0 \le r \le R).
$$
Iterating $R + 1$ times and using $M_{R+1}(\beta) \le \sqrt{2}$ yields
$$
a_0(\beta) = M_0(\beta) \le \gamma^{R+1} \sqrt{2} + \frac{1 - \gamma^{R+1}}{1 - \gamma} \delta_\beta \le \gamma^{R+1} \sqrt{2} + \frac{\delta_\beta}{1 - \gamma}.
$$
Squaring via $(A + B)^2 \le 2A^2 + 2B^2$ gives $\langle n_0 \rangle_{\beta, H} = a_0(\beta)^2 \le 4 \gamma^{2R+2} + \frac{2}{\beta (V - \frac{3}{4} J)(1 - \gamma)^2}$. In any ground state $|0\rangle$, Lemma 2.1 sets $\delta_\beta = 0$, giving directly $a_0 \le \gamma^{R+1} \sqrt{2}$ and $\langle 0 | n_0 | 0 \rangle \le 2 \gamma^{2R+2}$.

**(b)** Combining Theorem 1(c) with part (a) gives
$$
\frac{1}{2} \beta J \langle n_0 \rangle_{\beta, H} \le 2 \beta J \gamma^{2R+2} + \frac{J}{(V - \frac{3}{4} J)(1 - \gamma)^2},
$$
from which the lower bound on $m_L(\beta; v, \eta)$, the free-spin window, and the susceptibility bound follow immediately.

**(c)** For $\mu \in (-6, 6)$ and $V > 6 + \frac{3}{4} J$, we have $V + \mu > 6 + \mu > 0$, so by the standard Gaussian tail bound $\Phi^c(z) \le e^{-z^2/2}$ ($z > 0$),
$$
\mathbb{P}(\mathcal{E}_{R, V}) = \Phi^c\!\left(\frac{V + \mu}{W}\right)^{|B_R|} \le \exp\!\left(-\frac{(V + \mu)^2}{2 W^2} |B_R|\right).
$$
Also $\frac{\frac{3}{4}\beta}{1 + 2\beta J \gamma^{2R+2}} \le \frac{3}{8 J \gamma^{2R+2}}$. The exponent in the upper bound is
$$
\Psi(R, V) := (2R + 2) \ln\!\left(\frac{V - \frac{3}{4} J}{6}\right) - \frac{(V + \mu)^2}{2 W^2} |B_R| \le (2R + 2) \frac{V - 6}{6} - \frac{(V + \mu)^2}{2 W^2} \left(\frac{4}{3} R^3 + 1\right).
$$
Since $V + \mu \ge (V - 6) + (6 + \mu)$ with $6 + \mu > 0$, the negative quadratic term in $V$ and cubic term in $R$ dominate the linear-in-$V$, linear-in-$R$ positive term uniformly on $\{R \ge 0, V > 6 + \frac{3}{4}J\}$, so $\sup_{R, V} \Psi(R, V) < \infty$. $\square$

---

## 4. Theorem 3: Exact Derived RKKY Kernel, Positivity, Bipartite Sign Law, and Rare-Ball Exponential Decay

Let $h(v)$ be the $L^3 \times L^3$ real symmetric single-particle matrix $(h(v)\psi)(x) = -\sum_{y \sim x} \psi(y) + (W v_x - \mu)\psi(x)$, with real orthonormal eigenbasis $\{(\varepsilon_\alpha, \psi_\alpha)\}_{\alpha=1}^{L^3}$. Let $f_\beta(\varepsilon) = (1 + e^{\beta \varepsilon})^{-1}$ be the Fermi function, and let $G(x, y; i\omega_n) := \bigl((h(v) - i\omega_n I)^{-1}\bigr)_{xy}$ at fermionic Matsubara frequencies $\omega_n = (2n + 1)\pi/\beta$ ($n \in \mathbb{Z}$).

### Theorem 3 (Exact Derived RKKY Susceptibility Kernel and Its Structural Bounds)
Let $L \ge 3$, $\beta > 0$, and let $(v, \eta)$ be any realization.

**(a) Second-order RKKY kernel and positive semidefiniteness.** Formally expanding the grand-canonical free energy of $H$ to second order in $J$ at a fixed (static, classical) impurity spin configuration gives $F^{(2)} = -\frac{\beta}{2} J^2 \sum_{x, y} \eta_x \eta_y \sum_{a, b} S_x^a S_y^b (s_x^a, s_y^b)_{\beta, H_0(v)}$ and, by $SU(2)$ invariance of $H_0(v)$, $(s_x^a, s_y^b) = \delta_{ab} (s_x^z, s_y^z)$; this yields the RKKY effective exchange (a formal perturbative identification; the statements about $\chi$ below are rigorous)
$$
H_{\mathrm{RKKY}}^{\mathrm{eff}} = -\frac{J^2}{2} \sum_{x \ne y} \eta_x \eta_y \, \chi_{xy}(\beta; v) \, \mathbf{S}_x \cdot \mathbf{S}_y,
$$
where the static conduction-electron spin susceptibility kernel is
$$
\chi_{xy}(\beta; v) := \beta\, (s_x^z, s_y^z)_{\beta, H_0(v)} = \frac{1}{2} \sum_{\alpha, \gamma} \frac{f_\beta(\varepsilon_\alpha) - f_\beta(\varepsilon_\gamma)}{\varepsilon_\gamma - \varepsilon_\alpha} \psi_\alpha(x) \psi_\gamma(x) \psi_\alpha(y) \psi_\gamma(y) = \frac{X_{xy}}{2}, \qquad X_{xy} := -\frac{1}{\beta} \sum_{n \in \mathbb{Z}} G(x, y; i\omega_n)^2,
$$
with the $\varepsilon_\alpha = \varepsilon_\gamma$ quotient interpreted as $-f_\beta'(\varepsilon_\alpha) = \frac{\beta}{4 \cosh^2(\beta \varepsilon_\alpha / 2)}$. Equivalently $(s_x^z, s_y^z)_{\beta, H_0(v)} = -\frac{1}{2\beta^2} \sum_{n} G(x, y; i\omega_n)^2$ and $2 (s_x^z, s_y^z)_{\beta, H_0(v)} = X_{xy}/\beta$ (Revision 2: the previous text set $2(s_x^z, s_y^z)$, $X_{xy}$ and $X_{xy}/2$ equal; only $\chi_{xy} = \beta (s_x^z, s_y^z) = X_{xy}/2$ is used now, which matches the prefactor $-\frac{J^2}{2}$ and the $C_6$, $C_3$ values of Theorem 5). We write $\chi_{xy}(\infty; v) := \lim_{\beta \to \infty} \chi_{xy}(\beta; v)$ when $0 \notin \mathrm{spec}(h(v))$; it equals $\sum_{\varepsilon_\alpha < 0 < \varepsilon_\gamma} \frac{\psi_\alpha(x) \psi_\gamma(x) \psi_\alpha(y) \psi_\gamma(y)}{\varepsilon_\gamma - \varepsilon_\alpha}$. For every $v \in \mathbb{R}^{\Lambda_L}$ and every $\beta > 0$, the matrix $(\chi_{xy}(\beta; v))_{x,y \in \Lambda_L}$ is real symmetric and positive semidefinite, and satisfies $|\chi_{xy}(\beta; v)|^2 \le \chi_{xx}(\beta; v) \chi_{yy}(\beta; v)$.

**(b) Exact bipartite unfrustrated sign law at $W = 0, \mu = 0$ ($L$ even).** When $L$ is even, $W = 0$, and $\mu = 0$, the lattice $\Lambda_L$ is bipartite with sublattice parity $(-1)^{|x|}$ ($|x| = x_1 + x_2 + x_3 \pmod 2$). For every $\omega \in \mathbb{R} \setminus \{0\}$ and all $x, y \in \Lambda_L$,
$$
G(x, y; -i\omega) = -(-1)^{|x| - |y|} G(x, y; i\omega),
$$
so $G(x, y; i\omega)$ is purely imaginary when $(-1)^{|x|-|y|} = +1$ and purely real when $(-1)^{|x|-|y|} = -1$. Consequently, for all $x, y \in \Lambda_L$ and all $\beta > 0$,
$$
(-1)^{|x| - |y|} \chi_{xy}(\beta; 0) \ge 0.
$$
Thus the derived RKKY interaction $K_{xy} = -J^2 \chi_{xy}(\beta; 0)$ is ferromagnetic on the same sublattice and antiferromagnetic on opposite sublattices (strictly unfrustrated bipartite). Moreover, if $0 \notin \mathrm{spec}(h(0))$, then the $T = 0$ kernel satisfies the exact zero-mode conservation law $\sum_{y \in \Lambda_L} \chi_{xy}(\infty; 0) = 0$.

**(c) Exact Combes–Thomas exponential suppression out of a rare ball.** Suppose $R \in \{0, 1, \dots, \lfloor (L-1)/2 \rfloor\}$ and $W v_x - \mu \ge V > 6$ for all $x \in B_R$, and let $\partial^+ B_R := \{x \in \Lambda_L : \|x\|_1 = R + 1\}$ (with $|\partial^+ B_R| = 4(R+1)^2 + 2$). Then for every $y \notin B_R$ and every $\omega \in \mathbb{R}$,
$$
|G(0, y; i\omega)| \le \left(\frac{6}{\sqrt{V^2 + \omega^2}}\right)^{R+1} \max_{x \in \partial^+ B_R} |G(x, y; i\omega)|,
$$
and the total derived RKKY weight between site $0$ and all sites outside $B_R$ satisfies
$$
\sum_{y \notin B_R} |\chi_{0y}(\beta; v)| \le \frac{1}{2} \left(\frac{6}{V}\right)^{2R+2} \sum_{x \in \partial^+ B_R} \left\langle x \left| \frac{\tanh(\beta |h(v)| / 2)}{2 |h(v)|} \right| x \right\rangle \le \frac{\beta}{8} \bigl(4(R+1)^2 + 2\bigr) \left(\frac{6}{V}\right)^{2R+2}.
$$

**Proof.**
**(a)** By Wick's theorem for the quadratic, spin-diagonal Hamiltonian $H_0(v)$ (and $\langle s_x^z \rangle_{\beta, H_0(v)} = 0$), each spin species contributes $\int_0^\beta \langle n_{x\sigma}(\tau); n_{y\sigma} \rangle \, d\tau = X_{xy}$, so $\int_0^\beta \langle s_x^z(\tau) s_y^z \rangle_{\beta, H_0(v)} \, d\tau = \frac{1}{4} \cdot 2 X_{xy} = \frac{X_{xy}}{2}$ and hence $(s_x^z, s_y^z)_{\beta, H_0(v)} = \frac{1}{\beta} \int_0^\beta \langle s_x^z(\tau) s_y^z \rangle \, d\tau = \frac{X_{xy}}{2\beta} = -\frac{1}{2\beta^2} \sum_{n \in \mathbb{Z}} G(x, y; i\omega_n)^2$. The partial-fraction identity $-\frac{1}{\beta} \sum_n \frac{1}{(i\omega_n - \varepsilon_\alpha)(i\omega_n - \varepsilon_\gamma)} = \frac{f_\beta(\varepsilon_\alpha) - f_\beta(\varepsilon_\gamma)}{\varepsilon_\gamma - \varepsilon_\alpha}$ gives $X_{xy} = \sum_{\alpha, \gamma} \frac{f_\beta(\varepsilon_\alpha) - f_\beta(\varepsilon_\gamma)}{\varepsilon_\gamma - \varepsilon_\alpha} \psi_\alpha(x) \psi_\gamma(x) \psi_\alpha(y) \psi_\gamma(y)$, and therefore $\chi_{xy} = \beta (s_x^z, s_y^z) = X_{xy}/2$ equals the spectral sum with prefactor $\frac{1}{2}$. This bookkeeping is checked exactly in many-body Fock space (`P15`, `P16`; the superseded identities are rejected by `N13`, `N14`). Since $(\cdot, \cdot)_{\beta, H_0(v)}$ is a real symmetric positive semidefinite inner product on Hermitian operators, $\chi_{xy}(\beta; v) = \beta (s_x^z, s_y^z)_{\beta, H_0(v)}$ is a real symmetric Gram matrix, hence positive semidefinite and obeying Cauchy–Schwarz.

**(b)** Let $D$ be the diagonal unitary $(D\psi)(x) = (-1)^{|x|} \psi(x)$. Since $h(0)$ has only nearest-neighbor hoppings and $\mu = 0$, $D h(0) D = -h(0)$. Therefore
$$
D (h(0) - i\omega I)^{-1} D = (-h(0) - i\omega I)^{-1} = -(h(0) + i\omega I)^{-1}.
$$
Taking $(x, y)$ matrix elements gives $(-1)^{|x| - |y|} G(x, y; i\omega) = -G(x, y; -i\omega) = -\overline{G(x, y; i\omega)}$ (since $h(0)$ is real symmetric). Thus $(-1)^{|x|-|y|} = +1 \implies G(x, y; i\omega) \in i\mathbb{R} \implies -G(x, y; i\omega)^2 \ge 0$, while $(-1)^{|x|-|y|} = -1 \implies G(x, y; i\omega) \in \mathbb{R} \implies -G(x, y; i\omega)^2 \le 0$. Summing over $n \in \mathbb{Z}$ yields $(-1)^{|x|-|y|} \chi_{xy}(\beta; 0) \ge 0$. At $T = 0$ with $0 \notin \mathrm{spec}(h(0))$, $\sum_y \psi_\alpha(y) \psi_\gamma(y) = \delta_{\alpha\gamma}$ vanishes whenever $\varepsilon_\alpha < 0 < \varepsilon_\gamma$, so $\sum_y \chi_{xy}(\infty; 0) = 0$.

**(c)** Fix $y \notin B_R$ and $\omega \in \mathbb{R}$, and set $u_x := G(x, y; i\omega)$. Since $y \notin B_R$, $((h(v) - i\omega I) u)_x = \delta_{xy} = 0$ for every $x \in B_R$, i.e.
$$
(W v_x - \mu - i\omega) u_x = \sum_{x' \sim x} u_{x'} \qquad (\forall x \in B_R).
$$
Taking moduli and using $W v_x - \mu \ge V > 6$ yields $\sqrt{V^2 + \omega^2} |u_x| \le \sum_{x' \sim x} |u_{x'}|$. Letting $U_r := \max_{\|x\|_1 \le r} |u_x|$ for $0 \le r \le R + 1$, we have $U_r \le \frac{6}{\sqrt{V^2 + \omega^2}} U_{r+1}$, and iterating $R + 1$ times gives the claimed bound on $|G(0, y; i\omega)|$. Squaring and summing over $y \notin B_R$ and $\omega_n$ yields
$$
\sum_{y \notin B_R} |\chi_{0y}(\beta; v)| \le \frac{1}{2\beta} \sum_{n \in \mathbb{Z}} \sum_{y \notin B_R} |G(0, y; i\omega_n)|^2 \le \frac{1}{2} \left(\frac{6}{V}\right)^{2R+2} \sum_{x \in \partial^+ B_R} \frac{1}{\beta} \sum_{n \in \mathbb{Z}} \sum_{y \in \Lambda_L} |G(x, y; i\omega_n)|^2.
$$
Since $\sum_{y \in \Lambda_L} |G(x, y; i\omega_n)|^2 = \bigl((h(v)^2 + \omega_n^2 I)^{-1}\bigr)_{xx}$ and $\frac{1}{\beta} \sum_{n \in \mathbb{Z}} \frac{1}{\varepsilon^2 + \omega_n^2} = \frac{\tanh(\beta |\varepsilon|/2)}{2|\varepsilon|} \le \frac{\beta}{4}$, the claimed total-RKKY bound follows. (Revision 2: with the corrected normalization $\chi = X/2$ the constant is $\frac{\beta}{8}$; the previously stated $\frac{\beta}{4}$ remains true a fortiori.) $\square$

---

## 5. Theorem 4: Exact $SU(2)$ Multiplet Moment Formula and Bipartite Sublattice-Imbalance Scaling

### Theorem 4 (Ground-State Multiplet Static Moment and Sublattice-Imbalance Vanishing)
**(a) Exact $SU(2)$ Wigner–Eckart formula.** Suppose for a finite realization $(v, \eta)$ with $\eta_0 = 1$, the ground-state eigenspace $P_0$ of $H$ is an irreducible $SU(2)$ multiplet of total spin $S \in \frac{1}{2}\mathbb{Z}_{\ge 0}$ (multiplicity $2S + 1$). Then:
- If $S = 0$ (unique singlet), $m_L(\infty; v, \eta) = 0$.
- If $S > 0$, letting $\alpha_0 := \frac{\langle S, S | S_0^z | S, S \rangle}{S}$,
$$
m_L(\infty; v, \eta) = \alpha_0^2 \, S(S + 1).
$$
In particular, for a symmetric $N$-spin ferromagnetic multiplet ($S = N/2$, $\alpha_0 = 1/N$),
$$
m_N(\infty) = \frac{1}{4} + \frac{1}{2N} \qquad \left(N=1:\;\tfrac{3}{4},\quad N=2:\;\tfrac{1}{2},\quad N=3:\;\tfrac{5}{12},\quad \lim_{N\to\infty} m_N(\infty) = \tfrac{1}{4}\right).
$$

**(b) Exact bipartite sublattice-imbalance variance under $\mathrm{Bernoulli}(c)$ dilution.** Let $L$ be even ($M := |\Lambda_L| = L^3 = 2k$), partitioned into sublattices $A, B$ with $0 \in A$ and $|A| = |B| = k$. Let $N_A = \sum_{x \in A} \eta_x$ and $N_B = \sum_{x \in B} \eta_x$. Conditioned on $\eta_0 = 1$,
$$
\mathbb{E}\bigl[N_A - N_B \;\big|\; \eta_0 = 1\bigr] = 1 - c, \qquad \mathbb{E}\bigl[(N_A - N_B)^2 \;\big|\; \eta_0 = 1\bigr] = (1 - c)\bigl(1 + (L^3 - 2) c\bigr).
$$
In particular, at $W = 0, \mu = 0$ where Shen's reflection-positivity theorem (1996) gives ground-state total spin $S = \frac{1}{2}|N_A - N_B|$: at $c = 1$ ($N_A = N_B$), $S = 0$ and $m_L(\infty; 0, \mathbf{1}) = 0$; while for $0 < c < 1$, the RMS ground-state spin per impurity scales as
$$
\frac{\sqrt{\mathbb{E}[S^2 \mid \eta_0 = 1]}}{\mathbb{E}[N_{\mathrm{imp}} \mid \eta_0 = 1]} = \frac{\sqrt{(1 - c)(1 + (L^3 - 2)c)}}{2\bigl(1 + (L^3 - 1)c\bigr)} \sim \frac{\sqrt{1 - c}}{2 \sqrt{c} \, L^{3/2}} \xrightarrow{L \to \infty} 0.
$$

**Proof.**
**(a)** By the Wigner–Eckart theorem for the vector operator $\mathbf{S}_0$ restricted to an irreducible spin-$S$ multiplet $P_0$, $P_0 \mathbf{S}_0 P_0 = 0$ when $S = 0$, and $P_0 \mathbf{S}_0 P_0 = \alpha_0 P_0 \mathbf{S}_{\mathrm{tot}} P_0$ when $S > 0$, where evaluating the $\langle S, S | \cdot | S, S \rangle$ matrix element fixes $\alpha_0 = \langle S, S | S_0^z | S, S \rangle / S$. By Theorem 1(a),
$$
m_L(\infty; v, \eta) = \frac{1}{2S + 1} \mathrm{Tr}\!\left(\alpha_0^2 P_0 \mathbf{S}_{\mathrm{tot}}^2 P_0\right) = \alpha_0^2 \, S(S + 1).
$$
For $N$ symmetrically coupled spin-$1/2$'s in the maximal spin sector $S = N/2$, $\langle N/2, N/2 | S_0^z | N/2, N/2 \rangle = \frac{1}{2}$, so $\alpha_0 = 1/N$ and $m_N(\infty) = \frac{1}{N^2} \frac{N}{2}\bigl(\frac{N}{2} + 1\bigr) = \frac{1}{4} + \frac{1}{2N}$.

**(b)** Conditioned on $\eta_0 = 1$, $N_A - 1 \sim \mathrm{Binomial}(k - 1, c)$ and $N_B \sim \mathrm{Binomial}(k, c)$ are independent. Therefore
$$
\mathbb{E}[N_A - N_B \mid \eta_0 = 1] = 1 + (k - 1)c - kc = 1 - c,
$$
$$
\mathrm{Var}(N_A - N_B \mid \eta_0 = 1) = (k - 1)c(1 - c) + kc(1 - c) = (2k - 1)c(1 - c) = (L^3 - 1)c(1 - c),
$$
and hence
$$
\mathbb{E}[(N_A - N_B)^2 \mid \eta_0 = 1] = (1 - c)^2 + (L^3 - 1)c(1 - c) = (1 - c)\bigl(1 + (L^3 - 2)c\bigr).
$$
Dividing $\frac{1}{2}\sqrt{\mathbb{E}[(N_A - N_B)^2 \mid \eta_0 = 1]}$ by $\mathbb{E}[N_{\mathrm{imp}} \mid \eta_0 = 1] = 1 + (L^3 - 1)c$ gives the stated $O(L^{-3/2})$ decay. $\square$

---

## 6. Theorem 5: Exact Rational Finite-Cluster Realizations and Sharpness Controls

### Theorem 5 (Exact Rational Realizations of the Kondo–RKKY Dichotomy and Sharpness)
All quantities below are exact rational numbers verified independently by `verify_certificate.py`:

**(a) $2$-spin Kondo singlet sharpness.** For $H_{\mathrm{2s}} = J \mathbf{S}_0 \cdot \mathbf{s}_0$ ($J > 0$), $c_0(\infty) = \frac{1}{2} J$, $m(\infty) = 0$, and $\lim_{\beta \to \infty} \beta m(\beta) = \frac{3}{2J} = \frac{3}{4 c_0(\infty)}$, attaining exact asymptotic equality in Theorem 1(c).

**(b) Exact derived RKKY kernel on the $6$-site bipartite ring $C_6$ at $\mu = 0, W = 0$.** The adjacency Hamiltonian $h = -A$ on $C_6$ has integer spectrum $\{-2, -1, -1, +1, +1, +2\}$ (so $0 \notin \mathrm{spec}(h)$) and rational spectral projections $P_e = \prod_{e' \ne e} \frac{h - e' I}{e - e'}$. The exact $T = 0$ RKKY kernel $\chi_{0,x}(\infty; 0) = \lim_{\beta \to \infty} \beta (s_0^z, s_x^z)_{\beta, H_0(0)}$ (normalization $\chi = X/2$ of Theorem 3(a)) is
$$
\bigl(\chi_{0,0}, \chi_{0,1}, \chi_{0,2}, \chi_{0,3}, \chi_{0,4}, \chi_{0,5}\bigr) = \frac{1}{432}\bigl(43,\; -17,\; +1,\; -11,\; +1,\; -17\bigr),
$$
satisfying $(-1)^x \chi_{0,x}(\infty; 0) > 0$ for all $x$, $\sum_{x=0}^5 \chi_{0,x}(\infty; 0) = 0$, and positive semidefinite spectrum $\bigl\{0, \frac{1}{12}, \frac{1}{12}, \frac{1}{9}, \frac{1}{9}, \frac{5}{24}\bigr\}$.

**(c) Exact two-impurity RKKY dichotomy on $C_6$ ($\mu = 0, W = 0$).** Under the derived RKKY Hamiltonian $H_{\mathrm{RKKY}}^{\mathrm{eff}} = -J^2 \chi_{0,y}(\infty; 0) \mathbf{S}_0 \cdot \mathbf{S}_y$:
- Placing the second impurity at $y = 1$ (opposite sublattice) gives antiferromagnetic exchange $K_1 = \frac{17}{432} J^2 > 0$, a unique singlet ground state ($S = 0$), and $m(\infty) = 0$.
- Placing the second impurity at $y = 2$ (same sublattice) gives ferromagnetic exchange $K_2 = -\frac{1}{432} J^2 < 0$, a triplet ground state ($S = 1$), and $m(\infty) = \frac{1}{2}$.

**(d) Sharpness of $\mu = 0$ and bipartiteness in Theorem 3(b).** Shifting $\mu$ to $\mu = \frac{3}{2}$ on $C_6$ (filling levels $\{-2, -1, +1\}$ and leaving $\{+2\}$ empty) flips $\chi_{0,2}(\infty; 0)$ from $+\frac{1}{432}$ to $-\frac{13}{432} < 0$, breaking the bipartite sign law and introducing geometric frustration. On the non-bipartite $3$-site triangle $C_3$ at $\mu = 0$, $\chi_{0,0} = \frac{2}{27}$ and $\chi_{0,1} = \chi_{0,2} = -\frac{1}{27} < 0$, so all pairs are antiferromagnetically frustrated.

**Proof.** Direct evaluation of the rational spectral projections $P_e$ on $C_6$ and $C_3$ via Theorem 3(a,b) and Theorem 4(a); every matrix identity, eigenvalue, and inequality is machine-checked in exact `fractions.Fraction` arithmetic in `verify_certificate.py` (`P01`–`P14` and `N01`–`N12`). $\square$

---

## 7. What Remains Open for PC-90878

Our five theorems indicate where the present estimates stop short of Milestone 1, Milestone 2, and the full Task:
- **Gap to Milestone 1 ($\lim_{\beta\to\infty}\liminf_{L\to\infty} \beta m_L(\beta) = \infty$):** Theorem 2(c) shows that *our* single-ball estimate (Falk–Bruch with the upper bound of Theorem 2(a) on $\langle n_0 \rangle$ inserted, one high-potential ball $B_R$ at a time) yields only single-exponential-in-$R$ susceptibility $\sim \gamma^{-(2R+2)}$, which is beaten by the Gaussian probability $\exp(-c |B_R|) \sim \exp(-c' R^3)$. This is a limitation of the estimate, not of Falk–Bruch itself: whether Falk–Bruch with the true $c_0$, averaged over the disorder, can establish Milestone 1 remains open (it would need, e.g., a lower bound on $c_0$ in the opposite direction to show failure, or a sharper upper bound on $c_0$ to show success). Proving Milestone 1 along our route requires either (i) a rigorous **double-exponential** free-spin window $\beta_{\mathrm{free}}(R) \ge \exp(c_0 \gamma^{-(2R+2)} / J)$ in the presence of arbitrarily many external impurities $\eta_y$ (controlling external RKKY couplings of order $J^2 \gamma^{2R+2}$ from Theorem 3(c)), or (ii) a single-site non-perturbative bound $\chi_{\mathrm{loc}}(v_0) \gtrsim \exp(c_1 W^2 v_0^2 / J)$ for $J < 2 c_1 W^2$.
- **Gap to the full Task ($M > 0$ vs. $M = 0$) and Milestone 2:** Proving $M > 0$ requires controlling collective freezing (spin-glass or magnetic order) of dilute random-sign RKKY-coupled quantum spin-$1/2$'s mediated by a $3$D gapless disordered metal at $T = 0$; proving $M = 0$ requires ruling out freezing at all energy scales and controlling complete Kondo or random-singlet screening in $3$D. Both remain major open problems in quantum many-body mathematical physics.
