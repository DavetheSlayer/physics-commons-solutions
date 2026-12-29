# Spectral, Diamagnetic and Nishimori-Gauge Constraints on the 2D Random-Gaussian-Josephson Quantum Rotor Model (`PC-90860`), with a Truncated Three-Site Toy Ring

## 0. Scope and Honest Summary

We study the exact two-dimensional random-Gaussian-Josephson quantum rotor Hamiltonian of Physics Commons problem **`PC-90860`** (Issue `#7200`):

$$H = \frac{1}{2}\sum_{x\in\Lambda_L} n_x^2 - \sum_{\langle x,y\rangle} J_{xy}\cos(\theta_x - \theta_y), \qquad \Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2, \quad L \ge 3,$$

acting on $\mathcal{H}_L = L^2([0,2\pi)^{\Lambda_L})$ with periodic wave functions, $n_x = -i\,\partial/\partial\theta_x$, and i.i.d. couplings $J_{xy} \sim \mathcal{N}(J_0, \Delta^2)$ for $(J_0, \Delta) \in (0,\infty)^2$.

**Honest status (revised 2026-12-28, Revisions 2 and 3):** We do **not** settle the full open Task of `PC-90860` (proving or disproving that the set of metallic points in $(0,\infty)^2$ has nonempty interior). We prove five theorems and a conditional reduction corollary. They do **not** all concern the exact `PC-90860` Hamiltonian; the model each result covers is:

| Result | Model covered |
| --- | --- |
| Theorem 1 | Every realization $J \in \mathbb{R}^{E(\Lambda_L)}$ of the exact finite-volume `PC-90860` Hamiltonian (hence also the disorder average). |
| Theorem 2 | Any finite graph with arbitrary real couplings; in particular the exact `PC-90860` model. |
| Theorem 3 | The exact `PC-90860` model with i.i.d. Gaussian couplings. |
| Theorem 4(1) | The decoupled model $J \equiv 0$ only. |
| Theorem 4(2) | A **bond-diluted** model (subcritical bond percolation with arbitrary couplings on occupied bonds), not the `PC-90860` model. |
| Theorem 5 | A **truncated toy model**: the one-dimensional three-site ring with uniform coupling, projected onto the 7 charge states with $N=0$, $|n_x| \le 1$. Its values do **not** carry over to the actual rotor ring (Remark 5.1). |
| Corollary 6 | The exact `PC-90860` model; a reformulation of the metallic criterion using Theorems 1--3, not a proof of metallicity or of its absence. |

**Theorems 4 and 5 give no result for the full Gaussian `PC-90860` model.** Corollary 6 isolates the remaining gap (controlling the $L\to\infty$, $\eta\downarrow 0$, $T\downarrow 0$ low-frequency current-autocorrelation tail and weak-bond tunneling between rare strong-coupling clusters). The algebraic and finite-size identities used are checked in exact rational arithmetic (`fractions.Fraction`, no floats, no `math` imports) in `verify_certificate.py` (`21/21` positive checks, `19/19` negative controls). Revision 2 and Revision 3 changes are recorded in `REVISIONS.md`.

**Revision 3: no progress on Milestones 1--2, and no parameter point is classified.** No result below shows any parameter point $(J_0,\Delta)$ to be metallic or non-metallic. No result gives a positive lower bound on the Milestone 1 quantity $\liminf_{L}L^{-2}\sum_{x}\mathbb{E}|\langle e^{i(\theta_0-\theta_x)}\rangle_L|^2$ at $J_0=0$, and none decides Milestone 2 (whether $\sigma_-(T)\to\infty$ as $T\downarrow 0$ at $J_0=0$). The earlier description of this work as partial progress toward Milestones 1 and 2 is **withdrawn**. In particular: Theorem 1(4) applies only if $\liminf_L\mathbb{E}[\Upsilon_L]>0$ or $\liminf_L\mathbb{E}[D_L]>0$, and neither is shown at any parameter point; the half-flux periodicity of Theorem 3(2) bounds neither the stiffness nor the conductivity (check `N17`); and Theorem 3(3)--(4) bound only the unsquared correlator $\mathbb{E}\langle e^{i(\theta_0-\theta_x)}\rangle_{L,T}$, which at $J_0=0$ vanishes for $x\ne 0$ by symmetry, so they say nothing about the squared correlator (check `P20`). Theorem 3(3)--(4) are an adaptation of Morita, Ozeki and Nishimori (Remark 3.1).

---

## 1. Exact Setup and Well-Posedness

For each finite $L \ge 3$ and every realization $J \in \mathbb{R}^{E(\Lambda_L)}$ ($|E(\Lambda_L)| = 2L^2$):
- The charging operator $H_0 = \frac{1}{2}\sum_{x\in\Lambda_L} n_x^2$ is self-adjoint on $H^2(\mathbb{T}^{\Lambda_L})$ with compact resolvent and eigenvalues $\frac{1}{2}\sum_x n_x^2$ ($n_x \in \mathbb{Z}$).
- The Josephson coupling $V = \sum_{\langle x,y\rangle} J_{xy}\cos(\theta_x - \theta_y)$ is bounded with $\|V\| \le \sum_e |J_e| < \infty$. Hence $H = H_0 - V$ is self-adjoint on $D(H_0)$, bounded below by $-\sum_e |J_e|$, and has purely discrete spectrum $\{E_a\}_{a\ge 0}$ with orthonormal eigenbasis $\{|a\rangle\}_{a\ge 0}$ and finite partition function $Z_{L,T}(J) = \mathrm{Tr}(e^{-\beta H}) \le e^{\beta\sum_e |J_e|}\bigl(\vartheta_3(e^{-\beta/2})\bigr)^{L^2} < \infty$ for all $\beta = 1/T > 0$.
- The diamagnetic and current operators along $e_1$ are
  $$K = \sum_{x\in\Lambda_L} J_x \cos(\theta_{x+e_1}-\theta_x), \qquad I = \sum_{x\in\Lambda_L} J_x \sin(\theta_{x+e_1}-\theta_x), \qquad J_x := J_{x,x+e_1}.$$
  Both are bounded with $\|K\| \le \sum_x |J_x|$ and $\|I\| \le \sum_x |J_x|$.
- For the Peierls-twisted Hamiltonian $H(A)$ obtained by replacing $\theta_{x+e_1}-\theta_x$ with $\theta_{x+e_1}-\theta_x - A$ on all $e_1$-bonds, direct differentiation gives
  $$\partial_A H(A)\big|_{A=0} = -I, \qquad \partial_A^2 H(A)\big|_{A=0} = K.$$
- Because $H$ and $K$ are real symmetric in the charge basis $|n\rangle = \bigotimes_x |n_x\rangle$ (equivalently invariant under time reversal $\mathcal{T}: \theta \mapsto -\theta$, which maps $n_x \mapsto -n_x$ and conjugates wave functions in the charge basis), whereas $I$ is purely imaginary Hermitian (antisymmetric real matrix times $i$, i.e. $\mathcal{T} I \mathcal{T}^{-1} = -I$), every eigenstate $|a\rangle$ can be chosen real in the charge basis, and consequently
  $$\langle a | I | a \rangle = 0 \qquad \text{for every real eigenstate } |a\rangle,$$
  and $\langle I \rangle_{L,T} = 0$, $\langle N \rangle_{L,T} = 0$ identically for all $J, L, T$.
- Since $|\langle K\rangle_{L,T}| \le \sum_x |J_x|$ and $|\int_0^\infty e^{-\eta t}\langle [I(t),I]\rangle_{L,T}\,dt| \le \frac{2}{\eta}(\sum_x |J_x|)^2$, and $J_{xy} \sim \mathcal{N}(J_0, \Delta^2)$ has finite moments of all orders, the disorder-averaged Kubo conductivity $\sigma_{L,\eta}(T)$ is finite for every $L \ge 3$, $T > 0$, $\eta > 0$.

---

## 2. Theorem 1: Exact Kubo--Lehmann--Matsubara Spectral Decomposition, $f$-Sum Rule, and Universal Sandwich

**Theorem 1.** *Let $L \ge 3$, $J \in \mathbb{R}^{E(\Lambda_L)}$, $T = 1/\beta > 0$, and $\eta > 0$. Define the realization-wise Kubo conductivity*
$$\sigma_{L,\eta}(J,T) := \frac{1}{\eta L^2}\left[\langle K\rangle_{L,T} - i\int_0^\infty e^{-\eta t}\langle [I(t), I]\rangle_{L,T}\,dt\right],$$
*the phase stiffness (helicity modulus) $\Upsilon_L(J,T) := L^{-2}\partial_A^2 F_{L,T}(J;A)\big|_{A=0}$ where $F_{L,T}(J;A) = -T\ln\mathrm{Tr}(e^{-\beta H(A)})$, the finite-temperature Drude weight*
$$D_L(J,T) := \frac{1}{L^2}\left(\langle K\rangle_{L,T} - \sum_{E_a \neq E_b} \frac{p_a - p_b}{E_b - E_a}\,|I_{ab}|^2\right), \qquad p_a := \frac{e^{-\beta E_a}}{Z_{L,T}(J)},$$
*and the regular and autocorrelation conductivities*
$$\sigma^{\mathrm{reg}}_{L,\eta}(J,T) := \frac{1}{L^2}\sum_{E_a \neq E_b} \frac{p_a - p_b}{E_b - E_a}\,|I_{ab}|^2\,\frac{\eta}{\eta^2 + (E_b - E_a)^2},$$
$$\sigma^{\mathrm{auto}}_{L,\eta}(J,T) := \frac{D_L(J,T) - \Upsilon_L(J,T)}{\eta} + \sigma^{\mathrm{reg}}_{L,\eta}(J,T).$$
*Then:*
1. *(Exact Lehmann and Stiffness--Drude Decomposition)*
   $$\sigma_{L,\eta}(J,T) = \frac{\Upsilon_L(J,T)}{\eta} + \sigma^{\mathrm{auto}}_{L,\eta}(J,T) = \frac{D_L(J,T)}{\eta} + \sigma^{\mathrm{reg}}_{L,\eta}(J,T),$$
   *where*
   $$D_L(J,T) - \Upsilon_L(J,T) = \frac{\beta}{L^2}\sum_{\substack{a \neq b \\ E_a = E_b}} p_a |I_{ab}|^2 \ge 0, \qquad \sigma^{\mathrm{reg}}_{L,\eta}(J,T) \ge 0, \qquad \sigma^{\mathrm{auto}}_{L,\eta}(J,T) \ge 0.$$
   *In particular, $D_L(J,T) = \Upsilon_L(J,T)$ whenever every energy level with nonzero off-diagonal current coupling is non-degenerate.*
2. *(Exact $f$-Sum Rule, Universal Sandwich, and Monotonicity)* *With the regular optical spectral measure $\operatorname{Re}\sigma^{\mathrm{reg}}_L(J,T;\omega) = \frac{\pi}{2 L^2}\sum_{E_a \neq E_b}\frac{p_a - p_b}{E_b - E_a}|I_{ab}|^2\delta(\omega - |E_b - E_a|)$ on $(0,\infty)$,*
   $$\frac{2}{\pi}\int_{0^+}^\infty \operatorname{Re}\sigma^{\mathrm{reg}}_L(J,T;\omega)\,d\omega + D_L(J,T) = \frac{\langle K\rangle_{L,T}}{L^2},$$
   *and for every $\eta > 0$,*
   $$\frac{\Upsilon_L(J,T)}{\eta} \le \frac{D_L(J,T)}{\eta} \le \sigma_{L,\eta}(J,T) \le \frac{\langle K\rangle_{L,T}}{\eta L^2}.$$
   *Moreover, $\eta \mapsto \eta\,\sigma_{L,\eta}(J,T)$ is monotonically non-decreasing on $(0,\infty)$ (strictly increasing unless $[H,I]=0$), with $\lim_{\eta\downarrow 0}\eta\,\sigma_{L,\eta}(J,T) = D_L(J,T)$ and $\lim_{\eta\to\infty}\eta\,\sigma_{L,\eta}(J,T) = L^{-2}\langle K\rangle_{L,T}$.*
3. *(Exact Matsubara--Kubo Identity Without Analytic Continuation)* *For every positive Matsubara frequency $\omega_k = 2\pi k T$ ($k \in \mathbb{Z}_{\ge 1}$),*
   $$\sigma_{L,\omega_k}(J,T) = \frac{1}{\omega_k}\left(\frac{\langle K\rangle_{L,T}}{L^2} - \frac{1}{L^2}\int_0^\beta e^{i\omega_k\tau}\langle I(-i\tau) I\rangle_{L,T}\,d\tau\right).$$
4. *(Superconducting Divergence Criterion)* *After disorder averaging $\sigma_{L,\eta}(T) = \mathbb{E}[\sigma_{L,\eta}(J,T)]$, if $\liminf_{L\to\infty}\mathbb{E}[\Upsilon_L(J,T)] > 0$ or $\liminf_{L\to\infty}\mathbb{E}[D_L(J,T)] > 0$ at some $T > 0$, then $\sigma_-(T) = +\infty$.* *(Revision 3: neither hypothesis is shown at any parameter point, so this criterion does not decide Milestone 2; in the truncated toy ring of Theorem 5, $D = \Upsilon = -100/31 < 0$ at $J=-10/9$, check `N18`.)*

### Proof of Theorem 1
Expanding $\langle [I(t), I]\rangle_{L,T} = \sum_{a,b} (p_a - p_b)|I_{ab}|^2 e^{i(E_a - E_b)t}$ (absolutely convergent since $e^{-\beta H}$ is trace-class and $I$ is bounded) and integrating against $-i e^{-\eta t}$ over $t \in [0,\infty)$ gives
$$-i\int_0^\infty e^{-\eta t}\langle [I(t),I]\rangle_{L,T}\,dt = -i\sum_{a,b}\frac{p_a - p_b}{\eta - i(E_a - E_b)}|I_{ab}|^2 = -\sum_{E_a \neq E_b}\frac{p_a - p_b}{E_b - E_a}\,|I_{ab}|^2\,\frac{(E_b - E_a)^2}{\eta^2 + (E_b - E_a)^2},$$
because $-i/(\eta - i\omega) = (\omega - i\eta)/(\eta^2+\omega^2)$ with $\omega = E_a - E_b = -(E_b - E_a)$, so the real part of each term is $-(p_a-p_b)(E_b-E_a)|I_{ab}|^2/(\eta^2+(E_b-E_a)^2)$; the imaginary part $-i\eta (p_a - p_b)|I_{ab}|^2/(\eta^2 + (E_b - E_a)^2)$ is odd under $a \leftrightarrow b$ and cancels identically, while $E_a = E_b$ contributes $0$ since $p_a - p_b = 0$. (Revision 2: the overall minus sign on the right-hand side was missing in the first version; the next display, and hence Theorem 1, already used the correct sign. Check `P16`, negative control `N15`.)

Using the elementary algebraic identity
$$\frac{(E_b - E_a)^2}{\eta^2 + (E_b - E_a)^2} = 1 - \frac{\eta^2}{\eta^2 + (E_b - E_a)^2}$$
yields
$$\langle K\rangle_{L,T} - i\int_0^\infty e^{-\eta t}\langle [I(t),I]\rangle_{L,T}\,dt = L^2 D_L(J,T) + \eta L^2 \sigma^{\mathrm{reg}}_{L,\eta}(J,T).$$
Dividing by $\eta L^2$ gives $\sigma_{L,\eta}(J,T) = D_L(J,T)/\eta + \sigma^{\mathrm{reg}}_{L,\eta}(J,T)$.

For the phase stiffness, Duhamel's formula for $F_{L,T}(J;A) = -T\ln\mathrm{Tr}(e^{-\beta H(A)})$ gives $\partial_A F\big|_{A=0} = -\langle I\rangle_{L,T} = 0$ and
$$L^2 \Upsilon_L(J,T) = \partial_A^2 F_{L,T}(J;A)\big|_{A=0} = \langle K\rangle_{L,T} - \int_0^\beta \langle I(-i\tau) I\rangle_{L,T}\,d\tau.$$
Evaluating the imaginary-time integral in the real eigenbasis (where $I_{aa} = 0$ by time reversal):
$$\int_0^\beta \langle I(-i\tau) I\rangle_{L,T}\,d\tau = \sum_{a,b} p_a |I_{ab}|^2 \int_0^\beta e^{\tau(E_a - E_b)}\,d\tau = \beta\sum_{\substack{a\neq b \\ E_a = E_b}} p_a |I_{ab}|^2 + \sum_{E_a \neq E_b}\frac{p_a - p_b}{E_b - E_a}|I_{ab}|^2.$$
Comparing with $L^2 D_L(J,T)$ gives $D_L(J,T) - \Upsilon_L(J,T) = \frac{\beta}{L^2}\sum_{a\neq b, E_a=E_b} p_a |I_{ab}|^2 \ge 0$ and $\sigma_{L,\eta} = \Upsilon_L/\eta + \sigma^{\mathrm{auto}}_{L,\eta}$. Since $(p_a - p_b)/(E_b - E_a) > 0$ whenever $E_a \neq E_b$, every term in $\sigma^{\mathrm{reg}}_{L,\eta}$ is non-negative, proving (1).

For (2), integrating $\operatorname{Re}\sigma^{\mathrm{reg}}_L(J,T;\omega)$ over $(0,\infty)$ (noting each unordered pair $\{a,b\}$ with $E_a \neq E_b$ appears twice in $\sum_{E_a\neq E_b}$) gives $\frac{2}{\pi}\int_{0^+}^\infty \operatorname{Re}\sigma^{\mathrm{reg}}_L\,d\omega = L^{-2}\sum_{E_a\neq E_b}\frac{p_a-p_b}{E_b-E_a}|I_{ab}|^2 = L^{-2}\langle K\rangle_{L,T} - D_L(J,T)$. Because $0 \le \frac{(E_b-E_a)^2}{\eta^2+(E_b-E_a)^2} \le 1$ is strictly decreasing in $\eta > 0$, $\eta\,\sigma_{L,\eta}(J,T)$ is monotonically increasing in $\eta$ from $D_L(J,T)$ to $L^{-2}\langle K\rangle_{L,T}$, yielding the universal sandwich $\Upsilon_L/\eta \le D_L/\eta \le \sigma_{L,\eta} \le \langle K\rangle/(\eta L^2)$.

For (3), when $\omega_k = 2\pi k T$ ($k \in \mathbb{Z}_{\ge 1}$), $e^{i\omega_k \beta} = 1$, so for $E_a = E_b$ we have $\int_0^\beta e^{i\omega_k\tau}\,d\tau = 0$, while for $E_a \neq E_b$:
$$\int_0^\beta e^{\tau(E_a - E_b + i\omega_k)}\,d\tau = \frac{e^{\beta(E_a - E_b)} - 1}{E_a - E_b + i\omega_k}.$$
Multiplying by $p_a |I_{ab}|^2$ and symmetrizing $a \leftrightarrow b$ yields $\frac{1}{L^2}\int_0^\beta e^{i\omega_k\tau}\langle I(-i\tau)I\rangle_{L,T}\,d\tau = \frac{1}{L^2}\sum_{E_a\neq E_b}\frac{p_a-p_b}{E_b-E_a}|I_{ab}|^2\frac{(E_b-E_a)^2}{\omega_k^2+(E_b-E_a)^2}$, which matches the Kubo formula at $\eta = \omega_k$ identically.

Finally, (4) follows immediately from $\sigma_{L,\eta}(T) \ge \mathbb{E}[D_L(J,T)]/\eta \ge \mathbb{E}[\Upsilon_L(J,T)]/\eta$: taking $\liminf_{L\to\infty}$ and then $\liminf_{\eta\downarrow 0}$ forces $\sigma_-(T) = +\infty$ whenever $\liminf_{L\to\infty}\mathbb{E}[D_L(J,T)] > 0$ (or $\liminf_{L\to\infty}\mathbb{E}[\Upsilon_L(J,T)] > 0$). $\square$

---

## 3. Theorem 2: Universal Diamagnetic Charge-Gap, Sub-Gaussian Charge-Fluctuation Bound, and Winding-Number Compressibility Identity

**Theorem 2.** *Let $G = (V, E)$ be any finite graph with $|V| = M \ge 1$, let $J \in \mathbb{R}^E$ be any real coupling vector (arbitrary signs, frustration, and magnitude), and let $H_G = \frac{1}{2}\sum_{x\in V} n_x^2 - \sum_{\{x,y\}\in E} J_{xy}\cos(\theta_x - \theta_y)$ on $L^2(\mathbb{T}^M)$, with total charge $N = \sum_{x\in V} n_x$. Then:*
1. *(Exact Charge-Sector Ground-State Gap)* *For every integer $q \in \mathbb{Z}$,*
   $$E_0(H_G; N = q) - E_0(H_G; N = 0) \ge \frac{q^2}{2M}.$$
2. *(Global Diamagnetic Partition-Function Bound)* *For every $T = 1/\beta > 0$ and every $\mu \in \mathbb{R}$,*
   $$Z_{G,T}(J;\mu) := \mathrm{Tr}\!\left(e^{-\beta(H_G - \mu N)}\right) \le e^{\frac{\beta M \mu^2}{2}}\,Z_{G,T}(J;0).$$
3. *(Exact Winding-Number Identity and Universal Compressibility Ceiling)* *Let $d\mathbb{P}_{\mathrm{FK}}[\theta]$ denote the strictly positive Feynman--Kac path-integral probability measure on periodic paths $\theta: [0,\beta] \to \mathbb{T}^M$ at $\mu = 0$, and let $W_{\mathrm{tot}} := \sum_{x\in V} w_x \in \mathbb{Z}$ be the total imaginary-time winding number. Then*
   $$\chi_G(J,T) := \frac{1}{TM}\langle N^2\rangle_{G,T} = 1 - \frac{4\pi^2 T}{M}\,\mathbb{E}_{\mathrm{FK}}\!\left[W_{\mathrm{tot}}^2\right] \in [0, 1].$$
   *Consequently, in the exact `PC-90860` model ($G = \Lambda_L$, $M = L^2$), the disorder-averaged compressibility satisfies*
   $$0 \le \chi(T) = 1 - \limsup_{L\to\infty}\frac{4\pi^2 T}{L^2}\,\mathbb{E}\!\left[\mathbb{E}_{\mathrm{FK}}\!\left[W_{\mathrm{tot}}^2\right]\right] \le 1 \qquad \forall\,(J_0,\Delta)\in(0,\infty)^2,\;\forall\,T>0.$$

### Proof of Theorem 2
**(1)** Let $\psi \in H^1(\mathbb{T}^M)$ be any normalized eigenfunction (or test function) in the charge sector $N = q$, so that $\psi(\theta + \alpha\mathbf{1}) = e^{iq\alpha}\psi(\theta)$ for all $\alpha \in \mathbb{R}$. Set $u(\theta) := |\psi(\theta)| \ge 0$. By standard Sobolev theory, $u \in H^1(\mathbb{T}^M)$ with $\|u\|_{L^2} = 1$, and
$$u(\theta + \alpha\mathbf{1}) = |e^{iq\alpha}\psi(\theta)| = u(\theta) \qquad \forall\,\alpha\in\mathbb{R},$$
so $u$ lies in the $N = 0$ charge sector. On the set $\{\psi \neq 0\}$, writing $\nabla\psi = (\nabla u + i u \nabla\chi)\frac{\psi}{u}$ with real phase gradient $\nabla\chi = \operatorname{Im}(\bar\psi \nabla\psi)/u^2$ gives $|\nabla\psi|^2 = |\nabla u|^2 + u^2 |\nabla\chi|^2$ a.e. Differentiating $\psi(\theta + \alpha\mathbf{1}) = e^{iq\alpha}\psi(\theta)$ at $\alpha = 0$ gives $\sum_{x\in V}\partial_{\theta_x}\chi(\theta) = q$ a.e. on $\{\psi \neq 0\}$. By Cauchy--Schwarz,
$$|\nabla\chi(\theta)|^2 = \sum_{x\in V}(\partial_{\theta_x}\chi)^2 \ge \frac{1}{M}\left(\sum_{x\in V}\partial_{\theta_x}\chi\right)^2 = \frac{q^2}{M} \qquad \text{a.e. on } \{\psi\neq 0\}.$$
Since the Josephson potential $W(\theta) = -\sum_{\{x,y\}} J_{xy}\cos(\theta_x-\theta_y)$ is a real multiplication operator in the phase basis, $\int W |\psi|^2 = \int W u^2$, and therefore
$$\langle\psi | H_G | \psi\rangle = \frac{1}{2}\int_{\mathbb{T}^M}|\nabla\psi|^2\,d\theta + \int_{\mathbb{T}^M} W|\psi|^2\,d\theta \ge \langle u | H_G | u\rangle + \frac{q^2}{2M} \ge E_0(H_G; N=0) + \frac{q^2}{2M}.$$
Taking the infimum over normalized $\psi \in \mathcal{H}_q$ proves (1).

**(2) and (3)** Complete the square in the charging energy:
$$H_G - \mu N = \frac{1}{2}\sum_{x\in V}(n_x - \mu)^2 + W(\theta) - \frac{M\mu^2}{2} =: H_G^{(\mu)} - \frac{M\mu^2}{2}.$$
In the phase representation, the free heat kernel of $\frac{1}{2}(-i\partial_\theta - \mu)^2$ on $S^1$ at imaginary-time step $\epsilon = \beta/K$ is given by Poisson summation as
$$K_\mu(\epsilon;\theta,\theta') = \sum_{w\in\mathbb{Z}}\frac{1}{\sqrt{2\pi\epsilon}}\exp\!\left(-\frac{(\theta-\theta'+2\pi w)^2}{2\epsilon}\right)e^{i\mu(\theta-\theta'+2\pi w)}.$$
For every real $\mu \in \mathbb{R}$ and every real potential $W(\theta)$ (regardless of the signs of $J_{xy}$), $e^{-\epsilon W(\theta)} > 0$ and $|K_\mu(\epsilon;\theta,\theta')| \le K_0(\epsilon;\theta,\theta')$. By the Trotter product formula and the triangle inequality, for every $K \ge 1$ and in the $K\to\infty$ limit,
$$\mathrm{Tr}\!\left(e^{-\beta H_G^{(\mu)}}\right) = Z_{G,T}(J;0)\,\mathbb{E}_{\mathrm{FK}}\!\left[e^{2\pi i\mu W_{\mathrm{tot}}}\right] = Z_{G,T}(J;0)\,\mathbb{E}_{\mathrm{FK}}\!\left[\cos(2\pi\mu W_{\mathrm{tot}})\right] \le Z_{G,T}(J;0),$$
where the telescoping sum of $\theta_x^{(t)} - \theta_x^{(t+1)} + 2\pi w_x^{(t)}$ around a periodic path equals $2\pi w_x$, so the total phase is $2\pi\mu W_{\mathrm{tot}}$ with $W_{\mathrm{tot}} = \sum_{x\in V} w_x \in \mathbb{Z}$, and $\mathbb{E}_{\mathrm{FK}}[\sin(2\pi\mu W_{\mathrm{tot}})] = 0$ by $\theta \to -\theta$ symmetry. Multiplying by $e^{\beta M\mu^2/2}$ gives (2).

Finally, differentiating $\ln Z_{G,T}(J;\mu) = \frac{\beta M\mu^2}{2} + \ln Z_{G,T}(J;0) + \ln\mathbb{E}_{\mathrm{FK}}[\cos(2\pi\mu W_{\mathrm{tot}})]$ twice at $\mu = 0$ (using $\langle N\rangle = 0$) gives
$$\beta^2\langle N^2\rangle_{G,T} = \beta M - 4\pi^2\,\mathbb{E}_{\mathrm{FK}}\!\left[W_{\mathrm{tot}}^2\right].$$
Dividing by $\beta M$ (with $T = 1/\beta$) yields $\chi_G(J,T) = 1 - \frac{4\pi^2 T}{M}\mathbb{E}_{\mathrm{FK}}[W_{\mathrm{tot}}^2] \in [0,1]$, proving (3). $\square$

---

## 4. Theorem 3: Gaussian IBP Kinetic Identity, Flux-Periodicity Dichotomy, and Quantum--Classical Nishimori No-Go for Uniform Phase Order (Parts (3)--(4) Adapted from Morita--Ozeki--Nishimori)

**Theorem 3.** *For the exact `PC-90860` model on $\Lambda_L$ ($L \ge 3$) with $J_{xy} \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(J_0,\Delta^2)$, $(J_0,\Delta) \in [0,\infty) \times (0,\infty)$, and $C_e := \cos(\theta_x - \theta_y)$:*
1. *(Exact Stein / Gaussian IBP Identity and Kinetic Bounds)* *For every $L \ge 3$ and $T > 0$,*
   $$\frac{1}{L^2}\mathbb{E}[\langle K\rangle_{L,T}] = J_0\,\mathbb{E}[\langle C_{e_1}\rangle_{L,T}] + \Delta^2\,\mathbb{E}\!\left[\int_0^\beta\bigl(\langle C_{e_1}(-i\tau)C_{e_1}\rangle_{L,T} - \langle C_{e_1}\rangle_{L,T}^2\bigr)\,d\tau\right],$$
   *and unconditionally*
   $$0 \le \frac{1}{L^2}\mathbb{E}[\langle K\rangle_{L,T}] \le \mathbb{E}[|J_e|] \le \sqrt{J_0^2 + \Delta^2}.$$
2. *(Exact Flux-Periodicity Dichotomy)* *The disorder-averaged twisted free energy $\bar{F}_{L,T}(A) := \mathbb{E}[F_{L,T}(J;A)]$ is even and $(2\pi/L)$-periodic for all $(J_0,\Delta)$. On the symmetric line $J_0 = 0$ (the line on which Milestones 1--2 of `PC-90860` are posed; this periodicity gives no bound on the Milestone 1 correlator, the stiffness or the conductivity), $\bar{F}_{L,T}(A)$ acquires exact half-flux $(\pi/L)$-periodicity:*
   $$\bar{F}_{L,T}\!\left(A + \frac{\pi}{L}\right) = \bar{F}_{L,T}(A) \qquad (J_0 = 0),$$
   *and $\mathbb{E}[\langle C_e\rangle_{L,T}] = 0$ identically.*
3. *(Exact Quantum--Classical Nishimori Gauge Identity; rotor adaptation of [MON, Eqs. (38)--(39), (49)--(50)], see Remark 3.1)* *Let $\beta_N := J_0/\Delta^2$, and let $\langle \sigma_0 \sigma_x\rangle^{\mathrm{Ising}}_{\beta_N}(J)$ denote the two-point correlation of the classical 2D Ising model $H_{\mathrm{Ising}}(\sigma) = -\sum_{\langle u,v\rangle} J_{uv}\sigma_u\sigma_v$ ($\sigma_u \in \{\pm 1\}$) at inverse temperature $\beta_N$ on $\Lambda_L$. Then for every $L \ge 3$, $T > 0$, $(J_0,\Delta) \in (0,\infty)^2$, and $x \in \Lambda_L$,*
   $$\mathbb{E}\!\left[\langle e^{i(\theta_0 - \theta_x)}\rangle_{L,T}\right] = \mathbb{E}\!\left[\langle \sigma_0 \sigma_x\rangle^{\mathrm{Ising}}_{\beta_N}(J)\,\langle e^{i(\theta_0 - \theta_x)}\rangle_{L,T}(J)\right],$$
   *and therefore (using Nishimori's identity $\mathbb{E}[(\langle\sigma_0\sigma_x\rangle^{\mathrm{Ising}}_{\beta_N})^2] = \mathbb{E}[\langle\sigma_0\sigma_x\rangle^{\mathrm{Ising}}_{\beta_N}]$ and Cauchy--Schwarz)*
   $$\bigl|\mathbb{E}\langle e^{i(\theta_0 - \theta_x)}\rangle_{L,T}\bigr|^2 \le \mathbb{E}\!\left[\langle \sigma_0 \sigma_x\rangle^{\mathrm{Ising}}_{\beta_N}\right]\,\mathbb{E}\!\left[\bigl|\langle e^{i(\theta_0 - \theta_x)}\rangle_{L,T}\bigr|^2\right].$$
4. *(Explicit High-Disorder No-Go Cone for Ferromagnetic Phase Order; rotor adaptation of [MON, Eqs. (53)--(58)] with an explicit cone, see Remark 3.1)* *Define the open cone*
   $$\mathcal{R}_{\mathrm{Nish}} := \left\{(J_0,\Delta)\in(0,\infty)^2 : 9\,J_0^2(J_0^2 + \Delta^2) < \Delta^4\right\}, \qquad r := \frac{3 J_0\sqrt{J_0^2 + \Delta^2}}{\Delta^2} < 1.$$
   *Then for every $(J_0,\Delta) \in \mathcal{R}_{\mathrm{Nish}}$, every $L \ge 3$, every $T > 0$, and every $x \in \Lambda_L$ (with torus $\ell^1$-distance $\|x\|_1$),*
   $$\bigl|\mathbb{E}\langle e^{i(\theta_0 - \theta_x)}\rangle_{L,T}\bigr| \le \sqrt{\frac{4}{3(1-r)}}\,r^{\|x\|_1/2}.$$
   *In particular, uniform superconducting phase order vanishes exponentially uniformly in $L$ and $T > 0$ (including $T\downarrow 0$) throughout $\mathcal{R}_{\mathrm{Nish}}$: any long-range phase order in $\mathcal{R}_{\mathrm{Nish}}$ would have to be order without a uniform phase. This bounds only the unsquared correlator: it does not show that glass order exists in $\mathcal{R}_{\mathrm{Nish}}$, gives no bound on $\mathbb{E}|\langle e^{i(\theta_0-\theta_x)}\rangle_{L,T}|^2$, and does not show any parameter point to be metallic or non-metallic.*

### Proof of Theorem 3
**(1)** By translation invariance of the i.i.d. ensemble, $L^{-2}\mathbb{E}[\langle K\rangle_{L,T}] = \mathbb{E}[J_{e_1}\langle C_{e_1}\rangle_{L,T}]$. Since $|\langle C_{e_1}\rangle_{L,T}| \le 1$ and $\partial_{J_{e_1}}\langle C_{e_1}\rangle_{L,T} = \int_0^\beta(\langle C_{e_1}(-i\tau)C_{e_1}\rangle - \langle C_{e_1}\rangle^2)\,d\tau$ is bounded by $\beta$ (hence integrable against the Gaussian measure), Stein's lemma $\mathbb{E}[J_e g(J_e)] = J_0\mathbb{E}[g(J_e)] + \Delta^2\mathbb{E}[\partial_{J_e}g(J_e)]$ yields the exact IBP identity. For positivity, for every fixed $J$, $\lambda \mapsto T\ln Z_{L,T}(\lambda J)$ is convex in $\lambda\in\mathbb{R}$ with derivative $0$ at $\lambda = 0$ (since $\langle C_e\rangle_{0,T} = 0$ by local $U(1)$ invariance of $H_0$); hence its derivative at $\lambda = 1$, namely $\sum_{e\in E(\Lambda_L)} J_e \langle C_e\rangle_{L,T}$, is $\ge 0$. By $C_4$ lattice rotation symmetry, $\mathbb{E}[\langle K\rangle_{L,T}] = \frac{1}{2}\mathbb{E}[\sum_e J_e\langle C_e\rangle_{L,T}] \ge 0$. Finally, $|\langle C_{e_1}\rangle| \le 1$ gives $L^{-2}\mathbb{E}[\langle K\rangle_{L,T}] \le \mathbb{E}[|J_{e_1}|] \le (\mathbb{E}[J_{e_1}^2])^{1/2} = \sqrt{J_0^2 + \Delta^2}$.

**(2)** Evenness $\bar{F}_{L,T}(-A) = \bar{F}_{L,T}(A)$ follows from $\theta \to -\theta$. For $(2\pi/L)$-periodicity, the unitary shift $(U_1\psi)(\theta) = \psi(\theta_x + \frac{2\pi}{L} x_1)$ ($x_1 \in \{0,\dots,L-1\}$) leaves $n_x$ and $\theta_{x+e_2}-\theta_x$ invariant and shifts $\theta_{x+e_1}-\theta_x - (A + \frac{2\pi}{L})$ to $\theta_{x+e_1}-\theta_x - A$ on every horizontal bond (modulo $2\pi$ on the wrap-around bond $x_1 = L-1$), so $F_{L,T}(J; A + \frac{2\pi}{L}) = F_{L,T}(J; A)$ pointwise in $J$. Similarly, the half-flux unitary $(U_{1/2}\psi)(\theta) = \psi(\theta_x + \frac{\pi}{L} x_1)$ maps $H(J; A + \frac{\pi}{L})$ unitarily to $H(J^{\mathrm{APBC}}; A)$, where $J^{\mathrm{APBC}}$ negates the $L$ horizontal bonds crossing the cut $x_1 = L-1$. At $J_0 = 0$, $J^{\mathrm{APBC}} \stackrel{d}{=} J$, giving $\bar{F}_{L,T}(A + \frac{\pi}{L}) = \bar{F}_{L,T}(A)$, and flipping $\theta_x \to \theta_x + \pi$ at one endpoint of $e$ shows $\mathbb{E}[\langle C_e\rangle_{L,T}] = 0$.

**(3)** For any $\sigma \in \{\pm 1\}^{\Lambda_L}$, define the static $\mathbb{Z}_2$ gauge transformation $(\sigma J)_{uv} := \sigma_u \sigma_v J_{uv}$ and the unitary $(U_\sigma\psi)(\theta) = \psi(\theta_u + \pi\frac{1-\sigma_u}{2})$. Then $U_\sigma H(J) U_\sigma^\dagger = H(\sigma J)$ and $U_\sigma e^{i(\theta_0-\theta_x)} U_\sigma^\dagger = \sigma_0\sigma_x e^{i(\theta_0-\theta_x)}$, so $O(J) := \langle e^{i(\theta_0-\theta_x)}\rangle_{L,T}(J)$ satisfies $O(\sigma J) = \sigma_0\sigma_x O(J)$. Meanwhile, the Gaussian density $P(J) = \prod_e \frac{1}{\sqrt{2\pi}\Delta}\exp(-\frac{(J_e-J_0)^2}{2\Delta^2})$ satisfies
$$P(\sigma J) = P_0(J)\exp\!\left(\beta_N\sum_{e=\{u,v\}} J_e \sigma_u\sigma_v - \frac{|E| J_0^2}{2\Delta^2}\right), \qquad \beta_N = \frac{J_0}{\Delta^2},$$
where $P_0(J)$ is the gauge-invariant $J_0 = 0$ density. Changing variables $J \mapsto \sigma J$ (Jacobian $1$) and averaging over all $2^{L^2}$ configurations $\sigma \in \{\pm 1\}^{\Lambda_L}$ gives
$$\mathbb{E}_P[O(J)] = \int \tilde{P}(J)\,\frac{\sum_\sigma e^{\beta_N\sum_e J_e\sigma_u\sigma_v}\sigma_0\sigma_x}{\sum_\sigma e^{\beta_N\sum_e J_e\sigma_u\sigma_v}}\,O(J)\,dJ = \mathbb{E}_{\tilde{P}}\!\left[\langle\sigma_0\sigma_x\rangle^{\mathrm{Ising}}_{\beta_N}(J)\,O(J)\right],$$
where $\tilde{P}(J) := 2^{-L^2}\sum_\sigma P(\sigma J)$ is gauge-invariant. Because the product $\langle\sigma_0\sigma_x\rangle^{\mathrm{Ising}}_{\beta_N}(J)\,O(J)$ is gauge-invariant (both factors acquire $\sigma_0\sigma_x$), $\mathbb{E}_{\tilde{P}}$ equals $\mathbb{E}_P$, proving the exact Quantum--Classical Nishimori Gauge Identity. Applying the same identity to $O(J) = \langle\sigma_0\sigma_x\rangle^{\mathrm{Ising}}_{\beta_N}(J)$ gives Nishimori's identity $\mathbb{E}_P[\langle\sigma_0\sigma_x\rangle_{\beta_N}] = \mathbb{E}_P[\langle\sigma_0\sigma_x\rangle_{\beta_N}^2] \ge 0$, and Cauchy--Schwarz yields the domination inequality.

**(4)** We prove the two classical Ising bounds self-containedly:
- *Ginibre / duplicate-spin domination:* For any real $J \in \mathbb{R}^{E(\Lambda_L)}$, let $\tau,\sigma \in \{\pm 1\}^{\Lambda_L}$ be independent Ising spins with couplings $|J|$ and $J$ respectively. Substituting $s_u = \tau_u\sigma_u$ (keeping $\tau_u$) gives
  $$Z(|J|)Z(J)\bigl(\langle\sigma_0\sigma_x\rangle_{|J|} \pm \langle\sigma_0\sigma_x\rangle_J\bigr) = \sum_{s}(1 \pm s_0 s_x)\sum_{\tau}\tau_0\tau_x\exp\!\left(\beta_N\sum_e(|J_e|+J_e s_e)\tau_e\right) \ge 0,$$
  because $1\pm s_0 s_x \ge 0$ and $|J_e| + J_e s_e \ge 0$ on every edge, so every term in the Taylor expansion of $\exp(\beta_N\sum_e(|J_e|+J_e s_e)\tau_e)$ against $\tau_0\tau_x$ is non-negative (Griffiths' first inequality). Thus $|\langle\sigma_0\sigma_x\rangle_J| \le \langle\sigma_0\sigma_x\rangle_{|J|}$.
- *Self-avoiding walk (SAW) bound:* In the high-temperature expansion of the ferromagnetic Ising model with couplings $|J_e| \ge 0$, $\langle\sigma_0\sigma_x\rangle_{|J|} = \frac{\sum_{\partial\Gamma=\{0,x\}} w(\Gamma)}{\sum_{\partial\Gamma=\emptyset} w(\Gamma)}$ with $w(\Gamma) = \prod_{e\in\Gamma}\tanh(\beta_N|J_e|) \ge 0$. Every $\Gamma$ with $\partial\Gamma=\{0,x\}$ decomposes as $\Gamma = \gamma \sqcup \Gamma'$ where $\gamma$ is a self-avoiding walk from $0$ to $x$ and $\Gamma' \subset E\setminus\gamma$ has $\partial\Gamma'=\emptyset$. Hence $\sum_{\partial\Gamma=\{0,x\}} w(\Gamma) \le (\sum_{\gamma:0\to x\text{ SAW}} w(\gamma))(\sum_{\partial\Gamma'=\emptyset} w(\Gamma'))$, so $\langle\sigma_0\sigma_x\rangle_{|J|} \le \sum_{\gamma:0\to x\text{ SAW}}\prod_{e\in\gamma}\tanh(\beta_N|J_e|)$.

Taking $\mathbb{E}$ and using independence across distinct edges of each SAW gives
$$\mathbb{E}[\langle\sigma_0\sigma_x\rangle_{\beta_N}] \le \sum_{\gamma:0\to x\text{ SAW}}\bigl(\mathbb{E}[\tanh(\beta_N|J_e|)]\bigr)^{|\gamma|} \le \sum_{k=\|x\|_1}^\infty 4\cdot 3^{k-1}\bigl(\beta_N\sqrt{J_0^2+\Delta^2}\bigr)^k = \frac{4}{3(1-r)}r^{\|x\|_1},$$
where we used $\tanh u \le u$, $\mathbb{E}|J_e| \le \sqrt{J_0^2+\Delta^2}$, and the fact that $\Lambda_L$ has at most $4\cdot 3^{k-1}$ self-avoiding walks of length $k$ starting at $0$. Since $|\langle e^{i(\theta_0-\theta_x)}\rangle_{L,T}| \le 1$, taking the square root of the domination inequality in (3) proves (4). $\square$

*Remark 3.1 (Credit; Revision 3).* Parts (3)--(4) are an adaptation of S. Morita, Y. Ozeki and H. Nishimori, "Gauge theory for quantum spin glasses", arXiv:cond-mat/0508511 [MON]. For the transverse-field Ising model, [MON, Eq. (38)] is the identity $[\langle\sigma^z_i\sigma^z_j\rangle_{K,h}] = [\langle\xi_i\xi_j\rangle^{\mathrm{cl}}_{K_p}\langle\sigma^z_i\sigma^z_j\rangle_{K,h}]$ relating the quantum correlator to the classical correlator on the Nishimori line, and Eq. (39) is the resulting bound $|[\langle\sigma^z_i\sigma^z_j\rangle_{K,h}]| \le [|\langle\xi_i\xi_j\rangle^{\mathrm{cl}}_{K_p}|]$. For the spin-1/2 quantum gauge glass, Eqs. (49)--(50) give the same identity and bound; Eqs. (53)--(55) use $[|\langle\cdot\rangle|]^2 \le [|\langle\cdot\rangle|^2]$ and the Nishimori-line identity $m^{\mathrm{cl}} = q^{\mathrm{cl}}$ to obtain $m(K,K_p)^2 \le m^{\mathrm{cl}}(K_p,K_p)$, which restricts ferromagnetic order to $K_p > K^{\mathrm{cl}}_{p_c}$; and in two dimensions Eqs. (56)--(58) give the correlation-length bound $\xi_m(K,K_p) \le 2\xi^{\mathrm{cl}}_m(K_p,K_p)$, which is the same square-root mechanism as the exponent $\|x\|_1/2$ in (4). [MON, Eqs. (4) and (9)] also write the gauge transformation of the Gaussian coupling distribution and state that their method applies to it. Our proof of (3)--(4) follows the same route: gauge transformation of the coupling distribution, the quantum--classical identity, then Cauchy--Schwarz with the Nishimori identity. What is specific here is only (i) the quantum rotor version, with the $\mathbb{Z}_2$ gauge unitary $U_\sigma$ on the rotor Hilbert space and i.i.d. Gaussian couplings, and (ii) the explicit cone $\mathcal{R}_{\mathrm{Nish}}$ with the bound $\sqrt{4/(3(1-r))}\,r^{\|x\|_1/2}$, obtained from the Ginibre domination and the self-avoiding-walk count instead of the classical critical point $K^{\mathrm{cl}}_{p_c}$, which is not known explicitly. The first versions presented (3)--(4) without this credit. Check `P21` verifies the Gaussian gauge identity of the coupling density (the Gaussian case of [MON, Eq. (9)]), and `P11` uses the binary distribution of [MON, Eqs. (3), (8)].

*Remark 3.2 (Milestones; Revision 3).* Theorem 3 does not bound either Milestone quantity. At $J_0 = 0$ we have $\beta_N = 0$ and $r = 0$, so (3)--(4) only restate that $\mathbb{E}\langle e^{i(\theta_0-\theta_x)}\rangle_{L,T} = 0$ for $x \ne 0$; the squared correlator of Milestone 1 is left unconstrained (check `P20`: in a 3-site example with the symmetric binary ensemble, $\mathbb{E}[O] = 0$ while $\mathbb{E}[O^2] = 137/256$). Part (2) is a symmetry of $\bar F_{L,T}$ and is compatible with stiffness of either sign (check `N17`), so it gives no bound relevant to Milestone 2.

---

## 5. Theorem 4: Exact Single-Site Insulating Benchmark and Rare-Region Griffiths Incompressibility Bound

**Scope (Revision 2):** Theorem 4(1) treats the decoupled model $J \equiv 0$ and Theorem 4(2) a bond-diluted model. Neither gives a result for the full Gaussian `PC-90860` model; extending 4(2) to the connected Gaussian model is listed as an open gap after Corollary 6.

**Theorem 4.**
1. *(Exact $J=0$ Charging Benchmark)* *At $J \equiv 0$, $\sigma_{L,\eta}(0,T) = 0$ identically and*
   $$\chi_0(T) = \frac{1}{T}\frac{\sum_{n\in\mathbb{Z}} n^2 e^{-n^2/(2T)}}{\sum_{n\in\mathbb{Z}} e^{-n^2/(2T)}} = 1 - 4\pi^2 T\,\frac{\sum_{w\in\mathbb{Z}} w^2 e^{-2\pi^2 T w^2}}{\sum_{w\in\mathbb{Z}} e^{-2\pi^2 T w^2}} \le \frac{2}{T}\frac{e^{-1/(2T)}}{(1 - e^{-1/(2T)})^2} \xrightarrow{T\downarrow 0} 0 \qquad \bigl(0 < T \le (2\ln 2)^{-1}\bigr).$$
2. *(Exact Disconnected-Cluster / Subcritical-Percolation Incompressibility)* *Suppose the edges of $\Lambda_L$ are diluted by i.i.d. bond percolation with occupation probability $p < p_c(\mathbb{Z}^2) = 1/2$, while occupied edges carry arbitrary real (e.g. unbounded Gaussian $\mathcal{N}(J_0,\Delta^2)$) couplings $J_{xy}$. Let $C_0$ be the open cluster of the origin, which satisfies the exponential tail $\mathbb{P}(|C_0| \ge m) \le C_0 e^{-c m}$ ($c = c(p) > 0$). Then the exact compressibility satisfies*
   $$\lim_{T\downarrow 0} \chi_{\mathrm{perc}}(T) = 0,$$
   *showing that, in this bond-diluted model, isolated rare strong-coupling clusters of unbounded Gaussian couplings cannot produce a nonzero $T\downarrow 0$ compressibility; moreover, balancing the Theorem 2(1) cluster gap $1/(2m)$ against the cluster probability $e^{-cm}$ gives the Griffiths--Lifshitz AM--GM exponent $\frac{1}{2mT} + cm \ge \sqrt{\frac{2c}{T}}$.*

### Proof of Theorem 4
**(1)** For $J \equiv 0$, $I = K = 0$ so $\sigma_{L,\eta}(0,T) = 0$, and $H_0$ factorizes across sites; Poisson summation yields the winding-number form. With $r = e^{-1/(2T)} \le 1/2$ (i.e. $T \le (2\ln 2)^{-1}$), every $n \ge 2$ satisfies $n r^{n^2 - n} \le n(1/2)^{n(n-1)} \le 1$, hence $n^2 r^{n^2} \le n r^n$ for all $n \ge 1$. Since $\sum_{n\in\mathbb{Z}} r^{n^2} \ge 1$, $\chi_0(T) \le \frac{2}{T}\sum_{n=1}^\infty n r^n = \frac{2r}{T(1-r)^2} \to 0$ as $T\downarrow 0$.

**(2)** On a disconnected union of clusters $\Lambda_L = \bigsqcup_k C_k$, $H = \sum_k H_{C_k}$ and $N = \sum_k N_{C_k}$ with independent thermal averages across clusters, so $\langle N^2\rangle = \sum_k \langle N_{C_k}^2\rangle$ and by translation invariance $\frac{1}{T L^2}\mathbb{E}[\langle N^2\rangle] = \mathbb{E}\!\left[\frac{1}{T|C_0|}\langle N_{C_0}^2\rangle_{C_0,T}\right]$. For any fixed finite cluster $C$ of size $m = |C|$ and any real couplings $J|_C$, Theorem 2(1) gives $E_0(H_C; N_C = q) - E_0(H_C; N_C = 0) \ge \frac{q^2}{2m} > 0$ for all $q \neq 0$, so $\lim_{T\downarrow 0}\frac{1}{Tm}\langle N_C^2\rangle_{C,T} = 0$. Meanwhile, Theorem 2(3) supplies the uniform bound $0 \le \frac{1}{T|C_0|}\langle N_{C_0}^2\rangle_{C_0,T} \le 1$ for every realization and every $T > 0$. By dominated convergence, for every cutoff $m_* \ge 1$,
$$\limsup_{T\downarrow 0} \chi_{\mathrm{perc}}(T) \le \mathbb{P}(|C_0| \ge m_*) + \mathbb{E}\!\left[\mathbf{1}_{|C_0| < m_*}\limsup_{T\downarrow 0}\frac{1}{T|C_0|}\langle N_{C_0}^2\rangle_{C_0,T}\right] = \mathbb{P}(|C_0| \ge m_*) \le C_0 e^{-c m_*}.$$
Letting $m_* \to \infty$ proves $\lim_{T\downarrow 0}\chi_{\mathrm{perc}}(T) = 0$. Finally, AM--GM gives $\frac{1}{2mT} + cm \ge \sqrt{\frac{2c}{T}}$ for all $m > 0$. $\square$

---

## 6. Theorem 5 (Truncated Toy Model): Rational 3-Site Ring Certificates

**Scope (Revision 2): Theorem 5 is a statement about a truncated toy model, not about the rotor model.** Consider the 3-site quantum rotor ring ($L=3$ in 1D, volume $3$) with uniform coupling $J_1 = J_2 = J_3 = J \in \mathbb{R}$, and let $P_7$ be the orthogonal projection onto the 7-dimensional span of $|0,0,0\rangle$ and the six permutations of $(+1,-1,0)$ (the charge states with $N = 0$, $|n_x| \le 1$). Throughout this section $H$, $K$, $I$ denote the **truncated** operators $P_7 H P_7$, $P_7 K P_7$, $P_7 I P_7$, and all thermal quantities are computed in the 7-dimensional truncated space. The 7-state space is not invariant under the rotor Hamiltonian (check `P18`), and the numbers below do not carry over to the untruncated ring (Remark 5.1). All conclusions of the first version about the rotor model drawn from Theorem 5, including the chiral level crossing at $J=-4$, are **withdrawn**.

**Theorem 5 (truncated toy model).** *Define the $C_3$-invariant 3-dimensional subspace $\mathcal{V}_3 = \mathrm{span}\{|u_0\rangle, |u_+\rangle, |u_-\rangle\}$ where $|u_0\rangle = |0,0,0\rangle$, $|u_+\rangle = \frac{1}{\sqrt{6}}\sum_{\pi}|n_\pi\rangle$, and $|u_-\rangle = \frac{1}{\sqrt{6}}(|1,-1,0\rangle+|0,1,-1\rangle+|-1,0,1\rangle - |-1,1,0\rangle-|0,-1,1\rangle-|1,0,-1\rangle)$.*
1. *(Exact Reduction of the Truncated Model)* *$\mathcal{V}_3$ is invariant under the truncated operators $H$, $K$, and $I$. On $\mathcal{V}_3$, the exact eigenvalues of $H$ are*
   $$E_0(J) = \frac{1 - J - s(J)}{2}, \qquad E_1(J) = \frac{1 - J + s(J)}{2}, \qquad E_-(J) = 1 + J, \qquad s(J) := \sqrt{7J^2 - 2J + 1},$$
   *with rational parameterization $J(t) = \frac{2(t+1)}{7 - t^2}$ ($t \in \mathbb{Q}$) making $s(J) \in \mathbb{Q}$ and every observable exact in $\mathbb{Q}$.*
2. *(Toy Ferromagnetic Certificate, $J = 2$)* *At $J = 2$ ($t = -3$, $s = 5$): $(E_0, E_1, E_-) = (-3, 2, 3)$, the ground state $|v_0\rangle$ is non-degenerate, $\langle v_0|K|v_0\rangle = \frac{18}{5}$, and $|\langle u_-|I|v_0\rangle|^2 = 0$. Hence at $T = 0$,*
   $$\Upsilon(2, 0) = D(2, 0) = \frac{6}{5} > 0, \qquad \sigma^{\mathrm{reg}}_\eta(2,0) = 0, \qquad \sigma_\eta(2,0) = \frac{6}{5\eta} \xrightarrow{\eta\downarrow 0} +\infty.$$
3. *(Toy Frustrated Negative-Stiffness Certificate, $J = -\frac{10}{9}$)* *At $J = -\frac{10}{9}$ ($t = 4$, $s = \frac{31}{9}$): $(E_0, E_-, E_1) = (-\frac{2}{3}, -\frac{1}{9}, \frac{25}{9})$, the ground state $|v_0\rangle$ is non-degenerate, $\langle v_0|K|v_0\rangle = \frac{80}{93}$, $|\langle u_-|I|v_0\rangle|^2 = \frac{2450}{837}$, and $\frac{2|I_{0-}|^2}{E_- - E_0} = \frac{980}{93}$. Hence at $T = 0$,*
   $$\Upsilon\!\left(-\frac{10}{9}, 0\right) = D\!\left(-\frac{10}{9}, 0\right) = -\frac{100}{31} < 0, \qquad \sigma^{\mathrm{reg}}_\eta\!\left(-\frac{10}{9}, 0\right) = \frac{980}{279}\,\frac{\eta}{\eta^2 + (5/9)^2} > 0,$$
   *so $\sigma_{\eta=1/2}(-\frac{10}{9}, 0) = -\frac{18560}{5611} < 0$ and $\lim_{\eta\downarrow 0}\sigma_\eta(-\frac{10}{9}, 0) = -\infty$. This shows, for the truncated toy model only, that (a) the stiffness can be strictly negative in a frustrated finite system, (b) taking $\eta\downarrow 0$ at fixed size can give $\sigma_\eta \to -\infty$, and (c) dropping $\langle K\rangle$ or $\Upsilon/\eta$ breaks the Kubo identity of Theorem 1. These are illustrations of the general formulas of Theorem 1 on a finite matrix model; they are not statements about the rotor ring or about the `PC-90860` model.*
4. *(Toy Level-Crossing Certificate, $J = -4$; truncated model only)* *At $J = -4$ ($t = 3$, $s = 11$): in the truncated model, $E_0 = E_- = -3 < E_1 = 8$ is a two-fold ground-state level crossing with $|\langle u_-|I|v_0\rangle|^2 = \frac{432}{11} > 0$. Consequently, in the $T\downarrow 0$ limit over the thermal Gibbs state,*
   $$\lim_{T\downarrow 0} D(-4, T) = \frac{144}{121} > 0, \qquad \lim_{T\downarrow 0} T\,\bigl(D(-4, T) - \Upsilon(-4, T)\bigr) = \frac{144}{11} > 0,$$
   *so in the truncated model $\Upsilon(-4, T) \sim -\frac{144}{11 T} \to -\infty$ while $D(-4, T) \to +\frac{144}{121} > 0$. This crossing is an artefact of the truncation: the untruncated ring at $J=-4$ has a non-degenerate ground state and $D = \Upsilon$ as $T \to 0$ (Remark 5.1).*

### Proof of Theorem 5
Direct matrix multiplication in the scaled integer-entry basis $U_{\mathrm{rat}} = [u_0, \sqrt{6}u_+, \sqrt{6}u_-]$ (verified identically in `verify_certificate.py`, check `P13`) gives $H U_{\mathrm{rat}} = U_{\mathrm{rat}} H_{\mathrm{red}}$, $K U_{\mathrm{rat}} = U_{\mathrm{rat}} K_{\mathrm{red}}$, and $\operatorname{Im}(I) U_{\mathrm{rat}} = U_{\mathrm{rat}} I_{\mathrm{red}}$, establishing exact zero leakage. On the orthonormal basis $\{|u_0\rangle, |u_+\rangle, |u_-\rangle\}$:
$$H|_{\mathcal{V}_3} = \begin{pmatrix} 0 & -\frac{\sqrt{6}}{2}J & 0 \\ -\frac{\sqrt{6}}{2}J & 1-J & 0 \\ 0 & 0 & 1+J \end{pmatrix}, \qquad K|_{\mathcal{V}_3} = \begin{pmatrix} 0 & \frac{\sqrt{6}}{2}J & 0 \\ \frac{\sqrt{6}}{2}J & J & 0 \\ 0 & 0 & -J \end{pmatrix}, \qquad I|_{\mathcal{V}_3} = i\begin{pmatrix} 0 & 0 & \frac{\sqrt{6}}{2}J \\ 0 & 0 & -J \\ -\frac{\sqrt{6}}{2}J & J & 0 \end{pmatrix}.$$
The upper-left $2\times 2$ block of $H$ has characteristic polynomial $E^2 - (1-J)E - \frac{3}{2}J^2 = 0$, giving $E_{0,1} = \frac{1-J \mp s(J)}{2}$ with $s(J) = \sqrt{7J^2 - 2J + 1}$. Setting $s(J) = 1 + tJ$ gives $J(t) = \frac{2(t+1)}{7 - t^2}$. For the unnormalized ground eigenvector $w_0 = (\sqrt{6}a, b, 0)$ with $a = -J$ and $b = 2E_0$, $\|w_0\|^2 = 6a^2 + b^2$, $\langle K\rangle_0 = \frac{Jb(6a+b)}{6a^2+b^2}$, and $|\langle u_-|I|v_0\rangle|^2 = \frac{J^2(b-3a)^2}{6a^2+b^2} = \frac{J^2(1+2J-s)^2}{6a^2+b^2}$. Substituting $J = 2, -\frac{10}{9}, -4$ yields all exact rational fractions in (2)--(4). At $J = -4$, the thermal weights (in the truncated 7-state Gibbs state; the four states outside $\mathcal{V}_3$ have energies $-1, -1, 3, 3$ and contribute $O(e^{-2/T})$) satisfy $p(v_0) = p(u_-) = \frac{1}{2} + O(e^{-11/T})$ and $p(v_1) = O(e^{-11/T})$, so $D(-4,T) \to \frac{1}{3}(\frac{K_{00}+K_{--}}{2} - \frac{|I_{1-}|^2}{E_1 - E_-}) = \frac{1}{3}(\frac{40}{11} - \frac{8}{121}) = \frac{144}{121}$ and $T(D-\Upsilon) \to \frac{1}{3}(2\cdot\frac{1}{2}|I_{0-}|^2) = \frac{144}{11}$. $\square$

**Remark 5.1 (Revision 2: the truncation does not represent the rotor ring).** The maintainer pointed out that the values of Theorem 5 do not survive removal of the cutoff. We confirm this:
- *Exact:* the untruncated ring Hamiltonian maps $\mathcal{V}_3$ out of the 7-state space; for example $\|(1-P_7)H\sqrt{6}u_+\|^2 = 30,\ 250/27,\ 120$ at $J = 2, -10/9, -4$ (check `P18`).
- *Exact:* at $J=-4$ an integer trial vector supported on $|n_x| \le 4$, $N=0$ has Rayleigh quotient $-8014589/2083670 < -3.846$, so by min-max the true ground energy of the ring is below $-3.846$, not $-3$ (check `P19`, negative control `N13`).
- *Numerical (floating point, scratch only; `_revision/float_ring.py`, output in `_revision/float_ring_output.txt`, not part of the exact verifier):* diagonalizing the $N=0$ sector with cutoffs $|n_x| \le M$, $M = 1,\dots,14$, converges by $M \approx 6$ to the lowest levels $-3.846494$ and $-3.611898$ at $J=-4$ (non-degenerate, gap $0.2346$), and $D = \Upsilon \approx -181.94$ at $T = 0.01$ and below, in agreement with the maintainer's values. The lowest $N=\pm1$ level is $-3.578$, above the $N=0$ ground state. At $J = 2$ and $J = -10/9$ the converged low-$T$ values are $D=\Upsilon \approx 1.579$ and $\approx -3.959$ (toy values $6/5$ and $-100/31$); we do not claim these signs rigorously for the rotor ring.

Hence Theorem 5 is kept only as an exactly solvable illustration of the formulas of Theorem 1 on a finite matrix model. It gives no result about the rotor ring or the full Gaussian `PC-90860` model.

---

## 7. Corollary 6: Conditional Reduction of `PC-90860`

**Corollary 6 (Conditional Reduction).** *Combining Theorems 1--3 with the definitions, a parameter point $(J_0, \Delta) \in (0,\infty)^2$ is metallic in the exact sense of `PC-90860` if and only if all three conditions hold simultaneously:*
- **(C1 -- Sub-maximal imaginary-time winding):**
  $$\limsup_{T\downarrow 0}\,\limsup_{L\to\infty}\,\frac{4\pi^2 T}{L^2}\,\mathbb{E}\!\left[\mathbb{E}_{\mathrm{FK}}\!\left[W_{\mathrm{tot}}^2\right]\right] < 1.$$
- **(C2 -- Non-positive thermodynamic stiffness and Drude weight):** *For all sufficiently small $T > 0$,*
  $$\liminf_{L\to\infty}\,\mathbb{E}\!\left[\Upsilon_L(J,T)\right] \le \liminf_{L\to\infty}\,\mathbb{E}\!\left[D_L(J,T)\right] \le 0.$$
  *(C2 is a necessary consequence of the finiteness part of (C3), by Theorem 1(1),(4) and $\Upsilon_L \le D_L$; it is listed separately because it is the condition a proof would have to establish. Revision 2: the first version wrote $\limsup$, which Theorem 1(4) does not give.)*
- **(C3 -- Finite, strictly positive conductivity):** *The ordered limit $\sigma_\pm(T)$ of $\frac{\mathbb{E}[D_L(J,T)]}{\eta} + \mathbb{E}[\sigma^{\mathrm{reg}}_{L,\eta}(J,T)]$ ($L\to\infty$, then $\eta\downarrow 0$) satisfies $0 < \liminf_{T\downarrow 0}\sigma_-(T) \le \limsup_{T\downarrow 0}\sigma_+(T) < \infty$.*

*Remark on the regular spectral weight (Revision 2).* The first version also asserted in (C3) that the total regular spectral weight is uniformly bounded by $\sqrt{J_0^2+\Delta^2}$. That claim is **withdrawn**: by the sum rule of Theorem 1(2) the disorder-averaged weight equals $L^{-2}\mathbb{E}\langle K\rangle_{L,T} - \mathbb{E}[D_L(J,T)]$, and Theorem 3 bounds the first term by $\sqrt{J_0^2+\Delta^2}$, so the bound follows only when $\mathbb{E}[D_L(J,T)] \ge 0$, which we have not shown. (In the truncated toy ring at $J = -10/9$, $D = -100/31 < 0$ and the regular weight $980/279$ exceeds both $\langle K\rangle/3 = 80/279$ and $|J| = 10/9$; checks `P17`, `N14`.) We keep only the exact identity $\frac{2}{\pi}\int_{0^+}^\infty \mathbb{E}\operatorname{Re}\sigma^{\mathrm{reg}}_L\,d\omega = L^{-2}\mathbb{E}\langle K\rangle_{L,T} - \mathbb{E}[D_L(J,T)]$, with the bound by $\sqrt{J_0^2+\Delta^2}$ holding whenever $\mathbb{E}[D_L(J,T)] \ge 0$.

*Furthermore, inside the open high-disorder cone $\mathcal{R}_{\mathrm{Nish}} = \{9J_0^2(J_0^2+\Delta^2) < \Delta^4\}$, any metallic or superconducting phase has exponentially decaying uniform phase order $\mathbb{E}\langle e^{i(\theta_0-\theta_x)}\rangle_{L,T}$.*

**Exact remaining mathematical gaps:**
1. *Low-frequency autocorrelation control (the core glass transport problem):* Controlling $\liminf/\limsup_{T\downarrow 0}\lim_{\eta\downarrow 0}\lim_{L\to\infty}\mathbb{E}[\sigma^{\mathrm{reg}}_{L,\eta}(J,T)]$ and $\lim_{L\to\infty}\mathbb{E}[D_L(J,T)]$ for instance in $\mathcal{R}_{\mathrm{Nish}}$, where only the decay of uniform phase order is shown (glass order there is not shown) (rigorously bounding quantum phase-slip / inter-valley tunneling rates in a 2D disordered gapless ground state).
2. *Connected weak-coupling incompressibility:* Extending Theorem 4(2) from subcritical bond-diluted clusters to the full connected 2D Gaussian model at small $(J_0, \Delta)$ by controlling weak-bond tunneling between rare strong-coupling clusters.

## References added in Revision 3
- [MON] S. Morita, Y. Ozeki and H. Nishimori, "Gauge theory for quantum spin glasses", arXiv:cond-mat/0508511 (2005). Opened and checked: Eqs. (3), (4), (8), (9) (binary and Gaussian coupling distributions and their gauge transformations), Eqs. (38)--(39) (transverse-field Ising model), Eqs. (49)--(58) (spin-1/2 quantum gauge glass).
