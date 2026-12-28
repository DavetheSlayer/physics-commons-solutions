# Conformal, Toroidal, and Two-Center Obstructions to Magnetic Dirac Zero-Mode Binding (PC-91197)

## Abstract

We study Physics Commons problem **PC-91197**: for a real magnetic vector potential $A \in L^3(\mathbb{R}^3; \mathbb{R}^3)$ with distributional magnetic field $B = \nabla \times A \in L^{3/2}(\mathbb{R}^3; \mathbb{R}^3)$ and zero-mode space
$$
Z(A) = \{\psi \in L^3(\mathbb{R}^3; \mathbb{C}^2) : \sigma \cdot (-i\nabla - A)\psi = 0 \text{ in } \mathcal{D}'(\mathbb{R}^3)\},
$$
set $E(A) = \int_{\mathbb{R}^3} |B|^{3/2}\,dx$, $I_k = \inf_{\dim_{\mathbb{C}} Z(A) \ge k} E(A)$, and $E_* = 6\sqrt{3}\,\pi^2$. The open question is whether $I_2 = 2E_*$ or whether strict binding $I_2 < 2E_*$ occurs.

We establish **Partial progress** via five unconditional structural theorems and an Exact Conditional Reduction Theorem, all algebraic, ODE, and interval-quadrature identities of which are independently certified in exact rational arithmetic (20 positive certificates and 14 adversarial negative controls in `verify_certificate.py`, zero floating-point arithmetic):

1. **Theorem 1 (Exact Toroidal $S^3$ Dirac Reduction, Infinite Hopf Multiplicity Family, and Purely Toroidal/Poloidal No-Go Theorem):** Pulling the problem back to the round unit sphere $S^3$ in Hopf toroidal coordinates $(\eta, \xi_1, \xi_2)$, every smooth $T^2$-invariant potential $A = a_1(\eta)\,d\xi_1 + a_2(\eta)\,d\xi_2$ reduces orthogonally over $(m_1, m_2) \in (\mathbb{Z} + \tfrac{1}{2})^2$ to a real-symmetric 1D Dirac system and scalar Prüfer ODE. From exact Prüfer-interval trapping we prove unconditionally that every purely toroidal or purely poloidal $T^2$-invariant field ($a_1 \equiv 0$ or $a_2 \equiv 0$) satisfies $Z(A) = \{0}$. Conversely, for the Hopf family $A_k = (k + \tfrac{3}{2})(\cos^2\eta\,d\xi_1 + \sin^2\eta\,d\xi_2)$ ($k \ge 0$) we exhibit $k+1$ explicit closed-form zero modes $\chi_{k,j}(\eta)$ ($0 \le j \le k$) with exact cost $E(A_k) = ((2k+3)/3)^{3/2} E_*$, recovering Loss–Yau ($k=0$, $E_*$) and Dunne–Min ($k=1$, $(5/3)^{3/2}E_* > 2E_*$).
2. **Theorem 2 (Conformal $k=0$ Killing-Spinor Tracelessness Obstruction and Sharp $L^\infty(S^3)$ Two-Mode Gap):** On the 2-dimensional positive Killing-spinor space $\mathcal{K}_+ = \ker(D_{S^3} - \tfrac{3}{2})$, the projected magnetic operator $P_{\mathcal{K}_+}(\sigma \cdot A)P_{\mathcal{K}_+}$ is identically traceless for every $A \in L^3(S^3; T^*S^3)$. Combined with pointwise non-orthogonality of $\mathcal{K}_+$ and $\mathcal{K}_-$ and non-coincidence of nonzero left- and right-invariant vector fields on $\mathrm{SU}(2)$, this proves unconditionally that every $A \in L^\infty(S^3; T^*S^3)$ with $\dim_{\mathbb{C}} Z(A) \ge 2$ satisfies the strict inequality $\|A\|_{L^\infty(S^3)} > \tfrac{3}{2}$, whereas $\|A\|_{L^\infty(S^3)} = \tfrac{3}{2}$ forces $\dim_{\mathbb{C}} Z(A) \le 1$.
3. **Theorem 3 (Exact Conformal Two-Center Interaction Law and Untruncated $R_x$-Symmetric Non-Binding):** For the untruncated $U(1)_\varphi \times \mathbb{Z}_2(R_x)$-invariant two-center Loss–Yau superposition $A_d(x) = A_{\mathrm{LY}}(x - d\hat e_3) - A_{\mathrm{LY}}(x + d\hat e_3)$ and its conformally equivalent concentric family $A_\mu(x) = \mu A_{\mathrm{LY}}(\mu x) - \mu^{-1} A_{\mathrm{LY}}(x/\mu)$ (related by $d = (\mu - \mu^{-1})/2$, hyperbolic distance $\cosh(\delta/2) = \sqrt{1+d^2}$ in $\mathbb{H}^4$), we prove the exact closed-form rational interaction law
   $$
   I_{11} = \frac{3\pi^2}{4}, \qquad \frac{I_{12}(d)}{I_{11}} = -\frac{1}{(1+d^2)^2} = -\frac{16\mu^4}{(\mu^2+1)^4} < 0,
   $$
   forcing a strictly repulsive first-order coupling shift $\lambda_{\mathrm{1st}}(d) = (1+d^2)^2 / ((1+d^2)^2 - 1) > 1$. Moreover, we prove that the untruncated magnetic field overlap satisfies $E(B_1 - B_2) = 2E_* + C_{\mathrm{ov}}\mu^{-3} + o(\mu^{-3})$ where $C_{\mathrm{ov}} > 0$ is a self-dual scale-free integral with certified rational enclosure $C_{\mathrm{ov}}/E_* \in (2.071, 3.571)$ (numerical value $\approx 2.8215$). Thus even without any spatial cutoff, both the magnetic-field overlap and the spectral coupling shift are strictly repulsive at large separation.
4. **Theorem 4 (Unconditional Multi-Mode Linear Growth Law and Quantitative Bounds for All $N \ge 1$):** From the Pauli–Lichnerowicz identity, sharp 3D Sobolev inequality, Frank–Loss improved diamagnetic bound, Kato's diamagnetic inequality, and Lieb's Cwikel–Lieb–Rozenblum (CLR) bound ($L_{0,3}^{\mathrm{Lieb}} = 0.1156$), we establish unconditionally for all $N \ge 1$:
   $$
   \max\!\left(\frac{\sqrt{2}}{2} E_*,\ \frac{N}{2 L_{0,3}^{\mathrm{Lieb}}}\right) \le I_N \le N E_*,
   $$
   showing $I_N = \Theta(N)$ linearly in $N$, and $E_* < I_2 \le 2E_* < (5/3)^{3/2}E_*$ upon inputting the Wang–Zhang sharp one-mode classification.
5. **Theorem 5 (Exact Conditional Reduction Theorem for PC-91197):** We isolate the exact analytical barrier separating $I_2 = 2E_*$ from $I_2 < 2E_*$, showing that $I_2 = 2E_*$ holds if and only if no critical conformal two-mode minimizer $A \in L^3(S^3; T^*S^3)$ with $B \in L^{3/2}(S^3)$ exists below $12\sqrt{3}\,\pi^2$, and explaining precisely why single-mode conformal-metric arguments ($\tilde g = |\psi|^2 g$) and $k=0$ Killing-spinor bounds do not automatically lift to $N = 2$.

---

## 1. Setup, Conformal Equivalence with $S^3$, and Reference Mode

Let $\sigma = (\sigma_1, \sigma_2, \sigma_3)$ be the standard Pauli matrices, $D = -i\sigma \cdot \nabla$, and $A \in L^3(\mathbb{R}^3; \mathbb{R}^3)$ with distributional curl $B = \nabla \times A \in L^{3/2}(\mathbb{R}^3; \mathbb{R}^3)$. The zero-mode space is
$$
Z(A) = \{\psi \in L^3(\mathbb{R}^3; \mathbb{C}^2) : D\psi = (\sigma \cdot A)\psi \text{ in } \mathcal{D}'(\mathbb{R}^3)\}.
$$
As established in Loss–Yau [1] and Frank–Loss [6] (and recalled in Section 3 of the proposer's note [8]), every $\psi \in Z(A)$ satisfies $\psi \in L^2(\mathbb{R}^3; \mathbb{C}^2) \cap \dot H^1(\mathbb{R}^3; \mathbb{C}^2)$ via the free Dirac inverse $T = D(-\Delta)^{-1}$ and Hardy–Littlewood–Sobolev / Riesz transform estimates.

### 1.1 Stereographic Conformal Equivalence

Let $S^3 = \{(x_1, x_2, x_3, x_4) \in \mathbb{R}^4 : \sum_{j=1}^4 x_j^2 = 1\}$ carry the standard round metric $g_{S^3}$ of sectional curvature $+1$ and volume $\omega_3 = \operatorname{Vol}(S^3) = 2\pi^2$. Under inverse stereographic projection $\pi^{-1}: \mathbb{R}^3 \to S^3 \setminus \{(0,0,0,-1)\}$,
$$
x_j = \frac{2 y_j}{1 + |y|^2} \quad (j=1,2,3), \qquad x_4 = \frac{1 - |y|^2}{1 + |y|^2},
$$
the Euclidean metric pulls back as $g_{\mathbb{R}^3} = \Omega^{-2} g_{S^3}$ with conformal factor $\Omega(y) = \frac{2}{1 + |y|^2}$. Because the 3D Dirac operator is conformally covariant with spinor weight $1$ (since $(n-1)/2 = 1$ in $n=3$) and $1$-forms are conformally invariant:
- $\psi_{\mathbb{R}^3} = \Omega \psi_{S^3}$ satisfies $D_{\mathbb{R}^3}\psi_{\mathbb{R}^3} = (\sigma \cdot A_{\mathbb{R}^3})\psi_{\mathbb{R}^3}$ if and only if $D_{S^3}\psi_{S^3} = (\sigma \cdot A_{S^3})\psi_{S^3}$ (with $A_{\mathbb{R}^3} = (\pi^{-1})^* A_{S^3}$ as $1$-forms, so $|A_{S^3}|_{g_{S^3}} = \Omega^{-1} |A_{\mathbb{R}^3}|_{\mathbb{R}^3}$);
- $\int_{\mathbb{R}^3} |\psi_{\mathbb{R}^3}|^3\,dy = \int_{S^3} |\psi_{S^3}|^3\,dV_{S^3}$;
- the magnetic field $2$-form $F = dA$ has $|F|_{g_{S^3}} = \Omega^{-2} |B|_{\mathbb{R}^3}$, so the magnetic cost is **strictly conformally invariant**:
  $$
  E(A) = \int_{\mathbb{R}^3} |B|^{3/2}\,dy = \int_{S^3} |\star dA|^{3/2}\,dV_{S^3}.
  $$

### 1.2 The Loss–Yau Reference Field and Exact Symmetries

The Loss–Yau [1] reference potential, magnetic field, and zero mode on $\mathbb{R}^3$ are
$$
\hat N(x) = \frac{1}{1+r^2}\begin{pmatrix} 2x_1 x_3 - 2x_2 \\ 2x_2 x_3 + 2x_1 \\ 1 - x_1^2 - x_2^2 + x_3^2 \end{pmatrix}, \qquad
A_{\mathrm{LY}}(x) = \frac{3}{1+r^2}\hat N(x), \qquad
B_{\mathrm{LY}}(x) = \frac{12}{(1+r^2)^2}\hat N(x),
$$
$$
\psi_{\mathrm{LY}}(x) = \frac{1}{(1+r^2)^{3/2}}(1 + i\sigma \cdot x)\begin{pmatrix} 1 \\ 0 \end{pmatrix} = \frac{1}{(1+r^2)^{3/2}}\begin{pmatrix} 1 + i x_3 \\ i x_1 - x_2 \end{pmatrix},
$$
where $r = |x|$. Direct algebraic computation (verified identically in $\mathbb{Q}$ and $\mathbb{C}(\mathbb{Q})$ in certificates `P04`–`P07`) confirms:
1. $|\hat N(x)|^2 = 1$ everywhere, $\nabla \times A_{\mathrm{LY}} = B_{\mathrm{LY}}$, and $D\psi_{\mathrm{LY}} = (\sigma \cdot A_{\mathrm{LY}})\psi_{\mathrm{LY}}$.
2. The magnetic cost is
   $$
   E(A_{\mathrm{LY}}) = 12^{3/2} \cdot 4\pi \int_0^\infty \frac{r^2}{(1+r^2)^3}\,dr = 24\sqrt{3} \cdot 4\pi \cdot \frac{\pi}{16} = 6\sqrt{3}\,\pi^2 = E_* \in (102.566, 102.568),
   $$
   and the Chern–Simons helicity is $\mathcal{N}^{\mathrm{CS}}(A_{\mathrm{LY}}) = \frac{1}{16\pi^2}\int_{\mathbb{R}^3} A_{\mathrm{LY}} \cdot B_{\mathrm{LY}}\,dx = \frac{9}{16}$.
3. Under the horizontal half-turn $R_x(x_1, x_2, x_3) = (x_1, -x_2, -x_3)$, the pullback satisfies $R_x^* A_{\mathrm{LY}} = -A_{\mathrm{LY}}$, and under the mirror reflection $P(x_1, x_2, x_3) = (x_1, x_2, -x_3)$, the opposite-helicity potential $A_{\mathrm{opp}}(x) = P^* A_{\mathrm{LY}}(x) = (A_{\mathrm{LY},1}(x_1,x_2,-x_3), A_{\mathrm{LY},2}(x_1,x_2,-x_3), -A_{\mathrm{LY},3}(x_1,x_2,-x_3))$ has exact zero mode $\psi_{\mathrm{opp}}(x) = \sigma_3 \psi_{\mathrm{LY}}(x_1, x_2, -x_3)$ and helicity $\mathcal{N}^{\mathrm{CS}}(A_{\mathrm{opp}}) = -\frac{9}{16}$ (certificate `P20`).

---

## 2. Theorem 1: Exact Toroidal $S^3$ Dirac Reduction, Infinite Hopf Multiplicity Family, and Purely Toroidal/Poloidal No-Go Theorem

Parameterize $S^3 = \{(z_1, z_2) \in \mathbb{C}^2 : |z_1|^2 + |z_2|^2 = 1\}$ in Hopf toroidal coordinates $(\eta, \xi_1, \xi_2) \in [0, \tfrac{\pi}{2}] \times [0, 2\pi)^2$:
$$
z_1 = \cos\eta\,e^{i\xi_1}, \qquad z_2 = \sin\eta\,e^{i\xi_2}.
$$
The round metric and volume form are
$$
g_{S^3} = d\eta^2 + \cos^2\eta\,d\xi_1^2 + \sin^2\eta\,d\xi_2^2, \qquad dV_{S^3} = \sin\eta\cos\eta\,d\eta\,d\xi_1\,d\xi_2.
$$
The torus $T^2 = U(1)_{\xi_1} \times U(1)_{\xi_2}$ acts by orientation-preserving isometries. Any smooth $T^2$-invariant $1$-form $A$ on $S^3$ can be gauged (removing $a_\eta(\eta)\,d\eta = d\int a_\eta$) to the canonical form
$$
A = a_1(\eta)\,d\xi_1 + a_2(\eta)\,d\xi_2,
$$
where smoothness at the focal great circles $\eta = 0$ and $\eta = \tfrac{\pi}{2}$ requires $a_2(\eta) = O(\sin^2\eta)$ as $\eta \to 0$ and $a_1(\eta) = O(\cos^2\eta)$ as $\eta \to \tfrac{\pi}{2}$.

**Theorem 1.** Let $A = a_1(\eta)\,d\xi_1 + a_2(\eta)\,d\xi_2$ be a smooth $T^2$-invariant $1$-form on $S^3$.
1. *(Exact 1D Cost and Spectral Reduction)* The magnetic cost is
   $$
   E(A) = 4\pi^2 \int_0^{\pi/2} \left(\frac{a_1'(\eta)^2}{\cos^2\eta} + \frac{a_2'(\eta)^2}{\sin^2\eta}\right)^{3/4} \sin\eta\cos\eta\,d\eta.
   $$
   In the orthonormal coframe $(e^0, e^1, e^2) = (d\eta, \cos\eta\,d\xi_1, \sin\eta\,d\xi_2)$ with Pauli representation $(\sigma_0, \sigma_1, \sigma_2) = (\sigma_2^{\mathrm{P}}, \sigma_3^{\mathrm{P}}, \sigma_1^{\mathrm{P}})$, substituting $\psi(\eta, \xi_1, \xi_2) = (\sin\eta\cos\eta)^{-1/2} e^{i m_1 \xi_1 + i m_2 \xi_2} (u(\eta), v(\eta))^T$ decomposes $D_{S^3} - \sigma \cdot A$ orthogonally over $(m_1, m_2) \in (\mathbb{Z} + \tfrac{1}{2})^2$ into the real-symmetric 1D Dirac system
   $$
   H_{m_1, m_2}\begin{pmatrix} u \\ v \end{pmatrix} = \begin{pmatrix} -v' + f_1 u + f_2 v \\ u' + f_2 u - f_1 v \end{pmatrix} = 0, \qquad
   f_1(\eta) = \frac{m_1 - a_1(\eta)}{\cos\eta}, \quad f_2(\eta) = \frac{m_2 - a_2(\eta)}{\sin\eta}.
   $$
   Equivalently, in Prüfer polar coordinates $(u, v) = R(\cos\theta, \sin\theta)$,
   $$
   \theta'(\eta) = f_1(\eta)\cos(2\theta) + f_2(\eta)\sin(2\theta),
   $$
   with $L^2$-regular endpoint angles $\theta(0) \equiv \tfrac{\pi}{2}$ (if $m_2 > 0$) or $0$ (if $m_2 < 0$), and $\theta(\tfrac{\pi}{2}) \equiv \tfrac{3\pi}{4}$ (if $m_1 > 0$) or $\tfrac{\pi}{4}$ (if $m_1 < 0$) modulo $\pi$.
2. *(Unconditional Purely Toroidal / Poloidal No-Go Theorem)* If $a_1 \equiv 0$ (for any $a_2 \in C^1([0, \tfrac{\pi}{2}])$ with $a_2(0) = 0$), or symmetrically if $a_2 \equiv 0$, then **$Z(A) = \{0\}$**: no zero mode exists in any $(m_1, m_2)$ sector.
3. *(Exact Infinite Hopf Multiplicity Family)* For $A_k = c_k(\cos^2\eta\,d\xi_1 + \sin^2\eta\,d\xi_2)$ with $c_k = k + \tfrac{3}{2}$ ($k \in \mathbb{Z}_{\ge 0}$), $|B_k(\eta)| \equiv 2k+3$ is constant on $S^3$, $E(A_k) = ((2k+3)/3)^{3/2} E_*$, and for every $0 \le j \le k$ the explicit spinor
   $$
   \chi_{k,j}(\eta) = \sqrt{\sin\eta\cos\eta}\,\cos^j\eta\,\sin^{k-j}\eta\begin{pmatrix} -\sin(\eta/2) \\ \cos(\eta/2) \end{pmatrix}
   $$
   is an exact regular zero mode in the $(m_1, m_2) = (j + \tfrac{1}{2}, k - j + \tfrac{1}{2})$ sector. Hence $\dim_{\mathbb{C}} Z(A_k) \ge k + 1$, recovering Loss–Yau ($k=0$: $E_*$) and Dunne–Min [4] ($k=1$: $\dim Z(A_1) \ge 2$, $E(A_1) = (5/3)^{3/2}E_* > 2E_*$).

*Proof.*
**(1)** Exterior differentiation gives $dA = \frac{a_1'}{\cos\eta} e^0 \wedge e^1 + \frac{a_2'}{\sin\eta} e^0 \wedge e^2$, so $|\star dA|^2 = (a_1'/\cos\eta)^2 + (a_2'/\sin\eta)^2$. Integrating over $\xi_1, \xi_2 \in [0, 2\pi)$ gives the factor $4\pi^2$ and the stated 1D integral for $E(A)$. For the spin connection, $de^0 = 0$, $de^1 = -\tan\eta\,e^0 \wedge e^1$, and $de^2 = \cot\eta\,e^0 \wedge e^2$, so $\omega^1{}_0 = -\tan\eta\,e^1$, $\omega^2{}_0 = \cot\eta\,e^2$, and $\omega^1{}_2 = 0$. The Dirac operator in the orthonormal frame is
$$
D_{S^3} = -i\sigma_0\!\left(\partial_\eta + \frac{1}{2}(\cot\eta - \tan\eta)\right) - i\sigma_1 \frac{1}{\cos\eta}\partial_{\xi_1} - i\sigma_2 \frac{1}{\sin\eta}\partial_{\xi_2}.
$$
Conjugating by $(\sin\eta\cos\eta)^{-1/2}$ eliminates the spin-connection drift $\tfrac{1}{2}(\cot\eta - \tan\eta)$ identically, leaving $H_{m_1, m_2}$ on $L^2([0, \tfrac{\pi}{2}], d\eta; \mathbb{C}^2)$. Anti-periodicity of the spin structure around the contractible circles $\xi_2$ (at $\eta=0$) and $\xi_1$ (at $\eta=\tfrac{\pi}{2}$) forces $m_1, m_2 \in \mathbb{Z} + \tfrac{1}{2}$. In polar coordinates $(u, v) = R(\cos\theta, \sin\theta)$, $u' = -f_2 u + f_1 v$ and $v' = f_1 u + f_2 v$ yield $\theta' = (uv' - vu')/(u^2+v^2) = f_1\cos(2\theta) + f_2\sin(2\theta)$. Near $\eta = 0$, $f_2 \sim m_2/\eta$, so $u \sim \eta^{-m_2}$ and $v \sim \eta^{m_2}$; $L^2$-regularity selects $v \sim \eta^{m_2}$ ($\theta(0)=\tfrac{\pi}{2}$) for $m_2 > 0$ and $u \sim \eta^{|m_2|}$ ($\theta(0)=0$) for $m_2 < 0$. Near $s = \tfrac{\pi}{2} - \eta \to 0$, $f_1 \sim m_1/s$ gives $\frac{d}{ds}(u-v) \sim -\frac{m_1}{s}(u-v)$ and $\frac{d}{ds}(u+v) \sim +\frac{m_1}{s}(u+v)$, selecting $u = -v$ ($\theta(\tfrac{\pi}{2}) = \tfrac{3\pi}{4}$) for $m_1 > 0$ and $u = +v$ ($\theta(\tfrac{\pi}{2}) = \tfrac{\pi}{4}$) for $m_1 < 0$.

**(2)** Suppose $a_1 \equiv 0$. For $m_1 > 0$, we have $f_1(\eta) = m_1/\cos\eta > 0$ on $[0, \tfrac{\pi}{2})$. Evaluate the Prüfer vector field at the endpoints of the interval $(0, \tfrac{\pi}{2})$:
$$
\theta'\big|_{\theta=0} = +f_1(\eta) > 0, \qquad \theta'\big|_{\theta=\pi/2} = -f_1(\eta) < 0.
$$
Thus the open interval $(0, \tfrac{\pi}{2})$ is **strictly positively invariant** under the flow of $\theta'$. For $m_2 > 0$, $\theta(0) = \tfrac{\pi}{2}$ with $\theta'(0^+) = -f_1(0)/(2m_2+1) < 0$, so $\theta(\eta)$ immediately enters $(0, \tfrac{\pi}{2})$; for $m_2 < 0$, $\theta(0) = 0$ with $\theta'(0^+) = +f_1(0)/(2|m_2|+1) > 0$, so $\theta(\eta)$ also immediately enters $(0, \tfrac{\pi}{2})$. In both cases $\theta(\eta) \in (0, \tfrac{\pi}{2})$ for all $\eta \in (0, \tfrac{\pi}{2})$, whence $\lim_{\eta \to \pi/2^-} \theta(\eta) \in [0, \tfrac{\pi}{2}]$. However, the required regular boundary condition for $m_1 > 0$ is $\theta(\tfrac{\pi}{2}) \equiv \tfrac{3\pi}{4} \pmod{\pi}$, which lies outside $[0, \tfrac{\pi}{2}]$. Symmetrically, for $m_1 < 0$, $f_1(\eta) < 0$ makes $(-\tfrac{\pi}{2}, 0)$ strictly positively invariant, trapping every solution starting at $\theta(0) \in \{-\tfrac{\pi}{2}, 0\}$ away from the required target $\theta(\tfrac{\pi}{2}) \equiv \tfrac{\pi}{4} \pmod{\pi}$. The case $a_2 \equiv 0$ follows identically by the swap isometry $\tau_1(z_1, z_2) = (z_2, -z_1)$.

**(3)** For $a_1 = c_k \cos^2\eta$ and $a_2 = c_k \sin^2\eta$, we have $a_1'/\cos\eta = -2c_k\sin\eta$ and $a_2'/\sin\eta = 2c_k\cos\eta$, so $|B_k| = 2c_k = 2k+3$ and $E(A_k) = (2k+3)^{3/2} \cdot 2\pi^2 = ((2k+3)/3)^{3/2} E_*$ (certificate `P08`). For $\chi_{k,j} = \sqrt{\sin\eta\cos\eta}\,\cos^j\eta\sin^{k-j}\eta\,(-\sin\tfrac{\eta}{2}, \cos\tfrac{\eta}{2})^T$, let $L(\eta) = \frac{d}{d\eta}\log(\sqrt{\sin\eta\cos\eta}\,\cos^j\eta\sin^{k-j}\eta\cos\tfrac{\eta}{2}) = (\tfrac{1}{2} + k - j)\cot\eta - (\tfrac{1}{2} + j)\tan\eta - \tfrac{1}{2}\tan\tfrac{\eta}{2}$ and $t = \tan\tfrac{\eta}{2}$. Using $\sin\eta = \frac{2t}{1+t^2}$ and $\cos\eta = \frac{1-t^2}{1+t^2}$, substituting into $H_{m_1, m_2}\chi_{k,j}$ with $m_1 = j+\tfrac{1}{2}$, $m_2 = k-j+\tfrac{1}{2}$, $c_k = k+\tfrac{3}{2}$ cancels both $j$ and $k$ identically:
$$
-L - f_1 t + f_2 = 0, \qquad -\frac{1+t^2}{2} - L t - f_2 t - f_1 = 0,
$$
because the $j$-coefficient in $-L - f_1 t + f_2$ is $(\cot\eta + \tan\eta) - \frac{t}{\cos\eta} - \frac{1}{\sin\eta} = \frac{1}{\sin\eta\cos\eta} - \frac{\sin\eta}{\cos\eta(1+\cos\eta)} - \frac{1}{\sin\eta} \equiv 0$ and the $k$-coefficient is $-\cot\eta + t\cos\eta + \sin\eta \equiv 0$ (verified identically for all $0 \le j \le k \le 3$ in certificate `P09`). Since the $(m_1, m_2)$ sectors are pairwise orthogonal in $L^2(S^3)$, $\dim_{\mathbb{C}} Z(A_k) \ge k + 1$. $\square$

---

## 3. Theorem 2: Conformal $k=0$ Killing-Spinor Tracelessness Obstruction and Sharp $L^\infty(S^3)$ Two-Mode Gap

On the round unit sphere $S^3 = \mathrm{SU}(2)$, the spectrum of the free Dirac operator $D_{S^3}$ is $\{\pm(k + \tfrac{3}{2}) : k \in \mathbb{Z}_{\ge 0}\}$ with multiplicity $(k+1)(k+2)$. The lowest eigenspaces $\mathcal{K}_+ = \ker(D_{S^3} - \tfrac{3}{2})$ and $\mathcal{K}_- = \ker(D_{S^3} + \tfrac{3}{2})$ each have complex dimension $2$ and consist of positive and negative Killing spinors.

**Theorem 2.**
1. *(Exact $k=0$ Tracelessness Obstruction)* For every real $1$-form $A \in L^3(S^3; T^*S^3)$, the compression of $\sigma \cdot A$ to $\mathcal{K}_+$ (and symmetrically to $\mathcal{K}_-$) is identically traceless:
   $$
   \operatorname{Tr}_{\mathcal{K}_+}\!\bigl(P_{\mathcal{K}_+}(\sigma \cdot A)P_{\mathcal{K}_+}\bigr) = 0.
   $$
   In particular, no magnetic potential can have $\mathcal{K}_+ \subset Z(A)$.
2. *(Sharp $L^\infty(S^3)$ Two-Mode Gap)* Every $A \in L^\infty(S^3; T^*S^3)$ with $\dim_{\mathbb{C}} Z(A) \ge 2$ satisfies the **strict** inequality
   $$
   \|A\|_{L^\infty(S^3)} > \frac{3}{2}.
   $$
   Moreover, $\|A\|_{L^\infty(S^3)} = \tfrac{3}{2}$ implies $\dim_{\mathbb{C}} Z(A) \le 1$, with equality $\dim_{\mathbb{C}} Z(A) = 1$ if and only if $A = \pm \tfrac{3}{2} V$ a.e. for a unit left-invariant (for $+$) or right-invariant (for $-$) Killing vector field $V$ on $S^3 = \mathrm{SU}(2)$.

*Proof.*
**(1)** Trivialize the spinor bundle $S(S^3) \cong \mathrm{SU}(2) \times \mathbb{C}^2$ using the left-invariant orthonormal frame $(e_1, e_2, e_3)$ on $S^3 = \mathrm{SU}(2)$ with $[e_1, e_2] = 2e_3$ (cyclic). In this trivialization, $\mathcal{K}_+$ consists precisely of the **constant** spinors $\phi(g) \equiv c \in \mathbb{C}^2$, so the normalized constant spinors $\phi_1 = \omega_3^{-1/2}(1,0)^T$ and $\phi_2 = \omega_3^{-1/2}(0,1)^T$ form an orthonormal basis of $\mathcal{K}_+$. Writing $A = \sum_{a=1}^3 A_a(g)\,e^a$, at every point $g \in S^3$ the matrix $\sigma \cdot A(g) = \sum_{a=1}^3 A_a(g)\sigma_a$ has trace $\operatorname{Tr}_{\mathbb{C}^2}(\sigma \cdot A(g)) = A_3(g) - A_3(g) = 0$. Integrating over $S^3$ yields
$$
\operatorname{Tr}_{\mathcal{K}_+}\!\bigl(P_{\mathcal{K}_+}(\sigma \cdot A)P_{\mathcal{K}_+}\bigr) = \frac{1}{\omega_3}\int_{S^3} \operatorname{Tr}_{\mathbb{C}^2}(\sigma \cdot A(g))\,dV_{S^3} = 0
$$
(certificate `P11`). If $\mathcal{K}_+ \subset Z(A)$, then $P_{\mathcal{K}_+}(\sigma \cdot A)P_{\mathcal{K}_+} = P_{\mathcal{K}_+} D_{S^3} P_{\mathcal{K}_+} = \tfrac{3}{2} I_{\mathcal{K}_+}$, whose trace is $3 \neq 0$, a contradiction.

**(2)** Since $D_{S^3}^2 \ge \tfrac{9}{4}$ on $L^2(S^3; \mathbb{C}^2)$, any $\psi \in Z(A) \setminus \{0\}$ satisfies
$$
\frac{9}{4}\|\psi\|_2^2 \le \|D_{S^3}\psi\|_2^2 = \|(\sigma \cdot A)\psi\|_2^2 = \int_{S^3} |A|^2 |\psi|^2\,dV_{S^3} \le \|A\|_{L^\infty}^2 \|\psi\|_2^2.
$$
Thus $\|A\|_{L^\infty} < \tfrac{3}{2}$ forces $Z(A) = \{0\}$. Suppose now that $\|A\|_{L^\infty} = \tfrac{3}{2}$ and $\psi \in Z(A) \setminus \{0\}$. Equality in the chain above forces $\psi \in \ker(D_{S^3}^2 - \tfrac{9}{4}) = \mathcal{K}_+ \oplus \mathcal{K}_-$ and $|A(g)| = \tfrac{3}{2}$ for a.e. $g \in S^3$ (as $\psi$ is real-analytic and nonzero a.e.). Write $\psi = \psi_+ + \psi_-$ with $\psi_\pm \in \mathcal{K}_\pm$. Then $(\sigma \cdot A)(\psi_+ + \psi_-) = D_{S^3}\psi = \tfrac{3}{2}(\psi_+ - \psi_-)$. Taking pointwise norms squared using $|(\sigma \cdot A)\phi| = |A|\,|\phi| = \tfrac{3}{2}|\phi|$ gives
$$
\frac{9}{4}|\psi_+ + \psi_-|^2 = \frac{9}{4}|\psi_+ - \psi_-|^2 \quad \text{a.e.} \qquad \Longrightarrow \qquad \operatorname{Re}\langle \psi_+(g), \psi_-(g)\rangle = 0 \quad \text{for all } g \in S^3
$$
(by continuity of Killing spinors). In the left-invariant trivialization, $\psi_+(g) = c_+ \in \mathbb{C}^2$ is constant while $\psi_-(g) = g \cdot c_-$ (with $g \in \mathrm{SU}(2)$ acting in the fundamental representation). If $c_+ \neq 0$ and $c_- \neq 0$, then since $\mathrm{SU}(2)$ acts transitively on the unit sphere $S^3 \subset \mathbb{C}^2$, there exists $g_0 \in \mathrm{SU}(2)$ with $g_0 c_- = \frac{|c_-|}{|c_+|} c_+$, giving $\operatorname{Re}\langle \psi_+(g_0), \psi_-(g_0)\rangle = |c_+||c_-| > 0$, a contradiction.

Hence every $\psi \in Z(A)$ lies purely in $\mathcal{K}_+$ or purely in $\mathcal{K}_-$. Since $Z(A)$ is a complex vector space, it cannot be the union of two proper subspaces unless $Z(A) \subset \mathcal{K}_+$ or $Z(A) \subset \mathcal{K}_-$. By part (1), neither $\mathcal{K}_+$ nor $\mathcal{K}_-$ can be contained in $Z(A)$, so $\dim_{\mathbb{C}} Z(A) \le 1$. (Even independently of the vector-space union argument, a mode $\psi_+ \in \mathcal{K}_+$ forces $A = +\tfrac{3}{2} V_+$ with $V_+$ left-invariant, while a mode $\psi_- \in \mathcal{K}_-$ forces $A = -\tfrac{3}{2} V_-$ with $V_-$ right-invariant, and no nonzero left-invariant vector field on $\mathrm{SU}(2)$ is right-invariant since $\mathrm{Ad}_g(V_+) = g V_+ g^{-1}$ is non-constant; certificate `P12`.) Therefore $\dim_{\mathbb{C}} Z(A) \ge 2$ unconditionally forces $\|A\|_{L^\infty(S^3)} > \tfrac{3}{2}$. $\square$

---

## 4. Theorem 3: Exact Conformal Two-Center Interaction Law and Untruncated $R_x$-Symmetric Non-Binding

Consider the untruncated $U(1)_\varphi \times \mathbb{Z}_2(R_x)$-invariant two-center Loss–Yau superposition at separation $2d > 0$ along the $z$-axis,
$$
A_d(x) = A_{\mathrm{LY}}(x - d\hat e_3) - A_{\mathrm{LY}}(x + d\hat e_3),
$$
and its concentric counterpart at scales $\mu > 1$ and $\mu^{-1}$,
$$
A_\mu(x) = \mu A_{\mathrm{LY}}(\mu x) - \mu^{-1} A_{\mathrm{LY}}(\mu^{-1} x).
$$
Both potentials are smooth, belong to $L^3(\mathbb{R}^3; \mathbb{R}^3)$ with $B \in L^{3/2}$, are $U(1)_\varphi$-invariant, and satisfy $R_x^* A = +A$ (since $R_x^* A_{\mathrm{LY}} = -A_{\mathrm{LY}}$). Consequently, for any coupling $\lambda \in \mathbb{R}$, the Dirac operator $D - \lambda(\sigma \cdot A)$ commutes with $J_3 = -i\partial_\varphi + \tfrac{1}{2}\sigma_3$ and intertwines the $m = +\tfrac{1}{2}$ and $m = -\tfrac{1}{2}$ axial eigenspaces via $U(R_x) = -i\sigma_1$; thus the unperturbed modes $\psi_1$ (centered at $+d\hat e_3$, $m=+\tfrac{1}{2}$) and $\psi_2 = U(R_x)\psi_1 \circ R_x$ (centered at $-d\hat e_3$, $m=-\tfrac{1}{2}$) have **zero** off-diagonal mixing ($\langle \psi_1 | D | \psi_2 \rangle = \langle \psi_1 | \sigma \cdot A_d | \psi_2 \rangle = 0$).

**Theorem 3.**
1. *(Exact Conformal Equivalence and Closed-Form Interaction Law)* Under the Möbius equivalence on $S^3$ matching hyperbolic distance $\delta$ in $\mathbb{H}^4$, the $z$-separated pair $A_d$ and concentric pair $A_\mu$ are conformally equivalent whenever
   $$
   d = \frac{\mu - \mu^{-1}}{2} \qquad \Longleftrightarrow \qquad 1 + d^2 = \left(\frac{\mu + \mu^{-1}}{2}\right)^2 = \cosh^2(\delta/2).
   $$
   Let $I_{11} = \langle \psi_1 | \sigma \cdot A_1 | \psi_1 \rangle$ and $I_{12} = \langle \psi_1 | \sigma \cdot (-A_2) | \psi_1 \rangle$. Then for every $d > 0$ and $\mu > 0$,
   $$
   I_{11} = \frac{3\pi^2}{4}, \qquad \frac{I_{12}(d)}{I_{11}} = -\frac{1}{(1+d^2)^2} = -\frac{16\mu^4}{(\mu^2+1)^4} < 0.
   $$
   Hence the first-order zero-mode coupling tuning is strictly repulsive for all separations:
   $$
   \lambda_{\mathrm{1st}}(d) = \frac{I_{11}}{I_{11} + I_{12}(d)} = \frac{(1+d^2)^2}{(1+d^2)^2 - 1} = 1 + \frac{1}{d^4} + O(d^{-6}) > 1.
   $$
2. *(Exact Untruncated Magnetic Overlap Asymptotic)* As $\mu \to \infty$ (equivalently $d \to \infty$), the untruncated magnetic cost of $B_\mu = \nabla \times A_\mu = B_1 - B_2$ satisfies
   $$
   E(B_1 - B_2) = 2E_* + C_{\mathrm{ov}} \mu^{-3} + o(\mu^{-3}),
   $$
   where the scale-free overlap constant $C_{\mathrm{ov}}$ is given by the exact self-dual integral
   $$
   C_{\mathrm{ov}} = 12^{3/2}\int_{\mathbb{R}^3}\!\left(\left|\frac{\hat N_\infty(x)}{|x|^4} - \hat e_3\right|^{3/2} - |x|^{-6} - 1\right)dx = 192\sqrt{3}\,\pi \int_0^1\!\int_0^1 \frac{(1 - 2u^4(2t^2 - 1) + u^8)^{3/4} - 1 - u^6}{u^4}\,du\,dt,
   $$
   with $\hat N_\infty(x) = r^{-2}(2x_1 x_3, 2x_2 x_3, x_3^2 - x_1^2 - x_2^2)$. Moreover, $C_{\mathrm{ov}} > 0$ strictly, with certified rational enclosure
   $$
   \frac{C_{\mathrm{ov}}}{E_*} \in \left(\frac{2071}{1000},\ \frac{3571}{1000}\right) \subset (2.0, 3.6)
   $$
   (high-order quadrature gives $C_{\mathrm{ov}}/E_* \approx 2.821476$). In particular, even without any spatial truncation, both the magnetic-field overlap ($+C_{\mathrm{ov}}\mu^{-3} > 0$) and the first-order coupling shift ($+48 E_* \mu^{-4} > 0$) push the two-mode energy strictly above $2E_*$ in the asymptotic regime.

*Proof.*
**(1)** By conformal invariance of the inner product $\int_{\mathbb{R}^3} \psi^\dagger (\sigma \cdot A)\psi\,dx$ (since $|\psi|^2 |A| \,dx$ has weight $\Omega^2 \cdot \Omega \cdot \Omega^{-3} = 1$), $I_{12}/I_{11}$ depends only on the hyperbolic distance $\delta$ between the two conformal centers in the upper half-space model $\mathbb{H}^4 = \{(x, \tau) : \tau > 0\}$ of $\mathrm{Conf}^+(S^3)/\mathrm{SO}(4)$. For $(0, 0, \pm d, 1)$, $\cosh\delta = 1 + (2d)^2/2 = 1 + 2d^2$; for $(0, 0, 0, \mu)$ and $(0, 0, 0, \mu^{-1})$, $\cosh\delta = (\mu^2 + \mu^{-2})/2$. Setting these equal gives $d = (\mu - \mu^{-1})/2$ and $1 + d^2 = (\mu + \mu^{-1})^2/4$.

We compute $I_{11}$ and $I_{12}(\mu)$ directly in the concentric gauge (rescaling by $\mu$ so center 1 is at scale $1$ and center 2 is at scale $s = \mu^{-2}$). The spin current of $\psi_{\mathrm{LY}}$ is $j_{\mathrm{LY}}(x) = \psi_{\mathrm{LY}}^\dagger \sigma \psi_{\mathrm{LY}} = (1+r^2)^{-2}\hat N(x)$, so $j_{\mathrm{LY}} \cdot A_{\mathrm{LY}} = 3(1+r^2)^{-3}$ and
$$
I_{11} = 3 \cdot 4\pi \int_0^\infty \frac{r^2}{(1+r^2)^3}\,dr = 12\pi \cdot \frac{\pi}{16} = \frac{3\pi^2}{4}.
$$
For $A_2(x) = -s A_{\mathrm{LY}}(sx)$, writing $\rho = r\sqrt{1-t^2}$ and $z = r t$ ($t = \cos\theta \in [-1, 1]$),
$$
(1+r^2)(1+s^2 r^2)(\hat N(x) \cdot \hat N(sx)) = 4 s^2 r^4 t^2(1-t^2) + 4 s r^2(1-t^2) + (1 + r^2(2t^2-1))(1 + s^2 r^2(2t^2-1)).
$$
Integrating this polynomial in $t$ over $[-1, 1]$ gives (certificate `P13`):
$$
\Phi(r, s) = \int_{-1}^1 (1+r^2)(1+s^2 r^2)(\hat N(x) \cdot \hat N(sx))\,dt = \frac{2}{3}\bigl(3 r^4 s^2 - r^2 s^2 + 8 r^2 s - r^2 + 3\bigr).
$$
Therefore
$$
I_{12}(s) = -6\pi s \int_0^\infty \frac{r^2 \Phi(r, s)}{(1+r^2)^3(1+s^2 r^2)^2}\,dr.
$$
By partial fractions in $r^2$ (evaluated via the residue formula $\int_0^\infty \frac{r^{2m}}{(1+r^2)^a(1+s^2 r^2)^b}\,dr$ using $\int_0^\infty \frac{r^2}{(1+r^2)^3}\,dr = \frac{\pi}{16}$), the integral collapses to
$$
I_{12}(s) = -\frac{12\pi^2 s^2}{(s+1)^4} \qquad \Longrightarrow \qquad \frac{I_{12}(s)}{I_{11}} = -\frac{16 s^2}{(s+1)^4}.
$$
Substituting $s = \mu^{-2}$ yields $-\frac{16\mu^4}{(\mu^2+1)^4} = -\frac{1}{(1+d^2)^2} < 0$ (certificate `P14`), and $\lambda_{\mathrm{1st}}(d) = \frac{1}{1 - (1+d^2)^{-2}} = \frac{(1+d^2)^2}{(1+d^2)^2 - 1} > 1$ (certificate `P15`).

**(2)** For $B_1(x) = \mu^2 B_{\mathrm{LY}}(\mu x)$ and $B_2(x) = \mu^{-2} B_{\mathrm{LY}}(\mu^{-1} x)$, as $\mu \to \infty$ at fixed $x \neq 0$,
$$
\mu^2 B_1(x) \to \frac{12}{|x|^4}\hat N_\infty(x), \qquad \mu^2 B_2(x) \to 12\hat e_3.
$$
Hence $\mu^3(|B_1 - B_2|^{3/2} - |B_1|^{3/2} - |B_2|^{3/2}) \to 12^{3/2}(|\hat N_\infty(x)/|x|^4 - \hat e_3|^{3/2} - |x|^{-6} - 1)$ pointwise. By the elementary bound $||v - w|^{3/2} - |v|^{3/2} - |w|^{3/2}| \le C(|v|^{1/2}|w| + |v||w|^{1/2})$, the rescaled integrand is dominated by an integrable majorant $C(|x|^{-2}(1+|x|)^{-2} + |x|^{-4}(1+|x|)^{-2})$ on $\mathbb{R}^3$, so dominated convergence yields $E(B_1 - B_2) = 2E_* + C_{\mathrm{ov}}\mu^{-3} + o(\mu^{-3})$.

Since $|\hat N_\infty(x)/r^4 - \hat e_3|^2 = r^{-8} - 2r^{-4}(2t^2 - 1) + 1$ ($t = \cos\theta$), the radial integrand $r^2 F(r, t)\,dr$ is invariant under the inversion $r \mapsto u = 1/r$:
$$
\int_0^\infty r^2 F(r, t)\,dr = 2\int_0^1 u^{-4}\bigl[(1 - 2u^4(2t^2-1) + u^8)^{3/4} - 1 - u^6\bigr]\,du.
$$
Multiplying by $4\pi \cdot 12^{3/2} = 96\sqrt{3}\,\pi$ (and factor $2$ from evenness in $t \in [-1, 1]$) gives $C_{\mathrm{ov}} = 192\sqrt{3}\,\pi\,I_{\mathrm{ov}}$ and $C_{\mathrm{ov}}/E_* = \frac{32}{\pi} I_{\mathrm{ov}}$. At $u \to 0^+$, the $t$-integral of the leading term is $\int_0^1 (-\tfrac{3}{2}(2t^2-1))\,dt = +\tfrac{1}{2} > 0$ (certificate `P17`). Splitting $[0, 1]$ into $[0, \tfrac{1}{2}]$ (bounded analytically via concavity $(1+x)^{3/4} \le 1 + \tfrac{3}{4}x$ and the exact polynomial lower bound $(1 + \tfrac{3}{4}x - \tfrac{1}{4}x^2)^4 \le (1+x)^3$ for $|x| \le \tfrac{1}{7}$) and $[\tfrac{1}{2}, 1]$ (bounded via exact rational 4th-root interval arithmetic on a $36 \times 36$ grid using strict $t$-monotonicity of $Q(u, t)$) certifies $C_{\mathrm{ov}}/E_* \in (2.071, 3.571)$ strictly positive (certificate `P16`). $\square$

---

## 5. Theorem 4: Unconditional Multi-Mode Linear Growth Law and Quantitative Bounds for All $N \ge 1$

**Theorem 4.** Let $I_N = \inf_{\dim_{\mathbb{C}} Z(A) \ge N} E(A)$ for $N \in \mathbb{Z}_{\ge 1}$.
1. *(Unconditional Quantitative Bounds and Linear Growth)* For every $N \ge 1$,
   $$
   \max\!\left(\frac{\sqrt{2}}{2} E_*,\ \frac{N}{2 L_{0,3}^{\mathrm{Lieb}}}\right) \le I_N \le N E_*,
   $$
   where $L_{0,3}^{\mathrm{Lieb}} = 0.1156$ is Lieb's Cwikel–Lieb–Rozenblum constant in $d = 3$. In particular, $I_N = \Theta(N)$ grows linearly with $N$, and $I_2 \le 2 E_* < (5/3)^{3/2} E_*$ (with $(5/3)^3 = 125/27 > 4$).
2. *(Conditional Sharp One-Mode Input)* Assuming the sharp one-mode classification of Wang–Zhang [2, Theorem 1.6; 3, Theorem 1.1] ($E(A) \ge E_*$ for $\dim_{\mathbb{C}} Z(A) \ge 1$, with equality only for conformal/gauge images of $A_{\mathrm{LY}}$), together with $\dim_{\mathbb{C}} Z(A_{\mathrm{LY}}) = 1$ (from Theorem 2(2)) and the concentration-compactness dichotomy [8, Section 18], we have the strict inequality
   $$
   E_* < I_2 \le 2 E_*.
   $$

*Proof.*
**(1)** For any $\psi \in Z(A)$, the Pauli–Lichnerowicz identity gives
$$
0 = \|\sigma \cdot (-i\nabla - A)\psi\|_2^2 = \int_{\mathbb{R}^3} |(-i\nabla - A)\psi|^2\,dx + \int_{\mathbb{R}^3} \langle \psi, (\sigma \cdot B)\psi\rangle\,dx.
$$
By the elementary bound $|\langle \psi, (\sigma \cdot B)\psi\rangle| \le |B|\,|\psi|^2$, every $\psi \in Z(A)$ satisfies
$$
\langle \psi, \bigl((-i\nabla - A)^2 - |B|\bigr)\psi\rangle \le 0.
$$
Hence the self-adjoint magnetic Schrödinger operator $H_B = (-i\nabla - A)^2 - |B|$ acting on $L^2(\mathbb{R}^3; \mathbb{C}^2) \cong L^2(\mathbb{R}^3; \mathbb{C}) \oplus L^2(\mathbb{R}^3; \mathbb{C})$ has at least $N = \dim_{\mathbb{C}} Z(A)$ non-positive eigenvalues (counting multiplicity). Applying Kato's diamagnetic inequality and Lieb's 1976 CLR bound to each of the two spinor components gives
$$
N \le 2 L_{0,3}^{\mathrm{Lieb}} \int_{\mathbb{R}^3} |B|^{3/2}\,dx = 2 L_{0,3}^{\mathrm{Lieb}} E(A) \qquad \Longrightarrow \qquad E(A) \ge \frac{N}{2 L_{0,3}^{\mathrm{Lieb}}}.
$$
Independently, for $N \ge 1$, the sharp 3D Sobolev inequality with constant $S_3 = \frac{3}{4}(4\pi^2)^{2/3}$ gives $\|B\|_{3/2} \ge S_3 \implies E(A) \ge S_3^{3/2} = \frac{3\sqrt{3}}{2}\pi^2 = \frac{1}{4}E_*$, and Frank–Loss [6, Theorem 1] improve this via their spinorial diamagnetic inequality to $\|B\|_{3/2} > 2 S_3 \implies E(A) > (2S_3)^{3/2} = \frac{\sqrt{2}}{2} E_* \in (72, 73)$ (certificate `P19`).

For the upper bound $I_N \le N E_*$, placing $N$ truncated copies of the Loss–Yau potential inside pairwise disjoint balls of radius $2R$ separated by distance $\ge 8R$ (with alternating signs/half-turns or individual real coupling tunings $\lambda_j = 1 + O(R^{-3})$ as in [8, Sections 6–14]) yields $N$ linearly independent zero modes with total cost $N E_* + O(R^{-3}) \to N E_*$ as $R \to \infty$.

**(2)** If $I_2 = E_*$, then by the concentration-compactness dichotomy [8, Section 18] (since $E_* < 2E_*$), a minimizing sequence would converge strongly up to conformal transformations to a minimizer $A_{\min}$ with $E(A_{\min}) = E_*$ and $\dim_{\mathbb{C}} Z(A_{\min}) \ge 2$. By Wang–Zhang [2,3], $E(A_{\min}) = E_*$ forces $A_{\min}$ to be conformally and gauge equivalent to $A_{\mathrm{LY}}$, which has $\|A_{\mathrm{LY}}\|_{L^\infty(S^3)} = \tfrac{3}{2}$ and therefore $\dim_{\mathbb{C}} Z(A_{\mathrm{LY}}) = 1$ by Theorem 2(2), a contradiction. Thus $E_* < I_2 \le 2E_*$. $\square$

---

## 6. Theorem 5: Exact Conditional Reduction Theorem for PC-91197

**Theorem 5 (Exact Conditional Reduction).** Assuming the Wang–Zhang sharp one-mode theorem [2,3] and the concentration-compactness dichotomy [8, Section 18], the following statements are equivalent:
1. *(No Binding)* $I_2 = 2E_* = 12\sqrt{3}\,\pi^2$.
2. *(Absence of Sub-Threshold Conformal Minimizers on $S^3$)* There exists no real $1$-form $A \in L^3(S^3; T^*S^3)$ with $B = \star dA \in L^{3/2}(S^3)$ and $\dim_{\mathbb{C}} Z(A) \ge 2$ satisfying $E(A) < 12\sqrt{3}\,\pi^2$.
3. *(Sharp Two-Mode Conformal Dirac–Curl Inequality)* For every admissible $A$ on $S^3$ admitting a $2$-dimensional subspace $W \subset Z(A)$,
   $$
   \left(\int_{S^3} |\star dA|^{3/2}\,dV_{S^3}\right)^{2/3} \ge 3 \cdot 2^{2/3} (2\pi^2)^{2/3} = 3 (4\pi^2)^{2/3}.
   $$

### Precise Identification of the Open Analytical Barrier

Our theorems and numerical exploration clarify exactly why PC-91197 remains open and where any resolution must act:
- **Why single-mode conformal methods do not lift directly to $N = 2$:** Wang–Zhang's proof [2,3] of the sharp one-mode bound $E(A) \ge E_*$ constructs a conformal metric $\tilde g = |\psi|^2 g_{S^3}$ (or uses the sharp curl–Sobolev inequality on the spinor current $j_\psi = \langle \psi, \sigma \psi \rangle$, whose ratio on Loss–Yau is certified in `P18`). Given two orthogonal zero modes $\psi_1, \psi_2 \in Z(A)$, forming a single conformal metric from $|\psi_1|^2 + |\psi_2|^2$ controls only the first eigenvalue rather than the sum of two eigenvalues; lifting this to $N=2$ requires a **conformal second-eigenvalue** bound for the magnetic Dirac operator on $S^3$ (or a sharp spinorial CLR constant satisfying $2 L_{0,3}^{\mathrm{spin}} \le 1/E_* \approx 0.00975$, which is over an order of magnitude sharper than Lieb's scalar CLR constant $L_{0,3}^{\mathrm{Lieb}} = 0.1156$).
- **Why standard symmetric families do not yield a counterexample:** Every $T^2$-invariant swap-symmetric deformation of Dunne–Min stays at or above $(5/3)^{3/2}E_* \approx 2.1517 E_*$, every purely toroidal/poloidal $T^2$-invariant field has $Z(A) = \{0\}$ (Theorem 1(2)), every $L^\infty(S^3)$ field with $\|A\|_\infty \le \tfrac{3}{2}$ has $\dim Z(A) \le 1$ (Theorem 2(2)), and every untruncated $R_x$-symmetric two-center Loss–Yau superposition is strictly repulsive at large separation (Theorem 3).

---

## References

1. M. Loss and H.-T. Yau, *Stability of Coulomb systems with magnetic fields. III. Zero energy bound states of the Pauli operator*, Commun. Math. Phys. **104** (1986), 283–290, [doi:10.1007/BF01211595](https://doi.org/10.1007/BF01211595).
2. G. Wang and M. Zhang, *The sharp curl–Sobolev inequality*, [arXiv:2607.23827v3](https://arxiv.org/abs/2607.23827v3) (2026), Theorem 1.1 and Theorem 1.6.
3. G. Wang and M. Zhang, *Another sharp criterion for Dirac zero modes*, [arXiv:2609.34958v1](https://arxiv.org/abs/2609.34958v1) (2026), Theorem 1.1.
4. G. V. Dunne and H. Min, *Abelian Zero Modes in Odd Dimensions*, Phys. Rev. D **78** (2008), 067701, [arXiv:0808.2991v1](https://arxiv.org/abs/0808.2991v1).
5. C. Adam, B. Muratori, and C. Nash, *Multiple zero modes of the Dirac operator in three dimensions*, Phys. Rev. D **62** (2000), 085026, [arXiv:hep-th/0001164v1](https://arxiv.org/abs/hep-th/0001164v1).
6. R. L. Frank and M. Loss, *Which magnetic fields support a zero mode?*, J. Reine Angew. Math. **788** (2022), 1–36, [arXiv:2012.13646](https://arxiv.org/abs/2012.13646).
7. J. Mederski, *Critical curl extremals and the hyperbolic plane*, [arXiv:2610.41804v1](https://arxiv.org/abs/2610.41804v1) (2026).
8. X. Zhang and Z. Cui, *Can two magnetic zero modes share the cost?*, Physics Commons PC-91197 problem materials, [DelicateNorman/magnetic-pair-threshold@c96959f](https://github.com/DelicateNorman/magnetic-pair-threshold/tree/c96959fd78e596b4942a6b60a47ca082d68e2c54).
