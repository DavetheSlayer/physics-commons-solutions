# Partial Progress on PC-91195: Structural Bounds, Pair-Potential Ising/Hard-Core Gadgets, a Local Double-Well Energy Barrier, and a Cryptographic Separation

## 0. Setup and Notation

We follow the exact specification of Physics Commons **PC-91195** (Issue #10319). Fix rational parameters $\theta = (\rho, \kappa, \ell, r_c, B_2) \in \mathbb{Q}_{>0}^5$ with $\rho = p/q$ ($\gcd(p,q)=1$) and let $m \in q\mathbb{Z}_{>0}$ with $m > 2 r_c$, $N = N_m = \rho m^3$ homonuclear diatomic molecules in the 3D torus $\mathbb{T}_m^3 = (\mathbb{R}/m\mathbb{Z})^3$.

Each molecule $i \in \{1,\dots,N\}$ has atom positions $r_{i,1}, r_{i,2} \in \mathbb{T}_m^3$, equivalently parameterized via the unit-Jacobian linear change of variables
$$R_i = \frac{r_{i,1} + r_{i,2}}{2} \in \mathbb{T}_m^3, \qquad b_i = r_{i,1} - r_{i,2} \in \mathbb{R}^3, \qquad r_{i,1} = R_i + \frac{1}{2} b_i \bmod m, \quad r_{i,2} = R_i - \frac{1}{2} b_i \bmod m.$$
The admissible pair-potential class $\mathcal{V}_{\mathrm{rat}}(r_c, B_2)$ consists of $C^3$-smooth, compactly supported potentials
$$v(s) = \sum_{j=4}^6 c_j \left(1 - \frac{s}{r_c^2}\right)_+^j, \qquad c_j \in \mathbb{Q}, \quad \max_{4 \le j \le 6} |c_j| \le B_2.$$
The potential energy is
$$U_N(R, b) = \sum_{i=1}^N u_{\mathrm{bond}}(b_i) + \sum_{1 \le i < j \le N} \sum_{a,c \in \{1,2\}} v\bigl(d_{\mathbb{T}_m^3}(r_{i,a}, r_{j,c})^2\bigr), \qquad u_{\mathrm{bond}}(b_i) = \frac{\kappa}{4\ell^2}(\|b_i\|_2^2 - \ell^2)^2.$$
The canonical equilibrium distribution is $\pi_N(dR, db) = Z_N^{-1} e^{-U_N(R,b)}\,dR\,db$ with CG marginal $p_{R,N}(R) = \int_{\mathbb{R}^{3N}} \pi_N(R, b)\,db$ and conditional backmapping fiber $p_N(b \mid R) = \pi_N(R, b)/p_{R,N}(R)$.

In $(R, b)$ coordinates, the atomic Euclidean gradient satisfies
$$\|\nabla_r f\|_2^2 = \frac{1}{2}\|\nabla_R f\|_2^2 + 2\|\nabla_b f\|_2^2.$$
Diffusive equilibrium $\mathrm{LSI}(\rho_0/m^2)$ means that for every smooth $f$,
$$\operatorname{Ent}_{\pi_N}(f^2) \le \frac{2 m^2}{\rho_0}\,\mathbb{E}_{\pi_N}\bigl[\|\nabla_r f\|_2^2\bigr] = \frac{2 m^2}{\rho_0}\,\mathbb{E}_{\pi_N}\!\left[\frac{1}{2}\|\nabla_R f\|_2^2 + 2\|\nabla_b f\|_2^2\right].$$

---

## 1. Theorem 1: Exact Symmetries, LSI Contraction/Splitting, and Repulsive Correlation & Bond-Tail Domination

**Theorem 1.** *Let $\theta \in \mathbb{Q}_{>0}^5$ and $v \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$.*
1. *(Exact local $\mathbb{Z}_2^N$ gauge symmetry).* For every $\sigma = (\sigma_1, \dots, \sigma_N) \in \{\pm 1\}^N$, $U_N(R, \sigma \odot b) = U_N(R, b)$ identically. Consequently, every odd bond moment vanishes under every conditional fiber $p_N(\cdot \mid R)$, and the leading nonvanishing orientational order parameter is the traceless quadrupole $Q_i = b_i b_i^\top - \frac{1}{3}\|b_i\|_2^2 I_3$.
2. *(Exact CG marginal LSI contraction and averaged $R$-independent fiber LSI).* If $\pi_N$ satisfies $\mathrm{LSI}(\rho_0/m^2)$, then:
   - The CG marginal $p_{R,N}$ satisfies exact $\mathrm{LSI}(2\rho_0/m^2)$:
     $$\operatorname{Ent}_{p_{R,N}}(g^2) \le \frac{m^2}{\rho_0}\,\mathbb{E}_{p_{R,N}}[\|\nabla_R g\|_2^2]$$
     for all smooth $g: (\mathbb{T}_m^3)^N \to \mathbb{R}$, with the factor $2$ sharp at $v \equiv 0$.
   - For every smooth $R$-independent observable $h: (\mathbb{R}^3)^N \to \mathbb{R}$,
     $$\mathbb{E}_{p_{R,N}}\bigl[\operatorname{Ent}_{p_N(\cdot \mid R)}(h^2)\bigr] + \operatorname{Ent}_{p_{R,N}}\bigl(\mathbb{E}[h^2 \mid R]\bigr) \le \frac{4 m^2}{\rho_0}\,\mathbb{E}_{\pi_N}[\|\nabla_b h\|_2^2].$$
     In particular, any conditional slow mode whose fiber LSI constant violates $\Omega(\rho_0/m^2)$ on a set of $R$ of non-negligible $p_{R,N}$-measure must be **quenched** ($R$-dependent, carrying nonvanishing $\frac{1}{2}\|\nabla_R f\|_2^2$ Dirichlet energy).
3. *(Exact pair integral and unconstrained repulsive $k$-point correlation & bond-tail domination).* For any $v \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$,
   $$I_v := \int_{B(0, r_c)} v(\|x\|_2^2)\,dx = 4\pi r_c^3 \left(\frac{128}{3465}\,c_4 + \frac{256}{9009}\,c_5 + \frac{1024}{45045}\,c_6\right).$$
   If $v \ge 0$ everywhere (repulsive), then for every $m > 2 r_c$, every $1 \le k \le N$, and every $(x_1,\dots,x_k) \in (\mathbb{T}_m^3)^k$,
   $$\rho^{(k)}(x_1, \dots, x_k) \le \bigl(\rho\,e^{4\rho I_v}\bigr)^k,$$
   and the equilibrium single-bond marginal satisfies the exact pointwise bound
   $$p_{\pi_N}(b_1) \le e^{4\rho I_v}\,p_{\mathrm{bond}}(b_1), \qquad p_{\mathrm{bond}}(b) = Z_{\mathrm{bond}}^{-1} e^{-u_{\mathrm{bond}}(b)}.$$
   By Markov's inequality over $R \sim p_{R,N}$ and a union bound over $i \in \{1,\dots,N\}$, for at least $7/8$ of equilibrium draws $R \sim p_{R,N}$ the conditional bond tail outside $\max_i \|b_i\|_2 \le R_{\mathrm{loc}}$ is $\le 2^{-k-3}$, where $R_{\mathrm{loc}} = O\bigl((\log(N_m 2^k) + \rho I_v)^{1/4}\bigr)$ (sharpening the worst-case bound $\bar R = O(N_m^{1/2})$).

### Proof of Theorem 1
1. Flipping $b_i \mapsto -b_i$ swaps $r_{i,1} \leftrightarrow r_{i,2}$ and preserves $\|b_i\|_2^2$. Since the pair potential sums symmetrically over $a, c \in \{1,2\}$, $U_N(R, \sigma \odot b) = U_N(R, b)$. Odd moments in $b_i$ reverse sign under $\sigma_i = -1$, hence vanish under $p_N(\cdot \mid R)$.
2. For $M_0 = (\frac{1}{2}, \frac{1}{2})$ and $B_0 = (1, -1)$, direct calculation gives $M_0 M_0^\top = \frac{1}{2}$, $B_0 B_0^\top = 2$, $M_0 B_0^\top = 0$, and $\det\binom{M_0}{B_0} = -1$. Testing $\mathrm{LSI}(\rho_0/m^2)$ on $f(R, b) = g(R)$ yields $\nabla_b f = 0$ and $\|\nabla_r f\|_2^2 = \frac{1}{2}\|\nabla_R g\|_2^2$, giving $\operatorname{Ent}_{p_{R,N}}(g^2) \le \frac{m^2}{\rho_0}\mathbb{E}[\|\nabla_R g\|_2^2]$, i.e. $\mathrm{LSI}(2\rho_0/m^2)$. Testing on $f(R, b) = h(b)$ yields $\nabla_R f = 0$, $\|\nabla_r f\|_2^2 = 2\|\nabla_b h\|_2^2$, and applying the exact entropy decomposition $\operatorname{Ent}_{\pi_N}(h^2) = \mathbb{E}_{p_{R,N}}[\operatorname{Ent}_{p_N(\cdot\mid R)}(h^2)] + \operatorname{Ent}_{p_{R,N}}(\mathbb{E}[h^2 \mid R])$ yields the second inequality.
3. Passing to spherical coordinates $x = r_c u \omega$ ($u \in [0,1]$, $\omega \in \mathbb{S}^2$),
   $$\int_{B(0,r_c)} (1 - \|x\|_2^2/r_c^2)^j\,dx = 4\pi r_c^3 \int_0^1 u^2 (1 - u^2)^j\,du.$$
   Expanding $(1 - u^2)^j = \sum_{k=0}^j (-1)^k \binom{j}{k} u^{2k}$ and integrating termwise gives exact rationals $\frac{128}{3465}$ ($j=4$), $\frac{256}{9009}$ ($j=5$), and $\frac{1024}{45045}$ ($j=6$).

   Now suppose $v \ge 0$. For $S = \{1,\dots,k\}$, write $U_N = U_{S^c} + U_S + W_{S, S^c}$ where $U_S \ge 0$ and $W_{S, S^c} \ge 0$. Drop $U_S + W_{S, S^c} \ge 0$ in the numerator of the $k$-point correlation $\rho^{(k)}(x_1,\dots,x_k)$ (and in $p_{\pi_N}(b_1)$ for $k=1$). In the denominator $Z_N$, condition on $(R_{S^c}, b_{S^c})$ and $b_S$, and apply Jensen's inequality over the uniform distribution of $R_S \in (\mathbb{T}_m^3)^k$:
   $$\frac{1}{m^{3k}}\int_{(\mathbb{T}_m^3)^k} e^{-U_S - W_{S, S^c}}\,dR_S \ge \exp\!\left(-\frac{1}{m^{3k}}\int_{(\mathbb{T}_m^3)^k} (U_S + W_{S, S^c})\,dR_S\right).$$
   For any pair $(i, j)$ with $i \in S$ and fixed $b_i, b_j$, as $R_i$ varies uniformly over $\mathbb{T}_m^3$ (with $m > 2 r_c$), each of the $4$ atom-atom displacements $r_{i,a} - r_{j,c} \bmod m$ is uniform on $\mathbb{T}_m^3$, so its integral of $v(d_{\mathbb{T}_m^3}(\cdot,0)^2)$ is identically $I_v / m^3$. Summing over $i \in S$ and $j \neq i$ gives $\frac{1}{m^{3k}}\int (U_S + W_{S, S^c})\,dR_S \le k \cdot \frac{4(N-1) I_v}{m^3} \le 4 k \rho I_v$. Therefore $Z_N \ge e^{-4 k \rho I_v} m^{3k} Z_{\mathrm{bond}}^k Z_{N-k}$, yielding $\rho^{(k)}(x_1,\dots,x_k) \le \frac{N!}{(N-k)! m^{3k}} e^{4 k \rho I_v} \le (\rho e^{4\rho I_v})^k$ and $p_{\pi_N}(b_1) \le e^{4\rho I_v} p_{\mathrm{bond}}(b_1)$. Applying Markov's inequality to $R \mapsto \mathbb{P}_{p_N(\cdot \mid R)}(\max_i \|b_i\|_2 > R_{\mathrm{loc}})$ completes the proof. $\square$

---

## 2. Theorem 2: Exact Unconditional Cage-Repulsion Inequality & Unified Pair-Potential Ising/Hard-Core Gadget Family in $\mathcal{V}_{\mathrm{rat}}(r_c, B_2)$

**Lemma 2.1 (Exact Unconditional Cage-Repulsion Identity).** *For any point $x \in \mathbb{R}^3$ and any molecule $(R_j, b_j)$ with atoms $r_{j,1} = R_j + \frac{1}{2}b_j$, $r_{j,2} = R_j - \frac{1}{2}b_j$,*
$$\min_{c \in \{1,2\}} \|x - r_{j,c}\|_2^2 = \|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2 - |(x - R_j)\cdot b_j| \le \|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2.$$
*In particular, the upper bound $\|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2$ is completely independent of the orientation of $b_j$.*

*Proof.* Expanding $\|(x - R_j) \mp \frac{1}{2}b_j\|_2^2 = \|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2 \mp (x - R_j)\cdot b_j$ and taking the minimum over the sign $\mp$ gives $-|(x - R_j)\cdot b_j| \le 0$. $\square$

**Theorem 2.** *Fix $\ell = 1$ and $v(s) = c_4(1 - s/r_c^2)_+^4 \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$ ($c_4 > 0$). Let $u_+ = (\frac{119}{169}, \frac{120}{169}, 0)$ and $u_- = (\frac{119}{169}, -\frac{120}{169}, 0)$ (exact Pythagorean unit vectors, $119^2 + 120^2 = 169^2$).*

1. *(Zero-$U_{\mathrm{cc}}$ unified gadget family at $r_c = 3$, $\delta = \frac{1}{100}$).* Place a spin molecule at $O = (0,0,0)$ and three cage molecules at
   $$c_x = \left(-\frac{10}{3}, 0, 0\right), \qquad c_y = \left(0, -\frac{10}{3}, 0\right), \qquad c_z = (0, 0, -3).$$
   - *(Mutual cage non-interaction).* Every pair of cages satisfies $\|c_i - c_j\|_2^2 > (r_c + 1 + \delta)^2 = \frac{160801}{10000}$, so $U_{\mathrm{cc}} \equiv 0$ identically whenever all bond lengths satisfy $\|b_i\|_2 \le 1 + \delta$.
   - *(Exact zero-energy witnesses).* With $b_{c_x} = b_{c_y} = (0,0,1)$ and $b_{c_z} = (1,0,0)$, both $u_+$ and $u_-$ satisfy $\min_{a,c} \|r_{0,a} - r_{c_k,c}\|_2^2 > 9 = r_c^2$ (exact zero pair energy).
   - *(Unconditional two-cone confinement).* Whenever $\|b_0\|_2 \in [1-\delta, 1+\delta]$ and $\|b_{c_k}\|_2 \le 1+\delta$, Lemma 2.1 implies:
     - If $|u_{0,z}| \ge \frac{1}{4}$, then $s(b_0, c_z) \le 9 + \frac{(1+\delta)^2}{2} - (1-\delta)\cdot 3 \cdot \frac{1}{4} < 9$;
     - If $\max(|u_{0,x}|, |u_{0,y}|) \ge \frac{4}{5}$, then $\min(s(b_0, c_x), s(b_0, c_y)) \le \frac{100}{9} + \frac{(1+\delta)^2}{2} - (1-\delta)\cdot \frac{10}{3} \cdot \frac{4}{5} < 9$.
     Hence every zero-energy configuration lies in two disconnected $\mathbb{Z}_2$-symmetric cones $B_+, B_-$ where $|u_{0,z}| < \frac{1}{4}$ and $|u_{0,x}|, |u_{0,y}| \in (\frac{54}{100}, \frac{4}{5})$, separated by the hypersurface $\Sigma = \{b_{0,x} b_{0,y} = 0\}$ on which $v > 0$ unconditionally.
   - *(Isolated FM, Field, and HC gadgets at $r_c = 3$; each is checked separately, without assembling them into a graph embedding.)* 
     - **FM edge** at $R_{\mathrm{FM}} = (\frac{11}{3}, 0, 0)$: $s(u_+, u_+) > 9$ (zero energy), $s(u_+, u_-) < 9$ (strict clash).
     - **Field cage** at $R_F = (-\frac{23}{10}, \frac{23}{10}, 0)$ with witness $b_F = (0,0,1)$ (on a host spin with cages $(\frac{10}{3},0,0), (0,-\frac{10}{3},0), (0,0,3)$, all at distance$^2 > \frac{160801}{10000}$ from $R_F$): $s(u_+, b_F) > 9$ (zero energy), while $u_-$ clashes unconditionally ($s \le \|-\frac{1}{2}u_- - R_F\|_2^2 + \frac{1}{4} < 9$).
     - **Hard-Core (MIS) edge** at $R_{\mathrm{HC}} = (\frac{5}{2}, \frac{5}{2}, 0)$ (at distance$^2 > \frac{160801}{10000}$ from $c_x, c_y, c_z$): $s(u_+, u_+) < 9$ (strict clash), while $s(u_+, u_-), s(u_-, u_+), s(u_-, u_-) > 9$ (exact zero energy). Moreover, $E_{\mathrm{HC}}(+,+) / E_F(-) = \frac{222760990594140625}{19281877051469922} > 11.5 > 10$.

2. *(Shared-cage 2D slab at $r_c = 1$, $d = \frac{3}{2}$, $z_c = \frac{7}{10}$, $\delta = \frac{1}{500}$: local inequalities only.)* Place spins at $(id, jd, 0)$ and shared cages at $((i+\frac{1}{2})d, jd, +z_c)$ and $(id, (j+\frac{1}{2})d, -z_c)$. The vectors $b_{c_x} = (\pm\frac{15}{17}, 0, -\frac{8}{17})$ and $b_{c_y} = (0, \pm\frac{15}{17}, \frac{8}{17})$ ($15^2 + 8^2 = 17^2$) are **one-sided** witnesses: each gives zero pair energy with both $u_+$ and $u_-$ for the spin on one side of that cage, but not for the spin on the other side. For the cage at $(\frac{3}{4},0,\frac{7}{10})$, the vector $(\frac{15}{17},0,-\frac{8}{17})$ gives $s = \frac{1152293}{1149200} > 1$ with the spin at $(0,0,0)$ and $s = \frac{395173}{1149200} < 1$ with the spin at $(\frac{3}{2},0,0)$, for both $u_+$ and $u_-$; the vector $(-\frac{15}{17},0,-\frac{8}{17})$ exchanges the two sides. For the cage at $(0,\frac34,-\frac7{10})$ between $(0,0,0)$ and $(0,\frac32,0)$, the corresponding values are $\frac{1150193}{1149200}>1$ and $\frac{393073}{1149200}<1$.

   *No shared zero-energy cage.* Fix the cage at $C = (\frac{3}{4},0,\frac{7}{10})$. There is no unit vector $b_c$ for which this cage has zero pair energy with the spin at $(0,0,0)$ and with the spin at $(\frac{3}{2},0,0)$, when each of these spins is allowed to be either $u_+$ or $u_-$. The same holds for the cages between spins along $y$.

   Every spin with $\|b_v\|_2 \in [1-\delta, 1+\delta]$ and $\|b_c\|_2 \le 1+\delta$ outside the cones $B_+, B_-$ ($|u_z| < \frac{1}{20}$, $|u_x|,|u_y| \in (\frac{663}{1000}, \frac{56}{75})$) pays strict cage energy ($s < 1$). Across the **entire** product cones, the spin-spin distances satisfy
   $$\sup_{b_u \in B_+,\, b_v \in B_-} s_{\mathrm{FM}}(b_u, b_v) \le \frac{141411505433}{200000000000} < 1 < \frac{250768966969}{250000000000} \le \inf_{b_u, b_v \in B_+} s_{\mathrm{FM}}(b_u, b_v).$$

### Proof of Theorem 2
Every inequality is an exact rational identity/inequality verified in `verify_certificate.py` (with zero floating-point operations). For the $|u_z| < \frac{1}{20}$ bound on the $r_c = 1$ slab, observe that $f(t) = \frac{3}{4}\sqrt{(1-t^2)/2} + \frac{7}{10}t$ is strictly concave on $[0,1]$ ($f''(t) < 0$), so $\min_{t \in [1/20, 1]} f(t) = \min(f(\frac{1}{20}), f(1)) > \frac{14}{25} = T_1$, forcing $|u_z| < \frac{1}{20}$ whenever $\frac{3}{4}\max(|u_x|,|u_y|) + \frac{7}{10}|u_z| < T_1$. $\square$

---

### Shared-cage obstruction
*Proof of the shared-cage obstruction.* Let $X = \frac{3}{4} - \frac{119}{338} = \frac{269}{676}$ and $Y = \frac{120}{338} = \frac{60}{169}$. Consider the four spin atoms, relative to $C$,
   $$p_{\epsilon,\eta} = \left(\epsilon X,\ \eta Y,\ -\frac{7}{10}\right), \qquad \epsilon,\eta \in \{\pm 1\}.$$
   The atoms with $\epsilon = -1$ belong to the spin at $(0,0,0)$ (take $+\frac12 u_+$ or $+\frac12 u_-$), and those with $\epsilon = +1$ belong to the spin at $(\frac32,0,0)$ (take $-\frac12 u_-$ or $-\frac12 u_+$). All four have $\|p_{\epsilon,\eta}\|_2^2 + \frac14 = \frac{69249}{67600}$. By Lemma 2.1, for a unit cage vector $b_c = (b_x,b_y,b_z)$, the cage atom closest to such a spin atom is at squared distance $\frac{69249}{67600} - |p_{\epsilon,\eta}\cdot b_c|$. Zero pair energy requires this distance to be at least $1$, hence $|p_{\epsilon,\eta}\cdot b_c| \le e := \frac{1649}{67600}$ for all four atoms. The linear combinations
   $$\frac{p_{+,+}-p_{-,+}}{2} = (X,0,0),\qquad \frac{p_{+,+}-p_{+,-}}{2} = (0,Y,0),\qquad \frac{p_{+,+}+p_{-,-}}{2} = \left(0,0,-\frac{7}{10}\right)$$
   therefore give
   $$X|b_x| \le e,\qquad Y|b_y| \le e,\qquad \frac{7}{10}|b_z| \le e,$$
   so
   $$\|b_c\|_2^2 \le e^2\left(\frac{1}{X^2}+\frac{1}{Y^2}+\frac{100}{49}\right) = \frac{565400608575886729}{58330611952704000000} < \frac{1}{100} < 1,$$
   a contradiction. For the cage at $(0,\frac34,-\frac7{10})$ between $(0,0,0)$ and $(0,\frac32,0)$, use the four inner atoms
   $$\left(\eta\frac{119}{338},\ \epsilon\frac{267}{676},\ \frac7{10}\right),\qquad \epsilon,\eta\in\{\pm1\},$$
   namely $+\frac12u_+$ and $-\frac12u_-$ of the first spin, and $-\frac12u_+$ and $+\frac12u_-$ of the second spin. Each has squared norm plus $\frac14$ equal to $1+\frac{1349}{67600}$. The same linear combinations give
   $$\|b_c\|_2^2\le\left(\frac{1349}{67600}\right)^2\left(\left(\frac{338}{119}\right)^2+\left(\frac{676}{267}\right)^2+\frac{100}{49}\right)=\frac{3793336457314919}{576660030235380000}<\frac1{100}<1.$$
   Hence no shared cage in this slab has the zero-energy balls that the former proof of Theorem 3(3) used. $\square$

## 3. Theorem 3: Local Double-Well Energy Barrier; Withdrawn Fiber-Collapse Claims

Let $\lambda_{\mathrm{fiber}}(R)$ and $\rho_{\mathrm{fiber}}(R)$ denote the Poincaré (spectral-gap) and log-Sobolev constants of the conditional fiber $p_N(\cdot \mid R)$ with respect to the bond Dirichlet form $2\mathbb{E}[\|\nabla_b f\|_2^2]$; recall $\rho_{\mathrm{fiber}}(R) \le \lambda_{\mathrm{fiber}}(R)$ always.

**Revision 3 note.** The fiber spectral-gap and LSI collapse previously stated as Theorem 3(1), and its open-ball extension Theorem 3(2), are **withdrawn**. Their proof used a reflection that is not a symmetry of $U_4$ and an exact factorization of spectators that does not hold; see "Why the former Theorem 3(1)-(2) is withdrawn" below. What remains of Theorem 3(1) is the local energy statement below. It gives no bound on $\lambda_{\mathrm{fiber}}$ or $\rho_{\mathrm{fiber}}$.

**Theorem 3.** *Let $\ell = 1$ and $v(s) = c_4(1 - s/r_c^2)_+^4 \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$ with $c_4 > 0$.*
1. *(Local double-well energy barrier; energy statement only.)* At $r_c = 3$, consider the 4-molecule configuration $R_{\mathrm{DW}} = (O, c_x, c_y, c_z)$ of Theorem 2(1) and let $U_4$ denote its pair energy. If all four bonds satisfy $\|b_i\|_2 \in [\frac{99}{100}, \frac{101}{100}]$ and the spin bond lies on $\Sigma = \{b_{0,x} b_{0,y} = 0\}$, then
   $$U_4 \ge c_4\,\Delta_{\mathrm{DW}}, \qquad \Delta_{\mathrm{DW}} = \frac{132224264252161}{6887475360000000000000000}, \qquad 1.919 \times 10^{-11} < \Delta_{\mathrm{DW}} < 1.92 \times 10^{-11}.$$
   If some bond has $\|b_i\|_2 \notin [\frac{99}{100}, \frac{101}{100}]$, its bond energy is at least $\frac{39601}{400000000}\kappa$. (Revision 2 wrote $\Delta_{\mathrm{DW}} > 1.919 \times 10^{-8}$; that decimal was wrong by a factor of about $1000$. No remaining statement used the larger value.)
2. *(Former open-ball fiber collapse: withdrawn.)* The former claim that an exponential fiber collapse holds on an open ball $B(R_{\mathrm{DW}}, \eta_0)$ of positive $p_{R,N}$-measure relied on the former Theorem 3(1) and is withdrawn with it.
3. *(Former 2D Peierls claim: withdrawn.)* The former claim of an $M$-scaling 2D Peierls collapse on the fixed-cage spin fiber of the shared-cage slab is withdrawn. By Theorem 2(2), the shared-cage zero-energy witness balls on which that claim conditioned do not exist. The local numerical inequality
   $$\Delta_{\mathrm{FM},1} = \frac{11782823052957935350276523219587045258865121}{1600000000000000000000000000000000000000000000} > \frac{1}{1000},$$
   where $\Delta_{\mathrm{FM},1} = (1 - s_{\mathrm{opp,ub}})^4$ and $s_{\mathrm{opp,ub}} = \frac{141411505433}{200000000000}$, remains valid only as a lower bound on the energy, divided by $c_4$, of one pair of neighboring spins lying in opposite cones. It does not establish a spectral-gap bound for the slab. No $M$-scaling collapse is claimed in this revision.

### Proof of Theorem 3
1. Let $b_0 \in \Sigma$ with $\|b_0\|_2 \in [\frac{99}{100}, \frac{101}{100}]$, $u_0 = b_0/\|b_0\|_2$, and $\|b_{c_k}\|_2 \le \frac{101}{100}$. If $|u_{0,z}| \ge \frac14$, the two-cone confinement bound of Theorem 2(1) gives $s(b_0, c_z) < 9$. Otherwise $u_{0,x}^2 + u_{0,y}^2 > 1 - \frac1{16} > (\frac45)^2$, and since one of $u_{0,x}, u_{0,y}$ vanishes on $\Sigma$, the other has absolute value $> \frac45$, so $s(b_0, c_x) < 9$ or $s(b_0, c_y) < 9$. In both cases the clash bounds of Theorem 2(1) give a pair term $v(s) \ge c_4 \Delta_{\mathrm{DW}}$, where $\Delta_{\mathrm{DW}}$ is the smaller of the two values $(1 - s_{\mathrm{bad}}/9)^4$. All other pair terms are nonnegative because $c_4 > 0$. The bond-energy bound is $\frac{\kappa}{4}(1 - (\frac{99}{100})^2)^2 = \frac{39601}{400000000}\kappa$, and $((\frac{101}{100})^2 - 1)^2$ is larger. The decimal range of $\Delta_{\mathrm{DW}}$ is checked exactly in `verify_certificate.py`.
2. and 3. Nothing is claimed beyond the withdrawals and the local inequality stated above. $\square$

### Why the former Theorem 3(1)-(2) is withdrawn
- *The reflection is not a symmetry.* The former proof flipped the $y$ components of all bond vectors and argued that $U_4$ is unchanged. This holds only when the reflected configuration has the same centres, and $c_y = (0, -\frac{10}{3}, 0)$ is not fixed by $y \mapsto -y$; bond reversal at $c_y$ does not repair this for long bonds. With $r_c = 3$ and bonds $(\frac12, \frac12, 0)$ at $O$, $(\frac32, -\frac32, 0)$ at $c_x$, $(-\frac32, \frac32, 0)$ at $c_y$ and $(0, 0, 1)$ at $c_z$, exact arithmetic gives $U_4/c_4 = \frac{1615409995}{29386561536}$ before the flip and $\frac{4484532577}{88159684608}$ after it: the $c_x$-$c_y$ pair has $s = \frac{121}{18} < 9$ before and $s = \frac{200}{9} > 9$ after. So the two half-spaces $H_\pm$ need not have equal probability, and the lower bound on the variance of the test function was not proved.
- *Spectators do not factorize.* Bond vectors are unbounded, so a spectator whose centre is more than $2r_c + 2 = 8$ away still interacts with the gadget for long bonds (for example, a spectator at $(9,0,0)$ with bond $(14,0,0)$ has positive pair energy with the spin at $O$ in direction $u_+$). The conditional fiber is therefore not a product of the gadget fiber and the spectator fibers.
- *Lack of content as stated.* Centres pairwise more than $8$ apart have disjoint balls of radius $4$, each of volume $\frac{256\pi}{3}$, so at large $N$ such configurations exist only at number density at most $\frac{3}{256\pi} \approx 0.0037$. Moreover the exponent $\min(c_4\Delta_{\mathrm{DW}}, \frac{39601}{400000000}\kappa)$ never exceeds $\frac{39601}{400000000}\kappa$, while the prefactor $C(\kappa)$ was not bounded, and its dependence on $N$ (through the spectators) was not controlled. Without explicit bounds on $C(\kappa)$ and on its $N$-dependence, the former bound does not show an exponential collapse.

Repairing these steps would need a new variance lower bound that does not rely on the reflection, explicit control of gadget-spectator interactions through long bonds, and an explicit bound on the prefactor. We do not attempt this here, and Theorem 3(1)-(2) is withdrawn.

---

## 4. Theorem 4: Continuous-Space $\mathsf{NC}^0$-$\mathsf{OWF}$ Separation with Size-Dependent LSI; Withdrawn Planar-MIS Claim

**Theorem 4.**
1. *(Continuous-space $\mathsf{NC}^0$-$\mathsf{OWF}$ separation with an explicit $n$-dependent equilibrium LSI.)* Assume there exists a length-preserving $\mathsf{NC}^0$ one-way function $f: \{0,1\}^n \to \{0,1\}^n$ with input locality $\le d_{\mathrm{in}}$ and output load $\le d_{\mathrm{out}}$ (for instance $d_{\mathrm{in}} = d_{\mathrm{out}} = 5$). For every integer $n \ge 1$ and every integer $m \ge 3$, set $N = n$,
   $$\delta_n = \frac{1}{100 n}, \qquad \sigma_n = \frac{1}{40 n}.$$
   The explicit $C^4$ joint probability law $\pi_N^{\mathrm{NC}^0}$ on $(\mathbb{T}_m^3)^N \times (\mathbb{R}^3)^N$ defined below uses the exact CG map $M(r) = R$ and satisfies:
   - $\pi_N^{\mathrm{NC}^0}$ satisfies equilibrium $\mathrm{LSI}(1/C_n)$ in the atomic gradient, where
     $$C_n = \max\left(1,\ 2\left(\sigma_n^2 + 2 d_{\mathrm{in}} d_{\mathrm{out}} L_n^2\right)\right), \qquad L_n = \frac{125}{2}\, n.$$
     For $d_{\mathrm{in}} = d_{\mathrm{out}} = 5$, $C_n = 2\sigma_n^2 + 390625\, n^2$. This constant depends on $n$; the former claim of a uniform-in-$N$ constant is withdrawn.
   - In the continuous-space model, no polynomial-time algorithm can perform Boltzmann-consistent conditional backmapping of $p_N^{\mathrm{NC}^0}(\cdot \mid R)$ within TV $\le 1/8$ on $\ge 3/4$ of equilibrium draws $R \sim p_{R,N}^{\mathrm{NC}^0}$, as any such algorithm inverts $f(x)$ on uniform $x \sim \{0,1\}^n$ with probability $\ge \frac{117}{200} > \frac12$.
2. *(Former worst-case hardness claim in $\mathcal{V}_{\mathrm{rat}}(3, B_2)$: withdrawn.)* The former claim that worst-case conditional backmapping in $\mathcal{V}_{\mathrm{rat}}(3, B_2)$ is hard under $\mathsf{OWF}$, by reduction from 3-regular planar Maximum Independent Set, is withdrawn. The gadgets of Theorem 2(1) are retained only as isolated local gadgets. The ratio $E_{\mathrm{HC}}(+,+)/E_F(-) = \frac{222760990594140625}{19281877051469922} > 11.5$ is only a comparison of energies at the isolated witness orientations.

### Proof of Theorem 4
**Step 1: construction.** Let all $3n$ coordinates of $b$ be independent standard normal random variables, independently of $z \sim \mathcal{N}(0, I_{3n})$. Decode
   $$X_i(b) = \mathbf{1}[b_{i,x} > 0], \qquad i = 1,\dots,n.$$
   By symmetry, and since $b_{i,x} = 0$ has probability zero, $X(b)$ is uniform on $\{0,1\}^n$. Define
   $$S(u) = \begin{cases} 0, & u \le 0,\\ 630 \displaystyle\int_0^u v^4 (1-v)^4\, dv, & 0 < u < 1,\\ 1, & u \ge 1. \end{cases}$$
   Since $\int_0^1 v^4(1-v)^4\,dv = \frac{1}{630}$, $S$ is continuous and nondecreasing, with values in $[0,1]$. Its first four derivatives vanish at both endpoints of $[0,1]$, so $S$ is $C^4$. Also $v(1-v) \le \frac14$, hence
   $$0 \le S'(u) \le \frac{630}{256} = \frac{315}{128} < \frac52.$$
   Set
   $$\alpha_i(b) = S\left(\frac{b_{i,x}+\delta_n}{2\delta_n}\right).$$
   Then $\alpha_i(b) = 0$ if $b_{i,x} \le -\delta_n$, $\alpha_i(b) = 1$ if $b_{i,x} \ge \delta_n$, and $|\partial \alpha_i/\partial b_{i,x}| \le \frac{5}{4\delta_n}$.
   Let $I_j$ be the set of inputs on which $f_j$ depends. Let $F_j(\alpha)$ be the multilinear extension of $f_j$: for independent Bernoulli variables with respective parameters $\alpha_i$, $F_j(\alpha)$ is the probability that $f_j$ equals $1$. Thus $0 \le F_j \le 1$, $F_j$ agrees with $f_j$ on $\{0,1\}^{I_j}$, and
   $$\left|\partial_{\alpha_i} F_j\right| = \left|F_j|_{\alpha_i=1} - F_j|_{\alpha_i=0}\right| \le 1.$$
   Define $g_j(b) = (\frac12 F_j(\alpha(b)), 0, 0) \in \mathbb{R}^3$, and set
   $$\Phi(z,b) = \bigl(g(b)+\sigma_n z \bmod m,\ b\bigr), \qquad \pi_N^{\mathrm{NC}^0} := \Phi_*\bigl(\mathcal{N}(0,I_{3n}) \otimes \mathcal{N}(0,I_{3n})\bigr).$$
   The joint density is the wrapped Gaussian density of $R$ centered at $g(b)$, multiplied by the Gaussian density of $b$, so it is strictly positive and $C^4$. For $y \in \{0,1\}^n$ write $E(y) = \bigl((\frac12 y_j,0,0)\bigr)_{j=1}^n$.

**Step 2: LSI.** By the chain rule, $\nabla_z(h\circ\Phi) = \sigma_n\nabla_R h$ and $\nabla_b(h\circ\Phi) = (Dg)^\top\nabla_R h+\nabla_b h$. Every nonzero entry of $Dg$ has absolute value at most $\frac12\cdot\frac{5}{4\delta_n} = \frac{5}{8\delta_n} = \frac{125}{2}n = L_n$. Each row has at most $d_{\mathrm{in}}$ nonzero entries and each column at most $d_{\mathrm{out}}$, so Schur's test gives $\|Dg\|_{\mathrm{op}}^2 \le d_{\mathrm{in}}d_{\mathrm{out}}L_n^2$. Therefore
$$\|\nabla_z(h\circ\Phi)\|_2^2+\|\nabla_b(h\circ\Phi)\|_2^2 \le (\sigma_n^2+2\|Dg\|_{\mathrm{op}}^2)\|\nabla_R h\|_2^2+2\|\nabla_b h\|_2^2 \le C_n\left(\frac12\|\nabla_R h\|_2^2+2\|\nabla_b h\|_2^2\right).$$
The standard Gaussian on $(z,b)$ satisfies $\operatorname{Ent}(f^2)\le 2\,\mathbb E\|\nabla f\|_2^2$. Applying this to $h\circ\Phi$ proves $\mathrm{LSI}(1/C_n)$ for the pushforward.

**Step 3: good events.** Let
$$G = \bigl\{b:\ |b_{i,x}|>\delta_n \text{ for all } i=1,\dots,n\bigr\}.$$
The standard normal density is at most $(2\pi)^{-1/2} < \frac12$, because $2\pi>4$. Hence $\mathbb P(|b_{i,x}|\le\delta_n)\le\delta_n$, and
$$\mathbb P(G^c)\le n\delta_n=\frac1{100}.$$
On $G$, $g(b)=E(f(X(b)))$. Define a reader $\operatorname{Read}:(\mathbb T_m^3)^n\to\{0,1\}^n\cup\{\bot\}$ by setting its $j$-th bit to $0$ if $d_{\mathbb T_m}(R_{j,x},0)<\frac14$, to $1$ if $d_{\mathbb T_m}(R_{j,x},\frac12)<\frac14$, and returning $\bot$ if some coordinate is in neither arc. These arcs are disjoint since $m\ge3$. Let
$$H=\left\{z:\ |\sigma_n z_{j,x}|<\frac14 \text{ for all } j=1,\dots,n\right\}.$$
By Chebyshev's inequality,
$$\mathbb P(H^c)\le n\cdot16\sigma_n^2=\frac{16}{1600\,n}\le\frac1{100}.$$
If $H$ holds, then $\operatorname{Read}(E(y)+\sigma_n z\bmod m)=y$ for every $y\in\{0,1\}^n$.

**Step 4: decoding under the actual law.** Draw $(b,z)$ as above and let $R=g(b)+\sigma_n z\bmod m$. On $G\cap H$, $\operatorname{Read}(R)=f(X(b))$. Define a sample $b'$ to fail at $R$ if $\operatorname{Read}(R)=\bot$ or $f(X(b'))\ne\operatorname{Read}(R)$. Consequently,
$$\mathbb E_{R\sim p_{R,N}^{\mathrm{NC}^0}}\left[\mathbb P_{b'\sim p_N^{\mathrm{NC}^0}(\cdot\mid R)}\bigl(b'\text{ fails at }R\mid R\bigr)\right]\le\frac1{50}.$$
Let $\mathcal A$ be a polynomial-time backmapper whose output law is within TV $\le\frac18$ of $p_N^{\mathrm{NC}^0}(\cdot\mid R)$ on a set of $R$ of probability at least $\frac34$. Its additional failure probability is at most $\frac18$ on that set, and the failure probability on the complement is at most $1$. Thus
$$\mathbb P_{R\sim p_{R,N}^{\mathrm{NC}^0},\ \mathcal A}\bigl[\mathcal A(R)\text{ fails at }R\bigr]\le\frac1{50}+\frac18+\frac14.$$

**Step 5: inversion.** Given $y=f(x)$ for uniform $x$, draw $z\sim\mathcal N(0,I_{3n})$, form $R^*=E(y)+\sigma_n z\bmod m$, and output $X(\mathcal A(R^*))$. Couple this input with the actual one by drawing the same $(b,z)$ and setting $x=X(b)$, $y=f(X(b))$. Then $R^*=R$ on $G$, so
$$\operatorname{TV}\bigl(\mathcal L(R^*),\ p_{R,N}^{\mathrm{NC}^0}\bigr)\le\frac1{100}.$$
Also $\mathbb P[\operatorname{Read}(R^*)\ne y]\le\mathbb P(H^c)\le\frac1{100}$. If $\operatorname{Read}(R^*)=y$ and $\mathcal A(R^*)$ does not fail at $R^*$, the inverter succeeds. Therefore its failure probability is at most
$$\frac1{50}+\frac18+\frac14+\frac1{100}+\frac1{100}=\frac{83}{200},$$
and its success probability is at least $\frac{117}{200}>\frac12$, contradicting one-wayness. This argument compares decoded values through $f$, so it also covers the case in which the backmapper returns a different preimage of $y$. As a continuous-space statement, the reduction supplies real-valued $R^*$ to the backmapper; no separate finite-precision analysis is given here.

**Lemma 4.1 (failure of the former fixed-noise decoding).** *Let $m\ge3$, and consider the length-preserving function $f'(x,w)=(f(x),w)$ with $x,w\in\{0,1\}^n$ (which is one-way if $f$ is). In the exact-encoding model, let $w$ be uniform and let each copied bit be observed as $R_{w_l}=\frac12 w_l+\frac1{10}z_l\bmod m$, with independent noise. An exact conditional sample differs from $w_l$ in each copied bit with the same probability $D>\frac1{972}$. The probability that it recovers all of $w$ is $(1-D)^n< (1-\frac1{972})^n\to0$. Every preimage under $f'$ must contain the same $w$.*

*Proof.* For one bit, let $p_0$ and $p_1$ be the wrapped densities, on $\mathbb R/m\mathbb Z$, of $\frac1{10}z$ and $\frac12+\frac1{10}z$. If $w$ and an independent conditional copy $w'$ are generated given $t$, then
$$D=\int_{\mathbb T_m}\frac{p_0(t)p_1(t)}{p_0(t)+p_1(t)}\,dt\ \ge\ \frac12\int_{\mathbb T_m}\min\bigl(p_0(t),p_1(t)\bigr)\,dt.$$
On $I=[\frac15,\frac3{10}]$, both $t^2$ and $(t-\frac12)^2$ are at most $\frac9{100}$, so dividing either by $2\cdot\frac1{100}$ gives at most $\frac92$. Now $e<3$: indeed $k!\ge2^{k-1}$ for $k\ge2$, strictly for $k>2$, and $\sum_{k\ge2}2^{-(k-1)}=1$. Also $(2\pi)^{-1/2}>\frac13$, since $\pi<4$ and $\sqrt8<3$. Hence on $I$,
$$p_0(t),\ p_1(t)\ \ge\ \frac{10}{\sqrt{2\pi}}e^{-9/2}\ >\ \frac{10}{3}\cdot 3^{-9/2}\ >\ \frac{10}{3\cdot162}=\frac5{243},$$
because $3^{9/2}=81\sqrt3<162$. As $|I|=\frac1{10}$, $D>\frac12\cdot\frac1{10}\cdot\frac5{243}=\frac1{972}$. The copied bits and their observations are mutually independent, which gives the product $(1-D)^n$. $\square$

**Lemma 4.2 (decreasing the noise costs a uniform LSI for this encoding).** *Apply the construction of Theorem 4(1) to $f'(x,w)=(f(x),w)$, taking $n$ input bits and $n$ copied bits, and allow any noise scale $\sigma>0$ in place of the chosen one. Let $\delta>0$ be the transition width. If*
$$q:=\delta+64\sigma^2\le\frac1{16},$$
*then the Poincaré constant $\lambda$ and the log-Sobolev constant $\rho$ of the resulting joint law satisfy*
$$\rho\le\lambda\le128\,q.$$
*With $\delta=\delta_{2n}$ and $\sigma=\sigma_{2n}$, this upper bound tends to zero as $n\to\infty$. The same argument with $\delta$ replaced by $0$ applies to exact encoding.*

*Proof.* Fix one copied bit $w_l$, observed through its coordinate $t=R_{w_l,x}\in[0,m)$. Define a periodic Lipschitz test function by
$$\psi(t)=\begin{cases}
0,&0\le t\le\frac18,\\
4(t-\frac18),&\frac18\le t\le\frac38,\\
1,&\frac38\le t\le\frac58,\\
1-4(t-\frac58),&\frac58\le t\le\frac78,\\
0,&\frac78\le t\le m.
\end{cases}$$
If the copied bond is outside its transition interval and $|\sigma z_l|\le\frac18$, then $\psi(t)=w_l$. The probability of the complementary event is at most $q$, by Step 3 and Chebyshev. The gradient of $\psi$ vanishes outside the transition arcs and $|\psi'|\le4$, so
$$\mathbb E\|\nabla_r\psi\|_2^2=\frac12\mathbb E[(\psi')^2]\le8q.$$
Since $\|\psi-w_l\|_{L^2}\le\sqrt q\le\frac14$ and $\|w_l-c\|_{L^2}\ge\frac12$ for every constant $c$,
$$\sqrt{\operatorname{Var}(\psi)}=\min_c\|\psi-c\|_{L^2}\ge\frac12-\frac14=\frac14.$$
For $\mathrm{LSI}(\rho)$ one has $\rho\le\lambda$, where $\operatorname{Var}(\psi)\le\lambda^{-1}\mathbb E\|\nabla_r\psi\|_2^2$: apply the LSI to $1+\varepsilon h$ for bounded smooth $h$ with mean zero and let $\varepsilon\to0$, using $\operatorname{Ent}((1+\varepsilon h)^2)=2\varepsilon^2\operatorname{Var}(h)+O(\varepsilon^3)$; the Lipschitz function $\psi$ is obtained by approximation. Therefore $\rho\le\lambda\le8q\cdot16=128q$. $\square$

Lemma 4.2 concerns the additive encoding used here. It does not exclude other auxiliary laws that might satisfy a uniform LSI.

**Reason for withdrawing part 2.** Theorem 2(1) checks only isolated gadgets. If a straight wire along $x$ places a spin at $(-\frac{11}{3},0,0)$, next to the spin at $(0,0,0)$ whose cage is at $(-\frac{10}{3},0,0)$, the wire spin and that cage are $\frac{11}{3}-\frac{10}{3}=\frac13$ apart. For all bond lengths at most $\frac{101}{100}$, Lemma 2.1 gives, for either atom $x$ of the wire spin,
$$\min_{c\in\{1,2\}}\|x-r_{c_x,c}\|_2^2\le\left(\frac13+\frac{101}{200}\right)^2+\left(\frac{101}{200}\right)^2<\frac{96}{100}<9.$$
Thus the pair has positive energy for every choice of such bond vectors. No routing that avoids such interactions, and no bound on all stray interactions, was given. Moreover, the configurations used in that reduction are specially constructed; no argument shows that they occur under equilibrium draws of $R$, which is the distribution in PC-91195. The claim is therefore withdrawn, both for $c_4=\Theta(n)$ and for the proposed $K\times K$ blocks. $\square$
