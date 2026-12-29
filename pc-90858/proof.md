# Rigorous Spectral, Reflection-Positivity, Virial, Strong-Coupling, and Free-Field Theorems for 3D Noncompact Staggered Lattice $\mathrm{QED}_3$ (PC-90858)

## 1. Exact Model, Notation, and Scope

We work directly with the exact lattice model defined in Physics Commons problem **PC-90858** (issue `#7195`, formalized from Hands–Kogut–Scorzato–Strouthos [2, Eqs. (3), (6)]).

- **Lattice.** Let $L \ge 4$ be an even integer, $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^3$, and $V = |\Lambda_L| = L^3$. Oriented links are pairs $(x, \mu)$ with $x \in \Lambda_L$ and $\mu \in \{1, 2, 3\}$, connecting $x$ to $x + \hat\mu$.
- **Gauge field and curvature.** A gauge configuration is a real 1-cochain $\theta \in C^1(\Lambda_L; \mathbb{R}) \cong \mathbb{R}^{3V}$, with link variables $\theta_\mu(x) \in \mathbb{R}$ and plaquette curvature (discrete exterior derivative $\Theta = d_1 \theta \in C^2(\Lambda_L; \mathbb{R})$):
  $$\Theta_{\mu\nu}(x) = \theta_\mu(x) + \theta_\nu(x + \hat\mu) - \theta_\mu(x + \hat\nu) - \theta_\nu(x), \qquad 1 \le \mu < \nu \le 3.$$
  The pure noncompact gauge action is
  $$S_G(\theta) = \frac{1}{2}\sum_{x \in \Lambda_L}\sum_{1 \le \mu < \nu \le 3} \Theta_{\mu\nu}(x)^2 = \frac{1}{2}\|d_1\theta\|_2^2.$$
- **Staggered Dirac operator.** The massless staggered Dirac operator $D_\theta$ on $\ell^2(\Lambda_L) \cong \mathbb{C}^V$ is
  $$(D_\theta f)(x) = \frac{1}{2}\sum_{\mu=1}^3 \eta_\mu(x)\Bigl[e^{i\theta_\mu(x)} f(x + \hat\mu) - e^{-i\theta_\mu(x - \hat\mu)} f(x - \hat\mu)\Bigr],$$
  where $\eta_1(x) = 1$, $\eta_2(x) = (-1)^{x_1}$, and $\eta_3(x) = (-1)^{x_1+x_2}$. Writing $\varepsilon(x) = (-1)^{x_1+x_2+x_3}$ for the bipartite grading, $D_\theta^* = -D_\theta$ and $\varepsilon D_\theta \varepsilon = -D_\theta$, so the spectrum of $D_\theta$ consists of pairs $\pm i\lambda_j(\theta)$ ($j = 1, \dots, V/2$, $\lambda_j(\theta) \ge 0$). For every $m > 0$,
  $$\det(m + D_\theta) = \prod_{j=1}^{V/2}\bigl(m^2 + \lambda_j(\theta)^2\bigr) > 0.$$
- **Probability measure and chiral condensate.** Decompose $\theta_\mu(x) = \theta_\mu^\perp(x) + h_\mu/L$, where $\theta^\perp \in (\ker d_1)^\perp$ carries Lebesgue measure $d\theta^\perp$ and $h \in [0, 2\pi)^3$ carries normalized uniform measure $\frac{dh}{(2\pi)^3}$. For $\beta > 0$, $m > 0$, and real $N \ge 0$, define the partition function and expectation
  $$Z_{N,L}(\beta, m) = \int_{(\ker d_1)^\perp} d\theta^\perp \int_{[0,2\pi)^3} \frac{dh}{(2\pi)^3} \, \det(m + D_\theta)^N\, e^{-\beta S_G(\theta^\perp)},$$
  $$\Sigma_{N,L}(\beta, m) = \frac{1}{V}\bigl\langle \operatorname{Tr}(m + D_\theta)^{-1}\bigr\rangle_{N,L,\beta,m} = \left\langle \frac{2}{V}\sum_{j=1}^{V/2} \frac{m}{m^2 + \lambda_j(\theta)^2}\right\rangle_{N,L,\beta,m} > 0,$$
  and $\Sigma_N^-(\beta) = \liminf_{m\to 0^+}\liminf_{L\to\infty}\Sigma_{N,L}(\beta,m)$, $\Sigma_N^+(\beta) = \limsup_{m\to 0^+}\limsup_{L\to\infty}\Sigma_{N,L}(\beta,m)$ (even $L$).

**Scope and honesty.** The main Task of PC-90858 ($\lim_{\beta\to\infty}\beta^2\Sigma_1^+(\beta) = 0$ or its negation) and Milestones 1–3 remain open. This work establishes five self-contained structural theorems (with proofs checked against an exact verifier, and corrected in Revisions 2 and 3 after review) (Theorems 1–5) for the exact PC-90858 model, covering:
1. Exact spectral moments, the staggered Wilson-plaquette fourth-moment identity, and deterministic condensate envelopes (Theorem 1).
2. Exact link-reflection positivity of $\det(m + D_\theta)$ on every even torus $\Lambda_L$ and the sharp 3D staggered Lieb flux-phase / diamagnetic global determinant maximum $\det(m+D_\theta) \le \det(m+D_{\pi/L})$ (Theorem 2).
3. Exact discrete Hodge decomposition ($\dim(\ker d_1)^\perp = 2(V-1)$), the exact noncompact Gaussian dilation / Virial Schwinger–Dyson identity, and joint thermodynamic convexity (Theorem 3).
4. Rigorous proof with an explicit $L$-uniform exponential rate $O_L(e^{-5/(32\beta)})$ of the strong-coupling ($\beta \to 0^+$) convergence of the noncompact model to the monomer–dimer gas (Theorem 4), supplying the complete proof of the translation asserted in the problem statement.
5. Exact quenched free-field holonomy-tiling identity (zero finite-volume error for every even $L \ge 4$), exact Watson-integral small-mass asymptotics $\Sigma_{\mathrm{free}}(m) = \frac{2}{3}I_{\mathrm{SC}} m - \frac{2}{\pi}m^2 + O(m^3)$, and quantitative weak-coupling convergence at fixed $(L, m)$ (Theorem 5).

---

## 2. Theorem 1: Spectral Invariants, Staggered Plaquette-Moment Identity, and Deterministic Envelopes

**Theorem 1.** *Let $L \ge 4$ be even, $\theta \in \mathbb{R}^{3V}$, and $m > 0$.*
1. *(Exact second moment and operator-norm sharpness.)* *Identically in $\theta$,*
   $$\operatorname{Tr}(-D_\theta^2) = 2\sum_{j=1}^{V/2} \lambda_j(\theta)^2 = \frac{3}{2}V.$$
   *Moreover, $\|D_\theta\|_{\mathrm{op}} \le 3$ for every $\theta$, and this bound is sharp for every even $L \ge 4$: equality $\|D_\theta\|_{\mathrm{op}} = 3$ is attained at $e^{i\theta_\mu(x)} = i\eta_\mu(x)$ (uniform $\pi$-flux curvature $\Theta_{\mu\nu} \equiv \pi$, with eigenvector $\mathbf{1}$ of eigenvalue $3i$; and for $4 \mid L$ also at $e^{i\theta_\mu(x)} = \eta_\mu(x)$ on $v(x) = i^{x_1+x_2+x_3}$), whereas $\|D_0\|_{\mathrm{op}} \le \sqrt{3}$ (with equality for $4 \mid L$).*
2. *(Exact fourth moment — Wilson-plaquette identity.)* *For every even $L \ge 6$ and every $\theta \in \mathbb{R}^{3V}$,*
   $$\operatorname{Tr}\bigl((-D_\theta^2)^2\bigr) = 2\sum_{j=1}^{V/2} \lambda_j(\theta)^4 = \frac{33}{8}V - \frac{1}{2}\sum_{x\in\Lambda_L}\sum_{1\le\mu<\nu\le 3}\cos\Theta_{\mu\nu}(x).$$
   *For $L = 4$, the exact straight 4-step Polyakov-loop correction is added:*
   $$\operatorname{Tr}\bigl((-D_\theta^2)^2\bigr) = \frac{33}{8}V - \frac{1}{2}\sum_{x\in\Lambda_4}\sum_{1\le\mu<\nu\le 3}\cos\Theta_{\mu\nu}(x) + \frac{1}{8}\sum_{x\in\Lambda_4}\sum_{\mu=1}^3\cos\!\left(\sum_{t=0}^3 \theta_\mu(x + t\hat\mu)\right).$$
3. *(Universal deterministic envelopes and finite-volume $m \to 0^+$ vanishing.)* *For all even $L \ge 4$, $\beta > 0$, $m > 0$, and $N \ge 0$,*
   $$\frac{m}{m^2 + 3/2} \;\le\; \Sigma_{N,L}(\beta, m) \;\le\; \frac{1}{m}.$$
   *Furthermore, for every fixed even $L \ge 4$, $\beta > 0$, and real $N \ge 1$, $\lim_{m\to 0^+}\Sigma_{N,L}(\beta, m) = 0$ at a linear rate $O_{N,L,\beta}(m)$.*

### Proof of Theorem 1

**(1)** Because $D_\theta$ is anti-Hermitian, $-D_\theta^2 = D_\theta^* D_\theta$, so $\operatorname{Tr}(-D_\theta^2) = \sum_{x,y} |(D_\theta)_{x,y}|^2$. For every $x \in \Lambda_L$, since $L \ge 4$, the six neighbors $x \pm \hat\mu$ ($\mu = 1, 2, 3$) are pairwise distinct, and each of the six nonzero entries in row $x$ has modulus $|\pm\frac{1}{2}\eta_\mu(x)e^{\pm i\theta}| = \frac{1}{2}$. Hence
$$\operatorname{Tr}(-D_\theta^2) = V \cdot 6 \cdot \left(\frac{1}{2}\right)^2 = \frac{3}{2}V.$$
Writing $D_\theta = \sum_{\mu=1}^3 D_{\theta,\mu}$ with $(D_{\theta,\mu} f)(x) = \frac{1}{2}\eta_\mu(x)[e^{i\theta_\mu(x)}f(x+\hat\mu) - e^{-i\theta_\mu(x-\hat\mu)}f(x-\hat\mu)]$, each $D_{\theta,\mu}$ is half the difference of two unitary operators, so $\|D_{\theta,\mu}\|_{\mathrm{op}} \le 1$ and $\|D_\theta\|_{\mathrm{op}} \le 3$. For $e^{i\theta_\mu(x)} = i\eta_\mu(x)$, $\eta_\mu(x) e^{i\theta_\mu(x)} = i$ and $-\eta_\mu(x) e^{-i\theta_\mu(x-\hat\mu)} = i$ (since $\eta_\mu(x-\hat\mu) = \eta_\mu(x)$), so $(D_\theta \mathbf{1})(x) = \frac{1}{2}\sum_{\mu=1}^3 (i + i) = 3i$, attaining $\|D_\theta\|_{\mathrm{op}} = 3$ for every even $L \ge 4$; when $4 \mid L$, $e^{i\theta_\mu(x)} = \eta_\mu(x)$ likewise satisfies $D_\theta v = 3i v$ on $v(x) = i^{x_1+x_2+x_3}$. For $\theta = 0$, Fourier diagonalization gives eigenvalues $\lambda(k)^2 = \sum_{\mu=1}^3 \sin^2(k_\mu) \le 3$, with equality at $k = (\pi/2, \pi/2, \pi/2)$ when $4 \mid L$.

**(2)** Since $(-D_\theta^2)^2 = D_\theta^4$, $\operatorname{Tr}((-D_\theta^2)^2)$ is the sum over all closed 4-step walks $w = (x^{(0)}, x^{(1)}, x^{(2)}, x^{(3)}, x^{(4)} = x^{(0)})$ on $\Lambda_L$ of $\prod_{r=0}^3 (D_\theta)_{x^{(r)}, x^{(r+1)}}$. Each step contributes modulus $1/2$, so every 4-step walk has modulus $1/16$. Classify all closed 4-step walks starting at $x$:
- *Backtracking along a single axis $\mu$:* there are $6$ walks per axis ($(+,-,+,-)$, $(+,-,-,+)$, $(-,+,+,-)$, $(-,+,-,+)$, $(+,+,-,-)$, $(-,-,+,+)$), totaling $18$ walks per site. Each has two forward steps ($+1/2$) and two backward steps ($-1/2$), opposite link phases cancel identically, and $\eta_\mu^4 = 1$, contributing $18/16 = 9/8$ per site.
- *Backtracking along two distinct axes $\mu \neq \nu$:* there are $6$ ordered pairs $(\mu, \nu)$. Walks returning to $x$ at step 2 ($\pm\hat\mu, \mp\hat\mu, \pm\hat\nu, \mp\hat\nu$) give $6 \times 4 = 24$ walks; retracing walks ($\pm\hat\mu, \pm\hat\nu, \mp\hat\nu, \mp\hat\mu$) give another $6 \times 4 = 24$ walks. Each has two forward and two backward steps, all phases cancel, and $\eta_\mu^2\eta_\nu^2 = 1$, contributing $48/16 = 3$ per site.
- *Elementary plaquette 4-cycles:* around each unoriented plaquette $(x, \mu, \nu)$ ($1 \le \mu < \nu \le 3$), there are $4$ starting corners and $2$ orientations ($8$ walks per plaquette). Each walk takes two forward and two backward steps (factor $(-1)^2 = +1$), and the product of staggered signs around any plaquette is
  $$\eta_\mu(x)\eta_\nu(x+\hat\mu)\eta_\mu(x+\hat\nu)\eta_\nu(x) = -1.$$
  Summing the two opposite orientations $e^{\pm i\Theta_{\mu\nu}(x)}$ yields $-8 \cdot \frac{1}{16} \cos\Theta_{\mu\nu}(x) = -\frac{1}{2}\cos\Theta_{\mu\nu}(x)$ per plaquette.
- *Winding 4-step loops:* for $L \ge 6$, no 4-step walk can wrap around the torus. For $L = 4$, each site $x$ and direction $\mu$ has two straight 4-step winding walks ($+\hat\mu$ four times, or $-\hat\mu$ four times), each with four steps of the same sign ($(+1)^4 = (-1)^4 = +1$) and $\eta_\mu^4 = 1$, contributing $\frac{1}{16}(e^{i\Phi_\mu(x)} + e^{-i\Phi_\mu(x)}) = \frac{1}{8}\cos\Phi_\mu(x)$ where $\Phi_\mu(x) = \sum_{t=0}^3 \theta_\mu(x+t\hat\mu)$.
Summing $(9/8 + 3)V = \frac{33}{8}V$ with the plaquette (and, for $L=4$, Polyakov) terms proves (2).

**(3)** For fixed $m > 0$, $u \mapsto \frac{m}{m^2 + u}$ is convex on $[0, \infty)$. By Jensen's inequality applied to the discrete average over $j = 1, \dots, V/2$ and using part (1),
$$\frac{2}{V}\sum_{j=1}^{V/2} \frac{m}{m^2 + \lambda_j(\theta)^2} \ge \frac{m}{m^2 + \frac{2}{V}\sum_{j=1}^{V/2}\lambda_j(\theta)^2} = \frac{m}{m^2 + 3/2},$$
while trivially $\frac{m}{m^2 + \lambda_j^2} \le \frac{1}{m}$. Averaging over the probability measure gives the deterministic envelope.
Finally, for $N \ge 1$, write
$$\det(m + D_\theta)^N \cdot \frac{2}{V}\sum_{j=1}^{V/2}\frac{m}{m^2 + \lambda_j(\theta)^2} = m \cdot \frac{2}{V}\sum_{j=1}^{V/2} (m^2 + \lambda_j(\theta)^2)^{N-1} \prod_{i \neq j}(m^2 + \lambda_i(\theta)^2)^N.$$
Since $\lambda_j(\theta)^2 \le \|D_\theta\|_{\mathrm{op}}^2 \le 9$ and $N - 1 \ge 0$, every term inside the sum is uniformly bounded by $(m^2 + 9)^{NV/2 - 1}$ for all $\theta$. Meanwhile, at $\theta^\perp = 0$ and $h = (\pi, \pi, \pi)$, $\lambda(k, \pi)^2 = \sum_{\mu=1}^3 \sin^2(k_\mu + \pi/L) \ge 3\sin^2(\pi/L) > 0$ for all $k$, so $\det(D_{\pi/L}) > 0$; by continuity, $\det(D_\theta)^N > 0$ on an open neighborhood in $(\ker d_1)^\perp \times [0, 2\pi)^3$, hence $Z_{N,L}(\beta, 0) > 0$ and $Z_{N,L}(\beta, m) \ge Z_{N,L}(\beta, 0) > 0$ for all $m > 0$. Therefore
$$\Sigma_{N,L}(\beta, m) \le m \cdot \frac{Z_{0,L}(\beta)}{Z_{N,L}(\beta, 0)} (m^2 + 9)^{NV/2 - 1} \xrightarrow{m \to 0^+} 0. \qquad \square$$

---

## 3. Theorem 2: Link-Reflection Positivity and the 3D Staggered Lieb Flux-Phase / Diamagnetic Maximum

This theorem adapts Lieb's reflection-positivity flux-phase method [Lieb, *Phys. Rev. Lett.* **73**, 2158 (1994)] to the exact 3D staggered Dirac operator $D_\theta$ on the even torus $\Lambda_L$ ($L \ge 4$).

**Theorem 2.** *Let $L \ge 4$ be even, $m > 0$, and $\theta \in \mathbb{R}^{3V}$.*
1. *(Exact link-reflection positivity.)* *Split $\Lambda_L = \Lambda_+ \cup \Lambda_-$ across the link-bisecting hyperplanes between $x_3 = L/2 - 1, L/2$ and between $x_3 = L - 1, 0$, with reflection $R(x_1, x_2, x_3) = (x_1, x_2, L - 1 - x_3)$. Let $\mathrm{cut}_1 = 0$ if $L \equiv 0 \pmod 4$ and $\mathrm{cut}_1 = \pi$ if $L \equiv 2 \pmod 4$. After the exact forest gauge transformation setting $\tilde\theta_3(x_1, x_2, L/2 - 1) = \mathrm{cut}_1$ and $\tilde\theta_3(x_1, x_2, L - 1) = 0$, define the reflected fields $\theta_+$ (from $\Lambda_+$) and $\theta_-$ (from $\Lambda_-$) by*
   $$(\theta_\pm)_\mu(R x) = \tilde\theta_\mu(x) \quad (\mu \in \{1, 2\}), \qquad (\theta_\pm)_3(x_1, x_2, L - 2 - x_3) = \pi - \tilde\theta_3(x_1, x_2, x_3)$$
   *on internal links, with cut links fixed at $\mathrm{cut}_1$ and $0$. Then*
   $$\det(m + D_\theta) \;\le\; \sqrt{\det(m + D_{\theta_+})\,\det(m + D_{\theta_-})}.$$
   *Moreover, every plaquette crossing either cut has zero curvature ($e^{i\Theta} = 1$) in both $\theta_+$ and $\theta_-$, and every $x_3$-Polyakov loop of $\theta_\pm$ equals $-1$ (antiperiodic holonomy $h_3 \equiv \pi \pmod{2\pi}$).*
2. *(Global 3D staggered flux-phase / diamagnetic maximum.)* *For every $\theta \in \mathbb{R}^{3V}$,*
   $$\det(m + D_\theta) \;\le\; \det(m + D_{\pi/L}) = \prod_{k \in \frac{2\pi}{L}\{0, \dots, L-1\}^3} \left(m^2 + \sum_{\mu=1}^3 \sin^2\!\left(k_\mu + \frac{\pi}{L}\right)\right)^{1/2},$$
   *with equality at the antiperiodic flat connection $\theta_\mu(x) \equiv \pi/L$. In particular, for $L = 4$, $\det(m + D_{\pi/4}) = (m^2 + 3/2)^{32}$.*
3. *(Thermodynamic free-energy upper bound.)* *For all $\beta > 0$, $m > 0$, $N \ge 0$, and even $L \ge 4$,*
   $$\frac{1}{V}\log\frac{Z_{N,L}(\beta, m)}{Z_{0,L}(\beta)} \;\le\; \frac{N}{V}\log\det(m + D_{\pi/L}),$$
   *and hence in the thermodynamic limit,*
   $$\limsup_{L\to\infty}\frac{1}{V}\log\frac{Z_{N,L}(\beta, m)}{Z_{0,L}(\beta)} \;\le\; N\, f_{\mathrm{free}}(m) = \frac{N}{2}\int_{[0,2\pi)^3}\frac{d^3 p}{(2\pi)^3}\log\!\left(m^2 + \sum_{\mu=1}^3 \sin^2 p_\mu\right).$$

### Proof of Theorem 2

**(1)** *Step 1 (Forest gauge-fixing).* Since $L \ge 4$, the four slices $x_3 \in \{0, L/2-1, L/2, L-1\}$ are pairwise distinct. Setting $\alpha(x_1, x_2, L/2) = \mathrm{cut}_1 - \theta_3(x_1, x_2, L/2-1)$, $\alpha(x_1, x_2, 0) = -\theta_3(x_1, x_2, L-1)$, and $\alpha = 0$ elsewhere produces $\tilde\theta = \theta + d_0\alpha$ with $\tilde\theta_3(\cdot, L/2-1) = \mathrm{cut}_1$, $\tilde\theta_3(\cdot, L-1) = 0$, and $\det(m + D_{\tilde\theta}) = \det(m + D_\theta)$.

*Step 2 (Block decomposition and positive-semidefinite cut coupling).* Ordering $\ell^2(\Lambda_L) = \ell^2(\Lambda_+) \oplus \ell^2(\Lambda_-)$ and identifying $\ell^2(\Lambda_-) \cong \ell^2(\Lambda_+)$ via $R$, we obtain
$$m + D_{\tilde\theta} = \begin{pmatrix} A & B \\ -B^* & C \end{pmatrix},$$
where $A = m + D_{\tilde\theta}|_{\Lambda_+}$, $C = R^{-1}(m + D_{\tilde\theta}|_{\Lambda_-})R$, and $B$ is **diagonal** on $\ell^2(\Lambda_+)$:
$$B_{x,x} = \begin{cases} \frac{1}{2}\eta_3(x_1, x_2) e^{i\,\mathrm{cut}_1} & x_3 = L/2 - 1, \\ -\frac{1}{2}\eta_3(x_1, x_2) & x_3 = 0, \\ 0 & \text{otherwise.} \end{cases}$$
Let $\varepsilon_+(x) = (-1)^{x_1+x_2+x_3}$ on $\Lambda_+$. Then $\tilde B := -\varepsilon_+ B$ is diagonal with entries:
- at $x_3 = 0$: $-(-1)^{x_1+x_2} \cdot (-\frac{1}{2}(-1)^{x_1+x_2}) = +\frac{1}{2}$;
- at $x_3 = L/2 - 1$: $-(-1)^{x_1+x_2+L/2-1} \cdot (\frac{1}{2}(-1)^{x_1+x_2} e^{i\,\mathrm{cut}_1}) = \frac{1}{2}(-1)^{L/2} e^{i\,\mathrm{cut}_1} = +\frac{1}{2}$ by the choice of $\mathrm{cut}_1$.
Thus $\tilde B = \frac{1}{2}P_{\partial\Lambda_+} = W^* W \ge 0$ where $W = \frac{1}{\sqrt{2}}P_{\partial\Lambda_+}$.

*Step 3 (Exterior-power Cauchy–Schwarz).* Conjugating by $\operatorname{diag}(I, \varepsilon_+)$ (determinant $1$) gives
$$\det(m + D_{\tilde\theta}) = \det\begin{pmatrix} A & -\tilde B \\ \tilde B & \varepsilon_+ C \varepsilon_+ \end{pmatrix}.$$
Since $C = m + D_-$ with $D_-^* = -D_-$ and $\varepsilon_+ D_- \varepsilon_+ = -D_-$, we have $\varepsilon_+ C \varepsilon_+ = m - D_- = C^*$. Moreover $\det(A) > 0$ and $\det(C) > 0$ (each is $m$ plus a bipartite anti-Hermitian matrix). By the Schur complement identity and Sylvester's determinant identity $\det(I + U V) = \det(I + V U)$, setting $X = W A^{-1} W^*$ and $Y = W C^{-1} W^*$:
$$\det(m + D_{\tilde\theta}) = \det(A)\det(C^*)\det(I + X Y^*).$$
By the Cauchy–Binet exterior-power expansion $\det(I + X Y^*) = \sum_{k=0}^{V/2} \langle \bigwedge^k Y, \bigwedge^k X\rangle_{\mathrm{HS}}$ and the Cauchy–Schwarz inequality on $\bigoplus_{k=0}^{V/2} \operatorname{End}(\bigwedge^k \mathbb{C}^{V/2})$,
$$|\det(I + X Y^*)|^2 \le \left(\sum_{k=0}^{V/2}\Bigl\|\bigwedge^k X\Bigr\|_{\mathrm{HS}}^2\right)\left(\sum_{k=0}^{V/2}\Bigl\|\bigwedge^k Y\Bigr\|_{\mathrm{HS}}^2\right) = \det(I + X X^*)\det(I + Y Y^*).$$
Now $\det(A)\det(A^*)\det(I + X X^*) = \det\begin{pmatrix} A & -\tilde B \\ \tilde B & A^* \end{pmatrix} = \det\begin{pmatrix} A & B \\ -B^* & A \end{pmatrix}$. Checking entrywise: $R^{-1} D_{\theta_+}|_{\Lambda_-} R = D_{\tilde\theta}|_{\Lambda_+}$ iff $(\theta_+)_\mu(Rx) = \tilde\theta_\mu(x)$ for $\mu \in \{1, 2\}$ and $-e^{-i(\theta_+)_3(x_1, x_2, L-2-x_3)} = e^{i\tilde\theta_3(x_1, x_2, x_3)}$, i.e., $(\theta_+)_3(x_1, x_2, L-2-x_3) = \pi - \tilde\theta_3(x_1, x_2, x_3)$. Hence $\det\begin{pmatrix} A & B \\ -B^* & A \end{pmatrix} = \det(m + D_{\theta_+})$ (and similarly for $\theta_-$), proving the inequality.
For $\theta_+$ (and $\theta_-$), every cut plaquette has $\theta_\mu(x_1,x_2,L/2-1) - \theta_\mu(x_1,x_2,L/2) = 0$ (and at $L-1, 0$ likewise), and the $x_3$-Polyakov loop phase is $\sum_{z=0}^{L/2-2} \tilde\theta_3(z) + \mathrm{cut}_1 + \sum_{z=0}^{L/2-2}(\pi - \tilde\theta_3(z)) + 0 = (L/2 - 1)\pi + \mathrm{cut}_1 \equiv \pi \pmod{2\pi}$ for all even $L \ge 4$.

**(2)** First note that $\det(m + D_\theta)$ is invariant under all lattice translations ($T_3$ commutes with $\eta$; $T_2$ is conjugated by $U_2(x) = (-1)^{x_3}$; $T_1$ by $U_1(x) = (-1)^{x_2+x_3}$) and all coordinate permutations (swapping $1 \leftrightarrow 2$ is conjugated by $S_{12}(x) = (-1)^{x_1 x_2}$; swapping $2 \leftrightarrow 3$ by $S_{23}(x) = (-1)^{x_2 x_3}$). Thus part (1) holds across every link-bisecting hyperplane in every direction $\mu \in \{1, 2, 3\}$.
Let $\mathcal{M} = \arg\max_{\theta \in [0,2\pi)^{3V}} \det(m + D_\theta)$ (nonempty by compactness) and let $\theta^* \in \mathcal{M}$ maximize the count $K(\theta)$ of zero-curvature plaquettes ($e^{i\Theta_{\mu\nu}(x)} = 1$). If $K(\theta^*) < 3V$, pick a plaquette $P$ with $e^{i\Theta(P)} \neq 1$ and apply part (1) across a hyperplane bisecting $P$. Both $\theta^*_+$ and $\theta^*_-$ belong to $\mathcal{M}$, and their zero-curvature counts satisfy
$K(\theta^*_+) + K(\theta^*_-) = (2k_+ + 4L^2) + (2k_- + 4L^2) > 2(k_+ + k_- + k_{\mathrm{cut}}) = 2K(\theta^*)$
since $k_{\mathrm{cut}} \le 4L^2 - 1$. Here (after a translation, so that the bisecting hyperplane is one of the two cuts of part (1)) $k_\pm$ is the number of flat plaquettes of $\theta^*$ lying inside $\Lambda_\pm$ and $k_{\mathrm{cut}}$ the number of flat plaquettes crossing one of the two cuts, so $K(\theta^*) = k_+ + k_- + k_{\mathrm{cut}}$. The two cuts together are crossed by $4L^2$ plaquettes ($2L^2$ per cut: $L^2$ base points on the slice below the cut times $2$ tangential directions; each such plaquette contains two normal links crossing that cut), and the remaining $3V - 4L^2$ plaquettes split into $3L^3/2 - 2L^2$ inside each half. By part (1) all $4L^2$ cut plaquettes are flat in $\theta^*_\pm$, and the reflection maps each plaquette inside $\Lambda_\pm$ to a plaquette with curvature $\pm\Theta$ (the $\pi$-shifts on the two normal links of a mixed plaquette cancel), so $K(\theta^*_\pm) = 2k_\pm + 4L^2$. Since $P$ crosses a cut and is curved, $k_{\mathrm{cut}} \le 4L^2 - 1$, which gives the strict inequality. (Revision 3 corrects the count $2L^2$ used here before: it counted only one cut, and with it the bound $k_{\mathrm{cut}} \le 2L^2 - 1$ fails, e.g. changing one tangential link next to a cut gives $k_{\mathrm{cut}} = 4L^2 - 1$.) Thus $\max(K(\theta^*_+), K(\theta^*_-)) > K(\theta^*)$, a contradiction. Hence $K(\theta^*) = 3V$, so $\theta^*$ is gauge-equivalent to a flat connection $h/L$. Applying part (1) once to $h/L$ in each direction $\mu = 3, 2, 1$ preserves flatness and sets $h_\mu = \pi \pmod{2\pi}$ while keeping the other holonomies fixed, yielding $\det(m + D_{h/L}) \le \det(m + D_{\pi/L})$. For $\theta_\mu \equiv \pi/L$, $-D_{\pi/L}^2 = -\sum_{\mu=1}^3 D_{\pi/L,\mu}^2$ is diagonal in the Fourier basis $e^{ik\cdot x}$ with eigenvalues $\sum_{\mu=1}^3 \sin^2(k_\mu + \pi/L)$, giving the exact product formula (and $(m^2 + 3/2)^{32}$ at $L = 4$ since $\sin^2(\pi/4 + n\pi/2) = 1/2$).

**(3)** Integrating $\det(m + D_\theta)^N \le \det(m + D_{\pi/L})^N$ against the Gaussian + holonomy probability measure immediately yields $Z_{N,L}(\beta, m)/Z_{0,L}(\beta) \le \det(m + D_{\pi/L})^N$. Taking $\frac{1}{V}\log$ and letting $L \to \infty$ (Riemann sum of the smooth function $\log(m^2 + \sum \sin^2 p_\mu)$ on $[0, 2\pi)^3$) gives the thermodynamic bound. $\square$

---

## 4. Theorem 3: Discrete Hodge Decomposition, Exact Virial Schwinger–Dyson Identity, and Thermodynamic Convexity

**Theorem 3.** *Let $L \ge 4$ be even, $\beta > 0$, $m > 0$, and $N \ge 0$.*
1. *(Exact Hodge decomposition and spectrum of $d_1^* d_1$.)* *The cochain complex $C^0(\Lambda_L) \xrightarrow{d_0} C^1(\Lambda_L) \xrightarrow{d_1} C^2(\Lambda_L)$ satisfies $d_1 d_0 = 0$ and decomposes orthogonally as*
   $$C^1(\Lambda_L; \mathbb{R}) = \operatorname{im}(d_0) \oplus H^1(\Lambda_L; \mathbb{R}) \oplus (\ker d_1)^\perp,$$
   *with $\dim\operatorname{im}(d_0) = V - 1$, $\dim H^1(\Lambda_L) = 3$ (constant fields), and $\dim(\ker d_1)^\perp = 2(V - 1)$. On $(\ker d_1)^\perp$, $d_1^* d_1$ has eigenvalues $\hat k^2 = 4\sum_{\mu=1}^3\sin^2(k_\mu/2)$ (each of multiplicity $2$) for $k \in \frac{2\pi}{L}\{0,\dots,L-1\}^3 \setminus \{0\}$, with sharp spectral bounds $4\sin^2(\pi/L) \le \lambda \le 12$.*
2. *(Exact noncompact Gaussian dilation / Virial Schwinger–Dyson identity.)* *Define the radial current operator $\mathcal{J}_\theta = \left.\frac{d}{dt}\right|_{t=1} D_{t\theta^\perp + h/L}$, explicitly*
   $$(\mathcal{J}_\theta f)(x) = \frac{i}{2}\sum_{\mu=1}^3 \eta_\mu(x)\Bigl[\theta_\mu^\perp(x) e^{i\theta_\mu(x)} f(x + \hat\mu) + \theta_\mu^\perp(x - \hat\mu) e^{-i\theta_\mu(x - \hat\mu)} f(x - \hat\mu)\Bigr].$$
   *Then for every even $L \ge 4$, $\beta > 0$, $m > 0$, and real $N \ge 0$,*
   $$\beta\,\langle S_G(\theta^\perp)\rangle_{N,L,\beta,m} = (V - 1) + \frac{N}{2}\left\langle \operatorname{Tr}\!\bigl((m + D_\theta)^{-1}\mathcal{J}_\theta\bigr)\right\rangle_{N,L,\beta,m}.$$
   *In particular, at $N = 0$, $\beta\langle S_G\rangle_{0,L,\beta} = V - 1$ identically.*
3. *(Exact thermodynamic derivatives and joint convexity.)* *Let $f_{N,L}(\beta, m) = \frac{1}{V}\log Z_{N,L}(\beta, m)$. Then*
   $$\partial_m f_{N,L} = N\,\Sigma_{N,L}, \qquad \partial_\beta f_{N,L} = -\frac{1}{V}\langle S_G\rangle, \qquad \partial_N f_{N,L} = \frac{1}{V}\langle\log\det(m + D_\theta)\rangle,$$
   $$\partial_\beta \Sigma_{N,L} = -\operatorname{Cov}\!\left(\frac{1}{V}\operatorname{Tr}(m+D_\theta)^{-1},\; S_G\right), \qquad \partial_N \Sigma_{N,L} = \operatorname{Cov}\!\left(\frac{1}{V}\operatorname{Tr}(m+D_\theta)^{-1},\; \log\det(m+D_\theta)\right),$$
   *for every real $N \ge 0$ (there is no factor $N$ on the left; revision 2), and $(\beta, N) \mapsto f_{N,L}(\beta, m)$ is jointly convex on $(0,\infty) \times [0,\infty)$.*

### Proof of Theorem 3

**(1)** Exactness of $d_1 d_0 = 0$ is immediate from telescoping around each plaquette. In Fourier space on $\Lambda_L$, $(d_0\alpha)^\wedge_\mu(k) = (e^{ik_\mu} - 1)\hat\alpha(k)$ and $(d_1^* d_1 \theta)^\wedge_\mu(k) = \hat k^2 \hat\theta_\mu(k) - (e^{-ik_\mu}-1)\sum_\nu (e^{ik_\nu}-1)\hat\theta_\nu(k)$ where $\hat k^2 = \sum_\nu |e^{ik_\nu}-1|^2 = 4\sum_\nu \sin^2(k_\nu/2)$. At $k = 0$, all 3 modes lie in $H^1$. For each of the $V - 1$ momenta $k \neq 0$, the 1D span of $(e^{ik_\mu}-1)_{\mu=1}^3$ is $\operatorname{im}(d_0)$, and its 2D orthogonal complement is an eigenspace of $d_1^* d_1$ with eigenvalue $\hat k^2$. Hence $\dim(\ker d_1)^\perp = 2(V-1)$, and since $L$ is even, $k = (\pi,\pi,\pi)$ belongs to the Brillouin zone, attaining $\lambda_{\max}(d_1^* d_1) = 12$.

**(2)** Substitute $\theta^\perp = \beta^{-1/2}\phi^\perp$ in $Z_{N,L}(\beta, m)$. Since $\dim(\ker d_1)^\perp = 2(V-1)$, the Jacobian is $d\theta^\perp = \beta^{-(V-1)} d\phi^\perp$, while $\beta S_G(\theta^\perp) = S_G(\phi^\perp)$. Thus
$$Z_{N,L}(\beta, m) = \beta^{-(V-1)} Z_{\mathrm{G},L}\, \mathbb{E}_{\mu_0}\!\left[\det\!\left(m + D_{\beta^{-1/2}\phi^\perp + h/L}\right)^N\right],$$
where $d\mu_0 = Z_{\mathrm{G},L}^{-1} e^{-S_G(\phi^\perp)} d\phi^\perp \frac{dh}{(2\pi)^3}$ is $\beta$-independent. Differentiating $\log Z_{N,L}$ with respect to $\beta$: on the original integral, $\partial_\beta \log Z_{N,L} = -\langle S_G(\theta^\perp)\rangle$; on the rescaled integral, since $\frac{\partial}{\partial\beta}(\beta^{-1/2}\phi^\perp) = -\frac{1}{2\beta}\theta^\perp$ and $|\operatorname{Tr}((m+D_\theta)^{-1}\mathcal{J}_\theta)| \le C_L\|\theta^\perp\|_2$ (dominated by the Gaussian tail, justifying differentiation under the integral sign), Jacobi's formula gives
$$\partial_\beta \log Z_{N,L} = -\frac{V - 1}{\beta} - \frac{N}{2\beta}\left\langle \operatorname{Tr}\!\bigl((m + D_\theta)^{-1}\mathcal{J}_\theta\bigr)\right\rangle.$$
Multiplying by $-\beta$ yields the exact Virial Schwinger–Dyson identity.

**(3)** Differentiating $\log Z_{N,L}(\beta, m)$ under the integral sign (justified by $\det(m+D_\theta) \le (m+3)^V$, $m > 0$, and Gaussian decay in $\theta^\perp$) directly gives the first derivatives and cross-covariances. For the covariance identities, write $O = \frac{1}{V}\operatorname{Tr}(m+D_\theta)^{-1}$, which does not depend on $\beta$ or $N$; differentiating the normalised expectation $\Sigma_{N,L} = \langle O\rangle = \int O\,\det(m+D_\theta)^N e^{-\beta S_G} / \int \det(m+D_\theta)^N e^{-\beta S_G}$ gives $\partial_\beta\langle O\rangle = -\langle O S_G\rangle + \langle O\rangle\langle S_G\rangle = -\operatorname{Cov}(O, S_G)$ and $\partial_N\langle O\rangle = \operatorname{Cov}(O, \log\det(m+D_\theta))$, for every $N \ge 0$. (Equivalently, the mixed partial $\partial_\beta\partial_m f_{N,L} = N\,\partial_\beta\Sigma_{N,L}$ equals $\partial_m(-\frac{1}{V}\langle S_G\rangle) = -N\operatorname{Cov}(O, S_G)$, so a factor $N$ appears on both sides; the first submitted version kept it only on the left, which is correct only at $N = 1$.) The Hessian of $V f_{N,L}$ with respect to $(\beta, N)$ is the covariance matrix of $(-S_G, \log\det(m+D_\theta))$, which is positive semidefinite. $\square$

---

## 5. Theorem 4: Strong-Coupling Exponential Convergence $O(e^{-5/(32\beta)})$ to the Monomer–Dimer Gas

This theorem supplies a complete, quantitative proof of the strong-coupling translation asserted in `pc-90858_problem.md` (Section *Best known result — Strong coupling*).

**Theorem 4.** *Let $L \ge 4$ be even and $m > 0$.*
1. *(Sharp closed-loop transverse norm and exponential character decay.)* *For every divergence-free integer 1-chain $n \in \mathbb{Z}^{3V}$ ($d_0^* n = 0$) with $P_{(\ker d_1)^\perp} n \neq 0$,*
   $$\|P_{(\ker d_1)^\perp} n\|_2^2 \;\ge\; \begin{cases} 15/4 & \text{if } L = 4, \\ 4 & \text{if } L \ge 6 \text{ even,} \end{cases}$$
   *and both bounds are sharp (attained by a straight winding loop of length $4$ at $L = 4$, and a single plaquette loop at $L \ge 6$). Consequently, under the pure Gaussian + holonomy probability measure $\mu_{\beta, L}$ ($N = 0$),*
   $$\mathbb{E}_{\mu_{\beta,L}}\bigl[e^{i\langle n, \theta^\perp + h/L\rangle}\bigr] = \begin{cases} 1 & \text{if } n = 0, \\ 0 & \text{if } \Phi(n) \neq 0, \\ \exp\!\left(-\frac{1}{2\beta}\langle n, (d_1^* d_1)^+ n\rangle\right) \le e^{-c_L/\beta} & \text{if } \Phi(n) = 0 \text{ and } n \neq 0, \end{cases}$$
   *where $\Phi(n) = (\Phi_1, \Phi_2, \Phi_3) \in \mathbb{Z}^3$ is the winding flux, $\Phi_\mu = \sum_{x:\,x_\mu = t} n_\mu(x)$ (independent of $t$). The case $\Phi(n) \neq 0$ contains $H^1(\Lambda_L;\mathbb{Z})\setminus\{0\}$ and also chains with $P_{(\ker d_1)^\perp} n \neq 0$, such as the straight winding loop of length $4$ at $L = 4$. In every case $\bigl|\mathbb{E}_{\mu_{\beta,L}}[e^{i\langle n, \theta^\perp + h/L\rangle}]\bigr| \le e^{-c_L/\beta}$ for $n \neq 0$ (revision 2: the first submitted version stated the Gaussian value for all chains with $P_{(\ker d_1)^\perp} n \neq 0$, which is wrong when $\Phi(n) \neq 0$).*
   *where $c_4 = \frac{5}{32}$ and $c_L = \frac{1}{6}$ for all even $L \ge 6$ (so $c_L \ge \frac{5}{32}$ uniformly for all even $L \ge 4$).*
2. *(Exact strong-coupling monomer–dimer limit for $N = 1$.)* *Let $\mathcal{M}(\Lambda_L)$ be the set of all matchings (dimer covers) on $\Lambda_L$ and*
   $$P_{\mathrm{MD},L}(m) = \sum_{M \in \mathcal{M}(\Lambda_L)} m^{V - 2|M|}\left(\frac{1}{4}\right)^{|M|}.$$
   *Then for every even $L \ge 4$, $m > 0$, and $\beta > 0$,*
   $$\left|\frac{Z_{1,L}(\beta, m)}{Z_{0,L}(\beta)} - P_{\mathrm{MD},L}(m)\right| \;\le\; (m + 3)^V\, e^{-c_L/\beta},$$
   *and consequently*
   $$\lim_{\beta \to 0^+} \frac{Z_{1,L}(\beta, m)}{Z_{0,L}(\beta)} = P_{\mathrm{MD},L}(m), \qquad \lim_{\beta \to 0^+} \Sigma_{1,L}(\beta, m) = \frac{1}{V}\frac{P'_{\mathrm{MD},L}(m)}{P_{\mathrm{MD},L}(m)}.$$

### Proof of Theorem 4

**(1)** Since $d_0^* n = 0$, $n \perp \operatorname{im}(d_0)$, so $P_{(\ker d_1)^\perp} n = n - \bar n$ where $\bar n_\mu = \frac{1}{V}\sum_x n_\mu(x)$ is the constant harmonic projection. Summing $d_0^* n(x) = 0$ over any $(L\times L)$ slice $x_\mu = t$ shows that the slice flux $\Phi_\mu = \sum_{x_\mu = t} n_\mu(x) \in \mathbb{Z}$ is independent of $t$, so $\bar n_\mu = \Phi_\mu/L^2$.
- *Case A:* Some $\mu$ has $\bar n_\mu \notin \mathbb{Z}$ (i.e. $L^2 \nmid \Phi_\mu$). On each of the $L$ slices $x_\mu = t$, let $r = \Phi_\mu \bmod L^2 \in \{1, \dots, L^2 - 1\}$; minimizing $\sum_{x_\mu=t}(n_\mu(x) - \bar n_\mu)^2$ over integers summing to $\Phi_\mu$ gives at least $r(1 - r/L^2) \ge 1 - 1/L^2$. Summing over $L$ slices yields $\|n - \bar n\|_2^2 \ge L - 1/L$, which is $15/4$ at $L = 4$ and $\ge 35/6 > 4$ for $L \ge 6$.
- *Case B:* $\bar n_\mu = a_\mu \in \mathbb{Z}$ for all $\mu \in \{1, 2, 3\}$. Since $n \neq \bar n$, at least one direction $\mu$ is non-constant; on any slice where $n_\mu - a_\mu \not\equiv 0$, its sum is $0$, so it attains both a value $\ge +1$ and a value $\le -1$, contributing $\ge 2$ on that slice. If $n$ is non-constant in at least two directions, $\|n - \bar n\|_2^2 \ge 2 + 2 = 4$. If $n$ is non-constant in only one direction $\mu$, then $d_0^* n = 0$ forces $n_\mu$ to be independent of $x_\mu$, so all $L$ slices contribute $\ge 2$, giving $\ge 2L \ge 8$.
Combining Cases A and B proves the sharp lower bound on $\|P_{(\ker d_1)^\perp} n\|_2^2$. Since $\lambda_{\max}(d_1^* d_1) = 12$ (Theorem 3(1)), $\langle n, (d_1^* d_1)^+ n\rangle \ge \frac{1}{12}\|P_{(\ker d_1)^\perp} n\|_2^2 \ge 2 c_L$.
For the expectation, $\sum_{x} n_\mu(x) = \sum_{t=0}^{L-1}\Phi_\mu = L\Phi_\mu$, so $\langle n, h/L\rangle = \sum_\mu \frac{h_\mu}{L}\sum_x n_\mu(x) = \Phi(n)\cdot h$, and $\langle n, \theta^\perp\rangle = \langle P_{(\ker d_1)^\perp} n, \theta^\perp\rangle$. Since $\theta^\perp$ and $h$ are independent under $\mu_{\beta,L}$,
$$\mathbb{E}_{\mu_{\beta,L}}\bigl[e^{i\langle n, \theta^\perp + h/L\rangle}\bigr] = \mathbb{E}\bigl[e^{i\langle n, \theta^\perp\rangle}\bigr]\int_{[0,2\pi)^3} e^{i\Phi(n)\cdot h}\frac{dh}{(2\pi)^3} = \exp\!\Bigl(-\frac{1}{2\beta}\langle n, (d_1^* d_1)^+ n\rangle\Bigr)\,\mathbf{1}[\Phi(n) = 0],$$
using the Gaussian characteristic function of $\theta^\perp \sim \mathcal{N}(0, \beta^{-1}(d_1^* d_1)^+)$ and $\Phi(n) \in \mathbb{Z}^3$. If $\Phi(n) \neq 0$ the holonomy average vanishes; this includes $n \in H^1(\Lambda_L;\mathbb{Z})\setminus\{0\}$ (where $n_\mu \equiv q_\mu$ and $\Phi = L^2 q$) and the straight $L = 4$ winding loop ($\Phi = (1,0,0)$). If $\Phi(n) = 0$ and $n \neq 0$, then $\bar n = 0$, so $P_{(\ker d_1)^\perp} n = n \neq 0$ and the Gaussian factor is $\le e^{-c_L/\beta}$ by the norm bound above. The upper bound, which is all that part (2) uses, therefore holds for every $n \neq 0$.

*Remark (revision 2).* When $\Phi(n) = 0$, Case A cannot occur, and Case B with $a = 0$ gives $\|n\|_2^2 \ge 4$, attained by a single plaquette loop for every even $L \ge 4$. Hence all characters with a nonzero expectation decay at least like $e^{-1/(6\beta)}$, also at $L = 4$; the stated constant $c_4 = 5/32$ remains valid but is not sharp for the expectation.

**(2)** Expand $\det(m + D_\theta) = \sum_{\sigma \in S_V} \operatorname{sgn}(\sigma)\prod_{x\in\Lambda_L} (m + D_\theta)_{x,\sigma(x)} = \sum_{n\in\mathbb{Z}^{3V}} c_n(m) e^{i\langle n, \theta\rangle}$. By gauge invariance, $c_n(m) = 0$ unless $d_0^* n = 0$. For a permutation $\sigma$ contributing to $n = 0$, every directed edge $(x, x+\hat\mu)$ used by $\sigma$ must be traversed in the opposite direction $(x+\hat\mu, x)$ as well (since each vertex has out-degree $1$ and in-degree $1$, no edge can be traversed twice in the same direction). Hence $\sigma$ decomposes into fixed points (monomers, weight $m$) and disjoint 2-cycles along lattice edges (dimers). Each dimer on $(x, x+\hat\mu)$ contributes transposition sign $(-1)$ times $(D_\theta)_{x,x+\hat\mu}(D_\theta)_{x+\hat\mu,x} = (\frac{1}{2}\eta_\mu(x) e^{i\theta})(-\frac{1}{2}\eta_\mu(x) e^{-i\theta}) = -\frac{1}{4}$, so net weight $(-1)(-\frac{1}{4}) = +\frac{1}{4}$. Thus $c_0(m) = P_{\mathrm{MD},L}(m)$.
By the $\ell^1$ row bound on the Leibniz expansion, $\sum_n |c_n(m)| \le \prod_{x\in\Lambda_L} \sum_{y\in\Lambda_L} |(m+D_\theta)_{x,y}| = (m + 3)^V$. Applying part (1) term by term gives
$$\left|\mathbb{E}_{\mu_{\beta,L}}[\det(m+D_\theta)] - P_{\mathrm{MD},L}(m)\right| \le \sum_{n\neq 0} |c_n(m)|\, e^{-c_L/\beta} \le (m+3)^V e^{-c_L/\beta}.$$
Applying the same argument to $\partial_m \det(m+D_\theta) = \det(m+D_\theta)\operatorname{Tr}(m+D_\theta)^{-1}$ (whose $n=0$ term is $P'_{\mathrm{MD},L}(m)$) and dividing by $V Z_{1,L}(\beta,m)/Z_{0,L}(\beta) \to V P_{\mathrm{MD},L}(m) > 0$ yields $\lim_{\beta\to 0^+}\Sigma_{1,L}(\beta, m) = \frac{1}{V}P'_{\mathrm{MD},L}(m)/P_{\mathrm{MD},L}(m)$. $\square$

---

## 6. Theorem 5: Free-Field Holonomy-Tiling Identity, Watson-Integral Asymptotics, and Weak-Coupling Limit

**Theorem 5.** *Let $L \ge 4$ be even and $m > 0$.*
1. *(Exact quenched free-field holonomy-tiling identity — zero finite-volume error.)* *At $\beta = \infty$ ($\theta^\perp = 0$) and $N = 0$,*
   $$\Sigma_{0,L}(\infty, m) := \int_{[0,2\pi)^3}\frac{dh}{(2\pi)^3}\frac{1}{V}\operatorname{Tr}(m + D_{h/L})^{-1} = \int_{[0,2\pi)^3}\frac{d^3 p}{(2\pi)^3}\frac{m}{m^2 + \sum_{\mu=1}^3\sin^2 p_\mu} =: \Sigma_{\mathrm{free}}(m)$$
   *identically for every even $L \ge 4$.*
2. *(Exact small-mass Watson-integral asymptotics.)* *As $m \to 0^+$,*
   $$\Sigma_{\mathrm{free}}(m) = \frac{2}{3} I_{\mathrm{SC}}\, m - \frac{2}{\pi} m^2 + O(m^3),$$
   *where $I_{\mathrm{SC}} = \int_{[0,2\pi)^3}\frac{d^3 q}{(2\pi)^3}\frac{3}{3 - \cos q_1 - \cos q_2 - \cos q_3} = \frac{\sqrt{6}}{32\pi^3}\Gamma(\tfrac{1}{24})\Gamma(\tfrac{5}{24})\Gamma(\tfrac{7}{24})\Gamma(\tfrac{11}{24}) \approx 1.516386$ is three times the 3D simple-cubic Watson integral $W_{\mathrm{SC}} = \frac{\sqrt{6}}{96\pi^3}\Gamma(\tfrac{1}{24})\Gamma(\tfrac{5}{24})\Gamma(\tfrac{7}{24})\Gamma(\tfrac{11}{24}) \approx 0.505462$ [Watson 1939; Glasser–Zucker 1977]. (Revision 2: the first submitted version printed the prefactor $\sqrt{6}/(96\pi^3)$, which is the closed form of $W_{\mathrm{SC}}$, not of $I_{\mathrm{SC}}$; the verifier now certifies both values with rational interval arithmetic.)*
3. *(Exact $\beta \to \infty$ limit at fixed $(L, m)$ and non-commutativity of limits.)* *For every fixed even $L \ge 4$, $m > 0$, and real $N \ge 0$,*
   $$\lim_{\beta\to\infty}\Sigma_{N,L}(\beta, m) = \Sigma_{N,L}(\infty, m), \qquad \text{and} \qquad \lim_{L\to\infty}\Sigma_{N,L}(\infty, m) = \Sigma_{\mathrm{free}}(m).$$
   *Hence $\lim_{m\to 0^+}\lim_{L\to\infty}\lim_{\beta\to\infty}\Sigma_{N,L}(\beta,m) = 0$, whereas the PC-90858 Task asks about the opposite order $\lim_{\beta\to\infty}\beta^2\limsup_{m\to 0^+}\limsup_{L\to\infty}\Sigma_{1,L}(\beta,m)$.*

### Proof of Theorem 5

**(1)** For a flat gauge field $\theta_\mu(x) = h_\mu/L$, the curvature vanishes, so $\{D_{h/L,\mu}, D_{h/L,\nu}\} = 0$ for $\mu \neq \nu$ and $-D_{h/L}^2 = -\sum_{\mu=1}^3 D_{h/L,\mu}^2$ is diagonal in the Fourier basis $e^{ik\cdot x}$ ($k \in \frac{2\pi}{L}\{0,\dots,L-1\}^3$) with eigenvalues $\sum_{\mu=1}^3\sin^2(k_\mu + h_\mu/L)$. As $h$ ranges over $[0, 2\pi)^3$, the $L^3$ cubes $k + [0, 2\pi/L)^3$ partition $[0, 2\pi)^3$ into $L^3$ disjoint cubes of measure $(2\pi/L)^3$. Changing variables $p = k + h/L$ on each cube gives
$$\Sigma_{0,L}(\infty, m) = \sum_{k} \int_{k + [0,2\pi/L)^3} \frac{d^3 p}{(2\pi)^3} \frac{m}{m^2 + \sum_{\mu=1}^3\sin^2 p_\mu} = \Sigma_{\mathrm{free}}(m).$$

**(2)** Write $\frac{m}{m^2 + s(p)} = \frac{m}{s(p)} - \frac{m^3}{s(p)(m^2 + s(p))}$ where $s(p) = \sum_{\mu=1}^3 \sin^2 p_\mu$. Using $\sin^2 p_\mu = \frac{1 - \cos(2p_\mu)}{2}$ and setting $q_\mu = 2p_\mu$ (periodicity on $[0, 2\pi)^3$),
$$\int_{[0,2\pi)^3}\frac{d^3 p}{(2\pi)^3}\frac{1}{s(p)} = 2\int_{[0,2\pi)^3}\frac{d^3 q}{(2\pi)^3}\frac{1}{3 - \cos q_1 - \cos q_2 - \cos q_3} = \frac{2}{3}I_{\mathrm{SC}}.$$
For the remainder, $s(p)$ vanishes quadratically at the $8$ Brillouin-zone corners $p_* \in \{0, \pi\}^3$, where $s(p_* + u) = |u|^2 - \frac{1}{3}\sum_\mu u_\mu^4 + O(|u|^6)$. Restricting to balls $|u| < \delta$ around the $8$ corners (the complement contributes $O(m^3)$), substituting $u = m w$ yields
$$-8\, m^2 \int_{|w|<\delta/m}\frac{d^3 w}{(2\pi)^3}\frac{1}{|w|^2(1 + |w|^2)} + O(m^3) = -8\, m^2 \cdot \frac{4\pi}{(2\pi)^3}\int_0^\infty \frac{dw}{1 + w^2} + O(m^3) = -\frac{2}{\pi} m^2 + O(m^3).$$

**(3)** In the rescaled measure $\mu_0(d\phi^\perp, dh)$, $|e^{i\alpha} - 1| \le |\alpha|$ implies $\|D_{\beta^{-1/2}\phi^\perp + h/L} - D_{h/L}\|_{\mathrm{op}} \le \frac{3}{\sqrt{\beta}}\|\phi^\perp\|_\infty \to 0$ pointwise as $\beta \to \infty$. Since $\det(m + D_\theta)^N \le (m+3)^{NV}$ and $\frac{1}{V}\operatorname{Tr}(m+D_\theta)^{-1} \le \frac{1}{m}$ are uniformly bounded, the Dominated Convergence Theorem yields $\lim_{\beta\to\infty}\Sigma_{N,L}(\beta,m) = \Sigma_{N,L}(\infty, m)$.
Finally, for fixed $m > 0$, $p \mapsto \log(m^2 + \sum \sin^2 p_\mu)$ is real-analytic and $2\pi$-periodic, so by Poisson summation its Riemann sum $\frac{1}{V}\sum_k \log(m^2 + \sum \sin^2(k_\mu + h_\mu/L))$ converges uniformly in $h \in [0, 2\pi)^3$ at an exponential rate $O(e^{-c_m L})$ to $2 f_{\mathrm{free}}(m)$. Hence $\frac{1}{V}\operatorname{Tr}(m+D_{h/L})^{-1} \to \Sigma_{\mathrm{free}}(m)$ uniformly in $h$, which implies $\lim_{L\to\infty}\Sigma_{N,L}(\infty, m) = \Sigma_{\mathrm{free}}(m)$ for every $N \ge 0$. $\square$

---

## 7. Attribution and Exact Verification Summary

- **Model & problem formulation:** Physics Commons `PC-90858` (issue `#7195`), formalized from S. J. Hands, J. B. Kogut, L. Scorzato, C. G. Strouthos, *Phys. Rev. B* **70**, 104501 (2004) [2].
- **Reflection-positivity flux-phase method:** E. H. Lieb, *Phys. Rev. Lett.* **73**, 2158 (1994) (adapted here to the 3D staggered anti-Hermitian Dirac operator $D_\theta$ on even tori $\Lambda_L$ with explicit forest cut gauge-fixing and $L \bmod 4$ cut-phase rule).
- **Strong-coupling monomer–dimer context:** L. Taggi, `arXiv:1909.06558v4` [12]; M. Salmhofer and E. Seiler, *Commun. Math. Phys.* **139**, 395–431 (1991) [13]; Theorem 4 supplies the rigorous exponential convergence proof $O(e^{-5/(32\beta)})$ from the noncompact Gaussian + holonomy measure to the monomer–dimer gas.
- **3D Watson integral:** G. N. Watson, *Q. J. Math.* **10**, 266–276 (1939); M. L. Glasser and I. J. Zucker, *Proc. Natl. Acad. Sci. USA* **74**, 1800–1801 (1977).
- **Exact computational certificate:** `verify_certificate.py` (pure Python 3 stdlib, exact `Fraction` and $\mathbb{Q}(i)$ arithmetic, refuses `-O` with exit code `2`) verifies **127 exact positive checks + 14/14 negative controls** (revision 3) (`ALL_CHECKS_PASSED`; see `check_output.txt`).
