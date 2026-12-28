# Exact One-Kick Reduction, Symmetry and Revival-Time Laws, Small-Impulse No-Go Bound, and Conditional Reduction for Two-Kick Quantum Rotor Orientation (PC-91190)

## 1. Problem Setup and Notation

Let $\mathcal{H} = L^2(S^2, d\sigma/(4\pi))$ denote the Hilbert space of square-integrable functions on the unit sphere equipped with uniform probability measure. For azimuthally symmetric ($m = 0$) states, $\mathcal{H}_0 \subset \mathcal{H}$ is unitarily isomorphic to $L^2([-1, 1], dz/2)$ via $z = \cos\theta \in [-1, 1]$, with orthonormal basis
$$
\phi_j(z) = \sqrt{2j+1}\, P_j(z), \qquad j = 0, 1, 2, \dots,
$$
where $P_j$ is the $j$-th Legendre polynomial, satisfying $\frac{1}{2}\int_{-1}^1 P_j(z) P_k(z)\, dz = \frac{\delta_{jk}}{2j+1}$ and the three-term recurrence
$$
z P_j(z) = \frac{j+1}{2j+1} P_{j+1}(z) + \frac{j}{2j+1} P_{j-1}(z), \qquad j \ge 0,
$$
with $P_{-1} \equiv 0$. Let $Z$ be multiplication by $z = \cos\theta$ on $\mathcal{H}_0$. In the orthonormal basis $\{\phi_j\}_{j \ge 0}$, $Z$ is a bounded self-adjoint Jacobi (symmetric tridiagonal) operator with $\|Z\| = 1$, zero diagonal, and off-diagonal entries
$$
Z_{j, j+1} = Z_{j+1, j} = \langle \phi_j, Z \phi_{j+1} \rangle = \frac{j+1}{\sqrt{(2j+1)(2j+3)}}, \qquad j \ge 0.
$$
The ideal dipole kick and free-rotor evolution operators are the unitary operators
$$
K_A = e^{i A Z}, \qquad U_s = e^{i s \Delta / 2}, \qquad A \in \mathbb{R},\; s \ge 0,
$$
where the spherical Laplacian $\Delta$ satisfies $\Delta \phi_j = -j(j+1)\phi_j$, so
$$
U_s \phi_j = e^{-i s T_j} \phi_j, \qquad T_j := \frac{j(j+1)}{2} \in \mathbb{Z}_{\ge 0}.
$$
Starting from the uniform state $1 = \phi_0$, define the two-kick state and signed orientation functional
$$
\psi(A, B, s, t) = U_t K_B U_s K_A 1, \qquad F_Q(A, B, s, t) = \langle \psi(A, B, s, t), Z \psi(A, B, s, t) \rangle,
$$
with unrestricted quantum supremum
$$
Q = \sup_{A, B \in \mathbb{R},\; s, t \ge 0} |F_Q(A, B, s, t)|.
$$
The cold classical two-kick benchmark is
$$
C(a, b, c) = \frac{1}{2}\int_0^\pi \sin\theta\, \cos\!\big(\theta - b\sin\theta - c\sin(\theta - a\sin\theta)\big)\, d\theta, \qquad C = \sup_{a, b, c \in \mathbb{R}} |C(a, b, c)|.
$$
In the problem's baseline submission (Zhang and Cui [5]), it is proved that $Q \ge C$ via an $O(h^2)$ semiclassical limit $F_Q(a/s, c/t, s, t) \to C(a, b, c)$ (with $a = As$, $b = A(s+t)$, $c = Bt$), and $C$ is enclosed by $0.97266306581277167 < C < 0.97266306581277168$, leaving the reverse inequality $Q \le C$ (equivalently $Q = C$) open.

In this paper we establish five unconditional theorems---all independently certified in pure integer/rational interval arithmetic with zero floating-point operations---together with an Exact Conditional Reduction Theorem isolating the exact remaining open domain for $Q = C$:

1. **Theorem 1 (Exact One-Kick Reduction & Boundary Resolution):** The exact closed-form identity $Q_1(A, t) = \cos(t/2)\, C_1(2A\sin(t/2))$ for all $A, t \in \mathbb{R}$, unconditionally proving $Q_1 = C_1$, strict sub-classicality $|Q_1(A,t)| < C_1$ for all finite $(A,t)$, the exact negative $O(h^2)$ stationary semiclassical correction $\kappa_1(b_1^*) = -\frac{1}{8}C_1(b_1^*) < -\frac{93}{1000}$, the global rational enclosure $\frac{749}{1000} < C_1 < \frac{3}{4}$, and complete resolution of the degenerate two-kick boundary $\{A=0\}\cup\{B=0\}\cup\{s=0\}\cup\{t=0\}$.
2. **Theorem 2 (Symmetry Group, Periodicity, Revival-Corner Vanishing, $s=\pi$ Parity, and Sharp $t$-RMS Ceiling):** Exact $2\pi$-periodicity in both $s$ and $t$, exact $\mathbb{Z}_2 \times \mathbb{Z}_2$ symmetries, exact vanishing on all four half-revival corners $(s, t) \in \{0, \pi\}^2$, exact anti-unitary parity $P(U_\pi K_A 1) = \overline{U_\pi K_A 1}$ implying spatial evenness $|(U_\pi K_A 1)(z)|^2 = |(U_\pi K_A 1)(-z)|^2$, and the sharp uniform $t$-RMS bound $\frac{1}{2\pi}\int_0^{2\pi} \langle U_t \chi, Z U_t \chi \rangle^2\, dt \le \frac{1}{6}$ for all unit vectors $\chi \in \mathcal{H}_0$.
3. **Theorem 3 (Minimum Spectral Cutoff & Infinite-Dimensional Small-Impulse No-Go Theorem):** Exact rational certification of the Legendre spectral threshold $\frac{968}{1000} < x_{\max}(9) < \frac{9682}{10000} < C < \frac{9739}{10000} < x_{\max}(10)$ (so $J = 9$, i.e. 10 angular-momentum levels, is the exact minimum cutoff capable of exceeding $C$), and an unconditional infinite-dimensional small-impulse no-go bound proving $|F_Q(A, B, s, t)| < \frac{9719}{10000} < C$ for every $(A, B, s, t)$ with $|A| + |B| \le \frac{7}{2}$ and all $s, t \ge 0$ (including all revival timings).
4. **Theorem 4 (Self-Contained Pure-Rational Classical Lower Anchors):** Pure-rational quadrature with exact analytic second-derivative error bounds certifying $C > \frac{9725}{10000}$ and $C_{\mathrm{diag}} := \sup_{a, c} |C(a, a, c)| > \frac{9717}{10000}$.
5. **Theorem 5 (Pure-Rational Infinite-Dimensional Two-Kick Quantum Witness):** Pure-rational certification with exact infinite-dimensional Bessel, Taylor, and telescoping $L^2$-spill remainder bounds proving $F_Q(1, 10, \frac{8}{5}, \frac{13}{100}) \in [0.95859318, 0.95859329] > \frac{9585}{10000}$ (strictly exceeding $C_1 < \frac{3}{4}$ and the two-kick benchmark $0.9078$ of Dion, Keller, and Atabek [1]).
6. **Theorem 6 (Exact Conditional Reduction Theorem):** Reduction of $Q = C$ to a uniform upper bound on the single reduced open complement $\Omega_{\mathrm{red}} = \{(A, B, s, t) \in (0, \infty) \times (\mathbb{R}\setminus\{0\}) \times (0, \pi) \times (0, 2\pi) : |A| + |B| > \frac{7}{2}\}$, with an explicit audit of the semiclassical peak, revival-neighborhood, and intermediate-impulse regimes.

---

## 2. Theorem 1: Exact One-Kick Quantum-Classical Reduction and Complete Boundary Resolution

Define the one-kick quantum and classical orientation functionals by
$$
Q_1(A, t) := \langle U_t K_A 1, Z U_t K_A 1 \rangle, \qquad C_1(b) := \frac{1}{2}\int_0^\pi \sin\theta\, \cos(\theta - b\sin\theta)\, d\theta.
$$

**Lemma 1.1 (Parity Simplification and Lipschitz Continuity of $C_1$).**
*For every $b \in \mathbb{R}$,*
$$
C_1(b) = \frac{1}{2}\int_0^\pi \sin^2\theta\, \sin(b\sin\theta)\, d\theta = \int_0^{\pi/2} \sin^2\theta\, \sin(b\sin\theta)\, d\theta.
$$
*Moreover, $C_1$ is odd ($C_1(-b) = -C_1(b)$), smooth on $\mathbb{R}$, and globally $\frac{2}{3}$-Lipschitz: $|C_1'(b)| \le \frac{2}{3}$ for all $b \in \mathbb{R}$.*

*Proof.* Expanding $\cos(\theta - b\sin\theta) = \cos\theta\cos(b\sin\theta) + \sin\theta\sin(b\sin\theta)$, the first integrand $\sin\theta\cos\theta\cos(b\sin\theta)$ is odd under $\theta \mapsto \pi - \theta$, so its integral over $[0, \pi]$ vanishes. The second integrand $\sin^2\theta\sin(b\sin\theta)$ is even under $\theta \mapsto \pi - \theta$, yielding $C_1(b) = \int_0^{\pi/2} \sin^2\theta\sin(b\sin\theta)\, d\theta$. Differentiating under the integral sign gives
$$
|C_1'(b)| = \left|\int_0^{\pi/2} \sin^3\theta\, \cos(b\sin\theta)\, d\theta\right| \le \int_0^{\pi/2} \sin^3\theta\, d\theta = \frac{2}{3}. \qquad \square
$$

**Theorem 1 (Exact One-Kick Quantum-Classical Identity & Boundary Resolution).**
1. *For all $A, t \in \mathbb{R}$,*
   $$
   Q_1(A, t) = 2 \sum_{j=0}^\infty (j+1) \sin((j+1)t)\, j_j(A)\, j_{j+1}(A) = \cos\!\left(\frac{t}{2}\right)\, C_1\!\left(2 A \sin\!\left(\frac{t}{2}\right)\right),
   $$
   *where $j_n(A)$ denotes the spherical Bessel function of the first kind.*
2. *Consequently, $Q_1 := \sup_{A \in \mathbb{R},\, t \ge 0} |Q_1(A, t)| = C_1 := \sup_{b \in \mathbb{R}} |C_1(b)|$. Moreover, for every finite $(A, t) \in \mathbb{R}^2$, the inequality is strict:*
   $$
   |Q_1(A, t)| < C_1.
   $$
3. *Along the semiclassical path $(A, t) = (b/h, h)$ as $h \to 0$,*
   $$
   Q_1\!\left(\frac{b}{h}, h\right) = C_1(b) - \frac{h^2}{24}\big(3 C_1(b) + b C_1'(b)\big) + O(h^4).
   $$
   *In particular, at any interior maximizer $b_1^*$ of $C_1$ (where $C_1'(b_1^*) = 0$ and $C_1(b_1^*) = C_1$), the $O(h^2)$ correction is strictly negative:*
   $$
   \kappa_1(b_1^*) = -\frac{1}{8} C_1 < -\frac{93}{1000} < 0.
   $$
4. *The one-kick ceiling satisfies the global pure-rational enclosure*
   $$
   \frac{749}{1000} < C_1 < \frac{3}{4}.
   $$
5. *On the entire degenerate boundary $\{A = 0\} \cup \{B = 0\} \cup \{s = 0\} \cup \{t = 0\}$ of the two-kick problem,*
   $$
   |F_Q(A, B, s, t)| \le C_1 < \frac{3}{4} < C.
   $$

*Proof.*
**(1)** By the Rayleigh plane-wave expansion on $S^2$,
$$
(K_A 1)(z) = e^{i A z} = \sum_{j=0}^\infty (2j+1) i^j j_j(A) P_j(z) = \sum_{j=0}^\infty \sqrt{2j+1}\, i^j j_j(A)\, \phi_j(z).
$$
Hence $c_j := \langle \phi_j, U_t K_A 1 \rangle = \sqrt{2j+1}\, i^j j_j(A) e^{-i t T_j}$. Using $T_{j+1} - T_j = j + 1$ and $Z_{j, j+1} = \frac{j+1}{\sqrt{(2j+1)(2j+3)}}$, the square roots cancel:
$$
\overline{c_j} c_{j+1} Z_{j, j+1} = (j+1) (-i)^j i^{j+1} e^{i t T_j - i t T_{j+1}} j_j(A) j_{j+1}(A) = i (j+1) e^{-i (j+1) t} j_j(A) j_{j+1}(A).
$$
Taking $2\operatorname{Re}\sum_{j=0}^\infty$ yields the exact Bessel series
$$
Q_1(A, t) = 2 \sum_{j=0}^\infty (j+1) \sin((j+1)t)\, j_j(A) j_{j+1}(A) = 2 \sum_{k=1}^\infty k \sin(k t)\, j_{k-1}(A) j_k(A).
$$
For $A = 0$ both sides vanish identically. For $A \ne 0$, recall Nicholson's / Neumann's product integral for Bessel functions ($\operatorname{Re}(\mu + \nu) > -1$):
$$
J_\mu(A) J_\nu(A) = \frac{2}{\pi} \int_0^{\pi/2} J_{\mu+\nu}(2 A \cos\phi) \cos((\mu - \nu)\phi)\, d\phi.
$$
Setting $\mu = k - \frac{1}{2}$ and $\nu = k + \frac{1}{2}$ (so $\mu + \nu = 2k$, $\mu - \nu = -1$) and substituting $\theta = \frac{\pi}{2} - \phi$ gives
$$
J_{k-1/2}(A) J_{k+1/2}(A) = \frac{2}{\pi} \int_0^{\pi/2} J_{2k}(2A\sin\theta) \sin\theta\, d\theta = \frac{1}{\pi}\int_0^\pi \sin\theta\, J_{2k}(2A\sin\theta)\, d\theta.
$$
Since $j_n(A) = \sqrt{\frac{\pi}{2A}} J_{n+1/2}(A)$, multiplying by $\frac{\pi}{2A}$ yields
$$
j_{k-1}(A) j_k(A) = \frac{1}{2A} \int_0^\pi \sin\theta\, J_{2k}(2A\sin\theta)\, d\theta, \qquad k \ge 1.
$$
Substituting this into the series for $Q_1(A, t)$, note that $|J_{2k}(x)| \le \frac{(|x|/2)^{2k}}{(2k)!}$ decays super-exponentially in $k$ uniformly on $\theta \in [0, \pi]$ and $t \in \mathbb{R}$, justifying term-by-term interchange of summation, integration, and differentiation:
$$
Q_1(A, t) = \frac{1}{A} \sum_{k=1}^\infty k \sin(kt) \int_0^\pi \sin\theta\, J_{2k}(2A\sin\theta)\, d\theta = -\frac{1}{2A} \frac{d}{dt} \int_0^\pi \sin\theta \left(J_0(2A\sin\theta) + 2\sum_{k=1}^\infty J_{2k}(2A\sin\theta)\cos(kt)\right) d\theta.
$$
By the Jacobi-Anger expansion $\cos(w\sin(t/2)) = J_0(w) + 2\sum_{k=1}^\infty J_{2k}(w)\cos(kt)$ with $w = 2A\sin\theta$, the integrand inside the derivative equals $\sin\theta\, \cos(2A\sin\theta\sin(t/2))$. Differentiating with respect to $t$ yields
$$
Q_1(A, t) = -\frac{1}{2A} \int_0^\pi \sin\theta \left(-A\sin\theta\cos\!\left(\frac{t}{2}\right) \sin\!\left(2A\sin\theta\sin\!\left(\frac{t}{2}\right)\right)\right) d\theta = \cos\!\left(\frac{t}{2}\right)\, C_1\!\left(2A\sin\!\left(\frac{t}{2}\right)\right).
$$

**(2)** Since $|\cos(t/2)| \le 1$, $|Q_1(A, t)| \le |C_1(2A\sin(t/2))| \le C_1$ for all $A, t \in \mathbb{R}$. Conversely, for any $b \in \mathbb{R}$, taking $t \to 0^+$ and $A = b / (2\sin(t/2))$ gives $Q_1(A, t) = \cos(t/2) C_1(b) \to C_1(b)$, so $Q_1 = C_1$. For strict inequality at finite $(A, t)$: if $|\cos(t/2)| = 1$ then $\sin(t/2) = 0$ and $Q_1(A, t) = \pm C_1(0) = 0 < C_1$; if $|\cos(t/2)| < 1$ then $|Q_1(A, t)| \le |\cos(t/2)| C_1 < C_1$.

**(3)** Expanding $\cos(h/2) = 1 - \frac{h^2}{8} + O(h^4)$ and $\frac{2b}{h}\sin(h/2) = b - \frac{b}{24}h^2 + O(h^4)$ in $Q_1(b/h, h) = \cos(h/2) C_1(\frac{2b}{h}\sin(h/2))$ immediately gives $C_1(b) - \frac{h^2}{24}(3 C_1(b) + b C_1'(b)) + O(h^4)$. At a maximizer $b_1^*$, $C_1'(b_1^*) = 0$ and $C_1(b_1^*) = C_1 > \frac{749}{1000}$, so $\kappa_1(b_1^*) = -\frac{1}{8}C_1 < -\frac{749}{8000} < -\frac{93}{1000}$.

**(4)** For the lower bound, pure-rational midpoint quadrature of $C_1(b) = \int_0^{\pi/2} \sin^2\theta\sin(b\sin\theta)\, d\theta$ at $b = \frac{17729}{10000}$ with $M = 200$ and exact second-derivative bound $|g''(\theta)| \le 2 + 4|b| + b^2$ certifies $C_1(\frac{17729}{10000}) \in [0.749005, 0.749105] > \frac{749}{1000}$ (Certificate P05).
For the global upper bound $|C_1(b)| < \frac{3}{4}$ for all $b \in \mathbb{R}$, by oddness it suffices to consider $b \ge 0$. For $b \ge 13$ and $\delta = \frac{2}{5} \in (0, \pi/2)$, split the integral at $\frac{\pi}{2} - \delta$:
$$
\left|\int_{\pi/2 - \delta}^{\pi/2} \sin^2\theta\sin(b\sin\theta)\, d\theta\right| \le \delta.
$$
On $[0, \frac{\pi}{2} - \delta]$, write $\sin(b\sin\theta) = -\frac{1}{b\cos\theta}\frac{d}{d\theta}\cos(b\sin\theta)$ and integrate by parts with $w(\theta) = \frac{\sin^2\theta}{\cos\theta}$:
$$
\int_0^{\pi/2 - \delta} w(\theta)\left(-\frac{1}{b}\frac{d}{d\theta}\cos(b\sin\theta)\right) d\theta = -\frac{1}{b}\Big[w(\theta)\cos(b\sin\theta)\Big]_0^{\pi/2 - \delta} + \frac{1}{b}\int_0^{\pi/2 - \delta} w'(\theta)\cos(b\sin\theta)\, d\theta.
$$
Since $w(0) = 0$ and $w'(\theta) = \frac{\sin\theta(2 - \sin^2\theta)}{\cos^2\theta} > 0$ on $(0, \pi/2)$, we have $\int_0^{\pi/2 - \delta} |w'(\theta)|\, d\theta = w(\frac{\pi}{2} - \delta) = \frac{\cos^2\delta}{\sin\delta}$, hence
$$
|C_1(b)| \le \delta + \frac{2}{b}\frac{\cos^2\delta}{\sin\delta}.
$$
At $\delta = \frac{2}{5}$ and $b \ge 13$, Certificate P06 verifies $\frac{2}{5} + \frac{2}{13}\frac{\cos^2(2/5)}{\sin(2/5)} \le 0.735157 < \frac{3}{4}$. On the compact interval $[0, 13]$, Lemma 1.1 gives $|C_1(b)| \le |C_1(m)| + \frac{2}{3} h$ on every subinterval $[m - h, m + h]$; Certificate P07 covers $[0, 13]$ with 110 adaptive intervals and certifies $\max_{b \in [0, 13]} |C_1(b)| \le 0.749987 < \frac{3}{4}$.

**(5)** On the degenerate boundary: if $A = 0$, $U_s K_0 1 = 1$ so $F_Q(0, B, s, t) = Q_1(B, t)$; if $B = 0$, $U_t K_0 U_s K_A 1 = U_{t+s} K_A 1$ so $F_Q(A, 0, s, t) = Q_1(A, s+t)$; if $s = 0$, $K_B U_0 K_A = K_{A+B}$ so $F_Q(A, B, 0, t) = Q_1(A+B, t)$; if $t = 0$, $K_B$ commutes with $Z$ so $F_Q(A, B, s, 0) = \langle U_s K_A 1, K_B^* Z K_B U_s K_A 1 \rangle = Q_1(A, s)$. In all four cases $|F_Q| \le C_1 < \frac{3}{4} < C$. $\square$

---

## 3. Theorem 2: Symmetry Group, Periodicity, Revival-Corner Vanishing, $s=\pi$ Parity, and Sharp $t$-RMS Ceiling

Let $P: \mathcal{H}_0 \to \mathcal{H}_0$ be the antipodal parity involution $(Pf)(z) = f(-z)$. Then $P \phi_j = (-1)^j \phi_j$, $P 1 = 1$, $P Z P = -Z$, $P K_A P = K_{-A}$, and $P U_s P = U_s$. Let $\mathcal{C}$ denote pointwise complex conjugation $(\mathcal{C} f)(z) = \overline{f(z)}$; since $\phi_j$ and $Z$ are real, $\mathcal{C} 1 = 1$, $\mathcal{C} Z \mathcal{C} = Z$, $\mathcal{C} K_A \mathcal{C} = K_{-A}$, and $\mathcal{C} U_s \mathcal{C} = U_{-s}$.

**Theorem 2 (Exact Symmetries, Revival Laws, and Sharp $t$-RMS Ceiling).**
1. *(Exact $2\pi$-periodicity)* Because $T_j = j(j+1)/2 \in \mathbb{Z}_{\ge 0}$ for every $j \ge 0$, $U_{s + 2\pi} = U_s$ and $U_{t + 2\pi} = U_t$ on $\mathcal{H}_0$. Hence $F_Q(A, B, s, t)$ is $2\pi$-periodic in both $s$ and $t$.
2. *(Exact $\mathbb{Z}_2 \times \mathbb{Z}_2$ symmetry group)* For all $A, B, s, t \in \mathbb{R}$,
   $$
   F_Q(-A, -B, s, t) = -F_Q(A, B, s, t), \qquad F_Q(-A, -B, -s, -t) = F_Q(A, B, s, t), \qquad F_Q(A, B, 2\pi - s, 2\pi - t) = -F_Q(A, B, s, t).
   $$
   Consequently, $Q = \sup\{|F_Q(A, B, s, t)| : A \ge 0,\; B \in \mathbb{R},\; s \in [0, \pi],\; t \in [0, 2\pi)\}$.
3. *(Exact half-revival corner vanishing)* For all four corners $(s, t) \in \{0, \pi\}^2$ and all $A, B \in \mathbb{R}$,
   $$
   F_Q(A, B, s, t) = 0.
   $$
4. *(Exact $s = \pi$ anti-unitary parity theorem)* For every $A \in \mathbb{R}$,
   $$
   P(U_\pi K_A 1) = \overline{U_\pi K_A 1}.
   $$
   In particular, the spatial probability density $|(U_\pi K_A 1)(z)|^2$ is strictly even in $z = \cos\theta$ ($\theta \leftrightarrow \pi - \theta$) for every $A \in \mathbb{R}$, and $\langle U_\pi K_A 1, Z U_\pi K_A 1 \rangle = 0$.
5. *(Exact sharp $t$-RMS ceiling and Markov localization)* For every unit vector $\chi \in \mathcal{H}_0$ (in particular $\chi = K_B U_s K_A 1$ for any $(A, B, s) \in \mathbb{R}^3$),
   $$
   \frac{1}{2\pi}\int_0^{2\pi} \langle U_t \chi, Z U_t \chi \rangle^2\, dt \le \frac{1}{6},
   $$
   with equality attained at $\chi = \frac{1}{\sqrt{2}}(\phi_0 + \phi_1)$. Consequently, $\operatorname{RMS}_t |F_Q(A, B, s, t)| \le \frac{1}{\sqrt{6}} < \frac{41}{100}$ uniformly over all $(A, B, s) \in \mathbb{R}^3$, and for every $\lambda > 0$,
   $$
   \frac{\mu\big(\{t \in [0, 2\pi) : |F_Q(A, B, s, t)| \ge \lambda\}\big)}{2\pi} \le \frac{1}{6\lambda^2} \qquad \Big(\text{e.g. } \le \frac{50}{243} < 0.206 \text{ for } \lambda = \frac{9}{10}\Big).
   $$

*Proof.*
**(1)** $j(j+1)$ is always even, so $T_j \in \mathbb{Z}_{\ge 0}$ and $e^{-i(s+2\pi)T_j} = e^{-isT_j}$.

**(2)** Since $P \psi(A, B, s, t) = \psi(-A, -B, s, t)$ and $P Z P = -Z$,
$$
F_Q(-A, -B, s, t) = \langle P\psi, Z P\psi \rangle = -\langle \psi, Z \psi \rangle = -F_Q(A, B, s, t).
$$
Since $\mathcal{C} \psi(A, B, s, t) = \psi(-A, -B, -s, -t)$ and $Z$ is real,
$$
F_Q(-A, -B, -s, -t) = \langle \mathcal{C}\psi, Z \mathcal{C}\psi \rangle = \overline{\langle \psi, Z \psi \rangle} = F_Q(A, B, s, t).
$$
Composing both and using $2\pi$-periodicity yields $F_Q(A, B, 2\pi - s, 2\pi - t) = F_Q(A, B, -s, -t) = -F_Q(A, B, s, t)$.

**(3)** For every $(s, t) \in \{0, \pi\}^2$, $(2\pi - s, 2\pi - t) \equiv (s, t) \pmod{2\pi}$, so part (2) gives $F_Q(A, B, s, t) = -F_Q(A, B, s, t)$, whence $F_Q(A, B, s, t) = 0$.

**(4)** Write $U_\pi K_A 1 = \sum_{j=0}^\infty (2j+1) (-1)^{T_j} i^j j_j(A) P_j(z)$. For even $j = 2m$, $T_{2m} = m(2m+1) \equiv m \pmod 2$, so $(-1)^{T_{2m}} i^{2m} = (-1)^m (-1)^m = 1$. For odd $j = 2m+1$, $T_{2m+1} = (2m+1)(m+1) \equiv m+1 \pmod 2$, so $(-1)^{T_{2m+1}} i^{2m+1} = (-1)^{m+1} i (-1)^m = -i$. Thus
$$
(U_\pi K_A 1)(z) = \sum_{j\text{ even}} (2j+1) j_j(A) P_j(z) - i \sum_{j\text{ odd}} (2j+1) j_j(A) P_j(z),
$$
whose real part is even in $z$ and imaginary part is odd in $z$. Hence $P(U_\pi K_A 1) = \overline{U_\pi K_A 1}$, so $|(U_\pi K_A 1)(-z)|^2 = |\overline{(U_\pi K_A 1)(z)}|^2 = |(U_\pi K_A 1)(z)|^2$.

**(5)** Expand $\chi = \sum_{j=0}^\infty c_j \phi_j$ with $\sum_{j=0}^\infty |c_j|^2 = 1$. Then
$$
f(t) := \langle U_t \chi, Z U_t \chi \rangle = \sum_{k=1}^\infty \Big(a_k e^{-i k t} + \overline{a_k} e^{i k t}\Big), \qquad a_k := Z_{k-1, k} \overline{c_{k-1}} c_k.
$$
By Parseval's identity on $[0, 2\pi)$, 
$$
\frac{1}{2\pi}\int_0^{2\pi} f(t)^2\, dt = 2 \sum_{k=1}^\infty |a_k|^2 = 2 \sum_{j=0}^\infty \frac{(j+1)^2}{(2j+1)(2j+3)} |c_j|^2 |c_{j+1}|^2.
$$
For every $j \ge 0$, $\frac{(j+1)^2}{(2j+1)(2j+3)} = \frac{(j+1)^2}{4(j+1)^2 - 1} \le \frac{1}{3}$ (with equality iff $j = 0$). Writing $x_j = |c_j|^2 \ge 0$, $E = \sum_{j\text{ even}} x_j$, and $O = \sum_{j\text{ odd}} x_j$ (so $E + O = 1$), every adjacent product $x_j x_{j+1}$ pairs one even index with one odd index, whence $\sum_{j=0}^\infty x_j x_{j+1} \le E \cdot O \le \frac{(E+O)^2}{4} = \frac{1}{4}$. Therefore
$$
\frac{1}{2\pi}\int_0^{2\pi} f(t)^2\, dt \le 2 \cdot \frac{1}{3} \cdot \frac{1}{4} = \frac{1}{6}.
$$
Equality holds for $\chi = \frac{1}{\sqrt{2}}(\phi_0 + \phi_1)$, which gives $f(t) = \frac{1}{\sqrt{3}}\cos t$ and $\frac{1}{2\pi}\int_0^{2\pi} f(t)^2\, dt = \frac{1}{6}$. The localization bound follows directly from Markov's inequality. $\square$

---

## 4. Theorem 3: Minimum Spectral Cutoff and Infinite-Dimensional Small-Impulse No-Go Theorem

Let $\Pi_J: \mathcal{H}_0 \to \mathcal{H}_0$ denote the orthogonal projection onto $\mathcal{V}_J := \operatorname{span}\{\phi_0, \dots, \phi_J\}$.

**Lemma 3.1 (Finite-Basis Spectral Ceiling).**
*For every $J \ge 0$, $\|\Pi_J Z \Pi_J\| = x_{\max}(J+1)$, the largest root of the Legendre polynomial $P_{J+1}(x)$. Moreover, for every unit vector $\psi \in \mathcal{H}_0$ with $\varepsilon := \|(I - \Pi_J)\psi\| \in [0, 1]$,*
$$
|\langle \psi, Z \psi \rangle| \le x_{\max}(J+1) + 2 Z_{J, J+1} \varepsilon + \big(1 - x_{\max}(J+1)\big)\varepsilon^2.
$$

*Proof.* The $(J+1) \times (J+1)$ matrix $\Pi_J Z \Pi_J$ is the Jacobi matrix of the orthonormal polynomials $\{\phi_0, \dots, \phi_J\}$ with respect to $\frac{1}{2}dz$ on $[-1, 1]$, whose characteristic polynomial is proportional to $P_{J+1}(x)$; its eigenvalues are the symmetric roots of $P_{J+1}(x)$ in $(-1, 1)$, so $\|\Pi_J Z \Pi_J\| = x_{\max}(J+1)$. Writing $\psi = u + v$ with $u = \Pi_J \psi$ ($\|u\| = \sqrt{1 - \varepsilon^2}$) and $v = (I - \Pi_J)\psi$ ($\|v\| = \varepsilon$), tridiagonality of $Z$ gives $\langle u, Z v \rangle = Z_{J, J+1} \overline{\langle \phi_J, u \rangle} \langle \phi_{J+1}, v \rangle$, hence $|\langle u, Z v \rangle| \le Z_{J, J+1} \|u\| \|v\| \le Z_{J, J+1} \varepsilon$. Since $|\langle u, Z u \rangle| \le x_{\max}(J+1)(1 - \varepsilon^2)$ and $|\langle v, Z v \rangle| \le \|Z\| \|v\|^2 = \varepsilon^2$, the triangle inequality yields
$$
|\langle \psi, Z \psi \rangle| \le x_{\max}(J+1)(1 - \varepsilon^2) + 2 Z_{J, J+1} \varepsilon + \varepsilon^2 = x_{\max}(J+1) + 2 Z_{J, J+1} \varepsilon + \big(1 - x_{\max}(J+1)\big)\varepsilon^2. \qquad \square
$$

**Lemma 3.2 (Uniform Legendre-Bessel Spectral-Tail Bound).**
*For all $A, B \in \mathbb{R}$, all $s, t \ge 0$, and every $J \ge 0$, setting $R := |A| + |B|$,*
$$
\|(I - \Pi_J) U_t K_B U_s K_A 1\| \le \frac{\pi}{2} \sum_{k = J+1}^\infty \sqrt{2k+1}\, \frac{(R/2)^k}{k!}.
$$

*Proof.* Since $U_t$ is diagonal in $\{\phi_j\}$, $\|(I - \Pi_J) U_t K_B U_s K_A 1\| = \|(I - \Pi_J) K_B U_s K_A 1\|$. Expand $K_B = \sum_{m=0}^\infty (2m+1) i^m j_m(B) P_m(Z)$ (converging uniformly on $[-1, 1]$, hence in operator norm on $\mathcal{H}_0$, with $\|P_m(Z)\| = \sup_{z \in [-1,1]} |P_m(z)| = 1$) and $K_A 1 = \sum_{n=0}^\infty \sqrt{2n+1}\, i^n j_n(A) \phi_n$. Because $U_s \phi_n = e^{-isT_n}\phi_n$ and multiplication by the degree-$m$ polynomial $P_m(Z)$ maps $\phi_n$ into $\mathcal{V}_{m+n}$, we have $(I - \Pi_J) P_m(Z) U_s \phi_n = 0$ whenever $m + n \le J$. Therefore
$$
\|(I - \Pi_J) K_B U_s K_A 1\| \le \sum_{m+n \ge J+1} (2m+1)|j_m(B)|\, \sqrt{2n+1}|j_n(A)|.
$$
By the Poisson integral representation $j_n(x) = \frac{x^n}{2^{n+1} n!}\int_{-1}^1 (1 - u^2)^n \cos(x u)\, du$ and $\frac{1}{2}\int_{-1}^1 (1 - u^2)^n\, du = \frac{2^n n!}{(2n+1)!!}$, we have the unconditional bound
$$
|j_n(x)| \le \frac{|x|^n}{(2n+1)!!} \qquad \forall x \in \mathbb{R},\; n \ge 0.
$$
Moreover, for every $n \ge 0$ (with $(-1)!! := 1$), the Wallis partial product satisfies
$$
\frac{4^n (n!)^2}{(2n+1)((2n-1)!!)^2} = \prod_{r=1}^n \frac{4r^2}{4r^2 - 1} < \prod_{r=1}^\infty \frac{4r^2}{4r^2 - 1} = \frac{\pi}{2},
$$
because every factor exceeds $1$. Taking square roots gives $\frac{1}{\sqrt{2n+1}(2n-1)!!} < \sqrt{\frac{\pi}{2}}\frac{1}{2^n n!}$, whence
$$
\sqrt{2n+1}|j_n(A)| \le \sqrt{\frac{\pi}{2}} \frac{(|A|/2)^n}{n!}, \qquad (2m+1)|j_m(B)| \le \sqrt{\frac{\pi}{2}} \sqrt{2m+1}\, \frac{(|B|/2)^m}{m!},
$$
for all $m, n \ge 0$. Multiplying these two inequalities, using $\sqrt{2m+1} \le \sqrt{2k+1}$ for $m + n = k$, and applying the binomial theorem yields
$$
\sum_{m+n = k} (2m+1)|j_m(B)|\, \sqrt{2n+1}|j_n(A)| \le \frac{\pi}{2} \sqrt{2k+1}\, \frac{1}{2^k k!}\sum_{m=0}^k \binom{k}{m} |B|^m |A|^{k-m} = \frac{\pi}{2} \sqrt{2k+1}\, \frac{(R/2)^k}{k!}.
$$
Summing over $k \ge J + 1$ completes the proof. $\square$

**Theorem 3 (Minimum Spectral Cutoff & Infinite-Dimensional Small-Impulse No-Go Theorem).**
1. *(Exact minimum angular-momentum cutoff)* The Legendre spectral thresholds satisfy
   $$
   \frac{968}{1000} < x_{\max}(9) < \frac{9682}{10000} < \frac{9725}{10000} < C < \frac{9739}{10000} < x_{\max}(10).
   $$
   Consequently, any state supported on $j \le 8$ satisfies $|\langle \psi, Z \psi \rangle| < C$, while $J = 9$ (10 angular-momentum levels) is the exact minimum finite cutoff whose spectral ceiling exceeds $C$.
2. *(Unconditional infinite-dimensional small-impulse no-go theorem)* For every $(A, B, s, t) \in \mathbb{R}^2 \times [0, \infty)^2$ satisfying
   $$
   |A| + |B| \le \frac{7}{2},
   $$
   the infinite-dimensional two-kick quantum state satisfies
   $$
   |F_Q(A, B, s, t)| < \frac{9719}{10000} < \frac{9725}{10000} < C,
   $$
   uniformly over all waiting times $s, t \ge 0$ (including all revival and fractional-revival timings).

*Proof.*
**(1)** $P_9(x)$ is an odd degree-9 polynomial with $P_9(0) = 0$. Evaluating $P_9$ exactly over $\mathbb{Q}$ at $\frac{1}{10}, \frac{1}{2}, \frac{3}{4}, \frac{9}{10}, \frac{9682}{10000}$ produces signs $+, -, +, -, +$ (Certificate P13), separating all 4 positive roots of $P_9$ inside $(0, \frac{9682}{10000})$; moreover $P_9(\frac{968}{1000}) < 0 < P_9(\frac{9682}{10000})$, certifying $\frac{968}{1000} < x_{\max}(9) < \frac{9682}{10000}$. For $P_{10}$, $P_{10}(\frac{9739}{10000}) < 0 < 1 = P_{10}(1)$ certifies $x_{\max}(10) > \frac{9739}{10000}$ (Certificate P13). Combining with Theorem 4 ($C > \frac{9725}{10000}$) and [5] ($C < 0.97266306581277168 < \frac{9739}{10000}$) proves part (1).

**(2)** Apply Lemma 3.2 with $J = 8$, $R = \frac{7}{2}$, and $\frac{\pi}{2} < \frac{8}{5}$ (Certificate P01). Splitting the sum at $k = 24$, using rational upper bounds on $\sqrt{2k+1}$ for $9 \le k \le 24$, and bounding $\sqrt{2k+1} \le k$ with geometric ratio $\frac{7/4}{26} = \frac{7}{104}$ for $k \ge 25$, Certificate P15 verifies $\varepsilon \le \varepsilon_{\mathrm{ub}} < \frac{37}{10000}$. Since $Z_{8,9} = \frac{9}{\sqrt{323}} < \frac{9}{1797/100} = \frac{300}{599}$ (as $(1797/100)^2 < 323$), Lemma 3.1 gives
$$
|F_Q(A, B, s, t)| \le \frac{9682}{10000} + 2 \cdot \frac{300}{599}\, \varepsilon_{\mathrm{ub}} + \left(1 - \frac{9682}{10000}\right)\varepsilon_{\mathrm{ub}}^2 \le 0.971817 < \frac{9719}{10000} < \frac{9725}{10000} < C. \qquad \square
$$

---

## 5. Theorem 4: Self-Contained Pure-Rational Classical Lower Anchors

**Theorem 4 (Certified Pure-Rational Classical Lower Bounds).**
*Using pure-integer outward-rounded interval arithmetic with composite midpoint quadrature ($M = 1000$) on $[0, \pi]$ and the exact analytic second-derivative bound $|f''(\theta)| \le \frac{1}{2}((1 + |\phi'|)^2 + |\phi''|)$,*
$$
C \ge C\!\left(\frac{28065}{10000}, \frac{28862}{10000}, \frac{13977}{10000}\right) \in [0.972578, 0.972748] > \frac{9725}{10000},
$$
$$
C_{\mathrm{diag}} := \sup_{a, c \in \mathbb{R}} |C(a, a, c)| \ge C\!\left(\frac{28497}{10000}, \frac{28497}{10000}, \frac{13531}{10000}\right) \in [0.971782, 0.971948] > \frac{9717}{10000}.
$$

*Proof.* For $f(\theta) = \frac{1}{2}\sin\theta\cos(\phi(\theta))$ with $\phi(\theta) = \theta - b\sin\theta - c\sin(\theta - a\sin\theta)$, differentiating twice gives $|\phi'(\theta)| \le 1 + |b| + |c|(1 + |a|)$ and $|\phi''(\theta)| \le |b| + |c|((1 + |a|)^2 + |a|)$, hence $|f''(\theta)| \le \frac{1}{2}((1 + |\phi'|)^2 + |\phi''|) =: M_2(a, b, c)$. The composite midpoint rule on $[0, \pi]$ with $M$ subintervals has error at most $\frac{\pi^3}{24 M^2} M_2(a, b, c)$. Evaluating all trigonometric terms via Machin's $\pi$ enclosure and Taylor intervals with exact remainder bounds certifies both enclosures (Certificates P16 and P17). $\square$

*Remark.* Theorem 4 makes the separation $\frac{9719}{10000} < C$ in Theorem 3 completely self-contained in pure rational arithmetic, independent of any external floating-point or Arb computation.

---

## 6. Theorem 5: Pure-Rational Infinite-Dimensional Two-Kick Quantum Witness

**Theorem 5 (Certified Pure-Rational Quantum Witness Beyond $C_1$ and [1]).**
*At the explicit rational control $(A, B, s, t) = \left(1, 10, \frac{8}{5}, \frac{13}{100}\right)$, the infinite-dimensional two-kick quantum state satisfies*
$$
F_Q\!\left(1, 10, \frac{8}{5}, \frac{13}{100}\right) \in [0.95859318, 0.95859329] > \frac{9585}{10000} > \frac{3}{4} > C_1.
$$

*Proof.* Work in the unnormalized Legendre basis $\{P_j\}_{j \ge 0}$, where $\langle \sum a_j P_j, Z \sum a_j P_j \rangle = 2\operatorname{Re}\sum_{j=0}^\infty \frac{j+1}{(2j+1)(2j+3)}\overline{a_j} a_{j+1}$ and $(Z a)_j = \frac{j}{2j-1} a_{j-1} + \frac{j+1}{2j+3} a_{j+1}$ involve only rational coefficients (no square roots). Truncating $K_1 1$ at $N_1 = 10$ incurs an $L^2$ error bounded by $\sum_{n \ge 11} \frac{1}{(2n-1)!!} < 10^{-11}$. Applying $U_{8/5}$ exactly on $j \le 10$ and factoring $K_{10} = (e^{i Z})^{10}$ into $K = 10$ unit steps, each step $e^{i Z}$ is evaluated on $j \le N_{\max} = 42$ via its order-$M = 11$ Taylor polynomial $T_{11}(i Z)$. For the exact iterates $v_m = (iZ)^m v$ versus truncated iterates $\tilde{v}_m = \Pi_{N_{\max}}(iZ)\tilde{v}_{m-1}$, the telescoping identity $v_m - \tilde{v}_m = (iZ)(v_{m-1} - \tilde{v}_{m-1}) + (I - \Pi_{N_{\max}})(iZ)\tilde{v}_{m-1}$ and $\|Z\| = 1$ give
$$
\left\|\sum_{m=0}^{11} \frac{v_m - \tilde{v}_m}{m!}\right\| \le \sum_{r=1}^{11} \frac{s_r}{r!} \sum_{m=r}^{11} \frac{r!}{m!} < 3 \sum_{r=1}^{11} \frac{s_r}{r!},
$$
where $s_r = \|(I - \Pi_{N_{\max}})(iZ)\tilde{v}_{r-1}\| \le |\tilde{v}_{r-1}[N_{\max}]|$ is the single boundary spill from $N_{\max}$ to $N_{\max}+1$. Combining the Bessel tail, the 10 Taylor remainders $\frac{1}{12!}\frac{1}{1 - 1/13}$, and the 10 telescoping spill bounds yields total $L^2$ error $\|\psi - \psi_{\mathrm{approx}}\| \le \delta < 10^{-7}$ and observable error $|\langle \psi, Z\psi \rangle - \langle \psi_{\mathrm{approx}}, Z\psi_{\mathrm{approx}} \rangle| \le 2\delta + \delta^2$. Certificates P18 and P19 execute this propagation in pure-integer interval arithmetic, certifying $F_Q(1, 10, \frac{8}{5}, \frac{13}{100}) \in [0.95859318, 0.95859329]$ and $\|\psi_{\mathrm{approx}}\|^2 \in [0.99999999, 1.00000001]$. $\square$

---

## 7. Theorem 6: Exact Conditional Reduction Theorem and Open Obstructions

**Theorem 6 (Exact Conditional Reduction Theorem for PC-91190).**
*Define the reduced open control domain*
$$
\Omega_{\mathrm{red}} := \left\{(A, B, s, t) \in (0, \infty) \times (\mathbb{R}\setminus\{0\}) \times (0, \pi) \times (0, 2\pi) \;:\; |A| + |B| > \frac{7}{2}\right\}.
$$
*Then $Q = C$ holds if and only if*
$$
\sup_{(A, B, s, t) \in \Omega_{\mathrm{red}}} |F_Q(A, B, s, t)| \le C.
$$

*Proof.* Since $Q \ge C$ is already proved in [5], $Q = C$ is equivalent to $|F_Q(A, B, s, t)| \le C$ for all $(A, B, s, t) \in \mathbb{R}^2 \times [0, \infty)^2$. By Theorem 2(1)-(2), it suffices to verify this on the fundamental domain $A \ge 0$, $B \in \mathbb{R}$, $s \in [0, \pi]$, $t \in [0, 2\pi)$. Every point of this fundamental domain outside $\Omega_{\mathrm{red}}$ lies in either:
- the degenerate boundary $\{A = 0\} \cup \{B = 0\} \cup \{s = 0\} \cup \{t = 0\}$, where $|F_Q| \le C_1 < \frac{3}{4} < C$ by Theorem 1(5);
- the small-impulse region $|A| + |B| \le \frac{7}{2}$, where $|F_Q| < \frac{9719}{10000} < C$ by Theorem 3(2); or
- the revival line $s = \pi$ with $t \in \{0, \pi\}$, where $F_Q = 0$ by Theorem 2(3), or $s = \pi$ with $t \in (0, 2\pi)\setminus\{\pi\}$ (a boundary slice of $\overline{\Omega_{\mathrm{red}}}$ controlled by continuity of $F_Q$: if $|F_Q| \le C$ on $\Omega_{\mathrm{red}}$ then by continuity $|F_Q| \le C$ on $s = \pi$ as well). $\square$

### Explicit Accounting of the Remaining Open Obstructions on $\Omega_{\mathrm{red}}$

To settle $Q = C$ (either positively or negatively), the remaining open problem on $\Omega_{\mathrm{red}}$ decomposes into three distinct regimes:
1. **Semiclassical peak regime** ($A, |B| \to \infty$ with $(As, A(s+t), Bt) \to (a^*, b^*, c^*) \approx (2.806535, 2.886247, 1.397727)$): Floating-point Richardson extrapolation (logged in `log.md`, not claimed as a theorem) indicates $F_Q - C \approx -203.8\, t^2 < 0$, suggesting approach strictly from below as in the proved one-kick case (Theorem 1(3)). Proving this sign rigorously requires an explicit $O(h^2)$ Egorov/Heisenberg expansion on $S^2$ with a uniform $O(h^4)$ remainder bound.
2. **Non-semiclassical and fractional-revival regime** ($s$ or $t$ bounded away from $0 \pmod{2\pi}$, including $s, t$ near $p\pi/q$ with large $|A|, |B|$): While Theorem 2(3)-(5) controls the corners $\{0, \pi\}^2$, the spatial parity at $s = \pi$, and the uniform $t$-RMS ceiling $\frac{1}{\sqrt{6}}$, a uniform $L^\infty$ bound in $t$ below $C$ across all large $(A, B)$ remains open.
3. **Intermediate-impulse compact regime** ($\frac{7}{2} < |A| + |B| \le R_1$): Once asymptotic bounds exclude $|A| + |B| > R_1$, the remaining compact 4D box is in principle amenable to certified interval branch-and-bound, though at significantly higher computational cost than the 3D classical cover in [5].

---

## 8. Sources

- [1] C. M. Dion, A. Keller, and O. Atabek, *Optimally Controlled Field-Free Orientation of the Kicked Molecule*, arXiv:physics/0505060v2 (2005), https://arxiv.org/abs/physics/0505060v2.
- [2] J. Ortigoso, *Unphysical artifacts are responsible for molecular orientation with half-cycle pulses*, arXiv:1205.2510v1 (2012), https://arxiv.org/abs/1205.2510v1.
- [3] D. Sugny, A. Keller, O. Atabek, D. Daems, C. M. Dion, S. Guérin, and H. R. Jauslin, *Reaching optimally oriented molecular states by laser kicks*, arXiv:quant-ph/0310099v3 (2004), https://arxiv.org/abs/quant-ph/0310099.
- [4] G. Karras, E. Hertz, F. Billard, B. Lavorel, J.-M. Hartmann, O. Faucher, E. Gershnabel, Y. Prior, and I. Sh. Averbukh, *Orientation and Alignment Echoes*, arXiv:1502.00019 (2015), https://arxiv.org/abs/1502.00019.
- [5] X. Zhang and Z. Cui, *Two kicks and the orientation ceiling* (PC-91190 baseline materials, pinned commit `1ad670f7a8bbe442f4830be410e2926a570fce46`), https://github.com/DelicateNorman/two-kick-rotor-limit/tree/1ad670f7a8bbe442f4830be410e2926a570fce46.
