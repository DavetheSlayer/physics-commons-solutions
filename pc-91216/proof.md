# Partial Progress on PC-91216: su(1,1) Hamiltonian Reformulation, Ground-Branch Concavity, High-Frequency Bessel Formula, and Pure-Python Quadratic Bootstrap Certification

## 1. Problem Setup and Exact Target

Consider the dimensionless overdamped Josephson phase flow
$$
\frac{d\phi}{d\tau} = -a\sin\phi + \ell + s\cos\tau, \qquad \tau = \omega t, \quad a = \frac{1}{\omega} > 0, \quad s = \frac{A}{\omega} > 0,
$$
for a fixed nonnegative integer $\ell \ge 0$. Set $b = a^2/4 > 0$. By the half-line reduction of Buchstaber--Glutsyuk [B, (3.5)] and Zhang--Cui [ZC, §§2--5], the ordered positive closures $s_{\ell,1}(a) < s_{\ell,2}(a) < \cdots$, written $S_{\ell,k}(b) = s_{\ell,k}(2\sqrt{b})$, are the simple positive generalized eigenvalues of the infinite tridiagonal pencil on $\ell^2(\mathbb{N})$, 
$$
(D(b) - s C) g = 0, \qquad (D(b) g)_n = d_n(b) g_n, \quad d_n(b) = n + \ell + \frac{b}{n}, \quad (C g)_n = \frac{g_{n-1} + g_{n+1}}{2} \quad (g_0 = 0).
$$
Equivalently, $\lambda_{\ell,k}(b) = 1/S_{\ell,k}(b)$ is the $k$-th largest positive eigenvalue of the compact self-adjoint Jacobi operator $K(b) = D(b)^{-1/2} C D(b)^{-1/2}$ on $\ell^2(\mathbb{N})$. Each $S_{\ell,k}(b)$ is real analytic on $[0, \infty)$, with $S_{\ell,k}(0) = j_{\ell,k}$ (the $k$-th positive zero of the Bessel function $J_\ell$) and Hellmann--Feynman derivative
$$
S_{\ell,k}'(b) = \frac{\langle g, W g \rangle}{\langle g, C g \rangle} > 0, \qquad (W g)_n = \frac{g_n}{n},
$$
for any nonzero real null vector $g$ of $D(b) - S_{\ell,k}(b) C$.

The open conjecture of PC-91216 asks whether, for every $\ell \ge 0$, every integer $k \ge 1$, and every $a > 0$,
$$
\frac{d}{da}\big(s_{\ell,k+1}(a) - s_{\ell,k}(a)\big) < 0 \iff S_{\ell,k}'(b) > S_{\ell,k+1}'(b).
$$

**Honest status.** The universal conjecture for all $(\ell, k, b)$ remains open. We present five results, building on the half-line reduction cited above, with the computational part certified over the finite ranges listed below: (1) an exact $\mathfrak{su}(1,1)$ linear Hamiltonian reformulation with zero Casimir, a positive-definite shifted operator, an exact slope-energy identity, and exact virial identities; (2) global strict concavity $S_{\ell,1}''(b) < 0$ of the ground branch for all $\ell \ge 0$ and all $b > 0$; (3) exact closed-form and integral representations of the high-frequency slopes $S_{\ell,k}'(0)$ in terms of Bessel functions; (4) a self-consistent quadratic bootstrap interval certification theorem, executed in 100% pure-Python exact rational arithmetic (zero floats, zero external libraries) across 502 full-half-line cells covering $b \in [0, 4]$ ($0 < a \le 4$) for all 12 pairs $0 \le \ell \le 3, 1 \le k \le 3$, $b \in [0, 25]$ ($0 < a \le 10$) for $(\ell, k) = (0, 1)$, $b = 0$ for all 25 pairs $0 \le \ell \le 4, 1 \le k \le 5$, and $b \in [0, 2]$ for five higher-index pairs; and (5) an exact conditional reduction theorem.

---

## 2. Theorem 1: su(1,1) Hamiltonian Reformulation, Slope-Energy Identity, and Virial Identities

**Theorem 1.** *Fix $\ell \ge 0$. On $\ell^2(\mathbb{N})$ with orthonormal basis $\{|n\rangle\}_{n \ge 1}$, define the operators*
$$
K_0 |n\rangle = n |n\rangle, \qquad K_+ |n\rangle = \sqrt{n(n+1)} |n+1\rangle, \qquad K_- |n\rangle = \sqrt{n(n-1)} |n-1\rangle,
$$
*and $K_1 = \frac{1}{2}(K_+ + K_-)$, $K_2 = \frac{1}{2i}(K_+ - K_-)$. Then:*

1. *(Bargmann $j=1$ discrete series with zero Casimir.) On finite-support vectors, $[K_0, K_\pm] = \pm K_\pm$, $[K_-, K_+] = 2 K_0$, $[K_0, K_1] = i K_2$, $[K_1, K_2] = -i K_0$, $[K_2, K_0] = i K_1$, and the quadratic Casimir vanishes identically:*
   $$
   K_0^2 - K_1^2 - K_2^2 = 0.
   $$
2. *(Linear inverse-closure Hamiltonian.) For $s > 0$, define the unbounded self-adjoint tridiagonal operator*
   $$
   M(s) = K_0^2 + \ell K_0 - s K_1.
   $$
   *Its spectrum is purely discrete, simple, and bounded below. For each $k \ge 1$, the inverse function $B_{\ell,k}(s) := S_{\ell,k}^{-1}(s)$ (defined for $s \ge j_{\ell,k}$) satisfies $M(s) h^{(k)} = -B_{\ell,k}(s) h^{(k)}$, where $h^{(k)}_n = n^{-1/2} g^{(k)}_n$ is the normalized eigenvector, and*
   $$
   B_{\ell,k}'(s) = \frac{1}{S_{\ell,k}'(B_{\ell,k}(s))} = \langle h^{(k)}, K_1 h^{(k)} \rangle > 0.
   $$
3. *(Shifted positive-definite operator and exact slope-energy identity.) Set $m = \frac{s - \ell}{2}$ and*
   $$
   \widetilde{H}(s) := M(s) + m^2 = (K_0 - m)^2 + s(K_0 - K_1).
   $$
   *Then $L := K_0 - K_1$ is strictly positive definite on $\ell^2(\mathbb{N})$, so $\widetilde{H}(s) > 0$ and its ordered simple eigenvalues $E_{\ell,k}(s) = m^2 - B_{\ell,k}(s)$ are strictly positive (in particular $B_{\ell,k}(s) < m^2$, reproving $s_{\ell,k}(a) > a + \ell$). Defining the anharmonic shift $\Delta_{\ell,k}(s) := E_{\ell,k}(s) - (k - \tfrac{1}{2}) s$, whenever $S_{\ell,k}(b) > \ell + 2k - 1$ (which holds for all $b \ge 0$ since $j_{\ell,k} > \ell + 2k - 1$ [DLMF, §10.21] and $S_{\ell,k}$ is increasing), we have the exact identity*
   $$
   \frac{1}{S_{\ell,k}'(b)} = B_{\ell,k}'(s_k) = \sqrt{b + A_{\ell,k} + \Delta_{\ell,k}(s_k)} - \Delta_{\ell,k}'(s_k), \qquad s_k = S_{\ell,k}(b),
   $$
   *where $A_{\ell,k} := \left(k - \frac{1}{2}\right)^2 + \ell\left(k - \frac{1}{2}\right)$ satisfies $A_{\ell,k+1} - A_{\ell,k} = \ell + 2k$.*
4. *(Exact virial identities.) For every eigenstate $h$ of $M(s)$ with $M(s) h = -b h$ and $\|h\|_2 = 1$,*
   $$
   \langle h, (K_0 K_1 + K_1 K_0) h \rangle + \ell \langle h, K_1 h \rangle = s \langle h, K_0 h \rangle.
   $$
   *Equivalently, setting $X = K_0 - m$ and $L = K_0 - K_1$, for $s > \ell$:*
   $$
   \Delta_{\ell,k}'(s) = \frac{\big(\langle X^2 \rangle - s \langle L \rangle\big) + \Delta_{\ell,k}(s) + \ell\big(k - \frac{1}{2} - \langle L \rangle\big) - \langle X L + L X \rangle}{s - \ell}.
   $$

### Proof of Theorem 1

**Part 1.** Direct computation on $|n\rangle$ ($n \ge 1$) gives $K_+ K_- |n\rangle = n(n-1)|n\rangle$ and $K_- K_+ |n\rangle = n(n+1)|n\rangle$. Subtracting yields $[K_-, K_+]|n\rangle = 2n |n\rangle = 2 K_0 |n\rangle$. Adding yields
$$
K_1^2 + K_2^2 = \frac{1}{2}(K_+ K_- + K_- K_+) = \frac{1}{2}\big(n(n-1) + n(n+1)\big) = n^2 = K_0^2,
$$
so $K_0^2 - K_1^2 - K_2^2 = 0$. The remaining commutators follow immediately from $K_\pm = K_1 \pm i K_2$.

**Part 2.** Multiply $(D(b) - s C) g = 0$ by $n^{1/2}$ and substitute $g_n = n^{1/2} h_n$:
$$
n^{1/2}\left(n + \ell + \frac{b}{n}\right) n^{1/2} h_n - \frac{s}{2} n^{1/2}\left((n-1)^{1/2} h_{n-1} + (n+1)^{1/2} h_{n+1}\right) = 0,
$$
which is $(K_0^2 + \ell K_0 - s K_1) h = -b h$, i.e., $M(s) h = -b h$. By [ZC, §3], any $\ell^2$ null vector $g$ decays super-exponentially ($|g_n| \le C s^n / n!$), so $h_n = n^{-1/2} g_n$ belongs to the domain of $K_0^p$ for all $p > 0$. Conversely, any eigenvector $h \in \mathcal{D}(M(s))$ decays super-exponentially by the same recurrence, giving $g_n = n^{1/2} h_n \in \ell^2(\mathbb{N})$. Since $M(s)$ has diagonal $n(n+\ell)$ growing quadratically and off-diagonal $-\frac{s}{2}\sqrt{n(n+1)}$ growing linearly, $M(s)$ is bounded below with compact resolvent and purely discrete simple spectrum $\mu_1(s) < \mu_2(s) < \cdots \to +\infty$. Because $S_{\ell,1}(b) < S_{\ell,2}(b) < \cdots$ are strictly increasing in $b$, at fixed $s$ the inverse values satisfy $B_{\ell,1}(s) > B_{\ell,2}(s) > \cdots$, so $\mu_k(s) = -B_{\ell,k}(s)$ is the $k$-th smallest eigenvalue of $M(s)$. Differentiating $M(s) h^{(k)} = -B_{\ell,k}(s) h^{(k)}$ and pairing with $h^{(k)}$ yields $-B_{\ell,k}'(s) = \langle h^{(k)}, M'(s) h^{(k)} \rangle = -\langle h^{(k)}, K_1 h^{(k)} \rangle$, and $B_{\ell,k}'(s) = 1/S_{\ell,k}'(B_{\ell,k}(s))$ by the inverse function theorem.

**Part 3.** Completing the square with $m = (s - \ell)/2$ (so $2m + \ell = s$) gives
$$
(K_0 - m)^2 + s(K_0 - K_1) = K_0^2 - 2m K_0 + m^2 + (2m + \ell) K_0 - s K_1 = M(s) + m^2.
$$
For any finitely supported $u \neq 0$,
$$
\langle u, (K_0 - K_1) u \rangle = \frac{1}{2} \sum_{n=1}^\infty \sqrt{n(n+1)}(u_{n+1} - u_n)^2 + \frac{1}{2} u_1^2 + \frac{1}{2} \sum_{n=1}^\infty \big(2n - \sqrt{n(n-1)} - \sqrt{n(n+1)}\big) u_n^2.
$$
Since $\sqrt{n(n-1)} + \sqrt{n(n+1)} < (n - \frac{1}{2}) + (n + \frac{1}{2}) = 2n$ strictly for every $n \ge 1$, every term is nonnegative and the sum vanishes only if $u \equiv 0$. Thus $L = K_0 - K_1 > 0$ and $\widetilde{H}(s) > 0$, giving $E_{\ell,k}(s) = m^2 - B_{\ell,k}(s) > 0$.

Now let $r_k = (s_k - \ell)/2$ at $s_k = S_{\ell,k}(b)$, so $B_{\ell,k}(s_k) = b$ and $s_k = 2 r_k + \ell$. By definition of $\Delta_{\ell,k}(s) = E_{\ell,k}(s) - (k - \frac{1}{2}) s$:
$$
b = r_k^2 - E_{\ell,k}(2 r_k + \ell) = r_k^2 - \left(k - \frac{1}{2}\right)(2 r_k + \ell) - \Delta_{\ell,k}(s_k).
$$
Completing the square in $r_k$ gives
$$
\left(r_k - \left(k - \frac{1}{2}\right)\right)^2 = b + \left(k - \frac{1}{2}\right)^2 + \ell\left(k - \frac{1}{2}\right) + \Delta_{\ell,k}(s_k) = b + A_{\ell,k} + \Delta_{\ell,k}(s_k).
$$
Since $s_k > \ell + 2k - 1 \iff r_k > k - \frac{1}{2}$, taking the positive square root yields $r_k - (k - \frac{1}{2}) = \sqrt{b + A_{\ell,k} + \Delta_{\ell,k}(s_k)}$. Meanwhile, differentiating $E_{\ell,k}(s) = \frac{(s - \ell)^2}{4} - B_{\ell,k}(s)$ gives $E_{\ell,k}'(s) = r_k - B_{\ell,k}'(s)$, so
$$
B_{\ell,k}'(s_k) = r_k - E_{\ell,k}'(s_k) = \left(r_k - \left(k - \frac{1}{2}\right)\right) - \Delta_{\ell,k}'(s_k) = \sqrt{b + A_{\ell,k} + \Delta_{\ell,k}(s_k)} - \Delta_{\ell,k}'(s_k).
$$

**Part 4.** Because $h$ decays super-exponentially, $h$ lies in the domains of $M(s) K_2$ and $K_2 M(s)$, and $\langle h, [M(s), K_2] h \rangle = 0$. Using $[K_0, K_2] = -i K_1$ and $[K_1, K_2] = -i K_0$:
$$
i [M(s), K_2] = i([K_0^2, K_2] + \ell [K_0, K_2] - s [K_1, K_2]) = (K_0 K_1 + K_1 K_0) + \ell K_1 - s K_0.
$$
Taking the expectation in $h$ gives $\langle K_0 K_1 + K_1 K_0 \rangle + \ell \langle K_1 \rangle = s \langle K_0 \rangle$. Substituting $K_0 = m + X$, $K_1 = m + X - L$, and $s = 2m + \ell$ cancels $2m^2 + \ell m + \ell \langle X \rangle$ identically, leaving
$$
2m \langle X \rangle = s \langle L \rangle - 2 \langle X^2 \rangle + \langle X L + L X \rangle.
$$
Since $\Delta_{\ell,k}'(s) = m - \langle K_1 \rangle - (k - \frac{1}{2}) = \langle L \rangle - \langle X \rangle - (k - \frac{1}{2})$, multiplying by $2m = s - \ell$, substituting $2m \langle X \rangle$, and using $\langle X^2 \rangle + s \langle L \rangle = E_{\ell,k}(s) = (k - \frac{1}{2}) s + \Delta_{\ell,k}(s)$ yields the second virial identity. $\square$

**Remark (Compact derivation of the low-frequency anharmonic constant $c_m$).** Setting $\varepsilon = \sqrt{2/s}$ and $n = m + \xi/\varepsilon$, expanding $\widehat{H} = \frac{2}{s} \widetilde{H}(s)$ in powers of $\varepsilon$ gives $\widehat{H} = H_0 + \varepsilon H_1 + \varepsilon^2 H_2 + O(\varepsilon^3)$ with $H_0 = -\partial_\xi^2 + \xi^2$, $H_1 = -\partial_\xi(\xi \partial_\xi)$, and $H_2 = \frac{\ell}{2}\partial_\xi^2 + \frac{1}{4} - \frac{1}{12}\partial_\xi^4$. Second-order Rayleigh--Schrödinger perturbation in the Hermite basis $|j\rangle$ ($j = k - 1$) yields
$$
E_j^{(2)} = \langle j | H_2 | j \rangle + \sum_{i \neq j} \frac{|\langle i | H_1 | j \rangle|^2}{2(j - i)} = -\frac{j(j+1)}{2} - \frac{\ell(2j+1)}{4},
$$
verified in exact rational arithmetic in `verify_certificate.py` (Section 2, 90 checks). Hence $A_{\ell,k} + E_{k-1}^{(2)} = \frac{1}{2} c_{k-1}$ where $c_m = m^2 + m + \frac{1}{2} + \ell(m + \frac{1}{2})$, recovering the asymptotic spacing derivative of [ZC, §6] via $B_{\ell,k}'(s_k) = \sqrt{b + \frac{1}{2} c_{k-1} + O(b^{-1/2})} + O(b^{-1}) = \sqrt{b} + \frac{c_{k-1}}{4\sqrt{b}} + O(b^{-1})$.

---

## 3. Theorem 2: Global Strict Concavity of the Ground Closure Branch

**Theorem 2.** *For every integer $\ell \ge 0$ and every $b > 0$, the first closure branch $S_{\ell,1}(b)$ is strictly concave in $b$:*
$$
S_{\ell,1}''(b) < 0 \qquad \forall \ell \ge 0, \ \forall b > 0.
$$
*Consequently, $S_{\ell,1}'(b)$ is strictly decreasing on $[0, \infty)$, and for every $b > 0$,*
$$
0 < S_{\ell,1}'(b) < S_{\ell,1}'(0), \qquad 2\sqrt{b} + \ell < S_{\ell,1}(b) < j_{\ell,1} + S_{\ell,1}'(0)\, b.
$$

### Proof of Theorem 2

By Theorem 1(2), $-B_{\ell,1}(s) = \mu_1(s)$ is the simple ground-state eigenvalue of the real-analytic affine self-adjoint family $M(s) = (K_0^2 + \ell K_0) - s K_1$. Analytic second-order perturbation theory gives
$$
B_{\ell,1}''(s) = -\mu_1''(s) = 2 \sum_{j=2}^\infty \frac{|\langle h^{(j)}, K_1 h^{(1)} \rangle|^2}{\mu_j(s) - \mu_1(s)} \ge 0.
$$
Every denominator $\mu_j(s) - \mu_1(s) = E_{\ell,j}(s) - E_{\ell,1}(s)$ is strictly positive. If $B_{\ell,1}''(s) = 0$ for some $s > 0$, then $\langle h^{(j)}, K_1 h^{(1)} \rangle = 0$ for all $j \ge 2$, so $K_1 h^{(1)} = \lambda h^{(1)}$ for some $\lambda \in \mathbb{R}$. Substituting into $M(s) h^{(1)} = -B_{\ell,1}(s) h^{(1)}$ yields $(K_0^2 + \ell K_0) h^{(1)} = (s\lambda - B_{\ell,1}(s)) h^{(1)}$. Since $n \mapsto n(n+\ell)$ is strictly increasing on $\mathbb{N}$, $h^{(1)}$ would have to be a single coordinate vector $|n_0\rangle$. However, $K_1 |n_0\rangle = \frac{1}{2}(\sqrt{n_0(n_0-1)} |n_0-1\rangle + \sqrt{n_0(n_0+1)} |n_0+1\rangle)$ is never collinear with $|n_0\rangle$ because $\sqrt{n_0(n_0+1)} > 0$. Contradiction.

Therefore $B_{\ell,1}''(s) > 0$ for all $s > 0$. Differentiating $B_{\ell,1}(S_{\ell,1}(b)) = b$ twice gives
$$
S_{\ell,1}''(b) = -\frac{B_{\ell,1}''(S_{\ell,1}(b))}{\big(B_{\ell,1}'(S_{\ell,1}(b))\big)^3} < 0
$$
since $B_{\ell,1}'(s) > 0$. Strict decrease of $S_{\ell,1}'(b)$ and the upper bound $S_{\ell,1}(b) < j_{\ell,1} + S_{\ell,1}'(0) b$ follow by integration from $0$ to $b$. $\square$

---

## 4. Theorem 3: Exact High-Frequency (b = 0) Bessel Slope Formula

**Theorem 3.** *For every $\ell \ge 0$ and every $k \ge 1$, the high-frequency slope $S_{\ell,k}'(0) = \lim_{b \to 0^+} S_{\ell,k}'(b)$ admits the exact Bessel series and Graf integral representations*
$$
S_{\ell,k}'(0) = \frac{F_\ell(j_{\ell,k})}{G_\ell(j_{\ell,k})}, \qquad F_\ell(s) := \sum_{n=1}^\infty \frac{J_{n+\ell}(s)^2}{n}, \qquad G_\ell(s) := \frac{s}{2} J_{\ell+1}(s)^2,
$$
*where for all $s > 0$,*
$$
F_\ell(s) = \frac{1}{\pi} \int_0^\pi J_0(2 s \sin t)\Big(-\cos(2\ell t)\ln(2\sin t) - \left(\frac{\pi}{2} - t\right)\sin(2\ell t)\Big)\,dt.
$$
*Moreover:*
1. *For $\ell = 0$, $\sum_{n=1}^\infty J_n(j_{0,k})^2 = \frac{1}{2}$ and $\int_0^{\pi/2} J_0(2 j_{0,k} \sin t)\,dt = 0$, giving*
   $$
   S_{0,k}'(0) = -\frac{4}{\pi\, j_{0,k}\, J_1(j_{0,k})^2} \int_0^{\pi/2} J_0(2 j_{0,k} \sin t) \ln(\sin t)\,dt.
   $$
2. *For every $\ell \ge 1$, the denominator $G_\ell(j_{\ell,k})$ is strictly increasing in $k$ (approaching $1/\pi$ from below), whereas for $\ell = 0$, $G_0(j_{0,k})$ is strictly decreasing in $k$ (approaching $1/\pi$ from above). In particular, for $\ell \ge 1$, the high-frequency inequality $S_{\ell,k}'(0) > S_{\ell,k+1}'(0)$ follows whenever $F_\ell(j_{\ell,k}) \ge F_\ell(j_{\ell,k+1})$.*

### Proof of Theorem 3

At $b = 0$, the null vector of $D(0) - s C$ at $s = j_{\ell,k}$ is $g_n = J_{n+\ell}(s)$ ($n \ge 1$), since the Bessel recurrence $\frac{s}{2}(J_{\nu-1}(s) + J_{\nu+1}(s)) = \nu J_\nu(s)$ gives $(D(0) - s C) g = 0$ with $g_0 = J_\ell(j_{\ell,k}) = 0$. The numerator of $S_{\ell,k}'(0) = \langle g, W g \rangle / \langle g, C g \rangle$ is $\sum_{n=1}^\infty J_{n+\ell}(s)^2 / n = F_\ell(s)$, and the denominator is $\langle g, C g \rangle = \sum_{n=1}^\infty J_{n+\ell}(s) J_{n+\ell+1}(s)$.

We evaluate $\sum_{n=1}^\infty J_{n+\ell}(s) J_{n+\ell+1}(s)$ in closed form for all $s \ge 0$ by differentiating termwise using $2 J_m' = J_{m-1} - J_{m+1}$:
$$
\frac{d}{ds}\Big(J_m(s) J_{m+1}(s)\Big) = \frac{1}{2}(J_m^2 - J_{m+1}^2) + \frac{1}{2}(J_{m-1} J_{m+1} - J_m J_{m+2}).
$$
Summing from $m = \ell + 1$ to $\infty$ telescopes both terms on the right-hand side:
$$
\frac{d}{ds} \sum_{n=1}^\infty J_{n+\ell}(s) J_{n+\ell+1}(s) = \frac{1}{2} J_{\ell+1}(s)^2 + \frac{1}{2} J_\ell(s) J_{\ell+2}(s).
$$
On the other hand, using $J_\ell' = \frac{\ell}{s} J_\ell - J_{\ell+1}$, $J_{\ell+2}' = J_{\ell+1} - \frac{\ell+2}{s} J_{\ell+2}$, and $2 J_{\ell+1}' = J_\ell - J_{\ell+2}$,
$$
\frac{d}{ds}\left[\frac{s}{2}\big(J_{\ell+1}(s)^2 - J_\ell(s) J_{\ell+2}(s)\big)\right] = \frac{1}{2} J_{\ell+1}(s)^2 + \frac{1}{2} J_\ell(s) J_{\ell+2}(s).
$$
Since both sides vanish at $s = 0$, $\sum_{n=1}^\infty J_{n+\ell}(s) J_{n+\ell+1}(s) = \frac{s}{2}\big(J_{\ell+1}(s)^2 - J_\ell(s) J_{\ell+2}(s)\big)$ identically. Setting $s = j_{\ell,k}$ (where $J_\ell(s) = 0$) gives $\langle g, C g \rangle = \frac{s}{2} J_{\ell+1}(s)^2 = G_\ell(s)$.

For the integral representation, Graf's addition theorem gives $J_0(2 s \sin t) = \sum_{m=-\infty}^\infty J_m(s)^2 \cos(2 m t)$, so $J_m(s)^2 = \frac{1}{\pi} \int_0^\pi J_0(2 s \sin t) \cos(2 m t)\,dt$. Using the Fourier series $\sum_{n=1}^\infty \frac{e^{2 i n t}}{n} = -\ln(1 - e^{2 i t}) = -\ln(2 \sin t) + i(\frac{\pi}{2} - t)$ for $t \in (0, \pi)$, multiplying by $e^{2 i \ell t}$, taking the real part, and integrating against $J_0(2 s \sin t)/\pi$ (justified by dominated convergence since $\ln(2\sin t) \in L^1(0, \pi)$ and $\sum_{n=1}^\infty J_{n+\ell}(s)^2/n$ converges absolutely) yields the stated integral for $F_\ell(s)$.

For Part 1 ($\ell = 0$), $\sum_{m=-\infty}^\infty J_m(s)^2 = 1$ and $J_{-m} = (-1)^m J_m$ give $\sum_{n=1}^\infty J_n(s)^2 = \frac{1 - J_0(s)^2}{2} = \frac{1}{2}$ at $s = j_{0,k}$, while $\frac{1}{\pi}\int_0^\pi J_0(2 s \sin t)\,dt = J_0(s)^2 = 0$ at $s = j_{0,k}$, allowing $\ln(2 \sin t)$ to be replaced by $\ln(\sin t)$.

For Part 2, $u(s) = \sqrt{s} J_\ell(s)$ solves $u''(s) + q_\ell(s) u(s) = 0$ with $q_\ell(s) = 1 - \frac{\ell^2 - 1/4}{s^2}$. At each zero $s = j_{\ell,k}$, $u'(s)^2 = s J_\ell'(s)^2 = s J_{\ell+1}(s)^2 = 2 G_\ell(s)$. For $\ell \ge 1$, $q_\ell'(s) > 0$ on $(0, \infty)$, so the Sonin--Pólya functional $E(s) = u'(s)^2 + q_\ell(s) u(s)^2$ satisfies $E'(s) = q_\ell'(s) u(s)^2 \ge 0$ (not identically zero on $[j_{\ell,k}, j_{\ell,k+1}]$), proving $2 G_\ell(j_{\ell,k}) = E(j_{\ell,k}) < E(j_{\ell,k+1}) = 2 G_\ell(j_{\ell,k+1})$. For $\ell = 0$, $q_0'(s) = -\frac{1}{2 s^3} < 0$, reversing the monotonicity. $\square$

---

## 5. Theorem 4: Self-Consistent Quadratic Bootstrap Certification

Let $b_0 \ge r \ge 0$, $\ell \ge 0$, $k \ge 1$, $s > \varepsilon > 0$, and $z \in \mathbb{Z}^N \setminus \{0\}$ (embedded in $\ell^2(\mathbb{N})$ with $z_n = 0$ for $n > N$), with unit vector $\hat z = z / \|z\|_2$.

**Theorem 4 (Self-Consistent Quadratic Bootstrap).** *Suppose on the full half-line $\ell^2(\mathbb{N})$:*
1. *(Index and spectral gap at $b_0$.) $H(b_0, s - \varepsilon)$ has inertia $k - 1$, $H(b_0, s + \varepsilon)$ has inertia $k$, and there exists $\gamma > \varepsilon$ such that $H(b_0, s) + \gamma I$ has inertia $k - 1$ and $H(b_0, s) - \gamma I$ has inertia $k$, where $H(b, s) := D(b) - s C$.*
2. *(Trial observables.) Let $c_{\mathrm{val}} \le \langle \hat z, C \hat z \rangle$ be positive, $\alpha > 0$ be rational, $Q := W - \alpha C$, $q_0 \ge |\langle \hat z, Q \hat z \rangle|$, and let $\mathrm{res} \ge \|H(b_0, s) \hat z\|_2$, $\nu_Q \ge \|Q \hat z\|_2$, and $\nu_C \ge \|C \hat z\|_2$ (all evaluated on sites $1, \dots, N+1$, capturing the exact $\ell^2(\mathbb{N})$ norms).*
3. *(Bootstrap contraction.) There exists $\delta_S > 0$ such that*
   $$
   e_{\mathrm{op}} := r + \varepsilon + r(\alpha + \delta_S) < \gamma, \qquad
   \sigma := \frac{\mathrm{res} + r \nu_Q + (\varepsilon + r \delta_S)\nu_C}{\gamma - e_{\mathrm{op}}} < \frac{c_{\mathrm{val}}}{2},
   $$
   *and*
   $$
   \frac{q_0 + 2\sigma \nu_Q + \sigma^2(1 + \alpha + q_0)}{c_{\mathrm{val}} - 2\sigma} < \delta_S.
   $$

*Then for every $b \in [b_0 - r, b_0 + r]$,*
$$
|S_{\ell,k}'(b) - \alpha| < \delta_S.
$$

### Proof of Theorem 4

Condition 1 certifies $s_k(b_0) \in (s - \varepsilon, s + \varepsilon)$ and that every eigenvalue $\lambda_j(H(b_0, s))$ with $j \neq k$ satisfies $|\lambda_j(H(b_0, s))| > \gamma$.

Set $I = [b_0 - r, b_0 + r]$ and define $J = \{b \in I : |S_{\ell,k}'(u) - \alpha| < \delta_S \text{ for all } u \text{ between } b_0 \text{ and } b\}$. Let $b \in I$ satisfy $|S_{\ell,k}'(u) - \alpha| \le \delta_S$ for all $u$ between $b_0$ and $b$. Then:
- $|s_k(b) - s| \le |s_k(b_0) - s| + |\int_{b_0}^b S_{\ell,k}'(u)\,du| \le \varepsilon + r(\alpha + \delta_S)$, so since $\|W\|_{\mathrm{op}} = \|C\|_{\mathrm{op}} = 1$,
  $$
  \|H(b, s_k(b)) - H(b_0, s)\|_{\mathrm{op}} \le r + \varepsilon + r(\alpha + \delta_S) = e_{\mathrm{op}} < \gamma.
  $$
  By Weyl's inequality, every nonzero eigenvalue of $H(b) := H(b, s_k(b))$ has magnitude strictly greater than $\gamma - e_{\mathrm{op}}$, and the simple zero eigenvalue is the $k$-th eigenvalue with unit eigenvector $g = g(b)$ chosen so that $\cos\theta := \langle g, \hat z \rangle \ge 0$.
- Moreover, $|(s_k(b) - s) - \alpha(b - b_0)| \le |s_k(b_0) - s| + |\int_{b_0}^b (S_{\ell,k}'(u) - \alpha)\,du| \le \varepsilon + r \delta_S$. Rewriting
  $$
  H(b) \hat z = H(b_0, s) \hat z + (b - b_0) Q \hat z - \big((s_k(b) - s) - \alpha(b - b_0)\big) C \hat z,
  $$
  the triangle inequality and the spectral gap on $g^\perp$ give
  $$
  \sin\theta \le \frac{\|H(b) \hat z\|_2}{\gamma - e_{\mathrm{op}}} \le \frac{\mathrm{res} + r \nu_Q + (\varepsilon + r \delta_S)\nu_C}{\gamma - e_{\mathrm{op}}} = \sigma.
  $$
- Writing $g = \cos\theta\, \hat z + \sin\theta\, v$ with $v \perp \hat z$ and $\|v\|_2 = 1$,
  $$
  \langle g, Q g \rangle = \langle \hat z, Q \hat z \rangle + 2\cos\theta\sin\theta\,\langle v, Q \hat z \rangle + \sin^2\theta\,(\langle v, Q v \rangle - \langle \hat z, Q \hat z \rangle).
  $$
  Since $\|Q\|_{\mathrm{op}} \le \|W\|_{\mathrm{op}} + \alpha \|C\|_{\mathrm{op}} = 1 + \alpha$, this yields $|\langle g, Q g \rangle| \le q_0 + 2\sigma \nu_Q + \sigma^2(1 + \alpha + q_0)$.
- For the denominator, by symmetry of $C$ and $\|C\|_{\mathrm{op}} = 1$,
  $$
  |\langle g, C g \rangle - \langle \hat z, C \hat z \rangle| = |\langle g - \hat z, C(g + \hat z) \rangle| \le \|g - \hat z\|_2 \|g + \hat z\|_2 = \sqrt{2 - 2\cos\theta}\sqrt{2 + 2\cos\theta} = 2\sin\theta \le 2\sigma,
  $$
  so $\langle g, C g \rangle \ge c_{\mathrm{val}} - 2\sigma > 0$.
- Combining numerator and denominator gives
  $$
  |S_{\ell,k}'(b) - \alpha| = \frac{|\langle g, Q g \rangle|}{\langle g, C g \rangle} \le \frac{q_0 + 2\sigma \nu_Q + \sigma^2(1 + \alpha + q_0)}{c_{\mathrm{val}} - 2\sigma} < \delta_S.
  $$

Applying this at $b = b_0$ (where the hypothesis on $u$ is vacuous) shows $b_0 \in J$. By continuity of $S_{\ell,k}'$ on $I$, $J$ is open in $I$. For any $b \in \overline{J}$, continuity gives $|S_{\ell,k}'(u) - \alpha| \le \delta_S$ on the segment between $b_0$ and $b$, so the bound above yields $|S_{\ell,k}'(b) - \alpha| < \delta_S$, hence $b \in J$. Thus $J$ is nonempty, open, and closed in the connected interval $I$, so $J = I$. $\square$

**Implementation of condition 2 (Revision 2).** The verifier chooses $\alpha = A/10^{10}$ with $A \in \mathbb{Z}$. Since Python stores fractions in reduced form, $A$ is recovered as `a_int = int(alpha * 10**10)`, not as `alpha.numerator`. With $L_N = \operatorname{lcm}(1, \dots, N)$, the integers computed by the verifier are exactly
$$
2 \cdot 10^{10} L_N (Q z)_n, \qquad n = 1, \dots, N+1,
$$
including the final component at $n = N+1$, which is $-10^{10} L_N A z_N$. Dividing the sum of their squares by $(2 \cdot 10^{10} L_N)^2 \|z\|_2^2$ therefore gives $\|Q \hat z\|_2^2$, and an upward-rounded square root gives the required upper bound $\nu_Q$. The verifier also compares this squared norm, at every certification attempt that reaches this step, with a separate computation using the reduced representation of $\alpha$. The previous submission incorrectly used `alpha.numerator`; its cell certificates are superseded.

### Certified Coverage (Pure-Python Exact Rational Verifier)

Executing `GOMAXPROCS=1 python3 verify_certificate.py` (100% pure Python `int` and `fractions.Fraction`, zero floats, zero third-party packages, exact Schur tail check on $\ell^2(\mathbb{N})$) certifies $S_{\ell,k}'(b) > S_{\ell,k+1}'(b)$ across **502 cells** (only these finite ranges are certified):
- **High-frequency $b = 0$**: all **25 pairs** $0 \le \ell \le 4, 1 \le k \le 5$ (minimum margin $\ge 0.028010$).
- **Core 12 pairs** $0 \le \ell \le 3, 1 \le k \le 3$: entire interval **$b \in [0, 4]$** ($0 < a \le 4$, a $4\times$ expansion in $b$ over [ZC, §18]).
- **Fundamental pair $(\ell, k) = (0, 1)$**: entire interval **$b \in [0, 25]$** ($0 < a \le 10$, a $25\times$ expansion in $b$ over [ZC, §18], 200 total cells: 32 on $[0, 4]$ and 168 on $[4, 25]$).
- **Higher-index pairs** $(0,4), (0,5), (4,1), (4,2), (5,1)$: entire interval **$b \in [0, 2]$** ($0 < a \le 2\sqrt{2}$).
- **Finite-truncation negative control**: exact algebraic verification in $\mathbb{Z}[\sqrt{57}]$ that on the 4-site principal section at $\ell = 0, b = 0$, $S_{0,1}^{(4)\prime}(0) < S_{0,2}^{(4)\prime}(0)$ (exact margin coefficient $101564 > 0$), showing that a finite truncation can reverse the ordering.
- **Breakdown**: the 502 cells consist of 25 point cells at $b = 0$, 229 cells for the core pairs on $[0, 4]$, 168 cells for $(0, 1)$ on $[4, 25]$, and 80 cells for the five higher-index pairs on $[0, 2]$. Printed margins are rounded downward. The per-range cell counts and margins, compared with the superseded submission, are listed in [REVISIONS.md](REVISIONS.md).

---

## 6. Theorem 5: Exact Conditional Reduction Theorem

**Theorem 5 (Exact Conditional Reduction).** *For any $\ell \ge 0$, $k \ge 1$, and $b > 0$, set $s_j = S_{\ell,j}(b)$ and $A_{\ell,j} = (j - \frac{1}{2})^2 + \ell(j - \frac{1}{2})$. Then the spacing-derivative inequality $\frac{d}{da}(s_{\ell,k+1}(a) - s_{\ell,k}(a)) < 0$ holds if and only if the shifted $\mathfrak{su}(1,1)$ eigenvalues $E_{\ell,j}(s) = (j - \frac{1}{2}) s + \Delta_{\ell,j}(s)$ of $\widetilde{H}(s) = (K_0 - \frac{s-\ell}{2})^2 + s(K_0 - K_1)$ satisfy*
$$
\sqrt{b + A_{\ell,k+1} + \Delta_{\ell,k+1}(s_{k+1})} - \sqrt{b + A_{\ell,k} + \Delta_{\ell,k}(s_k)} > \Delta_{\ell,k+1}'(s_{k+1}) - \Delta_{\ell,k}'(s_k).
$$
*In particular, the full PC-91216 conjecture is equivalent to proving this inequality for all $\ell \ge 0$, $k \ge 1$, and $b > 0$.*

### Proof of Theorem 5

Immediate from Theorem 1(3) since $S_{\ell,k}'(b) > S_{\ell,k+1}'(b) \iff 1/S_{\ell,k}'(b) < 1/S_{\ell,k+1}'(b) \iff B_{\ell,k}'(s_k) < B_{\ell,k+1}'(s_{k+1})$. $\square$

---

## References

- **[B]** V. M. Buchstaber and A. A. Glutsyuk, *On determinants of modified Bessel functions and entire solutions of double confluent Heun equations*, arXiv:1509.01725v4 (2015), §3.
- **[ZC]** X. Zhang and Z. Cui, *The spacing of Shapiro step closures*, pinned repository `DelicateNorman/josephson-step-spacing` commit `6cc5e7578e7c80cf1ccdcd9f310cd8f5ac30f290` (`proof.md`, `bounds.py`), 2026.
- **[DLMF]** NIST Digital Library of Mathematical Functions, §10.21 (Zeros of Bessel Functions), https://dlmf.nist.gov/10.21.
