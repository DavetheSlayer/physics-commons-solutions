# Structural, Spectral-Cancellation, and Elastic-Unitarity Obstructions for Froissart-Bound Saturation on the Exact Class $\mathcal{A}$ (PC-90866)

## 1. Exact Problem Setting and Scope

We work directly on the exact class $\mathcal{A}$ defined in Physics Commons problem **PC-90866** (Issue `#7219`, following Kupsch [1, Sec. 2]) for the elastic scattering of two identical neutral scalar particles ("pions") of mass $m = 1$ in $4$ space-time dimensions, with Mandelstam invariants $s + t + u = 4$, no bound states, and first inelastic threshold at $s = 16$:

1. **Mandelstam analyticity and reality:** $A(s,t)$ is holomorphic in
   $$D = \{(s,t) \in \mathbb{C}^2 : s \notin [4,\infty),\ t \notin [4,\infty),\ s+t \notin (-\infty,0]\}$$
   and satisfies $A(\bar{s}, \bar{t}) = \overline{A(s,t)}$ on $D$.
2. **Polynomial bound and locally Hölder boundary values:** There exist real constants $C > 0$ and $n \ge 0$ such that $|A(s,t)| \le C(1 + |s| + |t|)^n$ on $D$, and $A$ extends to locally Hölder continuous boundary values from each side of the cuts, including simultaneous boundary values $A(s \pm i0, t \pm i0)$ and threshold points.
3. **Crossing symmetry:** $A(s,t) = A(t,s) = A(s,u)$ with $u = 4 - s - t$.
4. **Elastic unitarity:** For $s > 4$ and integers $l \ge 0$,
   $$a_l(s) = \frac{1}{2\sqrt{s(s-4)}} \int_{4-s}^{0} A(s+i0, t)\, P_l\!\left(1 + \frac{2t}{s-4}\right) dt,$$
   satisfies $\operatorname{Im} a_l(s) = |a_l(s)|^2$ for all $l \ge 0$ and all $4 < s \le 16$.
5. **Inelastic unitarity:** $|a_l(s)|^2 \le \operatorname{Im} a_l(s) \le 1$ for all $l \ge 0$ and all $s > 16$.

By crossing (Property 3), $A(s+i0, t)$ is symmetric under $t \leftrightarrow 4 - s - t$, i.e., $z = 1 + \frac{2t}{s-4} \mapsto -z$, so $a_l(s) = 0$ identically for every odd $l$. The optical theorem and elastic cross-section in the normalization of [1] are
$$\sigma(s) = \frac{8\pi}{\sqrt{s(s-4)}}\, \operatorname{Im} A(s+i0, 0) = \frac{16\pi}{s-4} \sum_{k=0}^{\infty} (4k+1)\, \operatorname{Im} a_{2k}(s),$$
$$\sigma_{\mathrm{el}}(s) = \frac{16\pi}{s-4} \sum_{k=0}^{\infty} (4k+1)\, |a_{2k}(s)|^2 \le \sigma(s).$$
(The standard identical-particle convention multiplies both $\sigma$ and $\sigma_{\mathrm{el}}$ by $2$.)

**Honest scope statement.** We do **not** claim a full resolution (proof or disproof) of the open Task of PC-90866 or of Milestones 1–2. Instead, we prove five theorems on the exact class $\mathcal{A}$ (using only Properties 1–5; where a statement needs an extra hypothesis, it is stated in the theorem) together with a list of necessary conditions that any Froissart-saturating $A \in \mathcal{A}$ must meet, placed between Kupsch's inelastic Froissart-saturating construction [1, Sec. 5.3] and the elastic-unitarity Regge fixed-point problem [1, Sec. 6]. Several of the ingredients are known; Section 1.1 states precisely what is taken from the literature and what is added here.

**Revision 2 (2026-12-28).** Following the maintainer review: Theorem 3 and Theorem 4(2) are restricted to the strips where the elastic-unitarity argument applies, and the Mandelstam-equation prefactor is corrected to $\frac{2}{\pi\sqrt{s(s-4)}}$; Theorem 1(2) is corrected (constant $\frac{n^2}{16}$ under $\sigma(s) \ge s^{-1}$, and $\frac{(n-1)^2}{16}$ only under $\sigma(s) \ge s^{-\delta}$ eventually for every $\delta > 0$); known results are credited (Section 1.1) and the Theorem 5 conclusion is limited to the asymptotic forms it actually excludes. See `REVISIONS.md`.

**Revision 3 (2026-12-28).** Following the maintainer's second review: the closed rational boundary curves $b_1$, $b_2$ of Theorem 3 are no longer listed as new; they are credited to Martin and Roy [8, Eqs. (15) and (16)] (Section 1.1 and Section 4). Theorem 5 is restricted to $p > -1$, because its proof uses $C_p(t) > 0$, which fails for $p le -1$ (Section 6). The description of Kupsch's Lemma 1 [1, Sec. 6.2] in the necessary-conditions paragraph is corrected: the lemma only prevents use of the method of [1, Sec. 5.2]; it does not break positivity for large $l$. See `REVISIONS.md`.

### 1.1 What was known and what is new

- **Theorem 1(1).** The Froissart bound itself is classical (Froissart; Martin; see Kupsch [1, Sec. 3.1, Eq. (16)]). What we add is a self-contained even-spin derivation from Properties 1–5 using the elementary Lemma 1.1, with the explicit constant $\frac{\pi(n-1)^2}{2}$ in the normalization of [1].
- **Theorem 1(2).** A slope bound obtained by the same Froissart-type truncation; we claim only the corrected constants stated below.
- **Theorem 2.** Bounds of the black-disc and MacDowell–Martin type are classical. We do not claim the type of bound as new; what we add is the exact finite-$s$ even-spin form and its proof through the exact moment identities of Lemma 2.1 and the cubic envelope of Lemma 2.2.
- **Theorem 3.** Known, including the closed rational boundary curves. The Karplus–Mandelstam support boundary $s = \frac{16t}{t-4}$ is classical (Mandelstam; recalled as Eq. (13) of Martin and Roy [8]). Martin and Roy [8] give the positivity domain in exactly our closed rational form: Eq. (15), $4 \le t \le 16$, $\frac{16t}{t-4} \le s \le 4\left(\frac{3t+4}{t-4}\right)^2$ (equivalently $4 + \frac{64}{s-16} \le t \le 4 + \frac{32}{\sqrt{s}-6}$), and Eq. (16), its mirror $4 \le s \le 16$, $\frac{16s}{s-4} \le t \le 4\left(\frac{3s+4}{s-4}\right)^2$; they attribute the positivity domain to Mahoux and Martin [9], and their derivation through $\theta \le 3\theta_0$ is the same multiple-angle argument as our $\cosh(2k\alpha)$, $k = 1, 2, 3$. So $b_1(s) = \frac{16s}{s-4}$ and $b_2(s) = 4\left(\frac{3s+4}{s-4}\right)^2$ are not new. (Revision 2 listed the closed rational form via $\cosh(2k\alpha)$ as new; that claim is withdrawn in Revision 3.) What we add is only the bookkeeping of which parts are covered by elastic unitarity in one channel (the strip restrictions of Revision 2) and exact rational certificates of these identities.
- **Theorem 4(1).** The bound $\operatorname{Im} A(s+i0,0) \le \mathrm{const}\, s(\log s)^{-1}$ for amplitudes with positive double spectral functions is Kupsch's Eq. (18) [1, Sec. 3.2], due to Goebel and to Martin. What we add is the explicit constant: $\sigma(s) \le \frac{2\pi}{\log s}(1+o(1))$ energy by energy, via the monotonicity Lemma 4.1.
- **Theorem 4(2)–(3).** The quantitative negative-spectral-mass inequality without a positivity assumption is, to our knowledge, not stated in [1] or [8]; it is a direct extension of the Theorem 4(1) argument.
- **Theorem 5.** The exclusion of $A_s(s,t) \simeq s^p(\log s)^q f(t)$ for any $p \in \mathbb{R}$ and $q \ge -1$ is given by Kupsch [1, Sec. 3.3] (Gribov's theorem and its extension), who also notes that $q < -1$ leads to no contradiction. We give a self-contained proof for intervals $(t_1, t_2) \subset (4, 16)$ in the class $\mathcal{A}$; we do not claim the result as new. Our proof covers only $p > -1$ (Revision 3); for $p \le -1$ we rely on no argument of our own and make no claim.

---

## 2. Theorem 1: Elementary Laplace Legendre Bound and Exact Even-Spin Froissart–Lukaszuk–Martin Upper Bound

### Lemma 1.1 (Elementary Laplace Lower Bound for $P_l(\cosh \eta)$)
For every integer $l \ge 2$ and every real $\eta > 0$ satisfying $l \sinh \eta \ge e^{\eta}$,
$$P_l(\cosh \eta) \ge \frac{\sqrt{2}}{4\pi\sqrt{l \sinh \eta}}\, e^{(l + \frac{1}{2})\eta}.$$

*Proof.* By Laplace's first integral representation,
$$P_l(\cosh \eta) = \frac{1}{\pi} \int_0^\pi (\cosh \eta + \sinh \eta \cos \phi)^l\, d\phi.$$
Since $l \sinh \eta \ge e^{\eta} > 0$, the quantity $\delta := \frac{e^{\eta}}{l \sinh \eta}$ lies in $(0, 1]$, so $\theta := \arccos(1 - \delta) \in (0, \pi/2]$ is well defined. Using $1 - \cos \theta = 2 \sin^2(\theta/2) \le \theta^2/2$, we have $\theta \ge \sqrt{2\delta} = \sqrt{\frac{2 e^{\eta}}{l \sinh \eta}}$. For every $\phi \in [0, \theta]$,
$$\cosh \eta + \sinh \eta \cos \phi \ge \cosh \eta + (1 - \delta)\sinh \eta = e^{\eta} - \delta \sinh \eta = \left(1 - \frac{1}{l}\right) e^{\eta}.$$
Because $\cosh \eta + \sinh \eta \cos \phi > 0$ on $[0, \pi]$ and $(1 - 1/l)^l \ge (1 - 1/2)^2 = 1/4$ for all $l \ge 2$, restricting the integral to $[0, \theta]$ yields
$$P_l(\cosh \eta) \ge \frac{\theta}{\pi} \left(1 - \frac{1}{l}\right)^l e^{l\eta} \ge \frac{\sqrt{2}}{4\pi\sqrt{l \sinh \eta}}\, e^{(l + \frac{1}{2})\eta}. \qquad \square$$

### Theorem 1 (Exact Even-Spin Froissart–Lukaszuk–Martin Upper Bound on $\mathcal{A}$)
Let $A \in \mathcal{A}$ satisfy Property 2 with exponent $n \ge 1$. Then:
1. **Pointwise even-spin Froissart bound:**
   $$\limsup_{s \to \infty} \frac{\sigma(s)}{(\log s)^2} \le \frac{\pi (n - 1)^2}{2}.$$
2. **Forward-slope upper bound (corrected in Revision 2):** Let $B(s) := \left.\frac{\partial}{\partial t} \log A_s(s, t)\right|_{t=0}$ be the forward diffraction slope.
   (a) If $\sigma(s) \ge s^{-1}$ for all large $s$, then
   $\limsup_{s \to \infty} \frac{B(s)}{(\log s)^2} \le \frac{n^2}{16}.$
   (b) If for every $\delta > 0$ one has $\sigma(s) \ge s^{-\delta}$ for all sufficiently large $s$ (in particular if $\sigma(s) \ge c(\log s)^2$ or $\sigma(s) \ge c_0 > 0$), then
   $\limsup_{s \to \infty} \frac{B(s)}{(\log s)^2} \le \frac{(n - 1)^2}{16}.$
   (The version of Revision 1, claiming $\frac{(n-1)^2}{16}$ under $\sigma(s) \ge s^{-1}$ alone, does not follow from the argument and is withdrawn.)
3. **Energy-averaged Lukaszuk–Martin constant:** Combining Properties 1–5 with the Jin–Martin twice-subtracted fixed-$t$ dispersion bound $\int_4^\infty s^{-3} A_s(s, t)\,ds < \infty$ for $0 \le t < 4$ reduces the effective exponent on average to $n = 2$, yielding $\overline{\sigma}(s) \le \frac{\pi}{2}(\log s)^2 (1 + o(1))$ in the normalization of [1] (equivalently $\pi (\log s)^2$ in the standard identical-particle normalization).

*Proof.* Fix any $t \in (0, 4)$ and set $z = 1 + \frac{2t}{s-4} = \cosh \eta(s,t)$ with $\eta(s,t) = \operatorname{arccosh}(1 + \frac{2t}{s-4}) = \frac{2\sqrt{t}}{\sqrt{s}}(1 + O(s^{-1}))$ and $\sinh \eta = \frac{2\sqrt{t}}{\sqrt{s}}(1 + O(s^{-1}))$. Since $A_s(s,t) = 2\sqrt{\frac{s}{s-4}} \sum_{k=0}^\infty (4k+1)\operatorname{Im} a_{2k}(s) P_{2k}(\cosh \eta)$ has all terms non-negative and satisfies $A_s(s,t) \le C(1 + s + t)^n$ by Property 2, choose any $\varepsilon > 0$ and set
$$L(s) := \frac{n - 1 + \varepsilon}{2\sqrt{t}}\, \sqrt{s}\, \log s.$$
For all even $l = 2k > L(s)$ and large $s$, we have $l \sinh \eta \ge (n - 1 + \varepsilon)\log s > e^{\eta}$, so Lemma 1.1 applies and gives
$$(2l + 1)\, \operatorname{Im} a_l(s) \le \frac{4\pi\sqrt{l \sinh \eta}}{\sqrt{2}}\, e^{-(l + \frac{1}{2})\eta} \cdot (2l+1)\, \operatorname{Im} a_l(s)\, P_l(\cosh \eta).$$
Summing over all even $l > L(s)$ and bounding $\sqrt{l \sinh \eta}\, e^{-(l + \frac{1}{2})\eta}$ at $l = L(s)$ shows that the tail satisfies
$$\sum_{\substack{l > L(s) \\ l\text{ even}}} (2l+1)\, \operatorname{Im} a_l(s) \le C'\, \sqrt{L(s)\sinh \eta}\, e^{-L(s)\eta}\, A_s(s,t) \le C''\, (\log s)^{1/2}\, s^{1 - \varepsilon} = o(s).$$
For the bulk $l \le L(s)$, since $0 \le \operatorname{Im} a_{2k}(s) \le 1$ and $a_{2k+1}(s) = 0$, letting $K = \lfloor L(s)/2 \rfloor + 1$ gives
$$\sum_{\substack{l \le L(s) \\ l\text{ even}}} (2l+1)\, \operatorname{Im} a_l(s) \le \sum_{k=0}^{K-1} (4k+1) = K(2K-1) = \frac{L(s)^2}{2} + O(L(s)).$$
Multiplying by $\frac{16\pi}{s-4}$ yields
$$\limsup_{s \to \infty} \frac{\sigma(s)}{(\log s)^2} \le 8\pi \cdot \frac{(n - 1 + \varepsilon)^2}{4t} = \frac{2\pi(n - 1 + \varepsilon)^2}{t}.$$
Letting $t \uparrow 4$ and $\varepsilon \downarrow 0$ proves part 1. For part 2, using $P_l'(1) = \frac{l(l+1)}{2}$,
$$B(s) = \frac{1}{s-4}\,\frac{\sum_{l\text{ even}} (2l+1)\, l(l+1)\, \operatorname{Im} a_l(s)}{\sum_{l\text{ even}} (2l+1)\, \operatorname{Im} a_l(s)}.$$
For part 2 take a cutoff $L_a(s) := \frac{a}{2\sqrt{t}}\sqrt{s}\log s$ with a parameter $a > 0$, so that $e^{-L_a\eta} = s^{-a}(1+o(1))$. With $D := \sum_{l\text{ even}}(2l+1)\operatorname{Im} a_l(s) = \frac{s-4}{16\pi}\sigma(s)$, the bulk $l \le L_a$ contributes at most $\frac{L_a(L_a+1)}{s-4} = \frac{a^2}{4t}(\log s)^2(1+o(1))$ to $B(s)$. For the weighted tail, Lemma 1.1 gives $\frac{l(l+1)}{P_l(\cosh\eta)} \le C\, l^{5/2}(\sinh\eta)^{1/2}e^{-l\eta}$, which is decreasing in $l$ once $l\eta \ge \frac{5}{2}$ (true for $l \ge L_a$ and large $s$), so
$\sum_{\substack{l > L_a \\ l\text{ even}}} (2l+1)\, l(l+1)\operatorname{Im} a_l(s) \le C\, L_a^{5/2}(\sinh\eta)^{1/2}e^{-L_a\eta}\, A_s(s,t) \le C'\,(\log s)^{5/2}\, s^{1+n-a}.$
Its contribution to $B(s)$ is this quantity divided by $(s-4)D$. (a) If $\sigma(s) \ge s^{-1}$, then $D \ge \frac{s-4}{16\pi s}$ is only of order one, so the tail contribution is $O((\log s)^{5/2}s^{n-a})$, which is $o(1)$ for $a = n + \varepsilon$; the bulk then gives $\frac{(n+\varepsilon)^2}{4t}$. (b) If $\sigma(s) \ge s^{-\delta}$ eventually, then $D \ge c\, s^{1-\delta}$ and the tail contribution is $O((\log s)^{5/2}s^{n-a-1+\delta})$; with $a = n - 1 + \varepsilon$ and $\delta = \varepsilon/2$ it is $o(1)$, and the bulk gives $\frac{(n-1+\varepsilon)^2}{4t}$. Letting $t \uparrow 4$ and $\varepsilon \downarrow 0$ gives (a) and (b). (Revision 1 used $a = n - 1 + 2\varepsilon$ together with $\sigma(s) \ge s^{-1}$; then the tail contribution is of order $s^{1-2\varepsilon}$ up to logarithms and is not $o(1)$, as the maintainer pointed out.) Part 3 follows immediately upon replacing $n$ by $2$ on energy averages via the Jin–Martin bound. $\square$

---

## 3. Theorem 2: Exact Non-Asymptotic Even-Spin Black-Disc and MacDowell–Martin Bounds; Forced Elastic Saturation

For any $A \in \mathcal{A}$ and any $s > 4$, abbreviate $x_k := \operatorname{Im} a_{2k}(s) \in [0, 1]$, $w_k := 4k + 1$, $d_k := 2k(2k+1)$, and define
$$S := \sum_{k=0}^\infty w_k x_k = \frac{s-4}{16\pi}\,\sigma(s), \qquad E := \sum_{k=0}^\infty w_k x_k^2 \le \frac{s-4}{16\pi}\,\sigma_{\mathrm{el}}(s), \qquad T := \sum_{k=0}^\infty w_k d_k x_k = (s-4)\, B(s)\, S.$$

### Lemma 2.1 (Exact Even-Spin Moment Identities)
For every integer $K \ge 1$, the partial sums $S_K := \sum_{k=0}^{K-1} w_k$, $T_K := \sum_{k=0}^{K-1} w_k d_k$, and $U_K := \sum_{k=0}^{K-1} w_k d_k^2$ satisfy
$$S_K = K(2K-1), \qquad T_K = S_K(S_K - 1), \qquad U_K = \frac{2}{3}\, S_K(S_K - 1)(2S_K - 3).$$

*Proof.* Induction on $K \ge 1$. At $K = 1$: $S_1 = 1$, $T_1 = 0 = 1\cdot 0$, $U_1 = 0 = \frac{2}{3}\cdot 1\cdot 0\cdot (-1)$. For the step $K \to K+1$, note $w_K = 4K+1 = S_{K+1} - S_K$, while $S_{K+1} + S_K - 1 = (2K^2 + 3K + 1) + (2K^2 - K) - 1 = 4K^2 + 2K = d_K$, so
$$S_{K+1}(S_{K+1} - 1) - S_K(S_K - 1) = (S_{K+1} - S_K)(S_{K+1} + S_K - 1) = w_K d_K.$$
Similarly, using $2S_{K+1} - 3 = 4K^2 + 6K - 1$ and $2S_K - 3 = 4K^2 - 2K - 3$, direct expansion of $\frac{2}{3}[S_{K+1}(S_{K+1}-1)(2S_{K+1}-3) - S_K(S_K-1)(2S_K-3)]$ yields $(4K+1)(4K^2+2K)^2 = w_K d_K^2$. $\square$

### Lemma 2.2 (Exact Cubic Envelope Identity)
For every real $c \ge 0$,
$$Q(c) := \sum_{k=0}^\infty w_k \max(0, c - d_k)^2 \le \frac{(c + 1)^3 - 1}{6} < \frac{(c + 1)^3}{6}.$$

*Proof.* For each integer $K \ge 1$ and $c \in [d_{K-1}, d_K]$, we have $Q(c) = Q_K(c) := c^2 S_K - 2 c T_K + U_K$. Define $f_K(c) := (c+1)^3 - 6 Q_K(c)$. By Lemma 2.1, its derivative is an exact square:
$$f_K'(c) = 3(c+1)^2 - 12 c S_K + 12 S_K(S_K - 1) = 3\bigl(c - (2S_K - 1)\bigr)^2 \ge 0 \qquad (\forall c \in \mathbb{R}).$$
Hence $f_K$ is non-decreasing on $[d_{K-1}, d_K]$. At each junction $c = d_{K-1}$, the $(K-1)$-th term $(c - d_{K-1})^2$ vanishes, so $f_K(d_{K-1}) = f_{K-1}(d_{K-1})$. By induction from $f_1(0) = 1$, we obtain $f(c) \ge 1$ for all $c \ge 0$, which is $6 Q(c) \le (c+1)^3 - 1$. $\square$

### Theorem 2 (Exact Non-Asymptotic Slope Bounds and Forced Elastic Saturation on $\mathcal{A}$)
For every $A \in \mathcal{A}$ and every energy $s > 4$ with $\sigma(s) > 0$:
1. **Exact even-spin black-disc slope bound:**
   $$B(s) \ge \frac{\sigma(s)}{16\pi} - \frac{1}{s - 4},$$
   with equality if and only if $\operatorname{Im} a_{2k}(s) = \mathbf{1}_{k < K}$ for some integer $K \ge 1$.
2. **Exact even-spin MacDowell–Martin elastic-slope bound:**
   $$B(s) > \frac{\sigma(s)^2}{18\pi\, \sigma_{\mathrm{el}}(s)} - \frac{1}{s - 4}, \qquad\text{equivalently}\qquad \sigma_{\mathrm{el}}(s) > \frac{\sigma(s)^2}{18\pi\!\left(B(s) + \frac{1}{s - 4}\right)}.$$
3. **Forced elastic Froissart saturation:** If $A \in \mathcal{A}$ satisfies the PC-90866 hypothesis $\sigma(s) \ge c(\log s)^2$ for all $s \ge s_0$ (with $c > 0$ and polynomial exponent $n \ge 2$), then both the diffraction slope and the elastic cross-section must saturate the $(\log s)^2$ scale:
   $$\frac{c}{16\pi} \le \liminf_{s\to\infty} \frac{B(s)}{(\log s)^2} \le \limsup_{s\to\infty} \frac{B(s)}{(\log s)^2} \le \frac{(n-1)^2}{16}, \qquad \liminf_{s\to\infty} \frac{\sigma_{\mathrm{el}}(s)}{(\log s)^2} \ge \frac{8 c^2}{9\pi (n-1)^2} > 0.$$

*Proof.*
(1) Since $d_k$ is strictly increasing in $k$ and $0 \le x_k \le 1$, the minimum of $T = \sum w_k d_k x_k$ at fixed $S = \sum w_k x_k \in [S_K, S_{K+1}]$ is uniquely achieved by $x_k = 1$ ($k < K$), $x_K = \theta := \frac{S - S_K}{w_K} \in [0, 1]$, and $x_k = 0$ ($k > K$). The resulting piecewise-linear function $T_{\min}(S) = T_K + \theta w_K d_K$ agrees with the strictly convex quadratic $q(S) = S(S-1)$ at both endpoints $S_K$ and $S_{K+1}$ (by Lemma 2.1), hence $T \ge T_{\min}(S) \ge S(S-1)$ with equality iff $S = S_K$ and $x_k = \mathbf{1}_{k < K}$. Dividing by $(s-4)S$ yields part 1.

(2) For any $c > T/S$ and $\mu > 0$, set $y_k := \mu \max(0, c - d_k) \ge 0$. Expanding $\sum_{k=0}^\infty w_k (x_k - y_k)^2 \ge 0$ and using $y_k \ge \mu(c - d_k)$ together with $x_k \ge 0$ gives
$$E \ge 2\mu(c S - T) - \mu^2 Q(c).$$
Optimizing over $\mu > 0$ (at $\mu = (c S - T)/Q(c)$) and applying Lemma 2.2 gives
$$E \ge \frac{(c S - T)^2}{Q(c)} > \frac{6 (c S - T)^2}{(c + 1)^3}.$$
Evaluating at $c = \frac{3T}{S} + 2 > \frac{T}{S}$ (so $c S - T = 2(T + S)$ and $c + 1 = 3(T/S + 1)$) gives
$$E > \frac{6 \cdot 4 (T + S)^2}{27 (T/S + 1)^3} = \frac{8}{9}\,\frac{S^3}{T + S} \implies E(T + S) > \frac{8}{9} S^3.$$
Substituting $S = \frac{s-4}{16\pi}\sigma(s)$, $E \le \frac{s-4}{16\pi}\sigma_{\mathrm{el}}(s)$, and $T = (s-4)B(s)S$ yields part 2.

(3) The hypothesis $\sigma(s) \ge c(\log s)^2$ implies $\sigma(s) \ge s^{-\delta}$ eventually for every $\delta > 0$, so Theorem 1(2)(b) applies. Combine parts 1 and 2 with Theorem 1(2)(b): $\sigma_{\mathrm{el}}(s) > \frac{c^2 (\log s)^4}{18\pi \cdot \frac{(n-1)^2}{16}(\log s)^2 (1+o(1))} = \frac{8 c^2}{9\pi (n-1)^2} (\log s)^2 (1 - o(1))$. $\square$

---

## 4. Theorem 3: Exact Rational Karplus–Mandelstam Support and Mahoux–Martin Positivity Domain

**Credit (Revision 3).** The curves $b_1$ and $b_2$ below and the domains $\Omega_+^{(s)}$, $\Omega_+^{(t)}$ are known in exactly this closed rational form: Martin and Roy [8], Eq. (13) ($s \ge \frac{16t}{t-4}$), Eq. (15) ($4 \le t \le 16$, $\frac{16t}{t-4} \le s \le 4(\frac{3t+4}{t-4})^2$) and Eq. (16) ($4 \le s \le 16$, $\frac{16s}{s-4} \le t \le 4(\frac{3s+4}{s-4})^2$), after Mahoux and Martin [9]. Theorem 3 restates these known results on $\mathcal{A}$ with the strip restrictions of Revision 2; the proof is included for completeness and is not new.

For $A \in \mathcal{A}$ and $s > 4$, define the $s$-channel absorptive part $A_s(s,t) := \frac{1}{2i}(A(s+i0,t) - A(s-i0,t))$ and the double spectral function $\rho(s,t) := \operatorname{Im} A_s(s, t+i0) = \frac{1}{2i}(A_s(s, t+i0) - A_s(s, t-i0))$ for $t \ge 4$.

### Theorem 3 (Exact Karplus–Mandelstam Boundary and Mahoux–Martin Positivity Domain on $\mathcal{A}$)
For every $A \in \mathcal{A}$:
1. **Elastic-strip Mandelstam equation and Karplus–Mandelstam support:** On the elastic strip $4 < s \le 16$, Property 4 forces $\rho(s,t)$ to satisfy the Mandelstam elastic-unitarity integral equation
   $\rho(s,t) = \frac{2}{\pi\sqrt{s(s-4)}} \iint_{\substack{t_1, t_2 \ge 4 \\ K(s;\, t, t_1, t_2) > 0}} \frac{A_t^*(s+i0, t_1)\, A_t(s+i0, t_2)}{\sqrt{K(s;\, t, t_1, t_2)}}\, dt_1\, dt_2,$$
   where $K(s;\, t, t_1, t_2) := t^2 + t_1^2 + t_2^2 - 2(t t_1 + t t_2 + t_1 t_2) - \frac{4 t t_1 t_2}{s-4}$. (The prefactor $\frac{2}{\pi\sqrt{s(s-4)}}$ is the Froissart–Gribov constant of Theorem 4 in our normalization; Revision 1 had $\frac{1}{\pi\sqrt{s(s-4)}}$, which was wrong by a factor 2.) Consequently $\rho(s,t) = 0$ for all $4 < s \le 16$ and $4 < t < b_1(s) := \frac{16s}{s-4}$. By crossing (Property 3), $\rho(s,t) = \rho(t,s)$, so $\rho$ vanishes on
   $V := \left\{4 < s \le 16,\ 4 < t < \tfrac{16s}{s-4}\right\} \cup \left\{4 < t \le 16,\ 4 < s < \tfrac{16t}{t-4}\right\}.$
   The two branches $t = \frac{16s}{s-4}$ and $s = \frac{16t}{t-4}$ meet $s = 16$, $t = 16$ at $(16, \frac{64}{3})$ and $(\frac{64}{3}, 16)$; extended beyond the strips they would intersect at $(20, 20)$. **Restriction (Revision 2):** the argument uses elastic unitarity in one of the two channels, so vanishing is proved only on $V$, i.e. when $s \le 16$ or $t \le 16$. We make no claim about points with $s > 16$ and $t > 16$ below both extended branches, such as $(17, 17)$.
2. **Exact rational Mahoux–Martin positivity domain:** Define
   $$b_2(s) := \frac{4(3s + 4)^2}{(s - 4)^2} = \left(\frac{6s + 8}{s - 4}\right)^2.$$
   Then $\rho(s,t) \ge 0$ everywhere on
   $$\Omega_+^{(s)} := \left\{(s,t) : 4 < s \le 16,\ b_1(s) < t < b_2(s)\right\}$$
   and on its crossing mirror $\Omega_+^{(t)} := \{(s,t) : (t,s) \in \Omega_+^{(s)}\} = \{4 < t \le 16,\ b_1(t) < s < b_2(t)\}$. In particular, for every energy $s > 36$, $\rho(s,t) \ge 0$ for all $t \in \bigl(4,\ \min(t_*(s), 16)\bigr)$, where
   $t_*(s) := 4 + \frac{32}{\sqrt{s} - 6}$
   is the exact inverse of $b_2(t) = s$. Since $b_2$ is decreasing and $b_2(16) = \frac{676}{9}$, we have $t_*(s) \le 16$ exactly when $s \ge \frac{676}{9}$: for $s \ge \frac{676}{9}$ the interval is $(4, t_*(s))$, while for $36 < s < \frac{676}{9}$ positivity is proved only up to $t = 16$. Moreover $\rho(s,t) = 0$ on $4 < t < \frac{4s}{s-16}$ (this interval lies in $t < 16$ because $s > \frac{64}{3}$). This interval is Eq. (15) of Martin and Roy [8] (positivity domain of Mahoux and Martin [9]). **Restriction (Revision 2):** Revision 1 stated the interval $(4, t_*(s))$ for all $s > 36$; for $36 < s < \frac{676}{9}$ the part $16 < t < t_*(s)$ is not covered by the argument and is withdrawn.

*Proof.*
(1) On $4 < s \le 16$, $\operatorname{Im} a_l(s) = |a_l(s)|^2$ for all $l \ge 0$ is equivalent via the Mandelstam–Lehmann partial-wave projection to the convolution integral for $\rho(s,t)$ with kernel $K(s;\, t, t_1, t_2)^{-1/2}$. Writing $\cosh \eta_i = 1 + \frac{2t_i}{s-4}$ and $\cosh \eta = 1 + \frac{2t}{s-4}$, the condition $K(s;\, t, t_1, t_2) > 0$ with $t > t_1, t_2 \ge 4$ is exactly $\eta > \eta_1 + \eta_2$. At threshold $t_1 = t_2 = 4$, let $\cosh(2\alpha) := 1 + \frac{8}{s-4} = \frac{s+4}{s-4}$. Then the minimum threshold for $K > 0$ is $\cosh(4\alpha) = 2\cosh^2(2\alpha) - 1 = 1 + \frac{32s}{(s-4)^2} = 1 + \frac{2 b_1(s)}{s-4}$, giving $b_1(s) = \frac{16s}{s-4}$. *Prefactor (Revision 2).* With $z_i = 1 + \frac{2t_i}{s-4}$, the Froissart–Gribov representation $a_l(s) = \frac{2}{\pi\sqrt{s(s-4)}}\int_4^\infty A_t(s+i0,t_1)\, Q_l(z_1)\, dt_1$ (even $l$, both $t$- and $u$-cuts), the classical identity $Q_l(z_1)Q_l(z_2) = \int_{z_+}^\infty \frac{Q_l(z)\,dz}{\sqrt{\Delta}}$ with $\Delta := z^2 + z_1^2 + z_2^2 - 2zz_1z_2 - 1$ and $z_+ = z_1z_2 + \sqrt{(z_1^2-1)(z_2^2-1)}$, the exact relation $\Delta = \frac{4K(s;\,t,t_1,t_2)}{(s-4)^2}$ and $dz = \frac{2\,dt}{s-4}$ turn $\operatorname{Im} a_l = |a_l|^2$ into the Mandelstam equation with prefactor $\frac{2}{\pi\sqrt{s(s-4)}}$ (the Jacobian factors cancel).

(2) For $4 < s \le 16$ and any $t' \in (4, b_1(s))$, we have $\rho(s, t') = 0$, so $A_t(s+i0, t')$ is real. By crossing, $A_t(s, t') = A_s(t', s)$. When $4 < t' \le 16$, $s \le 16 < \frac{64}{3} \le b_1(t')$; when $t' > 16$, $t' < \frac{16s}{s-4} \iff s < \frac{4t'}{t' - 16}$. In both cases $s$ lies strictly inside the convergence ellipse of the $t'$-channel partial-wave expansion $A_s(t', s) = 2\sqrt{\frac{t'}{t'-4}} \sum_{k=0}^\infty (4k+1)\operatorname{Im} a_{2k}(t') P_{2k}(1 + \frac{2s}{t'-4})$. Because $\operatorname{Im} a_{2k}(t') \ge 0$ (Properties 4–5) and $P_{2k}(z) \ge 1$ for $z > 1$, we have $A_t(s+i0, t') \ge 0$ on the entire interval $4 < t' < b_1(s)$.
In the Mandelstam integral for $\rho(s,t)$, both $t_1$ and $t_2$ are forced below $b_1(s)$ whenever $\eta < 4\alpha + 2\alpha = 6\alpha$. Computing $\cosh(6\alpha) = 4\cosh^3(2\alpha) - 3\cosh(2\alpha) = 1 + \frac{2 b_2(s)}{s-4}$ gives
$$b_2(s) = \frac{s-4}{2}\left(4\left(\frac{s+4}{s-4}\right)^3 - 3\left(\frac{s+4}{s-4}\right) - 1\right) = \frac{4(3s+4)^2}{(s-4)^2},$$
which also satisfies $K(s;\, b_2(s), b_1(s), 4) = 0$ identically. Hence the integrand is everywhere non-negative on $\Omega_+^{(s)}$, and crossing gives $\Omega_+^{(t)}$. The Mandelstam equation is available only in the elastic strip of the first variable, so the mirror statement at a large energy $s$ covers only $4 < t \le 16$: there $\rho(s,t) = \rho(t,s) \ge 0$ whenever $s < b_2(t)$. Inverting $\frac{6t + 8}{t - 4} = \sqrt{s}$ for $s > 36$ gives $t_*(s) = 4 + \frac{32}{\sqrt{s} - 6}$, and $s < b_2(t) \iff t < t_*(s)$; intersecting with $t \le 16$ gives the interval $(4, \min(t_*(s), 16))$. $\square$

---

## 5. Theorem 4: Quantitative Goebel–Martin Bound and $(\log s)^3$ Negative-Spectral-Mass Cancellation Law

Let $A \in \mathcal{A}$ have polynomial exponent $n \ge 0$ in Property 2, and let $l_0 := 2\lfloor n/2 \rfloor + 2$ be the smallest even integer strictly greater than $n$.

### Lemma 4.1 (Exact Even-Spin Heine Sum and Strict Monotonicity of $Q_L(z)/Q_l(z)$)
For every $z > 1$:
1. $S_{l_0}(z) := \sum_{l \ge l_0,\ l\text{ even}} (2l+1)\, Q_l(z) = \frac{z}{z^2 - 1} - \sum_{l < l_0,\ l\text{ even}} (2l+1)\, Q_l(z)$.
2. For every $L > l \ge 0$, the ratio $Q_L(z)/Q_l(z)$ is strictly decreasing on $(1, \infty)$.
3. Consequently, $R_{l_0}(z) := \frac{S_{l_0}(z)}{Q_{l_0}(z)}$ is strictly decreasing on $(1, \infty)$, and for every $s > 4$,
   $$\sup_{t \ge 4} \frac{S_{l_0}\!\left(1 + \frac{2t}{s-4}\right)}{Q_{l_0}\!\left(1 + \frac{2t}{s-4}\right)} = R_{l_0}\!\left(1 + \frac{8}{s-4}\right) = \frac{s - 4}{8 \log s}\bigl(1 + o(1)\bigr) \qquad (s \to \infty).$$

*Proof.*
(1) Averaging Heine's formula $\frac{1}{z - x} = \sum_{l=0}^\infty (2l+1) P_l(x) Q_l(z)$ at $x = 1$ and $x = -1$ (using $P_l(-1) = (-1)^l$) yields $\sum_{l\text{ even}} (2l+1) Q_l(z) = \frac{1}{2}(\frac{1}{z-1} + \frac{1}{z+1}) = \frac{z}{z^2-1}$.

(2) Substituting $v = (\cosh\eta + \sinh\eta\cosh\tau)^{-1} = e^{-\eta} w$ into $Q_l(\cosh\eta) = \int_0^\infty (\cosh\eta + \sinh\eta\cosh\tau)^{-l-1}\,d\tau$ gives, with $q := e^{-2\eta} \in (0, 1)$,
$$Q_l(\cosh\eta) = e^{-(l+1)\eta} \int_0^1 \frac{w^l\, dw}{\sqrt{(1-w)(1-qw)}}.$$
Therefore
$$\frac{Q_L(\cosh\eta)}{Q_l(\cosh\eta)} = q^{(L-l)/2}\, \mathbb{E}_{\mu_q}[w^{L-l}], \qquad d\mu_q(w) \propto w^l (1-w)^{-1/2}(1-qw)^{-1/2}\,dw.$$
As $z$ increases, $q$ strictly decreases. Both $q^{(L-l)/2}$ and $\mathbb{E}_{\mu_q}[w^{L-l}]$ are strictly increasing in $q$, the latter because $\frac{d}{dq}\mathbb{E}_{\mu_q}[w^{L-l}] = \frac{1}{2}\operatorname{Cov}_{\mu_q}\!\bigl(w^{L-l},\, \frac{w}{1-qw}\bigr) > 0$ by Chebyshev's covariance inequality. Hence $Q_L(z)/Q_l(z)$ is strictly decreasing in $z > 1$.

(3) Since $R_{l_0}(z) = \sum_{l \ge l_0,\ l\text{ even}} (2l+1) \frac{Q_l(z)}{Q_{l_0}(z)}$, it is strictly decreasing on $(1, \infty)$ and attains its supremum on $z \ge z_0(s) := 1 + \frac{8}{s-4}$ at $z = z_0(s)$. As $s \to \infty$, $\frac{z_0}{z_0^2 - 1} = \frac{s-4}{16}(1 + O(s^{-1}))$ while $Q_{l_0}(z_0) = \frac{1}{2}P_{l_0}(z_0)\log\frac{z_0+1}{z_0-1} - W_{l_0-1}(z_0) = \frac{1}{2}\log s - H_{l_0} - \log 2 + o(1)$ (using $W_{l_0-1}(1) = H_{l_0}$), giving $R_{l_0}(z_0) = \frac{s-4}{8\log s}(1 + o(1))$. $\square$

### Theorem 4 (Quantitative Goebel–Martin Bound and Negative-Spectral-Mass Cancellation Law)
Part 1 is the Goebel–Martin bound, Eq. (18) of Kupsch [1, Sec. 3.2], with an explicit constant; part 2 needs no positivity assumption on $\rho$.

Let $A \in \mathcal{A}$ have polynomial exponent $n \ge 0$ and $l_0 = 2\lfloor n/2 \rfloor + 2$. Decompose $\rho(s,t) = \rho_+(s,t) - \rho_-(s,t)$ with $\rho_\pm(s,t) := \max(0, \pm \rho(s,t)) \ge 0$, and define
$$\operatorname{Im} a_{l_0}^{(\pm)}(s) := \frac{2}{\pi\sqrt{s(s-4)}} \int_4^\infty \rho_\pm(s,t)\, Q_{l_0}\!\left(1 + \frac{2t}{s-4}\right) dt.$$
Then for every $s > 16$:
1. **Energy-by-energy Goebel–Martin bound with explicit constant (known up to the constant: [1, Eq. (18)]):** If $\rho(s,t) \ge 0$ for all $t \ge 4$ at energy $s$, then
   $$\sigma(s) \le \frac{16\pi}{s-4}\left(\frac{l_0(l_0-1)}{2} + R_{l_0}\!\left(1 + \frac{8}{s-4}\right)\right) = \frac{2\pi}{\log s}\bigl(1 + o(1)\bigr).$$
2. **Negative-Spectral-Mass Cancellation Law (no positivity assumption):** Without any positivity assumption on $\rho$,
   $$\operatorname{Im} a_{l_0}^{(-)}(s) \ge \frac{s-4}{16\pi\, R_{l_0}\!\left(1 + \frac{8}{s-4}\right)}\,\sigma(s) - 1 - \frac{l_0(l_0-1)}{2\, R_{l_0}\!\left(1 + \frac{8}{s-4}\right)} = \frac{\sigma(s)\,\log s}{2\pi}\bigl(1 - o(1)\bigr) - 1,$$
   while $0 \le \operatorname{Im} a_{l_0}^{(+)}(s) - \operatorname{Im} a_{l_0}^{(-)}(s) = \operatorname{Im} a_{l_0}(s) \le 1$. Moreover, by the corrected Theorem 3(2), for every $s > 36$ the integral defining $\operatorname{Im} a_{l_0}^{(-)}(s)$ is supported on $t \ge \min(t_*(s), 16)$: on $t \ge t_*(s) = 4 + \frac{32}{\sqrt{s}-6}$ when $s \ge \frac{676}{9}$, and only on $t \ge 16$ when $36 < s < \frac{676}{9}$ (restricted in Revision 2).
3. **Consequences for PC-90866 and Milestones 1–2:**
   - **Milestone 1** ($\sigma(s) \ge c_0 > 0$): $\operatorname{Im} a_{l_0}^{(-)}(s) \ge \frac{c_0}{2\pi}\log s\,(1 - o(1)) - 1 \to \infty$.
   - **Milestone 2** ($\sigma(s) \ge c_1 \log s$): $\operatorname{Im} a_{l_0}^{(-)}(s) \ge \frac{c_1}{2\pi}(\log s)^2(1 - o(1)) - 1 \to \infty$.
   - **PC-90866 Froissart saturation** ($\sigma(s) \ge c(\log s)^2$): $\operatorname{Im} a_{l_0}^{(-)}(s) \ge \frac{c}{2\pi}(\log s)^3(1 - o(1)) - 1 \to \infty$, requiring $(\log s)^3$-scale cancellation between $\rho_+$ and $\rho_-$ to $O(1)$ precision across all $s \ge s_0$.

*Proof.* Because $|A_s(s,t)| \le C(1 + s + |t|)^n$, $l_0 > n$, and $Q_l(z) = O(z^{-l-1})$, Cauchy contour deformation with $t \leftrightarrow u$ symmetry gives the exact Froissart–Gribov formula
$$\operatorname{Im} a_l(s) = \frac{2}{\pi\sqrt{s(s-4)}} \int_4^\infty \rho(s,t)\, Q_l\!\left(1 + \frac{2t}{s-4}\right) dt \qquad (\forall \text{ even } l \ge l_0).$$
Since $S_{l_0}(z) \le R_{l_0}(z_0)\, Q_{l_0}(z) = O(t^{-l_0-1})$ for $z = 1 + \frac{2t}{s-4}$ and $|\rho(s,t)| \le C(1+s+t)^n$ with $n - l_0 - 1 < -1$, Fubini's theorem applies unconditionally:
$$\sum_{\substack{l \ge l_0 \\ l\text{ even}}} (2l+1)\, \operatorname{Im} a_l(s) = \frac{2}{\pi\sqrt{s(s-4)}} \int_4^\infty \bigl(\rho_+(s,t) - \rho_-(s,t)\bigr)\, S_{l_0}\!\left(1 + \frac{2t}{s-4}\right) dt.$$
Let $M := R_{l_0}(z_0(s))$. By Lemma 4.1(3), $M\, Q_{l_0}(z) - S_{l_0}(z) \ge 0$ for all $t \ge 4$. Subtracting the sum from $M \cdot \operatorname{Im} a_{l_0}(s) \le M$ drops the non-negative $\rho_+$ integral on the LHS and yields
$$\frac{2}{\pi\sqrt{s(s-4)}} \int_4^\infty \rho_-(s,t)\,\Bigl[M\, Q_{l_0}(z) - S_{l_0}(z)\Bigr] dt \ge \sum_{\substack{l \ge l_0 \\ l\text{ even}}} (2l+1)\,\operatorname{Im} a_l(s) - M\,\operatorname{Im} a_{l_0}(s).$$
If $\rho_- \equiv 0$, the LHS is $0$, so $\frac{s-4}{16\pi}\sigma(s) \le \sum_{l < l_0,\text{ even}}(2l+1) + M = \frac{l_0(l_0-1)}{2} + M$, proving part 1. In general, dropping $-S_{l_0}(z) < 0$ on the LHS and bounding $\operatorname{Im} a_{l_0}(s) \le 1$ and $\sum_{l < l_0,\text{ even}} (2l+1)\operatorname{Im} a_l(s) \le \frac{l_0(l_0-1)}{2}$ yields $M\,\operatorname{Im} a_{l_0}^{(-)}(s) \ge \frac{s-4}{16\pi}\sigma(s) - M - \frac{l_0(l_0-1)}{2}$. Dividing by $M$ proves parts 2 and 3. $\square$

---

## 6. Theorem 5: Generalized Gribov–Froissart No-Go Theorem and Exact Conditional Reduction of PC-90866

### Theorem 5 (Generalized Gribov–Froissart No-Go Theorem from $t$-Channel Elastic Unitarity)
This exclusion is known: it is Gribov's theorem and its extension to $s^p(\log s)^q f(t)$ with $q \ge -1$, as given by Kupsch [1, Sec. 3.3], who states it for every $p \in \mathbb{R}$. We include a self-contained proof in the class $\mathcal{A}$ for completeness; **since Revision 3 the statement below is restricted to $p > -1$**, the range in which our proof works.

Let $A \in \mathcal{A}$. There do not exist real numbers $p > -1$, $q \ge -1$, a non-empty open interval $(t_1, t_2) \subset (4, 16)$, and a real-analytic function $f(t)$ on a neighborhood of $(t_1, t_2)$ cut along $[4, \infty)$ with $f(t \pm i0) \not\equiv 0$ on $(t_1, t_2)$ such that
$$A_s(s, t \pm i0) = s^p (\log s)^q\, f(t \pm i0)\bigl(1 + o(1)\bigr) \qquad (s \to \infty)$$
uniformly on $(t_1, t_2)$. In particular, no $A \in \mathcal{A}$ has an absorptive part of the factorized form $s(\log s)^2 f(t)$, $s\log s\, f(t)$ or $s f(t)$ on such an interval, i.e. the specific fixed-$j$ asymptotic forms with $q \ge -1$ are excluded. **Scope (Revision 2):** this does not exclude Froissart saturation (a statement at $t = 0$) by other asymptotic forms; as Kupsch notes [1, Sec. 3.3], factorized forms with $q < -1$ lead to no contradiction, and non-factorized forms are not addressed. **Restriction (Revision 3):** Revisions 1–2 stated the theorem for every $p \in \mathbb{R}$; our proof needs $p > -1$ (see the remark after the proof), so the case $p \le -1$ is withdrawn from our statement. The forms listed above all have $p = 1$ and are unaffected. Revision 1's conclusion that the leading $j$-plane singularity of any amplitude achieving PC-90866 or Milestones 1–2 must move with $t$ is withdrawn; it holds only in the sense that the factorized forms above are excluded.

*Proof.* By crossing (Property 3), the $t$-channel partial waves $a_l(t)$ coincide with $a_l(s)$ evaluated at $s = t$, and for $l > \max(n, p)$ they admit the Froissart–Gribov continuation to complex angular momentum $\operatorname{Re} j > p$:
$$a_j(t) = \frac{2}{\pi\sqrt{t(t-4)}} \int_4^\infty A_s(s, t)\, Q_j\!\left(1 + \frac{2s}{t-4}\right) ds.$$
By Carlson's theorem and Property 4 ($\operatorname{Im} a_l(t) = |a_l(t)|^2$ for all even $l \ge 0$ and $4 < t \le 16$), the analytic continuation satisfies the continued elastic-unitarity identity
$$a_j(t + i0) - a_j(t - i0) = 2i\, a_j(t + i0)\, a_j(t - i0) \iff \frac{1}{a_j(t - i0)} - \frac{1}{a_j(t + i0)} = 2i$$
for all $t \in (t_1, t_2)$ and $\operatorname{Re} j > p$. Since $Q_j(z) = \frac{\sqrt{\pi}\Gamma(j+1)}{2^{j+1}\Gamma(j+3/2)} z^{-j-1}(1 + O(z^{-2}))$ as $z \to \infty$, substituting $A_s(s, t \pm i0) = s^p (\log s)^q f(t \pm i0)(1 + o(1))$ gives, as $j \downarrow p$:
$$a_j(t \pm i0) \sim C_p(t)\, f(t \pm i0) \int_{s_1}^\infty s^{p - j - 1} (\log s)^q\, ds, \qquad C_p(t) := \frac{2}{\pi\sqrt{t(t-4)}} \frac{\sqrt{\pi}\Gamma(p+1)}{2^{p+1}\Gamma(p+3/2)} \left(\frac{t-4}{2}\right)^{p+1} > 0 \quad (p > -1).$$
Here $p > -1$ is used twice: $p + 1 > 0$ and $p + \frac{3}{2} > 0$, so both Gamma factors are finite and positive and $C_p(t) > 0$; and $Q_j(z)$ is holomorphic in $j$ on $\operatorname{Re} j > -1$ for $z > 1$, so the contribution of any finite range $4 \le s \le s_1$ to the Froissart–Gribov integral stays bounded as $j \downarrow p$.
For $q > -1$, the integral equals $\frac{\Gamma(q+1)}{(j - p)^{q+1}}(1 + o(1)) \to +\infty$; for $q = -1$, it equals $\log\frac{1}{j-p} + O(1) \to +\infty$. Choosing $t \in (t_1, t_2)$ where $f(t + i0) \ne 0$ (hence also $f(t - i0) = \overline{f(t+i0)} \ne 0$ by reality), we obtain $|a_j(t \pm i0)| \to \infty$ as $j \downarrow p$. Taking $j \downarrow p$ in $\frac{1}{a_j(t-i0)} - \frac{1}{a_j(t+i0)} = 2i$ yields $0 - 0 = 2i$, a contradiction. $\square$

*Remark (why $p \le -1$ is excluded, Revision 3).* For $p \le -1$ the proof above does not apply. For $-\frac{3}{2} < p < -1$ we have $\Gamma(p+1) < 0 < \Gamma(p+\frac{3}{2})$, so $C_p(t) < 0$; at $p = -\frac{3}{2}$, $1/\Gamma(p+\frac{3}{2}) = 0$, so $C_p(t) = 0$ and for $-1 \le q \le 0$ the leading term vanishes and $a_j$ need not diverge; at negative integers $p$, $\Gamma(p+1)$ has a pole and $C_p(t)$ is undefined; and $Q_j$ has poles at $j = -1, -2, \dots$, which obstruct the continuation $j \downarrow p$ through the Froissart–Gribov integral. We give no separate argument for $p \le -1$ and claim nothing there (Kupsch [1, Sec. 3.3] states the exclusion for all $p \in \mathbb{R}$; we have not checked an argument for $p \le -1$).

### Conditional Reduction of PC-90866 (Necessary Conditions)
The five theorems above give necessary conditions that separate existing constructions from a resolution of **PC-90866**:
- **Without Property 4 (elastic unitarity):** Kupsch [1, Sec. 5.3] constructs $A$ satisfying Properties 1, 2, 3, and 5 with $\sigma(s) \asymp (\log s)^2$ via two moving complex-conjugate Regge cuts $\alpha_\pm(t) = 1 + \lambda\gamma(\pm\sqrt{t})$ meeting at $t = 0$.
- **With Property 4 (elastic unitarity):** Kupsch [1, Sec. 6.1] solves the elastic-unitarity Regge fixed-point problem (Properties 1–4 and $|a_l(s)| \le 1$). Whether such solutions also satisfy positivity $\operatorname{Im} a_l(s) \ge 0$ is discussed in [1, Sec. 6.2]: as a consequence of the Mahoux–Martin positivity domain, $\operatorname{Im} a_l(s)$ is positive for $l \ge \Lambda(s)$ and $s > 20$, with $\Lambda(s)$ an unknown function, while positivity for $l < \Lambda(s)$ at higher energies remains open. (Our Theorem 3(2) certifies only the part of that domain with $t \le 16$, which near the support boundary at energy $s$ is non-empty exactly when $s > \frac{64}{3}$; we do not re-derive Kupsch's statement for $20 < s \le \frac{64}{3}$.) Lemma 1 of [1, Sec. 6.2] shows that, if $\operatorname{Im}\alpha(t+i0) = c_1 (t-4)^{\alpha(4)+1/2} + O((t-4)^{\alpha(4)+1/2+\mu})$ with $c_1 > 0$, $\alpha(4) > 0$, $\mu > 0$, then $\operatorname{Im} \beta(t+i0) = c_2 (t-4)^{\alpha(4)+1/2}\log(t-4) + O((t-4)^{\alpha(4)+1/2})$ with $c_2 > 0$, which is negative just above $t = 4$. Hence the partial-wave coefficients of the Regge residue $\beta$ are negative for large angular momenta, and the method of [1, Sec. 5.2] cannot be used to prove the inelastic inequalities for the fixed-point solutions. The lemma does not show that positivity of $\operatorname{Im} a_l(s)$ fails. **Correction (Revision 3):** Revisions 1–2 said that Lemma 1 breaks positivity $\operatorname{Im} a_l(s) \ge 0$ for large $l$; that misread [1, Sec. 6.2] and is withdrawn.
- **Necessary conditions (softened in Revision 2):** By Theorems 2, 3, 4, and 5, any Froissart-saturating $A \in \mathcal{A}$ must be a crossing-symmetric Mandelstam-analytic amplitude whose absorptive part avoids the factorized forms excluded by Theorem 5 and whose double spectral function $\rho(s,t)$ (these are necessary conditions, not an equivalence):
  1. satisfies the exact elastic-strip Mandelstam integral equation on $4 < s \le 16$ (forcing $\rho = 0$ on the region $V$ of Theorem 3(1) and $\rho \ge 0$ on $\Omega_+^{(s)} \cup \Omega_+^{(t)}$),
  2. carries a $(\log s)^3$-growing negative spectral integral $\operatorname{Im} a_{l_0}^{(-)}(s) \ge \frac{c}{2\pi}(\log s)^3 - O(1)$ supported on $t \ge \min(t_*(s), 16)$ (for $s > 36$) that cancels $\operatorname{Im} a_{l_0}^{(+)}(s)$ to within $[0, 1]$, and
  3. simultaneously maintains $\operatorname{Im} a_{2k}(s) \ge |a_{2k}(s)|^2 \ge 0$ for every $k \ge 0$ and every $s > 16$ with $\sigma_{\mathrm{el}}(s) \asymp (\log s)^2$ and $B(s) \asymp (\log s)^2$.

---

## 7. Primary Sources Inspected

1. J. Kupsch, "Towards the saturation of the Froissart bound", `arXiv:0801.4871v3` (2008).
2. A. Martin, J.-M. Richard, "Investigation of the role of elastic unitarity in high-energy scattering: Gribov's theorem and the Froissart bound", `arXiv:hep-ph/0103283v1` (2001).
3. A. Martin, "Can one improve the Froissart bound?", *AIP Conf. Proc.* **1105**, 258–261 (2009), `arXiv:0812.0680v3`.
4. M. Correia, A. Sever, A. Zhiboedov, "An analytical toolkit for the S-matrix bootstrap", *JHEP* **03** (2021) 013, `arXiv:2006.08221`.
5. P. Tourkine, A. Zhiboedov, "Scattering amplitudes from dispersive iterations of unitarity", *JHEP* **11** (2023) 005, `arXiv:2303.08839`.
6. M. Correia, A. Georgoudis, A. L. Guerrieri, "Cross-Section Bootstrap: Unveiling the Froissart Amplitude", *Phys. Rev. Lett.* **137**, 231905 (2026), `arXiv:2506.04313`.
7. M. A. Gümüş, D. Leflot, P. Tourkine, A. Zhiboedov, "Neural S-matrix Bootstrap II: Solvable 4D Amplitudes with Particle Production", *Prog. Theor. Exp. Phys.* **2026**, 113B10 (2026), `arXiv:2601.22145`.
8. A. Martin, S. M. Roy, "A Lower Bound on Inelasticity in Pion-Pion Scattering", `arXiv:1710.07140v1` (2017). Opened in Revision 2: Eq. (13) (support boundary $s \ge \frac{16t}{t-4}$), Eq. (15) (positivity domain $4 \le t \le 16$, $\frac{16t}{t-4} \le s \le 4\left(\frac{3t+4}{t-4}\right)^2$, i.e. $4 + \frac{64}{s-16} \le t \le 4 + \frac{32}{\sqrt{s}-6}$). Re-opened in Revision 3: Eq. (16) (mirror domain $4 \le s \le 16$, $\frac{16s}{s-4} \le t \le 4\left(\frac{3s+4}{s-4}\right)^2$).
9. G. Mahoux, A. Martin, *Nuovo Cimento* **33**, 883 (1964), as cited by Martin and Roy [8, Ref. 5]; not opened by us.

In Revision 2 we re-opened Kupsch [1] and checked: Sec. 3.1, Eq. (16) (Froissart bound); Sec. 3.2, Eq. (18) ($\operatorname{Im} A(s+i0,0) \le \mathrm{const}\, s(\log s)^{-1}$ for positive double spectral functions, due to Goebel and to Martin); Sec. 3.3 (Gribov's theorem; exclusion of $s^p(\log s)^q f(t)$ for $p \in \mathbb{R}$, $q \ge -1$; no contradiction for $q < -1$).

In Revision 3 we re-opened Kupsch [1, Sec. 6.1–6.2] and checked: solutions of the Regge fixed-point problem with partial waves bounded by unity (end of Sec. 6.1); positivity of $\operatorname{Im} a_l(s)$ for $l \ge \Lambda(s)$ and $s > 20$, and the open problem for $l < \Lambda(s)$ (Sec. 6.2); Lemma 1, Eq. (78), and the remark after it that the techniques of Sec. 5.2 cannot be applied. We also re-checked Sec. 3.3 (statement for any $p \in \mathbb{R}$, $q \ge -1$).
