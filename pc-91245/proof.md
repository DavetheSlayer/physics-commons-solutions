# Proof of Unconditional High-Inertia and All-Inertia Large-Loss Exclusion for PC-91245

## 1. Setup and Notation

Let $q(t) = \max(0, \cos t)$ be the $2\pi$-periodic absorbed solar flux on an equatorial surface element at zero obliquity, with exact Fourier expansion
$$
q(t) = \frac{1}{\pi} + \frac{1}{2}\cos t + \sum_{n=1}^{\infty} \frac{2(-1)^{n+1}}{\pi(4n^2 - 1)}\cos(2nt).
$$
Set $\tilde q(t) := q(t) - \frac{1}{\pi}$, $S_0 := \pi^{-1/4}$, and $\ell := 4 S_0^3 = 4\pi^{-3/4}$.
We equip $L^2(\mathbb{T})$ ($\mathbb{T} = \mathbb{R}/2\pi\mathbb{Z}$) with the normalized inner product and norm
$$
\langle f, g \rangle := \frac{1}{2\pi}\int_0^{2\pi} f(t)g(t)\,dt, \qquad \|f\|_{L^2} := \langle f, f \rangle^{1/2},
$$
and write $\bar f := \langle f, 1 \rangle$, $\tilde f := f - \bar f$, and $f(t) = \bar f + \sum_{k=1}^{\infty}(a_k(f)\cos kt + b_k(f)\sin kt) = \sum_{k\in\mathbb{Z}} \hat f_k e^{ikt}$. We denote by $f^{(1)}$ the $k=1$ harmonic projection, by $f^{(\ge 2)}$ the projection onto $|k| \ge 2$, and by $f^{(\ne 1)} := \bar f + f^{(\ge 2)}$.

Given $c > 0$ and finitely many buried heat stores with conductances $g_j > 0$ and rates $r_j > 0$ ($j = 1, \dots, m$, $m \ge 1$), let $(T, U_1, \dots, U_m)$ be the unique nonnegative $2\pi$-periodic solution of
$$
c T' + \sum_{j=1}^m g_j(T - U_j) + T^4 = q(t), \qquad U_j' = r_j(T - U_j).
$$
Define the linear storage-conduction operator $L T := c T' + \sum_{j=1}^m g_j(T - U_j)$, whose Fourier symbol on $e^{ikt}$ is
$$
Y(ik) = c(ik) + \sum_{j=1}^m \frac{g_j(ik)}{r_j + ik} = A_k + i B_k,
$$
where
$$
A_k := \sum_{j=1}^m \frac{g_j k^2}{r_j^2 + k^2}, \qquad B_k := k\left(c + \sum_{j=1}^m \frac{g_j r_j}{r_j^2 + k^2}\right),
$$
and $A := A_1 > 0$, $B := B_1 > 0$. Let $S$ be the unique nonnegative $2\pi$-periodic solution of the matched single-store equation $L_0 S + S^4 = q$ with $L_0 := B\frac{d}{dt}$ (symbol $Y_0(ik) = ikB$). Set $\Delta L := L - L_0$, with symbol $\widehat{\Delta L}(k) = A_k + i(B_k - kB)$.

The diurnal transverse recoils are
$$
J := \langle T^4, \sin t \rangle = \frac{1}{2\pi}\int_0^{2\pi} T(t)^4\sin t\,dt, \qquad
J_0(B) := \langle S^4, \sin t \rangle = \frac{1}{2\pi}\int_0^{2\pi} S(t)^4\sin t\,dt.
$$
By the periodic maximum principle and $0 \le q(t) \le 1$ (with $q$ nonconstant), $0 < T(t) < 1$, $0 < U_j(t) < 1$, and $0 < S(t) < 1$ for all $t \in \mathbb{R}$. Integrating $U_j' = r_j(T - U_j)$ gives $\overline{U_j} = \bar T$, and integrating $LT + T^4 = q$ gives exact mean flux balance
$$
\overline{T^4} = \overline{S^4} = \bar q = \frac{1}{\pi} = S_0^4.
$$
Write $u := T - S_0$, $u_0 := S - S_0$, $w := u - u_0 = T - S$, and define the nonnegative quartic remainder
$$
R(z) := (S_0 + z)^4 - S_0^4 - \ell z = z^2(6 S_0^2 + 4 S_0 z + z^2) = z^2\big((z + 2S_0)^2 + 2S_0^2\big) \ge 0.
$$
Then $(L + \ell)u = \tilde q - R(u)$ and $(L_0 + \ell)u_0 = \tilde q - R(u_0)$.

---

## 2. Theorem 1: Universal Admittance, Recoil, and Energy-Dissipation Bounds

**Theorem 1.** *For every $B > 0$, every $m \ge 1$, and every finite buried-store network $(c, \{g_j, r_j\}_{j=1}^m)$ with $Y(i) = A + iB$ ($A > 0$):*

1. **(Exact first-harmonic and linearized-plus-remainder recoil identities.)** With $a_1 = a_1(T)$, $b_1 = b_1(T)$, $r_{1,c} := a_1(R(u))$, and $r_{1,s} := b_1(R(u))$,
   $$
   J = \frac{1}{2}(B a_1 - A b_1), \qquad J_0(B) = \frac{1}{2} B a_1(S),
   $$
   and
   $$
   J = J_{\mathrm{lin}}(A, B) - \frac{\ell B}{2((\ell + A)^2 + B^2)} r_{1,c} + \frac{B^2 + A(\ell + A)}{2((\ell + A)^2 + B^2)} r_{1,s},
   $$
   where $J_{\mathrm{lin}}(A, B) := \frac{\ell B}{4((\ell + A)^2 + B^2)}$. Moreover, $\alpha_c := \frac{\ell B}{(\ell+A)^2+B^2}$ and $\alpha_s := \frac{B^2 + A(\ell+A)}{(\ell+A)^2+B^2}$ satisfy the exact identity
   $$
   \alpha_c^2 + \alpha_s^2 = 1 - \frac{\ell(\ell + 2A)}{(\ell + A)^2 + B^2} < 1.
   $$

2. **(Universal admittance bounds.)** For every integer $k \ge 1$:
   $$
   A \le A_k \le k^2 A, \qquad \frac{B}{k} \le B_k \le kB, \qquad |\widehat{\Delta L}(k)| \le k^2 A \quad (\text{with } \widehat{\Delta L}(1) = A).
   $$
   For every integer $k \ge 2$:
   $$
   A_k + B_k > 2B, \qquad |Y(ik)|^2 > \max(A^2, 2B^2) \ge \frac{2}{3}(A^2 + B^2), \qquad |Y(ik) + \ell|^2 > \ell^2 + 2B^2.
   $$

3. **($T$-accretivity and universal energy-dissipation inequality.)** $\langle L T, T^4 \rangle \ge 0$, and hence
   $$
   \|L T\|_{L^2}^2 + \|T^4 - S_0^4\|_{L^2}^2 \le \|\tilde q\|_{L^2}^2 = \frac{1}{4} - \frac{1}{\pi^2},
   $$
   which implies $\|\tilde T\|_{L^2} \le \frac{\|\tilde q\|_{L^2}}{\max(A, B)}$ and $|J| \le \frac{2\sqrt{2}\,\|\tilde q\|_{L^2}}{A} < \frac{11}{10 A}$.

4. **(Exact Parseval bound for $\Delta L (L_0 + \ell)^{-1} q^{(\ge 2)}$.)**
   $$
   \sum_{n=1}^{\infty} \frac{n^2}{(4n^2 - 1)^2} = \frac{\pi^2}{64}, \qquad \|\Delta L (L_0 + \ell)^{-1} q^{(\ge 2)}\|_{L^2} \le \frac{A}{2\sqrt{2}\,B}.
   $$

### Proof of Theorem 1

**Part 1.** Since $q(t)$ is even, $\langle q, \sin t \rangle = 0$. Testing $T^4 = q - LT$ against $\sin t$ gives $J = -\langle LT, \sin t \rangle$. On the first harmonic $a_1\cos t + b_1\sin t$, the operator $L$ acts as $A(a_1\cos t + b_1\sin t) + B(-a_1\sin t + b_1\cos t)$, so $-\langle LT, \sin t \rangle = \frac{1}{2}(B a_1 - A b_1)$. For $S$, $A = 0$ gives $J_0(B) = \frac{1}{2} B a_1(S)$.

Testing $(L + \ell)u = \tilde q - R(u)$ against $\cos t$ and $\sin t$ yields the $2 \times 2$ system
$$
(\ell + A) a_1 + B b_1 = \frac{1}{2} - r_{1,c}, \qquad -B a_1 + (\ell + A) b_1 = -r_{1,s}.
$$
From the second equation $B a_1 = (\ell + A) b_1 + r_{1,s}$, so $J = \frac{1}{2}(B a_1 - A b_1) = \frac{1}{2}(\ell b_1 + r_{1,s})$. Solving for $b_1$ gives
$$
b_1 = \frac{B(\tfrac{1}{2} - r_{1,c}) - (\ell + A) r_{1,s}}{(\ell + A)^2 + B^2},
$$
and substituting into $J = \frac{1}{2}(\ell b_1 + r_{1,s})$ yields the stated identity. For $\alpha_c^2 + \alpha_s^2$, expand with $D := (\ell + A)^2 + B^2$:
$$
D^2 - (\ell B)^2 - (B^2 + A(\ell + A))^2 = (\ell + A)^2(\ell^2 + 2\ell A) + B^2(\ell^2 + 2\ell A) = \ell(\ell + 2A) D > 0,
$$
proving $\alpha_c^2 + \alpha_s^2 = 1 - \ell(\ell + 2A)/D < 1$.

**Part 2.** For each store $j$, set $w_j := g_j/(1 + r_j^2) > 0$, so $A = \sum_j w_j$ and $B = c + \sum_j w_j r_j$. For every $k \ge 1$ and $r > 0$, $1 \le \frac{k^2(1+r^2)}{r^2+k^2} \le k^2$ and $\frac{1}{k^2} \le \frac{1+r^2}{r^2+k^2} \le 1$, giving $A \le A_k \le k^2 A$ and $B/k \le B_k \le kB$. Next,
$$
\frac{\widehat{\Delta L}(k)}{ik} = \frac{B_k}{k} - B - i\frac{A_k}{k} = -\sum_{j=1}^m w_j \frac{r_j(k^2 - 1) + ik(1 + r_j^2)}{r_j^2 + k^2}.
$$
Using the exact algebraic factorization
$$
r(k^2 - 1) + ik(1 + r^2) = (kr + i)(k + ir),
$$
each summand has modulus $\frac{\sqrt{k^2 r_j^2 + 1}\,\sqrt{r_j^2 + k^2}}{r_j^2 + k^2} = \sqrt{\frac{k^2 r_j^2 + 1}{r_j^2 + k^2}} \le k$ (since $k^2 r_j^2 + 1 \le k^2(r_j^2 + k^2)$ for $k \ge 1$). By the triangle inequality, $|\widehat{\Delta L}(k)| \le k^2 \sum_j w_j = k^2 A$, with exact equality $\widehat{\Delta L}(1) = A$ at $k = 1$.

For $k \ge 2$ and $r > 0$, the exact sum-of-squares identity
$$
(k^2 + kr)(1 + r^2) - 2r(r^2 + k^2) = k^2(1 - r)^2 + kr + (k - 2)r^3 > 0
$$
implies $\frac{k^2 + kr_j}{r_j^2 + k^2} > \frac{2r_j}{1 + r_j^2}$. Summing against $g_j > 0$ and adding $ck \ge 2c$ yields $A_k + B_k > 2B$. By Cauchy-Schwarz, $|Y(ik)|^2 = A_k^2 + B_k^2 \ge \frac{1}{2}(A_k + B_k)^2 > 2B^2$. Together with $|Y(ik)|^2 \ge A_k^2 \ge A^2$, we obtain $|Y(ik)|^2 > \max(A^2, 2B^2) \ge \frac{2}{3}(A^2 + B^2)$. Finally, since $A_k > 0$ and $\ell > 0$, $|Y(ik) + \ell|^2 = (A_k + \ell)^2 + B_k^2 > \ell^2 + A_k^2 + B_k^2 > \ell^2 + 2B^2$.

**Part 3.** By periodicity, $\int_0^{2\pi} T' T^4\,dt = \frac{1}{5}\int_0^{2\pi} (T^5)'\,dt = 0$, and for each store $j$, using $T - U_j = U_j'/r_j$,
$$
\int_0^{2\pi} (T - U_j) T^4\,dt = \int_0^{2\pi} (T - U_j)(T^4 - U_j^4)\,dt + \frac{1}{r_j}\int_0^{2\pi} U_j' U_j^4\,dt = \int_0^{2\pi} (T - U_j)(T^4 - U_j^4)\,dt \ge 0,
$$
by monotonicity of $x \mapsto x^4$. Hence $\langle LT, T^4 \rangle \ge 0$. Since $\langle LT, S_0^4 \rangle = 0$, expanding $\|LT + (T^4 - S_0^4)\|_{L^2}^2 = \|\tilde q\|_{L^2}^2$ yields
$$
\|LT\|_{L^2}^2 + \|T^4 - S_0^4\|_{L^2}^2 = \|\tilde q\|_{L^2}^2 - 2\langle LT, T^4 \rangle \le \|\tilde q\|_{L^2}^2 = \frac{1}{4} - \frac{1}{\pi^2}.
$$
Since $|Y(ik)| \ge \max(A, B)$ for all $k \ge 1$, Parseval gives $\|\tilde T\|_{L^2} \le \|LT\|_{L^2}/\max(A, B) \le \|\tilde q\|_{L^2}/\max(A, B)$. Because $0 < T, \bar T < 1$, $|T^4 - \bar T^4| = |\tilde T|(T^3 + T^2\bar T + T\bar T^2 + \bar T^3) \le 4|\tilde T|$, and hence
$$
|J| = |\langle T^4 - \bar T^4, \sin t \rangle| \le 4\|\tilde T\|_{L^2}\|\sin t\|_{L^2} = 2\sqrt{2}\,\|\tilde T\|_{L^2} \le \frac{2\sqrt{2}\,\|\tilde q\|_{L^2}}{A} < \frac{11}{10 A}.
$$

**Part 4.** By exact partial fractions, for every $n \ge 1$,
$$
\frac{16 n^2}{(4n^2 - 1)^2} = \left(\frac{1}{2n - 1} + \frac{1}{2n + 1}\right)^2 = \frac{1}{(2n-1)^2} + \frac{1}{(2n+1)^2} + \frac{1}{2n-1} - \frac{1}{2n+1}.
$$
Summing over $n \ge 1$ using $\sum_{n=1}^{\infty} (2n-1)^{-2} = \pi^2/8$ and telescoping $\sum_{n=1}^{\infty}((2n-1)^{-1} - (2n+1)^{-1}) = 1$ gives $\sum_{n=1}^{\infty} \frac{16 n^2}{(4n^2 - 1)^2} = \frac{\pi^2}{4}$, so $\sum_{n=1}^{\infty} \frac{n^2}{(4n^2 - 1)^2} = \frac{\pi^2}{64}$. Using $|\widehat{\Delta L}(2n)| \le (2n)^2 A$ and $|Y_0(i\cdot 2n) + \ell| > 2nB$,
$$
\|\Delta L (L_0 + \ell)^{-1} q^{(\ge 2)}\|_{L^2}^2 \le \sum_{n=1}^{\infty} \frac{1}{2}\left(\frac{2}{\pi(4n^2 - 1)}\right)^2 \frac{(2n)^4 A^2}{(2nB)^2} = \frac{8 A^2}{\pi^2 B^2}\sum_{n=1}^{\infty} \frac{n^2}{(4n^2 - 1)^2} = \frac{A^2}{8 B^2}.
$$
Taking square roots completes the proof. $\square$

---

## 3. Theorem 2: Universal Inverse-Positivity $L^{\infty}$ Enclosure

**Theorem 2.** *For every $B > 0$ such that*
$$
M_{\mathrm{lin}}(B) := \frac{1/2}{\sqrt{\ell^2 + B^2}} + \frac{1/\pi}{\sqrt{\ell^2 + 2B^2}} < \frac{S_0}{4}
$$
*(which holds for all $B \ge 4$), every finite buried-store network with $\operatorname{Im} Y(i) = B$ and $A \ge 0$ satisfies*
$$
\|T - S_0\|_{L^\infty} \le U_{\infty}(B) := M_{\mathrm{lin}}(B) + h(-M_{\mathrm{lin}}(B)),
$$
*where $h(z) := S_0 + z - (S_0^4 + 4 S_0^3 z)^{1/4}$ for $z > -S_0/4$. For the single-store solution $S$ ($A = 0$), the sharper bound holds with $M_{\mathrm{lin},0}(B) := \frac{1/2}{\sqrt{\ell^2 + B^2}} + \frac{1/\pi}{\sqrt{\ell^2 + 4B^2}}$.*

### Proof of Theorem 2

Decompose $u = u_{\mathrm{lin}} - u_{\mathrm{nl}}$, where $(L + \ell)u_{\mathrm{lin}} = \tilde q$ and $(L + \ell)u_{\mathrm{nl}} = R(u)$. Since $\sum_{n=1}^{\infty} \frac{2}{\pi(4n^2-1)} = \frac{1}{\pi}$ (telescoping) and $|Y(ik) + \ell| > \sqrt{\ell^2 + 2B^2}$ for $k \ge 2$ (Theorem 1.2), the $\ell^1$ Fourier bound gives
$$
\|u_{\mathrm{lin}}\|_{L^\infty} \le \frac{1/2}{\sqrt{(\ell+A)^2 + B^2}} + \sum_{n=1}^{\infty} \frac{2/(\pi(4n^2-1))}{|Y(i\cdot 2n) + \ell|} \le M_{\mathrm{lin}}(B).
$$
(For $S$, $|Y_0(i\cdot 2n) + \ell| \ge \sqrt{\ell^2 + 4B^2}$, giving $M_{\mathrm{lin},0}(B)$.)

Next, let $V_j$ satisfy $V_j' = r_j(u_{\mathrm{nl}} - V_j)$, so $c u_{\mathrm{nl}}' + \sum_j g_j(u_{\mathrm{nl}} - V_j) + \ell u_{\mathrm{nl}} = R(u) \ge 0$. At any minimum of $V_j$, $V_j' = 0$ implies $V_j = u_{\mathrm{nl}} \ge \min u_{\mathrm{nl}}$, so $\min V_j \ge \min u_{\mathrm{nl}}$; similarly $\max V_j \le \max u_{\mathrm{nl}}$. At a minimum $t_-$ of $u_{\mathrm{nl}}$, $u_{\mathrm{nl}}'(t_-) = 0$ and $u_{\mathrm{nl}}(t_-) - V_j(t_-) \le 0$, so $\ell u_{\mathrm{nl}}(t_-) \ge R(u(t_-)) \ge 0$, proving $u_{\mathrm{nl}}(t) \ge 0$ everywhere.

At a maximum $t_*$ of $u_{\mathrm{nl}}$, $u_{\mathrm{nl}}'(t_*) = 0$ and $u_{\mathrm{nl}}(t_*) - V_j(t_*) \ge 0$, so $\ell u_{\mathrm{nl}}(t_*) \le R(u(t_*))$. Substituting $u(t_*) = u_{\mathrm{lin}}(t_*) - u_{\mathrm{nl}}(t_*)$ and $R(z) = (S_0 + z)^4 - S_0^4 - \ell z$, the $\ell u_{\mathrm{nl}}(t_*)$ terms cancel identically, yielding
$$
T(t_*)^4 = \big(S_0 + u_{\mathrm{lin}}(t_*) - u_{\mathrm{nl}}(t_*)\big)^4 \ge S_0^4 + \ell u_{\mathrm{lin}}(t_*).
$$
Since $M_{\mathrm{lin}}(B) < S_0/4$, we have $S_0^4 + \ell u_{\mathrm{lin}}(t_*) > 0$; taking fourth roots (as $T(t_*) > 0$) gives
$$
u_{\mathrm{nl}}(t_*) \le S_0 + u_{\mathrm{lin}}(t_*) - \big(S_0^4 + 4 S_0^3 u_{\mathrm{lin}}(t_*)\big)^{1/4} = h(u_{\mathrm{lin}}(t_*)).
$$
For $z \in (-S_0/4, \infty)$, $h(0) = h'(0) = 0$, $h''(z) = 3 S_0^2 (1 + 4z/S_0)^{-7/4} > 0$, and $h'''(z) < 0$. Hence $(h(-z) - h(z))' = \int_0^z (h''(-s) - h''(s))\,ds > 0$ on $(0, S_0/4)$, so $\max_{|z| \le M} h(z) = h(-M)$. Therefore $0 \le u_{\mathrm{nl}}(t) \le h(-M_{\mathrm{lin}}(B))$ for all $t$, giving $-M_{\mathrm{lin}}(B) - h(-M_{\mathrm{lin}}(B)) \le u(t) \le M_{\mathrm{lin}}(B)$ and $\|u\|_{L^\infty} \le U_\infty(B)$. At $B = 4$, `verify_certificate.py` certifies $M_{\mathrm{lin}}(4) \le 0.16899374 < 0.18778138 \le S_0/4$ and $U_\infty(4) \le 0.32868312$; since $M_{\mathrm{lin}}(B)$ is strictly decreasing in $B$, the hypothesis holds for all $B \ge 4$. $\square$

---

## 4. Theorem 3: Unconditional High-Inertia Exclusion ($B \ge 10$, All $A > 0$)

**Theorem 3.** *For every $B \ge 10$, every $m \ge 1$, and every finite buried-store network $(c, \{g_j, r_j\}_{j=1}^m)$ with $Y(i) = A + iB$ ($A > 0$), the diurnal recoil strictly decreases:*
$$
J < J_0(B).
$$

### Proof of Theorem 3

By Theorem 1.1, writing $\Delta_{\mathrm{lin}}(A, B) := J_{\mathrm{lin}}(0, B) - J_{\mathrm{lin}}(A, B) = \frac{\ell B A(2\ell + A)}{4(\ell^2 + B^2)((\ell + A)^2 + B^2)}$, we have the exact decomposition
$$
J_0(B) - J = \Delta_{\mathrm{lin}}(A, B)(1 - 2 r_{1,c}^{(0)}) + \frac{1}{2}\Big(\alpha_c(r_{1,c} - r_{1,c}^{(0)}) - \alpha_s(r_{1,s} - r_{1,s}^{(0)})\Big) + \frac{\ell A(B^2 - \ell(\ell + A))}{2(\ell^2 + B^2)((\ell + A)^2 + B^2)} r_{1,s}^{(0)}.
$$

**Step 1 (Quadratic first-harmonic orthogonality and $L^2$ bounds).**
For any phase $\phi \in \mathbb{R}$, $\langle (u^{(1)})^2, \cos(t + \phi) \rangle = 0$ identically, because $(u^{(1)})^2$ contains only harmonics $k = 0$ and $k = 2$. Moreover, for any first harmonic $f(t) = a\cos t + b\sin t$, $\|f\|_{L^2}^2 = (a^2+b^2)/2$ and $\|f\cos(\cdot + \phi)\|_{L^2} \le \frac{\sqrt{3}}{2}\|f\|_{L^2}$.

Using Theorem 1.3 and $|T^4 - S_0^4| \ge \mu_{\min} |u|$ where $\mu_{\min} := 4(S_0 - U_\infty)^3 > 0$,
$$
(B^2 + \mu_{\min}^2)\|\tilde u\|_{L^2}^2 \le \|Lu\|_{L^2}^2 + \|T^4 - S_0^4\|_{L^2}^2 \le \|\tilde q\|_{L^2}^2 \implies \|\tilde u\|_{L^2} \le \frac{\|\tilde q\|_{L^2}}{\sqrt{B^2 + \mu_{\min}^2}} =: u_t.
$$
With $C_R := 6S_0^2 + 4S_0 U_\infty + U_\infty^2$, we have $0 \le R(u) \le C_R u^2$, so $|\bar u| = \overline{R(u)}/\ell \le (C_R/\ell)(u_t^2 + \bar u^2)$. Whenever the explicit upper-root exclusion $U_\infty < \ell/(2C_R)$ and discriminant positivity $1 - 4(C_R/\ell)^2 u_t^2 > 0$ hold (both verified in `verify_certificate.py`), $|\bar u| \le U_\infty < \ell/(2C_R)$ rules out the larger root of the quadratic, yielding
$$
|\bar u| \le \frac{2(C_R/\ell) u_t^2}{1 + \sqrt{1 - 4(C_R/\ell)^2 u_t^2}} =: u_{\mathrm{bar}}, \qquad \|u\|_{L^2} \le \sqrt{u_t^2 + u_{\mathrm{bar}}^2}, \qquad \|R(u)\|_{L^2} \le C_R U_\infty \|u\|_{L^2}.
$$
From $(L + \ell)u = \tilde q - R(u)$ and Theorem 1.2,
$$
\|u^{(1)}\|_{L^2} \le \frac{\tfrac{1}{2\sqrt{2}} + \|R(u)\|_{L^2}}{\sqrt{\ell^2 + B^2}}, \qquad \|u^{(\ge 2)}\|_{L^2} \le \frac{\|q^{(\ge 2)}\|_{L^2} + \|R(u)\|_{L^2}}{\sqrt{\ell^2 + 2B^2}}, \qquad \|u^{(\ne 1)}\|_{L^2} \le \sqrt{u_{\mathrm{bar}}^2 + \|u^{(\ge 2)}\|_{L^2}^2}.
$$
(For $u_0$, the $k \ge 2$ denominator improves to $\sqrt{\ell^2 + 4B^2}$.) Combining with first-harmonic orthogonality and $|\cos(t + \phi)| \le 1$, for every $\phi \in \mathbb{R}$,
$$
|\langle R(u), \cos(t + \phi) \rangle| \le 6 S_0^2\Big(\sqrt{3}\,\|u^{(1)}\|_{L^2}\|u^{(\ne 1)}\|_{L^2} + \|u^{(\ne 1)}\|_{L^2}^2\Big) + (4 S_0 U_\infty + U_\infty^2)\|u\|_{L^2}^2 =: H(u).
$$
In particular, $\tfrac{1}{2}|r_{1,c}^{(0)}|, \tfrac{1}{2}|r_{1,s}^{(0)}| \le H(u_0)$ and $|r_{1,c}^{(0)}| \le 2 H(u_0)$.

**Step 2 (Regime 2: Large loss $A \ge \alpha B$).**
Since $\Delta_{\mathrm{lin}}(A, B)$ is strictly increasing in $A > 0$, $\Delta_{\mathrm{lin}}(A, B) \ge \Delta_{\mathrm{lin}}(\alpha B, B)$. By Theorem 1.1, $\frac{1}{2}|\alpha_c r_{1,c} - \alpha_s r_{1,s}| = \sqrt{\alpha_c^2 + \alpha_s^2}\,|\langle R(u), \cos(t + \phi) \rangle| \le H(u)$, and similarly for $u_0$. Thus $J_0(B) - J \ge \Delta_{\mathrm{lin}}(\alpha B, B) - H(u) - H(u_0) > 0$ whenever $H(u) + H(u_0) < \Delta_{\mathrm{lin}}(\alpha B, B)$.

**Step 3 (Regime 1: Small/moderate loss $0 < A \le \alpha B$).**
Subtracting the equations for $u$ and $u_0$ gives $(L + \ell)w = -\Delta L\,u_0 - (\mu - \ell)w$, where $\mu := T^3 + T^2 S + T S^2 + S^3 \ge \mu_{\min}$ and
$$
\mu - \ell = 6 S_0^2(u + u_0) + 4 S_0(u^2 + u u_0 + u_0^2) + (u + u_0)(u^2 + u_0^2).
$$
Since $\overline{\mu w} = \overline{T^4 - S^4} = 0$, we have $\bar\mu\,\bar w = -\overline{(\mu - \ell)\tilde w}$, whence $|\bar w| \le \gamma \|\tilde w\|_{L^2}$ with $\gamma := \|\mu - \ell\|_{L^2}/\mu_{\min}$, and $\|w\|_{L^2} \le \sqrt{1 + \gamma^2}\,\|\tilde w\|_{L^2}$.

For the driving term $\Delta L\,u_0$: at $k = 1$, $|\widehat{\Delta L}(1)| = A$ gives $\|(\Delta L\,u_0)^{(1)}\|_{L^2} = A\|u_0^{(1)}\|_{L^2}$. For $k \ge 2$, decomposing $u_0 = (L_0 + \ell)^{-1}\tilde q - (L_0 + \ell)^{-1}R(u_0)$ and using Theorem 1.4 together with $|\widehat{\Delta L}(k)|/|Y_0(ik) + \ell| \le k A/B$ yields
$$
\|(\Delta L\,u_0)^{(\ge 2)}\|_{L^2} \le \frac{A}{2\sqrt{2}\,B} + \frac{A}{B}\|(R(u_0))'\|_{L^2},
$$
where $(R(u_0))' = (12 S_0^2 u_0 + 12 S_0 u_0^2 + 4 u_0^3) u_0'$ and $\|u_0'\|_{L^2} = \|L_0 u_0\|_{L^2}/B \le \|\tilde q\|_{L^2}/B$. Applying $(L + \ell)^{-1}$ on $\tilde w$ gives $\|\tilde w\|_{L^2} \le w_{\mathrm{lin}} A + \rho\|\tilde w\|_{L^2}$ with $\rho := \|\mu - \ell\|_{L^\infty}\sqrt{1 + \gamma^2}/\sqrt{\ell^2 + B^2}$. Whenever $\rho < 1$, this yields explicit $O(A/B^2)$ bounds on $\|w^{(1)}\|_{L^2}/A$, $\|w^{(\ge 2)}\|_{L^2}/A$, and $|\bar w|/A$, and hence an explicit $O(A/B^3)$ bound $H_\Delta(B)\cdot A$ on $\frac{1}{2}|\alpha_c(r_{1,c} - r_{1,c}^{(0)}) - \alpha_s(r_{1,s} - r_{1,s}^{(0)})|$ via first-harmonic orthogonality of $(u^{(1)})^2 - (u_0^{(1)})^2$.

On $(0, \alpha B]$, the function $A \mapsto (2\ell + A)/((\ell + A)^2 + B^2)$ is unimodal (increasing then decreasing), so its minimum is attained at an endpoint $A = 0^+$ or $A = \alpha B$. Whenever $\ell(\ell + \alpha B) < B^2$, we have $0 < B^2 - \ell(\ell + A) < B^2$, so the final term in $J_0(B) - J$ is bounded in magnitude by $(\ell A / B^2) H(u_0)$.

**Step 4 (Exact 96-bit dyadic-interval certification on $[10, 15]$ and $[15, +\infty)$).**
- **Bounded cover $[10, 15]$:** Partition $[10, 15]$ into 11 contiguous rational cells $[10, 51/5], [51/5, 52/5], \dots, [71/5, 15]$ with $\alpha = 9/20$. On each cell $[B_{\mathrm{lo}}, B_{\mathrm{hi}}]$, every upper bound is decreasing in $B$ (evaluated at $B_{\mathrm{lo}}$) and every lower bound on $\Delta_{\mathrm{lin}}$ is bounded below using $B_{\mathrm{lo}}$ in the numerator and $B_{\mathrm{hi}}$ in the denominator. `verify_certificate.py` certifies all 11 cells with max Regime-1 ratio $\le 0.980580 < 1$ and max Regime-2 ratio $\le 0.599979 < 1$.
- **Unbounded tail $[15, +\infty)$:** Set $B_0 = 15$ and $\alpha = 3/5$. Because $h(-z)/z^2$ is strictly increasing on $(0, S_0/4)$ (since $h(0) = h'(0) = 0$ and $h'''(-z) > 0$), every rescaled quantity $B^p X(B)$ is uniformly bounded for all $B \ge B_0$ by its explicit constant $\widehat X(B_0)$, while $B^3 \Delta_{\mathrm{lin}}(A, B)/A$ (Regime 1) and $B \Delta_{\mathrm{lin}}(\alpha B, B)$ (Regime 2) are uniformly bounded below for all $B \ge B_0$. `verify_certificate.py` certifies the unbounded tail with Regime-1 ratio $\le 0.975121 < 1$ and Regime-2 ratio $\le 0.574265 < 1$.

Combining the 11 bounded cells and the unbounded tail proves $J < J_0(B)$ for all $B \ge 10$ and all $A > 0$. $\square$

---

## 5. Theorem 4: Universal All-$B$ Lower Bound on $J_0(B)$ and Large-Loss Exclusion

**Theorem 4.** *For every $B > 0$, define*
$$
\nu_{\min}(B) := \frac{4 B}{\pi^{3/4} B + 6\pi}, \qquad
J_{0,\mathrm{lb}}(B) := \frac{B}{16\left(1 + \dfrac{B}{2\sqrt{\nu_{\min}(B)}}\right)^2} > 0.
$$
*Then:*
1. *$J_0(B) \ge J_{0,\mathrm{lb}}(B)$ for every $B > 0$ (matching the exact $O(B)$ scaling as $B \to 0^+$ and the exact leading asymptotic constant $\frac{\ell}{4B}$ as $B \to \infty$).* 
2. *For every $B > 0$ and every finite buried-store network with $\operatorname{Im} Y(i) = B$ and*
   $$
   A > A_{\max}(B) := \frac{2\sqrt{2}\,\|\tilde q\|_{L^2}}{J_{0,\mathrm{lb}}(B)} = \frac{32\sqrt{2}\,\|\tilde q\|_{L^2}}{B}\left(1 + \frac{B}{2\sqrt{\nu_{\min}(B)}}\right)^2,
   $$
   *we have $J < J_0(B)$.*

### Proof of Theorem 4

Since $\overline{S^4} = \frac{1}{\pi} = S_0^4$, there exists $t_0 \in [0, 2\pi]$ with $S(t_0) \ge S_0 = \pi^{-1/4}$. From $B S' = q - S^4 \ge -S^4$ and $S > 0$, we have $\frac{d}{dt}(S^{-3}) = -3 S^{-4} S' \le \frac{3}{B}$ everywhere. Integrating forward by at most $2\pi$ (by $2\pi$-periodicity) gives
$$
S(t)^{-3} \le S(t_0)^{-3} + \frac{6\pi}{B} \le \pi^{3/4} + \frac{6\pi}{B} \implies S(t)^3 \ge \frac{B}{\pi^{3/4} B + 6\pi} \qquad (\forall t \in \mathbb{R}).
$$
Now set $D(t) := S(t) - S(t + \pi)$. Observe the exact half-period identity
$$
q(t) - q(t + \pi) = \max(0, \cos t) - \max(0, -\cos t) = \cos t \qquad (\forall t \in \mathbb{R}).
$$
Subtracting the single-store ODE at $t + \pi$ from that at $t$ yields
$$
B D'(t) + \nu(t) D(t) = \cos t, \qquad \nu(t) := S(t)^3 + S(t)^2 S(t+\pi) + S(t) S(t+\pi)^2 + S(t+\pi)^3.
$$
Since $0 < S(t) < 1$ and $S(t)^3 \ge \frac{B}{\pi^{3/4}B + 6\pi}$, we have $\nu_{\min}(B) \le \nu(t) < 4$ for all $t$.

Multiplying $B D' + \nu D = \cos t$ by $D$ and averaging over $[0, 2\pi]$ gives $\langle \nu D, D \rangle = \langle D, \cos t \rangle = a_1(S)$ (using $\langle D', D \rangle = 0$ and $\cos(t+\pi) = -\cos t$), hence $\|D\|_{L^2} \le \sqrt{a_1(S)/\nu_{\min}(B)}$. Next, multiplying $B D' + \nu D = \cos t$ by $\cos t$ and averaging gives
$$
\frac{1}{2} = \langle B D', \cos t \rangle + \langle \nu D, \cos t \rangle = B \langle D, \sin t \rangle + \langle \nu D, \cos t \rangle.
$$
By Cauchy-Schwarz:
- $|B \langle D, \sin t \rangle| \le \frac{B}{\sqrt{2}}\|D\|_{L^2} \le \frac{B}{\sqrt{2\,\nu_{\min}(B)}}\sqrt{a_1(S)}$,
- $|\langle \nu D, \cos t \rangle| \le \sqrt{\langle \nu D, D \rangle}\,\sqrt{\langle \nu \cos t, \cos t \rangle} \le \sqrt{a_1(S)}\,\sqrt{4 \cdot \tfrac{1}{2}} = \sqrt{2\,a_1(S)}$.

Therefore $\frac{1}{2} \le \left(\sqrt{2} + \frac{B}{\sqrt{2\,\nu_{\min}(B)}}\right)\sqrt{a_1(S)}$, which rearranges to
$$
J_0(B) = \frac{1}{2} B a_1(S) \ge \frac{B}{8\left(\sqrt{2} + \dfrac{B}{\sqrt{2\,\nu_{\min}(B)}}\right)^2} = \frac{B}{16\left(1 + \dfrac{B}{2\sqrt{\nu_{\min}(B)}}\right)^2} = J_{0,\mathrm{lb}}(B).
$$
Finally, by Theorem 1.3, $|J| \le \frac{2\sqrt{2}\,\|\tilde q\|_{L^2}}{A}$, so $A > A_{\max}(B)$ immediately implies $J \le |J| < J_{0,\mathrm{lb}}(B) \le J_0(B)$. $\square$

---

## 6. Theorem-to-Check Mapping (`verify_certificate.py`)

| Theorem / Component | Function in `verify_certificate.py` | Checks |
|---|---|---:|
| Theorem 1 (constants, factorizations, $\alpha_c^2+\alpha_s^2 < 1$, partial fractions) | `verify_theorem1` | 131 |
| Theorem 2 ($M_{\mathrm{lin}}(4) < S_0/4$, $U_\infty(4) < 7/20$, $U_\infty(10) < 86/1000$) | `verify_theorem2` | 3 |
| Theorem 3 (11 bounded cells on $[10, 15]$ + 1 unbounded tail cell on $[15, +\infty)$) | `verify_theorem3` | 37 |
| Theorem 4 ($2\sqrt{2}\|\tilde q\|_{L^2} < 11/10$ and 7 sample $(B, J_{0,\mathrm{lb}}, A_{\max})$ evaluations) | `verify_theorem4` | 8 |
| Adversarial negative controls (NC1-NC8) | `verify_negative_controls` | 8 |
| **Total** | **`python3 -I -B verify_certificate.py`** | **179 exact + 8 negative** |
