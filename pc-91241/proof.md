# Cluster-Bridging Inverse-Square Lower Bounds, Hyperbolic Geometry, and Two-Scale Obstructions for Broadband Polarization Conversion (PC-91241)

**Author:** Haoyu Sun (SpaceX; GitHub: DavetheSlayer)  
**Problem:** Physics Commons PC-91241 (#11064) — *Does plate count force an inverse-square loss in broadband polarization conversion?*  
**Status:** Partial progress (five theorems with written proofs, and exact arithmetic certificates for selected identities, constants and witnesses; the fully unrestricted question remains open).

---

## 1. Problem Setup and Scope

We follow the exact model and notation of PC-91241 (Zhang and Cui, 2026). In a circular polarization basis, an ideal lossless linear retarder of thickness $t > 0$ (in half-retardance units at $\omega = 1$) and real optic-axis angle $\theta \in \mathbb{R} / \pi\mathbb{Z}$ has Jones matrix
$$
J_{\theta,t}(\omega) = \cos(t\omega) I + i \sin(t\omega) \sigma_\theta,
\qquad
\sigma_\theta = \begin{pmatrix} 0 & e^{2i\theta} \\ e^{-2i\theta} & 0 \end{pmatrix}.
$$
For a stack $U(\omega) = J_{\theta_m, t_m}(\omega) \cdots J_{\theta_1, t_1}(\omega)$, define the diagonal entry $f(\omega) = U_{11}(\omega)$, total thickness $U_0 = \sum_{j=1}^m t_j$, and worst-case leakage amplitude on $[a, b] = [1/2, 3/2]$:
$$
E = \max_{1/2 \le \omega \le 3/2} |f(\omega)|.
$$
For $R, T > 0$, admissible stacks satisfy $U_0 \le T$ and $m \le RT$ (allowing the empty stack), with
$$
\Gamma(R) = \limsup_{T \to \infty} \sup_{\text{allowed}} \frac{-\log E}{T},
\qquad
\Gamma_\infty = \sup_{R > 0} \Gamma(R).
$$

Zhang and Cui established:
1. $\Gamma_\infty = \alpha \approx 0.62848104245207$ via a slit-domain harmonic barrier $u(z) = \operatorname{Im}\Phi(z)$.
2. On a uniform thickness grid of step $h = 1/R$, the exact limiting rate is $\alpha_h = \alpha - \frac{\alpha\kappa}{3 R^2} + O(R^{-4})$ with $\frac{\alpha\kappa}{3} \approx 0.10022805$.
3. Under **two** additional geometric restrictions — every plate has $t_j \ge \eta / R$ **and** every adjacent pair has $|\cos(\theta_{j+1} - \theta_j)| \ge \mu$ — an inverse-square lower bound $\alpha - \Gamma_{\eta,\mu}(R) \ge c_{\eta,\mu}/R^2$ holds (with non-explicit constants).

They explicitly highlighted two open obstructions preventing removal of those restrictions:
- **Thin intervening plates:** a thin plate or short group of thin plates between two thick plates removes their adjacency in the pairwise dissipation count.
- **Nearly canceling orientations:** adjacent plates with $|\cos(\theta_{j+1} - \theta_j)| \ll 1$ invalidate the expanding-component induction.

### Summary of What We Prove vs. What Remains Open

We give written proofs of the following five theorems and certify selected identities, constants and witnesses (using pure Python stdlib `int`/`Fraction` exact rational arithmetic, zero floats, zero external dependencies):

- **Theorem 1 (Pure-rational constant enclosures):** Independent, dependency-free rational enclosures of $c^2$, $\alpha$, $\kappa$, and $\frac{\alpha\kappa}{3}$ to 10–14 digits without `python-flint`.
- **Theorem 2 (Exact $SL(2,\mathbb{R})$ / hyperbolic-geometry equivalence):** For every stack and every $y > 0$, $U(iy)$ is unitarily equivalent to a real $SL(2,\mathbb{R})$ product $\mathcal{M}(y)$, and $2(y U_0 - \log\|U(iy)\|_2)$ equals the exact hyperbolic triangle-inequality deficit of an $m$-segment polygonal path in $\mathbb{H}^2$.
- **Theorem 3 (Exact 3-plate two-scale obstruction families):** Closed-form 3-plate examples in which the pointwise two-scale comparison $\Delta(iY) \ge c\,\Delta(iy)$ fails. The symmetric thin-plate bridge does so when $Y/y$ grows faster than $e^{2Ly}$ and $Ly\to\infty$, but satisfies the comparison at every fixed ratio. A separate thin-plate cancellation family fails at the fixed ratio $Y=2y$, as does a near-orthogonal family of thick plates. These examples are not a sharp classification.
- **Theorem 4 (Main Result — Cluster-Bridging Inverse-Square Lower Bound):** Directly resolves the thin-intervening-plate obstruction for arbitrary contiguous thin-plate clusters of total thickness $\tau_p \le \beta_{\eta,\mu}/R$, with **no** lower bound on individual thin-plate thicknesses, **no** cap on the number of thin plates per cluster, **no** angle restriction on any thin plate, and **no** $o(1/R^2)$ cap on total thin thickness — with explicit computable constants.
- **Theorem 5 (Exact finite-budget unequal-thickness improvement):** At $m = 3, T = 3$ ($R = 1$), an exact Pythagorean unequal-thickness stack $t = (3/4, 3/2, 3/4)$ achieves $E < 0.366$ on the entire continuous band $[1/2, 3/2]$, strictly beating the exact global minimum $E_{\text{equal}}^*(3,3) > 0.4000$ over *all* equal-thickness 3-plate stacks.

**What remains open:** The fully unrestricted question $\liminf_{R\to\infty} R^2(\Gamma_\infty - \Gamma(R)) > 0$ when stacks may contain either (a) contiguous thin-plate clusters of total thickness $\tau_p > \beta_{\eta,\mu}/R$ (composed of many plates thinner than $\eta/R$) or (b) arbitrarily small thick-to-thick overlaps $|\cos(\theta_{j_{p+1}} - \theta_{j_p})| \to 0$.

---

## 2. Theorem 1: Pure-Rational Certified Enclosures of the Universal Constants

**Theorem 1.** *Let $a = 1/2$, $b = 3/2$, $A = a^2 = 1/4$, $B = b^2 = 9/4$, and let $c > b$ be the unique solution of $L(c) = H(c)$, where*
$$
L(c) = \int_0^a \frac{x\sqrt{c^2 - x^2}}{\sqrt{(a^2 - x^2)(b^2 - x^2)}}\,dx,
\qquad
H(c) = \int_b^c \frac{x\sqrt{c^2 - x^2}}{\sqrt{(x^2 - a^2)(x^2 - b^2)}}\,dx.
$$
*Set $\alpha = L(c)$ and $\kappa = (c^2 - a^2 - b^2)/2$. Then in exact rational arithmetic:*
$$
\begin{aligned}
c^2 &\in \left[\frac{34568598686037}{10^{13}},\; \frac{34568598686038}{10^{13}}\right], \\
\alpha &\in \left(\frac{6284810424520}{10^{13}},\; \frac{6284810424522}{10^{13}}\right), \\
\kappa &\in \left(\frac{4784299343018}{10^{13}},\; \frac{4784299343019}{10^{13}}\right], \\
\frac{\alpha\kappa}{3} &\in \left(\frac{1002280479}{10^{10}},\; \frac{1002280480}{10^{10}}\right).
\end{aligned}
$$

*Proof.* Substituting $x^2 = A(1 - t^2)$ in $L$ and $x^2 = B + (C - B)\sin^2 v$ ($C = c^2$) in $H$ gives
$$
L = \frac{\sqrt{C}}{3} \int_0^1 \frac{\sqrt{1 - (A/C)(1-t^2)}}{\sqrt{1 - (A/B)(1-t^2)}}\,dt,
\qquad
H = \frac{C - B}{\sqrt{C - A}} \int_0^{\pi/2} \frac{\cos^2 v}{\sqrt{1 - q\cos^2 v}}\,dv,
\quad q = \frac{C - B}{C - A}.
$$
Expanding $(1 - p_1 u)^{1/2} = \sum_{i\ge 0} a_i u^i$ ($p_1 = A/C$), $(1 - p_2 u)^{-1/2} = \sum_{j\ge 0} b_j u^j$ ($p_2 = A/B = 1/9$), and $(1 - q\cos^2 v)^{-1/2} = \sum_{m\ge 0} c_m \cos^{2m} v$, every coefficient satisfies $|a_i| \le p_1^i \le p_2^i$, $|b_j| \le p_2^j$, and $0 \le c_m \le q^m$. Integrating term-by-term with the exact rational recurrences $I_0 = 1$, $I_m = \frac{2m}{2m+1} I_{m-1}$ for $\int_0^1 (1-t^2)^m dt$ and $J_0 = \frac{\pi}{4}$, $J_m = \frac{2m+1}{2m+2} J_{m-1}$ for $\int_0^{\pi/2} \cos^{2m+2} v\,dv$, truncating at $n = 56$ gives exact tail bounds
$$
\left|\sum_{m > n} d_m I_m\right| \le \frac{(n+2) p_2^{n+1}}{(1 - p_2)^2},
\qquad
0 \le \sum_{m > n} c_m \frac{J_m}{\pi/4} \le \frac{q^{n+1}}{1 - q}.
$$
Using exact rational Newton square-root enclosures and Machin's formula $\frac{\pi}{4} = 4\arctan\frac{1}{5} - \arctan\frac{1}{239}$, `verify_certificate.py` verifies $L(C_{\text{lo}}) > H(C_{\text{lo}})$ and $L(C_{\text{hi}}) < H(C_{\text{hi}})$. Since $H/L$ is strictly increasing on $(B, \infty)$ and $L$ is strictly increasing in $C$, the unique root lies in $(C_{\text{lo}}, C_{\text{hi}})$ and $\alpha \in (L(C_{\text{lo}}), L(C_{\text{hi}}))$, yielding all four enclosures. $\square$

---

## 3. Theorem 2: Exact $SL(2,\mathbb{R})$ / Hyperbolic-Geometry Equivalence

**Theorem 2.** *For every stack $(t_j, \theta_j)_{j=1}^m$ ($t_j > 0$, $\theta_j \in \mathbb{R}$) and every $y > 0$, let $\phi_j = \theta_{j+1} - \theta_j$, $H_{\mathrm{Had}} = \frac{1}{\sqrt{2}}\begin{pmatrix}1 & 1\\ 1 & -1\end{pmatrix}$, and $D = \operatorname{diag}(1, i)$. Then*
$$
U(iy) = e^{i\theta_m \sigma_z} H_{\mathrm{Had}} D \, \mathcal{M}(y) \, D^* H_{\mathrm{Had}} e^{-i\theta_1 \sigma_z},
$$
*where $\mathcal{M}(y) \in SL(2,\mathbb{R})$ is the real unimodular product*
$$
\mathcal{M}(y) = \operatorname{diag}(e^{-t_m y}, e^{t_m y}) \, O(-\phi_{m-1}) \cdots O(-\phi_1) \, \operatorname{diag}(e^{-t_1 y}, e^{t_1 y}),
\qquad
O(\psi) = \begin{pmatrix} \cos\psi & -\sin\psi \\ \sin\psi & \cos\psi \end{pmatrix}.
$$
*Consequently, $\|U(iy)\|_2 = \|\mathcal{M}(y)\|_2$, and the doubled growth deficit*
$$
2\Delta(y) := 2\big(y U_0 - \log\|U(iy)\|_2\big) = \sum_{j=1}^m (2 t_j y) - d_{\mathbb{H}^2}\big(i, \mathcal{M}(y)\cdot i\big)
$$
*equals the exact hyperbolic triangle-inequality deficit in the Poincaré upper half-plane $\mathbb{H}^2$ of the $m$-segment polygonal path with geodesic edge lengths $2 t_j y$ and exterior turning angles $2\phi_j$. In particular, for $m = 2$,*
$$
\cosh\big(2\log\|U(iy)\|_2\big) = \frac{1}{2}\operatorname{tr}\big(\mathcal{M}(y)^T \mathcal{M}(y)\big) = \cosh\big(2(t_1 + t_2)y\big) - 2\sin^2\phi_1 \,\sinh(2 t_1 y)\sinh(2 t_2 y).
$$

*Proof.* Observe that $J_{\theta, t}(iy) = e^{i\theta\sigma_z} J_{0,t}(iy) e^{-i\theta\sigma_z}$ where $J_{0,t}(iy) = \cosh(ty)I - \sinh(ty)\sigma_x = H_{\mathrm{Had}} \operatorname{diag}(e^{-ty}, e^{ty}) H_{\mathrm{Had}}$. Telescoping the adjacent diagonal factors $e^{-i\theta_{j+1}\sigma_z} e^{i\theta_j\sigma_z} = e^{-i\phi_j\sigma_z}$ and conjugating by the unitary $H_{\mathrm{Had}} D$ gives
$$
D^* H_{\mathrm{Had}} e^{-i\phi_j \sigma_z} H_{\mathrm{Had}} D
= D^* \begin{pmatrix} \cos\phi_j & -i\sin\phi_j \\ -i\sin\phi_j & \cos\phi_j \end{pmatrix} D
= \begin{pmatrix} \cos\phi_j & \sin\phi_j \\ -\sin\phi_j & \cos\phi_j \end{pmatrix}
= O(-\phi_j),
$$
while $D$ commutes with $\operatorname{diag}(e^{-t_j y}, e^{t_j y})$. Thus $U(iy)$ and $\mathcal{M}(y) \in SL(2,\mathbb{R})$ are unitarily equivalent, so $\|U(iy)\|_2 = \|\mathcal{M}(y)\|_2$. Writing the SVD $\mathcal{M}(y) = K_1 \operatorname{diag}(\sigma, \sigma^{-1}) K_2$ with $K_1, K_2 \in SO(2)$ (the stabilizer of $i \in \mathbb{H}^2$) and $\sigma = \|\mathcal{M}(y)\|_2$, we obtain $d_{\mathbb{H}^2}(i, \mathcal{M}(y)\cdot i) = d_{\mathbb{H}^2}(i, \sigma^2 i) = 2\log\sigma = 2\log\|U(iy)\|_2$. Since $\operatorname{diag}(e^{-ty}, e^{ty})$ translates $i$ by hyperbolic distance $2ty$ and $O(-\phi)$ rotates the tangent space at $i$ by angle $-2\phi$, the polygonal-path interpretation and the $m = 2$ hyperbolic law of cosines follow immediately. $\square$

---

## 4. Theorem 3: Exact 3-Plate Two-Scale Obstruction Families

**Theorem 3.** *The following 3-plate families give examples in which no constant $c>0$, independent of the stack, satisfies the pointwise comparison $\Delta(iY)\ge c\,\Delta(iy)$. The examples differ in the ratio $Y/y$ and in the angles. They do not classify all stacks for which this comparison holds.*

1. *(Thin-plate bridge with bounded angles.) For $m=3$, thicknesses $(L,\epsilon,L)$ with $L,\epsilon>0$, and relative angles $\phi_1=\phi_2=\pi/4$ (so $|\cos\phi_j|=1/\sqrt2$ everywhere), for every $x>0$,*
   $$
   \mathcal M(x)=\begin{pmatrix}-e^{-2Lx}\sinh(\epsilon x)&\cosh(\epsilon x)\\-\cosh(\epsilon x)&e^{2Lx}\sinh(\epsilon x)\end{pmatrix},
   \qquad
   h(x):=\frac12\operatorname{tr}\big(\mathcal M(x)^T\mathcal M(x)\big)
   =\cosh(4Lx)\sinh^2(\epsilon x)+\cosh^2(\epsilon x).
   $$

   - **(1a) Fixed scales.** *For fixed $L>0$ and fixed $Y>y>0$, as $\epsilon\to0^+$,*
     $$
     \frac{\Delta(iY)}{\Delta(iy)}\longrightarrow\frac{Y}{y}.
     $$
   - **(1b) Any fixed ratio.** *For every fixed real $M>1$, every $L,\epsilon,y>0$,*
     $$
     \Delta(iMy)\ge c_M\,\Delta(iy),
     \qquad
     c_M=\frac{1-e^{-2}}{48\log(4M)}>0.
     $$
     *Thus this bridge family does not defeat the comparison at any fixed ratio $M$, including the ratios $Y=My$ used in the proof of Theorem 4.*
   - **(1c) Growing ratio.** *Along any limit of $L,\epsilon>0$ and $Y>y>0$ satisfying*
     $$
     Ly\to\infty,\qquad \epsilon y\,e^{2Ly}\to0,\qquad \epsilon Y\to\infty,
     $$
     *one has $\Delta(iy)=2Ly+o(1)$ and $\Delta(iY)=\log2+o(1)$, hence $\Delta(iY)/\Delta(iy)\to0$. These conditions require*
     $$
     \frac{Y/y}{e^{2Ly}}=\frac{\epsilon Y}{\epsilon y\,e^{2Ly}}\to\infty.
     $$
     *An explicit choice fixes $y>0$ and, for integers $n\ge4$, sets $Ly=n\log2$, $\epsilon y=2^{-3n}$, and $Y/y=2^{4n}$.*

2. *(Near-orthogonal destructive interference with thick plates.) For $m = 3$, thicknesses $(L, t_2, L)$ with $L > t_2 > 0$ (every plate thick), and relative angles $\phi_1 = \phi_2 = \arctan(e^{t_2 y})$,*
   $$
   \mathcal{M}(y) = \begin{pmatrix} -2 e^{-2Ly}\sinh(t_2 y) & 1 \\ -1 & 0 \end{pmatrix},
   \qquad
   \frac{1}{2}\operatorname{tr}\big(\mathcal{M}(y)^T \mathcal{M}(y)\big) = 1 + 2 e^{-4Ly}\sinh^2(t_2 y).
   $$
   *At $y$, $\Delta(iy) = (2L + t_2)y - O(e^{-2Ly}\sinh(t_2 y))$, whereas at $Y = 2y$ (or any $Y > y$), $\mathcal{M}_{22}(Y) = e^{2LY}\frac{e^{t_2 Y} - e^{2t_2 y - t_2 Y}}{1 + e^{2t_2 y}}$ gives $\Delta(iY) \le \log(1 + e^{2t_2 y}) + o(1) \approx 2 t_2 y$, so $\Delta(iY)/\Delta(iy) \le \frac{2t_2}{2L+t_2} + o(1) \to 0$ as $L/t_2 \to \infty$.*

3. *(Thin middle plate at the fixed ratio $Y=2y$, with angle separation.) Fix $y>0$. For integers $n\ge2$, use the cancellation construction of part (2) with a vanishing middle plate:*
   $$
   E_n=1+2^{-n},\qquad t_{2,n}=\frac{\log E_n}{y},\qquad
   \phi_{1,n}=\phi_{2,n}=\arctan E_n,\qquad L_n=\frac{(n+4)^2\log2}{y}.
   $$
   *Then $t_{2,n}\to0$, $|\cos\phi_{j,n}|>3/5$, and*
   $$
   0\le\frac{\Delta(i2y)}{\Delta(iy)}<\frac{n+4}{(n+4)^2-2}\longrightarrow0.
   $$
   *Thus, if the minimum-thickness condition is removed completely, there is a family with uniform angle separation for which no uniform pointwise comparison holds at $Y=2y$.*

*Proof.* Direct $2\times2$ multiplication in Theorem 2:
- For (1), $O(-\pi/4)\operatorname{diag}(e^{-\epsilon x}, e^{\epsilon x})O(-\pi/4) = \begin{pmatrix}-\sinh(\epsilon x) & \cosh(\epsilon x)\\ -\cosh(\epsilon x) & \sinh(\epsilon x)\end{pmatrix}$; left- and right-multiplying by $\operatorname{diag}(e^{-Lx}, e^{Lx})$ gives $\mathcal{M}(x)$ and its trace.
- For (2), $c = \cos\phi = (1 + e^{2t_2 y})^{-1/2}$ and $s = \sin\phi = e^{t_2 y}(1 + e^{2t_2 y})^{-1/2}$ satisfy $e^{t_2 y} c^2 - e^{-t_2 y} s^2 = 0$, $(e^{-t_2 y} + e^{t_2 y})cs = 1$, and $e^{-t_2 y} c^2 - e^{t_2 y} s^2 = -2\sinh(t_2 y)$, yielding $\mathcal{M}(y)$ and its trace identically. Both identities and quantitative two-scale witnesses are certified in exact `Fraction` arithmetic in `verify_certificate.py`.

It remains to prove the statements in (1a)–(1c) and (3). Write $\sigma(x)=\|\mathcal M(x)\|_2\ge1$.

**Fixed scales (1a).** Fix $L>0$ and $Y>y>0$. For $x\in\{y,Y\}$, $\epsilon x\to0$, so $h(x)\to1$ and $\sigma(x)\to1$ as $\epsilon\to0^+$. Hence $\Delta(ix)=(2L+\epsilon)x-\log\sigma(x)\to2Lx>0$, and the ratio tends to $Y/y$. The previously stated conditions $\epsilon y\ll e^{-2Ly}$ and $\epsilon Y\gg1$ cannot hold simultaneously in this limit.

**Growing ratio (1c).** The assumptions imply $\epsilon y\to0$. Since $\cosh(4Ly)\le e^{4Ly}$ and $\sinh(\epsilon y)=O(\epsilon y)$,
$$
\cosh(4Ly)\sinh^2(\epsilon y)\to0,\qquad h(y)\to1.
$$
Thus $\Delta(iy)=2Ly+o(1)$. At the upper scale, $LY>Ly\to\infty$. The normalized matrix is
$$
e^{-(2L+\epsilon)Y}\mathcal M(Y)=
\begin{pmatrix}
-e^{-4LY}\dfrac{1-e^{-2\epsilon Y}}{2}
& e^{-2LY}\dfrac{1+e^{-2\epsilon Y}}{2}\\[2mm]
-e^{-2LY}\dfrac{1+e^{-2\epsilon Y}}{2}
& \dfrac{1-e^{-2\epsilon Y}}{2}
\end{pmatrix}
\longrightarrow
\begin{pmatrix}0&0\\0&1/2\end{pmatrix}.
$$
By continuity of the operator norm, $e^{-(2L+\epsilon)Y}\sigma(Y)\to1/2$, so $\Delta(iY)\to\log2$. In the explicit sequence, $\epsilon y\,e^{2Ly}=2^{-n}\to0$ and $\epsilon Y=2^n\to\infty$.

**Fixed ratio (1b).** At a scale $x>0$, set
$$
A=2Lx,\quad B=\epsilon x,\quad S=A+B,\quad u=e^{-2A},\quad v=e^{-2B},
$$
so $0<u,v<1$, and write $\sigma=\sigma(x)$ and $\Delta=\Delta(ix)$. Using
$$
\sinh B=e^B\frac{1-v}{2},\qquad \cosh B=e^B\frac{1+v}{2},
$$
we obtain
$$
D:=2e^{-2S}\big(\cosh(2S)-h(x)\big)
=\frac{(1-u)(1+v)Q}{4},
\qquad Q=3+u-v-3uv.
$$
Indeed, $8e^{-2S}(\cosh(2S)-h(x))$ equals
$$
4(1+u^2v^2)-(1+u^2)(1-v)^2-2u(1+v)^2
=(1-u)(1+v)(3+u-v-3uv).
$$
Since $2h=\sigma^2+\sigma^{-2}$,
$$
(e^{2S}-\sigma^2)\left(1-e^{-2S}\sigma^{-2}\right)
=2\big(\cosh(2S)-h(x)\big).
$$
Dividing by $e^{2S}$ yields
$$
(1-e^{-2\Delta})\left(1-e^{-2(S+\log\sigma)}\right)=D.
$$
As $0\le\log\sigma\le S$, the second factor lies between $1-e^{-2S}$ and $1-e^{-4S}$, and
$$
1-e^{-4S}=(1-e^{-2S})(1+e^{-2S})\le2(1-e^{-2S}).
$$
Therefore, with $uv=e^{-2S}$ and $K=D/(1-uv)$,
$$
\frac K2\le1-e^{-2\Delta}\le K.
$$
Using $Q=2(1-uv)+(1+u)(1-v)$,
$$
K=\frac{(1-u)(1+v)}2+\frac{(1-u^2)(1-v^2)}{4(1-uv)}
\ge\frac{1-u}2>0.
$$
In particular $\Delta>0$. Also,
$$
(1-uv)-(1-u)(1-v)=u(1-v)+v(1-u)\ge0,
\qquad 1-uv\ge u(1-v).
$$
If $u\ge1/2$, the second relation gives $(1-u)(1-v)/(1-uv)\le2(1-u)$; if $u\le1/2$, the first gives the same ratio at most $1\le2(1-u)$. Hence the second term of $K$ is at most $2(1-u)$ and the first is at most $1-u$, so
$$
\frac{1-u}2\le K\le3(1-u).
$$

Next let $r(x)=\max(1-v,e^{-A})\in(0,1)$. The normalized matrix entries
$$
\left|e^{-S}\mathcal M_{22}\right|=\frac{1-v}2,
\qquad
\left|e^{-S}\mathcal M_{12}\right|=e^{-A}\frac{1+v}2
$$
give $e^{-\Delta}\ge r(x)/2$. The Frobenius norm gives
$$
e^{-2\Delta}\le
\frac{(1+u^2)(1-v)^2}{4}+\frac{u(1+v)^2}{2}
\le\frac12(1-v)^2+2u
\le2\big((1-v)^2+u\big)
\le4r(x)^2
\le8r(x)^2.
$$
Consequently,
$$
-\log\big(2\sqrt2\,r(x)\big)\le\Delta(ix)\le\log\frac2{r(x)}.
$$

Now fix $M>1$, let $a=2Ly$, $b=\epsilon y$, $Y=My$, and subscript quantities by the scale. At either scale, $1-e^{-2\Delta}\le2\Delta$. When $0<\Delta\le1$, concavity of $z\mapsto1-e^{-z}$ on $[0,2]$ gives $1-e^{-2\Delta}\ge(1-e^{-2})\Delta$. Moreover,
$$
\Delta_Y\ge\frac{K_Y}{4}
\ge\frac{1-e^{-2Ma}}8
\ge\frac{1-e^{-2a}}8.
$$
Set $\delta=(1-e^{-2})/24$.

- Suppose $\Delta_y\le1$. Then
  $$
  \Delta_y\le\frac{K_y}{1-e^{-2}}\le\frac{3(1-e^{-2a})}{1-e^{-2}},
  \qquad \frac{\Delta_Y}{\Delta_y}\ge\delta.
  $$
- Suppose $\Delta_y>1$. Then $3(1-e^{-2a})\ge K_y>1-e^{-2}$, so $\Delta_Y>\delta$. For fixed $M\ge1$, the function $F(b)=M(1-e^{-2b})-(1-e^{-2Mb})$ satisfies $F(0)=0$ and
  $$
  F'(b)=2M\left(e^{-2b}-e^{-2Mb}\right)\ge0\qquad(b\ge0).
  $$
  Together with $e^{-2LMy}\le e^{-2Ly}$, this gives $r(Y)\le M r(y)$. Let $X=\log(1/r(y))>0$ and $C_M=\log(2\sqrt2\,M)>\log2$. Then
  $$
  \Delta_y\le X+\log2,\qquad \Delta_Y\ge X-C_M.
  $$
  If $X\ge2C_M$, then $\Delta_Y\ge X/2$ and $\Delta_y<X+C_M\le3X/2$, whence $\Delta_Y/\Delta_y\ge1/3$. If $X<2C_M$, then $\Delta_y<2C_M+\log2$, whence
  $$
  \frac{\Delta_Y}{\Delta_y}>\frac{\delta}{2C_M+\log2}
  =\frac{1-e^{-2}}{48\log(4M)}=c_M,
  $$
  because $2C_M+\log2=4\log2+2\log M=2\log(4M)$.

Since $2C_M+\log2>1$ and $c_M<\delta<1/48<1/3$, the bound with $c_M$ holds in every case.

**Thin middle plate at fixed ratio (3).** Part (2)'s matrix identities hold for every $L>t_2>0$, independently of whether $t_2$ is small relative to another scale. Here $1<E_n\le5/4$ and $0<t_{2,n}y<1<L_ny$. Thus
$$
\cos^2\phi_{j,n}=\frac1{1+E_n^2}\ge\frac{16}{41}>\frac9{25}.
$$
At the lower scale, the Frobenius norm satisfies
$$
\|\mathcal M(y)\|_F^2
=4e^{-4L_ny}\sinh^2(t_{2,n}y)+2
<4+2<16,
$$
where $2\sinh(t_{2,n}y)<E_n<2$. Hence $\sigma(y)<4$ and, using $\log4<2$,
$$
\Delta(iy)>(2L_n+t_{2,n})y-\log4=2(n+4)^2\log2+t_{2,n}y-\log4>(n+4)^2-2>0.
$$
At $Y=2y$, the formula in (2) gives
$$
e^{-(2L_n+t_{2,n})Y}\mathcal M_{22}(Y)
=\frac{1-E_n^{-2}}{1+E_n^2}
=\frac{E_n^2-1}{E_n^2(1+E_n^2)}=:q_n.
$$
Since $E_n^2-1=2^{-n}(2+2^{-n})>2^{1-n}$ and $E_n^2(1+E_n^2)<4\cdot5=20$,
$$
q_n>\frac1{10\cdot2^n},\qquad
\Delta(i2y)\le\log\frac1{q_n}<\log(10\cdot2^n)<(n+4)\log2<n+4.
$$
Dividing by the lower-scale bound proves (3).

**Scope of Theorem 3.** The two restrictions do not give a sharp classification of pointwise comparisons. For example, fix $y>0$ and take the construction of (2) with $e^{t_2y}=4/3$ and $\phi_1=\phi_2=\arctan(4/3)$. For every $L>t_2$, every plate then has thickness at least the fixed number $t_2>0$, and $|\cos\phi_j|=3/5$. As $L\to\infty$, the same estimates give $\Delta(iy)\to\infty$, while
$$
\Delta(i2y)\le\log\frac{400}{63},
$$
because $q=(16/9-1)/\big((16/9)(1+16/9)\big)=63/400$. This does not conflict with Theorem 4: here $e^{-2t_2y}=9/16$, whereas Step 4 of Theorem 4 requires every thick plate to satisfy $e^{-2t_jy}\le\mu^2/128$. None of these examples implies that the inverse-square loss itself fails when a restriction is removed. Theorem 4, in particular, allows bounded clusters of arbitrarily thin plates. $\square$

---

## 5. Theorem 4 (Main Result): Cluster-Bridging Inverse-Square Lower Bound

We now resolve the thin-intervening-plate obstruction of PC-91241 §15 for arbitrary contiguous thin-plate clusters of bounded total thickness, with **explicit computable constants**.

**Theorem 4 (Cluster-Bridging Inverse-Square Lower Bound).** *Fix $\eta \in (0, 1)$ and $\mu \in (0, 1]$. Set*
$$
K := \left\lceil \frac{\log(128/\mu^2)}{2\eta} \right\rceil,
\qquad
M := \left\lceil \frac{11520}{\mu} \right\rceil,
\qquad
\beta_{\eta,\mu} := \frac{\mu}{40 M K},
\qquad
R_0(\eta,\mu) := \max\!\left(\frac{8}{K},\; \frac{16}{MK}\right),
$$
*and*
$$
c_{\eta,\mu} := \frac{\kappa_{\mathrm{lo}}}{4\big(\frac{1}{8} + \frac{76800 M}{\mu}\big) K^2} > 0,
\qquad \kappa_{\mathrm{lo}} = \frac{4784299343018}{10^{13}}.
$$
*Let $R \ge R_0(\eta,\mu)$. Consider any stack of $m \le RT$ plates with $\sum_{j=1}^m t_j = U_0 \le T$. Call a plate **thick** if $t_j \ge \eta / R$ and **thin** if $t_j < \eta / R$, and let $j_1 < j_2 < \cdots < j_L$ be the indices of the thick plates, partitioning the thin plates into maximal contiguous clusters $C_0, C_1, \dots, C_L$ of total thicknesses $\tau_p = \sum_{r \in C_p} t_r$. Assume:*
1. *(Cluster thickness cap.) Every thin cluster satisfies $\tau_p \le \beta_{\eta,\mu} / R$ ($0 \le p \le L$). There is **no** lower bound on individual $t_r > 0$, **no** cap on $|C_p|$, **no** restriction on any thin-plate angle $\theta_r$, and **no** $o(1/R^2)$ cap on the total thin thickness $T_{\mathrm{thin}} = \sum_{p=0}^L \tau_p$.*
2. *(Thick-to-thick angle separation.) Every consecutive pair of thick plates satisfies $|\cos(\theta_{j_{p+1}} - \theta_{j_p})| \ge \mu$ ($1 \le p \le L - 1$).*

*Then the asymptotic conversion rate over all such stacks satisfies*
$$
\limsup_{T \to \infty} \sup_{\text{admissible}} \frac{-\log E}{T} \le \alpha - \frac{c_{\eta,\mu}}{R^2}.
$$

### Proof of Theorem 4

Write $d = \alpha + T^{-1}\log E \ge 0$, $y = K R \ge 8$, and $Y = M y = M K R \ge 16$. If $L = 0$ (no thick plates), then $U_0 < m (\eta/R) \le \eta T$, so the per-stack barrier bound $-\log E \le \alpha U_0$ gives $d \ge \alpha(1 - \eta)$, which exceeds $c_{\eta,\mu}/R^2$ for all $R \ge R_0$. Assume henceforth $L \ge 1$.

#### Step 1: Explicit two-scale barrier inequalities
For $|z| \ge 4$, put $w = 1/z^2$ ($|w| \le 1/16$). Expanding $\Phi'(z) = (1 - C w)^{1/2}(1 - A w)^{-1/2}(1 - B w)^{-1/2} = 1 - \kappa w + \psi(z)$ and bounding each binomial coefficient in modulus by $1$ yields
$$
|\psi(z)| \le |w|^2 \cdot \frac{\big((1-C/16)(1-A/16)(1-B/16)\big)^{-1} - 1 - (A+B+C)/16}{(1/16)^2} \le \frac{35}{|z|^4}.
$$
Integrating from $\infty$ gives $|(y - u(z)) - \kappa y/|z|^2| \le \frac{35}{3|z|^3}$ for all $|z| \ge 4$ with $y = \operatorname{Im} z \ge 0$. Since $y \ge 8$ and $Y \ge 16$:
- On the imaginary axis: $y - u(iy) \ge \frac{\kappa}{y} - \frac{35}{3 y^3} \ge \frac{\kappa}{2y}$, hence (using $W(iy) \ge 0$)
  $$
  y - \frac{1}{T}\log|f(iy)| \ge \frac{\kappa}{2y} - d.
  \tag{1}
  $$
- On the disk $|z - iY| \le Y/4$ (where $|z| \ge \frac{3}{4}Y$ and $\operatorname{Im} z \le \frac{5}{4}Y$): $\operatorname{Im} z - u(z) \le \frac{20\kappa}{9Y} + \frac{64 \cdot 35}{81 Y^3} \le \frac{3\kappa}{Y}$.
- For the Harnack comparison on $\mathbb{H} \setminus \{|z - iY| \le Y/4\}$: on $|z| = 1/4$, the arc $\arg z \in [\pi/6, 5\pi/6]$ has measure $1/3$ of the circle and $\operatorname{Im} z_0 \ge 1/8$, so some $z_0$ on it satisfies $W(z_0) \le 3d$. Since $|(z_0+iY)/(z_0-iY)|^2 = 1 + 4Yy_0/|z_0-iY|^2 \ge 1 + \frac{1}{3Y}$ for $Y \ge 1$ and $\log(1+u) \ge u/2$ on $[0,1]$, we get $\log|(z_0+iY)/(z_0-iY)| \ge \frac{1}{12Y}$, so $M_W := \min_{|z-iY|=Y/4} W(z) \le (36\log 9) Y d = (72\log 3) Y d < 80 Y d$. At a minimizer $z_* = x_* + i Y_*$,
  $$
  \Delta_T(z_*) := Y_* - \frac{1}{T}\log|f(z_*)| \le \frac{3\kappa}{Y} + 80 Y d.
  \tag{2}
  $$

#### Step 2: Normalized cluster matrices and $2\times 2$ contraction norm lemma
For each plate $(t, \theta)$ and $\operatorname{Im} z > 0$, define the contraction
$$
H_{\theta, t}(z) := e^{i t z} J_{\theta, t}(z) = Q_\theta + e^{2i t z} P_\theta = I - (1 - e^{2i t z}) P_\theta,
$$
where $Q_\theta = u_\theta u_\theta^*$ and $P_\theta = v_\theta v_\theta^*$ are the orthogonal projections onto $u_\theta = \frac{1}{\sqrt{2}}(e^{2i\theta}, -1)^T$ and $v_\theta = \frac{1}{\sqrt{2}}(e^{2i\theta}, 1)^T$. Note $\|H_{\theta,t}(z)\|_2 = 1$ and $H(z) := e^{i U_0 z} U(z) = H_{C_L} H_{j_L} \cdots H_{j_2} H_{C_1} H_{j_1} H_{C_0}$.

**Lemma 4.1 (Exact $2\times 2$ contraction norm lemma).** *Let $H_A = Q_A + \zeta_A P_A$, $H_B = Q_B + \zeta_B P_B$ with $q := \max(|\zeta_A|, |\zeta_B|) \le 1/4$, and let $H$ be any $2\times 2$ contraction ($\|H\|_2 \le 1$). Put $m_{11} = \langle u_B, H u_A \rangle$. Then*
$$
-\log\|H_B H H_A\|_2 \ge \frac{15}{64}\big(1 - |m_{11}|^2\big).
$$
*Proof.* In the orthonormal bases $\{u_A, v_A\} \to \{u_B, v_B\}$, $H$ has matrix $\begin{pmatrix}m_{11} & m_{12}\\ m_{21} & m_{22}\end{pmatrix}$ with $|m_{12}|, |m_{21}| \le b := \sqrt{1 - |m_{11}|^2}$ and $|m_{22}| \le 1$, and $X := H_B H H_A$ has matrix $\begin{pmatrix}m_{11} & \zeta_A m_{12}\\ \zeta_B m_{21} & \zeta_A \zeta_B m_{22}\end{pmatrix}$. For any unit vector $(x, y)^T$ ($x, y \ge 0$, $x^2 + y^2 = 1$), writing $a = |m_{11}|$ and using $2 q b (a + q^2) x y \le \frac{1-q^2}{2} b^2 x^2 + \frac{2 q^2 (1+q^2)^2}{1-q^2} y^2$, we obtain
$$
\|X\|_2^2 \le \max\!\left(1 - \frac{1-q^2}{2} b^2,\; q^2(1+q^2) + \frac{2 q^2 (1+q^2)^2}{1-q^2}\right).
$$
For $q \le 1/4$, the second argument is $< 1/4 < 1/2 \le 1 - \frac{1-q^2}{2} b^2$ and $\frac{1-q^2}{2} \ge \frac{15}{32}$. Taking $-\frac{1}{2}\log(\cdot)$ and using $-\log(1-u) \ge u$ gives the claim. $\square$

#### Step 3: Exact midpoint misalignment identity and upper-scale cluster bound
Fix a cluster $C_p$ between consecutive thick plates $A = j_p$ and $B = j_{p+1}$ with $\tau = \tau_p \le \beta_{\eta,\mu}/R = \frac{\mu}{40 Y}$. Choose the representative $\theta_B \pmod\pi$ so that $\Delta\theta = \theta_B - \theta_A \in (-\pi/2, \pi/2)$, hence $\cos\Delta\theta = c_{AB} \ge \mu$. Let $s_{AB} = |\sin\Delta\theta|$, $\bar\theta = (\theta_A + \theta_B)/2$, and $\psi_r = \theta_r - \bar\theta$ for each $r \in C_p$.

**Lemma 4.2 (Exact midpoint misalignment identity).** *For every angle $\theta_r \in \mathbb{R}$,*
$$
e^{i\Delta\theta} \langle u_B, P_r u_A \rangle = \sin(\theta_r - \theta_A)\sin(\theta_r - \theta_B) = \sin^2\psi_r - \sin^2\!\left(\frac{\Delta\theta}{2}\right).
$$
*Proof.* Direct inner product: $\langle v_r, u_A\rangle = -i e^{i(\theta_A-\theta_r)}\sin(\theta_r-\theta_A)$ and $\langle u_B, v_r\rangle = i e^{i(\theta_r-\theta_B)}\sin(\theta_r-\theta_B)$; the product-to-sum identity $\sin(\psi_r+\Delta\theta/2)\sin(\psi_r-\Delta\theta/2) = \sin^2\psi_r - \sin^2(\Delta\theta/2)$ completes the identity. $\square$

Now evaluate at $z_* = x_* + i Y_*$, where $Y_* \in [\frac{3}{4}Y, \frac{5}{4}Y]$ and $|x_*| \le \frac{1}{4}Y \le \frac{1}{3}Y_*$. Thus $\tau Y_* \le \frac{5}{4}\tau Y \le \delta_0 := \frac{\mu}{32}$. Let $w_r = 1 - e^{2i t_r z_*}$, $\alpha_r = 2 t_r Y_*$, $\beta_r = 2 t_r x_*$ ($|\beta_r| \le \frac{1}{3}\alpha_r$). Then $\operatorname{Re}(w_r) \in [\frac{3}{4}\alpha_r, \frac{11}{10}\alpha_r]$, $|\operatorname{Im}(w_r)| \le \frac{1}{3}\alpha_r$, $|w_r| \le \frac{4}{3}\alpha_r$, and $W := \sum_{r \in C_p} |w_r| \le \frac{8}{3}\delta_0 \le \frac{1}{12}$.

Define the weighted cluster misalignment $S_p(Y_*) := 2 Y_* \sum_{r \in C_p} t_r \sin^2\psi_r$. Expand $H_{C_p}(z_*) = I - \sum_{r \in C_p} w_r P_r + R$. Every term in $R$ begins on the right with $P_{r_1} u_A$ and ends on the left with $\langle u_B, P_{r_n}$, and $\|P_r u_A\|, \|P_r u_B\| \le |\sin\psi_r| + |\sin(\Delta\theta/2)|$. By Cauchy–Schwarz,
$$
|\langle u_B, R u_A \rangle| \le e^W \left(\sum_r |w_r| (|\sin\psi_r| + |\sin\tfrac{\Delta\theta}{2}|)\right)^2 \le 2 e^W \left(\frac{4}{3} W S_p(Y_*) + W^2 \sin^2\!\left(\frac{\Delta\theta}{2}\right)\right).
$$
Splitting $e^{i\Delta\theta}\langle u_B, H_{C_p}(z_*) u_A\rangle = X + i I$ with Lemma 4.2 and $\delta_0 = \mu/32$ (verified in exact rational arithmetic in `verify_certificate.py`):
- $0 < X \le 1 - \sin^2(\Delta\theta/2) - \frac{1}{2} S_p(Y_*)$;
- $I^2 \le \frac{1}{8}\sin^2(\Delta\theta/2) + \frac{1}{8} S_p(Y_*)$.

Hence $1 - |m_{11}|^2 = 1 - X^2 - I^2 \ge \frac{7}{8}\sin^2(\Delta\theta/2) + \frac{3}{8} S_p(Y_*) \ge \frac{7}{32} s_{AB}^2 + \frac{3}{8} S_p(Y_*)$. Since $q_A(z_*), q_B(z_*) \le e^{-\frac{3}{2} M K \eta} \le \frac{1}{4}$, Lemma 4.1 gives
$$
-\log\|H_{j_{p+1}}(z_*) H_{C_p}(z_*) H_{j_p}(z_*)\|_2 \ge \frac{15}{64}\left(\frac{7}{32} s_p^2 + \frac{3}{8} S_p(Y_*)\right) > \frac{1}{20}\Big(s_p^2 + S_p(Y_*)\Big).
$$
Grouping $H(z_*)$ separately into odd-$p$ and even-$p$ blocks (all remaining factors are contractions) and averaging the two submultiplicativity bounds yields
$$
\frac{1}{20 T}\sum_{p=1}^{L-1}\big(s_p^2 + S_p(Y_*)\big) \le 2\left(Y_*\frac{U_0}{T} - \frac{1}{T}\log\|U(z_*)\|_2\right) \implies Y_*\left(1 - \frac{U_0}{T}\right) + \frac{1}{40 T}\sum_{p=1}^{L-1}\big(s_p^2 + S_p(Y_*)\big) \le \Delta_T(z_*).
\tag{3}
$$

#### Step 4: Lower-scale cluster induction at $z = iy$
At $z = iy$ ($y = K R$), every thick plate has $q_j(y) = e^{-2 t_j y} \le e^{-2 K \eta} \le q_0 := \mu^2/128$, and every thin cluster has $W_y := 2\tau_p y \le \frac{2\delta_0}{M} \le \frac{\mu}{64}$. Let $S_p(y) := 2 y \sum_{r \in C_p} t_r \sin^2\psi_r \le S_p(Y_*)$. By the same expansion of $H_{C_p}(iy)$ (purely real weights $a_r = 1 - e^{-2 t_r y} \le 2 t_r y$), the four entries of $H_{C_p}(iy)$ in $\{u_{j_p}, v_{j_p}\} \to \{u_{j_{p+1}}, v_{j_{p+1}}\}$ satisfy:
$$
|m_{11}| \ge \frac{\mu}{2}, \qquad 1 - |m_{11}| \le \frac{5}{4} s_p^2 + 2 S_p(y), \qquad |m_{21}|^2 \le 3 s_p^2 + S_p(y), \qquad |m_{12}|^2 \le 8 s_p^2 + S_p(y), \qquad |m_{22}| \le 1.
$$
Propagate $w_1 = u_{j_1}$ through the core product $H_{\mathrm{core}}(iy) = H_{j_L}(iy) H_{C_{L-1}}(iy) \cdots H_{C_1}(iy) H_{j_1}(iy)$, writing $a_p = |\langle u_{j_p}, w_p\rangle|$ and $r_p = |\langle v_{j_p}, w_p\rangle| / a_p$ ($a_1 = 1, r_1 = 0$). Inductively, if $r_p \le \mu/4$:
$$
\frac{a_{p+1}}{a_p} \ge |m_{11}| - |m_{12}| r_p \ge \frac{\mu}{2} - \frac{\mu}{4} = \frac{\mu}{4},
\qquad
r_{p+1} \le q_0 \frac{|m_{21}| + r_p}{\mu/4} \le \frac{\mu}{32}(1 + \tfrac{\mu}{4}) \le \frac{5\mu}{128} < \frac{\mu}{4}.
$$
Thus the induction closes for all $p$, and $r_{p+1} \le \frac{1}{4}(|m_{21}| + r_p)$ gives $r_{p+1}^2 \le \frac{1}{8}(|m_{21}|^2 + r_p^2)$, so $\sum_{p=1}^L r_p^2 \le \frac{1}{7}\sum_{p=1}^{L-1} |m_{21}|^2$. Since $-\log t \le \frac{4}{\mu}(1 - t)$ for $t \ge \mu/4$ and $|m_{12}| r_p \le \frac{1}{2}|m_{12}|^2 + \frac{1}{2} r_p^2$:
$$
-\log\|H_{\mathrm{core}}(iy)\|_2 \le \sum_{p=1}^{L-1} \left(-\log\frac{a_{p+1}}{a_p}\right) \le \frac{24}{\mu}\sum_{p=1}^{L-1}\big(s_p^2 + S_p(y)\big).
$$
Accounting for the two boundary clusters $C_0, C_L$ ($\|H_{C_0}(iy)^{-1}\|_2 \le e^{2\tau_0 y}$, $\|H_{C_L}(iy)^{-1}\|_2 \le e^{2\tau_L y}$, contributing at most $2(\tau_0 + \tau_L)y \le 4\delta_0$ to $-\log\|H(iy)\|_2$) and the $SU(1,1)$ entry bound $\|U(iy)\|_2 \le 2|f(iy)|$ (contributing $\log 2$), we obtain
$$
y - \frac{1}{T}\log|f(iy)| \le y\left(1 - \frac{U_0}{T}\right) + \frac{24}{\mu T}\sum_{p=1}^{L-1}\big(s_p^2 + S_p(y)\big) + \frac{4\delta_0 + \log 2}{T}.
\tag{4}
$$

#### Step 5: Two-scale assembly
Since $y < Y_*$ and $S_p(y) \le S_p(Y_*)$, combining (1), (2), (3), and (4) (note $\frac{24}{\mu} \cdot 40 = \frac{960}{\mu}$) yields
$$
\frac{\kappa}{2y} - d \le \frac{960}{\mu}\Delta_T(z_*) + \frac{4\delta_0 + \log 2}{T} \le \frac{960}{\mu}\left(\frac{3\kappa}{My} + 80 M y d\right) + \frac{4\delta_0 + \log 2}{T}.
$$
By choice of $M = \lceil 11520/\mu \rceil$, $\frac{2880}{\mu M} \le \frac{1}{4}$, so taking $T \to \infty$ gives
$$
\frac{\kappa}{4 y} \le \left(1 + \frac{76800 M}{\mu} y\right) d.
$$
Since $y = K R \ge 8$, $1 \le \frac{1}{8} y$, hence $d \ge \frac{\kappa_{\mathrm{lo}}}{4(\frac{1}{8} + \frac{76800 M}{\mu}) K^2 R^2} = \frac{c_{\eta,\mu}}{R^2}$. $\square$

---

## 6. Theorem 5: Exact Certified Unequal-Thickness Improvement at Finite $(m, T)$

**Theorem 5.** *At $m = 3$ plates and total thickness $T = 3$ ($R = 1$):*
1. *Every equal-thickness 3-plate stack ($t_1 = t_2 = t_3 = 1$, arbitrary $\theta_1, \theta_2, \theta_3 \in \mathbb{R}$) satisfies*
   $$
   E_{\mathrm{equal}}(3, 3) > \frac{4}{10} = 0.4000.
   $$
2. *The explicit unequal-thickness 3-plate stack $t = (3/4, 3/2, 3/4)$ with $\theta = (0, \phi, 0)$ and Pythagorean phase $e^{2i\phi} = \frac{259 + 660i}{709}$ ($259^2 + 660^2 = 709^2$) has exact diagonal entry*
   $$
   U_{11}(\omega) = \frac{225}{709} + \frac{484}{709}\cos(3\omega)
   $$
   *and satisfies $E_{\mathrm{unequal}} < \frac{366}{1000} = 0.366$ on the entire continuous band $[1/2, 3/2]$ — strictly beating every equal-thickness 3-plate stack by $> 8.6\%$ in amplitude ($> 16.4\%$ in worst-case unconverted power $E^2$).*

*Proof.*
1. Direct multiplication of $J_{\theta_3, 1} J_{\theta_2, 1} J_{\theta_1, 1}$ gives $U_{11}(\omega) = x((1+S)x^2 - S)$ where $x = \cos\omega \in [\cos(3/2), \cos(1/2)]$ and $S = e^{2i(\theta_2-\theta_1)} + e^{2i(\theta_3-\theta_2)} + e^{2i(\theta_3-\theta_1)} \in \mathbb{C}$. For every $x \in [0, 1]$, $|(1+S)x^2 - S|^2 = ((1+\operatorname{Re} S)x^2 - \operatorname{Re} S)^2 + (\operatorname{Im} S)^2(x^2-1)^2 \ge ((1+\operatorname{Re} S)x^2 - \operatorname{Re} S)^2$. Setting $s = \operatorname{Re} S \in \mathbb{R}$ and evaluating $p_s(x) = x((1+s)x^2 - s)$ at $x_a = 11/25 \in (\cos(3/2), \cos(1/2))$ and $x_b = \cos(1/2) > 4/5 > 1/\sqrt{3}$: $-p_s(x_a)$ is strictly increasing in $s$ while $p_s(x_b)$ is strictly decreasing in $s$. At their unique crossing $s^*$, `verify_certificate.py` certifies $E_{\mathrm{equal}} \ge \max(|p_s(x_a)|, |p_s(x_b)|) \ge E_{\mathrm{eq,lo}} > 0.40002 > 4/10$ using exact rational Taylor enclosures of $\cos(1/2)$ and $\cos(3/2)$.
2. For $t_1 = 3/4, t_2 = 3/2 = 2 t_1$ and $\theta = (0, \phi, 0)$, direct multiplication gives $U_{11}(\omega) = \cos^2(3\omega/2) - \cos(2\phi)\sin^2(3\omega/2) = \frac{1-\cos 2\phi}{2} + \frac{1+\cos 2\phi}{2}\cos(3\omega) = \frac{225}{709} + \frac{484}{709}\cos(3\omega)$. As $\omega$ ranges over $[1/2, 3/2]$, $3\omega$ ranges over $[3/2, 9/2] \ni \pi$ and $\cos(9/2) < \cos(3/2)$, so $\cos(3\omega)$ ranges over $[-1, \cos(3/2)]$. Exact rational endpoint evaluation certifies $E_{\mathrm{unequal}} = \max\big(\frac{259}{709}, \frac{225 + 484\cos(3/2)}{709}\big) < 0.36564 < 366/1000$. $\square$
