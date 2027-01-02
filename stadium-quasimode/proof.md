# Bouncing-ball quasimodes in Hassell's stadium

## Result

On the Dirichlet Bunimovich stadium in Hassell's normalization, every separated profile supported in the closed rectangle and lying in the operator domain has quasimode error bounded below by a positive constant. An explicit profile meets the Dirichlet boundary, lies in the operator domain, and has error exactly \(6\sqrt{10}/(\pi^2 t^2)\). The error does not tend to \(0\).

A quasimode bound of this strength does not produce an eigenfunction, and it does not prove failure of quantum unique ergodicity.

## 1. Geometry and the operator

Fix \(t\in[1,2]\). Set \(R=\pi/2\) and \(L=tR=t\pi/2\). The stadium \(\Omega\) is the union of the rectangle
\[
\mathcal R=[-L,L]\times[-R,R]
\]
and the two closed semidisks of radius \(R\) centered at \((\pm L,0)\). The positive Laplacian is
\[
\Delta=-\partial_{xx}-\partial_{yy},
\]
with Dirichlet boundary condition. Its operator domain is
\[
\operatorname{Dom}(\Delta)=\{u\in H_0^1(\Omega):\Delta u\in L^2(\Omega)\},
\]
where \(\Delta u\) is the distributional Laplacian. (Membership in \(H^2\) is not required for the statements below; it follows for the explicit profile by the interface computation in Section 3.)

The transverse profile on the rectangle is
\[
e_n(y)=\sqrt{\frac{2}{\pi}}\sin\bigl(n(y+\pi/2)\bigr),\qquad n\in\mathbb Z_{\ge 1}.
\]
Then \(e_n(\pm\pi/2)=0\), \(-\partial_{yy}e_n=n^2 e_n\), and \(\int_{-R}^{R}e_n(y)^2\,dy=1\).

## 2. Separated profiles supported in the closed rectangle

A separated profile supported in the closed rectangle is a function of the form
\[
v(x,y)=\psi(x)\,e_n(y)\quad\text{on }\mathcal R,
\]
extended by \(0\) to the caps, with \(\psi\in H^2(-L,L)\) and \(\|\psi\|_{L^2(-L,L)}=1\).

**Lemma 1.** Such a \(v\) lies in \(\operatorname{Dom}(\Delta)\) if and only if
\[
\psi(\pm L)=\psi'(\pm L)=0.
\]
In that case, for every real \(E\),
\[
\bigl(\Delta-(n^2+E)\bigr)v=(-\psi''-E\psi)\,e_n
\]
as an \(L^2\) function, and
\[
\bigl\|\bigl(\Delta-(n^2+E)\bigr)v\bigr\|_{L^2(\Omega)}=\|\psi''+E\psi\|_{L^2(-L,L)}.
\]

**Proof.** On the open rectangle, \(\partial_x e_n=0\) and \(-\partial_{yy}e_n=n^2 e_n\), so
\[
\bigl(\Delta-(n^2+E)\bigr)(\psi e_n)=(-\psi''-E\psi)\,e_n
\]
classically. The caps contribute nothing if the zero extension has no interface measure.

The segment \(\{x=L\}\times(-R,R)\) is interior to \(\Omega\). For the zero extension to lie in \(H^1(\Omega)\), the traces from the rectangle and from the cap must agree in \(L^2(-R,R)\). The cap trace is \(0\), and the rectangle trace is \(\psi(L)e_n\). Since \(e_n\not\equiv 0\), necessarily \(\psi(L)=0\), and likewise \(\psi(-L)=0\).

The product \(\eta(x)e_n(y)\) is not an admissible test function on \(\Omega\): \(e_n\) does not vanish on the curved boundary, so this product does not have compact support in the open stadium once \(\eta\) meets a cap. The interface term is detected by a cutoff that stays away from \(\partial\Omega\).

Since \(e_n\) is continuous and not identically zero, there is a point \(y_0\in(-R,R)\) with \(e_n(y_0)\ne 0\). Choose \(\zeta\in C_c^\infty((-R,R))\) supported in \([-R/2,R/2]\), with \(\int_{-R}^{R}e_n(y)\zeta(y)\,dy\ne 0\), and choose \(\eta\in C_c^\infty((L-R/2,L+R/2))\) with \(\eta(L)\ne 0\). The support of \(\Phi(x,y)=\eta(x)\zeta(y)\) lies in the open stadium. If \(|y|\le R/2\) and \(L-R/2<x<L\), the point is in the open rectangle. If \(x=L\) and \(|y|\le R/2\), the point lies on the interface, which is interior to \(\Omega\) and is not part of the open rectangle. If \(L<x<L+R/2\) and \(|y|\le R/2\), then
\[
(x-L)^2+y^2<\Bigl(\frac R2\Bigr)^2+\Bigl(\frac R2\Bigr)^2=\frac{R^2}{2}<R^2,
\]
so the point is in the open cap. The same construction applies at \(x=-L\). Thus \(\Phi\in C_c^\infty(\Omega)\).

Fix such a \(\zeta\), and for \(0<\varepsilon<R/2\) set \(\eta_\varepsilon(x)=\varepsilon^{-1}\eta((x-L)/\varepsilon)\) with \(\eta\in C_c^\infty((-1,1))\), \(\eta(0)\ne 0\), and \(\int\eta=1\). Then \(\Phi_\varepsilon(x,y)=\eta_\varepsilon(x)\zeta(y)\) still lies in \(C_c^\infty(\Omega)\). Integrating in \(y\) first and integrating by parts in \(x\), using \(\psi(L)=0\),
\[
\int_\Omega v\,\partial_{xx}\Phi_\varepsilon\,dx\,dy
=\Bigl(\int e_n\zeta\,dy\Bigr)\Bigl(-\psi'(L)\,\eta_\varepsilon(L)+\int_{-\infty}^{L}\psi''\eta_\varepsilon\,dx\Bigr).
\]
Here \(\eta_\varepsilon(L)=\varepsilon^{-1}\eta(0)\). The integral against \(\psi''\) is \(O(\varepsilon^{-1/2})\), because \(\|\eta_\varepsilon\|_{L^2}=O(\varepsilon^{-1/2})\) and \(\psi''\in L^2\). If \(\psi'(L)\ne 0\), the explicit term \(-\psi'(L)\eta_\varepsilon(L)\) has size \(c/\varepsilon\) for some \(c>0\), so for every sufficiently small \(\varepsilon\) the whole pairing has absolute value at least \(c/(2\varepsilon)\).

The same lower bound passes to the Laplacian. For any \(\Phi\in C_c^\infty(\Omega)\), integrate by parts in \(y\) on each vertical slice. On the rectangle the slice is \((-R,R)\) and \(v=\psi(x)e_n(y)\) vanishes at \(y=\pm R\); on a cap the slice is shorter and \(v=0\). There is no jump in the \(y\)-direction, so
\[
\int_\Omega v\,\partial_{yy}\Phi\,dx\,dy=\int_{\mathcal R}(-n^2 v)\,\Phi\,dx\,dy.
\]
Thus the distributional derivative \(\partial_{yy}v\) is the \(L^2\) function \(-n^2 v\) on the rectangle and \(0\) on the caps. Since \(\Delta v=-\partial_{xx}v-\partial_{yy}v\), the assumption \(\Delta v\in L^2(\Omega)\) forces \(\partial_{xx}v\in L^2(\Omega)\). But if \(\partial_{xx}v\) were an \(L^2\) function \(g\), the \(\partial_{xx}\) pairing with \(\Phi_\varepsilon\) would equal \(\int g\Phi_\varepsilon\), hence would be \(O(\|\Phi_\varepsilon\|_2)=O(\varepsilon^{-1/2})\), which contradicts the lower bound of order \(\varepsilon^{-1}\). Thus \(\psi'(L)=0\), and the symmetric argument at \(x=-L\) gives \(\psi'(-L)=0\).

Conversely, assume both \(\psi(\pm L)=0\) and \(\psi'(\pm L)=0\). The zero extension of \(\psi\) is then continuous, and it lies in \(H^2(\mathbb R)\): its weak second derivative is the zero extension of \(\psi''\), with no interface measure, because the \(x\)-integration by parts has vanishing boundary terms once both \(\psi(\pm L)\) and \(\psi'(\pm L)\) are zero. On the rectangle the classical formula \((\Delta-(n^2+E))(\psi e_n)=(-\psi''-E\psi)e_n\) holds, and \(v=0\) on the caps, so \(\Delta v\in L^2(\Omega)\) and the identity of the lemma follows. The norm factors because \(\|e_n\|_{L^2(-R,R)}=1\). \(\square\)

In particular, if \(\psi(\pm L)=\psi'(\pm L)=0\) fails, the distributional residual is not an \(L^2\) function, so \(v\notin\operatorname{Dom}(\Delta)\).

## 3. An explicit profile and its exact error

Define
\[
\psi_L(x)=\frac{\sqrt{315}}{16\,L^{9/2}}\,(L^2-x^2)^2,\qquad x\in[-L,L],
\]
and set \(v_n(x,y)=\psi_L(x)\,e_n(y)\) on \(\mathcal R\), extended by \(0\) to the caps. Set
\[
\lambda_n=n^2+\frac{3}{L^2}=n^2+\frac{12}{\pi^2 t^2}.
\]

**Theorem 1.** For every integer \(n\ge 1\) and every \(t\in[1,2]\),
\[
v_n\in\operatorname{Dom}(\Delta),\qquad \|v_n\|_{L^2(\Omega)}=1,
\]
\(v_n=0\) on \(\partial\Omega\), and
\[
\bigl\|\bigl(\Delta-\lambda_n\bigr)v_n\bigr\|_{L^2(\Omega)}=\frac{3\sqrt{10}}{2L^2}=\frac{6\sqrt{10}}{\pi^2 t^2}.
\]
The right-hand side lies in \([3\sqrt{10}/(2\pi^2),\,6\sqrt{10}/\pi^2]\) and does not tend to \(0\) as \(n\to\infty\).

**Proof.** Write \(\rho(x)=(L^2-x^2)^2\). Then \(\rho(\pm L)=0\) and
\[
\rho'(x)=-4x(L^2-x^2),\qquad\rho'(\pm L)=0,
\]
so Lemma 1 puts the normalized profile in the operator domain once \(\|\rho\|_{L^2(-L,L)}\) is evaluated. Also \(e_n(\pm R)=0\) and the cap values are \(0\), so \(v_n=0\) on \(\partial\Omega\).

Compute \(\rho''=-4L^2+12x^2\). With the substitution \(x=Lu\),
\begin{align*}
\int_{-L}^{L}\rho(x)^2\,dx
&=L^9\int_{-1}^{1}(1-u^2)^4\,du
=2L^9\int_0^1\bigl(1-4u^2+6u^4-4u^6+u^8\bigr)\,du\\
&=2L^9\Bigl(1-\frac43+\frac65-\frac47+\frac19\Bigr).
\end{align*}
The common denominator is \(315\):
\[
1-\frac43+\frac65-\frac47+\frac19=\frac{315-420+378-180+35}{315}=\frac{128}{315}.
\]
Hence \(\int_{-L}^{L}\rho^2=256 L^9/315\), and \(\psi_L=\rho\big/\sqrt{256 L^9/315}\) is the displayed normalization. In particular \(\|v_n\|=1\).

The optimal shift is the Rayleigh value of \(-\partial_{xx}\) on this profile. Since \(\rho(\pm L)=0\),
\[
\int_{-L}^{L}(\rho')^2\,dx=-\int_{-L}^{L}\rho\,\rho''\,dx.
\]
Directly,
\[
\int_{-L}^{L}(\rho')^2\,dx=\int_{-L}^{L}16x^2(L^2-x^2)^2\,dx=32\int_0^L\bigl(L^4 x^2-2L^2 x^4+x^6\bigr)\,dx
=32 L^7\Bigl(\frac13-\frac25+\frac17\Bigr).
\]
The parenthesis is \((35-42+15)/105=8/105\), so the integral equals \(256 L^7/105\). Therefore
\[
\frac{\int(\rho')^2}{\int\rho^2}=\frac{256 L^7/105}{256 L^9/315}=\frac{3}{L^2}.
\]
Set \(E=3/L^2\) and \(q=\rho''+E\rho\). Then
\begin{align*}
q(x)
&=-4L^2+12x^2+\frac{3}{L^2}(L^2-x^2)^2
=-4L^2+12x^2+3L^2-6x^2+\frac{3x^4}{L^2}\\
&=-L^2+6x^2+\frac{3x^4}{L^2}.
\end{align*}
Expanding,
\[
q(x)^2=L^4-12 L^2 x^2+30 x^4+\frac{36 x^6}{L^2}+\frac{9x^8}{L^4}.
\]
Termwise integration on \([-L,L]\) gives
\begin{align*}
\int_{-L}^{L}L^4\,dx&=2L^5,\\
\int_{-L}^{L}-12 L^2 x^2\,dx&=-8L^5,\\
\int_{-L}^{L}30 x^4\,dx&=12 L^5,\\
\int_{-L}^{L}\frac{36 x^6}{L^2}\,dx&=\frac{72}{7}L^5,\\
\int_{-L}^{L}\frac{9x^8}{L^4}\,dx&=2L^5.
\end{align*}
The sum is
\[
\bigl(2-8+12+2\bigr)L^5+\frac{72}{7}L^5=\frac{56+72}{7}L^5=\frac{128}{7}L^5.
\]
Hence
\[
\frac{\int q^2}{\int\rho^2}=\frac{128 L^5/7}{256 L^9/315}=\frac{45}{2L^4},
\]
and
\[
\|\rho''+E\rho\|_{L^2}\big/\|\rho\|_{L^2}=\frac{3\sqrt{10}}{2L^2}.
\]
Lemma 1 transfers this to \(v_n\). Since \(L=t\pi/2\), one has \(3/(2L^2)=6/(\pi^2 t^2)\) and
\[
\frac{3\sqrt{10}}{2L^2}=\frac{6\sqrt{10}}{\pi^2 t^2}.
\]
For \(t\in[1,2]\) the value is at least \(6\sqrt{10}/(4\pi^2)=3\sqrt{10}/(2\pi^2)>0\). \(\square\)

## 4. Matching lower bound

**Theorem 2.** Let \(n\ge 1\), let \(E\in\mathbb R\), and let \(v=\psi\, e_n\) be supported in the closed rectangle, normalized, and in \(\operatorname{Dom}(\Delta)\). Then
\[
\bigl\|\bigl(\Delta-(n^2+E)\bigr)v\bigr\|_{L^2(\Omega)}\ge\frac{2}{t^2\sqrt{\pi^2-1}}.
\]
In particular no such family has error \(o(1)\). Since \(L=t\pi/2\), the same bound is \(\pi^2/(2L^2\sqrt{\pi^2-1})\).

**Proof.** By Lemma 1 it is equivalent to bound \(\|r\|_2\) where \(r=\psi''+E\psi\), \(\|\psi\|_2=1\), and \(\psi(\pm L)=\psi'(\pm L)=0\).

*Poincaré.* The change of scale \(\xi=\pi(x+L)/(2L)\) sends \([-L,L]\) to \([0,\pi]\) and \(f(\xi)=\psi(x)\) satisfies \(f(0)=f(\pi)=0\). Then
\[
\frac{\int_{-L}^{L}(\psi')^2\,dx}{\int_{-L}^{L}\psi^2\,dx}=\Bigl(\frac{\pi}{2L}\Bigr)^2\frac{\int_0^\pi(f')^2\,d\xi}{\int_0^\pi f^2\,d\xi}.
\]
Since \(\psi\in H^2(-L,L)\), one has \(f\in C^1([0,\pi])\). Wirtinger's inequality \(\int_0^\pi(f')^2\ge\int_0^\pi f^2\) is elementary. On \((0,\pi)\) write \(f=u\sin\xi\). Then \(u(\xi)=f(\xi)/\sin\xi\) extends continuously to \([0,\pi]\), with \(u(0)=f'(0)\) and \(u(\pi)=-f'(\pi)\), and \(u\) is \(C^1\) on \((0,\pi)\) with \(u'\in L^2\) because \(f\in H^2\). On each \([\varepsilon,\pi-\varepsilon]\),
\begin{align*}
\int_\varepsilon^{\pi-\varepsilon}(f')^2\,d\xi
&=\int_\varepsilon^{\pi-\varepsilon}\bigl((u')^2\sin^2+2uu'\sin\cos+u^2\cos^2\bigr)\,d\xi\\
&=\int_\varepsilon^{\pi-\varepsilon}(u')^2\sin^2\,d\xi+\int_\varepsilon^{\pi-\varepsilon}u^2\sin^2\,d\xi
+\Bigl[u^2\sin\cos\Bigr]_\varepsilon^{\pi-\varepsilon}.
\end{align*}
The boundary term is \(O(\varepsilon)\) because \(u\) is bounded and \(\sin\cos=O(\varepsilon)\) at both ends, so it vanishes as \(\varepsilon\to 0\). Passing to the limit,
\[
\int_0^\pi(f')^2\,d\xi=\int_0^\pi(u')^2\sin^2\,d\xi+\int_0^\pi f^2\,d\xi\ge\int_0^\pi f^2\,d\xi.
\]
Thus \(\alpha:=\|\psi'\|_2^2\ge\bigl(\pi/(2L)\bigr)^2\). Since \(\pi/(2L)=1/t\), one has \(\alpha\ge 1/t^2\).

*Rellich identity.* Integrate by parts, using \(\psi(\pm L)=0\):
\[
\alpha=\int_{-L}^{L}(\psi')^2\,dx=-\int_{-L}^{L}\psi\,\psi''\,dx=-\int\psi(r-E\psi)\,dx=E-\int r\psi,
\]
so \(E=\alpha+\int r\psi\). Next multiply \(\psi''=r-E\psi\) by \(2x\psi'\) and integrate. The identity
\[
\frac{d}{dx}\bigl(x(\psi')^2\bigr)=(\psi')^2+2x\psi'\psi''
\]
and \(\psi'(\pm L)=0\) give
\[
\int_{-L}^{L}2x\psi'\psi''\,dx=-\alpha.
\]
On the other hand
\[
\int_{-L}^{L}2x\psi\psi'\,dx=\int_{-L}^{L}x\,(\psi^2)'\,dx=\bigl[x\psi^2\bigr]_{-L}^{L}-\int\psi^2=-1,
\]
so
\[
-\alpha=\int 2x r\psi'+E.
\]
Substitute \(E=\alpha+\int r\psi\):
\[
-\alpha=\int 2xr\psi'+\alpha+\int r\psi,
\]
hence
\[
-2\alpha=\int r\,(\psi+2x\psi')\,dx.
\]
Cauchy–Schwarz yields
\[
2\alpha\le\|r\|_2\,\|\psi+2x\psi'\|_2.
\]

*The weight.* Expand
\[
\|\psi+2x\psi'\|_2^2=\int\psi^2+4\int x\psi\psi'+4\int x^2(\psi')^2=1-2+4\int x^2(\psi')^2,
\]
where \(4\int x\psi\psi'=2\int x(\psi^2)'=-2\). Therefore
\[
\|\psi+2x\psi'\|_2^2=4\int x^2(\psi')^2-1\le 4L^2\alpha-1.
\]
The comparison \(4L^2\alpha\ge 4L^2/t^2=\pi^2>1\) uses \(4L^2=t^2\pi^2\), so the square root is real. Combining,
\[
\|r\|_2\ge\frac{2\alpha}{\sqrt{4L^2\alpha-1}},
\]
provided the denominator is positive, which it is.

*Minimum on \([\alpha_{\min},\infty)\).* Set \(u=4L^2\alpha-1\) and \(g(\alpha)=2\alpha/\sqrt{4L^2\alpha-1}\). Then
\[
g(\alpha)^2=\frac{(u+1)^2}{4L^4 u}.
\]
The logarithmic derivative of \((u+1)^2/u\) is \((u-1)/(u(u+1))\), so \(g\) increases on \(u>1\), i.e. on \(\alpha>1/(2L^2)\). Now
\[
\frac{1}{2L^2}=\frac{2}{t^2\pi^2}<\frac{1}{t^2},
\]
because \(\pi^2>2\) (indeed \(\pi>3\), so \(\pi^2>9\)). Thus on the admissible range \(\alpha\ge 1/t^2\) the function \(g\) attains its smallest value at \(\alpha=1/t^2\), where \(u=\pi^2-1\) and
\[
g\Bigl(\frac1{t^2}\Bigr)=\frac{2/t^2}{\sqrt{\pi^2-1}}=\frac{2}{t^2\sqrt{\pi^2-1}}.
\]
This is the asserted bound. It is independent of \(n\) and of \(E\), and it is at least \(2/(4\sqrt{\pi^2-1})=1/(2\sqrt{\pi^2-1})>0\). \(\square\)

**Corollary.** For the class in Theorem 2,
\[
\frac{2}{t^2\sqrt{\pi^2-1}}\le\inf\bigl\|\bigl(\Delta-(n^2+E)\bigr)v\bigr\|\le\frac{6\sqrt{10}}{\pi^2 t^2},
\]
the infimum running over normalized profiles in the operator domain and over real \(E\). The upper bound is achieved by Theorem 1. The ratio of the two bounds is
\[
\frac{3\sqrt{10(\pi^2-1)}}{\pi^2},
\]
which depends only on \(\pi\).

(The ratio is \((6\sqrt{10}/\pi^2)\) divided by \(2/\sqrt{\pi^2-1}\).)

## 5. Longitudinal gap and mean spacing

The Dirichlet eigenvalues of \(-\partial_{xx}\) on \((-L,L)\) are \((k\pi/(2L))^2=k^2/t^2\), \(k\ge 1\). The gap from the ground state to the first excited state is
\[
\frac{3}{t^2}.
\]
The explicit error of Theorem 1 satisfies
\[
\frac{6\sqrt{10}}{\pi^2 t^2}<\frac{3}{t^2},
\]
because this is equivalent to \(2\sqrt{10}<\pi^2\), and squaring both sides (both positive) gives \(40<\pi^4\). Since \(\pi>3\), one has \(\pi^4>81>40\).

So the proved error is smaller than the gap between the first two longitudinal Dirichlet energies on the rectangle. That comparison stays inside the separated class on the rectangle. It does not isolate \(v_n\) from the spectrum of \(\Delta\) on \(\Omega\).

The area of \(\Omega\) is the rectangle \(2L\cdot\pi=t\pi^2\) plus one full disk of radius \(R\), of area \(\pi R^2=\pi^3/4\):
\[
|\Omega|=\pi^2\Bigl(t+\frac{\pi}{4}\Bigr).
\]
Weyl's law gives asymptotic mean spacing \(4\pi/|\Omega|\), that is
\[
\frac{4}{\pi\bigl(t+\pi/4\bigr)}.
\]
Both this quantity and the error \(6\sqrt{10}/(\pi^2 t^2)\) are \(\Theta(1)\) for \(t\in[1,2]\). Their ratio is exactly
\[
\frac{3\sqrt{10}\,(4t+\pi)}{8\pi t^2}.
\]
This ratio is strictly greater than \(1\) for every \(t\in[1,2]\). The ratio equals a positive constant times
\[
\rho(t)=\frac{4t+\pi}{t^2}.
\]
Its derivative is
\[
\rho'(t)=\frac{4t^2-(4t+\pi)\,2t}{t^4}=\frac{-4t^2-2\pi t}{t^4}<0
\]
on \((0,\infty)\), so \(\rho\) is decreasing on \([1,2]\) and the ratio is smallest at \(t=2\). The inequality \(45(8+\pi)^2>512\pi^2\) is the \(t=2\) case of \(45(4t+\pi)^2>32\pi^2 t^4\). Using \(333/106<\pi<22/7\),
\[
2880+720\cdot\frac{333}{106}>5141>4613>467\cdot\Bigl(\frac{22}{7}\Bigr)^2,
\]
which is \(2880+720\pi-467\pi^2>0\) after expanding \(45(8+\pi)^2-512\pi^2\). Thus the explicit residual is strictly larger than the mean spacing.

## 6. What this does not prove

A quasimode bound does not produce an eigenfunction of \(\Delta\). If \(\|(\Delta-\lambda)v\|\le\varepsilon\) and \(\|v\|=1\), the spectral theorem gives mass at least \(1-(\varepsilon/\eta)^2\) in the window \([\lambda-\eta,\lambda+\eta]\) only after \(\eta>\varepsilon\) is chosen, and that mass may be shared by every eigenvalue in the window. The window width here is \(\Theta(1)\), the same order as the mean spacing \(4/(\pi(t+\pi/4))\). Nothing proved above controls the multiplicity in that window, so nothing proved above produces even one eigenfunction, normalized or not, whose mass on the rectangle is bounded below.

In particular this does not prove that the stadium fails quantum unique ergodicity. Hassell's parameter-variation argument needs a family of quasimodes and a derivative of eigenvalues in the aspect ratio; a single quasimode with error \(\Theta(1)\) is not that argument. No such parameter variation is carried out here.

The same obstruction applies to any future improvement with error \(O(n^{-\alpha})\), \(\alpha>0\): the mean spacing remains \(\Theta(1)\), so a window of width \(O(n^{-\alpha})\) is still not known, from the quasimode alone, to contain only bouncing-ball eigenvalues. The longitudinal gap \(3/t^2\) being larger than \(6\sqrt{10}/(\pi^2 t^2)\) separates the explicit profile from the second Dirichlet mode of the rectangle, and from nothing else in \(\operatorname{spec}(\Delta)\).

## 7. Height expansion in the caps

The construction above never enters the caps. The height function is recorded here so that the Taylor expansion is exact rather than formal, and so that it is clear what was not used.

For \(0\le s<R\) the right-hand height is \(h(L+s)=2\sqrt{R^2-s^2}\), and \(h\equiv 2R=\pi\) on the rectangle. Set \(u=s^2/R^2\in[0,1)\). The identity
\[
\Bigl(1-\frac u2\Bigr)^2-(1-u)=\frac{u^2}{4}
\]
factors as
\[
\Bigl(1-\frac u2-\sqrt{1-u}\Bigr)\Bigl(1-\frac u2+\sqrt{1-u}\Bigr)=\frac{u^2}{4},
\]
hence
\[
\sqrt{1-u}=1-\frac u2-\frac{u^2}{4\bigl(1-u/2+\sqrt{1-u}\bigr)}.
\]
Therefore
\[
h(L+s)=2R-\frac{s^2}{R}-\frac{s^4}{2R^3\bigl(1-u/2+\sqrt{1-u}\bigr)}.
\]
Let \(\varphi(u)=1-u/2+\sqrt{1-u}\). Then \(\varphi'(u)=-1/2-1/(2\sqrt{1-u})<0\) on \([0,1)\), so \(\varphi\) decreases from \(\varphi(0)=2\) to \(\lim_{u\to 1^-}\varphi(u)=1/2\). In particular \(1/2<\varphi(u)\le 2\) for \(0\le u<1\), and the remainder after \(2R-s^2/R\) satisfies
\[
\frac{s^4}{4R^3}\le\frac{s^4}{2R^3\,\varphi(u)}<\frac{s^4}{R^3}.
\]
(The denominator is not bounded below by \(1\): it equals \(1/2\) in the limit \(s\to R\).)

The effective potential \(V=( \pi/h)^2-1\) vanishes on the rectangle. In the cap, \(h^2=\pi^2-4s^2\), so
\[
V(L+s)=\frac{4s^2}{\pi^2-4s^2}=\frac{s^2}{R^2}\cdot\frac{1}{1-s^2/R^2}=\frac{s^2}{R^2}+\frac{s^4}{R^2(R^2-s^2)}.
\]
The second summand is the exact remainder in the expansion \(V=s^2/R^2+O(s^4)\). For \(0\le s\le R/2\) one has \(R^2-s^2\ge 3R^2/4\), so the remainder is at most \(4s^4/(3R^4)\).

No quasimode in this note is built from this expansion. A product \(\psi(x)\varphi_n(y;x)\) that uses the \(x\)-dependent transverse ground state of the slice of height \(h(x)\) has an additional residual \(-2\psi'\partial_x\varphi_n-\psi\partial_{xx}\varphi_n\). That residual was not proved to be \(o(1)\), and no rate tending to \(0\) is claimed for it.

## 8. Scope

Proved: for separated profiles supported in the closed rectangle and lying in the operator domain, the quasimode error is \(\Theta(1)\), with the explicit bounds of the Corollary in Section 4.

Not proved: existence of some other family, supported partly in the caps or not separated, with \(\|(\Delta-\lambda_n)v_n\|\to 0\). Not proved: any eigenfunction statement, any multiplicity bound, or failure of quantum unique ergodicity.
