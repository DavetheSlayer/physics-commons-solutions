# Obstruction to a pointwise window bound for the Dirichlet stadium

The pointwise bound \(C_t(n,a)\le C_0\max(1,a)\) for every \(t\in[1,2]\) is not proved here, nor is any \(o(n)\) bound. What is proved is that the three natural repairs of the length-Green argument cannot produce one. The sharpest estimate this note obtains from that argument is the two-sided majorant

\[
\frac{n}{330A}\le\sum_{m=\lceil n/3\rceil}^{\lfloor n/2\rfloor-1}\frac1{D_m}\le\frac{10n}{A}
\]

for the Dirichlet channel weights at height \(A\in[1,\sqrt n]\), every real attachment length \(w\in[\pi/8,3\pi/2]\), and every integer \(n\ge 2416\). Multiplying by \(A\) returns only an \(O(n)\) count. The same scale, with an extra logarithm, is all that the published integral bound yields after the scaling modulus of the eigenvalues is restored.

Notation is Hassell's. \(R=\pi/2\), the straight length is \(t\pi\) with \(t\in[1,2]\), and \(C_t(n,a)\) counts Dirichlet eigenvalues in \([n^2-a,n^2+a]\). Channel weights are those of the attached rectangle of length \(w\): if \(q=p+ik\) with \(p,k>0\), \(2pk=A\) and \(qw=u+iv\), then for the Dirichlet end condition

\[
D=\frac{p\sinh(2v)-k\sin(2u)}{\cosh(2v)-\cos(2u)}.
\]

The length-Green identity gives \(\operatorname{Im} G\le 1/D\) on the real axis whenever \(D>0\). All comparisons of square roots and of \(\pi\) below are proved by squaring or by the integral in Lemma 1; the arithmetic is rechecked by `verify_certificate.py`.

## Lemma 1 (elementary bounds)

The integrand \(t^4(1-t)^4/(1+t^2)\) is positive on \((0,1)\), and polynomial division gives

\[
\frac{t^4(1-t)^4}{1+t^2}=t^6-4t^5+5t^4-4t^2+4-\frac4{1+t^2}.
\]

Integrating on \([0,1]\) produces \(22/7-\pi>0\), so \(\pi<22/7\). The inscribed regular hexagon in the unit circle has perimeter \(6\), and each chord is shorter than its arc, so \(2\pi>6\) and \(\pi>3\). Also \((7/5)^2=49/25<2\), so \(\sqrt2>7/5\), and \((7/4)^2=49/16>3\), so \(\sqrt3<7/4\). Likewise \((5/3)^2=25/9<3\), so \(\sqrt3>5/3\). On \([0,\pi/2]\), \(\sin''=-\sin\le 0\), so \(\sin\) lies above its chords and \(\sin x\ge 2x/\pi\).

## Theorem A (the majorant is \(\Theta(n/A)\), uniformly in the length)

Fix \(n\ge 2416\), \(A\in[1,\sqrt n]\) and \(w\in[\pi/8,3\pi/2]\). Let \(M_1=\lceil n/3\rceil\), \(M_2=\lfloor n/2\rfloor\), and sum over integers \(m\in[M_1,M_2)\). Write \(p_0=\sqrt{n^2-m^2}\) and let \(p+ik=\sqrt{n^2-m^2+iA}\) with \(p,k>0\). Then

\[
\frac n{330A}\le\sum_m\frac1{D_m}\le\frac{10n}A.
\]

In particular, at every such length, \(\sum 1/D_m\) is larger than a constant multiple of \(n/A\). Bounding \(\sum_m\operatorname{Im} G_m\) by \(\sum_m 1/D_m\) cannot return \(O(1)\), nor \(O(n^\theta)\) for any \(\theta<1\).

### Upper bound

For these channels \(p_0\ge n\sqrt3/2\). The identity \(p^2-k^2=p_0^2\) and \(k=A/(2p)\) give \(p\ge p_0\), so \(v=kw=Aw/(2p)\le\pi\sqrt3/(2\sqrt n)\). Lemma 1 yields

\[
\frac{\pi\sqrt3}{2\sqrt n}<\frac{11}{4\sqrt n}\le\frac12
\]

for \(n\ge 256\), hence \(2v\le 1\). The Taylor expansion with remainder gives \(\sinh y<4y/3\) for \(0<y\le 1\), because \(\cosh\le(e+e^{-1})/2<2\) on \([0,1]\) (using \(e<3\), from \(e=\sum 1/j!\le 1+1+\sum_{j\ge 1}2^{-j}=3\)) and the fifth-order remainder is then absorbed by \(y^3/6\). Thus

\[
p\sinh(2v)<\frac43 Aw.
\]

Also \(k=A/(2p)\le 1\le 3Aw\), since \(Aw\ge\pi/8\) and \(3\pi/8>1\). The numerator of \(D\) is therefore strictly less than \(\tfrac43 Aw+3Aw=5Aw\). The denominator is at most \(\cosh(2v)+1<3\). For the matching lower bound, \(pw\ge n\pi\sqrt3/16\ge 5n/16\) by Lemma 1, so \(2pw\ge 5n/8\) and

\[
k=\frac{Aw}{2pw}\le Aw\cdot\frac{8}{5n}\le\frac{Aw}2
\]

for every \(n\ge 4\). The numerator is then at least \(Aw/2\), and

\[
D\ge\frac{Aw/2}{3}=\frac{Aw}6\ge\frac{\pi A}{48}\ge\frac A{20}.
\]

(The last step is \(3/48=1/16>1/20\), and \(\pi>3\).) There are at most \(n/2\) indices \(m\) in the range, so \(\sum 1/D_m\le (n/2)\cdot(20/A)=10n/A\).

### Lower bound

The same numerator bound gives \(D\le 5Aw/(1-\cos(2u))\) whenever the denominator is positive, because \(\cosh(2v)-\cos(2u)\ge 1-\cos(2u)\). Therefore

\[
\frac1{D}\ge\frac{1-\cos(2u)}{5Aw}
\]

in every phase, both sides being interpreted as \(+\infty>0\) if \(\cos(2u)=1\) and the numerator of \(D\) stays positive. It remains to show that the phases \(2u_m\) are not concentrated at the poles of the cotangent.

Let \(\varphi(x)=2w\sqrt{n^2-x^2}\). Then \(\varphi'(x)=-2wh(x)\) with \(h(x)=x/\sqrt{n^2-x^2}\) strictly increasing, and the forward differences \(s(m)=\varphi(m)-\varphi(m+1)\) satisfy

\[
\frac{\pi\sqrt2}{16}\le s(m)\le\pi\sqrt3.
\]

Indeed \(s(m)\ge 2wh(m)\ge 2w\cdot\sqrt2/4=w/\sqrt2\ge\pi/(8\sqrt2)\), and \(s(m)\le 2wh(m+1)\le 2w/\sqrt3\le\pi\sqrt3\). Lemma 1 upgrades the lower bound to \(s(m)>21/80\), since \(\pi\sqrt2/16>3\cdot(7/5)/16=21/80\), and the upper bound to \(s(m)<11/2\). The interval \((21/80,11/2)\) contains no multiple of \(2\pi\): its distance to \(0\) is greater than \(21/80>1/5\), and its distance to \(2\pi\) is greater than \(2\pi-11/2>1/2\) because \(\pi>3\). The tighter upper bound \(\pi\sqrt3\) stays farther still, since \(\pi(2-\sqrt3)>3/4\). Consequently \(\operatorname{dist}(s(m),2\pi\mathbb Z)>1/5\), and

\[
\sin(s(m)/2)\ge\sin(21/160)\ge\frac{2}{\pi}\cdot\frac{21}{160}>\frac{147}{1760}.
\]

Here \(21/160=3\cdot(7/5)/32<\pi\sqrt2/32\le s(m)/2\). The right end satisfies \(s(m)/2\le\pi\sqrt3/2<\pi\), and

\[
\pi-\frac{s(m)}2\ge\pi\Bigl(1-\frac{\sqrt3}2\Bigr)=\frac{\pi(2-\sqrt3)}2>\frac38> \frac{21}{160},
\]

using \(\sqrt3<7/4\) as in the distance computation above. Thus both endpoints of the range of \(s/2\), which lies in \((0,\pi)\), are at least \(21/160\) away from \(\{0,\pi\}\), and the minimum of \(\sin\) on that range is at least \(\sin(21/160)\).

Set \(a(s)=1/(1-e^{-is})\) and \(c_m=e^{i\varphi(m)}\). Then \(c_m=a(s(m))(c_m-c_{m+1})\) and \(|a(s)|\le 880/147\). Summation by parts on \(m\in[M_1,M_2)\) gives

\[
\Bigl|\sum_m e^{i\varphi(m)}\Bigr|\le 2\max|a|+\sum|a(s(m))-a(s(m-1))|.
\]

The differences \(s(m)\) are strictly increasing, and \(|a'(s)|=1/(4\sin^2(s/2))\), so the variation is at most

\[
\int_{21/80}^{11/2}\frac{ds}{4\sin^2(s/2)}\le\frac{11/2-21/80}{4(147/1760)^2}=\frac{4055920}{21609}.
\]

The lower limit is exactly twice \(21/160\), so on this interval \(\sin(s/2)\ge 147/1760\) by the chord estimate already used, including at the right endpoint as checked above. Hence the exponential sum is at most \(B=4314640/21609<200\). The number of terms is \(N=M_2-M_1\ge(n-7)/6\). For \(n\ge 2416\) one has \(N\ge 2(B+1)\), so \(\sum(1-\cos\varphi(m))\ge N-B\).

Write \(p_0=\sqrt{n^2-m^2}\), so \(\varphi(m)/2=wp_0\) and the true phase is \(u=pw\). Then \(|p-p_0|\le A^2/(8p_0^3)\le 1/(3\sqrt3\, n^2)\), and the phase that enters the cosine is
\[
|2u-\varphi(m)|=2w|p-p_0|\le\frac{3\pi}{3\sqrt3\, n^2}=\frac{\pi}{\sqrt3\, n^2}<\frac2{n^2},
\]
where the last step is Lemma 1. Thus \(|\cos(2u)-\cos\varphi|<2/n^2\), the total error over the range is at most \(1\), and

\[
\sum_m\bigl(1-\cos(2u_m)\bigr)\ge N-B-1\ge N/2.
\]

Therefore

\[
\sum_m\frac1{D_m}\ge\frac{N/2}{5Aw}\ge\frac{N}{15\pi A}.
\]

Since \(N\ge n/7\) for \(n\ge 49\) and \(\pi<22/7\),

\[
\sum_m\frac1{D_m}\ge\frac{n}{105\pi A}\ge\frac{n}{330A}.
\]

This is Theorem A. The constant \(330\) is an artifact of the rational bounds; the content of the theorem is the factor \(n/A\).

## Repair (a): Cauchy and Borel–Carathéodory do not cut the spike

On the region \(\operatorname{Im} w\ge 1/p\) one has \(D\ge p/4\) for propagating channels with \(p\) large, hence \(|G|\le 4/p\) there, while on the real axis the uniform lower bound of the previous section gives only \(|G|\le 1/D\le 20/A\). These constraints do not force a smaller real-axis bound. Fix \(p\ge 8A\), \(h=1/p\), \(M=1/A\), \(m=4/p\) and \(\tau=4A/p\le 1/2\). Set \(\beta=h\tau/(1-\tau)\) and

\[
G(w)=-\frac{M\beta}{w+i\beta}.
\]

This is holomorphic for \(\operatorname{Im} w>-\beta\), hence throughout the closed upper half-plane. \(|G(w)|=M\beta/|w+i\beta|\). For \(\operatorname{Im} w\ge 0\) one has \(|G|\le M\), and for \(\operatorname{Im} w\ge h\) one has \(|G|\le M\beta/(h+\beta)=M\tau=m\). At the origin, \(G(0)=iM\), so \(|G(0)|=M=1/A\).

Any estimate that uses only holomorphy in the strip, the bound \(|G|\le 4/p\) above height \(1/p\), and the bound \(|G|\le C/A\) coming from \(D\ge cA\), is saturated by this example up to the absolute factor in \(C\). Moving the same pole to \(-i\beta+x_0\) puts the spike on any prescribed real point. Borel–Carathéodory does not improve the conclusion: the real part of \(G\) is as large as the imaginary part near the spike, so a bound on one does not suppress the other.

The same function shows that the shape suggested by harmonic measure is achieved. On the real axis,
\[
\operatorname{Im} G(x)=\frac{M\beta^2}{x^2+\beta^2},\qquad |G(x)|=\frac{M\beta}{\sqrt{x^2+\beta^2}}.
\]
The imaginary part, which is the nonnegative harmonic function controlled by harmonic measure, has height \(M\) and width \(\beta\asymp A/p^2\), and \(\int\operatorname{Im} G=\pi M\beta\asymp 1/p^2\). That is the same order as the allowance on an interval of length \(1/p\). The modulus \(|G|\) decays only like \(1/|x|\) and is not the integrand in that allowance. The additive error \(\sum_m 1/p_m^2\asymp(\log n)/n\) is the integral of these imaginary spikes. It is not an artifact of estimating too crudely inside the disk.

## Repair (b): no pointwise lower bound of size \(p\)

The proposed bound \(D\ge c\, p/(1+p\operatorname{dist}(qw,\pi\mathbb Z))\) is the wrong shape, and the consequence \(\sum\operatorname{Im} G_m=O(1)\) does not follow from any bound of that type.

At the zero of the cotangent, \(u=\pi/2+\pi\ell\), one has \(\sin(2u)=0\) and \(\cos(2u)=-1\), so

\[
D=p\tanh(v),\qquad v=\frac{Aw}{2p}.
\]

The derivative of \(\tanh\) is \(\operatorname{sech}^2\le 1\), with equality only at \(0\), so \(\tanh v<v\) for \(v>0\). Hence \(D<Aw/2\). The distance from \(u\) to \(\pi\mathbb Z\) is \(\pi/2\), a positive absolute constant, so the right-hand side above is at most an absolute constant times \(c\), while the left-hand side is at most \(Aw/2\). That much is consistent with a small \(c\). It is not consistent with reading the bound as "\(D\) is of size \(p\) once one is a fixed distance from the poles." A fixed distance from the poles leaves \(D\) of size \(A\), uniformly in \(p\).

Concretely, \(p=8\), \(A=2\), \(w=1\) gives \(v=1/8\) and, at that phase, \(D=8\tanh(1/8)\). The inequality \(\tanh v<v\) yields \(D<1\), while \(A=2\) and \(p/4=2\). So \(D<A\) and \(D<p/8\). The majorant \(1/D\) is then larger than \(1\), whereas \(1/p=1/8\).

Summing the sharp form of the majorant does not help. Theorem A says that every real length in the physical range has

\[
\sum_m\frac1{D_m}\ge\frac n{330A},
\]

so \(\sum\operatorname{Im} G_m\le\sum 1/D_m\) is an \(O(n/A)\) statement at every \(t\), and the lower bound shows that the \(n\) cannot be removed while one estimates channel by channel through \(D_m(w)\) alone. An averaged lower bound on \(D_m\) that still left a positive-density set of channels with \(D_m\asymp A\) would give the same obstruction; Theorem A is exactly that density statement, with the density read off from \(\sum(1-\cos(2pw))\ge N/2\).

## Repair (c): the rectangle count is not \(O(a)\), and bracketing loses \(\Theta(n)\)

Let \(Q\) be the square \([0,\pi]\times[0,\pi]\), the \(t=1\) rectangle. Its Dirichlet eigenvalues are \(j^2+m^2\) with \(j,m\ge 1\).

**Lemma 2.** For every integer \(k\ge 1\) and \(n=5^k\), the eigenvalue \(n^2\) of \(Q\) has multiplicity at least \(2k\).

Set \(u_0+iv_0=1\) and \(u_{t+1}+iv_{t+1}=(-3+4i)(u_t+iv_t)\). Then \(u_t+iv_t=(1+2i)^{2t}\), because \((1+2i)^2=-3+4i\), and \(u_t^2+v_t^2=5^{2t}\). The Gaussian integer \(1+2i\) is prime in \(\mathbb Z[i]\) (its norm is the rational prime \(5\)), and it is not associate to \(1-2i\). Thus \(5\) divides neither \(u_t\) nor, for \(t\ge 1\), the pair \((u_t,v_t)\) jointly, so \(\gcd(|u_t|,|v_t|)=1\). Also \(v_t\neq 0\) and \(|u_t|\neq|v_t|\) for \(t\ge 1\): a zero imaginary part, or equal absolute values, would force \(1-2i\) or the prime \(1+i\) to divide \((1+2i)^{2t}\).

The pairs \((J_t,M_t)=(5^{k-t}|u_t|,\,5^{k-t}|v_t|)\) for \(t=1,\ldots,k\) therefore satisfy \(J_t^2+M_t^2=n^2\), both coordinates positive, and \(\gcd(J_t,M_t)=5^{k-t}\). Different \(t\) give different pairs. Each unordered pair contributes two Dirichlet modes, \((J,M)\) and \((M,J)\). That is \(2k\) eigenvalues equal to \(n^2\).

Consequently no absolute constant \(C_0\) satisfies

\[
\#\{(j,m):|j^2+m^2-n^2|\le a\}\le C_0\max(1,a)
\]

for all large \(n\), even at \(a=0\). The lattice-point count for the Neumann or Dirichlet square, in windows centered at \(n^2\), is not \(O(a)\).

Mode-wise truncation does not remove the \(\Theta(n)\) that crude bracketing loses. On the rectangle of length \(t\pi\) and height \(\pi\), Neumann conditions at the ends contribute the longitudinal ground states \(j=0\), with energies \(m^2\). Comparing Neumann counting at \(n^2+a\) with Dirichlet counting at \(n^2-a\) therefore includes every \(m\le\sqrt{n^2+a}\), whether or not \(m^2\) lies near \(n^2\):

\[
N_{\mathrm{Neumann}}(n^2+a)-N_{\mathrm{Dirichlet}}(n^2-a)\ge\lfloor\sqrt{n^2+a}\rfloor.
\]

The right-hand side is at least \(n\). Splitting into transverse channels reproduces the same \(n\), one ground state per channel \(m\le n\). Evanescent tails remove only the closed channels \(m>n\); the open channels are still \(\Theta(n)\) many, and each is allowed an \(O(1)\) contribution by the spacing of a one-dimensional spectrum. Summing those \(O(1)\) contributions is \(O(n)\) again. Bessel zero spacing on the caps gives the same per-angular-mode \(O(1+a)\) and the same sum \(O(n(1+a))\), because the number of angular momenta that meet energy \(n^2\) is \(\Theta(n)\).

## The integral bound does not upgrade to \(o(n\log n)\)

The community estimate, taken as known, says that for an absolute (existential) \(K\), every subinterval \(I\subset[1,2]\), every large \(n\) and every \(0<a\le\sqrt n\),

\[
\int_I C_t(n,a)\,dt\le K\max(1,a)\Bigl(|I|+\frac{1+\log n}n\Bigr).
\]

Domain scaling gives, for \(1\le t\le u\le 2\),

\[
\Bigl(\frac t u\Bigr)^2 E_j(t)\le E_j(u)\le E_j(t),
\]

so on an interval of parameter length \(\tau\) every eigenvalue near \(n^2\) moves by at most \(8n^2\tau\), as long as it stays \(\le 2n^2\). Fix \(1\le a\le\sqrt n/2\) and \(\tau=a/(8n^2)\). About any \(t\in[1,2]\) there is a subinterval of length \(\tau\), lying inside \([1,2]\), on which each eigenvalue that met \([n^2-a,n^2+a]\) at \(t\) still meets \([n^2-2a,n^2+2a]\). Hence \(C\ge M:=C_t(n,a)\) throughout that subinterval, at half-width \(2a\). The integral bound yields

\[
M\tau\le K\cdot 2a\Bigl(\tau+\frac{1+\log n}n\Bigr),
\]

and substituting \(\tau\) gives

\[
C_t(n,a)\le 16K\bigl(n(1+\log n)+a\bigr).
\]

The logarithm is the one in the community estimate (the harmonic sum). The factor \(n\) is structural: the error \((1+\log n)/n\) in an integral over an interval of length \(\asymp a/n^2\), multiplied by the maximal speed \(\asymp n^2\), produces \(n\log n\) independently of how the short interval is chosen. Eigenvalues concentrated in the caps attain speeds of this order under the scaling, so the maximal speed cannot be replaced by a smaller uniform bound. The resulting \(O(n\log n)\) ceiling sits slightly above the Dirichlet–Neumann scale \(\Theta(n)\) and does not reach \(o(n)\).

## What remains open

Nothing in this note rules out \(C_t(n,a)\le C_\varepsilon n^\varepsilon\max(1,a)\) for each fixed \(t\), nor even the absolute bound with \(C_0\). Both are compatible with everything proved here. They are not consequences of the length-Green majorant, of Cauchy estimates on that majorant, of a phase-corrected lower bound for \(D_m\), or of rectangle lattice counts plus an evanescent cap tail. A proof for every \(t\) has to use cancellation between channels, or a repulsion between fast eigenvalues, that is invisible to \(\sum 1/D_m\).
