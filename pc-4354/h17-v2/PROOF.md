# H17 v2 · Capacity bounds for hard-core holes: asymptotic constant $21.4\to0.446$ and sharper small-density endpoints

**Status: partial result.** Like [#10312](https://github.com/OpenRSI-Foundation/physics-commons/issues/10312) and our [#15541](https://github.com/OpenRSI-Foundation/physics-commons/issues/15541) (folder [`../h17/`](../h17/)), this gives **upper** bounds on the coexistence endpoint $d_*$. It does **not** prove $d_*>0$, which is the open part of H17.

## 0. Setting and what is new

Conventions are those of #10312 and of [`../h17/PROOF.md`](../h17/PROOF.md): $t=1$, even zero-flux $L\times L$ tori, $V=L^2$, unrestricted spin, centered Hamiltonian, $w=U-9$, $C=5/w$, $x=\sqrt{C/2\pi}$. The thermodynamic limit is taken first at fixed $U$ and fixed net hole density $d$. $d_*$ is the right end of the maximal affine interval of the energy per site starting at $d=0$, with $d_*=0$ if there is none.

**What we reuse.** From #10312, unchanged: the comparison (E3) with hard-core hopping, the polarized trial (E7), $e(0)\ge-C$ and the endpoint argument. From #15541 (Lemmas 1–3 and Section 4 of `../h17/PROOF.md`): for every $l\ge2$,
$$P_L(J)/V\ \ge\ \tfrac{l}{l-1}\,\Phi_l(J/V),\qquad P(d):=\max_l \tfrac{l}{l-1}\Phi_l(d),$$
where $\Phi_l$ is the lower convex envelope of $(n/l^2,\,G_l(n)/l^2)$ for any lower bounds $G_l(n)\le E_l(n)$ on the $n$-particle hard-core box energy, with $G_l(0)=G_l(1)=0$. We also reuse the $k$-subset lemma $E_l(n)\ge\frac nkE_l(k)$, and the endpoint test

$$x\le d\le d_*\ \Longrightarrow\ \frac{P(d)}{d}\le\lambda(d):=2\sqrt{\frac{10\pi}{w}}+\frac{\min(7,\,2/d-3,\,4/d-9)}{w}.\tag{E1'}$$

**What is new.** #15541 had certified values of $E_l(n)$ only for $l\le32$ and $n\le8$, so it could not reach small $d$, and it did not improve the asymptotic rate. Here:

- **Theorem A:** a lower bound on $E_l(n)$ for **every** box size $l$, by a resolvent (Krein) argument plus Cauchy–Schwarz. For $n=2$ it is within about 7% of the exactly certified values. It has the sharp dilute two-dimensional form $4\pi\binom n2/(l^2\ln l)$.
- **Lemma 7:** an elementary closed-form version valid for all $l$.
- **Theorem B:** $\limsup_{U\to\infty}\sqrt U\,d_*/\ln U\le\frac14\sqrt{10/\pi}\approx0.446$. #10312's bound (E2) gives $12\sqrt{10/\pi}\approx21.4$.
- **Theorem C:** a fully explicit threshold $U_d$ for every $d\le1/545$.
- **Theorem D:** exactly verified tables. These improve #15541 for $d\le1/100$ and #10312's $U=10^{10}$ and $U=10^{12}$ rows.

## 1. Theorem A (capacity bound)

Let $B$ be the open $l\times l$ box and $n\ge2$. As in the proof of Lemma 3 of #15541, $E_l(n)$ is the minimum of $\langle f,Mf\rangle/\|f\|^2$ over symmetric $f$ on $B^n$ that vanish on the collision set $S=\bigcup_{i<j}S_{ij}$, where $S_{ij}=\{x_i=x_j\}$. Here $M=\sum_{i=1}^n L^{(i)}$, and $L^{(i)}$ is the Neumann Laplacian of the $l\times l$ grid acting on coordinate $i$: the form $\sum_{\text{internal bonds}}|f(\dots x\dots)-f(\dots y\dots)|^2$. A hop onto an occupied site contributes $|f|^2$, which is the hard-core diagonal. Dropping symmetry can only lower the minimum, so $E_l(n)\ge\lambda_1$, the lowest eigenvalue of the principal submatrix $M_{S^c}$.

Put $\varepsilon_p=2-2\cos(\pi p/l)$ for $p=0,\dots,l-1$, and

$$S_l(\lambda)=\sum_{(p,q)\in\{0,\dots,l-1\}^2\setminus\{(0,0)\}}\frac{1}{2(\varepsilon_p+\varepsilon_q)-\lambda}.$$

**Theorem A.** If $0<\lambda<\varepsilon_1$ and $\lambda\,S_l(\lambda)\le\binom n2$, then $E_l(n)\ge\lambda$.

*Proof.*

1. **Spectrum of $M$.** The normalized Neumann cosines $\psi_p(x)\propto\cos(\pi p(x+\frac12)/l)$ diagonalize the path Laplacian with eigenvalues $\varepsilon_p$. Products $\Psi_k=\prod_{i}\psi_{p_i}(x_i^{(1)})\psi_{q_i}(x_i^{(2)})$ diagonalize $M$ with eigenvalues $\mu_k=\sum_i(\varepsilon_{p_i}+\varepsilon_{q_i})$. The kernel is the constants, $\Psi_0=l^{-n}$, and every other eigenvalue is $\ge\varepsilon_1$.

2. **Resolvent equation.** Let $f\ne0$ vanish on $S$ with $M_{S^c}f=\lambda_1f$. Suppose $\lambda_1<\lambda$; then $0<\lambda_1<\varepsilon_1$, so $M-\lambda_1$ is invertible. We have $(M-\lambda_1)f=g$ with $g$ supported on $S$, and $g\ne0$. Restricting $f=(M-\lambda_1)^{-1}g$ to $S$ gives $[(M-\lambda_1)^{-1}]_{SS}\,g=0$. Write $(M-\mu)^{-1}=-\frac{1}{\mu N}\mathbf 1\mathbf 1^{\!\top}+R_\mu$, where $N=l^{2n}$ and $R_\mu=\sum_{k\ne0}\Psi_k\Psi_k^{\!\top}/(\mu_k-\mu)$.

3. **Reduction to one scalar equation.** For $0\le\mu<\varepsilon_1$, the block $(R_\mu)_{SS}$ is positive definite. If $g^\top Rg=0$, then $g$ is orthogonal to every nonconstant eigenvector, so $g$ is constant; a constant supported on $S\ne B^n$ is $0$. Hence $g=c\,R_{\lambda_1}^{-1}\mathbf 1_S$ with $c\ne0$, and taking $\mathbf 1^\top$ gives $h(\lambda_1)=0$, where $h(\mu)=\mu N-\mathbf 1_S^\top (R_\mu)_{SS}^{-1}\mathbf 1_S$. As $\mu$ grows, $R_\mu$ increases in the Loewner order, so $R_\mu^{-1}$ decreases. Hence $h$ is strictly increasing, and $h(\lambda)>0$.

4. **Cauchy–Schwarz with a weighted trial charge.** For any $u$ supported on $S$, $(\mathbf 1_S^\top u)^2\le(u^\top Ru)(\mathbf 1_S^\top R^{-1}\mathbf 1_S)$. So $h(\lambda)\le0$ whenever $\lambda N\,u^\top R_\lambda u\le(\mathbf 1_S^\top u)^2$. Take $u=\sum_{i<j}\mathbf 1_{S_{ij}}$. Then $\mathbf 1_S^\top u=\sum_{i<j}|S_{ij}|=\binom n2 l^{2n-2}$.

5. **Lemma 6 (overlaps).** $\langle\Psi_k,\mathbf 1_{S_{ij}}\rangle$ factorizes over the two directions and the particles. It equals $l^{\,n-2}$ if particles $i$ and $j$ carry the same mode $(p,q)$ and every other particle carries $(0,0)$, and $0$ otherwise. This uses $\sum_x\psi_p\psi_{p'}=\delta_{pp'}$ and $\sum_x\psi_p=\sqrt l\,\delta_{p0}$. For $k\ne0$, at most one pair has a nonzero overlap: two different pairs would force every particle into $(0,0)$. Such a mode has $\mu_k=2(\varepsilon_p+\varepsilon_q)$. Hence $u^\top R_\lambda u=\binom n2 l^{2n-4}S_l(\lambda)$.

6. **Conclusion.** The condition in step 4 becomes $\lambda S_l(\lambda)\le\binom n2$. So under the hypothesis $h(\lambda)\le0$, which contradicts step 3. Therefore $\lambda_1\ge\lambda$. $\square$

**Computing $S_l(\lambda)$.** The verifier sums the $p=0$ row directly. For $p\ge1$ it uses the closed form with $2\cosh\theta=z_p:=2+\varepsilon_p-\lambda/2>2$:
$$\sum_{q=0}^{l-1}\frac{1}{z-2\cos(\pi q/l)}=\frac12\Big(\frac{l\coth(l\theta)}{\sinh\theta}+\frac1{z-2}-\frac1{z+2}\Big).$$
This is the Neumann specialization of $\sum_{q=0}^{N-1}(\cosh t-\cos\frac{2\pi q}{N})^{-1}=N\coth(Nt/2)/\sinh t$, with $N=2l$. All operations use outward-rounded intervals (mpmath `iv`, 96 bits), and the verifier checks $\lambda<\varepsilon_1$ and $\lambda S_l(\lambda)\le\binom n2$. The closed form was also cross-checked against direct double sums.

Values (certified, rounded down; the v1 Collatz–Wielandt values from #15541 in brackets):

| $l$ | $n=2$ | $n=3$ | $n=4$ |
|---|---:|---:|---:|
| 6 | 0.0881 [0.0978] | 0.2207 [0.3103] | 0.2679 [0.6518] |
| 12 | 0.01860 [0.02044] | 0.04922 [0.06433] | 0.06815 |
| 32 | 0.002160 [0.002325] | 0.005959 | 0.009631 |
| 256 | $2.479\times10^{-5}$ | $7.121\times10^{-5}$ | $1.313\times10^{-4}$ |

When the constraint $\lambda<\varepsilon_1$ binds, the bound saturates just below $\varepsilon_1$, as for $l=6$, $n=4$. It is weakest at small $l$ and large $n$, where the certificates of #15541 remain better. Both are used.

## 2. Lemma 7 (an all-$l$ closed form)

**Lemma 7.** For every $l\ge2$,
$$\frac{l^2}{2\pi^2}(\ln l-1)\ \le\ S_l(0)\ \le\ \frac{l^2}{4\pi}\,(\ln l+c_*),\qquad c_*=\pi+\ln\tfrac4\pi+\pi\kappa<3.49,$$
where $\kappa=\sum_{p\ge1}\frac{1}{p(e^{3.5252p}-1)}<0.0308$. Consequently, if $\binom n2<\frac{4}{\pi^2}(\ln l-1)$, then
$$E_l(n)\ \ge\ \frac{4\pi\binom n2}{l^2\big(\ln l+c_*+\frac\pi2\binom n2\big)}.$$

*Proof.*

1. **Splitting off the axis rows.** Split off the $p=0$ row and use the identity $\sum_{q=1}^{l-1}\csc^2\frac{\pi q}{2l}=\frac{2(l^2-1)}{3}$, which follows from $\sum_{q=1}^{m-1}\csc^2\frac{\pi q}m=\frac{m^2-1}3$. With the closed form above at $\lambda=0$ (so $\sinh(\theta_p/2)=\sin\alpha_p$, where $\alpha_p=\frac{\pi p}{2l}$), this gives
$$S_l(0)\le\frac{l^2-1}8+\frac l4\sum_{p=1}^{l-1}\frac{\coth(l\theta_p)}{\sinh\theta_p}.$$

2. **Bounding $\coth$ and $\sinh$.** We have $\sinh\theta_p=2\sin\alpha_p\sqrt{1+\sin^2\alpha_p}\ge2\sin\alpha_p$. Also $l\theta_p=2l\,\mathrm{asinh}(\sin\alpha_p)\ge2\,\mathrm{asinh}(1)\,p\ge1.7626p$, by concavity of asinh and $\sin\alpha\ge 2\alpha/\pi$. So $\coth(l\theta_p)\le1+2/(e^{3.5252p}-1)$.

3. **The csc sum.** $\csc$ is decreasing on $(0,\pi/2]$, so $\sum_{p=1}^{l-1}\csc\alpha_p\le l+\int_1^l\csc\frac{\pi x}{2l}\,dx\le l+\frac{2l}\pi\ln\frac{4l}\pi$. Collecting terms gives the upper bound.

4. **Lower bound.** Use $\sin y\le y$ and compare the interior lattice sum with $\int_{[1,l]^2}\frac{dx\,dy}{x^2+y^2}\ge\ln l-1$.

5. **The consequence.** Every mode in $S_l$ has $2(\varepsilon_p+\varepsilon_q)\ge2\varepsilon_1$, so $S_l(\lambda)\le S_l(0)/(1-\lambda/2\varepsilon_1)$. Also $\varepsilon_1\ge4/l^2$, so $1/(2\varepsilon_1)\le l^2/8$. The displayed $\lambda$ therefore satisfies $\lambda S_l(\lambda)\le\binom n2$. It satisfies $\lambda<\varepsilon_1$ because $\binom n2<2\varepsilon_1S_l(0)$, which follows from the lower bound and the hypothesis. Apply Theorem A. $\square$

The verifier checks $c_*<3.49$ and $\kappa$ in interval arithmetic. As sanity checks (not part of the proof), direct float sums give $4\pi S_l(0)/l^2-\ln l\le2.05$ for $l\le3000$, and the true constant tends to about $2.05$.

## 3. Theorem B (asymptotic constant)

**Theorem B.** $\displaystyle\limsup_{U\to\infty}\frac{\sqrt U\,d_*(U)}{\ln U}\ \le\ \frac14\sqrt{\frac{10}{\pi}}=0.44603\ldots$

For comparison, #10312's (E2), $d_*\le12\lambda(1+\frac2\pi+\frac1\pi\log\frac2\lambda)$ with $\lambda\sim2\sqrt{10\pi/U}$, gives $\limsup\le12\sqrt{10/\pi}\approx21.41$. #15541 did not improve the rate.

*Proof.*

1. **Choosing $n$ and $l$.** For small $d$ put $n=\lfloor(\ln\frac1d)^{1/4}\rfloor$, $N=2n+1$ and $l=\lceil\sqrt{n/d}\rceil$. Then $\binom N2\le3n^2=o(\ln l)$, so Lemma 7 applies for every $m\le N$ once $d$ is small. Since its bound is increasing in $\binom m2$ inside the denominator, $G_l(m)\ge\binom m2E_N$ for $2\le m\le N$, where $E_N=4\pi/(l^2(\ln l+c_*+\frac\pi2\binom N2))$. By the $k$-subset lemma, $G_l(m)\ge\frac mN\binom N2E_N=mnE_N$ for $m>N$.

2. **A convex minorant.** The sequence $\varphi(m)=\binom m2E_N$ for $m\le n$, and $\varphi(m)=\binom n2E_N+(m-n)nE_N$ for $m\ge n$, is convex and lies below these bounds. For $n\le m\le N$ use $\binom m2-\binom n2\ge(m-n)n$; for $m\ge N$, $\varphi(m)=mnE_N-\binom{n+1}2E_N$. Hence $\Phi_l(n/l^2)\ge\binom n2E_N/l^2$. Since $\Phi_l$ is nondecreasing and $n/l^2\le d$,
$$\frac{P(d)}d\ \ge\ \frac{\binom n2\,4\pi}{l^4d\,(\ln l+c_*+\frac\pi2\binom N2)}\ =\ \frac{4\pi d}{\ln(1/d)}\,(1-o(1)),$$
using $l^4d\le\frac{n^2}{d}(1+\sqrt{d/n})^4$, $\ln l=\frac12\ln\frac1d\,(1+o(1))$ and $n\to\infty$.

3. **Contradiction.** Suppose $\kappa_0>\frac14\sqrt{10/\pi}$ and $d_*(U)\ge d:=\kappa_0\ln U/\sqrt U$ along a sequence $U\to\infty$. For large $U$ we have $x\le d\le d_*$, so (E1') applies at $d$. Its left side is $\ge4\pi d/\ln(1/d)\,(1-o(1))=8\pi\kappa_0/\sqrt U\,(1-o(1))$. Its right side is $\le2\sqrt{10\pi/w}+7/w=2\sqrt{10\pi}/\sqrt U\,(1+o(1))$. Since $8\pi\kappa_0>2\sqrt{10\pi}$, this is a contradiction. $\square$

**Remark (limit of the method; not proved here).** For the dilute 2D hard-core Bose gas the energy density is $4\pi\rho^2/\ln(1/\rho)\,(1+o(1))$ (Schick 1971; a rigorous continuum proof is by Lieb and Yngvason 2001). If the lattice analogue holds, which we expect but do not prove, then no lower bound on $P_L$ can beat $4\pi d^2/\ln(1/d)$. In that case $0.446$ is the best constant obtainable through the comparison (E3) with (E7) and $e(0)\ge-C$. Removing the logarithm, towards the Nagaoka-droplet scale $d_*\sim0.86/\sqrt U$, needs fermionic or spin information about the holes that (E3) discards.

## 4. Theorem C (explicit threshold for all small $d$)

**Theorem C.** For every $0<d\le1/545$: $d_*<d$ for all $U\ \ge\ 9+14.47\,\big(\ln\tfrac1d+10.875\big)^2/d^2$.

*Proof.* Take $n=2$ and $l=\lceil\sqrt{2/d}\rceil\ge34$. Lemma 7 applies with $\binom22=1<\frac4{\pi^2}(\ln 33-1)$, so $E:=4\pi/(l^2(\ln l+c_*+\pi/2))\le E_l(2)$. By the $k$-subset lemma, $G_l(m)\ge\frac m2E$, so the line through $(1/l^2,0)$ with slope $E/2$ lies below every point and $\Phi_l(d)\ge\frac E2(d-l^{-2})$. With $s=l^2d\in[2,(\sqrt2+\sqrt d)^2]\subset[2,2.123]$, $(1-1/s)/s\ge(1-1/2.123)/2.123$, and $\ln l\le\frac12\ln\frac{2.123}d$, we get
$$\frac{P(d)}d\ \ge\ \frac{3.1310\,d}{\ln(1/d)+10.875}.$$
For $w\ge100$, $\lambda(d)\le(1+\eta)\,2\sqrt{10\pi/w}$ with $\eta=7/(2\sqrt{1000\pi})<0.06245$. So (E1') fails strictly once $w>40\pi(1+\eta)^2/(P(d)/d)^2$, which the stated condition implies since $40\pi(1.06245)^2/3.1310^2<14.47$. The condition also gives $w\ge100$ and $d\ge x$. $\square$

Every numerical constant here is checked in interval arithmetic by the verifier (Step 4). Inverting, Theorem C gives $d_*\le(1.91+o(1))\ln U/\sqrt U$ with an explicit non-asymptotic form. Theorem B sharpens the constant to $0.446$.

## 5. Theorem D (exact tables)

$P(d)$ uses the 40 Collatz–Wielandt values of #15541 (re-certified) together with 397 Theorem-A values for $l\in[4,2000]$, $n\le6$. For $l\le32$ the hull is #15541's, including its free-fermion rows. For $l>32$ we use points $n\le n_{\max}$, and above that $G_l(n)=\sigma n$ with $\sigma=\max_kG_l(k)/k$, which is valid by the $k$-subset lemma; collinear points add nothing to the hull. Every row is a strict exact violation of (E1'), with $\pi<355/113$, $d\ge x$ and $U\ge16$. Each $U_d$ is minimal for this $P$: it violates at $U_d$ and not at $U_d-1$.

| $d_*<d$ for all $U\ge$ | **this work** | #15541 | #10312 |
|---|---:|---:|---:|
| $d\ge1/50$ rows | unchanged | 111 … 430502 | |
| 1/100 | **2527985** | 2707802 | – |
| 1/200 | **10911933** | 38328073 | – |
| 1/500 | **82824071** | 313994902 | – |
| 1/1000 | **427870566** | 149669555064 | – |
| 1/2000 | **1936086658** | – | – |
| 1/5000 | **13648287202** | – | – |
| 1/10000 | **59709655163** | – | – |

| fixed $U$ | **$d_*<$ (this work)** | #15541 | #10312 |
|---|---:|---:|---:|
| $10^3$–$10^6$ | unchanged (0.17495, 0.07675, 0.03395, 0.014) | same | |
| $10^7$ | **0.005235** | 0.0083 | 1/20 |
| $10^8$ | **0.001833** | 0.0033 | 0.014 |
| $10^9$ | **0.0006726** | 0.0014 | 0.014 |
| $10^{10}$ | **0.0002301** | 0.0011 | 0.0017 |
| $10^{11}$ | **7.838e-5** | – | 0.0017 |
| $10^{12}$ | **2.665e-5** | – | 1.94e-4 |

(In the fixed-$U$ table, values for $U\le10^6$ are those of #15541; the v2 verifier recomputes them at 4-significant-digit resolution, for example $0.07673$ at $U=10^4$, a difference of rounding only.) Exact rationals are in `h17v2_certificate.json`. At $U=10^{12}$ the endpoint bound is 7.3 times smaller than #10312's, and at $U=10^{10}$ it is 7.4 times smaller.

## 6. Verification

`python3 pc-4354/h17-v2/verify_h17_v2.py --jobs 2` (Python 3 plus mpmath; about 2 minutes, under 0.3 GB RAM) runs these steps:

1. Re-certifies the 40 box bounds of #15541 with its exact-integer Collatz–Wielandt code from `../h17/`. With `--reuse-v1` it takes them from `../h17/h17_certificate.json` instead.
2. Certifies the Theorem-A values in interval arithmetic.
3. Builds exact rational hulls and checks every row exactly.
4. Checks the constants of Lemma 7 and Theorem C in interval arithmetic.
5. Compares everything with `h17v2_certificate.json`.

Floating point appears only in untrusted searches for candidates, which are then checked exactly or with intervals. As a sanity check, each Theorem-A value with $l\le32$ lies below the corresponding exact Collatz–Wielandt value.

## 7. Scope and honest assessment

- **Not proved:** $d_*>0$ (actual phase separation). The logarithm in the rate is not removed: with the bosonic comparison (E3) it is intrinsic (Remark in Section 3). Our asymptotic bound is $0.446\ln U/\sqrt U$, against the Nagaoka-droplet heuristic $\approx0.86/\sqrt U$.
- **Unchanged:** the rows with $d\ge1/50$ or $U\le10^6$. They are limited by small-box certificates, not by Theorem A.
- **Dependencies:** #10312, accepted at Grade B, for (E3), (E7), $e(0)\ge-C$ and the endpoint argument. #15541, accepted, for Lemmas 1–3 and the box certificates. Theorem A, Lemma 7 and Theorems B–D are new here.
- **Goel's preprint** (v2, December 29, 2026) is not used, and it is not audited here.
- Not formalized in Lean.
