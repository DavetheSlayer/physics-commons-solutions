# H17 · Sharper explicit upper bounds on the coexistence endpoint from half filling

**Status: partial result.** This sharpens the explicit upper bounds on the coexistence endpoint $d_*$ from [#10312](https://github.com/OpenRSI-Foundation/physics-commons/issues/10312). It does **not** prove that the interval has positive length, which is the open part of H17.

## 0. Setting and what is new

We use the conventions of #10312 ([CRITERION.md](https://github.com/fykuang02/open-problem/blob/65d99b7c7db7b48ea093e345c90954a22463c8b7/problems/PC-4354/H17/submission/CRITERION.md), [ENDPOINT.md](https://github.com/fykuang02/open-problem/blob/65d99b7c7db7b48ea093e345c90954a22463c8b7/problems/PC-4354/H17/submission/ENDPOINT.md)):

- $t=1$, nearest-neighbour hopping, even zero-flux $L\times L$ tori, $V=L^2$, unrestricted spin, centered Hamiltonian $H^c$, $z=U/2$, $w=U-9$, $C=5/w$.
- **Order of limits.** The thermodynamic limit is taken first, at fixed finite $U$ and fixed net hole density $d$. This gives the centered energy per site $e(d)$.
- $d_*$ is the right end of the maximal affine interval of $e$ starting at $d=0$, with $d_*=0$ if there is none.

#10312 proves the comparison

$$E_L(h)\ \ge\ (z-4)h-V\,B(h/V)+\min_{J\ge h}P_L(J),\qquad B(d)=\frac{\min(5+7d,\,7-3d,\,9-9d)}{w},\tag{E3}$$

where $P_L(J)=\min\operatorname{spec}(4J-T_J)$ and $T_J$ is the adjacency matrix of hard-core hopping of $J$ active sites (holes and doubly occupied sites) with all signs dropped. #10312 then bounds $P_L$ from below in two ways:

- a free-fermion row/column bound (E4), cubic in $d$ at small $d$;
- a Poincaré tile bound (E6), $P_L(J)/V\ge(d-1/l^2)/(A_l l^2)$.

At the relevant densities, (E6) is loose by about a factor of 8 compared with the true two-particle box energy.

**What is new here** (Sections 1–3): a lower bound on $P_L$ from exactly certified hard-core-boson energies in finite $l\times l$ boxes. We combine it with #10312's endpoint argument (E3), its Nagaoka trial (E7) and $e(0)\ge-C$, all of which we reuse unchanged (Section 4).

## 1. Box averaging (Lemma 1)

Let $B$ be the open $l\times l$ box and $L\ge l$. For a bond $b=\{x,y\}$ write $k_b=n_x+n_y-(\text{move of one active site across } b \text{ to a vacant site})$ on hard-core configurations. On the torus, $\sum_b(n_x+n_y)=4J$, so $4J-T_J=\sum_{b}k_b$. Put $K_{B}=\sum_{b\subset B}k_b$, a sum over internal bonds only.

A horizontal torus bond is internal to exactly $l(l-1)$ of the $V$ translates $B+\tau$, and the same holds for vertical bonds. Therefore

$$l(l-1)\,(4J-T_J)=\sum_{\tau}K_{B+\tau}.$$

The verifier checks this identity exactly as integer matrices on 7 small cases (Step 0).

## 2. From box energies to a density bound (Lemma 2)

$K_{B+\tau}$ commutes with the number $N_\tau$ of active sites in $B+\tau$. It acts only inside the box, with the configuration outside fixed. Let $E_l(n)$ be the lowest eigenvalue of $K_B$ for $n$ hard-core particles in the box. Let $G_l(n)\le E_l(n)$ be any lower bounds with $G_l(0)=G_l(1)=0$; note $K_B\ge0$. Let $\Phi_l$ be the lower convex envelope of the points $(n/l^2,\,G_l(n)/l^2)$, $0\le n\le l^2$.

For a normalized vector $u$ on $J$-subsets, using $\sum_\tau\langle N_\tau\rangle=l^2J$ and Jensen:

$$\langle u,(4J-T_J)u\rangle\ \ge\ \frac{1}{l(l-1)}\sum_\tau\sum_n p_\tau(n)\,l^2\Phi_l(n/l^2)\ \ge\ V\,\frac{l}{l-1}\,\Phi_l(J/V).$$

So $P_L(J)/V\ge\frac{l}{l-1}\Phi_l(J/V)$ for every even $L\ge l$, with no divisibility condition. $\Phi_l$ is convex, nonnegative, and zero on $[0,1/l^2]$, so it is nondecreasing. Hence

$$P(d):=\max_l\frac{l}{l-1}\Phi_l(d)$$

is a valid nondecreasing replacement for #10312's $P(d)$ in $\min_{J\ge h}$.

## 3. Lower bounds $G_l(n)$

**Lemma 3 ($k$-subsets).** For $2\le k\le n$, $E_l(n)\ge\frac nk E_l(k)$.

*Proof.* As in #10312 (E6), represent a normalized subset vector by a symmetric function $f$ on ordered $n$-tuples of distinct box sites, divided by $\sqrt{n!}$ and extended by zero at collisions. Then $\langle K_B\rangle=\sum_{i=1}^nQ_i(f)$, where $Q_i$ is the gradient form over internal bonds in coordinate $i$. A blocked hop contributes $|f|^2$, which reproduces the diagonal $n_x+n_y$ of $k_b$.

Each $i$ lies in $\binom{n-1}{k-1}$ of the $k$-subsets $S\subset\{1,\dots,n\}$, so
$$\sum_iQ_i=\binom{n-1}{k-1}^{-1}\sum_{|S|=k}\sum_{i\in S}Q_i.$$
Fix the coordinates outside $S$. The slice $\phi(x_S)=f(x_S,\cdot)$ is symmetric and vanishes where it collides with the fixed sites. On that subspace, $\sum_{i\in S}Q_i$ is exactly the $k$-particle form, which is at least $E_l(k)\|\phi\|^2$. Summing over slices and over $S$ gives $\sum_iQ_i\ge\binom nk\binom{n-1}{k-1}^{-1}E_l(k)=\frac nkE_l(k)$. $\square$

**Lemma 4 (rows and columns of the box).** $E_l(n)\ge2l\,\hat f_l(n/l)$.

*Proof.* Here $f_l(j)=\sum_{p<j}(2-2\cos(\pi p/l))$ and $\hat f_l$ is its piecewise-linear interpolation. The horizontal part of $K_B$ is a direct sum over rows and conserves the row counts. On an open row, hard-core particles with this operator are free fermions by Jordan–Wigner. Their one-body matrix is the Neumann Laplacian of the path, with eigenvalues $2-2\cos(\pi p/l)$, $p=0,\dots,l-1$. So a row with $j$ particles costs at least $f_l(j)$. Since $f_l$ is convex, Jensen bounds the sum over rows below by $l\hat f_l(n/l)$, and the columns are the same. $\square$

In exact arithmetic the verifier uses the following minorant of each increment: $4(x-x^3/6)^2$ with $x=\tfrac{333}{106}\,p/(2l)$. This is valid because $\pi>333/106$, $\sin$ is increasing on $[0,\pi/2]$, and $\sin x\ge x-x^3/6\ge0$ there. The increments are then replaced by their nondecreasing minorant $\min_{q\ge p}$, so that convexity still holds.

**Lemma 5 (Collatz–Wielandt certificates).** $K_B$ on $k$-particle configurations is a symmetric matrix with off-diagonal entries $0$ or $-1$. For any entrywise positive $v$, applying Collatz–Wielandt to $cI-K_B$ gives

$$E_l(k)\ \ge\ \min_i\frac{(K_Bv)_i}{v_i}.$$

The certificates `certs/box_l{l}_k{k}.bin` store an untrusted 32-bit integer vector on $D_4$ orbit representatives. The verifier expands it over all configurations and evaluates every ratio in exact integers. It then rounds the minimum down to a multiple of $10^{-12}$. This certifies 40 values $e_k(l)\le E_l(k)$:

- $l=4$: $k\le8$;
- $l=5$: $k\le8$;
- $l=6$: $k\le6$;
- $l=7,8$: $k\le4$;
- $l=9$–$12$: $k\le3$;
- $l=14,\dots,32$: $k=2$.

For example, $e_2(5)\ge0.148068712$. The floating-point eigenvalue is $0.14806871723$, so the certificates lose under $10^{-7}$ relative.

We set $G_l(n)=\max\big(e_n(l),\ \max_{k}\tfrac nk e_k(l),\ \text{Lemma 4}\big)$ for $n\ge2$, using whichever terms are available.

## 4. Endpoint exclusion (from #10312, with the new $P$)

Let $x=\sqrt{C/(2\pi)}$, so that $x\le\pi/4$ for $U\ge16$. Suppose $x\le d\le d_*$. Affinity on $[0,d_*]$ gives $e(d)=(1-d/x)e(0)+(d/x)e(x)$. The coefficient of $e(0)$ is $\le0$, so we can use $e(0)\ge-C$; together with the polarized trial $e(x)\le(z-4)x+2\pi x^2$ (#10312 (E7)):

$$e(d)\le(z-4)d+C(d/x-1)+2\pi dx.$$

By (E3) with Lemma 2, $e(d)\ge(z-4)d-B(d)+P(d)$. Hence

$$\frac{P(d)}{d}\ \le\ \lambda(d):=2\sqrt{\frac{10\pi}{w}}+\frac{\min(7,\,2/d-3,\,4/d-9)}{w}.\tag{E1'}$$

A strict violation of (E1') at some $d\ge x$ proves $d_*<d$. At fixed $d$, $\lambda(d)$ decreases in $U$ (#10312, §4), so a violation at $U_d$ holds for all $U\ge U_d$.

The verifier checks each violation exactly, using $\pi<355/113$. It requires $y=P(d)/d-\min(\cdot)/w>0$ and $y^2>40\cdot\frac{355}{113}/w$, together with $U\ge16$ and $d^2\ge 5\cdot106/(2\cdot333\,w)$, which gives $d\ge x$ because $\pi>333/106$.

## 5. Theorem

**Theorem.** Consider the 2D Hubbard model as in Section 0, with $t=1$ and the thermodynamic limit taken first at fixed $U$ and fixed net hole density. Let $d_*$ be the right endpoint of the maximal affine interval of $e$ starting at half filling ($d_*=0$ if there is none). Then for each row $(d,U_d)$ of the first table below, $d_*<d$ for **every** $Uge U_d$. For each row $(U,d_U)$ of the second table, $d_*<d_U$ at that $U$, and so for every larger $U$ as well, by the monotonicity in Section 4. Here $U_d$ is the smallest integer at which the exact check of (E1') succeeds.

| $d_*<d$ for all $U\ge$ | this work | #10312 |
|---|---:|---:|
| $d=2/5$ | 111 | 144 |
| $d=1/4$ | 385 | 825 |
| $d=1/5$ | 706 | 1951 |
| $d=1/8$ | **2607** | 12220 |
| $d=1/10$ | 4351 | 29537 |
| $d=1/20$ | 32691 | 466431 |
| $d=1/30$ | 107652 | – |
| $d=1/50$ | 430502 | – |
| $d=1/100$ | 2707802 | – |
| $d=1/200$ | 38328073 | – |

| fixed $U$ | $d_*<$ (this work) | best from #10312's table |
|---|---:|---:|
| $10^3$ | 0.17495 | 1/4 |
| $10^4$ | 0.07675 | 1/5 |
| $10^5$ | 0.03395 | 1/10 |
| $10^6$ | 0.01400 | 1/20 |
| $10^7$ | 0.00830 | 1/20 |
| $10^8$ | 0.00330 | 7/500 = 0.014 |
| $10^9$ | 0.00140 | 7/500 |
| $10^{10}$ | 0.00110 | 0.0017 |

The exact rational values are in `h17_certificate.json`. At fixed density the coupling thresholds drop by a factor of 1.3 at $d=2/5$, 4.7 at $d=1/8$, and 14 at $d=1/20$. At fixed $U$ between $10^5$ and $10^8$ the endpoint bound is 3–6× smaller.

## 6. Scope and honest assessment

- **Not covered.** This is an *upper* bound on $d_*$. Positivity of $d_*$, which is actual phase separation, stays open in this work. The asymptotic statement $d_*=O((\log U)/\sqrt U)$ of #10312 is not improved: the box sizes are finite, and the dropped signs make holes bosons, which inherently costs the logarithm. At $U=10^{12}$, #10312's row ($97/500000$) is better than anything here.
- **Distance to the conjectured truth.** Goel's preprint (not used here) asserts $U^{1/2}d_*\to2\rho_*\approx0.863$. At $U=10^8$ that is $8.6\times10^{-5}$, and our bound is about 40× larger. Closing this gap needs fermionic or spin information about the holes, which the sign-dropping comparison (E3) discards.
- **Rigor.** Everything the theorem uses is checked in exact integer or rational arithmetic in Python 3 stdlib. Floating point appears only in (i) the untrusted generator `gen_certs.py`, which needs numpy and scipy and is not needed to verify, and (ii) the search for candidate grid densities in Step 3b, each of which is then checked exactly.
- **Dependencies.** The comparison (E3), the trial (E7), $e(0)\ge-C$ and the thermodynamic preliminaries are taken from #10312, an accepted Grade B result. Lemmas 1–5 are new here, and Lemma 1 is checked by machine.

## 7. Exactly what is new relative to #10312 and #10623

- **#10312** (accepted, Grade B). We keep its comparison (E3), its Nagaoka trial (E7), its bound $e(0)\ge-C$, its endpoint argument (Section 4) and its definitions unchanged. The only change is the lower bound on the hard-core kinetic correction $P_L(J)/V$. #10312 uses $\max\{\text{(E4)},\text{(E6)}\}$; we use $\max_l\frac{l}{l-1}\Phi_l$ from certified finite-box energies (Lemmas 1–5). At $d=1/8$ this raises $P(d)/d$ from $4(1-\sin(\pi/8)/(\pi/8))\approx0.102$ to $0.2226$. Every finite threshold row of #10312 with $U\le10^{10}$ is improved: $U_d$ drops by a factor of 1.3 to 14, and $d_*$ at fixed $U$ drops by a factor of 1.5 to 6. Four new density rows are added, down to $d=1/200$. A side benefit: Lemma 2 holds for every $L\ge l$, so it needs no divisibility of $L$ by $l$ and no subsequence argument. Not improved: the asymptotic rate $O((\log U)/\sqrt U)$, #10312's $U=10^{12}$ row, and its charge-concentration result (E8)/(F2), which we do not touch.
- **#10623** (accepted). It proves a sharp long-wavelength charge-amplitude formula and a dilute-hole criterion for coexistence. It gives no explicit endpoint bound and proves no positivity. This work neither uses nor improves #10623. The two results are complementary: #10623 says what a positive coexistence interval would look like, and this work narrows how long such an interval starting at half filling can be.
- **Open part of H17.** Positivity $d_*>0$, i.e. actual phase separation at large finite $U$, is **not** proved here. Hence the label *partial result*.
