# PC-4354 Block H16 (part 3): no pair order at half filling, given a charge gap

## 0. Summary

Block H16 ("The parent state at half filling") asks for three separate statements: Néel order, a charge gap at smaller U, and **absence of pair order**. Charge gaps are already proved (#5875, #6406, #9152, #10622, #14701). No accepted result covers the third statement, and #9152 says explicitly that it "does not establish ... absence of pair order".

This note proves that third statement whenever a two-charge gap is available. In every half-filled ground state, the d-wave pair correlation $P_L$ of the block, and in fact every nearest-neighbour singlet pair correlation at every momentum, is at most $C(U)/L^2$. Here $C(U)$ is an explicit constant. Combined with the accepted charge gaps, this gives:

* **all $L\ge4$, arbitrary complex hopping $|t_{ij}|=t$ (any flux), $U\ge14.62t$** (input: #14701):
  $P_L(q)\le 45.48/L^2$ at $U=14.62t$, $\le 8.72/L^2$ at $U=20t$, and $\le 2.60/L^2$ as $U\to\infty$;
* **even $L\ge4$, uniform real hopping, $U\ge11.9t$** (input: #10622 T1): $P_L(q)\le 65.8/L^2$;
* **all $L\ge4$, uniform real hopping, $U\ge12t$** (input: #10622 T3): $P_L(q)\le 78.83/L^2$.

So $A=2\limsup_L\sqrt{P_L}=0$ and there is no long-range d-wave (or extended-s, or finite-momentum) nearest-neighbour singlet pair order in any ground state in these regimes. The $1/L^2$ decay is the scaling of uncorrelated electrons.

**What is new and what is not.** The mechanism is a standard variational (double-commutator) argument: long-range pair order would supply low-energy states with two more or two fewer electrons, which a charge gap forbids. We do not claim the technique as new. The contribution is a complete, explicit-constant, rigorous version on the torus with arbitrary hopping phases. Combined with the certified gaps, it gives the first result on the third H16 statement.

## 1. Setting

$\Lambda_L=(\mathbb Z/L\mathbb Z)^2$ with $L\ge4$ (the conditional Theorem 1 only needs $L\ge3$):
$$H=\sum_{i,j,\sigma}h_{ij}c^\dagger_{i\sigma}c_{j\sigma}+\frac U2\sum_i(n_i-1)^2,$$
$h$ Hermitian, supported on nearest-neighbour bonds, $|h_{ij}|\le t$ (this includes $h_{ij}=-t_{ij}$, $|t_{ij}|=t$, arbitrary Peierls phases). $Q=\sum_i(n_i-1)$, and $E(q)$ is the ground energy in the sector $Q=q$. This is exactly the convention of #14701 and #5875. #10622 uses $H'-\mu N$ with $\mu=U/2$, which differs from $H$ by a constant, so its $E_0(V+q)-E_0(V)$ is our $E(q)-E(0)$.

Pair field of the block: $\Delta_x=(4\sqrt2)^{-1}\sum_e\eta_e(c_{x\uparrow}c_{x+e\downarrow}-c_{x\downarrow}c_{x+e\uparrow})$. For momentum $q$ set $D_q=L^{-2}\sum_xe^{iq\cdot x}\Delta_x$ and
$$P_L(q)=\langle D_q^\dagger D_q\rangle=L^{-4}\sum_{x,y}e^{iq\cdot(y-x)}\langle\Delta_x^\dagger\Delta_y\rangle ,$$
so $P_L(0)=P_L$ is the block's quantity. With the singlet bond operator $b_{xy}=c_{x\uparrow}c_{y\downarrow}+c_{y\uparrow}c_{x\downarrow}=b_{yx}$, each bond $\{x,y\}$ occurs in $\Delta_x$ and $\Delta_y$ with the same $\eta$, so
$$D_q=\frac{1}{2\sqrt2\,L^2}\,\pi(F),\qquad \pi(F):=\sum_{i,j}F_{ij}c_{i\uparrow}c_{j\downarrow},\qquad F_{xy}=F_{yx}=w_b:=\eta_b\tfrac{e^{iq\cdot x}+e^{iq\cdot y}}2 .$$
$F$ is symmetric with zero diagonal, at most 4 entries per row, each of modulus $\le1$. Hence
$\|F\|_2^2=\sum|F_{ij}|^2\le4L^2$, every row and column has 2-norm $\le2$, and $\|F\|_{op}\le4$ (Schur test). Everything below holds for **any** symmetric nearest-neighbour $F$ with $|w_b|\le1$ (so for all bond form factors, e.g. extended-s).

## 2. Theorem 1 (conditional)

*Let $L\ge3$, $U\ge0$, $|h_{ij}|\le t$, and suppose $E(\pm2)-E(0)\ge 2g>0$. Then for every normalized $\psi$ in the ground eigenspace of the sector $Q=0$, every $q$, and every $F$ as above,*
$$P_L(q)\;\le\;\frac{1}{L^2}\Bigl(\frac{12t+\tfrac92U}{4g}+\frac14\Bigr).$$
*By linearity the same bound holds for every density matrix supported on that eigenspace.*

**Proof.** Write $D=D_q$, $p=\langle D^\dagger D\rangle$, $p'=\langle DD^\dagger\rangle$, $E_0=E(0)$, $H\psi=E_0\psi$. Since $D\psi\in\{Q=-2\}$ and $D^\dagger\psi\in\{Q=+2\}$,
$$\langle D^\dagger(H-E_0)D\rangle\ge(E(-2)-E_0)\,p,\qquad \langle D(H-E_0)D^\dagger\rangle\ge(E(2)-E_0)\,p'.$$
The sum of the left sides equals $\langle\psi,K\psi\rangle$ with $K=[D^\dagger,[H,D]]$. Expanding, $K=D^\dagger HD-D^\dagger DH-HDD^\dagger+DHD^\dagger$, and $\psi$ is an eigenvector. So $2g(p+p')\le\langle K\rangle\le\|K\|$. With $p'=p+\langle C\rangle$, $C=[D,D^\dagger]$:
$$p\le\frac{\|K\|}{4g}+\frac{\|C\|}{2}.$$
It remains to show $\|C\|\le\frac1{2L^2}$ and $\|K\|\le(12t+\tfrac92U)/L^2$. Both follow from Section 3 and $K=(8L^4)^{-1}K_B$, $K_B=[\pi(F)^\dagger,[H,\pi(F)]]$, $C=(8L^4)^{-1}[\pi(F),\pi(F)^\dagger]$. $\square$

## 3. Operator identities and norm bounds

Notation: $d\Gamma(M)=\sum_{\sigma}\sum_{l,j}M_{lj}c^\dagger_{l\sigma}c_{j\sigma}$, $\|\cdot\|_1$ trace norm, $\|\cdot\|_2$ Hilbert–Schmidt norm. Two facts are used: $\|d\Gamma_\sigma(M)\|\le\|M\|_1$ (from the singular value decomposition, since $\|a^\dagger_ua_v\|\le1$), and $\|XY\|_1\le\|X\|_2\|Y\|_2$.

**(I1)** For symmetric $A,G$: $[\pi(A),\pi(G)^\dagger]=\mathrm{Tr}(M)-d\Gamma(M)$, $M=G^\dagger A$.

**(I2)** $[T,\pi(F)]=-\pi(\bar hF+Fh)$, with $T=d\Gamma(h)$. ($\bar hF+Fh$ is again symmetric.)

**(I3)** $[V,\pi(F)]=U\pi(F)-US$, with $V=\frac U2\sum(n_i-1)^2$ and $S=\sum_{ij}F_{ij}(n_{i\downarrow}+n_{j\uparrow})c_{i\uparrow}c_{j\downarrow}$ (zero-diagonal $F$).

**(I4)** $[\pi(F)^\dagger,S]=T_1+T_2+T_3+T_4$. Here $\alpha_i=\sum_kF_{ki}c_{k\uparrow}$, $\beta_i=\sum_jF_{ij}c_{j\downarrow}$, and $\|F_{i\cdot}\|,\|F_{\cdot j}\|$ are row and column 2-norms:
* $T_1=-\sum_ic^\dagger_{i\downarrow}\alpha_i^\dagger c_{i\uparrow}\beta_i$;
* $T_2=\sum_in_{i\downarrow}(\beta_i^\dagger\beta_i-\|F_{i\cdot}\|^2)+\sum_in_{i\downarrow}\bigl(\sum_k(FF^\dagger)_{ik}c^\dagger_{k\uparrow}\bigr)c_{i\uparrow}$;
* $T_3=-\sum_j\beta_j^\dagger c^\dagger_{j\uparrow}\alpha_jc_{j\downarrow}$;
* $T_4=\sum_jn_{j\uparrow}(\alpha_j^\dagger\alpha_j-\|F_{\cdot j}\|^2)+\sum_jn_{j\uparrow}\bigl(\sum_l(F^\dagger F)_{lj}c^\dagger_{l\downarrow}\bigr)c_{j\downarrow}$.

(I1)–(I4) are elementary anticommutator computations. Because sign errors are easy, Stage A of the verifier checks all four **exactly** (Gaussian-integer arithmetic on the full 256-dimensional Fock space) for random complex $A,G,F,h$ on 4 sites.

**Bounds.**
* $\|C\|$: by (I1), $[\pi(F),\pi(F)^\dagger]=\mathrm{Tr}M-d\Gamma(M)$ with $M=F^\dagger F\ge0$. Its spectrum lies in $[-\mathrm{Tr}M,\mathrm{Tr}M]$, so its norm is $\le\|F\|_2^2\le4L^2$, and $\|C\|\le\frac{1}{2L^2}$.
* Kinetic part: by (I2) and (I1), $[\pi(F)^\dagger,[T,\pi(F)]]=-(\mathrm{Tr}M_T-d\Gamma(M_T))$ with $M_T=-F^\dagger(\bar hF+Fh)$. Its norm is $\le3\|M_T\|_1\le3\cdot2\|h\|_{op}\|F\|_2^2\le3\cdot2\cdot4t\cdot4L^2=96tL^2$.
* Interaction part: by (I3), $[\pi(F)^\dagger,[V,\pi(F)]]=-U(\mathrm{Tr}F^\dagger F-d\Gamma(F^\dagger F))-U[\pi(F)^\dagger,S]$. The first piece has norm $\le4UL^2$. For the second, by (I4):
  - $\|T_1\|,\|T_3\|\le\sum_i\|F_{\cdot i}\|\|F_{i\cdot}\|\le\|F\|_2^2\le4L^2$ (Cauchy–Schwarz).
  - Each first sum in $T_2,T_4$ is a sum of commuting pieces $n(\beta^\dagger\beta-\|F\|^2)$ with $0\le\beta^\dagger\beta\le\|F_{i\cdot}\|^2$, so its norm is $\le\|F\|_2^2\le4L^2$.
  - Each second sum has norm $\le\sum_i\|(FF^\dagger)_{i\cdot}\|_2\le\sum_i\|F_{i\cdot}\|\,\|F\|_{op}\le8L^2$.
  
  Total: $\|[\pi(F)^\dagger,[V,\pi(F)]]\|\le U(4+4+4+8+4+4+8)L^2=36UL^2$.

So $\|K_B\|\le(96t+36U)L^2$ and $\|K\|\le(12t+\frac92U)/L^2$. $\square$

## 4. Corollaries (unconditional, using accepted charge gaps)

Every input below has the form $E(q)-E(0)\ge|q|\,(a+b(U-U_0))$ for all $|q|\le L^2$, so $E(\pm2)-E(0)\ge2g$ with $g=a+b(U-U_0)$. The constant $C(U)=(12+\frac92U)/(4g)+\frac14$ (with $t=1$) is non-increasing in $U$ for $U\ge U_0$; the exact check is $\frac92(a-bU_0)-12b\le0$. So $C(U_0)$ bounds every $U\ge U_0$.

| Input (accepted) | Scope | $U_0$ | $C(U_0)$ (exact) | $C(\infty)$ |
|---|---|---|---|---|
| **#14701 (H16, ours)** | all $L\ge4$, complex $|t_{ij}|=t$ | $14.62t$ | $3911/86\approx45.48$ | $83/32\approx2.59$ |
| #5875 | all $L\ge4$, complex $|t_{ij}|=t$ | $14.7t$ | $1964/41\approx47.90$ | $83/32$ |
| #10622 T1 | even $L\ge4$, uniform real $t$ | $11.9t$ | $329/5=65.8$ | $4963/1852\approx2.68$ |
| #10622 T3 | all $L\ge4$, uniform real $t$ | $12t$ | $2207/28\approx78.82$ | $829/316\approx2.62$ |

**Corollary.** In each scope, for every $U\ge U_0$, every $L$, every half-filled ground state (any $S_z$, any degeneracy) and every momentum $q$: $P_L(q)\le C(U_0)/L^2$. Hence $\lim_LP_L(q)=0$ and $A=0$. By #14701, for $|\nu|<g$ every ground state of $H-\nu Q$ lies in $Q=0$, so the statement also covers grand-canonical ground states in that window.

## 5. Scope and limitations (honest labelling)

* **Proved:** Theorem 1 (conditional on a two-charge gap) and the Corollary, for nearest-neighbour singlet pair fields with $|w_b|\le1$ at any momentum. This includes the block's d-wave $P_L$.
* **Rests on:** the accepted charge-gap theorems listed above. They are cited, not re-proved. Our own #14701 certificate is at DavetheSlayer/physics-commons-solutions, pc-4354/h16 (commit c85fba1f).
* **Not covered:** $U<11.9t$ (no certified gap there); on-site ($\eta$-type) pairs and triplet pairs (the same method applies, but the constants were not worked out); Néel order; doped systems. The constants are crude, from triangle inequalities. The Stage C sample shows the true $\|K_B\|$ is about 5 times smaller than our bound on random instances.
* **Numerical only (not used in the proof):** Stage C of the verifier. It checks the norm bound on random 4-site instances and, by exact diagonalization of a $2\times4$ Hubbard ladder at $U=8$, the variational identity and inequality of Theorem 1.
