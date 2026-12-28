# PC-91265: a support-flow lower bound $J\,T_{\min}\ge 1/\sqrt2$ for the end-to-end CNOT on the three-qubit Ising chain

**Status:** Partial progress. Proved unconditionally: $\dfrac{1}{\sqrt2}\le J\,T_{\min}\le\sqrt{3/2}$. The lower bound holds for all local controls on all three qubits. The upper bound is the known protocol of Carlini et al., checked exactly here.

## 0. Setting and admissible controls

Write $X_i,Y_i,Z_i$ for the Pauli operators on qubit $i\in\{1,2,3\}$. The drift is
$$H_c=\frac{\pi J}{2}\,(Z_1Z_2+Z_2Z_3),\qquad J>0 .$$
**Admissible protocol of duration $T$.** The total Hamiltonian is $H(t)=H_c+\sum_{j=1}^3 h_j(t)$. Each $h_j$ is a locally integrable, measurable traceless Hermitian $2\times2$ function acting on qubit $j$, with no bound on its strength. Finitely many instantaneous local gates $g=g_1\otimes g_2\otimes g_3$ may be applied at arbitrary times in $[0,T]$, including $t=0$ and $t=T$. Let $U(t)$ be the resulting propagator. The protocol *produces the target* if $U(T)=e^{i\varphi}\,\mathrm{CNOT}_{1\to3}\otimes I_2$ for some phase $\varphi$. $T_{\min}$ is the infimum of the durations $T$ of all such protocols.

**Interaction picture.** Let $K(t)$ solve $K'=-i\big(\sum_j h_j\big)K$, multiplied on the left by each instantaneous gate at its time, with $K(0^-)=I$. Then $K(t)$ is a product (local) unitary. Let $W$ be the absolutely continuous solution of
$$W'(t)=-i\,\widetilde H(t)\,W(t),\qquad W(0)=I,\qquad \widetilde H(t)=K(t)^\dagger H_c K(t).$$
Differentiating gives $U(t)=K(t)W(t)$, and every gate jump is absorbed in $K$. Note $\|\widetilde H(t)\|=\|H_c\|$, so $\widetilde H$ is bounded and measurable.

## 1. Support decomposition

Let $\mathcal P$ be the 64 Pauli strings $P=\sigma^{(1)}\otimes\sigma^{(2)}\otimes\sigma^{(3)}$. Each is orthonormal for the real inner product $\langle A,B\rangle=\tfrac18\mathrm{Tr}(AB)$ on Hermitian $8\times8$ matrices. The **support** $\mathrm{supp}\,P$ is the set of qubits on which $P$ is not the identity. For $S\subseteq\{1,2,3\}$ let $V_S=\mathrm{span}_{\mathbb R}\{P:\mathrm{supp}\,P=S\}$ and let $\Pi_S$ be the orthogonal projector onto it. For a family $\mathcal S$ of supports put $\Pi_{\mathcal S}=\sum_{S\in\mathcal S}\Pi_S$. We use the blocks
$$\mathbf 1=\{\{1\}\},\qquad \mathbf M=\{\{1,2\},\{2\}\},\qquad \mathbf N=\{S:3\in S\}=\{\{3\},\{1,3\},\{2,3\},\{1,2,3\}\}.$$
Together with $\{\emptyset\}$ (the identity) these partition all supports.

**Lemma 1 (local invariance).** For every product unitary $k$, $\mathrm{Ad}_k(A)=kAk^\dagger$ maps each $V_S$ onto itself and is orthogonal.

*Proof.* $V_S=\bigotimes_{i\in S}\mathfrak{su}(2)_i\otimes\bigotimes_{i\notin S}\mathbb R I_i$, where $\mathfrak{su}(2)_i$ denotes the traceless Hermitian $2\times2$ matrices on qubit $i$. Conjugation by a single-qubit unitary maps traceless Hermitian matrices to traceless Hermitian matrices and fixes $I$. It preserves the trace form. $\square$ (Verifier, Section A, sanity checks with exact Gaussian-rational unitaries.)

**Lemma 2 (block structure; exact).** Let $\mathcal L_0(A)=-i[Z_1Z_2+Z_2Z_3,A]$. In the Pauli basis $\mathcal L_0$ is a real skew-symmetric integer matrix, and:
1. $\Pi_{\mathbf 1}\mathcal L_0\Pi_{\mathbf 1}=0$, $\Pi_{\mathbf 1}\mathcal L_0\Pi_{\mathbf N}=0$, $\Pi_{\mathbf N}\mathcal L_0\Pi_{\mathbf 1}=0$. The identity component is decoupled.
2. $\|\Pi_{\mathbf 1}\mathcal L_0\Pi_{\mathbf M}\|=2$ and $\|\Pi_{\mathbf N}\mathcal L_0\Pi_{\mathbf M}\|=2$.

*Proof.* For a Pauli string $P$ and a two-body term $T$, $-i[T,P]$ is $0$ if $T$ and $P$ commute and $-2iTP$ (a signed Pauli string) if they anticommute. $Z_1Z_2$ anticommutes with $P$ iff exactly one of $\sigma^{(1)},\sigma^{(2)}$ lies in $\{X,Y\}$. The output then flips $I\leftrightarrow Z$ on the other one of these two qubits. So $Z_1Z_2$ toggles qubit 2 in or out of the support when $1\in S$, and toggles qubit 1 when $2\in S$. In the same way, $Z_2Z_3$ toggles qubit 2 when $3\in S$ and toggles qubit 3 when $2\in S$.

From $S=\{1\}$ the only move is to $\{1,2\}$, which gives (1) for the $\mathbf 1$-rows and $\mathbf 1$-columns. Nothing enters or leaves $\emptyset$. The map $\mathbf M\to\mathbf 1$ is $P_1Z_2\mapsto \pm2\,(Z_1P_1)$ for $P_1\in\{X,Y\}$ and zero otherwise. The map $\mathbf M\to\mathbf N$ is $P_1P_2I\mapsto\pm2\,P_1(Z_2P_2)Z_3$ for $P_2\in\{X,Y\}$ and zero otherwise, with no other contribution because $Z_1Z_2$ does not touch qubit 3. Both maps send distinct strings to distinct strings, so each block is $2\times$ a partial signed permutation and has norm exactly $2$. $\square$ (Verifier, Section A: the full $64\times64$ matrix, its skew-symmetry, the vanishing blocks, and the Gram matrices $B^{\mathsf T}B$ of both blocks, which are diagonal with entries in $\{0,4\}$.)

**Corollary 3.** Let $\mathcal L_t(A)=-i[\widetilde H(t),A]$. Then $\Pi_{\mathbf 1}\mathcal L_t\Pi_{\mathbf 1}=\Pi_{\mathbf 1}\mathcal L_t\Pi_{\mathbf N}=\Pi_{\mathbf N}\mathcal L_t\Pi_{\mathbf 1}=0$, and
$$\|\Pi_{\mathbf 1}\mathcal L_t\Pi_{\mathbf M}\|=\|\Pi_{\mathbf N}\mathcal L_t\Pi_{\mathbf M}\|=c:=\pi J .$$
*Proof.* $\mathcal L_t=\tfrac{\pi J}{2}\,\mathrm{Ad}_{K^\dagger}\mathcal L_0\mathrm{Ad}_K$ and $\mathrm{Ad}_K$ commutes with every $\Pi_S$ (Lemma 1). $\square$

## 2. The flow of $X_1$

Let $\widetilde O(t)=W(t)X_1W(t)^\dagger$. It satisfies $\widetilde O'=\mathcal L_t\widetilde O$ (Carathéodory sense), $\widetilde O^2=I$, $\mathrm{Tr}\,\widetilde O=0$, so $\|\widetilde O\|=1$ and $\Pi_\emptyset\widetilde O=0$. Define
$$\alpha=\|\Pi_{\mathbf 1}\widetilde O\|,\qquad \mu=\|\Pi_{\mathbf M}\widetilde O\|,\qquad \beta=\|\Pi_{\mathbf N}\widetilde O\|,\qquad \alpha^2+\mu^2+\beta^2=1 .$$
**Boundary values.** $\alpha(0)=1$ since $\widetilde O(0)=X_1$. If the protocol produces the target, then $X_1X_3=\mathrm{CNOT}\,X_1\,\mathrm{CNOT}=U(T)X_1U(T)^\dagger=K(T)\widetilde O(T)K(T)^\dagger$. So $\widetilde O(T)=K(T)^\dagger X_1X_3K(T)\in V_{\{1,3\}}$ by Lemma 1, and $\beta(T)=1$. (Verifier: $\mathrm{CNOT}_{1\to3}X_1\mathrm{CNOT}_{1\to3}=X_1X_3$, checked exactly.)

**Lemma 4 (amplitude speed limits).** For $0\le s\le t\le T$,
$$|\alpha(t)-\alpha(s)|\le c\int_s^t\mu,\qquad |\beta(t)-\beta(s)|\le c\int_s^t\mu .$$
In particular $\alpha,\beta$ are absolutely continuous with $|\alpha'|,|\beta'|\le c\mu$ a.e.

*Proof.* Corollary 3 gives $(\Pi_{\mathbf 1}\widetilde O)'=\Pi_{\mathbf 1}\mathcal L_t\Pi_{\mathbf M}\widetilde O$, so $\|\Pi_{\mathbf 1}\widetilde O(t)-\Pi_{\mathbf 1}\widetilde O(s)\|\le c\int_s^t\mu$, and the reverse triangle inequality gives the claim for $\alpha$. For $\beta$, $(\Pi_{\mathbf N}\widetilde O)'=\Pi_{\mathbf N}\mathcal L_t\Pi_{\mathbf N}(\Pi_{\mathbf N}\widetilde O)+\Pi_{\mathbf N}\mathcal L_t\Pi_{\mathbf M}\widetilde O$. The first generator is skew, so its propagator $R(t,s)$ on $V_{\mathbf N}$ is orthogonal. By variation of constants,
$$\Pi_{\mathbf N}\widetilde O(t)=R(t,s)\Pi_{\mathbf N}\widetilde O(s)+\int_s^tR(t,\tau)\Pi_{\mathbf N}\mathcal L_\tau\Pi_{\mathbf M}\widetilde O(\tau)\,d\tau .$$
Taking norms gives the claim. $\square$

## 3. The Lyapunov inequality

**Theorem B.** Let $\phi(a)=\sqrt{a/(1-a)}$. For all $a,b\in[0,1)$ with $a^2+b^2\le1$,
$$\big(\phi(a)+\phi(b)\big)^2\,(1-a^2-b^2)\le 2,$$
with equality iff $a+b=1$.

*Proof.* Put $A=\phi(a)^2$ and $B=\phi(b)^2$. Since $(\sqrt{AB}-1)^2\ge0$,
$$(\phi(a)+\phi(b))^2=A+B+2\sqrt{AB}\le 1+A+B+AB=(1+A)(1+B)=\frac{1}{(1-a)(1-b)}.$$
The exact polynomial identity
$$1-a^2-b^2=2(1-a)(1-b)-(1-a-b)^2$$
gives $1-a^2-b^2\le2(1-a)(1-b)$. Multiplying the two inequalities proves the bound. Equality requires $a+b=1$, and then $AB=\frac{ab}{(1-a)(1-b)}=1$ as well. $\square$ (Verifier, Section B: the polynomial identity, the ring identities, exact rational tests at 1850 grid points, and exact equality at all 47 grid points on $a+b=1$.)

Let $g(x)=\phi(x)/\sqrt2$ and
$$F(x)=\int_0^xg=\frac{1}{\sqrt2}\Big(\arcsin\sqrt x-\sqrt{x(1-x)}\Big),\qquad x\in[0,1].$$
$F$ is continuous on $[0,1]$, $C^1$ on $[0,1)$, and nondecreasing. The derivative identity reduces to $\tfrac12\big(1-(1-2x)\big)=x$. Substituting $x=\sin^2\theta$ gives $\phi(x)\,dx=2\sin^2\theta\,d\theta=(1-\cos2\theta)\,d\theta$, hence
$$F(1)=\frac{1}{\sqrt2}\cdot\frac\pi2=\frac{\pi}{2\sqrt2}.$$
By Theorem B, $\big(g(a)+g(b)\big)\sqrt{1-a^2-b^2}\le1$.

## 4. Main theorem

**Theorem C.** Every admissible protocol that produces $\mathrm{CNOT}_{1\to3}\otimes I_2$ up to a global phase has duration $T\ge\dfrac{1}{\sqrt2\,J}$. Hence
$$J\,T_{\min}\ \ge\ \frac{1}{\sqrt2}=0.70710678\ldots$$
*Proof.* The set $\{t:\alpha(t)=1\}$ is closed and contains $0$. Let $t_0$ be its maximum and let $t_1=\min\{t\ge t_0:\beta(t)=1\}$, which exists because $\beta(T)=1$. At $t_0$, $\alpha=1$ forces $\beta=0$, so $t_0<t_1$. On $(t_0,t_1)$, $\alpha<1$ and $\beta<1$.

Fix $t_0<s<r<t_1$. By continuity, $\alpha,\beta\le1-\delta$ on $[s,r]$ for some $\delta>0$, and $F$ is $C^1$ with bounded derivative on $[0,1-\delta]$. By Lemma 4 and the chain rule, $V(t):=F(\beta(t))-F(\alpha(t))$ is absolutely continuous on $[s,r]$ with
$$V'\le g(\beta)|\beta'|+g(\alpha)|\alpha'|\le c\,\big(g(\alpha)+g(\beta)\big)\sqrt{1-\alpha^2-\beta^2}\le c\quad\text{a.e.}$$
The middle step uses $\mu=\sqrt{1-\alpha^2-\beta^2}$; the last step is Theorem B. Hence $V(r)-V(s)\le c(r-s)$. $V$ is continuous on $[0,T]$, so letting $s\downarrow t_0$ and $r\uparrow t_1$ gives
$$V(t_1)-V(t_0)\le c\,(t_1-t_0)\le cT .$$
Here $V(t_0)=F(0)-F(1)=-F(1)$, and $V(t_1)=F(1)-F(0)=F(1)$ because $\beta=1$ forces $\alpha=0$. Therefore $\pi J\,T\ge2F(1)=\pi/\sqrt2$. $\square$ (Verifier, Section C: $1/\sqrt2>1/2$, a 12-digit enclosure, and the fraction of the bracket closed, which lies in $[0.285,0.286]$.)

**Corollary C' (other targets).** The proof uses only one fact about the target $G$: some traceless Hermitian unitary $O\in V_{\{1\}}$ has $GOG^\dagger\in V_{\mathbf N}$. So $J\,T\ge1/\sqrt2$ holds for every such $G$, with any action on qubit 2. Examples are $\mathrm{CZ}_{13}$, $\mathrm{CNOT}_{3\to1}$ (via $Z_1\mapsto Z_1Z_3$) and $\mathrm{SWAP}_{13}$ (via $X_1\mapsto X_3$), and also the mirror images under $1\leftrightarrow3$.

## 5. Optimality of the certificate for the three-block relaxation

**Theorem D.** Consider the relaxed problem: nonnegative functions $\alpha,\mu,\beta$ with $\alpha^2+\mu^2+\beta^2=1$, $\alpha(0)=1$, $\beta(T)=1$, and the two inequalities of Lemma 4. Its minimum time is exactly $\pi/(\sqrt2c)$. So $1/\sqrt2$ is the best constant obtainable from Lemma 4 alone.

*Proof.* The lower bound is the proof of Theorem C. For attainment, take $\alpha=\tfrac12(1+\cos\omega t)$, $\mu=\tfrac{1}{\sqrt2}\sin\omega t$ and $\beta=\tfrac12(1-\cos\omega t)$ with $\omega=\sqrt2c$. Then $|\alpha'|=|\beta'|=c\mu$, $\alpha^2+\mu^2+\beta^2=1$, and at $t=\pi/\omega$ we get $(\alpha,\mu,\beta)=(0,0,1)$. Equivalently, $M=\begin{psmallmatrix}0&-1&0\\1&0&-1\\0&1&0\end{psmallmatrix}$ satisfies $M^3=-2M$ and $e^{(\pi/\sqrt2)M}e_1=(I+M^2)e_1=e_3$. $\square$ (Verifier, Section D.)

**Remark (refinement).** The weight can enter $V_{\{1,3\}}$ only from $V_{\{1,2,3\}}$. The corresponding block $\Pi_{\{1,3\}}\mathcal L_0\Pi_{\{1,2,3\}}$ has norm exactly $4$, i.e. capacity $2\pi J$: the verifier checks a Gershgorin bound and the eigenvector $X_1Z_2X_3-Y_1Z_2Y_3$. A four-block chain relaxation $\{1\}\!-\!\mathbf M\!-\!(\mathbf N\setminus\{\{1,3\}\})\!-\!\{1,3\}$ with capacities $(\pi J,\pi J,2\pi J)$ is a natural route to a larger constant. Its minimum time is not certified here, and no value is claimed.

## 6. Upper bound (known; exact check)

**Theorem E (Carlini et al.).** Take $H=\frac{\pi J}{2}\big(Z_1Z_2+Z_2Z_3-Z_2+\sqrt{5/3}\,X_2\big)$, i.e. $H_c$ plus a constant field on qubit 2. Then $e^{-iH T}$ at $JT=\sqrt{3/2}$ equals $-\mathrm{CZ}_{13}\otimes I_2$, and $H_3\,\mathrm{CZ}_{13}\,H_3=\mathrm{CNOT}_{1\to3}$.

*Proof.* $H$ is block diagonal in $(z_1,z_3)$. On qubit 2 it acts as $\frac{\pi J}{2}(kZ+\sqrt{5/3}X)$ with $k=z_1+z_3-1\in\{1,-1,-1,-3\}$. Its square is $(\frac{\pi J}{2})^2(k^2+\frac53)I$, so the rotation angle $\theta$ satisfies $(\theta/\pi)^2=(3k^2+5)/8\in\{1,1,1,4\}$. The blocks are therefore $(-I,-I,-I,+I)$. $\square$ (Verifier, Section E, including the Hadamard conjugation as an integer matrix identity.)

## 7. Theorem-to-check map

| Statement | Verifier section | What is checked exactly |
|---|---|---|
| Lemma 1 | A | unitarity and trace preservation for two Gaussian-rational single-qubit unitaries (sanity; the lemma is elementary) |
| Lemma 2 / Cor. 3 | A | full $64\times64$ $\mathcal L_0$, realness, skew-symmetry, zero blocks, Gram matrices with diagonal in $\{0,4\}$ |
| boundary values | A | $\mathrm{CNOT}X_1\mathrm{CNOT}=X_1X_3$, support classes |
| Theorem B | B | polynomial identity, ring identities, 1850 rational points, 47 equality points |
| $F$, $F(1)$ | B | derivative-numerator identity, substitution identity modulo $s^2+c^2-1$ |
| Theorem C | C | $1/\sqrt2>1/2$, enclosure, gap fraction |
| Theorem D | D | $M^3=-2M$, $(I+M^2)e_1=e_3$ |
| Remark | A | block norm 4 (Gershgorin plus eigenvector) |
| Theorem E | E | exact angles, phases $(-1,-1,-1,+1)$, $H_3\mathrm{CZ}H_3=\mathrm{CNOT}$ |

The verifier runs 8 adversarial negative controls, and all of them are rejected: a scaled Lyapunov weight, an over-claimed constant 0.71, a direct $Z_1Z_3$ coupling, a false capacity claim, a perturbed protocol, a sign-flipped identity, the wrong gate direction, and a wrong propagator.

## References

1. N. Khaneja, B. Heitmann, A. Spörl, H. Yuan, T. Schulte-Herbrüggen, S. J. Glaser, Phys. Rev. A 75, 012322 (2007); arXiv:quant-ph/0605071.
2. A. Carlini, A. Hosoya, T. Koike, Y. Okudaira, J. Phys. A 44, 145302 (2011); arXiv:1009.5968.
3. A. Carlini, T. Koike, J. Phys. A 46, 045307 (2013); arXiv:1209.0404.
4. Physics Commons Issue #11316 (PC-91265), problem statement.
