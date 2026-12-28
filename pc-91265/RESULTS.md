# RESULTS: PC-91265 (Issue #11316), fastest CNOT(1 -> 3) on the three-qubit Ising chain

**Result type:** Partial progress.

**Certified bracket:** $\dfrac{1}{\sqrt2}\le J\,T_{\min}\le\sqrt{3/2}$, i.e. $0.70710678\ldots\le J\,T_{\min}\le1.22474487\ldots$

This improves the elementary lower bound $1/2$ stated in the problem and closes a fraction in $[0.285,0.286]$ of the stated bracket.

## Theorems (all unconditional, for all measurable local controls on all three qubits, including instantaneous local gates)

- **Theorem B (exact inequality).** For $a,b\in[0,1)$ with $a^2+b^2\le1$: $\big(\sqrt{a/(1-a)}+\sqrt{b/(1-b)}\big)^2(1-a^2-b^2)\le2$, with equality iff $a+b=1$. The proof reduces it to $(\sqrt{AB}-1)^2\ge0$ and the identity $1-a^2-b^2=2(1-a)(1-b)-(1-a-b)^2$.
- **Theorem C (lower bound).** $J\,T_{\min}\ge1/\sqrt2$. The proof follows $\widetilde O=WX_1W^\dagger$ in the interaction frame. It tracks the weights $\alpha,\mu,\beta$ on the supports $\{1\}$, $\{\{1,2\},\{2\}\}$, and those containing qubit 3. Exact block norms of $\mathrm{ad}(H_c)$ give $|\alpha'|,|\beta'|\le\pi J\,\mu$. The Lyapunov function is $V=F(\beta)-F(\alpha)$ with $F(x)=(\arcsin\sqrt x-\sqrt{x(1-x)})/\sqrt2$ and $F(1)=\pi/(2\sqrt2)$.
- **Corollary C'.** The same bound $J\,T\ge1/\sqrt2$ holds for $\mathrm{CZ}_{13}$, $\mathrm{CNOT}_{3\to1}$ and $\mathrm{SWAP}_{13}$, with any action on qubit 2.
- **Theorem D (certificate optimal for its relaxation).** The three-block relaxation has minimum time exactly $\pi/(\sqrt2\,\pi J)$, so $1/\sqrt2$ is the best constant this support-flow argument can give.
- **Theorem E (known upper bound, exact check).** The constant Hamiltonian $\frac{\pi J}{2}(Z_1Z_2+Z_2Z_3-Z_2+\sqrt{5/3}X_2)$ gives $-\mathrm{CZ}_{13}\otimes I_2$ at $JT=\sqrt{3/2}$. The block angles satisfy $(\theta/\pi)^2=(3k^2+5)/8\in\{1,4\}$.

## Exact constants and certificates

- Capacities: $\|\Pi_{\{1\}}\mathcal L_0\Pi_{\mathbf M}\|=\|\Pi_{\mathbf N}\mathcal L_0\Pi_{\mathbf M}\|=2$, so $c=\pi J$. The Gram matrices are diagonal with entries in $\{0,4\}$.
- Zero blocks: $\{1\}\to\{1\}$, $\{1\}\leftrightarrow\mathbf N$, and the identity component.
- Refinement data: $\|\Pi_{\{1,3\}}\mathcal L_0\Pi_{\{1,2,3\}}\|=4$, i.e. capacity $2\pi J$, with eigenvector $X_1Z_2X_3-Y_1Z_2Y_3$.
- $1/\sqrt2\in[0.707106781186,\,0.707106781187]$.

## Verifier

`python3 -I -B verify_certificate.py`: **3794** exact checks pass (Section A: 27, B: 3752, C: 5, D: 4, E: 6), and **8/8** adversarial negative controls are rejected. It exits 0, and exits 2 under `-O`. Runtime is about 0.3 s. It uses only the standard library (`fractions`, `math.isqrt`) and contains no non-integer numeric literals.

## Open

- The window $[1/\sqrt2,\sqrt{3/2}]$ for full three-qubit control is still open.
- A natural next step is the four-block chain relaxation $\{1\}-\mathbf M-(\mathbf N\setminus\{\{1,3\}\})-\{1,3\}$ with capacities $(\pi J,\pi J,2\pi J)$, or several operators tracked at once (for example $X_1$, $X_3$ and the qubit-2 Paulis together).
- Context: issue #12291 (open, unreviewed, by the proposer) claims $J\,T_{\min}\ge1.14$ via a determinant certificate. If confirmed, that constant supersedes ours. The present submission is independent. It is a short, self-contained proof with a different (support-flow) method and an optimality statement for its relaxation.
