# Revisions: PC-91251

## Revision 2 (2026-12-28)

Response to the [maintainer review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12158#issuecomment-8176741561) on issue #12158.

### Point 1: lower bound in Theorem 2(1) — fixed

The maintainer pointed out that the cube lemma requires $(-\delta,\delta)^N \subset \Omega_{\pm}^{\eta'}$, which fails for every $k < N$ and sufficiently small $\eta' > 0$, because $I_N^{\pm}(0) = \frac{N}{2(1+(N-1)\rho)} > c_{\mathrm{ridge}}(k,\rho)$. A cube in the $k$-coordinate projection does not satisfy that hypothesis.

We agree. The previous application of the cube lemma is withdrawn. The proof now gives a projected rigidity lemma for every $2 \le k \le N-1$:

- If a symmetric $k$-body sum is affine on a permutation-invariant open convex set $\Omega$, descending induction on mixed derivatives shows that each component has the corresponding constant gradient throughout the projection $\pi_S(\Omega)$.
- Product mollification applies this lemma to the continuous limit.
- For $\sigma = \pm 1$ and $\gamma = \frac{1}{1+(k-1)\rho}$, the point with coordinates $0$ on $S$ and $\sigma(1-k\gamma\rho)$ outside $S$ has rate exactly $c_{\mathrm{ridge}}(k,\rho)$. Thus the projected origin lies in both enlarged projections for every $\eta' > 0$, where the two opposite gradients contradict each other.

The upper bound on the loss is unchanged and holds for every $2 \le k \le N-1$. The exact rate, including for $k \ge 3$, is retained because the replacement proof covers it. RESULTS.md, the issue text and issue_draft.md mention the corrected step.

### Verification changes

The verifier now imports only sys and fractions and prints no timing. It adds 32 positive checks and 7 negative controls (NC11-NC17), for 286/286 positive checks and 17/17 negative controls.
