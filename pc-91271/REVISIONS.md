# REVISIONS -- PC-91271

## Revision 2 (2026-12-29)

Response to the maintainer review of issue #12350.

### Point 1 — Fixed: amplitude identity (11) for the full solution

The original proof of Lemma 2.1(1) cited the proposers' baseline rotation, which treats only the first-order-in-$f$ term built from the stress-free solution. New Lemma 2.0 in `proof.md` constructs the full solution for all $0<f\le1$, $0<p\le1$ and $a\ge0$. It is holomorphic in $-\pi/2<\arg z<0$ and continuous, with its derivative, on the closed sector away from $0$. A Gronwall estimate along the rays gives
$|h_a'(z)|\le C e^{|\Im z|}/(1+|z|)$ and an $O(|z|^{-2})$ bound for the amplitude integrand, uniformly in the angle. Lemma 2.1(1) now proves that both circular arcs vanish and that $Z_a=\lim_{t\to\infty}g_a(t)$. The conclusions of Theorems 1, 2 and 3 are unchanged.

### Point 2 — Weakened: oscillation attributed to the adjoint in Theorem 4

The indicial roots alone do not show that an adjoint Green's function has a nonzero oscillatory component, and the original package did not define $\Psi_0$. The claimed oscillation for every $f>5/32$ is withdrawn as a proved result and retained only as a heuristic remark in Section 6 of `proof.md`. Theorem 4 retains the exact transition of the indicial roots at $f=5/32$ and the $2\times2$ Volterra barrier. `proof.md`, `RESULTS.md` and the issue body were updated accordingly.

### Verification

`verify_certificate.py`: added 24 exact checks for the new identities and 5 negative controls. Total: 378 theorem checks + 13 negative controls = 391.
