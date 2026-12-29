# Revisions: PC-91243

## Revision 2 (2026-12-28)

Response to the review by @Schuture on issue #12154.

### Point 1: choice of $h_k$ in Theorem 2(a) (fixed)

- The maintainer is correct. In the former proof, the claim that taking the right endpoint of an affine piece preserves $1-\psi/(\rho\psi'_-)>\rho^\gamma$ was false. For the maintainer's profile with slopes $10^{-n}$ on $[r_{n+1},r_n]$, $r_{n+1}=r_n^3$, and $\gamma=1/2$, the point $s_n=2r_{n+1}$ satisfies Lemma 2.6, whereas the horizon for $h=H(s_n)$ is $r_n$, where the ratio is less than $r_n^2$.
- New Lemma 2.7 in `proof.md` proves that there is a sequence $h_k\to0^+$ with $h_k/(\psi(\rho_{h_k})+h_k)>\rho_{h_k}^\gamma$, following the maintainer's suggested contradiction. For a fixed $s$, the argument takes $h$ increasing to $H(s)$ from below, which also handles plateaus and corners.
- The completion of Theorem 2(a) now uses this sequence. It also records that $h_k/\rho_1(h_k)=(\psi(\rho_k)+h_k)/\rho_k\to0$, which controls the subtracted term in Lemma 2.5. The conclusion of Theorem 2(a) is unchanged.

### Point 2: attribution of the prolate-spheroid threshold (fixed)

- `proof.md`, `RESULTS.md` and the issue body now present the transition below the Rayleigh charge as a known result of Kantor and Kardar (arXiv:cond-mat/9409003, 1994, Appendix B): within the prolate-spheroid family, the elongated spheroid becomes the global minimum above $0.899$ of the Rayleigh value of $Q^2$. Ailam and Gallily (1962) are credited, as cited there, with the earlier observation of a local minimum below the Rayleigh limit.
- The contribution described here is the exact series coefficients and the exact rational certification at $e=189/200$. Novelty language in these places was removed.
- The certified ratio is $Q_{\mathrm{sph}}^2(189/200)/(2\pi)\in[0.899070786945,0.899070786946]$, consistent with the reported value.

### Point 3: scope of the summary statements (weakened)

- The unrestricted summary claims were withdrawn from the "Remaining Open Gap" paragraph and the table of `RESULTS.md`, Section 6 (item 2 and the following paragraph) of `proof.md`, and the issue's open-part text.
- These texts now state that strictly sub-Taylor tips are restricted only when the body is locally axisymmetric or detaches with two-sided power-law bounds. Other non-axisymmetric sub-Taylor tips are not excluded.

### Other changes

- The verifier imports only `sys` and `fractions`; an exact integer square root replaces `math.isqrt`, and timing output was removed, making the output deterministic.
- `check_output.txt`: 174/174 positive checks (133 previous and 41 new) and 15/15 negative controls (10 previous and 5 new).
