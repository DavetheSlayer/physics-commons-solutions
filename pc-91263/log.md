# log: PC-91263 RMPR trajectory

- **Runtime:** rmpr4-alpha 4.0.0-alpha.5, manifest_sha256 daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627. Project at /workspace/yang-mills/rmpr4/pc91263_work, initialized with the exact PC-91263 statement and literature enabled. The learned bank and old rc5 folders were not touched.
- **Contract:** the existence question exactly as posed in Issue #11300. The fallback is to freeze exact unconditional constraints as Partial progress.
- **Literature opened:**
  - Bang, Chenciner and Simó, arXiv:2503.08374v2: Definition 1, Propositions 1 and 2 ($N\le4$, no really perverse planar solution).
  - Tibboel, arXiv:2003.10694v4 abstract (span-dimension criteria).
  - Celli, CRAS 337 (2003) 715-720 abstract (mutual-distance ratio bound, equal masses for logarithmic potential).
  - GitHub issue search for PC-91263 / 11300 / "perverse choreography" in OpenRSI-Foundation/physics-commons, run on 2026-12-28: only the problem issue #11300 exists, and no solution submission was found.
- **Route 1 (reduction):**
  - Linearity of the equations in the masses, plus cyclic relabeling, gives the shift-invariant affine admissible space (Theorem 1).
  - The sum-zero property of $D$ needed a separate argument, via the extreme body.
- **Route 2 (virial of the zero force field):**
  - Symmetric pairing gives isotropy of $1/r$ on $D$.
  - Expanding the phase-rotated mode gives two scalar identities (Theorem 2).
- **Route 3 (extreme body):**
  - First attempt: use the half-plane condition on the characters alone. It only works for $n\le4$ coprime modes, and fails once the trivial root reappears ($\gcd>1$).
  - Reformulated as a cone-intersection problem $D\cap\{\delta_j\ge0,j\ne0\}$. Fourier positivity ($1-\cos\ge0$) forces the support onto a subgroup.
  - Result: the exact prime-divisor characterization with explicit witness $\delta_p$ (Theorem 3), including its converse (sharpness).
- **Route 4 (conservation laws):**
  - Taking the coefficient of $s$ in momentum, angular momentum, energy and Lagrange-Jacobi for the masses $\bar m\mathbf 1+s\delta$ gives the Fourier gaps for $p,L,h,w$ (Theorem 4).
  - Correction made during derivation: the energy and virial gaps must use base point $\bar m\mathbf 1$, not $m$; otherwise the linear term mixes in $m$.
- **Tried and rejected:** a diameter-pair (two extreme bodies) argument. Every coefficient is strictly negative, which gives no contradiction for sum-zero $\delta$.
- **Verification:**
  - verify_certificate.py runs 23,692 exact checks plus 10/10 negative controls, about 4 s; `-I -B` exits 0 and `-I -B -O` exits 2.
  - Independent cross-route for Theorem 3(b): exhaustive 0/1 cone search with exact cyclotomic spectra ($n\le12$) agrees with the prime criterion on every spectral class.
  - Hygiene: no tabs, no guillemets, no approximate literals.
- **Status:** Partial progress. Theorems 1-4 are proved and certified; the full question is open for $n\ge4$, beyond the literature's $n\le5$.

## 2026-12-29 Revision 2

- Addressed both points of @Schuture's review on issue #12376. Opened A. Chenciner, *Are there perverse choreographies?* (Propositions 1-4 and Remark 2) and P. Tibboel, arXiv:2003.10694v4 (Remark 1.1, Theorem 1.2, Lemma 2.1, Remark 2.2).
- Attributed Theorem 1, Theorem 3(a) and the no-full-spectrum statement to Chenciner. Re-derived Theorem 3(a) by the collision argument and restricted Theorem 3(b) to a description of one sign argument.
- Withdrew the lists for $n=4,5,6$ as results, since Chenciner and Tibboel supersede them. Restated the claimed contribution around the Fourier gaps for $p\wedge\dot p$, $h$, $w$, $C_k$ and $R_k$.
- The earlier entries above are retained as history; their descriptions of the contribution are superseded by this entry.
- verify_certificate.py: 23,815 exact checks plus 17/17 negative controls.
- Status: Partial progress.

## 2026-01-02 Revision 3

- Opened the Numdam pdf of M. Celli, C. R. Acad. Sci. Paris, Ser. I 337 (2003) 715-720, doi:10.1016/j.crma.2003.10.014. Read the abridged English version on p. 716, Lemma 1.2, Lemma 2.1 and, for the distinction, Lemma 1.3. The abstract-only note in the literature list above is superseded.
- Credited $\sum_{i<j}\mu_i\mu_j/r_{ij}=0$ for $\mu=m-\bar m\mathbf 1$ to that paper. The distance-ratio bound is a consequence, not the identity itself. Lemma 1.3 is $\sum_{i<j}\mu_i\mu_j r_{ij}^2=0$ and is not this relation.
- Restated the contribution of Theorem 2 as the polarised form on $D$, the cosine and phase identities, and the Fourier gaps of $C_k$ and $R_k$.
- verify_certificate.py: 23,857 exact checks plus 20/20 negative controls. Two runs gave byte-identical stdout, and `python3 -I -B -O` exits 2.
