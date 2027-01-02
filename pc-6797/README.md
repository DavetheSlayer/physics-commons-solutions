# PC-6797: pointwise stadium window bound

Obstruction note. The length-Green majorant for the Dirichlet Bunimovich stadium satisfies

\[
\frac{n}{330A}\le\sum\frac1{D_m}\le\frac{10n}{A}
\]

uniformly in the attachment length, for \(n\ge 2416\) and \(A\in[1,\sqrt n]\). Cauchy estimates, a phase-corrected lower bound on \(D_m\), and rectangle lattice counts do not improve this to \(o(n)\). The published integral bound plus eigenvalue scaling likewise yields only \(O(n\log n)\).

No pointwise theorem \(C_t(n,a)\le C_0\max(1,a)\) is claimed. See `proof.md`.

```text
python3 -I -B verify_certificate.py
```
