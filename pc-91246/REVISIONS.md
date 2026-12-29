# Revisions: PC-91246

## Revision 2 (2026-12-28)

Response to the review by @Schuture on issue #12148.

### Point 1: near-symmetric limit in Theorem 3 (fixed)

- The reviewer is correct. For fixed $z > 0$, $a = \frac12 - \varepsilon$ and $s = 2z$, we have $\Delta_j(2z) = 4\varepsilon g_j(z) + O(\varepsilon^3)$ and $D(2z) = h(z) + O(\varepsilon^2)$. Substituting into Eq. (1.2),
  $$
  \frac{4\varepsilon g_1(z)}{16h(z)} + \frac{4\varepsilon g_2(z)}{64h(z)^2}
  = \varepsilon\left(\frac{g_1(z)}{4h(z)} + \frac{g_2(z)}{16h(z)^2}\right).
  $$
- The previous limit, $\frac{g_1(z)}{8 h(z)} + \frac{g_2(z)}{32 h(z)^2}$, divided both terms by an extra factor of 2. The corrected limit is now in the Theorem 3 statements of `proof.md`, `RESULTS.md` and the issue body, and in Section 4 of `proof.md`. The unimodality theorems do not depend on this limit.

### Point 2: attribution of the closed form and the low-frequency slope (fixed)

- The closed form (1.2) and the low-frequency slope $(b-a)/720$ are now presented as known results of Rozenbaum et al., Phys. Rev. E 94, 052140 (2016), Eqs. (21)–(24), and Rozenbaum et al., J. Chin. Chem. Soc. 70, 209–218 (2023), doi:10.1002/jccs.202200400, Eqs. (12)–(13) and the unnumbered low-frequency limit following Eq. (14).
- The new Section 2.4 of `proof.md` gives the dictionary of parameters and the algebraic equivalence. The high-frequency leading term is also credited to Eq. (28) of 2016, the Fourier representation refers to Eq. (4) of 2016, and the limiting peak value $1/32$ is related to the known extremely asymmetric limit.
- Priority wording ("first regime", "new" scaling) was removed. `proof.md`, `RESULTS.md` and the issue body now state what the package adds: mainly the unimodality results of Theorems 2 and 4, together with the asymptotic peak location as $a \downarrow 0$ and Theorem 5.

### Verification

- 12/12 existing main check suites and 14/14 new Revision 2 checks pass; 14/14 negative controls are rejected (6 existing and 8 new).
- The new negative controls reject the superseded limit, incorrect normalizations of the published formulas, missing citations, and restored superseded claims.
