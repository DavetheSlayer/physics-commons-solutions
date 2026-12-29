# Revisions — `PC-90853` (issue #7966)

Response to the review by @Schuture (2026-12-26). Each point was checked independently before it was changed.

## Point 1: prior theory of ferromagnetic abelian lattice systems (fixed)

- Agreed. $H$ has $\{-1,+1\}$ spins and ferromagnetic multi-spin couplings $-\sigma_A$, so it belongs to Slawny's class.
- Added full citations, checked against publisher and repository records:
  - J. Slawny, "Ferromagnetic spin systems at low temperatures", *Commun. Math. Phys.* **46**, 75–97 (1976), doi:10.1007/BF01610501;
  - W. Holsztyński and J. Slawny, "Phase transitions in ferromagnetic spin systems at low temperatures", *Commun. Math. Phys.* **66**, 147–166 (1979), doi:10.1007/BF01197332;
  - J. Bricmont, J. L. Lebowitz and C.-E. Pfister, "Periodic Gibbs states of ferromagnetic spin systems", *J. Stat. Phys.* **24**, 269–277 (1981), doi:10.1007/BF01007648;
  - C.-E. Pfister, "Translation invariant equilibrium states of ferromagnetic abelian lattice systems", *Commun. Math. Phys.* **86**, 375–390 (1982), doi:10.1007/BF01212175;
  - J. Miękisz, *Equilibrium States of Ferromagnetic Abelian Lattice Systems*, Ph.D. thesis, Virginia Polytechnic Institute and State University (1984), http://hdl.handle.net/10919/53530.
- We could not read the scanned thesis text. Its Section 2.3 and introduction are cited as the reviewer summarised them.
- New section "Relation to prior theory and what is new" in `proof.md`, `RESULTS.md` and the issue body:
  - **Classical, not claimed as new:**
    - the gcd/Peierls criterion behind the qualitative part of Theorem 3;
    - extremality and mixing of $\mu_+$, and the Ginibre domination of Theorem 4(a);
    - symmetry averages of $\mu_+$ as the translation-invariant states. $\mu_{\mathrm{glass}}$ is one such average, and the problem statement sketched its mixing;
    - the general facts assembled in Theorem 1;
    - Theorem 5(a). This is the classical tangent-functional fact; added R. B. Israel, *Convexity in the Theory of Lattice Gases* (1979).
  - **Claimed as new, to our knowledge:**
    - the explicit constants for $H$;
    - Theorem 5(b)–(c).
- We agree with the reviewer's proposal. We also mark Theorem 5(a) and Theorem 1 as classical or reformulations, which the review did not ask for.

## Point 2: Theorem 1(a), (G2) implies strong mixing of $\rho_\mu$ (fixed)

- Agreed: the gap is real. Mixing was checked only for pairs $(F_f, F_h)$. Stone–Weierstrass density of the algebra they generate does not control correlations of products such as $F_{f_1}F_{f_2}$.
- Repair, as the reviewer suggested:
  1. Local observables are dense in $L^2(\mu)$, and translations act isometrically. So (G2) makes $(\Omega, \mu, \tau)$ strongly mixing, by an explicit $\varepsilon$-approximation.
  2. $\pi(\omega) = \nu_\omega$ satisfies $\pi(\tau_x\omega) = \tau_x^{-1}\pi(\omega)$ $\mu$-a.s., because $\mathbb{E}_\mu[g\mid\mathcal{T}]\circ\tau_x = \mathbb{E}_\mu[g\circ\tau_x\mid\mathcal{T}]$.
  3. Therefore $\rho_\mu = \pi_*\mu$ is an equivariant factor and is strongly mixing.
- The converse direction (mixing of $\rho_\mu$ implies (G2)) was already correct and is now written out.
- The statement of Theorem 1 is unchanged.

## Point 3: Theorem 3(c), extremality of $\mu_+(\beta)$ (fixed; the old argument is withdrawn)

- Agreed: the old step was insufficient. The short-range-correlation criterion needs a bound that is uniform over all events outside a large box. Decay of $\langle\sigma_A;\sigma_B\rangle$ for each finite $B$ does not give this, because an event's Walsh expansion can have unbounded $\ell^1$ norm. New negative control `NC11` shows this: the Walsh $\ell^1$ norm of the majority indicator is $1, 3/2, 9/4, 7/2$ for $n = 1, 3, 5, 7$.
- New proof, which checks the suggested argument:
  1. Theorem 4(a) at $h = 0$ gives $\nu(\sigma_A) \le \mu_+(\sigma_A)$ for every Gibbs state $\nu$ and every finite $A$.
  2. If $\mu_+ = t\nu_1 + (1-t)\nu_2$, linearity forces $\nu_i(\sigma_A) = \mu_+(\sigma_A)$ for all $A$.
  3. The $\sigma_A$ span the local observables, which are dense in $C(\Omega)$. So $\nu_i = \mu_+$.
  4. The decomposition form also holds: equality for $\rho$-a.e. component, for the countably many $A$ at once.
- **No circularity.** The proof of Theorem 4(a) uses only:
  - finite-volume Ginibre and GKS-II inequalities;
  - the DLR equation.
  
  It does not use Theorem 3(c)3. Its only use of Theorem 3 is the separate corollary $m_+(\beta,h) \ge m_*(\beta)$, which needs only the magnetization bound (c)1. $\mu_+(\beta,0)$ of Theorem 4 equals $\mu_+(\beta)$ of Theorem 3, because both are the limit of the $+$-boundary box measures.
- The decay bound in Theorem 3(c)2 is kept as a stated estimate. It is no longer used for extremality.
- Theorem 3(d) now cites (c)3 explicitly.
- New check `P17` verifies exactly $|\langle\sigma_A\rangle_{\Lambda,\eta}| \le \langle\sigma_A\rangle_{\Lambda,+}$ for the actual $H$:
  - on the $2\times2\times2$ box (36 terms, 44 boundary sites);
  - for all 256 sets $A$;
  - for all-minus and 4 pseudo-random boundaries;
  - at $e^{-2\beta} \in \{1/3, 1/400\}$.

## Verifier

- Removed wall-clock timing, so the output is deterministic.
- Added `P17` and `NC11`. The script now has 17 positive checks and 11/11 negative controls. No constants changed.
- Results:
  - `GOMAXPROCS=1 nice -n 10 python3 verify_certificate.py` exits 0 with `ALL_CHECKS_PASSED`;
  - a rerun is byte-identical to `check_output.txt`;
  - `python3 -O` exits 2.
- Stdlib only, exact integer/`Fraction` arithmetic, no floats.
