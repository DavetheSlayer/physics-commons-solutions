# PC-90896 Revision 2 (2026-12-28): point-by-point record

Response to the maintainer review by @Schuture (OpenRSI-Foundation/physics-commons#8475, 2026-12-26).

## Point 1: "G is not fixed by <TT> or <TTT>" (Theorem 5 and summary). Verdict: withdrawn

- The Revision-1 argument compared the free kernel $s(1-s)$ with the Einstein-gravity kernel $G_d$ and concluded that $G$ is not determined by $\langle TT \rangle$ or $\langle TTT \rangle$. That inference is invalid.
- The compared theories do not share $\langle TTT \rangle$. In $d = 4$, Hofman and Maldacena (arXiv:0803.1467, Sec. 2.3) state that the tensor, vector and scalar positivity constraints are saturated by free theories with no vectors, no fermions and no scalars respectively. So the pure free scalar, Weyl fermion and Maxwell theories sit at the vertices $(t_2, t_4) = (0, 15/2)$, $(5, -5)$ and $(-5, 5/4)$, and none of them is at the Einstein point $(0, 0)$. As an exact cross-check, weighting these vertices with c-weights 1:3:12 reproduces HM's $\mathcal{N}=1$ result $t_2 = 6(c-a)/c$, $t_4 = 0$. That gives $t_2 = 3$ for a free chiral multiplet ($a/c = 1/2$) and $t_2 = -3$ for a free vector multiplet ($a/c = 3/2$).
- The free theories also lie outside the problem's twist-gap class, since a free scalar has twist $(d-2)/2 < d-2$.
- We have no pair of theories in a stated class with the same $\langle TT \rangle$ (or the same $\langle TTT \rangle$) and different kernels. The claim is therefore withdrawn, and no claim is made either way. The collider triangle stays in the package only as background.
- Files: proof.md (Theorem 5 heading, 5(1) and 5(2), proof), RESULTS.md (Theorem 5 row), issue body. Verifier: `P16` now also checks the $d=4$ free-field vertex placement and the $\mathcal{N}=1$ cross-check. New negative controls: `N13` rejects the withdrawn inference (no compared free theory shares $(t_2,t_4) = (0,0)$), and `N14` rejects treating free CFTs as twist-gap theories.
- Title: "unconditional" is removed from the proposed title (title_new.txt) because the Fliss-Rolph item now rests explicitly on the known BCFM bounds.

## Point 2: present known results as background. Verdict: fixed

- Checked in arXiv:1406.4545, Sec. 3: eq. (28) $dg/dx^+ \le g/x^+$ (that is, $G - sG' \ge 0$), eq. (29) $g(x^+)/x^+ \le 1$, and eq. (30) $-1 \le dg/dx^+ \le 1$ (the lower bound via the symmetry (14)).
- proof.md now has a Revision 2 attribution note under Status. Theorem 1 opens with an attribution paragraph. Item 1(1) is labelled "forward direction = BCFM eq. (28)", and item 1(2) is labelled "background, BCFM eqs. (28)-(30) and direct consequences".
- Theorem 4(1) now says that strict concavity of the holographic kernel is already recorded in the problem statement (from BCFM Sec. 4), and that the item only rewrites the parametrization as an ODE.
- New content is stated explicitly:
  - the converse in Theorem 1(1);
  - the sum rules in Theorem 1(2);
  - the observation in Theorem 1(3) that Fliss-Rolph eq. (111) follows from the known bounds without concavity;
  - the degree-4 obstruction in Theorem 1(4);
  - Theorems 2 and 3;
  - Theorem 4(2)-(3);
  - the reformulations in Theorem 6.
- "Unconditional", "rigorous" and "Exact" wording is softened wherever the attribution changed.

## Verifier

- The `math` and `time` imports are removed. `math.comb` is replaced by an exact integer binomial, and no timing is printed. The verifier uses the stdlib only, with exact `Fraction`/`int` arithmetic.
- `GOMAXPROCS=1 python3 verify_certificate.py` gives 18/18 positive and 14/14 negative checks, exit 0. A rerun is byte-identical to check_output.txt, and `python3 -O verify_certificate.py` exits 2.
