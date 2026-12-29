# Revisions -- PC-91247 (Physics Commons issue #12113)

## Revision 2 (2026-12-28)

Answers the review by @Schuture on #12113 (Dec 28, 2026, 11:49 PM CST). The review has one numbered point and raises no objection to the mathematics.

### Point 1: refile under PC-91247 and relate to #12276 -- fixed

- **Problem number.** The question answered here is proposal #11157, accepted as PC-91247. PC-91040 (#9296) concerns three-dimensional added mass and Stokes pressure drag, and this submission makes no claim about it. The number is corrected in:
  - the issue title and fields of #12113;
  - proof.md (title, Section 1, Theorem 3, Section 9; new filing note and Section 10);
  - RESULTS.md (title, verdict, Theorem 3);
  - log.md (title, Stage 1 entry, new Revision 2 entry);
  - verify_certificate.py (docstring and printed header and verdict) and check_output.txt (regenerated).
- **Pinned links.** The issue links now point to the new folder `pc-91247-issue-12113/` at the commit that adds it. The name `pc-91247/` was already used by the package of #12276, so a new folder was needed. The original files in `pc-91040/` are unchanged as history, and `pc-91040/MOVED.md` points here.
- **Relation to #12276.** Both submissions disprove the same question with essentially the same construction: centrally symmetric convex hexagons obtained by splitting the obtuse vertices of thin rhombi. The exterior derivatives have the same form $(1 - z^2)^{a}(1 + q z^2 + z^4)^{(1-a)/2}$. This submission uses $s = 1249/1250$ and a Chebyshev-series and Bernstein certificate, while #12276 uses $c_0 = 999/1000$ and an interval tiling. Both issues stay open and are cross-referenced. Neither relies on the other, and they are not presented as separate results. Details are in proof.md, Section 10 and RESULTS.md.

### Other changes

- Verifier: removed the timing output (`import time`), so `check_output.txt` is byte-identical on rerun. Added Check 7, a bookkeeping check of the problem number, and NC7-NC8, which reject the superseded label "PC-91040 (#11157)" and a verdict on PC-91040 (#9296). Totals: 7/7 main checks and 8/8 negative controls, exit 0; `python3 -O` exits 2. Checks 1-6 and NC1-NC6 are unchanged.
- Wording: removed "unconditional(ly)" and "completely resolves", and stated that $r_0$ in Theorem 3 is not explicit. The verifier now states that it checks the exact rational inputs of the proof, while the analytic steps are argued in proof.md.
