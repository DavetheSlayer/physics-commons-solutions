# PC-91258 -- Revisions

## Revision 2 (2026-12-29): response to the review of issue #12178

Review by @Schuture (2026-12-29). Summary of changes: central symmetry is an explicit hypothesis everywhere; the angle argument is written out with each ingredient proved or cited to Zhang and Cui's analysis; the former Theorem 2(b), Theorem 3 and Corollary are withdrawn and kept as unproved sketches.

### Point 1 -- central symmetry (fixed)

> Please add central symmetry, which is part of the PC-91258 statement, as a hypothesis of every theorem, the corollary and the issue claim, or give a full proof that coexistence forces it, since proof.md section 1.1 currently only asserts this.

We have no proof that coexistence forces central symmetry, and the antipode argument we rely on (Zhang and Cui, section "Why antipodes must occur") uses the half-turn symmetry. Central symmetry is now hypothesis (CS), stated in Section 1 of `proof.md`, in the statements of Theorems 1, 2(a) and 4, in `RESULTS.md` and in the issue claim. The sentence of the old Section 1.1 that asserted that coexistence forces central symmetry is removed. The corollary is withdrawn (Point 3). The verifier checks that every theorem statement in `proof.md` contains the hypothesis (CS), and negative control NC15 checks that the old assertion is gone.

### Point 2 -- the angle argument (fixed)

> Please make the angle argument complete in proof.md by defining z (the verifier compares points at polar angles theta and theta + pi/2 + z) and by proving, or citing precisely, the perpendicular pairing at extrema, the equality contacts for F_plus and F_minus, D >= ab, the radial step rule and the monotonicity lemma, crediting Zhang and Cui's analysis linked from issue #11259 where you use it, including the near-disk theorem behind the corollary.

New `proof.md` Section 1 (sources: X. Zhang and Z. Cui, *Can both magnetic fours coexist?*, [proof.md at commit 62808fe](https://github.com/DelicateNorman/opposite-magnetic-fours/blob/62808fe93499d533763b2603ecbd2ea0f34c9a86/proof.md), cited by section heading because the document has no numbered sections):

- **Definition of $z$** (Section 1.1): $A, B$ at polar angles $\theta$ and $\theta + \pi/2 + z$, $|z| < \pi/2$; $F_\pm$ are even in $z$, so the verifier uses the absolute deviation. The four-step competitor identities ($2F_-$ for $A, B, -A, -B$; $2F_+$ for $A, -B, -A, B$) are derived explicitly and checked exactly by the verifier.
- **Antipodal itinerary** (Lemma 1.1, uses (CS)) and **equality contacts for $F_+$ and $F_-$** (Lemma 1.2): cited, sections "Why antipodes must occur", "Global comparison from one circle", "Two envelopes of the same shape", with an outline.
- **Perpendicular pairing at extrema** (Lemma 1.3): cited, section "Perpendicular partners at extrema", with the two flight-centre relations and the short deduction.
- **Constants $C_\pm = 2H(a^2+b^2) \pm ab$** (Lemma 1.4) and admissibility $a^2 + (1-b)^2 < 1$ (1.3): cited, sections "Fixing the two constants" and "The short arc is the flight", with proof of Lemma 1.4. We no longer call the admissibility domain sharp.
- **$D \ge ab$** (Lemma 1.5), **radial step rule** (Lemma 1.6), **monotonicity lemma** (Lemma 1.7): stated by Zhang and Cui (sections "Fixing the two constants", "A test away from the disk", "One endpoint can suffice"); complete proofs are now in `proof.md`. Lemma 1.8 proves the corner monotonicity of $C_\pm$ used in Theorem 4.
- **Near-disk theorem** (Remark 1.9): credited to Zhang and Cui (sections "Relative roundness" to "The angular contradiction"); not claimed as ours. Its constants are not uniform as $a_0 \to 1$ (their section "Limits of the argument").
- Theorem 1 now credits the flight-centre relations, the perpendicular pairing and $C_\pm$ to Zhang and Cui and says what it adds. Theorem 4 is presented as an application of their angle test (they certified $0.58 \le a \le 0.62$, $0.38 \le b \le 0.42$); its proof now also covers $z \in [z_{\text{top}}, \pi/2)$ explicitly.
- The title of Bialy's paper is corrected to *Magnetic billiards: duality and Radon property* (arXiv:2610.33782v2).

### Point 3 -- Theorem 2(b), Theorem 3 and the Corollary (weakened: withdrawn)

> Please either write out full proofs of Theorem 2(b) and Theorem 3 (in particular the uniform estimates and limiting inequality for lambda* = 1, where the script only checks 1/2 > 1/4, the derivation for lambda* = infinity, and explicit step costs d1 and d2 with both step exclusions shown for all small b/a) or withdraw these claims and the corollary and describe them as unproved sketches.

We could not write complete proofs. The former Theorem 2(b) (uniform exclusion of $a \to 1^-$), the former Corollary (all-field uniform near-disk rigidity) and the former Theorem 3 (exclusion of $b/a \le \kappa_0$) are **withdrawn**. `proof.md` Sections 4 and 5 keep the original text as labelled unproved sketches, each with a list of what is missing. Theorem 2(a) (exact identities for $F_-$ at $a = 1$) is kept. The corresponding verifier checks are relabelled "Sketch S2" and "Sketch S3 (not a proof)"; negative controls NC9-NC12 and NC16-NC17 reject the withdrawn versions (for example NC9 shows that Zhang and Cui's near-disk constant degenerates as $a_0 \to 1$, and NC10 that the elementary two-step bound fails at $\lambda = 2$). The issue claim, `RESULTS.md` and the proposed title are updated.

### Verifier

`GOMAXPROCS=1 python3 verify_certificate.py`: exit 0, **548/548 exact rational checks + 19/19 negative controls** (Theorem 1: 222; Section 1 lemmas and hypothesis checks: 80; Theorem 2(a): 26; Sketch S2: 148; Sketch S3: 41; Theorem 4: 31). `check_output.txt` regenerated; a rerun is byte-identical; `python3 -O` exits 2. Stdlib only (`sys`, `fractions`), no floats. The verifier now reads `proof.md` and `RESULTS.md`, so edits to those files can change its output.
