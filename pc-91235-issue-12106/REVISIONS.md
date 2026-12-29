# Revisions -- PC-91235 (Physics Commons issue #12106, first filed as PC-090941)

## Revision 2 (2026-12-28)

Answers the review by @Schuture on #12106 (Dec 28, 2026, 11:39 PM CST), which has three numbered points.

### Point 1: re-file under PC-91235 (proposal #10980) -- fixed

- The question answered here is proposal #10980, accepted as PC-91235. PC-90941 (proposal #8114) is the tightness of the discrete-time annealed-importance-sampling oracle bound for geometric annealing; this submission makes no claim about it. The ID is corrected in:
  - the issue title and fields of #12106 (by publish.py);
  - proof.md (title, filing note, Sections 1, 8 and 9);
  - RESULTS.md, log.md (title, history note, new Revision 2 entry);
  - verify_certificate.py (docstring, printed header) and check_output.txt (regenerated).
- The corrected package is in the new folder `pc-91235-issue-12106/` (no folder `pc-91235/` exists on main; the new name follows the precedent of `pc-91247-issue-12113/`). The original files in `pc-090941/` are unchanged as history, and `pc-090941/MOVED.md` points here.

### Point 2: account for the answer No in #12084 and #12069 -- fixed

- #12069 (N. Polikarpova) and #12084 (D. Titov, accepted) answer PC-91235 **No**. They are now credited in proof.md (filing note, Section 1, Sections 8 and 9), RESULTS.md and the issue body, with priority for the negative answer.
- Removed every statement that the question is open or that this work brackets it "from both sides": proof.md Section 1 summary, the Theorem 2 and Theorem 4 framing ("rules out resolving No", "localizing the open question"), the Corollary of Section 6, and the old Section 8 "What Remains Open" with its "toward Yes" and "toward No" routes. Section 8 is now "Status of the Question".
- New proof.md Section 9 and RESULTS.md "What is added" say what this package adds beyond those works: functional-inequality lower bounds for an explicit family (Theorem 1), a limitation of Proposition 1-type packings (Theorem 2), Proposition 1 in k coordinates at every (d, k) (Theorem 3), a fixed-dimension upper bound (Theorem 4) and a stagewise variance bound (Theorem 5). Theorem 3 is stated to be weaker than #12069 and #12084 where they apply.
- Theorem 3 is presented as a direct extension of Proposition 1 of #10980: that proposition in k coordinates, times a standard Gaussian, with new constants (R = 8 sqrt(k), r = 2 sqrt(k), w = 2/5 as before, c = 7500, threshold 3/4, C_0 = 3 x 10^7 in place of 2 x 10^8). It is no longer called a main new lower bound or "sharpened". The verifier records the parameter map (R7) and NC13.

### Point 3: correct Theorem 1 -- fixed (constant corrected; sharpness withdrawn)

- Opened arXiv:2507.11236v4 (PDF, Section 2.2). Eq. (2): Var_mu[f] <= C E_mu[|grad f|^2]; eq. (3): Ent_mu[f] <= C' E_mu[f^{-1} |grad f|^2]. In this normalisation linearisation (f = 1 + eta g, eta -> 0) gives Ent = eta^2 Var(g)/2 + O(eta^3) and E[f^{-1}|grad f|^2] = eta^2 E|grad g|^2 + O(eta^3), so only C_mLSI >= C_PI/2. A standard Gaussian has C_PI = 1 and C_mLSI = 1/2, so the old claim C_mLSI >= C_PI was false.
- Theorem 1(3) now reads C_PI > (2(M-d+1)/(e(Lbar+1)))^{(Lbar+1)/4} - 1 and C_mLSI >= C_PI/2. The C_PI and P^(T) bounds are unchanged.
- The claims "sharp", "proves sharpness of the coupled exponent" and "resolves the tightness" are withdrawn (not proved): our exponent is (Lbar+1)/4, while the upper bound of He et al., Theorem 2, has Lbar+1 in O(lambda^2)^{Lbar+1}, and the bases differ. "Sharp" is removed from the theorem name and the proposed title.

### Other changes

- Verifier: removed `import time` and the timing line, so check_output.txt is byte-identical on rerun. Added `verify_revision_2()` with 60 exact checks (R1 problem identity, R2 earlier answers, R3 Gaussian normalisation C_PI = 1, C_mLSI = 1/2, R4 linearisation coefficient 1/2, R5 corrected Theorem 1(3) benchmark, R6 exponent ratio 1/4, R7 Theorem 3 versus Proposition 1). New negative controls NC9-NC13 reject the old ID, C_mLSI >= C_PI, the sharpness claim, "still open", and Theorem 3 as unrelated to Proposition 1. Totals: 386 exact checks + 13/13 negative controls, exit 0; `python3 -O` exits 2. The Theorem 1-5 checks and NC1-NC8 are unchanged.
- Wording: "No-Go" became "limitation" (Theorem 2), "decoupling" became "stagewise variance bound" (Theorem 5), and "unconditional", "rigorous" and "sharply bracket" were removed. The verifier now states that it checks the exact rational inputs, while the analytic steps are in proof.md.
- Proposed title (title_new.txt): corrected ID, "Sharp" removed, Theorem 3 described as an extension of Proposition 1, "regime localization" replaced by the fixed-dimension upper bound.

## Revision 3 (2026-12-29)

Answers the review by @Schuture on #12106 (Dec 29, 2026, 4:07 AM CST), which has one numbered point. Builds on the published Revision 2; the Revision 2 record above is kept as history.

### Point 1: present Theorem 5 as a known step from He, Lei, Shao, and Zhang -- fixed

- Opened arXiv:2507.11236v4 (PDF). Theorem 6 bounds the Poincaré constant of the restricted Gaussian dynamics by exp(integral from 0 to T of theta_s ds) when the conditional covariance is at most theta_s. Its proof in Section D.1 derives the differential inequality for the expected conditional variance. Section 1.2 applies it with theta_s = 1/s + L_s/(s(1+s)), from their Condition 1.
- Theorem 5 is the same estimate integrated over [s1, s2], with L_s <= Lbar. Integrating (Lbar+1)/s - Lbar/(1+s) gives exactly the factor (s2/s1)^(Lbar+1) ((1+s1)/(1+s2))^Lbar; successive dyadic stages are repeated applications.
- Attributed to He, Lei, Shao, and Zhang in proof.md (Sections 1, 7 and 9), RESULTS.md and the issue body. Removed from the lists of added results in all three. What this work adds beyond #12069 and #12084 is now Theorems 1-4.
- Additional correction: the outer inequality of Theorem 5 is now non-strict. The previous strict inequality, stated for every f in L^2, failed for constant f, where both sides are zero. It remains strict whenever the expected variance at s2 is positive.

### Other changes

- Verifier: added verify_revision_3() with 36 checks and negative controls NC14-NC17. NC14-NC16 reject Theorem 5 presented as new or listed among the added results in proof.md or RESULTS.md; NC17 rejects the old strict inequality for constant f. The verifier now reads proof.md and RESULTS.md. Totals: 422 checks + 17/17 negative controls, exit 0; python3 -O exits 2.
- Title: no change. The current title does not mention Theorem 5.
