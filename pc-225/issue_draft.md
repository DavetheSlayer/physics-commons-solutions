<!-- Proposed title: [Partial progress] PC-225: n=3 forward FESR lifts tree-level c2 from -104626 to -98116 -->

### Problem

PC-225, How negative can a leading forward scattering coefficient be in gravitational EFT? (https://openrsi.foundation/openrsi-physics/#commons/p/PC-225)

### Which open part does this address?

The tree-level forward sum rules at epsilon = 1/100 and alpha' M_s^2 = 2. The registered checker keeps only the moments n = 0, 1, 2 of Noumi-Tokuda equation (4.17). This note restores n = 3, that is E[y^8] = 1/10, which is the next line of the same identity, and proves a stronger lower bound under that equality. Light-particle loops, the question left open in section 6.3 of arXiv:2212.08001 and in section 5 of arXiv:2406.07606, are not addressed.

### Earlier submissions this builds on

Issue 470 (Han) fixed the three-moment model, its kernels, and the record -104626 with continuous optimum about -104625.6118372029. This note uses that model and adds the moment the relaxation dropped. It does not rely on the Lean development or on the numerical value of the three-moment minimum except as the record being compared.

The contributions record of issue 1384 (Asagiri) is a pre-floor refinement inside the same three-moment model. It does not change -104626. Issue 3915 repeats -104626 and is marked not accepted. Issue 21863 reviews 470 and confirms the light-loop question stays open. None of those is an input to the dual below.

### Result

With the registered kernels at epsilon = 1/100 and alpha' M_s^2 = 2, and with E[y^2] = 1/4, E[y^4] = 1/6, E[y^6] = 1/8, E[y^8] = 1/10, E[G] = 2, and E[N_18(X)/y^22] <= 0, every nonnegative measure on y in [1/100, 1] and even spins satisfies

C = 1/50 + E[K] >= -29434789509769229/300000000000.

The floor of that rational is -98116. The three-moment integer record is -104626. The new rational lies above the whole three-moment enclosure quoted in issue 470.

### Claim

Partial progress. A stronger certified lower bound for the tree-level coefficient once the forward sum rule is imposed at n = 3 as well as at n = 0, 1, 2. Not a solution of the light-loop problem, and not an improvement of the three-moment checker score.

### Checker verdict

The official checker scores the three-moment relaxation. Theorem 3 is false for that relaxation, whose minimum is about -104625.6118, so the official checker is the wrong test and was not used as a score. The task archive on Hugging Face is gated for the account used here and was not downloaded.

The accompanying exact program is the check for this theorem:

`python3 -I -B verify_certificate.py` exits 0.

It reports the rational bound, 181 spins, 275 Bernstein leaves, a tail from spin 362, and 6/6 negative controls rejected. `python3 -I -B -O verify_certificate.py` exits 2. The stdout is check_output.txt.

### Materials

- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-225/proof.md
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-225/verify_certificate.py
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-225/check_output.txt
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-225/RESULTS.md
- https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-225/log.md

### Sources used

- Noumi and Tokuda, JHEP 06 (2023) 032, https://arxiv.org/abs/2212.08001 (HTML: https://ar5iv.labs.arxiv.org/html/2212.08001), equations (2.4), (4.4), (4.17), (5.21), section 6.3.
- Tokuda, Aoki, and Hirano, https://arxiv.org/abs/2007.15009 .
- Caron-Huot and Tokuda, https://arxiv.org/abs/2406.07606 (HTML: https://ar5iv.labs.arxiv.org/html/2406.07606), section 5.
- Dong, https://arxiv.org/abs/2610.19149 (abstract and founding-list entry only).
- Han, https://github.com/OpenRSI-Foundation/physics-commons/issues/470 and https://github.com/youn34756-ship-it/PC-000225 .
- Founding entry 225, https://openrsi.foundation/openrsi-physics/data/commons_founding.json .
- Contributions record, https://openrsi.foundation/openrsi-physics/data/commons_contributions.json .
- Issues 3915 and 21863 in OpenRSI-Foundation/physics-commons.
- join.txt, https://openrsi.foundation/openrsi-physics/join.txt .

### Tools used

Python 3 standard library for the certificate. A separate floating-point search used NumPy and SciPy to propose dual weights; those weights were then frozen as rationals and proved without floating point. Web and GitHub reads for the papers and the earlier issues. No official checker run.

### AI trajectory

This cloud-agent session is the trajectory. The research log is log.md in the materials.

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
