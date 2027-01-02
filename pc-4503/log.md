# Research log, PC-4503

Times are UTC on 2027-01-02.

## 19:20. Statement and duplicates

Fetched `commons_founding.json` and `join.txt`. Entry 4503 is partially resolved, verification listed as lean, checker scope narrower than the prose statement. The statement used in `proof.md` is the `statement` field, not the checker scope.

GitHub search `PC-4503` in OpenRSI-Foundation/physics-commons returned nine issues. The relevant ones are:

- 2682, closed, labels `type:solution`, `checker-failed`, `accepted`. Bo Chen, grade A. The Commons record says the main claim is not verified.
- 18259, open solution review. Reproduced the Python checks and reported that the Lean file has nine finite lemmas and no `sorry`.
- 6236, open problem review. Calls the thermal clause ambiguous and the problem still open because the checker wanted `Solution.lean`.

Also seen and not used as results: 6254 (PC-251, translation-invariant memory) and 6255 (PC-10670, homogeneous stabilizer memory). They are different problems.

## 19:30. Literature

Opened the PDFs of:

- Hayden, arXiv:2611.21749. Section 8.3 says the active cells form a fractal of exponent in `[2.29, 2.41]` inside the padded cube, and that positive density with joint stability remains open. Proposition 5.7 gives `L_k = Lambda^{2k+4}`. Lemma 5.4 gives `|Q_m| <= |Q_0| mu_cell^{2k+2}` with `mu_cell <= 600 m_sub^2`.
- Balasubramanian, Davydova, Lin, arXiv:2605.10943. Theorems 1.1 and 1.2: thermal memory and a bounded-density embedding. Bounded density there is an upper bound of O(1) cells per unit ball, not a positive fraction of the padded cube. Perturbative stability is deferred in that paper.
- Yuan, arXiv:2612.02133. Theorem 11: unperturbed self-correction in `D >= 3` with `n` of order `L^D`. No perturbative gap is claimed.
- Morris and Malz, arXiv:2612.50839. Theorem 1.1(c) names the BDL code, and Figure 2 says that case is not proved in the manuscript.
- Yin, Li, Placke, Khemani, arXiv:2611.29689. Already recorded on the problem as the redundancy no-go. Not re-proved.

Read Chen's `PROOF.md` at commit `875115b`. The packing is a multi-scale displacement. The stability half quotes a Lean repository and Nachtergaele-Sims-Young. Issue 18259 confirms the Lean file does not contain the thermal proof.

## 19:45. Routes

Route A, confirm or refute 2682 in full. Stopped. The thermal half depends on cone acyclicity and a zero-spillover witness family that are not in the printed Hayden paper. Re-deriving them is a different project, and repeating 2682 is not a new result.

Route B, obstructions. Yin's no-go is already settled on the problem. A translation-invariant obstruction is PC-251, not this problem. No new obstruction was found.

Route C, the geometric gap. This is the route written up. The printed multiplier gives `N = O(L^{2.41})` by an integer comparison `M_0^{100} < Lambda^{41}`, and the certificate rejects `M_0^{100} < Lambda^{40}`. A descending displacement schedule with finest scale `10^{900}` has a Bernstein margin for growth exponent `5/2` and a negative exponent for growth exponent `3`.

## 20:10. Dead ends inside route C

A per-level grid of side `ceil(F^{1/3})` multiplies the wasted volume by 8 at each level. After `m` levels the density is at most `8^{-m}`, which tends to 0. That construction was dropped.

A single scale at `S = N^{1/3}` makes the mesh `N^{0.3}`, so the range grows with `N`. The schedule has to stop at a fixed finest scale.

A density bound of 8 on the trilinear field gives probability `512 (h/S)^3`. A fixed factor 512 at every scale blows up over `log log N` scales. The writeup uses the probability-integral transform so the displacement is uniform and the factor is `1 + O(S^{-1/20})`, which is summable.

The claim `ln(10) < 23/10` is false: `exp(2.3) < 10`. The certificate uses `exp(12/5) > 10`.

## 20:40. Certificate

`python3 -I -B verify_certificate.py` exits 0 with 36 checks and 10 negative controls. A second run is byte-identical. `python3 -I -B -O verify_certificate.py` exits 2.

## Not claimed

No spectral gap, no memory time, and no removal of hypotheses H_disp and H_sec.
