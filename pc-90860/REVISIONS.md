# Revision 2 of PC-90860 (answer to the review on issue #8096)

Date: 2026-12-28. All three points of the review are correct. None is disputed.

## Point 1: Theorem 5 is a truncated toy model (weakened: conclusions about the rotor model withdrawn)
The maintainer is right. Theorem 5 works in the 7-dimensional span of the charge states with $N=0$, $|n_x| \le 1$, and its operators are the truncations $P_7HP_7$, $P_7KP_7$, $P_7IP_7$. The subspace $\mathcal{V}_3$ is invariant only under these truncated operators, not under the rotor Hamiltonian.
- Exact (verifier `P18`): $\|(1-P_7)H\sqrt6 u_+\|^2 = 30,\ 250/27,\ 120$ at $J = 2, -10/9, -4$ (leakage into $|n_x| = 2$ states).
- Exact (verifier `P19`, negative control `N13`): an integer trial vector on $|n_x| \le 4$, $N=0$ has Rayleigh quotient $-8014589/2083670 < -3.846$ at $J=-4$, so by min-max the true ground energy of the ring is below $-3.846$, not $-3$.
- Numerical, scratch only (`_revision/float_ring.py`, floating point, not part of the verifier): with cutoff $M = 1,\dots,14$ the $N=0$ levels at $J=-4$ converge by $M \approx 6$ to $-3.846494$ and $-3.611898$ (non-degenerate, gap $0.2346$), and $D = \Upsilon \approx -181.94$ for $T \le 0.01$, so $T(D-\Upsilon) = 0$. This reproduces the maintainer's values. At $M=1$ the script recovers the toy values ($-3$ twice, $D \approx 144/121$).

Changes: Theorem 5 is titled and stated as a truncated toy model in `proof.md` (Section 6 and new Remark 5.1), `RESULTS.md`, `README.md` and the issue text. All conclusions of the first version about the rotor model drawn from Theorem 5 are withdrawn, including the chiral level crossing at $J=-4$, the "Drude-vs-stiffness separation" and the "order-of-limits obstruction" readings. The toy values are kept as an exactly solvable illustration of the formulas of Theorem 1 on a finite matrix model. Verifier messages for `P13`--`P15` and `N2`--`N4` now say "truncated toy ring". We did not redo Theorem 5 without truncation.

## Point 2: which model each result covers (fixed)
The sentence "five unconditional ... theorems directly on the exact `PC-90860` Hamiltonian" is replaced in `proof.md` Section 0, `RESULTS.md`, `README.md` and the issue text by a statement of the model each result covers:
- Theorem 1: every realization of the exact finite-volume model;
- Theorem 2: any finite graph with arbitrary real couplings (includes the exact model);
- Theorem 3: the exact Gaussian model;
- Theorem 4(1): only $J \equiv 0$; Theorem 4(2): only a bond-diluted model;
- Theorem 5: only a truncated 1D three-site toy ring;
- Corollary 6: a conditional reformulation for the exact model.

Theorems 4 and 5 give no result for the full Gaussian model. Section 5 of `proof.md` now opens with this scope note, and "showing unconditionally" in Theorem 4(2) is replaced by "in this bond-diluted model".

## Point 3: (C3) weight bound and the Kubo sign (weakened / fixed)
- (C3) bound: **withdrawn.** By Theorem 1(2) the disorder-averaged regular weight equals $L^{-2}\mathbb{E}\langle K\rangle - \mathbb{E}[D_L]$. Theorem 3 bounds the first term by $\sqrt{J_0^2+\Delta^2}$, so the bound would need $\mathbb{E}[D_L] \ge 0$, which we have not shown. (C3) now only requires finite, positive conductivity, and a remark keeps the exact identity and states that the bound holds whenever $\mathbb{E}[D_L] \ge 0$. Verifier `P17` checks the identity. Negative control `N14` uses the truncated toy ring at $J=-10/9$ ($D = -100/31$), where the regular weight $980/279$ exceeds $\langle K\rangle/3 = 80/279$ and $|J| = 10/9$.
- Kubo sign: **fixed.** In the proof of Theorem 1 the display now reads $-i\int_0^\infty e^{-\eta t}\langle[I(t),I]\rangle\,dt = -\sum_{E_a\ne E_b}\frac{p_a-p_b}{E_b-E_a}|I_{ab}|^2\frac{(E_b-E_a)^2}{\eta^2+(E_b-E_a)^2}$, and a sentence gives the real part. The next display and Theorem 1 itself already used the correct sign, so nothing downstream changes. Verifier `P16` evaluates the left side in exact complex rationals and `N15` rejects the version without the minus sign.

## Additional correction (not raised)
(C2) of Corollary 6 used $\limsup_L$. Theorem 1(4) only gives the necessary condition with $\liminf_L$, so (C2) now reads $\liminf_L \mathbb{E}[\Upsilon_L] \le \liminf_L \mathbb{E}[D_L] \le 0$ and is noted as a consequence of the finiteness part of (C3). "Exact Conditional Reduction" is renamed "Conditional Reduction".

## Verifier
`verify_certificate.py`: standard library only, exact `Fraction` arithmetic, no floats, no `time` import and no timing output. Result: `19/19` positive checks, `16/16` negative controls. A rerun is byte-identical to `check_output.txt`, and `python3 -O` exits with code 2.
