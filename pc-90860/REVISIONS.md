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

# Revision 3 of PC-90860 (answer to the round-2 review on issue #8096)

Date: 2026-12-28 (America/Chicago). Answers the review posted by @Schuture on 2026-12-29 04:52 UTC. Both points are correct. None is disputed. Revision 2 above is unchanged.

## Point 1: no progress on Milestones 1--2; no parameter point classified (weakened: claim withdrawn)
The maintainer is right. Milestone 1 asks for a positive lower bound on $\liminf_L L^{-2}\sum_x\mathbb{E}|\langle e^{i(\theta_0-\theta_x)}\rangle_L|^2$ at $J_0=0$; Milestone 2 asks whether $\lim_{T\downarrow 0}\sigma_-(T)=\infty$ at $J_0=0$ for large $\Delta$. We checked each result:
- Theorem 1(4) gives $\sigma_-(T)=+\infty$ only if $\liminf_L\mathbb{E}[\Upsilon_L]>0$ or $\liminf_L\mathbb{E}[D_L]>0$. Neither is shown at any parameter point, and the hypothesis is not automatic (truncated toy ring, $J=-10/9$: $D=\Upsilon=-100/31<0$; negative control `N18`).
- Theorem 3(2) (half-flux periodicity at $J_0=0$) is a symmetry of $\bar F_{L,T}$. It is compatible with averaged stiffness of either sign (negative control `N17`: two even $(\pi/L)$-periodic functions with $F''(0)/L^2=\mp4$), so it bounds neither the stiffness nor the conductivity.
- Theorem 3(3)--(4) bound only the unsquared correlator $\mathbb{E}\langle e^{i(\theta_0-\theta_x)}\rangle$. At $J_0=0$ we have $\beta_N=0$ and $r=0$, so they only restate that it vanishes for $x\ne0$. They give no bound on the squared correlator (positive check `P20`: symmetric binary ensemble on a 3-site ring, $\mathbb{E}[O]=\mathbb{E}[\langle\sigma_0\sigma_1\rangle O]=0$ while $\mathbb{E}[O^2]=137/256$).
- Theorems 2, 4, 5 and Corollary 6 do not touch either Milestone quantity.

Changes: the statement "partial progress toward the main Task and Milestones 1--2" is withdrawn in the issue text; `proof.md` Section 0, `RESULTS.md` and `README.md` now say plainly that no parameter point is shown to be metallic or non-metallic and that no progress on Milestones 1--2 is claimed. Theorem 3(2) no longer calls $J_0=0$ "Milestones 1--2" without qualification. "Any long-range phase order in $\mathcal{R}_{\mathrm{Nish}}$ is unconditionally glassy" is replaced by a statement that only the unsquared correlator is bounded and that glass order in $\mathcal{R}_{\mathrm{Nish}}$ is not shown. "Unconditional" is dropped from the name of Theorem 1(4), with a note that its hypothesis is not shown. The remaining-gaps list of Corollary 6 no longer calls $\mathcal{R}_{\mathrm{Nish}}$ a phase-glass region. New Remark 3.2.

## Point 2: credit to Morita--Ozeki--Nishimori (fixed)
We opened S. Morita, Y. Ozeki and H. Nishimori, "Gauge theory for quantum spin glasses", arXiv:cond-mat/0508511 and checked the equations the maintainer cites:
- Eq. (38): for the transverse-field Ising model, $[\langle\sigma^z_i\sigma^z_j\rangle_{K,h}]=[\langle\xi_i\xi_j\rangle^{\mathrm{cl}}_{K_p}\langle\sigma^z_i\sigma^z_j\rangle_{K,h}]$, the identity relating the quantum correlator to the classical Nishimori-line correlator; Eq. (39) is the resulting bound.
- Eqs. (49)--(50): the same identity and bound for the spin-1/2 quantum gauge glass; Eqs. (53)--(55): $m(K,K_p)^2\le m^{\mathrm{cl}}(K_p,K_p)$, which restricts ferromagnetic order to $K_p>K^{\mathrm{cl}}_{p_c}$.
- Not raised by the maintainer but relevant: Eqs. (56)--(58) give the 2D correlation-length bound $\xi_m\le2\xi^{\mathrm{cl}}_m$, the same square-root mechanism as our exponent $\|x\|_1/2$; and Eqs. (4), (9) already write the gauge transformation of the Gaussian distribution and say the method applies to it.

Changes: new Remark 3.1 in `proof.md` presents Theorem 3(3)--(4) as a rotor adaptation of [MON]. We claim as specific only (i) the quantum rotor version with the $\mathbb{Z}_2$ gauge unitary on the rotor Hilbert space and i.i.d. Gaussian couplings, and (ii) the explicit cone $\mathcal{R}_{\mathrm{Nish}}=\{9J_0^2(J_0^2+\Delta^2)<\Delta^4\}$ with the bound $\sqrt{4/(3(1-r))}\,r^{\|x\|_1/2}$ (from Ginibre domination and the self-avoiding-walk count, in place of the classical critical point, which is not explicit). The Theorem 3 heading, parts (3)--(4), `RESULTS.md`, `README.md` and the issue text carry the citation, and [MON] is added to the sources. Positive check `P21` verifies the Gaussian gauge identity of the coupling density with $\beta_N=J_0/\Delta^2$ (the Gaussian case of [MON, Eq. (9)]); negative control `N19` rejects the wrong temperature $J_0/(2\Delta^2)$. `P11` already used the binary distribution of [MON, Eqs. (3), (8)].

## Verifier
`verify_certificate.py`: standard library only (`sys`, `fractions`), exact `Fraction` arithmetic, no floats, no timing output. Result: `21/21` positive checks, `19/19` negative controls. A rerun is byte-identical to `check_output.txt`, and `python3 -O` exits with code 2.
