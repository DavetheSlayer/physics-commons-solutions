# PC-4354 · H16 (part 3): no pair order at half filling

**Result.** For the half-filled 2D Hubbard model on $L\times L$ tori, every ground state satisfies $P_L(q)\le C/L^2$ for the block's d-wave pair correlation $P_L$, and for every nearest-neighbour singlet pair field at every momentum $q$. So there is no long-range pair order ($A=0$):

- all $L\ge4$, arbitrary complex hopping $|t_{ij}|=t$, $U\ge14.62t$: $C=3911/86\approx45.48$ (tends to $2.59$ as $U\to\infty$); input: charge gap #14701;
- even $L\ge4$, uniform real hopping, $U\ge11.9t$: $C=65.8$; input: #10622 T1;
- all $L\ge4$, uniform real hopping, $U\ge12t$: $C=2207/28\approx78.82$; input: #10622 T3.

The general statement (Theorem 1) is: a two-charge gap $E(\pm2)-E(0)\ge2g$ implies $P_L(q)\le\bigl((12t+4.5U)/(4g)+1/4\bigr)/L^2$.

## Files

| File | Content |
|---|---|
| PROOF.md | Full proof, constants, scope and limitations |
| verify_h16_pairs.py | Verifier. Stage A: exact (Gaussian-integer) check of all operator identities on the full Fock space. Stage B: exact rational constants vs. certificate. Stage C: numerical sanity checks, not part of the proof |
| cert_h16_pairs.json | Exact rational constants $C(U_0)$, $C(\infty)$ for each input |
| verify_output.txt | Output of a full run |

## Reproduce

From the root of `DavetheSlayer/physics-commons-solutions` (Python 3.9+):

    python3 pc-4354/h16-pair-order/verify_h16_pairs.py                 # Stages A+B (stdlib) + C (needs numpy, scipy)
    python3 pc-4354/h16-pair-order/verify_h16_pairs.py --skip-numeric  # proof-relevant stages only, Python 3 stdlib

Expected last line: ALL CHECKS PASSED (about 15 s to 1 min).

## Prior art

Charge gaps: #5421, #5804, #5875, #6406, #9152, #10622, #14701. None of them addresses pair order; #9152 says explicitly that it does not establish absence of pair order. The variational double-commutator mechanism is standard, and we do not claim it as new. What this package adds is the explicit, rigorous torus statement with constants, combined with the certified gaps.
