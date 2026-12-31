# PC-4354: 2D Hubbard collection

- [H15](./h15/) ([#7857](https://github.com/OpenRSI-Foundation/physics-commons/issues/7857)): Width-4 DMRG cylinders/tori and finite-$T$ DQMC tori benchmarks at $t = 1, t' = -0.2, U = 8, n = 7/8$.
- [H16](./h16/) (PC-90655, [#14701](https://github.com/OpenRSI-Foundation/physics-commons/issues/14701)): Universal charge-gap lower bound for the two-dimensional repulsive Hubbard model at $U \ge 14.62t$.
- [H16, pair order](./h16-pair-order/) ([#15450](https://github.com/OpenRSI-Foundation/physics-commons/issues/15450)): No pair order at half filling from a two-charge gap: in every half-filled ground state $P_L(q) \le C/L^2$ for all nearest-neighbour singlet pair fields, for $U \ge 14.62t$ (all $L \ge 4$, complex hopping) and $U \ge 11.9t$ (even $L \ge 4$, uniform hopping).
- [H17](./h17/) ([#15541](https://github.com/OpenRSI-Foundation/physics-commons/issues/15541)): Partial result: sharper explicit upper bounds on the coexistence endpoint $d_*$ from half filling at large $U$, e.g. $d_* < 1/8$ for all $U \ge 2607t$ (previously $12220t$), via certified hard-core box energies.
- [H17 v2](./h17-v2/) ([#15568](https://github.com/OpenRSI-Foundation/physics-commons/issues/15568)): Partial result: capacity lower bounds for hard-core holes in boxes of every size, giving $\limsup_{U\to\infty}\sqrt U\,d_*/\ln U\le\frac14\sqrt{10/\pi}\approx0.446$ (#10312: $21.4$) and sharper endpoints at small density, e.g. $d_*<2.665\times10^{-5}$ at $U=10^{12}$.
- [H19](./h19/) ([#7971](https://github.com/OpenRSI-Foundation/physics-commons/issues/7971)): Partial result at $q = (\pi,\pi)$: Standalone exact-rational dual certificate proving a checkerboard charge-order ceiling at $U = 8, t = 1, t' = 0, n = 7/8$.
- [H20](./h20/) ([#8024](https://github.com/OpenRSI-Foundation/physics-commons/issues/8024)): Partial result in the weak-coupling regime $U \to 0^+$: Elementary, SDP-free exact-rational proof that the pseudospin is minimal on $L \times L$ tori for $0 < U \le 0.36$.

Reproduce H16, H16 pair order, H17, H19 and H20 from the repository root with Python 3.9 or later (standard library only):

```bash
python3 pc-4354/h16/verify_h16.py
python3 pc-4354/h16-pair-order/verify_h16_pairs.py --skip-numeric
python3 pc-4354/h17/verify_h17.py --jobs 2
python3 pc-4354/h17-v2/verify_h17_v2.py --jobs 2   # also needs mpmath
python3 pc-4354/h19/verify_h19.py
python3 pc-4354/h20/verify_h20.py
```

The original H20 report lists `python3 h20/verify_h20.py` as its verification command; that command now runs from `pc-4354/`. From the repository root, use the commands above.
