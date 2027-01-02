# PC-4503 results

Partial progress only. The memory problem is not solved.

## Proved

Theorem 1. With Hayden's printed parameters `Lambda = 54 * 10^23`, `m_sub = 4002 Lambda`, and `mu_cell <= 600 m_sub^2`, every level-`k` complex embedded in the published cube of side `L_k = Lambda^{2k+4}` has at most `|Q_0| L_k^{241/100}` active cells. The active fraction is at most `|Q_0| L_k^{-59/100}`. The exponent `2.41` is sharp for these integers: the certificate rejects the stronger ceiling `2.40`.

Theorem 2. If each parent has at most `F = 600 m_sub^2` children inside a max-norm ball of radius `10^4 Lambda`, and at most six sectors meet a unit ball, then the finest cells have max-norm growth at most `C_g (1+r)^{5/2}` with `C_g < 10^85`.

Theorem 3. Any point set with that growth and `C_g <= 10^85`, once it has at least `10^{2700}` points, injects into a cube of side at most `1000 ceil(N^{1/3})` with density at least `10^{-12}`. Pairs at distance at most 8 move to distance at most `10^{820}`. The range does not grow with `N`.

Theorem 4. The same scale schedule has Bernstein exponent `11/100 > 0` for growth `5/2` and exponent `-2/5 < 0` for volume growth `3`. The packing margin does not close for `(1+r)^3`.

## Not proved

No bulk gap, no splitting bound, and no memory lifetime, for the published Hamiltonian or for the repacked one. Issue 2682 claims those statements. This note does not confirm them. The two geometric hypotheses in Theorem 2 are assumptions, not printed lemmas.

## Certificate

`python3 -I -B verify_certificate.py` exits 0.

```
checks = 36
negative_controls = 10
ALL PASSED
```

`python3 -I -B -O verify_certificate.py` exits 2.

## What remains open

Joint thermal and perturbative stability at positive active density. The repacking shows that the printed cell-growth bound is compatible with a constant fraction and a size-independent range. It does not show that a local thermal bath for the new metric preserves the witnesses.
