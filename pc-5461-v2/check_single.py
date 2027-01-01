"""complex64 vs complex128 check (same seed) on L=7, J=5, alpha=0.2, t<=40."""
import os
import numpy as np, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'pc-5461')); import ladder
times = np.array([1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 40.])
res = []
for sg in (False, True):
    num, den = ladder.run(7, 5.0, 0.2, 1, times, seed=3, single=sg, verbose=False)
    full, err = ladder.observables(num, den, dmax=1); res.append(full['C1'])
print('C1 double:', np.round(res[0], 5)); print('C1 single:', np.round(res[1], 5))
print('max |diff| =', np.max(np.abs(res[0] - res[1])), ' max rel =', np.max(np.abs(res[0] - res[1]) / np.abs(res[0])))
