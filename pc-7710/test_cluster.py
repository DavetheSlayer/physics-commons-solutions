import sys; sys.path.insert(0,'.')
from cluster_ps import *
import time
# Kuang star: center 0, leaves 1..4, each bond weight 1/2
star=(5,[(0,k,0.5) for k in range(1,5)])
t0=time.time(); print("star W*",threshold(*star), time.time()-t0, flush=True)
# single bond weight 1
print("bond W*",threshold(2,[(0,1,1.0)]),"expected",1+3**0.5, flush=True)
# 2x2 plaquette: each bond in 2 plaquettes -> w=1/2
print("plaquette W*",threshold(*grid_cluster(2,2,lambda o,x,y:0.5)), flush=True)
# 2x3 (x along 3): x-bonds: each x-bond in (2 x-positions)*(1)... compute weights uniform: count translates containing a bond
# 2(y) x 3(x) block: x-bond positions: 2 per row *2 rows=4; a given lattice x-bond is contained in 2*2=4 translates -> w=1/4 ; y-bond positions 3, contained in 3*1=3 translates -> w=1/3
n,b=grid_cluster(3,2,lambda o,x,y:0.25 if o=='x' else 1/3)
print("2x3 uniform W*",threshold(n,b), time.time()-t0, flush=True)
