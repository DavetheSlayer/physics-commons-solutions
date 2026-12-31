
import numpy as np, sys, json, subprocess, os
from kag import Cluster, mf_matrix, bogoliubov, lam_min, expectations
import ksbmft
CLUSTERS={12:((2,0),(0,2)),24:((2,0),(0,4)),36:((2,2),(-2,4)),48:((4,0),(0,4))}
def map_fields(cl,Ak,Bk):
    A=np.zeros(len(cl.bonds),complex); B=np.zeros(len(cl.bonds),complex)
    for b in range(len(cl.bonds)):
        m,n=cl.celllist[b//6]; r=b%6
        idx=6*((m%2)*2+(n%2))+r
        A[b]=Ak[idx]; B[b]=Bk[idx]
    return A,B
def get_F(cl,A,B,lam):
    X,Y,T,om=bogoliubov(mf_matrix(cl,A,B,lam))
    return np.linalg.solve(X.conj().T,Y.conj().T),om.min()
def write_input(fn,cl,F):
    with open(fn,'w') as f:
        f.write('%d %d\n'%(cl.N,len(cl.bonds)))
        for i,j in cl.bonds: f.write('%d %d\n'%(i,j))
        for z in F.ravel(): f.write('%.17g %.17g\n'%(z.real,z.imag))
def finite_sc_lambda(cl,A,B,S):
    from kag import solve_lambda
    return solve_lambda(cl,A,B,S)
