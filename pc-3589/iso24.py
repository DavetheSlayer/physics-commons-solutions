#!/usr/bin/env python3
"""Check: NN (J1) bond graphs of 24-I [(2,0),(0,4)] and 24-II [(2,0),(1,4)] are isomorphic; J1+J2 colored graphs are not."""
import networkx as nx
from networkx.algorithms import isomorphism as iso
from edlib import *
def G(t,withJ2):
    g=nx.MultiGraph(); g.add_nodes_from(range(t.N))
    for i,j in t.J1(): g.add_edge(i,j,c=1)
    if withJ2:
        for i,j in t.J2(): g.add_edge(i,j,c=2)
    return g
a,b=torus('24I'),torus('24II')
for c in ['21','24III','27I','27II']: pass
m1=iso.MultiGraphMatcher(G(a,False),G(b,False))
print("J1 graphs isomorphic:",m1.is_isomorphic())
em=iso.categorical_multiedge_match('c',0)
m2=iso.MultiGraphMatcher(G(a,True),G(b,True),edge_match=em)
print("J1+J2 colored graphs isomorphic:",m2.is_isomorphic())
