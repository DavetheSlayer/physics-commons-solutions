#!/usr/bin/env python3
# Regenerate all result tables of the PC-15502 package from the stored jsonl data.
import json, glob, os, sys, numpy as np
here=os.path.dirname(os.path.abspath(__file__))
dd=os.path.join(here,'data') if os.path.isdir(os.path.join(here,'data')) else here
def Ustr(U): return 'inf' if U<=0 else f'{U:g}'
def ed_table(files,title):
    rows={}
    for f in files:
        if not os.path.exists(f): continue
        for l in open(f):
            d=json.loads(l)
            fam=[s for s in d['Sq'] if abs(s[0]-s[1])<1e-4]
            b=max(fam,key=lambda s:s[2]); th=b[0] if b[0]<=np.pi+1e-6 else 2*np.pi-b[0]
            rows[(d['U'] if d['U']>0 else 1e9,d['tp'])]=(d['Stot'],th/np.pi,b[2],d['ndeg'],d['E'][0])
    print(f"\n## {title}\nU/t | t'/t | total spin S | peak theta/pi on q=(theta,theta) | S(peak) | GS degeneracy | E0/t")
    for (U,tp),(S,th,sp,nd,E) in sorted(rows.items(),key=lambda kv:(-kv[0][0],kv[0][1])):
        print(f"{Ustr(U if U<1e8 else 0)} | {tp:g} | {S:.2f} | {th:.3f} | {sp:.3f} | {nd} | {E:.6f}")
def dmrg_table(pattern,title):
    best={}
    for f in sorted(glob.glob(pattern)):
        recs=[json.loads(l) for l in open(f)]
        if not recs: continue
        r=max(recs,key=lambda d:d['chi']); prev=[d for d in recs if d['chi']<r['chi']]
        p=max(prev,key=lambda d:d['chi']) if prev else None
        key=(r['L'],r['U'] if r['U']>0 else 1e9,r['tp'],r['init'])
        best[key]=(r,p)
    print(f"\n## {title}\nL | U/t | t'/t | init | chi | E0/t | dE (vs previous chi) | trunc | peak theta/pi (prev chi) | S(peak)")
    for (L,U,tp,init),(r,p) in sorted(best.items(),key=lambda kv:(kv[0][0],-kv[0][1],kv[0][2])):
        print(f"{L} | {Ustr(r['U'])} | {tp:g} | {init} | {r['chi']} | {r['E']:.6f} | {r['dE'] if r['dE'] is None else '%.1e'%r['dE']} | {r['trunc']:.0e} | {r['th_peak']/np.pi:.3f} ({p['th_peak']/np.pi if p else float('nan'):.3f}) | {r['S_peak']:.3f}")
ed_table([os.path.join(dd,'c12_h1.jsonl'),os.path.join(dd,'c12_h1_fine.jsonl')],"ED, 12-site torus L1=(3,3), L2=(2,-2), 1 hole (delta=1/12)")
ed_table([os.path.join(dd,'c18_h1.jsonl')],"ED, 18-site torus L1=(3,3), L2=(3,-3), 1 hole (delta=1/18)")
dmrg_table(os.path.join(dd,'runs_w2','*.jsonl'),"DMRG, width-2 tilted cylinder (circumference 2*(1,-1)), delta=1/12")
dmrg_table(os.path.join(dd,'runs_w3','*.jsonl'),"DMRG, width-3 tilted cylinder (circumference 3*(1,-1)), L=8, delta=1/12")
