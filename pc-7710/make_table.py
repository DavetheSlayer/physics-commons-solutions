# Fill the DMRG table in README.md from scan16mf.jsonl (latest chi per tag).
import json,re
rows={}
for l in open('scan16mf.jsonl'):
    j=json.loads(l); k=(j['V'],j['init'])
    if k not in rows or j['chi']>=rows[k]['chi']: rows[k]=j
def domain(j):
    nx=j['n_x'][2:-2]; return f"{min(nx):.2f}–{max(nx):.2f}"
def phi(j,r):
    d=dict((int(a),b) for a,b in j['phi_yy_s']); return f"{d.get(r,float('nan')):.1e}"
out=["| V | initial state | χ | E (full H incl. edge field) | truncation | bulk n(x) range | Φ_yy(4) | Φ_yy(8) |","|---|---|---|---|---|---|---|---|"]
for k in sorted(rows,key=lambda k:(-k[0],k[1])):
    j=rows[k]; out.append(f"| {j['V']} | {j['init']} | {j['chi']} | {j['E']:.4f} | {j['trunc']:.1e} | {domain(j)} | {phi(j,4)} | {phi(j,8)} |")
tab="\n".join(out)
s=open('README.md').read()
if 'RESULTS_TABLE_PLACEHOLDER' in s: s=s.replace('RESULTS_TABLE_PLACEHOLDER',"<!--TABLE-->\n"+tab+"\n<!--/TABLE-->")
else: s=re.sub(r"<!--TABLE-->.*?<!--/TABLE-->","<!--TABLE-->\n"+tab+"\n<!--/TABLE-->",s,flags=re.S)
open('README.md','w').write(s); print(tab)
