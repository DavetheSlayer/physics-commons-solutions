import json,sys
from edlib import *
name=sys.argv[1]; sn=sys.argv[2]
out=f"results/{name}/vbs"; scans=json.load(open(f"{out}/scans.json"))
rows,err=run_scan(f"{out}/G.cfg",scans[sn],3,f"{out}/G_{sn}",save=1,tol=1e-7,s2=True,threads=1)
print(name,"G",sn,err.strip(),flush=True)
