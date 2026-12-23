"""V11 Amendment 2 (exploratory): pull test + one pull-then-compress leg."""
import json,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
import v11_pull_only as v; v10=v.v10
def leg(t):
    e,s=t["eps"],t["sig"]; r=np.maximum.accumulate(e); q=np.nonzero(r-e>.003)[0]
    if not len(q): return None
    m=np.minimum.accumulate(e[q[0]:]); u=np.nonzero(e[q[0]:]-m>.003)[0]
    if not len(u): return None
    j=q[0]+int(np.argmin(e[q[0]:q[0]+u[0]+1]))+1
    if e[j-1]>-.03: return None
    e,s=e[:j],s[:j]; d=np.abs(np.diff(e)); return {"sig":s,"eps":e,"dstar":d,"tot":float(d.sum()),"S":float(np.sum(.5*(s[:-1]**2+s[1:]**2)*d)/d.sum())}
def task(a):
    i,k,iv,s=a; it=v10.POOL[i]; T=[v10.load(it["mono"]),leg(v10.load(it["lp3"]))]
    r=v10.fit_free(T,s)[:5] if k=="P5" else v.fit1(T,iv,s); return v10.record(it,k,s,*r,[])
if __name__=="__main__":
    pool=v10.POOL; old=[json.loads(l) for l in open(os.path.join(v.OUT,"fits.jsonl"))]; J={p["id"]:(p["family"],v.rho(v.best(old,p["id"],"J1"))) for p in pool}
    iv={f:tuple((float(x),float(max(y,x*1.001))) for x,y in np.percentile(np.array([b for g,b in J.values() if g!=f]),[25,75],axis=0).T) for f in {p["family"] for p in pool}}
    lp=[i for i,p in enumerate(pool) if p["lp3"] and leg(v10.load(p["lp3"]))]; print("steels",len(lp))
    with ProcessPoolExecutor(12,initializer=v10._warm) as ex: rs=list(ex.map(task,[(i,k,iv[pool[i]["family"]],s) for i in lp for k in("P5","P6") for s in(1,2,3)]))
    open(os.path.join(v.OUT,"fits_stub.jsonl"),"w").writelines(json.dumps(r)+"\n" for r in rs); ref=json.load(open(os.path.join(v.P,"calibration_sessions","v10","plastic_results.json")))["per_steel"]; o={}
    for i in lp:
        p=pool[i]; o.setdefault(p["family"],[]).append([v10.phi(v.best(rs,p["id"],k)["pf"],list(p["targets"])) for k in("P5","P6")]+[v10.phi(v.best(old,p["id"],k)["pf"],list(p["targets"])) for k in("P1","P2","P3")]+[ref[p["id"]]["A0"],ref[p["id"]]["R1"]])
    M=[]; print("family        P5   P6   P1   P2   P3   A0   R1")
    for f,x in sorted(o.items()): m=np.median(x,0); M.append(m); print(f"{f:10s}",m.round(1))
    print("median    ",np.median(M,0).round(1))
