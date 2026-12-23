"""V11_PROTOCOL.md. python v11_pull_only.py  -> calibration_sessions/v11/{fits.jsonl,results.md}"""
import json, os, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import differential_evolution
P=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,P)
import v10_plastic as v10
from calibration_app.core.pipeline import build_model
OUT=os.path.join(P,"calibration_sessions","v11"); PUB=((.35,.50),(1.5,2.5),(2.25,3.25))
def cut(t):
    """First tensile leg and its unloading down to zero stress; None if the record has no such unloading."""
    e,s=t["eps"],t["sig"]; r=np.maximum.accumulate(e); q=np.nonzero(r-e>.003)[0]
    if not len(q): return None
    i=int(np.argmax(e[:q[0]+1])); z=np.nonzero(s[i:]<=0)[0]
    if not len(z) or e[i]<.03: return None
    j=i+int(z[0]); e,s=e[:j],s[:j]; d=np.abs(np.diff(e)); return {"sig":s,"eps":e,"dstar":d,"tot":float(d.sum()),"S":float(np.sum(.5*(s[:-1]**2+s[1:]**2)*d)/d.sum())}
def pull_unload(it): return [v10.load(it["mono"]),cut(v10.load(it["lp3"]))]
def dec(z):
    E,sy,ri,ry,rg,lb=z; h=(ry-1)*sy; b=10**lb; g=rg*b; return E,sy,((1-ri)*h*g,g,ri*h,b)
def fit1(ts,iv,seed):
    m=build_model("chaboche",1); smax=max(np.max(np.abs(t["sig"])) for t in ts)
    f=lambda z:(lambda q:min(1e12,sum(v10.mse_one(m,q[0],q[1],q[2],t) for t in ts)))(dec(z))
    r=differential_evolution(f,[(1e5,3e5),(1,smax),*iv,(-2,2.5)],seed=seed,popsize=20,maxiter=300,tol=1e-9,polish=True); return (m,*dec(r.x),float(r.fun))
def task(a):
    i,k,iv,s=a; it=v10.POOL[i]
    if k in("P1","P2"): r=fit1([v10.load(it["mono"])],iv,s)
    elif k=="P4": r=fit1(pull_unload(it),iv,s)
    elif k=="J1": r=fit1([v10.load(q) for q in it["targets"].values()],((0,.95),(1.01,12),(.05,500)),s)
    else: r=v10.fit_free(pull_unload(it),s)[:5]
    return {**v10.record(it,k,s,*r,[]),"arg":s}
def run(ex,ts,store):
    for r in ex.map(task,ts): store.append(r)
def best(rs,i,k): c=[r for r in rs if r["id"]==i and r["kind"]==k]; return min(c,key=lambda r:r["train_obj"]) if c else None
def rho(r): C,g,Q,b=r["params"]; h=Q+C/g; return Q/h,(r["sy0"]+h)/r["sy0"],g/b
def main():
    os.makedirs(OUT,exist_ok=True); t0=time.time(); rs=[]; pool=v10.POOL; n=range(len(pool)); lp=[i for i in n if pool[i]["lp3"] and cut(v10.load(pool[i]["lp3"]))]; print("P3 steels",len(lp),flush=True)
    with ProcessPoolExecutor(12,initializer=v10._warm) as ex:
        run(ex,[(i,"P1",PUB,s) for i in n for s in(1,2,3)]+[(i,"J1",None,s) for i in n for s in(1,2)]+[(i,"P3",None,s) for i in lp for s in(1,2,3)],rs); print("stage 1",time.time()-t0,flush=True)
        J={pool[i]["id"]:(pool[i]["family"],rho(best(rs,pool[i]["id"],"J1"))) for i in n}; iv={}
        for f in {p["family"] for p in pool}:
            a=np.array([v for g,v in J.values() if g!=f]); iv[f]=tuple((float(x),float(max(y,x*1.001+1e-6))) for x,y in np.percentile(a,[25,75],axis=0).T)
        run(ex,[(i,"P2",iv[pool[i]["family"]],s) for i in n for s in(1,2,3)]+[(i,"P4",iv[pool[i]["family"]],s) for i in lp for s in(1,2,3)],rs)
    with open(os.path.join(OUT,"fits.jsonl"),"w") as h: h.writelines(json.dumps(r)+"\n" for r in rs)
    old=json.load(open(os.path.join(P,"calibration_sessions","v10","plastic_results.json")))["family_value"]; fam={}
    for k in("P1","P2","P3","P4","J1"):
        d={}
        for it in pool:
            r=best(rs,it["id"],k)
            if r: d.setdefault(it["family"],[]).append(v10.phi(r["pf"],list(it["targets"])))
        fam[k]={f:float(np.median(v)) for f,v in d.items()}
    L=["# V11 results (V11_PROTOCOL.md)","","Medians over the same families as the route.","","| route | families | value % | A0 | R1 | beats A0 | a | b | c | verdict |","|---|---|---|---|---|---|---|---|---|---|"]
    fam.update({k:old[k] for k in("A2","A6","A7")})
    for k in("P1","P2","P3","P4","A2","A6","A7"):
        F=list(fam[k]); v=np.median(list(fam[k].values())); a0=np.median([old["A0"][f] for f in F]); r1=np.median([old["R1"][f] for f in F]); w=sum(fam[k][f]<old["A0"][f] for f in F)
        a,b,c=v<=.75*a0 and w>=.7*len(F),v<=1.5*r1,v<=12; L.append(f"| {k} | {len(F)} | {v:.1f} | {a0:.1f} | {r1:.1f} | {w}/{len(F)} | {a} | {b} | {c} | {'FAILS' if not a else 'WORKS' if b and c else 'PARTLY'} |")
    L+=["","| family | A0 | "+" | ".join(fam)+" | R1 |","|---"*(len(fam)+3)+"|"]
    for f in sorted(old["A0"]): L.append(f"| {f} | {old['A0'][f]:.1f} | "+" | ".join(f"{fam[k][f]:.1f}" if f in fam[k] else "-" for k in fam)+f" | {old['R1'][f]:.1f} |")
    L+=["","Learned intervals (iso share, sat/yield, gamma/b), all steels, 25-75 pct: "+str(np.percentile(np.array([v for _,v in J.values()]),[25,75],axis=0).round(2).tolist())]
    open(os.path.join(OUT,"results.md"),"w").write("\n".join(L)); print("\n".join(L)); print(time.time()-t0)
if __name__=="__main__": main()
