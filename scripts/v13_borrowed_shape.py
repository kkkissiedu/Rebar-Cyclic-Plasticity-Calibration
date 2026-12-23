"""V13_PROTOCOL.md: tension-only calibration with a corner shape borrowed from other steels.   python v13_borrowed_shape.py -> calibration_sessions/v13/"""
import json,math,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
from numba import njit
from scipy.optimize import curve_fit,differential_evolution
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import v12_scrap_pull as V
v10=V.v11.v10; OUT=os.path.join(V.P,"calibration_sessions","v13"); ES=2e5; FYK={10:540.,12:540.,16:530.,20:530.}
B={"S1":[(.1,.95),(1.5,3.5),(0,.9)],"S1b":[(.1,.95),(1.5,4),(0,1.5),(0.,1.),(0,.9)]}            # r, log10 gf, q | r, log10 gf1, log10 gf1/gf2, share of term 1, q
MOD={n:V.v11.build_model("chaboche",n) for n in(1,2,3)}
def feat(t,Re=None):
    e=np.maximum.accumulate(t["eps"]); s=t["sig"]; i=int(np.argmax(s)); Re=float(np.interp(.005,e,s)) if Re is None else Re; ep=e[:i+1]-s[:i+1]/ES; w=ep>.002
    g=np.linspace(ep[w][0],ep[w][-1],200); y=np.interp(g,ep[w],s[:i+1][w]); (H,k),_=curve_fit(lambda x,H,k:Re+H*(1-np.exp(-k*x)),g,y,p0=(200,15),bounds=((1,.5),(3000,300)),maxfev=5000)
    return Re,float(H),float(k),float(np.interp(.05,e,s))
def par(kind,z,F):
    Re,H,k,_=F
    if kind=="S1": r,lg,q=z; g=10**lg; X=(1-r)*Re; return MOD[2],r*Re,(X*g,g,(1-q)*H*k,k,q*H,k)
    r,l1,l2,a,q=z; g1=10**l1; g2=g1/10**l2; X=(1-r)*Re; return MOD[3],r*Re,(a*X*g1,g1,(1-a)*X*g2,g2,(1-q)*H*k,k,q*H,k)
@njit(cache=True)
def gmp(eps,E,fy,b,R0,a1,a2,c):
    """Giuffre-Menegotto-Pinto; c = series compliance (strain per MPa) between recorded strain and bar strain, solved by bisection."""
    n=len(eps); out=np.zeros(n); ey=fy/E; er=sr=0.0; d=1.0 if eps[np.argmax(np.abs(eps)>1e-6)]>0 else -1.0; e0=d*ey; s0=d*fy; R=R0; emax=ey; emin=-ey; x=0.0; s=0.0
    for i in range(1,n):
        de=eps[i]-eps[i-1]
        if de==0: out[i]=s; continue
        if de*d<0:
            d=-d; er=x; sr=s; emax=max(emax,x); emin=min(emin,x); e0=(sr-E*er-d*fy*(1-b))/(b*E-E); s0=d*fy*(1-b)+b*E*e0
            xi=abs(((emax if d>0 else emin)-e0)/ey); R=R0-a1*xi/(a2+xi)
        lo=x-d*1e-6; hi=x+d*(abs(de)+2e-3)
        for _ in range(45):
            m=.5*(lo+hi); q=(m-er)/(e0-er) if e0!=er else 0.0; q=max(q,0.0); y=sr+(s0-sr)*(b*q+(1-b)*q/(1+q**R)**(1/R))
            if (m+c*y-eps[i])*d<0: lo=m
            else: hi=m
        x=.5*(lo+hi); s=y; out[i]=s
    return out
def err(y,T,w=slice(None)): return 100*math.sqrt(v10.v5.mse(y[w],T)/T["S"]) if np.isfinite(y).all() else 100.
def pool():
    o=[]
    for it in v10.POOL:
        t=v10.load(it["mono"]); o.append((it["id"],it["family"],feat(t),v10.fit_a0(t)[1],[v10.load(k) for k in it["targets"].values()]))
    return o
def pooled(f,ts):
    a=[(v10.v5.mse(y,t) if np.isfinite(y:=f(t)).all() else 1e6,t["S"]) for t in ts]; return min(100.,100*math.sqrt(sum(x for x,_ in a)/sum(s for _,s in a)))
def steel(kind,z,q): m,sy,p=par(kind,z,q[2]); return pooled(lambda t:m.simulate(t["eps"],p,E=q[3],sy0=sy),q[4])
P_=None
def init():
    global P_; P_=pool()
def learn(a):
    kind,fam,seed=a; tr=[q for q in P_ if q[1]!=fam]; r=differential_evolution(lambda z:np.mean([steel(kind,z,q)**2 for q in tr]),B[kind],seed=seed,popsize=12,maxiter=60,tol=1e-6,polish=False); return kind,fam,r.x.tolist(),float(r.fun)
def rebar_curve(D,scaled):
    d=12 if D<=12 else 16; t=V.synth(d,.015); k=FYK[D]/V.B500[d][0] if scaled else 1.; return V.pack(t["eps"],t["sig"]*k),V.B500[d][0]*k
def main():
    os.makedirs(OUT,exist_ok=True); init(); fams=sorted({q[1] for q in P_}); best={}
    with ProcessPoolExecutor(12,initializer=init) as ex:
        for kind,f,z,v in ex.map(learn,[(k,f,s) for k in B for f in fams+["-"] for s in(1,2,3)]):
            if (kind,f) not in best or v<best[kind,f][1]: best[kind,f]=(z,v)
    json.dump({f"{a}|{b}":v for (a,b),v in best.items()},open(os.path.join(OUT,"shape.json"),"w"),indent=1)
    old=json.load(open(os.path.join(V.P,"calibration_sessions","v10","plastic_results.json")))["family_value"]; T={"S1":{},"S1b":{},"S2":{}}
    for q in P_:
        for k in B: T[k].setdefault(q[1],[]).append(steel(k,best[k,q[1]][0],q))
        Re,H,kk,s5=q[2]; T["S2"].setdefault(q[1],[]).append(pooled(lambda t:gmp(t["eps"],q[3],Re,max((s5-Re)/(.05*q[3]),1e-4),20.,18.5,.15,0.),q[4]))
    L=["# V13 results (V13_PROTOCOL.md)","","Shape numbers learned on all 31 structural steels: "+"; ".join(f"{k}: {np.round(best[k,'-'][0],3).tolist()}" for k in B),"","## T1 structural steels, each family predicted from the others","","| route | median % | no hardening | one cyclic test | better in |","|---|---|---|---|---|"]
    for k in T: a={f:np.median(x) for f,x in T[k].items()}; L.append(f"| {k} | {np.median(list(a.values())):.1f} | {np.median(list(old['A0'].values())):.1f} | {np.median(list(old['R1'].values())):.1f} | {sum(a[f]<old['A0'][f] for f in a)}/10 |")
    rows=[]; plots=[]
    for sc in(True,False):
        for D in(10,12,16,20):
            t,fy=rebar_curve(D,sc); F=feat(t,fy); bb=(F[3]-fy)/(.05*ES)
            for n in(1,2,3):
                c,e,s,E=V.kashani(D,n); w=c>=2; W=V.pack(e[w],s[w]); y={}
                for k in B: m,sy,p=par(k,best[k,"-"][0],F); y[k]=m.simulate(e,p,E=E,sy0=sy)
                y["S2"]=gmp(e,ES,fy,bb,20.,18.5,.15,1/E-1/ES); y["none"]=MOD[1].simulate(e,(1e-6,10.,1e-6,1.),E=E,sy0=fy); rows.append((sc,D,n)+tuple(err(y[k],W,w) for k in("S1","S1b","S2","none")))
                if sc: plots.append((D,n,e[w],s[w],y["S1"][w],y["S2"][w],rows[-1]))
    for sc in(True,False):
        a=np.array([r[3:] for r in rows if r[0]==sc]); m=np.median(a,0); L+=["",f"## T2 rebar, {'own fy 540/530 (primary)' if sc else 'Moodley fy 560/594, as V12'}: nothing learned from rebar","","| route | median % | no hardening | better in | verdict |","|---|---|---|---|---|"]
        for i,k in enumerate(("S1","S1b","S2")): wi=int((a[:,i]<a[:,3]).sum()); A=m[i]<=.75*m[3] and wi>=9; L.append(f"| {k} | {m[i]:.1f} | {m[3]:.1f} | {wi}/12 | {'WORKS' if A and m[i]<=12 else 'PARTLY' if A else 'DOES NOT PASS'} |")
    L+=["","| D | strain % | S1 | S1b | S2 | none |","|---|---|---|---|---|---|"]+[f"| {r[1]} | {r[2]} | "+" | ".join(f"{x:.1f}" for x in r[3:])+" |" for r in rows if r[0]]
    open(os.path.join(OUT,"results.md"),"w").write("\n".join(L)+"\n"); print("\n".join(L))
    fig,ax=plt.subplots(3,4,figsize=(15,9.5))
    for i,(D,n,e,s,y,g,r) in enumerate(plots): x=ax[n-1,(10,12,16,20).index(D)]; x.plot(e*100,s,"k",label="test"); x.plot(e*100,y,"r",lw=1,label="S1 borrowed corner"); x.plot(e*100,g,"b--",lw=1,label="S2 published constants"); x.set_title(f"{D} mm, {n} %: S1 {r[3]:.0f} %, S2 {r[5]:.0f} %, no hardening {r[6]:.0f} %",fontsize=9); x.grid(alpha=.3)
    ax[0,0].legend(fontsize=8); fig.supxlabel("strain %"); fig.supylabel("true stress, MPa"); fig.tight_layout(); fig.savefig(os.path.join(OUT,"rebar.png"),dpi=100)
if __name__=="__main__": main()
