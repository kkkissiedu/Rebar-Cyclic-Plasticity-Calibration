"""V12 Amendment 1, Part C (exploratory): pull curve + one pull-then-compress leg of the 3 % rebar, predicting the 1 % and 2 % rebars."""
import math,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.optimize import differential_evolution
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import v12_scrap_pull as V
def ph(m,E,sy,p,e,w,T):
    y=m.simulate(e,p,E=E,sy0=sy); return (100*math.sqrt(V.v11.v10.v5.mse(y[w],T)/T["S"]),y) if np.isfinite(y).all() else (1e3,y)
def task(D):
    m=V.v11.build_model("chaboche",1); d=12 if D<=12 else 16; S=V.synth(d,.015); c,e,s,E=V.kashani(D,3)
    i=int(np.argmax(e[:np.argmax(e<-.02)])); j=i+int(np.argmin(e[i:np.nonzero(c==1)[0][-1]+1])); el,sl=e[:j+1],s[:j+1]; L=V.pack(el,sl); al=np.ones(len(S["eps"]),bool); bl=np.ones(len(el),bool)
    dec=lambda z:V.v11.dec((V.ES,*z))[1:]
    f=lambda z:(lambda q:ph(m,V.ES,*q,S["eps"],al,S)[0]**2+ph(m,E,*q,el,bl,L)[0]**2)(dec(z))
    r=min((differential_evolution(f,[(1,700),*V.LEARNED,(-2,2.5)],seed=k,popsize=20,maxiter=300,tol=1e-9) for k in(1,2,3)),key=lambda r:r.fun); sy,p=dec(r.x); o=[]
    for n in(1,2,3):
        c2,e2,s2,E2=V.kashani(D,n); w=c2>=2; T=V.pack(e2[w],s2[w]); a,y=ph(m,E2,sy,p,e2,w,T); b,_=ph(m,E2,V.B500[d][0],(1e-6,10.,1e-6,1.),e2,w,T); o.append((D,n,a,b,e2[w],s2[w],y[w]))
    return D,sy,p,ph(m,V.ES,sy,p,S["eps"],al,S)[0],ph(m,E,sy,p,el,bl,L)[0],el[-1],o
if __name__=="__main__":
    with ProcessPoolExecutor(4) as ex: R=list(ex.map(task,(10,12,16,20)))
    L=["","## Part C (exploratory): pull curve + first compression of the 3 % bar -> other bars","","| D | sigma_y0 | C1 | gamma1 | Q_inf | b | fit: pull % | fit: leg % | 1 % bar | 2 % bar | 3 % bar, later cycles |","|"+"---|"*11]; H=[]
    fig,ax=plt.subplots(2,4,figsize=(15,7))
    for k,(D,sy,p,a,b,_,o) in enumerate(R):
        L.append(f"| {D} | {sy:.0f} | {p[0]:.0f} | {p[1]:.1f} | {p[2]:.0f} | {p[3]:.2f} | {a:.1f} | {b:.1f} | "+" | ".join(f"{q[2]:.1f} (none {q[3]:.1f})" for q in o)+" |"); H+=[(q[2],q[3]) for q in o[:2]]
        for i in(0,1): q=o[i]; x=ax[i,k]; x.plot(q[4]*100,q[5],"k",label="test"); x.plot(q[4]*100,q[6],"g",label="predicted"); x.set_title(f"{D} mm, {q[1]} %: error {q[2]:.0f} % (no hardening {q[3]:.0f} %)",fontsize=9); x.grid(alpha=.3)
    H=np.array(H); m=np.median(H,0); w=int((H[:,0]<H[:,1]).sum()); L+=["",f"Predicted bars only: median {m[0]:.1f} %, no hardening {m[1]:.1f} %, better in {w}/8. Rule: {'WORKS' if m[0]<=.75*m[1] and m[0]<=12 and w>=6 else 'DOES NOT PASS'}."]
    ax[0,0].legend(); fig.supxlabel("strain %"); fig.supylabel("true stress, MPa"); fig.tight_layout(); fig.savefig(os.path.join(V.OUT,"rebar_with_compression.png"),dpi=100); open(os.path.join(V.OUT,"results_part_c.md"),"w").write("\n".join(L)+"\n"); print("\n".join(L))
