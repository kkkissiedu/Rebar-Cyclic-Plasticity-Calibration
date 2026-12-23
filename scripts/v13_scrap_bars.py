"""Run v13_borrowed_shape.py first. V13 applied to the scrap bars (pull tests only). Rm/Re below 1.2: S2 (Giuffre-Menegotto-Pinto, published constants); otherwise S1 (borrowed Chaboche corner).
That choice was made after v13_stress_test.py. For S2 steels a two-backstress Chaboche set is fitted to the predicted loops so ABAQUS can use it.
PREDICTIONS: no cyclic test of these bars exists."""
import glob,json,os,numpy as np
from concurrent.futures import ProcessPoolExecutor
import v13_borrowed_shape as M
V=M.V; plt=M.plt; Z=json.load(open(os.path.join(M.OUT,"shape.json")))["S1|-"][0]
def path(a,cyc=3): return V.loop(a,2e5,1e6,(1.,1.,1.,1.),cyc)[0]
def hist(a,cyc=3): one=np.r_[np.linspace(0,a,101)[1:],np.linspace(a,-a,201)[1:],np.linspace(-a,0,101)[1:]]; return np.r_[0,np.tile(one,cyc)]
def chab(a):
    k,F=a; b=max((F[3]-F[0])/(.05*M.ES),1e-4); ts=[V.pack(e,M.gmp(e,M.ES,F[0],b,20.,18.5,.15,0.)) for e in(hist(.01),hist(.02),hist(.03))]; r=min((V.v11.v10.fit_free(ts,s) for s in(1,2,3)),key=lambda r:r[4]); return k,r[1],r[2],[float(x) for x in r[3]],100*np.sqrt(r[4]/sum(t["S"] for t in ts))
if __name__=="__main__":
    src=sorted({os.path.basename(x) for x in glob.glob(os.path.join(V.UNI,"1*mm","*"))}); G={}
    for p in sorted(glob.glob(os.path.join(V.UNI,"1*mm","*","*.GRF"))):
        D=int(os.path.basename(os.path.dirname(os.path.dirname(p)))[:2]); r=V.pull(p,D)
        if r: G.setdefault("ABCDEFGH"[src.index(os.path.basename(os.path.dirname(p)))]+str(D),[]).append((M.feat(r[0],r[1]),r[2]/r[1]))
    F={k:tuple(np.mean([f for f,_ in v],0)) for k,v in G.items()}; Q={k:float(np.mean([q for _,q in v])) for k,v in G.items()}; low=[k for k in F if Q[k]<1.2]
    with ProcessPoolExecutor(8) as ex: C={r[0]:r[1:] for r in ex.map(chab,[(k,F[k]) for k in low])}
    L=["# V13 on the scrap bars: PREDICTIONS from pull tests only, no cyclic test exists","","Chaboche, two backstresses, stresses on nominal area.","","| bars | Rm/Re | route | E GPa | sigma_y0 | C1 | gamma1 | C2 | gamma2 | Q_inf | b | Chaboche v predicted loops % | peak +-1 % | +-2 % | +-3 % | other route at +-2 % |","|"+"---|"*16]; fig,ax=plt.subplots(2,4,figsize=(15,7),sharey=True); J={}
    for k,x in zip(sorted(F,key=lambda k:(k[1:],k)),ax.ravel()):
        f=F[k]; b=max((f[3]-f[0])/(.05*M.ES),1e-4); m,sy,p=M.par("S1",Z,f); s1=lambda e:m.simulate(e,p,E=M.ES,sy0=sy); s2=lambda e:M.gmp(e,M.ES,f[0],b,20.,18.5,.15,0.)
        g,h=(s2,s1) if k in low else (s1,s2); E,sc,pc,q=C[k] if k in low else (M.ES,sy,list(p),0.); pk=[g(hist(a)).max() for a in(.01,.02,.03)]; J[k]=dict(E=E,sigma_y0=sc,params=pc,route="S2" if k in low else "S1")
        L.append(f"| {k} (n={len(G[k])}) | {Q[k]:.2f} | {'S2' if k in low else 'S1'} | {E/1e3:.0f} | {sc:.0f} | {pc[0]:.0f} | {pc[1]:.0f} | {pc[2]:.0f} | {pc[3]:.1f} | {pc[4]:.0f} | {pc[5]:.2f} | {q:.1f} | "+" | ".join(f"{v:.0f}" for v in pk)+f" | {h(hist(.02)).max():.0f} |")
        for a,c in((.01,"tab:blue"),(.02,"tab:orange"),(.03,"tab:red")): e=hist(a); x.plot(e[-401:]*100,g(e)[-401:],c=c,label=f"{a*100:.0f} %"); x.plot(e[-401:]*100,M.MOD[2].simulate(e,tuple(pc),E=E,sy0=sc)[-401:],c="k",lw=.6,ls="--")
        x.set_title(f"source {k[0]}, {k[1:]} mm ({'S2' if k in low else 'S1'})",fontsize=10); x.grid(alpha=.3)
    ax[0,0].legend(fontsize=8,title="colour: predicted\ndashed: Chaboche"); fig.supxlabel("true strain %"); fig.supylabel("true stress, MPa"); fig.tight_layout(); fig.savefig(os.path.join(M.OUT,"scrap_loops.png"),dpi=100)
    open(os.path.join(M.OUT,"scrap_bars.md"),"w").write("\n".join(L)+"\n"); json.dump(J,open(os.path.join(M.OUT,"scrap_chaboche.json"),"w"),indent=1); print("\n".join(L))
