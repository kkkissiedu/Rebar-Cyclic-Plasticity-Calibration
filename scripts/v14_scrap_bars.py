"""V14 route D4 on the scrap bars, L/D 5, to predicted fracture. PREDICTIONS: fatigue constants come from other rebars; no cyclic test of these bars exists."""
import glob,math,os,sys,numpy as np
import v14_to_fracture as F
sys.path.insert(0,os.environ.get("PULL_APP",F.V.P)); 
for k in [k for k in sys.modules if k.startswith("calibration_app")]: del sys.modules[k]
from calibration_app.core import pull_only as P
V,M,plt=F.V,F.M,F.M.plt; ES=M.ES
def life_and_peaks(q,D,a,law,buck=1):
    K=(*F.K15[D],F.K15[D][0]/F.ZD**F.K15[D][1]) if law=="K15" else F.KHM; N=40
    while True:
        e=P.strain_history(a,N); y,d=F.run(e,ES,q["Re"],q["b"],0.,*K,5*math.sqrt(q["Re"]/100)*buck,law=="K15")
        if d[-1]>=1 or N>6000: break
        N*=4
    i=int(np.argmax(d>=1)); c=np.arange(1,len(e))//400+1; n=max(1,i//400); pk=[(y[1+400*j:401+400*j].max(),-y[1+400*j:401+400*j].min()) for j in range(n)]; return i/400,np.array(pk)
def main():
    src=sorted({os.path.basename(x) for x in glob.glob(os.path.join(V.UNI,"1*mm","*"))}); G={}
    for p in sorted(glob.glob(os.path.join(V.UNI,"1*mm","*","*.GRF"))):
        D=int(os.path.basename(os.path.dirname(os.path.dirname(p)))[:2]); r=P.read_pull(p,D,None if os.path.exists(p[:-3]+"dat") else 240.)
        if r["stress"][-1]>400: G.setdefault("ABCDEFGH"[src.index(os.path.basename(os.path.dirname(p)))]+str(D),[]).append(P.characterise(r))
    G={k:P.combine(v) for k,v in G.items()}; amps=(2,3,4,5); L=["# Scrap bars to fracture (V14 route D4), bar length 5 diameters","","PREDICTIONS. Yield and hardening are measured in pull tests. Fatigue life is NOT: it is borrowed from other rebars, so it is nearly the same for every source.","Each cell: predicted cycles to fracture with the Kashani 2015 law / with the Kunnath 2009 constants; then peak tension in cycle 2 and just before fracture (MPa, first law).","","| bars | "+" | ".join(f"{a} % strain" for a in amps)+" |","|"+"---|"*5]
    f,ax=plt.subplots(2,4,figsize=(15,7.5),layout="constrained",sharey=True)
    for k,x in zip(sorted(G,key=lambda k:(k[1:],k)),ax.ravel()):
        row=[]
        for a,c in zip(amps,("#2a6fdb","#d9822b","#2e8b57","#8a4fbf")):
            n,p=life_and_peaks(G[k],int(k[1:]),a,"K15"); m,_=life_and_peaks(G[k],int(k[1:]),a,"KHM"); row.append(f"{n:.0f} / {m:.0f}; {p[1,0]:.0f} to {p[-1,0]:.0f}"); j=np.arange(1,len(p)+1); x.plot(j,p[:,0],color=c,lw=2,label=f"{a} %"); x.plot(j,p[:,1],color=c,lw=1.5,ls="--"); x.plot([j[-1]],[p[-1,0]],marker="x",color=c,ms=8,mew=2)
        L.append(f"| {k} | "+" | ".join(row)+" |"); x.set(xscale="log",ylim=(0,800)); x.set_title(f"source {k[0]}, {k[1:]} mm",loc="left"); x.grid(alpha=.25)
    ax[0,0].legend(frameon=False,title="strain (dashed: compression,\ncross: fracture)",fontsize=9); f.supxlabel("Cycle"); f.supylabel("Predicted peak true stress (MPa)"); f.savefig(os.path.join(F.OUT,"scrap_to_fracture.png"),dpi=100); open(os.path.join(F.OUT,"scrap_to_fracture.md"),"w").write("\n".join(L)+"\n"); print("\n".join(L))
if __name__=="__main__": main()
