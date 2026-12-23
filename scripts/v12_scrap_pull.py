"""V12_PROTOCOL.md: tension-only, one-backstress calibration of the scrap bars (Part A) and its rebar check on Kashani L/D 5 (Part B).

    python v12_scrap_pull.py      -> calibration_sessions/v12/
Folders: UNIAXIAL_DIR (machine exports, <D>mm/<source>/*.GRF) and KASHANI_DIR. Sources are labelled A, B, ... in alphabetical order of their folders."""
import csv, glob, json, math, os, struct, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
P=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,P)
import v11_pull_only as v11
OUT=os.path.join(P,"calibration_sessions","v12"); UNI=os.environ.get("UNIAXIAL_DIR",os.path.join(P,"..","UNIAXIAL TEST")); KAS=os.environ.get("KASHANI_DIR",os.path.join(P,"input_data"))
PUB=v11.PUB; LEARNED=((.21,.41),(1.61,1.83),(9.23,33.12)); ES=2e5     # P2: 25-75 percentiles of 31 structural steels (V11 results.md)
COL=['F','R','L','A','t','Lb','Ft','Rt','Lct','En','Lc','Le','Let']
def pack(e,s):
    e,s=np.asarray(e,float),np.asarray(s,float); d=np.abs(np.diff(e)); return {"eps":e,"sig":s,"dstar":d,"tot":float(d.sum()),"S":float(np.sum(.5*(s[:-1]**2+s[1:]**2)*d)/d.sum())}
def plateau(g,f):
    best=(0,0,0)
    for i in range(len(g)):
        if not .55<f[i]<.93: continue
        lo=hi=f[i]; j=i
        while j+1<len(g) and f[j+1]<.93 and max(hi,f[j+1])-min(lo,f[j+1])<=.02: j+=1; lo=min(lo,f[j]); hi=max(hi,f[j])
        if g[j]-g[i]>best[0]: best=(g[j]-g[i],float(np.median(f[i:j+1])),g[i])
    return best
def pull(path,D,scale=1.0):
    """True stress-strain to maximum load, rebuilt from load and crosshead travel (protocol Part A)."""
    d=pd.read_csv(path,sep="\t",header=None,skiprows=1,names=COL,usecols=range(13),encoding="latin-1").apply(pd.to_numeric,errors="coerce").dropna(subset=["F","Lc"])
    im=int(d.F.values.argmax()); F=d.F.values[:im+1]; An=math.pi*D*D/4
    if F[-1]/An<400: return None                                     # aborted run
    dat=path[:-3]+"dat"; L0=struct.unpack_from("<f",open(dat,"rb").read(),508)[0] if os.path.exists(dat) else 240.0
    x=np.maximum.accumulate(d.Lc.values[:im+1]); g=np.arange(x[0],x[-1],.05); f=np.interp(g,x,F)/F[-1]; s=f*F[-1]/An
    _,r,xp=plateau(g,f); Re=r*s[-1]; a,b=np.argmax(s>=.6*Re),np.argmax(s>=.9*Re); k=np.polyfit(g[a:b+1],s[a:b+1],1)[0]
    y=int(np.argmax(s>=.99*Re)); ep=np.maximum.accumulate(np.maximum((g[y:]-g[y]-(s[y:]-Re)/k)/(L0*scale),0)); sy=np.maximum(s[y:],.9*Re)
    e=np.r_[np.linspace(0,Re/ES,30)[:-1],Re/ES+ep+(sy-sy[0])/ES]; q=np.r_[np.linspace(0,Re,30)[:-1],sy]; k2=np.r_[True,np.diff(np.maximum.accumulate(e))>0]; e,q=e[k2],q[k2]
    n=np.r_[e[:29],np.linspace(e[29],e[-1],400)]; q=np.interp(n,e,q); return pack(np.log1p(n),q*(1+n)),Re,s[-1],float(n[-1]),L0
def loop(amp,E,sy,p,cyc=5):
    m=v11.build_model("chaboche",1); one=np.r_[np.linspace(0,amp,101)[1:],np.linspace(amp,-amp,201)[1:],np.linspace(-amp,0,101)[1:]]; e=np.r_[0,np.tile(one,cyc)]; s=m.simulate(e,p,E=E,sy0=sy); return e[-401:],s[-401:]
def fit(a):
    key,ts,iv=a; r=min((v11.fit1(ts,iv,s) for s in(1,2,3)),key=lambda q:q[-1]); _,E,sy,p,f=r; return key,E,sy,tuple(map(float,p)),100*math.sqrt(f/sum(t["S"] for t in ts))
def kashani(D,n):
    hdr=None; o=[]
    for r in csv.reader(open(os.path.join(KAS,f"{D}mm dia","LD5",f"{n}data.csv"),newline="")):
        if not r: continue
        if hdr is None:
            if r[0].strip().strip('"').lower().startswith("notes"): hdr=[c.strip().strip('"').lower() for c in r]
            continue
        try: o.append([float(r[hdr.index(k)]) for k in("cycle","position mm","load kn")])
        except(ValueError,IndexError): pass
    a=np.array(o); a=a[a[:,0]<=3]; e=(a[:,1]-a[0,1])/(5*D); s=(a[:,2]-a[0,2])*4000/math.pi/D**2; q=[]
    for c in(2,3):
        w=np.nonzero(a[:,0]==c)[0]; i=w[np.argmax(e[w])]; j=i+int(np.argmax(s[i:]<.4*s[i])); z=slice(i,j); h=s[z]<.95*s[i]; q.append(np.polyfit(e[z][h],s[z][h],1)[0])
    return a[:,0],np.log1p(e),s*(1+e),float(np.mean(q))
B500={12:(560.,657.,.114),16:(594.,681.5,.08665)}                      # Moodley et al. 2024 Table 2, means
def synth(d,pe):
    fy,fu,eu=B500[d]; e=np.r_[np.linspace(0,fy/ES,30),np.linspace(fy/ES,eu,400)[1:]]; s=np.minimum(e*ES,fy); h=e>pe; s[h]=fu-(fu-fy)*((eu-e[h])/(eu-pe))**4; return pack(np.log1p(e),s*(1+e))   # exponent 4: usual hardening shape (assumed)
def main():
    os.makedirs(OUT,exist_ok=True); src=sorted({os.path.basename(x) for x in glob.glob(os.path.join(UNI,"1*mm","*"))}); lab={s:"ABCDEFGH"[i] for i,s in enumerate(src)}; G={}; Gs={}; info=[]
    for p in sorted(glob.glob(os.path.join(UNI,"1*mm","*","*.GRF"))):
        D=int(os.path.basename(os.path.dirname(os.path.dirname(p)))[:2]); k=f"{lab[os.path.basename(os.path.dirname(p))]}{D}"; r=pull(p,D)
        if r is None: continue
        G.setdefault(k,[]).append(r[0]); info.append((k,r[1],r[2],r[3]*100,r[4])); [Gs.setdefault((k,c),[]).append(pull(p,D,c)[0]) for c in(.85,1.15)]
    I=pd.DataFrame(info,columns="group Re Rm eps_u_pct L0".split()); print(len(I),"bars"); T=[((k,"P1"),t,PUB) for k,t in G.items()]+[((k,"P2"),t,LEARNED) for k,t in G.items()]+[((k,f"P1x{c}"),t,PUB) for (k,c),t in Gs.items()]
    T+=[((d,r,pe),[synth(d,pe)],iv) for d in B500 for r,iv in(("P1",PUB),("P2",LEARNED)) for pe in((.015,.005,.025) if r=="P1" else (.015,))]
    with ProcessPoolExecutor(12) as ex: R={k:(E,s,p,f) for k,E,s,p,f in ex.map(fit,T)}
    L=["# V12 results (V12_PROTOCOL.md)","","## Part A: scrap bars, tension-only, one backstress (PREDICTIONS, no cyclic test exists)","","| bars | Re | Rm | Rm/Re | sigma_y0 | Q_inf | b | C1 | gamma1 | pull-fit error % | sat/yield, iso share, g/b |","|"+"---|"*11]; rows=[]
    pk=lambda r,a:float(loop(a,*r[:3])[1].max())
    for k in sorted(G):
        E,s,(C,g,Q,b),f=R[k,"P1"]; h=Q+C/g; q=I[I.group==k][["Re","Rm"]].mean(); L.append(f"| {k} (n={len(G[k])}) | {q.Re:.0f} | {q.Rm:.0f} | {q.Rm/q.Re:.2f} | {s:.0f} | {Q:.0f} | {b:.2f} | {C:.0f} | {g:.1f} | {f:.1f} | {(s+h)/s:.2f}, {Q/h:.2f}, {g/b:.2f} |")
        rows.append([k]+[pk(R[k,r],a) for a in(.01,.02,.03) for r in("P1","P2")]+[max(abs(pk(R[k,f"P1x{c}"],a)-pk(R[k,"P1"],a)) for c in(.85,1.15) for a in(.01,.02,.03)),q.Re,R[k,"P2"][3]])
    L+=["","Predicted true peak stress, cycle 5 (MPa), P1 / P2:","","| bars | +-1 % | +-2 % | +-3 % | free length +-15 % changes P1 by up to | P2 pull-fit error % |","|"+"---|"*6]+[f"| {r[0]} | {r[1]:.0f} / {r[2]:.0f} | {r[3]:.0f} / {r[4]:.0f} | {r[5]:.0f} / {r[6]:.0f} | {r[7]:.0f} | {r[9]:.1f} |" for r in rows]
    B=[]; m=v11.build_model("chaboche",1); fig,ax=plt.subplots(3,4,figsize=(15,9.5))
    for j,D in enumerate((10,12,16,20)):
        d=12 if D<=12 else 16
        for i,n in enumerate((1,2,3)):
            c,e,s,E=kashani(D,n); w=c>=2; T0=pack(e[w],s[w])
            sc=lambda sy,p:(lambda y:(100*math.sqrt(v11.v10.v5.mse(y[w],T0)/T0["S"]),y))(m.simulate(e,p,E=E,sy0=sy))
            r={q:sc(*R[(d,)+q][1:3]) for q in(("P1",.015),("P1",.005),("P1",.025),("P2",.015))}; b0=sc(B500[d][0],(1e-6,10.,1e-6,1.)); y=r["P1",.015][1]
            B.append([D,n,E/1e3]+[r[q][0] for q in r]+[b0[0],s[w].max(),y[w].max(),b0[1][w].max(),s[w].min(),y[w].min()]); x=ax[i,j]; x.plot(e[w]*100,s[w],"k",lw=1.2,label="test"); x.plot(e[w]*100,y[w],"r",lw=1,label="tension-only method"); x.plot(e[w]*100,b0[1][w],"b:",lw=1,label="no hardening"); x.set_title(f"{D} mm, {n} %: error {r['P1',.015][0]:.0f} % (no hardening {b0[0]:.0f} %)",fontsize=9); x.grid(alpha=.3)
    ax[0,0].legend(fontsize=8); fig.supxlabel("strain %"); fig.supylabel("true stress, MPa"); fig.tight_layout(); fig.savefig(os.path.join(OUT,"rebar_check.png"),dpi=100)
    B=pd.DataFrame(B,columns="D n E_app P1 P1_0.5 P1_2.5 P2 none peakT_test peakT_P1 peakT_none peakC_test peakC_P1".split()); med=B.median(numeric_only=True); wins=int((B.P1<B.none).sum()); ok=med.P1<=.75*med.none and wins>=9 and med.P1<=12
    L+=["","## Part B: check on Kashani L/D 5 rebar, cycles 2-3","",f"Median error: tension-only P1 {med.P1:.1f} %, no hardening {med.none:.1f} %, P2 {med.P2:.1f} %; P1 better in {wins}/12 files. Plateau end 0.5 / 2.5 %: {med['P1_0.5']:.1f} / {med['P1_2.5']:.1f} %. Verdict by the fixed rule: {'WORKS' if ok else 'DOES NOT PASS'}.","","| "+" | ".join(B.columns)+" |","|"+"---|"*len(B.columns)]+["| "+" | ".join(f"{x:.1f}" if isinstance(x,float) else str(x) for x in r)+" |" for r in B.itertuples(index=False)]
    for d in B500: E,s,p,f=R[d,"P1",.015]; L.append(f"\nB500C {d} mm P1: sigma_y0 {s:.0f}, C1 {p[0]:.0f}, gamma1 {p[1]:.1f}, Q_inf {p[2]:.0f}, b {p[3]:.2f}, pull-fit error {f:.1f} %")
    open(os.path.join(OUT,"results.md"),"w",encoding="utf-8").write("\n".join(L)+"\n"); print("\n".join(L)); json.dump({str(k):v for k,v in R.items()},open(os.path.join(OUT,"fits.json"),"w"),indent=1); I.to_csv(os.path.join(OUT,"bars.csv"),index=False)
    fig,ax=plt.subplots(2,4,figsize=(15,7),sharey=True)
    for k,x in zip(sorted(G,key=lambda k:(k[1:],k)),ax.ravel()):
        for t in G[k]: x.plot(t["eps"]*100,t["sig"],"k",lw=.8)
        E,s,p,f=R[k,"P1"]; e=np.linspace(0,max(t["eps"][-1] for t in G[k]),400); x.plot(e*100,m.simulate(e,p,E=E,sy0=s),"r",label="fit to pull test"); a,b=loop(.02,E,s,p); x.plot(a*100,b,"b",lw=1,label="predicted loop, 2 %"); x.set_title(f"source {k[0]}, {k[1:]} mm (pull-fit error {f:.1f} %)",fontsize=10); x.grid(alpha=.3)
    ax[0,0].legend(fontsize=8); fig.supxlabel("true strain %"); fig.supylabel("true stress, MPa"); fig.tight_layout(); fig.savefig(os.path.join(OUT,"scrap_bars.png"),dpi=100)
if __name__=="__main__": main()
