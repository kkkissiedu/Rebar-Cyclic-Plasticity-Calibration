"""Published rebar curve (Giuffre-Menegotto-Pinto, constants of Dhakal and Maekawa 2002) against every Kashani L/D 5 bar, shown as loops and engineering
quantities. Pull properties only; nothing fitted here. Run v13_borrowed_shape.py first.   -> calibration_sessions/v13/published_curve_report.pdf, published_curve_table.csv"""
import csv,math,os,numpy as np,pandas as pd
import v13_borrowed_shape as M
from matplotlib.backends.backend_pdf import PdfPages
V=M.V; plt=M.plt; plt.rcParams.update({"font.size":10,"axes.spines.top":False,"axes.spines.right":False,"axes.grid":True,"grid.alpha":.25,"axes.axisbelow":True})
INK,BLUE="#1a1a1a","#2a6fdb"; DS=(10,12,16,20)
def full(D,n):
    hdr=None; o=[]
    for r in csv.reader(open(os.path.join(V.KAS,f"{D}mm dia","LD5",f"{n}data.csv"),newline="")):
        if not r: continue
        if hdr is None:
            if r[0].strip().strip('"').lower().startswith("notes"): hdr=[c.strip().strip('"').lower() for c in r]
            continue
        try: o.append([float(r[hdr.index(k)]) for k in("cycle","position mm","load kn")])
        except(ValueError,IndexError): pass
    a=np.array(o); e=(a[:,1]-a[0,1])/(5*D); s=(a[:,2]-a[0,2])*4000/math.pi/D**2; return a[:,0].astype(int),np.log1p(e),s*(1+e)
def predict(D,e,E):
    t,fy=M.rebar_curve(D,True); F=M.feat(t,fy); return M.gmp(e,M.ES,fy,(F[3]-fy)/(.05*M.ES),20.,18.5,.15,1/E-1/M.ES)
def crossing(x,y,at,up):
    d=np.diff(x); i=np.nonzero(((x[:-1]-at)*(x[1:]-at)<=0)&(np.sign(d)==(1 if up else -1)))[0]; return np.nan if not len(i) else float(np.interp(at,sorted(x[i[0]:i[0]+2]),y[i[0]:i[0]+2] if x[i[0]]<x[i[0]+1] else y[i[0]:i[0]+2][::-1]))
def quant(c,e,s):
    o=[]
    for k in(2,3):
        w=c==k; x,y=e[w],s[w]; X,Y=np.r_[x,x[0]],np.r_[y,y[0]]; o.append((y.max(),-y.min(),abs(np.sum(.5*(Y[1:]+Y[:-1])*np.diff(X))),crossing(x,y,0,True),-crossing(x,y,0,False)))
    return np.nanmean(o,0)
Q=("Peak stress, tension (MPa)","Peak stress, compression (MPa)","Energy absorbed per cycle (MJ/m³)","Stress at zero strain, rising (MPa)","Stress at zero strain, falling (MPa)")
def main():
    R={}; T=[]
    for D in DS:
        for n in range(1,7):
            _,_,_,E=V.kashani(D,n); c,e,s=full(D,n); y=predict(D,e,E); w=(c==2)|(c==3); W=V.pack(e[w],s[w]); er=M.err(y,W,w); R[D,n]=(c,e,s,y,er); a,b=quant(c,e,s),quant(c,e,y); T.append([D,n,er]+[v for q in zip(a,b) for v in q])
    T=pd.DataFrame(T,columns=["D","strain","loop_error_pct"]+[f"{q} | {k}" for q in Q for k in("test","predicted")]); T.to_csv(os.path.join(M.OUT,"published_curve_table.csv"),index=False,float_format="%.2f",encoding="utf-8-sig")
    lab=dict(ls="",marker="o",ms=8,mec="white",mew=1)
    with PdfPages(os.path.join(M.OUT,"published_curve_report.pdf")) as pdf:
        def out(f,png=None):
            pdf.savefig(f); png and f.savefig(os.path.join(M.OUT,png),dpi=110); plt.close(f)
        f=plt.figure(figsize=(11.7,8.3)); g=lambda k,q:T[f"{q} | predicted"][k]/T[f"{q} | test"][k]-1; tab=[]
        for name,k in(("1 %",T.strain==1),("2-3 %",T.strain.between(2,3)),("4-5 %",T.strain.between(4,5)),("6 %",T.strain==6)): tab.append([name,str(k.sum()),f"{T.loop_error_pct[k].median():.0f} %"]+[f"{100*g(k,q).median():+.0f} %  ({100*g(k,q).abs().max():.0f} %)" for q in Q[:3]])
        f.text(.06,.91,"Can a pull test predict the cyclic loops of rebar?",fontsize=20,fontweight="bold")
        f.text(.06,.64,"Published rebar curve (Giuffre-Menegotto-Pinto, constants of Dhakal and Maekawa 2002)\nagainst 24 Kashani et al. (2019) bars: B500C, 10 to 20 mm, length 5 diameters.\n\n"
          "What went in: yield 540 / 530 MPa and a hardening slope from pull tests of the same grade.\nThe loops were not used to fit anything, except that each file's unloading stiffness was read\nfrom its own test, because the machine's grips stretch too.",fontsize=12.5,linespacing=1.5)
        x=f.add_axes([.06,.27,.88,.27]); x.axis("off"); t=x.table(tab,colLabels=["Strain","Bars","Loop error\n(typical)","Peak tension\ntypical (worst)","Peak compression\ntypical (worst)","Energy per cycle\ntypical (worst)"],loc="center",cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(11.5); t.scale(1,2.1)
        for (i,_),c in t.get_celld().items(): c.set_edgecolor("#cccccc"); i==0 and c.set_height(1.5*c.get_height())
        f.text(.06,.07,"Good at 2-3 % strain. Weak spots: small loops at 1 %, compression above 3 % (bars buckle), and late life (no damage).\nPlus means predicted too high. One rebar grade only. Small spikes in the last page come from tiny wobbles in the machine signal.",fontsize=11.5,linespacing=1.5); out(f,"summary_page.png")
        for n in range(1,7):
            f,ax=plt.subplots(2,2,figsize=(11.7,8.3),layout="constrained")
            for D,x in zip(DS,ax.ravel()):
                c,e,s,y,er=R[D,n]; w=(c==2)|(c==3); x.plot(e[w]*100,s[w],color=INK,lw=2,label="Measured"); x.plot(e[w]*100,y[w],color=BLUE,lw=2,label="Predicted from pull properties"); x.axhline(0,color="#999",lw=.8); x.axvline(0,color="#999",lw=.8)
                q=T[(T.D==D)&(T.strain==n)].iloc[0]; g=lambda i:100*(q[f"{Q[i]} | predicted"]/q[f"{Q[i]} | test"]-1); x.set_title(f"{D} mm bar",loc="left",fontweight="bold"); x.text(.98,.03,f"peak tension {g(0):+.0f} %\npeak compression {g(1):+.0f} %\nenergy {g(2):+.0f} %",transform=x.transAxes,ha="right",va="bottom",fontsize=10); x.set_ylim(-760,760)
            ax[0,0].legend(loc="upper left",frameon=False,fontsize=9); f.supxlabel("True strain (%)"); f.supylabel("True stress (MPa)"); f.suptitle(f"{n} % strain, cycles 2 and 3"+("" if n<4 else ": outside the range used for the pass rule"),fontsize=14); out(f,f"loops_{n}pct.png")
        f,ax=plt.subplots(2,3,figsize=(11.7,8.3),layout="constrained"); ax=ax.ravel(); K=T[T.strain<=3]
        for i,q in enumerate(Q):
            x=ax[i]; a,b=T[f"{q} | test"],T[f"{q} | predicted"]; hi=1.08*max(a.max(),b.max()); lo=min(0,1.1*min(a.min(),b.min())); x.fill_between([0,hi],[0,.9*hi],[0,1.1*hi],color="#e4e4e4",lw=0); x.plot([lo,hi],[lo,hi],color="#777",lw=1)
            m=T.strain<=3; x.plot(a[m],b[m],color=BLUE,**lab); x.plot(a[~m],b[~m],ls="",marker="o",ms=8,mfc="white",mec=BLUE,mew=1.5); r=K[f"{q} | predicted"]/K[f"{q} | test"]-1; x.set_title(q,fontsize=10,loc="left"); x.set(xlim=(lo,hi),ylim=(lo,hi),xlabel="measured",ylabel="predicted")
        ax[5].axis("off"); ax[5].plot([],[],color=BLUE,label="1-3 % strain",**lab); ax[5].plot([],[],ls="",marker="o",ms=8,mfc="white",mec=BLUE,mew=1.5,label="4-6 % strain"); ax[5].plot([],[],color="#777",label="perfect prediction"); ax[5].fill_between([],[],[],color="#e4e4e4",label="within 10 %"); ax[5].legend(loc="center",frameon=False,fontsize=11); f.suptitle("What an engineer reads from the loops: predicted against measured, 24 bars",fontsize=14); out(f,"quantities.png")
        f,ax=plt.subplots(2,3,figsize=(11.7,8.3),layout="constrained")
        for n,x in zip(range(1,7),ax.ravel()):
            c,e,s,y,_=R[12,n]; N=c.max(); k=[j for j in range(2,N) if (c==j).sum()>20]; 
            for v,col,l in((s,INK,"Measured"),(y,BLUE,"Predicted")): x.plot(np.array(k)/N,[v[c==j].max() for j in k],color=col,lw=2,label=l+", tension"); x.plot(np.array(k)/N,[-v[c==j].min() for j in k],color=col,lw=2,ls="--",label=l+", compression")
            x.set_title(f"{n} % strain ({N} cycles)",loc="left"); x.set(ylim=(0,760),xlim=(0,1))
        ax[0,0].legend(frameon=False,fontsize=8,loc="lower left"); f.supxlabel("Fraction of life (1 = fracture)"); f.supylabel("Peak true stress (MPa)"); f.suptitle("12 mm bars, every cycle: the method has no damage, so it cannot follow the bar to fracture",fontsize=14); out(f,"whole_life.png")
    L=[]
    for g,k in(("1",T.strain==1),("2-3",T.strain.between(2,3)),("4-5",T.strain.between(4,5)),("6",T.strain==6)):
        L.append([g+" %",k.sum(),T.loop_error_pct[k].median()]+[x for q in Q for x in[100*(T[f"{q} | predicted"][k]/T[f"{q} | test"][k]-1).median(),(T[f"{q} | predicted"][k]/T[f"{q} | test"][k]-1).abs().max()*100]])
    S=pd.DataFrame(L,columns=["strain","bars","loop error"]+[x for q in("peakT","peakC","energy","s0up","s0down") for x in(q+" med%",q+" worst%")]); print(S.round(0).to_string(index=False)); S.to_csv(os.path.join(M.OUT,"published_curve_summary.csv"),index=False,float_format="%.1f")
if __name__=="__main__": main()
