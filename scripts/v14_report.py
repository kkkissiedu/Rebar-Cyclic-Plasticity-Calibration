"""Visual report of V14 route D4: published rebar curve + published fatigue damage + published buckling, every cycle to fracture. Run v14_to_fracture.py first."""
import math,os,numpy as np,pandas as pd
import v14_to_fracture as F
from matplotlib.backends.backend_pdf import PdfPages
W,V,M,plt=F.W,F.V,F.M,F.M.plt; INK,BLUE,GREY=W.INK,W.BLUE,"#9a9a9a"; ME="D4"
def main():
    R=pd.read_csv(os.path.join(F.OUT,"bars.csv")); C=pd.read_csv(os.path.join(F.OUT,"cycles.csv")); L=R[R.method==ME].set_index(["D","strain"])
    with PdfPages(os.path.join(F.OUT,"to_fracture_report.pdf")) as pdf:
        def out(f,p=None): pdf.savefig(f); p and f.savefig(os.path.join(F.OUT,p),dpi=110); plt.close(f)
        f=plt.figure(figsize=(11.7,8.3)); f.text(.06,.91,"Following a rebar to fracture from published methods",fontsize=20,fontweight="bold")
        f.text(.06,.42,"Nothing here was fitted to the 24 bars shown (Kashani et al. 2019: B500C, 10 to 20 mm, length 5 diameters).\n\n"
          "1  Loop shape: Giuffre-Menegotto-Pinto curve, constants of Dhakal and Maekawa (2002).\n    Yield and hardening come from pull tests.\n"
          "2  Cracking: each half-cycle uses up part of the bar's life. Life at each strain follows\n    Kashani, Barmi and Malinova (2015), from other bars; damage adds up by Miner's rule.\n"
          "3  Strength loss: strength falls in step with damage, 31 % by fracture, as in Kunnath, Heo and\n    Mohle (2009). At damage = 1 the bar is taken as broken.\n"
          "4  Buckling: extra loss in compression, Dhakal and Maekawa (2002).\n\n"
          "Each file's own unloading stiffness is used, because the machine's grips stretch too.\n"
          "The 2015 fatigue law was chosen after a first choice (constants of Kunnath 2009) narrowly missed.",fontsize=12.5,linespacing=1.6)
        x=f.add_axes([.06,.08,.88,.27]); x.axis("off"); T=[[f"{D} mm"]+[f"{L.loc[(D,n)].Nf:.0f} / {L.loc[(D,n)].Npred:.0f}" for n in range(1,7)] for D in W.DS]; t=x.table(T,colLabels=["Cycles to fracture,\nmeasured / predicted"]+[f"{n} %" for n in range(1,7)],loc="center",cellLoc="center"); t.auto_set_font_size(False); t.set_fontsize(12); t.scale(1,2)
        for (i,_),c in t.get_celld().items(): c.set_edgecolor("#ccc"); i==0 and c.set_height(1.5*c.get_height())
        out(f)
        for D in W.DS:
            f,ax=plt.subplots(2,3,figsize=(11.7,8.3),layout="constrained",sharey=True)
            for n,x in zip(range(1,7),ax.ravel()):
                q=C[(C.D==D)&(C.strain==n)]; a,z=q[q.method==ME],q[q.method=="flat"]; ok=a.T_pred>1; l=L.loc[(D,n)]; k=a.cycle[ok].max(); lw=dict(lw=2)
                x.plot(z.cycle,z.T_pred,color=GREY,lw=1.2,label="Before (no damage)"); x.plot(a.cycle,a.T_test,color=INK,label="Measured, tension",**lw); x.plot(a.cycle,a.C_test,color=INK,ls="--",label="Measured, compression",**lw)
                x.plot(a.cycle[ok],a.T_pred[ok],color=BLUE,label="Predicted, tension",**lw); x.plot(a.cycle[ok],a.C_pred[ok],color=BLUE,ls="--",label="Predicted, compression",**lw)
                if np.isfinite(l.Npred): x.axvline(l.Npred,color=BLUE,lw=1.2,ls=":",label="Predicted fracture")
                x.axvline(l.Nf,color=INK,lw=1.2,ls=":",label="Measured fracture"); x.set_title(f"{n} % strain: broke at {l.Nf:.0f}, predicted {l.Npred:.0f}",loc="left",fontsize=10.5); x.set_xlim(1,1.05*max(l.Nf,l.Npred)); x.set_ylim(0,750)
            ax[0,0].legend(frameon=False,fontsize=8.5,loc="lower left"); f.supxlabel("Cycle"); f.supylabel("Peak true stress (MPa)"); f.suptitle(f"{D} mm bars, every cycle to fracture",fontsize=14); out(f,f"life_{D}mm.png")
        for D,n in((12,2),(12,3),(16,2),(20,4)):
            c,e,s,y,d=F.predict(D,n,ME); N=c.max(); f,ax=plt.subplots(2,3,figsize=(11.7,8.3),layout="constrained",sharex=True,sharey=True); P=L.loc[(D,n)].Npred
            for fr,x in zip((0,.2,.4,.6,.8,.95),ax.ravel()):
                k=min(max(2,int(round(fr*N))),N-1); w=c==k; x.plot(e[w]*100,s[w],color=INK,lw=2,label="Measured"); dead=not np.any(np.abs(y[w])>1)
                if dead: x.text(.03,.95,"predicted already broken",transform=x.transAxes,va="top")
                else: x.plot(e[w]*100,y[w],color=BLUE,lw=2,label="Predicted")
                x.axhline(0,color="#999",lw=.8); x.axvline(0,color="#999",lw=.8); x.set_title(f"Cycle {k} of {N}",loc="left"); x.set_ylim(-700,700)
            ax[0,0].legend(frameon=False,fontsize=9,loc="upper left"); f.supxlabel("True strain (%)"); f.supylabel("True stress (MPa)"); f.suptitle(f"{D} mm bar at {n} % strain: the loops through its life (predicted fracture: cycle {P:.0f})",fontsize=14); out(f,f"loops_life_{D}mm_{n}pct.png")
        f,x=plt.subplots(figsize=(8.3,8.3),layout="constrained"); g=np.array([3,1200]); x.fill_between(g,g/2,g*2,color="#e6e6e6",label="within a factor of 2"); x.plot(g,g,color="#777",lw=1)
        for m,l,mf in(("D1","fatigue constants of Kunnath et al. 2009","white"),(ME,"fatigue law of Kashani et al. 2015",BLUE)): q=R[(R.method==m)&(R.Npred<1200)]; x.plot(q.Nf,q.Npred,ls="",marker="o",ms=9,mfc=mf,mec=BLUE if mf=="white" else "white",mew=1.4,label=l)
        x.set(xscale="log",yscale="log",xlim=g,ylim=g,xlabel="measured cycles to fracture",ylabel="predicted cycles to fracture",title="Life: predicted against measured"); x.legend(frameon=False,loc="upper left"); x.text(.98,.02,"four open points (1 % strain) lie above the chart",transform=x.transAxes,ha="right",fontsize=9); out(f,"life_scatter.png")
    # robustness: own refit of the 2015 raw lives instead of the printed constants
    k0=dict(F.K15); F.K15.update({10:(.165,.415),12:(.165,.415),16:(.115,.350),20:(.115,.350)}); r=np.array([(F.beyond(D,n,ME)/R[(R.D==D)&(R.strain==n)].Nf.iloc[0]) for D in W.DS for n in range(1,7)]); print("2015 law refitted from its raw lives: within x2 %d/24, median ratio %.2f"%((abs(np.log2(r))<=1).sum(),np.median(r))); F.K15.update(k0)
if __name__=="__main__": main()
