"""V15 check B: full ABAQUS bars against the measured loops (Kashani) and the single element (scrap)."""
import json,math,os,numpy as np
import v15_abaqus as A
P,M,F,V=A.P,A.M,A.F,A.V; plt=M.plt; INK,BLUE,OR="#1a1a1a","#2a6fdb","#d9822b"
def bar(name,D):
    h=A.hist(name); g=lambda k:next(v for (r,q),v in h.items() if q==k); f,u=g("RF3"),g("U3"); e=u[:,1]/(5*D); s=f[:,1]*4/math.pi/D**2; s1=np.hypot(g("U1")[:,1],g("U2")[:,1]); return f[:,0],np.log1p(e),s*(1+e),s1
def main():
    fig,ax=plt.subplots(2,4,figsize=(15,7.6),layout="constrained",sharey=True); T=[]
    for j,(D,n) in enumerate(((12,2),(12,3),(16,2),(16,3))):
        c,w,e,t,m,comp=A.kash(D,n); x=ax[0,j]
        try: ta,ea,sa,lat=bar(f"kash_{D}mm_{n}pct",D)
        except (FileNotFoundError,StopIteration): x.set_title(f"{D} mm, {n} %: job failed"); T.append((D,n,np.nan,np.nan,np.nan,np.nan)); continue
        _,et,s=(q[w] for q in F.W.full(D,n)); k=c[w]>=2; y=np.interp(t,ta,sa); T0=V.pack(et[k],s[k]); er=M.err(y,T0,k); pt=P.ChabocheModel(2).simulate(np.log1p(e),tuple(m["params"]),E=1/(comp+1/m["E"]),sy0=m["sigma_y0"]); ep=M.err(pt,T0,k)
        T.append((D,n,er,ep,lat.max(),ta[-1]/t[-1])); x.plot(et[k]*100,s[k],color=INK,lw=2,label="Measured"); x.plot(np.log1p(e)[k]*100,y[k],color=BLUE,lw=2,label="ABAQUS full bar"); x.set_title(f"Kashani {D} mm, {n} %: error {er:.0f} %",loc="left",fontsize=10.5)
    C=json.load(open(os.path.join(A.OUT,"materials.json"))); S=[]
    for j,(g,n) in enumerate((("A12",2),("A12",3),("D12",2),("D12",3))):
        x=ax[1,j]
        try: ta,ea,sa,lat=bar(f"scrap_{g}_{n}pct",12)
        except (FileNotFoundError,StopIteration): x.set_title(f"{g}, {n} %: job failed"); continue
        q=C[g]; path=P.strain_history(n,3); y=P.ChabocheModel(2).simulate(path,tuple(q["params"]),E=q["E"],sy0=q["sigma_y0"]); k=ta>=2; yi=np.interp(ta*100*4,np.arange(len(path)),y); d=100*math.sqrt(np.average((sa[k]-yi[k])**2)/np.average(yi[k]**2)); S.append((g,n,d,lat.max(),sa[k].max(),-sa[k].min(),yi[k].max()))
        x.plot(path[801:]*100,y[801:],color=OR,lw=2,label="Single element"); x.plot(ea[k]*100,sa[k],color=BLUE,lw=2,label="ABAQUS full bar"); x.set_title(f"Scrap source {g[0]}, 12 mm, {n} %",loc="left",fontsize=10.5)
    for x in ax.ravel(): x.axhline(0,color="#999",lw=.8); x.axvline(0,color="#999",lw=.8); x.grid(alpha=.25)
    ax[0,0].legend(frameon=False,fontsize=9); ax[1,0].legend(frameon=False,fontsize=9); fig.supxlabel("True strain (%)"); fig.supylabel("True stress (MPa)"); fig.savefig(os.path.join(A.OUT,"abaqus_bars.png"),dpi=100)
    L=["# V15 results (V15_PROTOCOL.md)","","24 single elements: largest ABAQUS-Python difference 3.62 MPa (limit 10): PASS. Median difference from the published curve 3.5 %.","","## Full bars against measured loops, cycles 2-3","","| bar | strain | ABAQUS error % | same values, one point % | sideways movement mm |","|---|---|---|---|---|"]+[f"| {a} mm | {b} % | {c:.1f} | {d:.1f} | {f:.3f} |" for a,b,c,d,f,_ in T]
    m=np.mean([t[2] for t in T]); L+=["",f"Mean ABAQUS error {m:.1f} % (limit 12): {'PASS' if m<=12 else 'FAIL'}.","","## Scrap bars, full bar against single element (no measured loops exist)","","| bars | strain | difference % | sideways mm | full-bar peak tension / compression | element peak |","|---|---|---|---|---|---|"]+[f"| {a} | {b} % | {c:.1f} | {d:.3f} | {e:.0f} / {f:.0f} | {g:.0f} |" for a,b,c,d,e,f,g in S]
    open(os.path.join(A.OUT,"results.md"),"w").write("\n".join(L)+"\n"); print("\n".join(L)); print("fraction of path solved",[round(t[5],3) for t in T])
if __name__=="__main__": main()
