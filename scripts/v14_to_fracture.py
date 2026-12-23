"""V14_PROTOCOL.md: published fatigue damage (Kunnath, Heo and Mohle 2009) on the V13 curve, every cycle to fracture.  -> calibration_sessions/v14/"""
import math,os,numpy as np,pandas as pd
from numba import njit
import v13_borrowed_shape as M, v13_visual_report as W
V=M.V; OUT=os.path.join(V.P,"calibration_sessions","v14"); KHM=(.12,.44,.20); VAR={"flat":None,"D1":(KHM,0),"D2":(KHM,1),"D1 Cd 0.35":((.12,.44,.35),0),"D1 Mander life":((.08,.5,.08/(.12/.20)**(.5/.44)),0),"D3":("K15",0),"D4":("K15",1)}
K15={10:(.188,.448),12:(.188,.448),16:(.138,.393),20:(.138,.393)}; ZD=(.12/.20)**(1/.44)   # Kashani et al. 2015 Table 2, L/D 5; Kunnath et al. 2009 Eq. 24
@njit(cache=True)
def quiet(e,th):
    """remove reversals smaller than th; a confirmed reversal keeps its recorded strain from the turning point on"""
    o=e.copy(); d=0; last=e[0]; t=0
    for i in range(1,len(e)):
        x=e[i]
        if (d>=0 and x>=last) or (d<=0 and x<=last):
            if d==0 and x!=last: d=1 if x>last else -1
            last=x; t=i
        elif abs(x-last)>th:
            d=-d; r=last
            for j in range(t+1,i+1): r=max(r,e[j]) if d>0 else min(r,e[j]); o[j]=r
            last=x; t=i
        else: o[i]=last
    return o
@njit(cache=True)
def run(eps,E,fy,b,c,Cf,al,Cd,lamp,total=False):
    """returns stress and damage; Cf = 0 switches damage off, lamp = 0 switches buckling off."""
    n=len(eps); out=np.zeros(n); dam=np.zeros(n); ey=fy/E; d=1.0 if eps[np.argmax(np.abs(eps)>1e-6)]>0 else -1.0; er=sr=x=s=D=0.0; e0=d*ey; s0=d*fy; R=20.0; emax=ey; emin=-ey; Z=(Cf/Cd)**(1/al) if Cf>0 else 0.0; k=1.0; g0=eps[0]; er_g=g0; es=max(55-2.3*lamp,7.0)*ey; fs=max(1.1-.016*lamp,.2)
    for i in range(1,n):
        de=eps[i]-eps[i-1]
        if D>=1: dam[i]=1.0; continue
        if de==0: out[i]=out[i-1]; dam[i]=D; continue
        if de*d<0:
            a=abs(eps[i-1]-er_g)/2 if total else abs(x-er)/2-ey; er_g=eps[i-1]
            if Cf>0: D+=(max(a,0.0)/Cf)**(1/al)
            if D>=1: dam[i]=1.0; continue
            k=1-Z*D; d=-d; er=x; sr=s; emax=max(emax,x); emin=min(emin,x); e0=(sr-E*er-d*fy*(1-b))/(b*E-E); s0=d*fy*(1-b)+b*E*e0; xi=abs(((emax if d>0 else emin)-e0)/ey); R=20-18.5*xi/(.15+xi)
        lo=x-d*1e-3; hi=x+d*(abs(de)+4e-3)
        for _ in range(48):
            m=.5*(lo+hi); q=max((m-er)/(e0-er),0.0) if e0!=er else 0.0; y=sr+(s0-sr)*(b*q+(1-b)*q/(1+q**R)**(1/R)); f=k
            if lamp>0 and y<0 and m<-ey: f=k*max(1-(1-fs)*(-m-ey)/(es-ey),.2)
            if (m+c*f*y-eps[i])*d<0: lo=m
            else: hi=m
        x=m; s=y; out[i]=f*y; dam[i]=D
    return out,dam
def setup(D,n):
    _,_,_,E=V.kashani(D,n); c,e,s=W.full(D,n); t,fy=M.rebar_curve(D,True); F=M.feat(t,fy); return c,e,s,quiet(e,5e-4),fy,(F[3]-fy)/(.05*M.ES),1/E-1/M.ES
def predict(D,n,v):
    c,e,s,eq,fy,b,comp=setup(D,n); a=VAR[v]; K,bk=a if a else ((0.,1.,1.),0); tot=K=="K15"; K=(*K15[D],K15[D][0]/ZD**K15[D][1]) if tot else K; y,d=run(eq,M.ES,fy,b,comp,*K,5*math.sqrt(fy/100)*bk,tot); return c,e,s,y,d
def life(c,d): i=np.nonzero(d>=1)[0]; return float(c[i[0]]) if len(i) else np.nan
def beyond(D,n,v,Nmax=20000):
    """predicted life when fracture is not reached in the record: repeat the last clean cycles' damage rate."""
    c,_,_,_,d=predict(D,n,v); L=life(c,d)
    if np.isfinite(L): return L
    a,b=2,c.max()-1; r=(d[c==b][-1]-d[c==a][-1])/(b-a); return min(Nmax,b+(1-d[c==b][-1])/r) if r>0 else Nmax
def percycle(c,e,s,y):
    o={}
    for k in range(2,c.max()):
        w=c==k
        if w.sum()>=20: T=V.pack(e[w],s[w]); o[k]=(100*math.sqrt(V.v11.v10.v5.mse(y[w],T)/T["S"]),s[w].max(),y[w].max(),-s[w].min(),-y[w].min())
    return o
def main():
    os.makedirs(OUT,exist_ok=True); R=[]; C=[]
    for D in W.DS:
        for n in range(1,7):
            for v in VAR:
                c,e,s,y,d=predict(D,n,v); q=percycle(c,e,s,y); E=np.array([x[0] for x in q.values()]); N=c.max(); R.append((D,n,v,N,np.nan if v=="flat" else beyond(D,n,v),np.median(E)))
                if v in("flat","D1","D2","D3","D4"): C+=[(D,n,v,k,k/N,*x) for k,x in q.items()]
    R=pd.DataFrame(R,columns="D strain method Nf Npred err".split()); C=pd.DataFrame(C,columns="D strain method cycle frac err T_test T_pred C_test C_pred".split()); R.to_csv(os.path.join(OUT,"bars.csv"),index=False); C.to_csv(os.path.join(OUT,"cycles.csv"),index=False)
    P=R.pivot(index=["D","strain"],columns="method",values="err"); L=["# V14 results (V14_PROTOCOL.md)","","| method | loop error, median % | flat V13 | better in | life within x2 | median predicted / measured life | verdict |","|---|---|---|---|---|---|---|"]
    for v in list(VAR)[1:]:
        r=R[R.method==v]; q=r.Npred/r.Nf; m,f=P[v].median(),P["flat"].median(); w=int((P[v]<P["flat"]).sum()); x=(np.abs(np.log2(q))<=1).mean(); L.append(f"| {v} | {m:.1f} | {f:.1f} | {w}/24 | {x*100:.0f} % | {q.median():.2f} | "+(("WORKS" if m<=.75*f and w>=18 and x>=.8 else "DOES NOT PASS") if v in("D1","D2","D3","D4") else "-")+" |")
    L+=["","## Life in cycles, measured / D1 / D3","","| D | 1 % | 2 % | 3 % | 4 % | 5 % | 6 % |","|---|---|---|---|---|---|---|"]+[f"| {D} | "+" | ".join(f"{a.Nf:.0f} / {a.Npred:.0f} / {b.Npred:.0f}" for a,b in zip(R[(R.method=="D1")&(R.D==D)].itertuples(),R[(R.method=="D3")&(R.D==D)].itertuples()))+" |" for D in W.DS]
    L+=["","## Loop error by strain (median over 4 bars, %)","","| strain | flat | D1 | D2 | D3 | D4 |","|---|---|---|---|---|---|"]+[f"| {n} % | "+" | ".join(f"{P.xs(n,level='strain')[v].median():.0f}" for v in("flat","D1","D2","D3","D4"))+" |" for n in range(1,7)]
    open(os.path.join(OUT,"results.md"),"w").write("\n".join(L)+"\n"); print("\n".join(L))
if __name__=="__main__": main()
