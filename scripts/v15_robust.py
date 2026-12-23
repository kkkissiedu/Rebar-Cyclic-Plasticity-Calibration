"""V15 addition: finer mesh and a slightly bent bar."""
import json,math,os,re,numpy as np
from concurrent.futures import ThreadPoolExecutor
import v15_abaqus as A, v15_score_bars as B
P,M,V=A.P,A.M,A.V
def bend(name,new,L,f=.001):
    s=open(os.path.join(A.OUT,name+".inp")).read(); a=s.index("*NODE\n")+6; b=s.index("*ELEMENT",a); o=[]
    for r in s[a:b].split("\n"):
        q=r.split(","); o.append(r if len(q)<4 else f"{q[0]}, {float(q[1])+f*L*math.sin(math.pi*float(q[3])/L):.7f}, {q[2].strip()}, {q[3].strip()}")
    open(os.path.join(A.OUT,new+".inp"),"w").write(s[:a]+"\n".join(o)+s[b:]); return new
def score(name):
    c,w,e,t,m,comp=A.kash(12,3); ta,ea,sa,lat=B.bar(name,12); _,et,s=(q[w] for q in A.F.W.full(12,3)); k=c[w]>=2; T=V.pack(et[k],s[k]); return M.err(np.interp(t,ta,sa),T,k),lat.max()
if __name__=="__main__":
    c,w,e,t,m,comp=A.kash(12,3); g=A.ogrid; k=np.r_[True,np.diff(t)>1e-9]; tt,ee=t[k],e[k]; u=np.unique(np.r_[np.linspace(0,tt[-1],400),tt[np.r_[0,np.nonzero(np.diff(np.sign(np.diff(ee))))[0]+1,-1]]])
    A.ogrid=lambda R:g(R,8,5); A.bar("fine_12mm_3pct",12,m,u,np.interp(u,tt,ee)*60,comp,nz=54); A.ogrid=g
    J=["fine_12mm_3pct",bend("kash_12mm_3pct","bent_12mm_3pct",60),bend("scrap_D12_3pct","bent_D12_3pct",60)]
    with ThreadPoolExecutor(3) as ex: list(ex.map(lambda j:A.job(j,4),J))
    L=["","## Robustness (exploratory)",""]+["- Kashani 12 mm, 3 %%, %s: error %.1f %%, sideways %.2f mm"%((l,)+score(n)) for n,l in(("kash_12mm_3pct","as run"),("fine_12mm_3pct","finer mesh"),("bent_12mm_3pct","bow of 0.1 % of length"))]
    ta,ea,sa,lat=B.bar("bent_D12_3pct",12); a=B.bar("scrap_D12_3pct",12); z=ta>=2; y=a[0]>=2; L.append("- Scrap D12, 3 %%, bow of 0.1 %% of length: peak tension %.0f (straight %.0f), compression %.0f (straight %.0f) MPa, sideways %.2f mm"%(sa[z].max(),a[2][y].max(),-sa[z].min(),-a[2][y].min(),lat.max()))
    open(os.path.join(A.OUT,"results.md"),"a").write("\n".join(L)+"\n"); print("\n".join(L))
