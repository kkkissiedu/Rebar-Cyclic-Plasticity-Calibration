"""V15 check E: ABAQUS elements against Python Chaboche and the published curve."""
import json,os,numpy as np
import v15_abaqus as A
P,M=A.P,A.M
def series(m):
    h=A.hist("elements"); k=f"Element PART-1-1.{m} Int Point 1"; return h[(k,"LE33")],h[(k,"S33")]
if __name__=="__main__":
    C=json.load(open(os.path.join(A.OUT,"materials.json"))); m=0; w=[]; 
    for k in C:
        for a in(1,2,3):
            m+=1; e,s=series(m); c=C[k]; path=e[:,1]; f=np.unique(np.r_[np.interp(np.linspace(0,1,1),[0,1],[0,0])]) if 0 else None
            fine=np.concatenate([[path[0]]]+[np.linspace(path[i],path[i+1],6)[1:] for i in range(len(path)-1)]); y=P.ChabocheModel(2).simulate(fine,tuple(c["params"]),E=c["E"],sy0=c["sigma_y0"])[::5]; g=P.rebar_curve(path,c["Re"],c["b"])
            t=e[:,0]>=2; q=100*np.sqrt(np.average((s[t,1]-g[t])**2)/np.average(g[t]**2)); w.append((k,a,np.abs(s[:,1]-y).max(),q,s[t,1].max(),g[t].max())); 
    for r in w: print("%s %d %%: ABAQUS-Python max %.2f MPa | v published curve %.1f %% | peak %.0f v %.0f"%r)
    x=np.array([r[2:] for r in w]); print("largest ABAQUS-Python difference %.2f MPa -> %s; median difference from published curve %.1f %%"%(x[:,0].max(),"PASS" if x[:,0].max()<=10 else "FAIL",np.median(x[:,1])))
