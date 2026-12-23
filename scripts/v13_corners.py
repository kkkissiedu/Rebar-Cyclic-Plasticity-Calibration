"""V13 step 0: how much of the tension-only (V12 P1) loop error lies in the two corners after reversal?
Corner = rising branch at strain below 0, or falling branch at strain above 0, with the stress already past zero."""
import json,os,numpy as np
import v12_scrap_pull as V
if __name__=="__main__":
    R=json.load(open(os.path.join(V.OUT,"fits.json"))); m=V.v11.build_model("chaboche",1); o=[]
    for D in(10,12,16,20):
        for n in(1,2,3):
            c,e,s,E=V.kashani(D,n); q=R[str((12 if D<=12 else 16,"P1",.015))]; y=m.simulate(e,q[2],E=E,sy0=q[1]); w=(c>=2)[1:]; d=np.diff(e); k=(np.sign(d)*e[1:]<0)&(np.sign(d)*y[1:]>0); g=(y-s)[1:]**2*np.abs(d); o.append((D,n,100*g[w&k].sum()/g[w].sum(),100*np.abs(d)[w&k].sum()/np.abs(d)[w].sum()))
    for r in o: print("%d mm %d %%: %.0f %% of the error in the corners (%.0f %% of the path)"%r)
    print("median %.0f %% of the error, %.0f %% of the path"%tuple(np.median(np.array(o)[:,2:],0)))
