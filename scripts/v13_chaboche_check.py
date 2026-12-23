"""V13 follow-up (exploratory): does the Chaboche set fitted to the S2 virtual loops (what ABAQUS would use) still predict the Kashani rebar?"""
import numpy as np
import v13_scrap_bars as X
M,V=X.M,X.V
if __name__=="__main__":
    o=[]
    for D0 in(12,16):
        t,fy=M.rebar_curve(D0,True); _,Ec,sy,p,q=X.chab((D0,M.feat(t,fy))); print(f"B500C {D0} mm: E {Ec/1e3:.0f} sigma_y0 {sy:.0f} C, gamma, Q, b {np.round(p,2).tolist()}  fit to virtual loops {q:.1f} %")
        for D in((10,12) if D0==12 else (16,20)):
            for n in(1,2,3):
                c,e,s,E=V.kashani(D,n); w=c>=2; W=V.pack(e[w],s[w]); Eg=1/(1/E-1/M.ES+1/Ec)
                o.append((D,n,M.err(M.MOD[2].simulate(e,tuple(p),E=Eg,sy0=sy),W,w),M.err(M.MOD[1].simulate(e,(1e-6,10.,1e-6,1.),E=E,sy0=fy),W,w))); print("%d mm %d %%: Chaboche %.1f  none %.1f"%o[-1])
    a=np.array(o); print("median %.1f v %.1f, better in %d/12"%(*np.median(a[:,2:],0),(a[:,2]<a[:,3]).sum()))
