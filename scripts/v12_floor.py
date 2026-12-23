"""Post-hoc context for V12 Part B: best possible N = 1 fit made directly to cycles 2-3 of each file (E fixed as in V12), and the effect of a strength mismatch
(pull curve scaled by the single factor that suits each file best)."""
import os,sys,json,math,numpy as np
from scipy.optimize import differential_evolution,minimize_scalar
import v12_scrap_pull as V
m=V.v11.build_model("chaboche",1); R=json.load(open(os.path.join(V.OUT,"fits.json"))); o=[]
for D in(10,12,16,20):
    for n in(1,2,3):
        c,e,s,E=V.kashani(D,n); w=c>=2; T=V.pack(e[w],s[w]); d=12 if D<=12 else 16
        def ph(sy,p):
            y=m.simulate(e,p,E=E,sy0=sy); return 100*math.sqrt(V.v11.v10.v5.mse(y[w],T)/T["S"]) if np.isfinite(y).all() else 1e6
        f=differential_evolution(lambda z:ph(z[0],(10**z[1],10**z[2],z[3],10**z[4])),[(1,700),(0,6),(-1,4),(0,500),(-2,2)],seed=1,maxiter=200,popsize=15,tol=1e-8); q=R[str((d,"P1",.015))]; k=minimize_scalar(lambda x:ph(q[1]*x,(q[2][0]*x,q[2][1],q[2][2]*x,q[2][3])),bounds=(.5,1.3),method="bounded"); o.append((D,n,f.fun,f.x[0],k.fun,k.x)); print(D,n,"best N=1 fit %.1f %% (sigma_y0 %.0f) | P1 rescaled %.1f %% at x%.2f"%o[-1][2:])
a=np.array(o); print("medians: floor %.1f, rescaled P1 %.1f (factor %.2f), fitted sigma_y0 %.0f"%(np.median(a[:,2]),np.median(a[:,4]),np.median(a[:,5]),np.median(a[:,3])))
