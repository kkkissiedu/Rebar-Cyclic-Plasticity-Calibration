"""Run v13_borrowed_shape.py first. V13 follow-up (exploratory, after the results): try to break S1 and S2 on rebar, and see which steels each suits."""
import json,os,numpy as np
import v13_borrowed_shape as M
V=M.V; z=json.load(open(os.path.join(M.OUT,"shape.json")))["S1|-"][0]
def run(ns,fyk=1.,ek=1.,hk=1.,R=(20.,18.5,.15),pe=.015):
    o=[]
    for D in(10,12,16,20):
        d=12 if D<=12 else 16; fy=M.FYK[D]; t=V.synth(d,pe); q=t["sig"]*fy/V.B500[d][0]; q=np.where(q>fy,fy+(q-fy)*hk,q)*fyk; F=M.feat(V.pack(t["eps"],q),fy*fyk)
        for n in ns:
            c,e,s,E=V.kashani(D,n); E*=ek; w=c>=2; W=V.pack(e[w],s[w]); m,sy,p=M.par("S1",z,F)
            o.append((M.err(m.simulate(e,p,E=E,sy0=sy),W,w),M.err(M.gmp(e,M.ES,fy*fyk,max((F[3]-fy*fyk)/(.05*M.ES),1e-4),*R,1/E-1/M.ES),W,w),M.err(M.MOD[1].simulate(e,(1e-6,10.,1e-6,1.),E=E,sy0=fy*fyk),W,w)))
    a=np.array(o); return "S1 %.1f  S2 %.1f  none %.1f  (S2 better in %d/%d)"%(*np.median(a,0),(a[:,1]<a[:,2]).sum(),len(a))
if __name__=="__main__":
    print("base 1-3 %          ",run((1,2,3)))
    for n in(4,5,6): print(f"larger strain {n} %     ",run((n,)))
    for k in(.9,1.1): print(f"yield x{k}           ",run((1,2,3),fyk=k))
    for k in(.9,1.1): print(f"stiffness x{k}       ",run((1,2,3),ek=k))
    for k in(.5,1.5): print(f"pull hardening x{k}  ",run((1,2,3),hk=k))
    for p in(.005,.025): print(f"plateau end {p}     ",run((1,2,3),pe=p))
    for R in((15.,18.5*15/20,.15),(20.,17.5,.15),(20.,19.,.15),(20.,18.5,.05),(20.,18.5,.3)): print("shape constants",R,run((1,2,3),R=R))
    print("\nstructural steels by hardening ratio"); o=[]
    for q in M.pool():
        Re,H,k,s5=q[2]; t=V.v11.v10.load(next(i for i in V.v11.v10.POOL if i["id"]==q[0])["mono"]); rm=(t["sig"]/np.exp(t["eps"])).max()/Re
        fz=json.load(open(os.path.join(M.OUT,"shape.json")))["S1|"+q[1]][0]; o.append((rm,M.steel("S1",fz,q),M.pooled(lambda t:M.gmp(t["eps"],q[3],Re,max((s5-Re)/(.05*q[3]),1e-4),20.,18.5,.15,0.),q[4]),M.pooled(lambda t:M.MOD[1].simulate(t["eps"],(1e-6,10.,1e-6,1.),E=q[3],sy0=Re),q[4])))
    o=np.array(o)
    for a,b in((1,1.2),(1.2,1.3),(1.3,1.42),(1.42,1.8)): k=(o[:,0]>=a)&(o[:,0]<b); print(f"Rm/Re {a}-{b}: n {k.sum()}  S1 %.1f  S2 %.1f  none %.1f"%tuple(np.median(o[k,1:],0)))
