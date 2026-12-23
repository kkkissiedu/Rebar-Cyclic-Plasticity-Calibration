"""V15_PROTOCOL.md: pull-only Chaboche values in ABAQUS, single elements and full bars.  python v15_abaqus.py [elements|bars|score]"""
import csv,glob,json,math,os,subprocess,sys,time,numpy as np
from concurrent.futures import ThreadPoolExecutor
import v14_scrap_bars as S
F,V,M,P=S.F,S.V,S.M,S.P; W=F.W; OUT=os.path.join(V.P,"calibration_sessions","v15"); ABQ=os.environ.get("ABAQUS_CMD","abaqus")
EXTRACT='''from __future__ import print_function
import sys
from odbAccess import openOdb
a=sys.argv[sys.argv.index("--")+1:] if "--" in sys.argv else sys.argv[1:]
o=openOdb(a[0],readOnly=True); f=open(a[1],"w"); s=list(o.steps.values())[-1]
for n,r in s.historyRegions.items():
    for k,h in r.historyOutputs.items():
        for t,v in h.data: f.write("%s,%s,%.9g,%.9g\\n"%(n.replace(",",";"),k,t,v))
f.close(); o.close()
'''
def mat(name,c): return P.ChabocheModel(2).material_block(c["params"],E=c["E"],nu=.3,sy0=c["sigma_y0"],name=name).rstrip("\n")
def scrap():
    src=sorted({os.path.basename(x) for x in glob.glob(os.path.join(V.UNI,"1*mm","*"))}); G={}
    for p in sorted(glob.glob(os.path.join(V.UNI,"1*mm","*","*.GRF"))):
        D=int(os.path.basename(os.path.dirname(os.path.dirname(p)))[:2]); r=P.read_pull(p,D,None if os.path.exists(p[:-3]+"dat") else 240.)
        if r["stress"][-1]>400: G.setdefault("ABCDEFGH"[src.index(os.path.basename(os.path.dirname(p)))]+str(D),[]).append(P.characterise(r))
    return {k:P.combine(v) for k,v in G.items()}
def amp(name,t,u): return [f"*AMPLITUDE, NAME={name}"]+[f"{a:.6f}, {b:.9f}" for a,b in zip(t,u)]
def job(name,cpus=1):
    for x in glob.glob(os.path.join(OUT,name+".*")):
        if not x.endswith(".inp"): os.remove(x)
    t=time.time(); r=subprocess.run(f"{ABQ} job={name} input={name}.inp cpus={cpus} interactive ask_delete=OFF",cwd=OUT,shell=True,capture_output=True,text=True,timeout=4*3600)
    sta=os.path.join(OUT,name+".sta"); ok=os.path.exists(sta) and "COMPLETED SUCCESSFULLY" in open(sta).read(); subprocess.run(f"{ABQ} python _x.py -- {name}.odb {name}.csv",cwd=OUT,shell=True,capture_output=True,text=True)
    print(name,"completed" if ok else "FAILED "+(r.stdout+r.stderr)[-300:],f"{time.time()-t:.0f} s",flush=True); return name,ok
def hist(name):
    d={}
    for r in csv.reader(open(os.path.join(OUT,name+".csv"))): d.setdefault((r[0],r[1]),[]).append((float(r[2]),float(r[3])))
    return {k:np.array(v) for k,v in d.items()}
def prep():
    os.makedirs(OUT,exist_ok=True); open(os.path.join(OUT,"_x.py"),"w").write(EXTRACT)
def elements():
    prep(); G=scrap(); C={k:P.to_chaboche(q) for k,q in G.items()}; json.dump({k:{**C[k],"Re":G[k]["Re"],"b":G[k]["b"]} for k in C},open(os.path.join(OUT,"materials.json"),"w"),indent=1)
    N=["*HEADING","24 single elements","*NODE"]; E=[]; B=[]; A=[]; T=[]; H=[]; m=0
    for k in C:
        for a in(1,2,3):
            m+=1; o=10*(m-1); x=3*m
            for i,(p,q,r) in enumerate(((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1)),1): N.append(f"{o+i}, {x+p}., {q}., {r}.")
            E+=[f"*ELEMENT, TYPE=C3D8R, ELSET={k}_{a}",f"{m}, "+", ".join(str(o+i) for i in range(1,9)),f"*SOLID SECTION, ELSET={k}_{a}, MATERIAL=M_{k}"]
            B+=[f"{o+i}, 3, 3" for i in(1,2,3,4)]+[f"{o+1}, 1, 2",f"{o+2}, 2, 2"]; T+=[(o+i,a) for i in(5,6,7,8)]; H+=["*ELEMENT OUTPUT, ELSET=%s_%d"%(k,a),"S33, LE33"]
    for a in(1,2,3): e=P.strain_history(a,3)[::4]; A+=amp(f"A{a}",np.arange(len(e))/100,np.exp(e)-1)
    L=N+E+[x for k in C for x in mat("M_"+k,C[k]).split("\n")]+A+["*BOUNDARY"]+B+["*STEP, NLGEOM=YES, INC=100000","*STATIC","0.01, 3., 1e-7, 0.01"]
    for a in(1,2,3): L+=[f"*BOUNDARY, AMPLITUDE=A{a}"]+[f"{n}, 3, 3, 1." for n,b in T if b==a]
    open(os.path.join(OUT,"elements.inp"),"w").write("\n".join(L+["*OUTPUT, HISTORY, FREQUENCY=1"]+H+["*END STEP"])+"\n"); job("elements")
def ogrid(R,n=6,m=4):
    """nodes and quads of a disc: n x n core, m rings"""
    a=.55*R; P_=[]; ix={}
    def nd(x,y):
        k=(round(x,7),round(y,7))
        if k not in ix: ix[k]=len(P_); P_.append((x,y))
        return ix[k]
    g=np.linspace(-1,1,n+1); f=lambda u,v:(a*u*(1-.15*(v*v)) ,a*v*(1-.15*(u*u))); Q=[[nd(*f(g[i],g[j])) for i in range(n+1)],] if 0 else []
    c=lambda i,j:nd(*f(g[i],g[j]))
    for i in range(n):
        for j in range(n): Q.append((c(i,j),c(i+1,j),c(i+1,j+1),c(i,j+1)))
    rim=[(i,0) for i in range(n)]+[(n,j) for j in range(n)]+[(i,n) for i in range(n,0,-1)]+[(0,j) for j in range(n,0,-1)]
    def r(k,l):
        i,j=rim[k%len(rim)]; x,y=f(g[i],g[j]); t=math.radians(-135+360*(k%len(rim))/len(rim)); w=l/m; return nd(x*(1-w)+R*math.cos(t)*w,y*(1-w)+R*math.sin(t)*w)
    for k in range(len(rim)):
        for l in range(m): Q.append((r(k,l),r(k,l+1),r(k+1,l+1),r(k+1,l)))
    return P_,Q
def bar(name,D,c,t,travel,comp,nz=36):
    """solid bar of length 5D; travel (mm) applied through a spring of compliance comp (strain per MPa) if comp > 0"""
    R,Lz,A0=D/2,5*D,math.pi*D*D/4; xy,Q=ogrid(R); n=len(xy); L=["*HEADING",name,"*NODE"]
    for k in range(nz+1): L+=[f"{k*n+i+1}, {x:.7f}, {y:.7f}, {Lz*k/nz:.7f}" for i,(x,y) in enumerate(xy)]
    ref,act=(nz+1)*n+1,(nz+1)*n+2; L+=[f"{ref}, 0., 0., {Lz}",f"{act}, 0., 0., {Lz}","*ELEMENT, TYPE=C3D8R, ELSET=BAR"]; e=0
    for k in range(nz):
        for q in Q: e+=1; L.append(f"{e}, "+", ".join(str(k*n+i+1) for i in q)+", "+", ".join(str((k+1)*n+i+1) for i in q))
    mid=(nz//2)*n+1+min(range(n),key=lambda i:xy[i][0]**2+xy[i][1]**2); top=range(nz*n+1,(nz+1)*n+1)
    L+=["*NSET, NSET=BOT, GENERATE",f"1, {n}, 1","*NSET, NSET=TOP, GENERATE",f"{nz*n+1}, {(nz+1)*n}, 1",f"*NSET, NSET=ACT",str(act),"*NSET, NSET=MID",str(mid),"*SOLID SECTION, ELSET=BAR, MATERIAL=STEEL"]
    for i in top: L+=["*EQUATION","2",f"{i}, 3, 1., {ref}, 3, -1."]
    if comp>0: L+=["*ELEMENT, TYPE=SPRING2, ELSET=MACHINE",f"{e+1}, {act}, {ref}","*SPRING, ELSET=MACHINE","3, 3",f"{A0/(comp*Lz):.6g}"]
    else: L+=["*EQUATION","2",f"{ref}, 3, 1., {act}, 3, -1."]
    L+=mat("STEEL",c).split("\n")+amp("PATH",t,travel)+["*BOUNDARY","BOT, 1, 3","TOP, 1, 2",f"{ref}, 1, 2",f"{act}, 1, 2","*STEP, NLGEOM=YES, INC=100000","*STATIC",f"0.005, {t[-1]:.6f}, 1e-8, 0.01","*BOUNDARY, AMPLITUDE=PATH","ACT, 3, 3, 1.","*OUTPUT, FIELD, TIME INTERVAL=0.25","*NODE OUTPUT","U","*ELEMENT OUTPUT","S, LE, PEEQ","*OUTPUT, HISTORY, FREQUENCY=1","*NODE OUTPUT, NSET=ACT","U3, RF3","*NODE OUTPUT, NSET=MID","U1, U2","*END STEP"]
    open(os.path.join(OUT,name+".inp"),"w").write("\n".join(L)+"\n"); return name
def kash(D,n):
    c,_,_,eq,fy,b,comp=F.setup(D,n); w=c<=3; e=np.exp(eq[w])-1; g=np.r_[0,np.cumsum(np.abs(np.diff(e)))]; t=g/(4*n/100); return c,w,e,t,P.to_chaboche({"Re":fy,"b":b}),comp
def bars():
    prep(); J=[]
    for D in(12,16):
        for n in(2,3):
            c,w,e,t,m,comp=kash(D,n); k=np.r_[True,np.diff(t)>1e-9]; tt,ee=t[k],e[k]; u=np.unique(np.r_[np.linspace(0,tt[-1],400),tt[np.r_[0,np.nonzero(np.diff(np.sign(np.diff(ee))))[0]+1,-1]]]); J.append(bar(f"kash_{D}mm_{n}pct",D,m,u,np.interp(u,tt,ee)*5*D,comp))
    C=json.load(open(os.path.join(OUT,"materials.json")))
    for g in("A12","D12"):
        for n in(2,3): e=np.exp(P.strain_history(n,3)[::4])-1; J.append(bar(f"scrap_{g}_{n}pct",12,C[g],np.arange(len(e))/100,e*60,0.))
    with ThreadPoolExecutor(4) as ex: list(ex.map(lambda j:job(j,3),J))
if __name__=="__main__":
    a=sys.argv[1] if len(sys.argv)>1 else "elements"; {"elements":elements,"bars":bars}[a]()
