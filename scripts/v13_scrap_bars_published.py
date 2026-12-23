"""The published curve (V13 route S2) for ALL scrap bars, by the project owner's decision, using the app module. PREDICTIONS from pull tests only.
Set PULL_APP to the folder that holds calibration_app if it is not this repository."""
import glob,os,sys
H=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0,os.environ.get("PULL_APP",H))
from calibration_app.core import pull_only as P
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
UNI=os.environ.get("UNIAXIAL_DIR",os.path.join(H,"..","UNIAXIAL TEST")); OUT=os.path.join(H,"calibration_sessions","v13"); os.makedirs(OUT,exist_ok=True)
src=sorted({os.path.basename(x) for x in glob.glob(os.path.join(UNI,"1*mm","*"))}); G={}
for p in sorted(glob.glob(os.path.join(UNI,"1*mm","*","*.GRF"))):
    D=int(os.path.basename(os.path.dirname(os.path.dirname(p)))[:2]); L=None if os.path.exists(p[:-3]+"dat") else 240.
    r=P.read_pull(p,D,L)
    if r["stress"][-1]>400: G.setdefault("ABCDEFGH"[src.index(os.path.basename(os.path.dirname(p)))]+str(D),[]).append(P.characterise(r))
T=["# Scrap bars: loops predicted with the published rebar curve (all sources)","","PREDICTIONS from pull tests only; no cyclic test of these bars exists. Stresses in MPa on nominal area; peaks and energy are for a settled cycle, true stress.","Source D hardens more (peak/yield 1.36-1.39) than any rebar the method was checked on (about 1.17), so its values are the least certain.","",
"| bars | tests | Re | Rm | Rm/Re | peak at 1 % | 2 % | 3 % | energy per cycle at 2 % (MJ/m3) | E (GPa) | sigma_y0 | C1 | gamma1 | C2 | gamma2 | Chaboche misfit % |","|"+"---|"*16]
f,ax=plt.subplots(2,4,figsize=(15,7),sharey=True,layout="constrained")
for k,x in zip(sorted(G,key=lambda k:(k[1:],k)),ax.ravel()):
    q=P.combine(G[k]); c=P.to_chaboche(q); r=[P.predict_loop(q,a) for a in(1,2,3)]; p=c["params"]
    T.append(f"| {k} | {len(G[k])} | {q['Re']:.0f} | {q['Rm']:.0f} | {q['ratio']:.2f} | "+" | ".join(f"{v['peak_tension']:.0f}" for v in r)+f" | {r[1]['energy']:.1f} | {c['E']/1e3:.0f} | {c['sigma_y0']:.0f} | {p[0]:.0f} | {p[1]:.0f} | {p[2]:.0f} | {p[3]:.1f} | {c['misfit_pct']:.1f} |")
    for a,v,col in zip((1,2,3),r,("#2a6fdb","#d9822b","#2e8b57")): x.plot(v["strain"]*100,v["stress"],color=col,lw=2,label=f"{a} % strain")
    x.set_title(f"source {k[0]}, {k[1:]} mm",loc="left"); x.grid(alpha=.25)
ax[0,0].legend(frameon=False,fontsize=9); f.supxlabel("True strain (%)"); f.supylabel("Predicted true stress (MPa)"); f.savefig(os.path.join(OUT,"scrap_loops_published.png"),dpi=100)
open(os.path.join(OUT,"scrap_bars_published.md"),"w").write("\n".join(T)+"\n"); print("\n".join(T))
