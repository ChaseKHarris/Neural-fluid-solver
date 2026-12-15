"""002 and 004 matched fully developed mesh regression. SI units."""
import json
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from numericalResearch.meshing.circularOffset import CircularOffsetPolicy,buildCircularSection,sweepSection
from numericalResearch.meshing.quadraticBasis import auditQ8,auditT6,edgeCurve,certifyQ8,certifyT6
from numericalResearch.solvers.helical import HelicalSection,p2nodes
from numericalResearch.solvers.quadraticHelical import solveQuadraticHelical,legacySection,graphThermalLaminar
HERE=Path(__file__).resolve().parent
OUT=HERE/"results";OUT.mkdir(exist_ok=True)

def pin(wrapped):
    # Use the public Pin/Wire geometry API when project dependencies are available.
    try:
        from numericalResearch.geometry.components import Pin,Wire
        return Pin("pin",(0.,0.),.00762,Wire("wire",.0015,.0508,overlap=.0001,junctionFill=.7) if wrapped else None)
    except ImportError:
        # Minimal geometry-only fixture for offline standalone execution; the
        # tangent endpoints are the same equations as HelicalWire.bridge.
        R=.00381;r=.00075;d=R+r-.0001
        xi=(d*d+R*R-r*r)/(2*d);yi=np.sqrt(R*R-xi*xi)
        beta=.3*np.arctan2(yi,xi-d)+.7*np.arccos((R-r)/d)
        n=np.array([np.cos(beta),np.sin(beta)]);t=np.array([-n[1],n[0]])
        W=np.array([d,0.])+r*n;h=d*n[0]+r;P=h*n-np.sqrt((R-h)*(R+h))*t
        bridge=np.array([P,W,W*[1,-1],P*[1,-1]])
        wire=SimpleNamespace(diameter=2*r,pitchLength=.0508,handedness=1,center=lambda p,z:np.array([d,0.]),bridge=lambda p,z:bridge)
        return SimpleNamespace(radius=R,center=(0.,0.),wire=wire if wrapped else None)

def legacyBareSection(nr,nt):
    """Reproduce the 002 original linear-prism transverse geometry, elevated to T6 field order with straight sides."""
    R=np.linspace(.00381,.008,nr+1);a=np.arange(nt)*2*np.pi/nt
    p=(R[:,None,None]*np.stack((np.cos(a),np.sin(a)),axis=1)[None]).reshape(-1,2)
    idx=lambda i,j:i*nt+j%nt
    t=np.array([(idx(i,j),idx(i+1,j),idx(i+1,j+1)) for i in range(nr) for j in range(nt)]+[(idx(i,j),idx(i+1,j+1),idx(i,j+1)) for i in range(nr) for j in range(nt)])
    e=np.array([(idx(0,j),idx(0,j+1)) for j in range(nt)]+[(idx(nr,j+1),idx(nr,j)) for j in range(nt)])
    p,t,emap=p2nodes(p,t);edges=np.column_stack((e,[emap[tuple(sorted(v))] for v in e]))
    return dict(points=p,quads=np.empty((0,8),int),tri=t,edges=edges,tags=np.repeat(["pin","duct"],nt))

def mesh(name,wrapped,n,bias,layers=3,core=3):
    sec=buildCircularSection(pin(wrapped),.00561 if wrapped else .008,CircularOffsetPolicy(sectors=n,wireBias=bias,layers=layers,coreRows=core))
    saveMesh(name,sec);return sec

def saveMesh(name,sec):
    p=sec["points"];q=sec["quads"];t=sec["tri"];qa=auditQ8(p,q) if len(q) else {"scaled":np.array([]),"mean":np.array([])};ta=auditT6(p,t)
    mins=np.r_[qa["scaled"],ta["scaled"]];mean=np.r_[qa["mean"],ta["mean"]];bound=np.r_[certifyQ8(p,q) if len(q) else [],certifyT6(p,t)]
    if bound.min()<=0:raise ValueError(f"{name}: nonpositive Jacobian {bound.min()}")
    np.savez_compressed(OUT/(name+"_mesh.npz"),**sec,qScaled=qa["scaled"],tScaled=ta["scaled"],qMean=qa["mean"],tMean=ta["mean"])
    print(name,"nodes",len(p),"quads",len(q),"tris",len(t),"min SJ",mins.min(),"bound",bound.min(),flush=True)

def run(name,sec,wrapped,case="laminar",initial=None):
    row,field=solveQuadraticHelical(sec,.0508 if wrapped else np.inf,.0508 if wrapped else .0254,.8 if wrapped else .05,50000 if wrapped else 5000,case=case,initial=initial)
    (OUT/(name+".json")).write_text(json.dumps(row,indent=2));np.savez_compressed(OUT/(name+"_fields.npz"),**field)
    print(name,row,flush=True);return field

def main():
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument("--mode",choices=["mesh","annulus","wrap","legacy","sst","continuation","closures","graph"],default="mesh");args=ap.parse_args()
    if args.mode in ("mesh","annulus"):
        for nr,nt in [(2,16),(3,24),(4,28)]:
            name=f"bare_legacy_{nr}x{nt}";sec=legacyBareSection(nr,nt);saveMesh(name,sec)
            if args.mode=="annulus":run(name,sec,False)
        for n in (24,40,64):
            name=f"bare_{n}";sec=mesh(name,False,n,0,3,3 if n<64 else 5)
            if args.mode=="annulus":run(name,sec,False)
    if args.mode in ("mesh","wrap","sst"):
        prev=None
        for n,bias in [(40,0),(40,2),(64,2)]:
            name=f"wire_{n}_bias{bias}";sec=mesh(name,True,n,bias,3,3)
            if args.mode=="wrap":prev=run(name,sec,True,initial=None)
            if args.mode=="sst" and n==40 and bias==2:run(name+"_sst",sec,True,case="k_omega_sst")
    if args.mode in ("mesh","legacy"):
        source=HERE/"referenceSection.json"
        if not source.exists():source=HERE.parent/"004_heated_wrapped_pin"/"referenceSection.json"
        d=json.loads(source.read_text());sec=HelicalSection(d["points"],d["cells"],d["edges"],d["tags"])
        for i in range(2):
            name=f"legacy_{i}";m=legacySection(sec);saveMesh(name,m)
            if args.mode=="legacy":run(name,m,True)
            sec=sec.refine()
    if args.mode=="continuation":
        for name in ["wire_40_bias2","wire_64_bias2","legacy_1"]:
            sec=dict(np.load(OUT/(name+"_mesh.npz")));ini=None
            for nu in [4e-6,2e-6,1e-6]:
                row,fields=solveQuadraticHelical(sec,.0508,.0508,.8,50000,nu=nu,maxIter=65,initial=ini,robust=True)
                key=name+f"_nu{nu:.0e}"
                saveResult(key,row,fields)
                if not row["converged"]:break
                ini=fields
    if args.mode=="closures":
        name="wire_64_bias2";sec=dict(np.load(OUT/(name+"_mesh.npz")));ini=dict(np.load(OUT/(name+"_nu1e-06_fields.npz")))
        for case in ["prescribed_sst","k_omega_sst"]:
            row,fields=solveQuadraticHelical(sec,.0508,.0508,.8,50000,case=case,initial=ini,robust=True,maxIter=75)
            saveResult(name+"_"+case,row,fields)
    if args.mode=="graph":
        for name in ["legacy_1","wire_40_bias2","wire_64_bias2"]:
            key=name+"_nu1e-06";sec=dict(np.load(OUT/(name+"_mesh.npz")));fields=dict(np.load(OUT/(key+"_fields.npz")))
            row,fields=graphThermalLaminar(sec,fields["velocity"],.0508,.0508,.8,50000)
            saveResult(key+"_graph",row,fields)

def saveResult(name,row,fields):
    (OUT/(name+".json")).write_text(json.dumps(row,indent=2))
    np.savez_compressed(OUT/(name+"_fields.npz"),**fields)
    print(name,row,flush=True)

if __name__=="__main__":main()
