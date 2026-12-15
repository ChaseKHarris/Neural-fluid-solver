"""Original 004 developing geometry and BCs; cold-start or archived-field thermal replay."""
import argparse,json,hashlib
from pathlib import Path
from time import perf_counter
from dataclasses import replace
from types import SimpleNamespace
import numpy as np
from local_bootstrap import activate
activate()
from fixture import pin
from numericalResearch.meshing.topology import CellTopology
from numericalResearch.meshing.circularOffset import buildCircularSection,CircularOffsetPolicy
from numericalResearch.meshing.quadraticSweep import QuadraticSweepMesh
from numericalResearch.solvers.incompressible import FlowSettings,IncompressibleSolver
from numericalResearch.solvers.flowBoundary import Boundary
from numericalResearch.solvers.blockSchur import SchurSettings
from numericalResearch.solvers.sparseSystems import ReuseSettings,ReusedLinearSystems
from numericalResearch.solvers.thermalGraph import conservativeTemperature
from numericalResearch.solvers.conservation import ConservationSettings
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.materials import Water
from numericalResearch.execution import ExecutionSettings
H=Path(__file__).resolve().parent;O=H/'results';O.mkdir(exist_ok=True)
R=.00561;L=.0508;Tin=293.15
class LegacyMesh:
    cellType='prism';metrics={'method':'archived_linear_prism'}
    def __init__(self):
        a=np.load(H/'oldLaminar.npz');self.points=a['points'];self.cells=a['cells'];self.nodeCount=len(self.points);self.cellCount=len(self.cells);self.nSection=159
        self._top=CellTopology.fromCells(self.cells,'prism',self.nodeCount);d=json.loads((H/'referenceSection.json').read_text());wall={tuple(sorted(e)):t for e,t in zip(d['edges'],d['tags'])}
        self._surfaces={}
        for i in self._top.boundaryIds:
            f=self._top.faces[i];z=self.points[f,2]
            if np.allclose(z,0,atol=1e-12):tag='inlet'
            elif np.allclose(z,L,atol=1e-12):tag='outlet'
            else:tag=wall[tuple(sorted(set(f%self.nSection)))]
            self._surfaces.setdefault(tag,[]).append(f)
        self._surfaces={k:np.array(v) for k,v in self._surfaces.items()}
    def nodeCoordinates(self,i):return self.points[i]
    def faceTopology(self):return self._top
    def surface(self,name):
        f=self._surfaces[name];return SimpleNamespace(facets=f,nodeIds=np.unique(f))
    def fingerprint(self):return hashlib.sha256(self.points.tobytes()+self.cells.tobytes()).hexdigest()
def raw(x):
    from numericalResearch.geometry.secondary import bridgeField
    p=pin(True);a=2*np.pi*x[:,2]/L;c=np.cos(a);s=np.sin(a);y=np.column_stack((c*x[:,0]+s*x[:,1],-s*x[:,0]+c*x[:,1]))
    d=np.minimum(R-np.linalg.norm(y,axis=1),np.linalg.norm(y,axis=1)-p.radius)
    d=np.minimum(d,np.linalg.norm(y-p.wire.center(p,0),axis=1)-p.wire.diameter/2)
    d=np.minimum(d,bridgeField(y,p.wire.bridge(p,0)))
    return np.clip(d/.00020,0,1)*(1+.5*x[:,0]/R)
def setup(mesh,flux,method,pressure,scheme='supg',maxit=100,assembly='numpy',velocityDrop=.01,velocityFill=4.):
    progress=SolverProgress(console=False);scale=1.
    def inlet(x,t):
        v=raw(x)*scale;return np.column_stack((v*0,v*0,v))
    settings=FlowSettings(tolerance=2e-3,maxIterations=maxit,relaxation=.55,stabilization=.5,linearTolerance=1e-8,skewConvection=True,gradDiv=.15,pseudoIterations=min(16,maxit-1),pseudoTimeStep=.001,pseudoGrowth=1.5,adaptiveRelaxation=True,thermalScheme=scheme)
    red=ReusedLinearSystems(ReuseSettings(method=method,relativeTolerance=1e-8,maxCycles=6,restart=100,schur=SchurSettings(pressureMethod=pressure,velocityDropTolerance=velocityDrop,velocityFillFactor=velocityFill),warmStart=True,allowDirectFallback=False),velocityUnknowns=3*mesh.nodeCount)
    solver=IncompressibleSolver(mesh,{'inlet':Boundary.inlet(inlet,temperature=Tin),'outlet':Boundary.outlet(),'pin':Boundary.noSlip(heatFlux=flux),'wire':Boundary.noSlip(heatFlux=0.),'duct':Boundary.noSlip(heatFlux=0.)},Water(),settings=settings,progress=progress,linearReducer=red,execution=ExecutionSettings(assembly))
    u=inlet(mesh.points,0.);u[solver.bc.wallNodes]=0.;area=sum(np.linalg.norm(A) for _,_,_,A in solver.bc.patches[0][2]);scale=.8*area/(-sum((N@u[ids])@A for ids,N,_,A in solver.bc.patches[0][2]))
    return solver,red,progress,inlet
def stats(s,u,p,T,flux):
    def face(name):
        f=s.fe;rules=(r for i in f.topology.faceIds(f.mesh.surface(name).facets,True) for r in f.faceRule(i));a=v=h=pp=0.
        for ids,N,_,A in rules:
            da=np.linalg.norm(A);vv=float((N@u[ids])@A);a+=da;v+=vv;h+=vv*(N@(T[ids]-Tin));pp+=da*(N@p[ids])
        return a,v,h,pp/a
    ai,vi,hi,pi=face('inlet');ao,vo,ho,po=face('outlet');ap,_,_,_=face('pin')
    wall=s.fe.mesh.surface('pin').nodeIds
    return dict(nodes=s.fe.n,cells=len(s.fe.cells),pressureDropPa=pi-po,massImbalancePct=100*abs(vi+vo)/abs(vi),bulkRiseK=ho/vo-hi/vi,maxPinK=float(T[wall].max()),minPinK=float(T[wall].min()),meanPinK=float(T[wall].mean()),heatW=ap*flux,advectiveHeatW=(hi+ho)*4180000,meanSpeed=-vi/ai)
def solveFixed(s,u,scheme):
    f=s.fe;i,v=s.bc.fixed('temperature',0);_,q=s.bc.loads(0,1000,4180);diff=np.full(f.W.shape,.6/4180000);z=np.zeros_like(diff);T0=np.full(f.n,Tin)
    if scheme=='graph':return conservativeTemperature(s,u,diff,0.,T0,q,i,v)
    return s._scalar(f.at(u),diff,0.,T0,z,z,i,v,q)
def replay():
    m=LegacyMesh();a=np.load(H/'oldLaminar.npz');rows=[]
    for flux in (50000.,5000.):
        for method in ('lu','schur-bicgstab'):
            for scheme in ('graph','supg'):
                name=f'replay_{int(flux)}_{method}_{scheme}'
                try:
                    s,red,progress,_=setup(m,flux,method,'ilu');t=perf_counter();T=solveFixed(s,a['velocity'],scheme);row=stats(s,a['velocity'],a['staticPressure'],T,flux);row.update(name=name,flux=flux,method=method,scheme=scheme,thermalSeconds=perf_counter()-t,diagnostics=s.thermalDiagnostics,linear=red.statistics)
                    np.savez_compressed(O/(name+'.npz'),temperature=T)
                except Exception as e:row=dict(name=name,error=str(e))
                rows.append(row);print(row,flush=True);(O/'replay.json').write_text(json.dumps(rows,indent=2))
def full(args):
    name=f'{args.mesh}_{args.method}_{args.pressure}_{args.scheme}'+args.tag
    if args.mesh=='legacy':mesh=LegacyMesh()
    else:
        c=buildCircularSection(pin(True),R,CircularOffsetPolicy(sectors=args.sectors,layers=3,first=60e-6,wireBias=2.,wireFirstFactor=.7,coreRows=2))
        mesh=QuadraticSweepMesh(c,np.linspace(0,L,args.axial+1))
        np.savez_compressed(O/(name+'_mesh.npz'),**c,volumePoints=mesh.points,hex24=mesh.hex24,wedge18=mesh.wedge18,fieldZ=mesh.fieldZ)
    s,red,progress,inlet=setup(mesh,5000.,args.method,args.pressure,maxit=args.maxit,assembly=args.assembly,velocityDrop=args.velocity_drop,velocityFill=args.velocity_fill);progress.console=True;progress.every=5
    if args.mesh!='legacy':np.savez_compressed(O/(name+'_quality.npz'),scaled=s.fe.scaledJacobian)
    t=perf_counter()
    initial=s.initial(velocity=inlet,temperature=Tin)
    # Archive-based warm-start is optional and identical in principle for each discretization.
    if args.warm:
        from scipy.interpolate import LinearNDInterpolator,NearestNDInterpolator
        a=np.load(H/'oldLaminar.npz');oldp=a['points'];n=159;z=oldp[::n,2]
        def unrotate(x,ang):return np.column_stack((np.cos(ang)*x[:,0]+np.sin(ang)*x[:,1],-np.sin(ang)*x[:,0]+np.cos(ang)*x[:,1]))
        xy=unrotate(mesh.points,2*np.pi*mesh.points[:,2]/L);values=np.column_stack((unrotate(a['velocity'],2*np.pi*oldp[:,2]/L),a['velocity'][:,2],a['staticPressure'])).reshape(len(z),n,4);base=oldp[:n,:2]
        out=np.zeros((len(xy),4))
        for zz in np.unique(mesh.points[:,2]):
            ids=np.flatnonzero(mesh.points[:,2]==zz);j=np.clip(np.searchsorted(z,zz)-1,0,len(z)-2);f=(zz-z[j])/(z[j+1]-z[j]);v=(1-f)*values[j]+f*values[j+1]
            w=LinearNDInterpolator(base,v)(xy[ids]);bad=~np.isfinite(w).all(axis=1);w[bad]=NearestNDInterpolator(base,v)(xy[ids][bad]);out[ids]=w
        ang=2*np.pi*mesh.points[:,2]/L;out[:,:2]=unrotate(out,-ang);initial=replace(initial,velocity=out[:,:3],pressure=out[:,3]);i,v=s.bc.fixed('velocity',0);initial.velocity[i]=v
    print(name,'mesh',mesh.nodeCount,mesh.cellCount,'start',flush=True)
    row=dict(method=args.method,pressure=args.pressure,warm=args.warm,thermalScheme=args.scheme,velocityDrop=args.velocity_drop,velocityFill=args.velocity_fill,assembly=args.assembly,nodes=mesh.nodeCount,cells=mesh.cellCount)
    try:
        from numericalResearch.solvers.flowIteration import FlowIteration
        progress.begin(0,0)
        iteration=FlowIteration(s,initial,None,None)
        fields,it,converged,update,_=iteration.solve(np.zeros((mesh.nodeCount,3)),0.)
        u,p=fields["velocity"],fields["pressure"];hydraulic=perf_counter()-t
        row.update(converged=converged,iterations=it,update=update,hydraulicSeconds=hydraulic)
        np.savez_compressed(O/(name+'_hydraulic.npz'),velocity=u,pressure=p,points=mesh.points)
        if converged:
            try:
                tt=perf_counter();T=solveFixed(s,u,args.scheme);row.update(stats(s,u,p,T,5000.));row["thermalSeconds"]=perf_counter()-tt;row["thermalAccepted"]=bool(T.min()>=Tin-1e-6 and abs(row["massImbalancePct"])<.001)
                np.savez_compressed(O/(name+'_fields.npz'),velocity=u,pressure=p,temperature=T,points=mesh.points)
            except Exception as e:row["thermalError"]=str(e)
        else:row["thermalError"]="Skipped: hydraulic nonlinear convergence not achieved"
    except Exception as e:row["error"]=str(e)
    row.update(seconds=perf_counter()-t,linear=red.statistics);(O/(name+'.json')).write_text(json.dumps(row,indent=2));progress.save(O/(name+'_progress.csv'))
    print(row,flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--mesh',choices=['legacy','quadratic','replay'],default='replay');p.add_argument('--method',default='schur-bicgstab');p.add_argument('--pressure',default='amg');p.add_argument('--sectors',type=int,default=32);p.add_argument('--axial',type=int,default=4);p.add_argument('--maxit',type=int,default=100);p.add_argument('--velocity-drop',type=float,default=.01);p.add_argument('--velocity-fill',type=float,default=4.);p.add_argument('--assembly',choices=['numpy','csr','numba'],default='numpy');p.add_argument('--tag',default='');p.add_argument('--scheme',choices=['graph','supg'],default='graph');p.add_argument('--warm',action='store_true');a=p.parse_args()
    replay() if a.mesh=='replay' else full(a)
