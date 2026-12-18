"""Matched 004 steady mesh verification. No performance comparisons before gates pass."""
import argparse, hashlib, json, sys, time, os
from pathlib import Path
from dataclasses import replace
from types import SimpleNamespace
import numpy as np
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator
H=Path(__file__).resolve().parent; O=H/'results';O.mkdir(exist_ok=True)
OLD=H.parent/'steadyQuadratic3D'
sys.path.insert(0,str(OLD))
from local_bootstrap import activate
activate()
from fixture import pin
from numericalResearch.meshing.topology import CellTopology
from numericalResearch.meshing.circularOffset import buildCircularSection,CircularOffsetPolicy
from numericalResearch.meshing.quadraticSweep import QuadraticSweepMesh
from numericalResearch.meshing.quality import prismQuality
from numericalResearch.solvers.incompressible import FlowSettings,IncompressibleSolver
from numericalResearch.solvers.flowBoundary import Boundary
from numericalResearch.solvers.flowIteration import FlowIteration
from numericalResearch.solvers.blockSchur import SchurSettings
from numericalResearch.solvers.sparseSystems import ReuseSettings,ReusedLinearSystems
from numericalResearch.solvers.conservation import ConservationSettings
from numericalResearch.solvers.thermalGraph import conservativeTemperature
from numericalResearch.solvers.thermalAFC import correctedTemperature
from numericalResearch.solvers.conservativeSUPG import conservativeSUPGTemperature
from numericalResearch.solvers.limitedSUPG import limitedSUPGTemperature
from numericalResearch.solvers.projectedSUPG import projectedSUPGTemperature
from numericalResearch.meshing.linearWallSection import linearWallSection
from numericalResearch.meshing.axialGrading import gradedStations, partitionAxialFacets
from numericalResearch.solvers.flowElements import constrainedSolve
from numericalResearch.solvers.nonlinear import AndersonSettings
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.materials import Water
from numericalResearch.execution import ExecutionSettings
CONFIG=json.loads(Path(os.environ.get('NR_004_CASE',H/'case.json')).read_text())
G=CONFIG['geometry']; B=CONFIG['boundary']; M=CONFIG['material']; L=G['length_m']; R=G['ductRadius_m']; Tin=B['inletTemperature_K']; Q=B['pinHeatFlux_W_m2']
PITCH=G['pitch_m']; HEATED_START=B.get('pinHeatingStart_m',0.)
if not 0 <= HEATED_START < L:raise ValueError('Invalid heated start')
CASE=hashlib.sha256(json.dumps(CONFIG,sort_keys=True).encode()).hexdigest()
def raw(x):
    from numericalResearch.geometry.secondary import bridgeField
    P=pin(True);assert np.isclose(2*P.radius,G['pinDiameter_m']) and np.isclose(P.wire.diameter,G['wireDiameter_m']) and np.isclose(P.wire.pitchLength,G['pitch_m'])
    y=rotate(x[:,:2],-2*np.pi*x[:,2]/PITCH)
    d=np.minimum(R-np.linalg.norm(y,axis=1),np.linalg.norm(y,axis=1)-P.radius)
    d=np.minimum(d,np.linalg.norm(y-P.wire.center(P,0),axis=1)-P.wire.diameter/2)
    d=np.minimum(d,bridgeField(y,P.wire.bridge(P,0)))
    return np.clip(d/.00020,0,1)*(1+.5*x[:,0]/R)
def write(path, data):
    temporary = path.with_name(path.name+'.tmp')
    temporary.write_text(json.dumps(data,indent=2,default=lambda x:x.item() if hasattr(x,'item') else str(x),allow_nan=False))
    os.replace(temporary, path)
def rotate(x, ang):
    c,s=np.cos(ang),np.sin(ang)
    return np.column_stack((c*x[:,0]-s*x[:,1],s*x[:,0]+c*x[:,1]))
def legacy_section(level):
    d=json.loads((OLD/'referenceSection.json').read_text())
    s=dict(points=np.array(d['points']),tri=np.array(d['cells']),edges=np.array(d['edges']),tags=np.array(d['tags']),pitch=PITCH)
    # Nested red refinement of original six-node-prism reference section.
    # Boundary midpoints follow original circles / tangent bridge rather than
    # perpetuating the polygon's chord error. Interior midpoint subdivision
    # retains the original triangulation family, not the new radial-first mesh.
    P=pin(True);center=P.wire.center(P,0);rw=P.wire.diameter/2
    for _ in range(level):
        pts=list(s['points']);edges=s['edges'];tags=s['tags'];bd={tuple(sorted(e)):tag for e,tag in zip(edges,tags)};mid={}
        def node(a,b):
            key=tuple(sorted((a,b)))
            if key not in mid:
                x=(pts[a]+pts[b])/2;tag=bd.get(key)
                if tag in ('pin','duct'):
                    x*= (P.radius if tag=='pin' else R)/np.linalg.norm(x)
                elif tag=='wire' and all(abs(np.linalg.norm(pts[j]-center)-rw)<1e-9 for j in key):
                    x=center+rw*(x-center)/np.linalg.norm(x-center)
                mid[key]=len(pts);pts.append(x)
            return mid[key]
        t=[]
        for a,b,c in s['tri']:
            d,e,f=node(a,b),node(b,c),node(c,a)
            t.extend(((a,d,f),(d,b,e),(f,e,c),(d,e,f)))
        new=[];lab=[]
        for (a,b),tag in zip(edges,tags):
            d=node(a,b);new.extend(((a,d),(d,b)));lab.extend((tag,tag))
        s=dict(points=np.array(pts),tri=np.array(t),edges=np.array(new),tags=np.array(lab),pitch=PITCH)
    return s
class PrismSweep:
    cellType='prism'
    def __init__(self,s,intervals,stations=None):
        self.section=s; self.nSection=n=len(s['points']);self.fieldZ=np.linspace(0,L,intervals+1) if stations is None else np.asarray(stations);intervals=len(self.fieldZ)-1
        self.points=np.vstack([np.column_stack((rotate(s['points'],2*np.pi*z/PITCH),np.full(n,z))) for z in self.fieldZ])
        t=s['tri'];self.cells=np.vstack([np.column_stack((t+j*n,t+(j+1)*n)) for j in range(intervals)])
        self.nodeCount=len(self.points);self.cellCount=len(self.cells);self.metrics={'method':'legacy_refined_prism','sectionNodeCount':n,'axialStations':len(self.fieldZ)}
        self._top=CellTopology.fromCells(self.cells,'prism',self.nodeCount)
        wall={tuple(sorted(e)):str(tag) for e,tag in zip(s['edges'],s['tags'])};patch={}
        for fi in self._top.boundaryIds:
            f=self._top.faces[fi];z=self.points[f,2]
            if np.allclose(z,0,atol=1e-12):tag='inlet'
            elif np.allclose(z,L,atol=1e-12):tag='outlet'
            else:tag=wall[tuple(sorted(set(f%n)))]
            patch.setdefault(tag,[]).append(f)
        self._surfaces={k:np.asarray(x) for k,x in patch.items()}
    def surface(self,name):
        f=self._surfaces[name];return SimpleNamespace(facets=f,nodeIds=np.unique(f))
    def faceTopology(self):return self._top
    def nodeCoordinates(self,i):return self.points[i]
    def fingerprint(self):return hashlib.sha256(self.points.tobytes()+self.cells.tobytes()).hexdigest()
def quadratic_section(level):
    # 285 um total inflation thickness retained while adjusting the layer count,
    # first offset and circumferential/core density separately from axial sweep.
    n,l,g,core,bias=[(32,3,1.35,2,2),(64,4,1.35,3,3),(128,5,1.35,4,6),(192,6,1.35,5,6)][level]
    first=.000285/sum(g**j for j in range(l))
    return buildCircularSection(pin(True),R,CircularOffsetPolicy(sectors=n,layers=l,first=first,growth=g,coreRows=core,wireBias=bias,wireFirstFactor=.5))
def wall_section(level, radial_layers=None):
    # Refine wall-normal layers and circumferential resolution together;
    # independently sweep at the requested axial nodal angular spacing.
    n,l,g,core,bias=[(48,5,1.5,2,3),(72,7,1.4,3,4),(108,9,1.35,4,5),(144,11,1.3,5,6)][level]
    if radial_layers is not None:
        l = radial_layers
    first=.000285/sum(g**j for j in range(l))
    return buildCircularSection(pin(True),R,CircularOffsetPolicy(sectors=n,layers=l,first=first,growth=g,coreRows=core,wireBias=bias,wireFirstFactor=.5,coarsenCore=True))

def build(family,level,intervals,policy='original', *, radial_layers=None, inlet_refinements=0):
    if intervals<18 or intervals%2:raise ValueError('Maximum 20 deg between field planes; even interval count required')
    if radial_layers is not None and (family, level, policy) != ('quadratic', 0, 'wall_inlet_graded'):
        raise ValueError('Radial refinement requires quadratic level 0 and wall_inlet_graded')
    if inlet_refinements and (family != 'quadratic' or policy != 'wall_inlet_graded'):
        raise ValueError('Localized inlet refinement requires the graded quadratic mesh')
    if policy in ('wall_graded','wall_inlet_graded'):
        s=wall_section(level, radial_layers)
        if family=='legacy':s=linearWallSection(s)
    elif policy=='original':s=legacy_section(level) if family=='legacy' else quadratic_section(level)
    else:raise ValueError('Unknown mesh policy')
    order=1 if family=='legacy' else 2
    n=round(L/PITCH*intervals/order)
    if policy=='wall_inlet_graded':
        stations=gradedStations(L,PITCH,intervals,order,(HEATED_START,) if HEATED_START else (), inletRefinements=inlet_refinements)
    else:
        stations=np.linspace(0,L,n+1)
    mesh=PrismSweep(s,n,stations) if family=='legacy' else QuadraticSweepMesh(s,stations)
    if HEATED_START:
        entrance,heated=partitionAxialFacets(mesh.points,mesh.surface('pin').facets,HEATED_START)
        mesh._surfaces['pin']=heated
        mesh._surfaces['pinEntrance']=entrance
    return mesh
def setup(mesh,args):
    scale=1.
    def inlet(x,t):
        v=scale*raw(x);return np.column_stack((v*0,v*0,v))
    # Same physics, discretization policy, thresholds, and initializer in both
    # families. Iterative or direct linear solve must pass the same residual gate.
    settings=FlowSettings(tolerance=args.nonlinear_tol,maxIterations=args.maxit,relaxation=getattr(args,'picard_relaxation',.55),stabilization=.5,linearTolerance=1e-9,skewConvection=True,gradDiv=.15,pseudoIterations=args.pseudo,pseudoTimeStep=getattr(args,"pseudo_dt",.001),pseudoGrowth=getattr(args,"pseudo_growth",1.5),adaptiveRelaxation=True,anderson=AndersonSettings(enabled=getattr(args,"anderson",False),depth=getattr(args,"anderson_depth",4),safeguardGrowth=getattr(args,"anderson_growth_limit",1.2)),thermalScheme='supg',quadraticMixedPressure=getattr(args,'mixed_pressure',False),conservation=ConservationSettings(massImbalanceTolerance=5e-7))
    reducer=ReusedLinearSystems(ReuseSettings(method=args.method,relativeTolerance=1e-9,absoluteTolerance=0.,symbolicPreconditioner=getattr(args,"symbolic_preconditioner",False),equilibrationPasses=getattr(args,"equilibration",0),schwarzBlockPlanes=getattr(args,"schwarz_block_planes",6),schwarzOverlap=getattr(args,"schwarz_overlap",2),schwarzLocalDrop=getattr(args,"schwarz_local_drop",0.),schwarzLocalFill=getattr(args,"schwarz_local_fill",8.),schwarzGeometric=getattr(args,"schwarz_geometric",False),console=getattr(args,"linear_console",False),maxCycles=args.cycles,restart=args.restart,schur=SchurSettings(pressureMethod=args.pressure,schurVelocityBlockSize=getattr(args,"schur_block",1),velocityDropTolerance=getattr(args,"velocity_drop",.001),velocityFillFactor=getattr(args,"velocity_fill",8.),pressureDropTolerance=getattr(args,"pressure_drop",.001),pressureFillFactor=getattr(args,"pressure_fill",8.)),reuse=not args.no_reuse and args.method != 'pardiso-symbolic',warmStart=not getattr(args,'cold_linear_start',False),allowDirectFallback=args.direct_fallback,dropTolerance=.0001,fillFactor=12.),velocityUnknowns=3*mesh.nodeCount,dofPlanes=np.tile(np.searchsorted(mesh.fieldZ,mesh.points[:,2]),4))
    prog=SolverProgress(console=False)
    boundaries={'inlet':Boundary.inlet(inlet,temperature=Tin),'outlet':Boundary.outlet(),'pin':Boundary.noSlip(heatFlux=Q),'wire':Boundary.noSlip(heatFlux=0.),'duct':Boundary.noSlip(heatFlux=0.)}
    if HEATED_START:boundaries['pinEntrance']=Boundary.noSlip(heatFlux=0.)
    solver=IncompressibleSolver(mesh,boundaries,Water(density=M['density_kg_m3'],viscosity=M['viscosity_Pa_s'],conductivity=M['conductivity_W_mK'],specificHeat=M['cp_J_kgK']),settings=settings,progress=prog,linearReducer=reducer,execution=ExecutionSettings(args.assembly),helicalTemplates=getattr(args,"helical_templates",False))
    if settings.quadraticMixedPressure and hasattr(solver.fe,'pressureProlongation'):
        solver.fe.pressureProlongation()
        planes=np.searchsorted(mesh.fieldZ,mesh.points[:,2])
        reducer.dofPlanes=np.r_[np.tile(planes,3),planes[solver.fe.pressureCornerIds]]
    if getattr(args,"schwarz_geometric",False) or args.method=="geometric-lu":
        xy=rotate(mesh.points[:,:2],-2*np.pi*mesh.points[:,2]/PITCH)
        coords=np.column_stack((mesh.points[:,2],np.arctan2(xy[:,1],xy[:,0]),np.linalg.norm(xy,axis=1)))
        pressureCoordinates=coords[solver.fe.pressureCornerIds] if settings.quadraticMixedPressure and hasattr(solver.fe,"pressureProlongation") else coords
        reducer.dofCoordinates=np.vstack([coords]*3+[pressureCoordinates])
    u=inlet(mesh.points,0.);u[solver.bc.wallNodes]=0.
    rules=solver.bc.patches[0][2];area=sum(np.linalg.norm(A) for _,_,_,A in rules)
    scale=B['meanInletVelocity_m_s']*area/(-sum((N@u[i])@A for i,N,_,A in rules))
    return solver,reducer,prog,inlet,dict(inletArea_m2=area,inletScale=scale)
def initial(s,inlet,args):
    m=s.fe.mesh;state=s.initial(velocity=inlet,temperature=Tin)
    if not args.warm:return state
    a=np.load(args.from_state or OLD/'oldLaminar.npz');p=a['points']
    if p.shape==m.points.shape and np.allclose(p,m.points,rtol=0.,atol=1e-15):
        u=a['velocity'].copy();pressure=(a['pressure'] if 'pressure' in a else a['staticPressure']).copy()
        i,b=s.bc.fixed('velocity',0);u[i]=b
        return replace(state,velocity=u,pressure=pressure)
    n=int(np.count_nonzero(p[:,2]==0));z=p[::n,2];base=p[:n,:2]
    if n == m.nSection and np.allclose(base, m.section['points'], rtol=0., atol=1e-15) and (
            z[0] == m.fieldZ[0] and z[-1] == m.fieldZ[-1] and len(z) % 2 == 1
            and getattr(args, 'family', 'quadratic') == 'quadratic'):
        from numericalResearch.meshing.circularOffset import sweepSection
        if np.allclose(sweepSection(m.section,z).reshape(-1,3),p,atol=1e-15,rtol=0.):
            v=a['velocity'].copy()
            v[:,:2]=rotate(v[:,:2],-2*np.pi*p[:,2]/PITCH)
            packed=np.column_stack((v, a['pressure'] if 'pressure' in a else a['staticPressure'])).reshape(len(z),n,4)
            zz=m.fieldZ
            j=np.clip(np.searchsorted(z[::2],zz,side='right')-1,0,(len(z)-3)//2)*2
            f=(zz-z[j])/(z[j+2]-z[j])
            out=(((1-f)*(1-2*f))[:,None,None]*packed[j]+(4*f*(1-f))[:,None,None]*packed[j+1]+
                 (f*(2*f-1))[:,None,None]*packed[j+2]).reshape(-1,4)
            out[:,:2]=rotate(out[:,:2],2*np.pi*m.points[:,2]/PITCH)
            i,b=s.bc.fixed('velocity',0);out[i,:3]=b
            return replace(state,velocity=out[:,:3],pressure=out[:,3])
    if (getattr(args, 'radial_layers', None) is not None and len(z) >= 3 and len(z)%2==1
            and z[0]==m.fieldZ[0] and z[-1]==m.fieldZ[-1]):
        from numericalResearch.meshing.circularOffset import sweepSection
        from radial004 import transfer_initializer
        for layers in (5,7,8,9,10,11,12,13):
            source = wall_section(0,layers)
            if len(source['points'])!=n:
                continue
            if not np.allclose(sweepSection(source,z).reshape(-1,3),p,atol=1e-15,rtol=0.):
                continue
            pressure=a['pressure'] if 'pressure' in a else a['staticPressure']
            if np.array_equal(z,m.fieldZ):
                packed=np.column_stack((a['velocity'],pressure)).reshape(len(z),n,4)
                out=transfer_initializer(source,m.section,packed).reshape(-1,4)
            else:
                v=a['velocity'].copy()
                v[:,:2]=rotate(v[:,:2],-2*np.pi*p[:,2]/PITCH)
                packed=np.column_stack((v,pressure)).reshape(len(z),n,4)
                packed=transfer_initializer(source,m.section,packed)
                zz=m.fieldZ
                j=np.clip(np.searchsorted(z[::2],zz,side='right')-1,0,(len(z)-3)//2)*2
                f=(zz-z[j])/(z[j+2]-z[j])
                out=(((1-f)*(1-2*f))[:,None,None]*packed[j]+(4*f*(1-f))[:,None,None]*packed[j+1]+
                     (f*(2*f-1))[:,None,None]*packed[j+2]).reshape(-1,4)
                out[:,:2]=rotate(out[:,:2],2*np.pi*m.points[:,2]/PITCH)
            i,b=s.bc.fixed('velocity',0);out[i,:3]=b
            return replace(state,velocity=out[:,:3],pressure=out[:,3])
    v=np.column_stack((rotate(a['velocity'][:,:2],-2*np.pi*p[:,2]/PITCH),a['velocity'][:,2],a['pressure'] if 'pressure' in a else a['staticPressure'])).reshape(len(z),n,4)
    out=np.zeros((m.nodeCount,4));xy=rotate(m.points[:,:2],-2*np.pi*m.points[:,2]/PITCH)
    for zz in m.fieldZ:
        ids=np.flatnonzero(m.points[:,2]==zz)
        # A shorter archive is only an initialization: reuse its phase
        # without extrapolating beyond the stored axial field.
        seedz=zz
        if HEATED_START and z[-1]<L-1e-12:
            seedz=np.mod(zz,PITCH) if zz<HEATED_START else zz-HEATED_START
        seedz=np.clip(seedz,z[0],z[-1]);j=np.clip(np.searchsorted(z,seedz)-1,0,len(z)-2);f=(seedz-z[j])/(z[j+1]-z[j])
        w=LinearNDInterpolator(base,(1-f)*v[j]+f*v[j+1])(xy[ids]);bad=~np.isfinite(w).all(axis=1)
        if bad.any():w[bad]=NearestNDInterpolator(base,(1-f)*v[j]+f*v[j+1])(xy[ids][bad])
        out[ids]=w
    out[:,:2]=rotate(out[:,:2],2*np.pi*m.points[:,2]/PITCH);i,b=s.bc.fixed('velocity',0);out[i,:3]=b
    return replace(state,velocity=out[:,:3],pressure=out[:,3])
def sample_wall(mesh,T):
    # Evaluate axial P1/P2 basis and actual section boundary shape functions.
    # Common physical coordinates: co-rotating pin angle and z/L; not nearest nodes.
    sec=mesh.section; p=sec['points'];edges=sec['edges'][sec['tags']=='pin'];zz=np.linspace(HEATED_START,L,145)
    P=pin(True);theta0=np.arctan2(P.wire.bridge(P,0)[0,1],P.wire.bridge(P,0)[0,0])
    theta=np.linspace(theta0+1e-7,2*np.pi-theta0-1e-7,721)
    field=T.reshape(len(mesh.fieldZ),mesh.nSection);qx=np.zeros((len(zz),mesh.nSection))
    quadratic=edges.shape[1]==3
    step=2 if quadratic else 1
    for k,z in enumerate(zz):
        j=int(np.clip(np.searchsorted(mesh.fieldZ[::step],z,side='right')-1,0,(len(mesh.fieldZ)-1)//step-1))
        i=j*step;r=(z-mesh.fieldZ[i])/(mesh.fieldZ[i+step]-mesh.fieldZ[i])
        qx[k]=((1-r)*field[i]+r*field[i+1]) if not quadratic else ((1-r)*(1-2*r)*field[i]+4*r*(1-r)*field[i+1]+r*(2*r-1)*field[i+2])
    out=np.full((len(zz),len(theta)),np.nan)
    for e in edges:
        r=np.linspace(0,1,129)
        N=np.column_stack((1-r,r)) if not quadratic else np.column_stack(((1-r)*(1-2*r),r*(2*r-1),4*r*(1-r)))
        xy=N@p[e];a=np.mod(np.arctan2(xy[:,1],xy[:,0]),2*np.pi);order=np.argsort(a);a=a[order];r=r[order]
        ids=np.flatnonzero((theta>=a[0]-1e-10)&(theta<=a[-1]+1e-10))
        t=np.interp(theta[ids],a,r)
        n=np.column_stack((1-t,t)) if not quadratic else np.column_stack(((1-t)*(1-2*t),t*(2*t-1),4*t*(1-t)))
        out[:,ids]=qx[:,e]@n.T
    if not np.isfinite(out).all():raise RuntimeError('Pin sampling does not cover the common analytic arc')
    return theta,zz,out

def axial_heat(s,T):
    """Physical Fourier heat flow through both end faces using FE gradients."""
    f=s.fe;m=f.mesh;k=M['conductivity_W_mK'];cond=0.
    from numericalResearch.solvers.quadraticFlowElements import cellRule,transverseRule
    from numericalResearch.solvers.flowElements import rule
    gt=np.array([[-1.,-1.],[1.,0.],[0.,1.]])
    for name,sign in [('inlet',-1),('outlet',1)]:
        for face in f.topology.faceIds(m.surface(name).facets,True):
            i=f.topology.owner[face]
            if m.cellType=='quadraticSweep':
                n=int(m.widths[i]);c=m.cells[i,:3*n].reshape(3,n);x=m.section['points'][c[0]%m.nSection][None];zz=m.points[c[[0,2],0],2][None]
                for r,s0,w in transverseRule(n):
                    _,grad,_,_,J=cellRule(x,zz,PITCH,r,s0,float(sign));da=np.cross(J[0,:,0],J[0,:,1])*w*sign
                    cond-=k*(T[c.ravel()]@grad[0])@da
            else:
                ids=m.cells[i];X=m.points[ids];a=0. if sign<0 else 1.
                for N,_,w in rule('triangle'):
                    d=np.column_stack((np.vstack(((1-a)*gt,a*gt)),np.r_[-N,N]));J=X.T@d
                    grad=d@np.linalg.inv(J);da=np.cross(J[:,0],J[:,1])*w*sign
                    cond-=k*(T[ids]@grad)@da
    return float(cond)
def pin_gradient(s,T, *, returnSamples=False):
    """Physical outward normal temperature gradient on the heated pin face."""
    f=s.fe;m=f.mesh;g=[];da=[];locz=[];theta=[]
    from numericalResearch.solvers.quadraticFlowElements import cellRule
    ab=np.array([[-1,-1],[1,-1],[1,1],[-1,1]])
    tr=np.array([[0,0],[1,0],[0,1]])
    gt=np.array([[-1.,-1.],[1.,0.],[0.,1.]])
    for face in f.topology.faceIds(m.surface('pin').facets,True):
        i=f.topology.owner[face]
        if m.cellType=='quadraticSweep':
            n=int(m.widths[i]);j=int(f.topology.local[face])-2;ref=ab if n==8 else tr;d=(ref[(j+1)%len(ref)]-ref[j])/2;c=m.cells[i,:3*n].reshape(3,n);x=m.section['points'][c[0]%m.nSection][None];zz=m.points[c[[0,2],0],2][None]
            a,w=np.polynomial.legendre.leggauss(3)
            for u,wu in zip(a,w):
                r,t=(ref[j]+ref[(j+1)%len(ref)])/2+d*u
                for v,wv in zip(a,w):
                    _,G0,_,xyz,J=cellRule(x,zz,PITCH,r,t,v);locz.append(xyz[0,2]);theta.append(np.mod(np.arctan2(xyz[0,1],xyz[0,0])-2*np.pi*xyz[0,2]/PITCH,2*np.pi));A=np.cross(J[0,:,:2]@d,J[0,:,2]);area=np.linalg.norm(A);g.append((T[c.ravel()]@G0[0])@A/area);da.append(area*wu*wv)
        else:
            ids=m.cells[i];X=m.points[ids];edge=np.unique(f.topology.faces[face]%m.nSection);loc=[j for j in range(3) if ids[j]%m.nSection in edge];j=next(j for j in range(3) if j in loc and (j+1)%3 in loc);k=(j+1)%3
            for u in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
                N=np.zeros(3);N[j]=1-u;N[k]=u
                for a in ((1-1/np.sqrt(3))/2,(1+1/np.sqrt(3))/2):
                    d=np.column_stack((np.vstack(((1-a)*gt,a*gt)),np.r_[-N,N]));xyz=np.r_[(1-a)*N,a*N]@X;locz.append(xyz[2]);theta.append(np.mod(np.arctan2(xyz[1],xyz[0])-2*np.pi*xyz[2]/PITCH,2*np.pi));J=X.T@d;G0=d@np.linalg.inv(J);A=np.cross(J[:,:2]@(tr[k]-tr[j]),J[:,2]);area=np.linalg.norm(A);g.append((T[ids]@G0)@A/area);da.append(area/4)
    g=np.asarray(g);da=np.asarray(da);target=Q/M['conductivity_W_mK'];mean=np.dot(g,da)/da.sum();rms=np.sqrt(np.dot(g*g,da)/da.sum())
    if returnSamples:return np.column_stack((locz,theta,g,da))
    return dict(pinGradientMean_K_m=float(mean),pinGradientRms_K_m=float(rms),pinGradientRelativeL2Error=float(np.sqrt(np.dot((g-target)**2,da)/da.sum())/target))

def sample_velocity(mesh,u):
    # Interpolation-based comparison on a common interior sample grid, in a
    # rotating coordinate system. Exclude near-wall interpolation ambiguity.
    from scipy.spatial import Delaunay
    p=mesh.section['points'];grid=np.linspace(-R,R,41);x,y=np.meshgrid(grid,grid)
    xy=np.column_stack((x.ravel(),y.ravel()));P=pin(True)
    from numericalResearch.geometry.secondary import bridgeField
    d=np.minimum(R-np.linalg.norm(xy,axis=1),np.linalg.norm(xy,axis=1)-P.radius)
    d=np.minimum(d,np.linalg.norm(xy-P.wire.center(P,0),axis=1)-P.wire.diameter/2)
    d=np.minimum(d,bridgeField(xy,P.wire.bridge(P,0)))
    xy=xy[d>.00015];tri=Delaunay(p);z=np.linspace(0,L,round(36*L/PITCH)+1)
    v=u.copy();v[:,:2]=rotate(v[:,:2],-2*np.pi*mesh.points[:,2]/PITCH);v=v.reshape(len(mesh.fieldZ),mesh.nSection,3)
    a=LinearNDInterpolator(tri,v.transpose(1,0,2))(xy).transpose(1,0,2)
    if not np.isfinite(a).all():raise ValueError('Velocity grid outside section')
    out=[];step=2 if mesh.cellType=='quadraticSweep' else 1
    for zz in z:
        j=int(np.clip(np.searchsorted(mesh.fieldZ[::step],zz,side='right')-1,0,(len(mesh.fieldZ)-1)//step-1))
        i=j*step;r=(zz-mesh.fieldZ[i])/(mesh.fieldZ[i+step]-mesh.fieldZ[i])
        out.append((1-r)*a[i]+r*a[i+1] if step==1 else (1-r)*(1-2*r)*a[i]+4*r*(1-r)*a[i+1]+r*(2*r-1)*a[i+2])
    return xy,z,np.asarray(out)

def metrics(s,u,p,T):
    f=s.fe
    def face(name):
        a=v=h=pp=tw=0.
        for i in f.topology.faceIds(f.mesh.surface(name).facets,True):
            for ids,N,_,A in f.faceRule(i):
                da=np.linalg.norm(A);vv=float((N@u[ids])@A);temp=N@(T[ids]-Tin);a+=da;v+=vv;h+=vv*temp;pp+=da*(N@p[ids]);tw+=da*temp
        return a,v,h,pp/a,tw/a
    ai,vi,hi,pi,_=face('inlet');ao,vo,ho,po,_=face('outlet');ap,_,_,_,meanPin=face('pin')
    th,z,wall=sample_wall(f.mesh,T);rise=wall-Tin;peak=np.unravel_index(np.argmax(rise),rise.shape)
    speed=np.linalg.norm(f.at(u),axis=-1);W=f.W;vavg=float(np.sum(W*speed)/W.sum())
    cond=axial_heat(s,T);adv=(hi+ho)*M['density_kg_m3']*M['cp_J_kgK'];power=ap*Q
    nodalMinimum=float(T.min());volumeMinimum=float(f.at(T)[f.W>0].min());wallMinimum=float(wall.min())
    return dict(**pin_gradient(s,T),conductiveEndHeat_W=cond,energyImbalanceFraction=abs(adv+cond-power)/power,peakPinRise_K=float(rise.max()),peakPinTemperature_K=float(wall.max()),peakNodeTemperature_K=float(T[f.mesh.surface('pin').nodeIds].max()),peakTheta_deg=float(np.degrees(th[peak[1]])),peakZ_over_L=float(z[peak[0]]/L),peakZ_over_heated_length=float((z[peak[0]]-HEATED_START)/(L-HEATED_START)),wallMeanRise_K=meanPin,wallP99Rise_K=float(np.percentile(rise,99)),bulkRise_K=ho/vo-hi/vi,pressureDrop_Pa=pi-po,meanInletSpeed_m_s=-vi/ai,meanVolumeSpeed_m_s=vavg,maxQuadratureSpeed_m_s=float(speed.max()),rmsVolumeSpeed_m_s=float(np.sqrt(np.sum(W*speed**2)/W.sum())),massImbalanceFraction=abs(vi+vo)/abs(vi),heatInput_W=ap*Q,advectiveHeat_W=(hi+ho)*M['density_kg_m3']*M['cp_J_kgK'],volume_m3=float(W.sum()),pinArea_m2=ap,minTemperature_K=min(nodalMinimum,volumeMinimum,wallMinimum),minNodalTemperature_K=nodalMinimum,minVolumeQuadratureTemperature_K=volumeMinimum,minSampledWallTemperature_K=wallMinimum),(th,z,rise)
def thermal(s,u,scheme):
    # Solve temperature RISE for the consistent SUPG operator. The graph
    # alternative is a screening result only because its diffusion must be
    # independently verified. Both use unchanged flux and inlet datum.
    f=s.fe;ii,v=s.bc.fixed('temperature',0);_,q=s.bc.loads(0,M['density_kg_m3'],M['cp_J_kgK'])
    diff=np.full(f.W.shape,M['conductivity_W_mK']/(M['density_kg_m3']*M['cp_J_kgK']));z=np.zeros_like(diff)
    if scheme=='graph':return conservativeTemperature(s,u,diff,0.,np.full(f.n,Tin),q,ii,v)
    if scheme=='afc':return correctedTemperature(s,u,diff,q,ii,v)
    if scheme=='conservative_supg':return conservativeSUPGTemperature(s,u,diff,q,ii,v)
    if scheme=='metric_supg':return conservativeSUPGTemperature(s,u,diff,q,ii,v,directional=True)
    if scheme=='limited_supg':return limitedSUPGTemperature(s,u,diff,q,ii,v)
    if scheme=='extremum_supg':return projectedSUPGTemperature(s,u,diff,q,ii,v,extremum=True)
    if scheme=='strong_supg':return projectedSUPGTemperature(s,u,diff,q,ii,v,strong=True)
    if scheme=='crosswind_supg':return projectedSUPGTemperature(s,u,diff,q,ii,v,crosswind=True)
    if scheme=='streamline_supg':return projectedSUPGTemperature(s,u,diff,q,ii,v,streamline=True)
    if scheme=='projected_supg':return projectedSUPGTemperature(s,u,diff,q,ii,v)
    if scheme!='supg':raise ValueError(f'Unknown thermal scheme: {scheme}')
    # Scalar direct solve is independently verified, avoiding failed momentum preconditioner reuse.
    adv=np.einsum('eqad,eqd->eqa',f.G,f.at(u));test=f.shape+f.tau(f.at(u),diff,0.,s.settings.stabilization)[...,None]*adv
    A=f.bilinear(test,adv)+f.diffusion(diff)
    T=constrainedSolve(A,q,ii,v-Tin,s.settings.linearTolerance)
    s.thermalDiagnostics={'scalarResidualRelative':float(np.linalg.norm((A@T-q)[np.setdiff1d(np.arange(f.n),ii)])/max(np.linalg.norm(q),1e-30))}
    return Tin+T
def finish_run(name, row, start, progress, reducer):
    row['elapsed_s'] = time.perf_counter()-start
    if reducer:
        row['linear'] = reducer.statistics
    if progress:
        progress.save(O/(name+'_progress.csv'))
    write(O/(name+'.json'),row)
    print('BENCHMARK_RESULT',name,json.dumps(row,default=str),flush=True)
    return row

def run(a):
    radial_layers = getattr(a, 'radial_layers', None)
    name=f'{a.family}_t{a.level}_a{a.intervals}'
    if radial_layers is not None:
        name += f'_r{radial_layers}'
    inlet_refinements = getattr(a, 'inlet_refinements', 0)
    if inlet_refinements:
        name += f'_inlet{inlet_refinements}'
    name += a.tag
    row=dict(caseHash=CASE,family=a.family,meshPolicy=a.mesh_policy,transverseLevel=a.level,nodeIntervals=a.intervals,phaseStep_deg=360/a.intervals,case=CONFIG,method=a.method,pressure=a.pressure,assembly=a.assembly,equilibration=a.equilibration,schurVelocityBlockSize=a.schur_block,initialization=(str(a.from_state) if a.from_state else 'archive_interpolation_for_verification_only') if a.warm else 'cold',accepted=False,pressureDiscretization=("mixed" if a.mixed_pressure and a.family=="quadratic" else "equal_order"))
    row['helicalTemplates']=getattr(a,'helical_templates',False)
    row['symbolicPreconditioner']=getattr(a,'symbolic_preconditioner',False)
    row.update(pseudoIterations=a.pseudo,pseudoTimeStep=getattr(a,'pseudo_dt',.001),pseudoGrowth=getattr(a,'pseudo_growth',1.5))
    start=time.perf_counter();progress=None;reducer=None
    try:
        if getattr(a,'newton_seed_only',False) and not a.newton_initialize:
            raise ValueError('Seed-only mode requires steady Newton initialization')
        m=build(a.family,a.level,a.intervals,a.mesh_policy,radial_layers=radial_layers,inlet_refinements=inlet_refinements);row.update(inletRefinements=inlet_refinements);row.update(sectionNodes=m.nSection,fieldPlanes=len(m.fieldZ),axialElements=(len(m.fieldZ)-1)//(1 if a.family=='legacy' else 2),actualMaximumPhaseStep_deg=float(np.diff(m.fieldZ).max()*360/PITCH),minimumPhaseStep_deg=float(np.diff(m.fieldZ).min()*360/PITCH),nodes=m.nodeCount,cells=m.cellCount,meshHash=m.fingerprint())
        if radial_layers is not None:
            from radial004 import audit_layers
            row['radialLayers'] = radial_layers
            row['wallNormalMesh'] = audit_layers(m)
        if a.family=='legacy':
            q=prismQuality(m.points,m.cells);row['minimumJacobian']=float(q['minimumDeterminant'].min());row['minimumScaledJacobian']=float(q['scaledJacobian'].min())
        if a.mesh_only:
            row.update(meshOnly=True,elapsed_s=time.perf_counter()-start)
            np.savez_compressed(O/(name+'_mesh.npz'),**m.section,fieldZ=m.fieldZ)
            write(O/(name+'.json'),row);print(name,row,flush=True);return row
        s,reducer,progress,inlet,bc=setup(m,a);row.update(bc);row['meshAndSetup_s']=time.perf_counter()-start
        if a.family=='quadratic':
            row['minimumScaledJacobian']=float(s.fe.scaledJacobian.min())
            if a.mixed_pressure:row['pressureNodes']=s.fe.pressureProlongation().shape[1]
        init=initial(s,inlet,a);progress.console=True;progress.every=10
        print('MESH_READY',name,row['nodes'],row['sectionNodes'],row['fieldPlanes'],flush=True)
        ts=time.perf_counter();progress.begin(0,0)
        factorState = getattr(a, 'factor_from_state', None)
        if factorState:
            if a.no_reuse or a.method not in ('geometric-lu', 'lu', 'pardiso'):
                raise ValueError("Factor initialization requires a reusable direct method")
            reference = initial(s, inlet, SimpleNamespace(**(vars(a) | {
                'warm': True, 'from_state': factorState,
            })))
            u = reference.velocity
            factorStart = time.perf_counter()
            s._momentum(u, np.zeros(s.fe.W.shape), 0., u, 0., np.zeros_like(u))
            row.update(factorInitialization=str(factorState),
                       factorInitialization_s=time.perf_counter()-factorStart)
        def checkpoint(fields,iteration,error):
            # Explicitly unconverged, initialization-only checkpoint. Never
            # use this artifact as hydraulic truth or thermal replay input.
            if not getattr(a,'checkpoint',False) and not getattr(a,'wall_limit',0.):return
            np.savez_compressed(O/(name+'_seed.tmp.npz'),velocity=fields['velocity'],pressure=fields['pressure'],points=m.points)
            os.replace(O/(name+'_seed.tmp.npz'),O/(name+'_seed.npz'))
            row.update(seedOnly=True,seedIteration=iteration,seedRelativeUpdate=float(error))
            if getattr(a,'checkpoint_best',False) and np.isfinite(error) and error < row.get('bestSeedRelativeUpdate',np.inf):
                from shutil import copyfile
                best=O/(name+'_best_seed.npz')
                temp=O/(name+'_best_seed.tmp.npz')
                copyfile(O/(name+'_seed.npz'),temp)
                os.replace(temp,best)
                row.update(bestSeedIteration=iteration,bestSeedRelativeUpdate=float(error))
                write(O/(name+'_best_progress.tmp.json'),dict(iteration=iteration,relativeUpdate=float(error),initializationOnly=True))
                os.replace(O/(name+'_best_progress.tmp.json'),O/(name+'_best_progress.json'))
            if getattr(a,'wall_limit',0.) and time.perf_counter()-ts>=a.wall_limit and error>a.nonlinear_tol:
                raise TimeoutError("Hydraulic wall budget reached; unconverged seed only")
        if getattr(a,'newton_initialize',False):
            from numericalResearch.solvers.steadyNewton import steadyNewton
            def newtonCheckpoint(fields,iteration,error):
                suffix='_seed' if getattr(a,'newton_seed_only',False) else '_newton_seed'
                np.savez_compressed(O/(name+suffix+'.tmp.npz'),velocity=fields['velocity'],pressure=fields['pressure'],points=m.points)
                os.replace(O/(name+suffix+'.tmp.npz'),O/(name+suffix+'.npz'))
                row.update(seedOnly=True,newtonSeedIteration=iteration,newtonSeedScaledResidual=float(error))
                write(O/(name+'_newton_progress.tmp.json'),dict(iteration=iteration,scaledResidual=float(error)))
                os.replace(O/(name+'_newton_progress.tmp.json'),O/(name+'_newton_progress.json'))
            init,diag=steadyNewton(s,init,maximumIterations=a.newton_iterations,wallLimit=a.newton_wall_limit,checkpoint=newtonCheckpoint,
                velocityRegularization=getattr(a,'newton_velocity_regularization',0.),
                velocityMassShift=getattr(a,'newton_mass_shift',False),matrixFree=getattr(a,'newton_matrix_free',False),matrixFreeRestart=getattr(a,'newton_matrix_free_restart',8),matrixFreeCentral=getattr(a,'newton_matrix_free_central',False),matrixFreeAnalytic=getattr(a,'newton_matrix_free_analytic',False),matrixFreeBalanced=getattr(a,'newton_matrix_free_balanced',False),modelStep=getattr(a,'newton_model_step',False),signedModelStep=getattr(a,'newton_signed_model_step',False),meritSubspace=getattr(a,'newton_merit_subspace',False),krylovMerit=getattr(a,'newton_krylov_merit',0),probeMerit=getattr(a,'newton_probe_merit',False),tailMerit=getattr(a,'newton_tail_merit',False),axialTailMerit=getattr(a,'newton_axial_tail_merit',False),outletTailMerit=getattr(a,'newton_outlet_tail_merit',False))
            row.update(diag)
            if getattr(a,'newton_seed_only',False):
                return finish_run(name, row, start, progress, reducer)
        def pseudoCheckpoint(fields,iteration,error,rate):
            if not getattr(a,'checkpoint',False):
                return
            np.savez_compressed(O/(name+'_pseudo_seed.tmp.npz'),velocity=fields['velocity'],pressure=fields['pressure'],points=m.points)
            os.replace(O/(name+'_pseudo_seed.tmp.npz'),O/(name+'_pseudo_seed.npz'))
            write(O/(name+'_pseudo_progress.tmp.json'),dict(iteration=iteration,relativePseudoMapUpdate=float(error),timeStep=float(1./rate),initializationOnly=True))
            os.replace(O/(name+'_pseudo_progress.tmp.json'),O/(name+'_pseudo_progress.json'))
        it=FlowIteration(s,init,None,None)
        fields,n,conv,update,_=it.solve(np.zeros((m.nodeCount,3)),0.,checkpoint=checkpoint,pseudoCheckpoint=pseudoCheckpoint)
        if conv:row['seedOnly']=False
        row.update(hydraulicConverged=bool(conv),nonlinearIterations=n,nonlinearUpdate=float(update),hydraulic_s=time.perf_counter()-ts,nonlinearDiagnostics=it.diagnostics)
        if conv:
            reducer.clear()
            u,p=fields['velocity'],fields['pressure']
            np.savez_compressed(O/(name+'_hydraulic.npz'),velocity=u,pressure=p,points=m.points)
            try:
                xy,z,uv=sample_velocity(m,u);np.savez_compressed(O/(name+'_velocity_samples.npz'),xy=xy,z=z,velocity=uv)
            except Exception as exc:row['velocitySamplingError']=str(exc)
            row.update(elapsed_s=time.perf_counter()-start, linear=reducer.statistics)
            progress.save(O/(name+'_progress.csv'))
            write(O/(name+'.json'), row)
            print('HYDRAULIC_VERIFIED', name, f'update={update:.6e}', flush=True)
            for scheme in filter(None, a.schemes.split(',')):
                ts=time.perf_counter()
                try:
                    T=thermal(s,u,scheme);r,w=metrics(s,u,p,T)
                    if radial_layers is not None:
                        from radial004 import interior_minimum, temperature_profiles
                        r['radialProfiles'] = temperature_profiles(m, T, Tin)
                        r['interiorMinimumLocation'] = interior_minimum(s.fe, T)
                    r['thermal_s']=time.perf_counter()-ts
                    r['thermalAccepted']=bool(r['minTemperature_K']>=Tin-.001 and r['massImbalanceFraction']<5e-7 and r['peakPinRise_K']>0. and r['energyImbalanceFraction']<=.02)
                    r['thermalDiagnostics']=s.thermalDiagnostics.copy()
                    if scheme=='afc':r['thermalAccepted'] &= bool(r['thermalDiagnostics']['afcConverged'] and r['thermalDiagnostics']['afcResidualRelative']<1e-6)
                    if scheme in ('supg','conservative_supg','metric_supg','limited_supg','projected_supg','streamline_supg','crosswind_supg','strong_supg','extremum_supg'):r['thermalAccepted'] &= bool(r['thermalDiagnostics']['scalarResidualRelative']<1e-7)
                    if scheme=='extremum_supg':r['thermalAccepted'] &= bool(r['thermalDiagnostics']['extremumConverged'])
                    if scheme=='crosswind_supg':r['thermalAccepted'] &= bool(r['thermalDiagnostics']['crosswindConverged'])
                    if scheme=='limited_supg':r['thermalAccepted'] &= bool(r['thermalDiagnostics']['limiterConverged'])
                    row[scheme]=r
                    np.savez_compressed(O/(name+'_'+scheme+'_wall.npz'),theta=w[0],z=w[1],rise=w[2])
                    np.savez_compressed(O/(name+'_'+scheme+'_fields.npz'),temperature=T,velocity=u,pressure=p,points=m.points)
                except Exception as exc:row[scheme]={'error':str(exc)}
            # A graph-only solution is not sufficient to establish a common
            # continuum answer. The consistent SUPG check must pass.
            row['accepted']=bool(row.get('supg',{}).get('thermalAccepted',False))
            # Preserve the original acceptance flag; candidate scheme has its own gate.
        else:row['error']='Nonlinear steady-state gate failed; no thermal solution accepted'
    except Exception as exc:row['error']=str(exc)
    return finish_run(name, row, start, progress, reducer)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--family',choices=['legacy','quadratic'],required=True);p.add_argument('--level',type=int,default=0);p.add_argument('--intervals',type=int,default=18);p.add_argument('--method',default='schur-gmres');p.add_argument('--pressure',default='amg');p.add_argument('--assembly',default='csr');p.add_argument('--maxit',type=int,default=100);p.add_argument('--nonlinear-tol',type=float,default=2e-4);p.add_argument('--pseudo',type=int,default=0);p.add_argument('--cycles',type=int,default=4);p.add_argument('--restart',type=int,default=100);p.add_argument('--velocity-drop',type=float,default=.001);p.add_argument('--velocity-fill',type=float,default=8.);p.add_argument('--pressure-drop',type=float,default=.001);p.add_argument('--pressure-fill',type=float,default=8.);p.add_argument('--warm',action='store_true');p.add_argument('--from-state');p.add_argument('--anderson',action='store_true');p.add_argument('--direct-fallback',action='store_true');p.add_argument('--no-reuse',action='store_true');p.add_argument('--mesh-policy',choices=['original','wall_graded','wall_inlet_graded'],default='original');p.add_argument('--equilibration',type=int,default=0);p.add_argument('--linear-console',action='store_true');p.add_argument('--schwarz-geometric',action='store_true');p.add_argument('--schwarz-block-planes',type=int,default=6);p.add_argument('--schwarz-overlap',type=int,default=2);p.add_argument('--schwarz-local-drop',type=float,default=0.);p.add_argument('--schwarz-local-fill',type=float,default=8.);p.add_argument('--schur-block',type=int,choices=[1,3],default=1);p.add_argument('--mixed-pressure',action='store_true');p.add_argument('--checkpoint',action='store_true');p.add_argument('--wall-limit',type=float,default=0.);p.add_argument('--newton-initialize',action='store_true');p.add_argument('--newton-iterations',type=int,default=16);p.add_argument('--newton-wall-limit',type=float,default=0.);p.add_argument('--mesh-only',action='store_true');p.add_argument('--tag',default='')
    p.add_argument('--radial-layers', type=int, choices=(5, 7, 8, 9, 10, 11, 12, 13),
                   help='Refine only inflation layers on the quadratic level-zero wall-inlet mesh.')
    p.add_argument('--symbolic-preconditioner',action='store_true',help='Try prior numeric factors only as a strict-GMRES preconditioner.')
    p.add_argument('--pseudo-dt',type=float,default=.001,help='Initial artificial continuation step (s).')
    p.add_argument('--pseudo-growth',type=float,default=1.5,help='Growth of the artificial continuation step.')
    p.add_argument('--helical-templates', action='store_true',
                   help='Reuse geometric quadrature on equal-span screw slabs; unchanged physical boundaries.')
    p.add_argument('--inlet-refinements', type=int, default=0, choices=range(4),
                   help='Bisect the inlet-adjacent element without changing the rest of the mesh.')
    p.add_argument('--factor-from-state',
                   help='Build a reusable direct preconditioner on this initializer.')
    p.add_argument('--cold-linear-start', action='store_true',
                   help='Start the linear solve independently of the hydraulic initializer.')
    p.add_argument('--picard-relaxation', type=float, default=.55, help='Maximum adaptive Picard relaxation; does not change the unrelaxed residual gate.')
    p.add_argument('--anderson-growth-limit', type=float, default=1.2, help='Maximum relative residual growth allowed on an evaluated Anderson trial.')
    p.add_argument('--anderson-depth', type=int, default=4, help='History length for safeguarded Anderson acceleration.')
    p.add_argument('--newton-seed-only', action='store_true',
                   help='Save the Newton initializer before steady verification.')
    p.add_argument('--checkpoint-best',action='store_true',help='Also preserve the best strictly evaluated steady checkpoint.')
    p.add_argument('--newton-outlet-tail-merit',action='store_true',help='Separate last momentum octant and audit raw continuity and mass conservation.')
    p.add_argument('--newton-axial-tail-merit',action='store_true',help='Separate dominant benchmark axial regions within the residual tails.')
    p.add_argument('--newton-tail-merit',action='store_true',help='Enrich the fit with residual-tail directions and report axial concentration.')
    p.add_argument('--newton-probe-merit',action='store_true',help='Measure original merit across a bounded set of trial fractions.')
    p.add_argument('--newton-krylov-merit',type=int,default=0,help='Fit original merit over the first bounded Krylov directions.')
    p.add_argument('--newton-merit-subspace',action='store_true',help='Fit original linearized residual over two preconditioned directions.')
    p.add_argument('--newton-signed-model-step',action='store_true',help='Allow a bounded negative model optimum with measured merit decrease required.')
    p.add_argument('--newton-model-step',action='store_true',help='Start line search at the unshifted linear-model optimum.')
    p.add_argument('--newton-matrix-free-balanced',action='store_true',help='Weight inner GMRES rows by the frozen Oseen equilibration without changing the acceptance merit.')
    p.add_argument('--newton-matrix-free-analytic',action='store_true',help='Apply exact chunked mixed-element Jacobian action.')
    p.add_argument('--newton-matrix-free-central',action='store_true',help='Use a centered residual difference for the matrix-free Newton direction.')
    p.add_argument('--newton-matrix-free-restart',type=int,default=8,choices=range(1,65),help='Maximum Krylov vectors in the single matrix-free Newton cycle.')
    p.add_argument('--newton-matrix-free',action='store_true',help='Use a bounded finite-difference Newton direction with a frozen Oseen preconditioner.')
    p.add_argument('--newton-mass-shift',action='store_true',help='Use the positive mass diagonal only to regularize the Newton direction.')
    p.add_argument('--newton-velocity-regularization', type=float, default=0.,
                   help='Initial diagonal regularization of the steady Newton velocity step.')
    p.add_argument('--schemes', default='graph,supg,afc',
                   help='Comma-separated thermal schemes. An empty value runs hydraulics only.')
    run(p.parse_args())



