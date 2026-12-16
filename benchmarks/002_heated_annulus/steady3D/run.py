"""3D Cartesian steady annulus comparison to the axisymmetric 002 reference."""
from pathlib import Path
import json,time,argparse
from types import SimpleNamespace
import numpy as np
from numericalResearch.meshing.normalContourSection import normalContourSection
from numericalResearch.meshing.quadraticSweep import QuadraticSweepMesh
from numericalResearch.meshing.quadraticBasis import auditQ8
from numericalResearch.solvers.quadraticFlowElements import cellRule,transverseRule
from numericalResearch.solvers.steadyAnnularEnergy import gradedRadius,solveSteadyAnnularEnergy
from numericalResearch.solvers.steadyEnergy import steadyEnergy
from numericalResearch.solvers.incompressible import IncompressibleSolver,FlowSettings
from numericalResearch.solvers.flowBoundary import Boundary
from numericalResearch.solvers.flowIteration import FlowIteration
from numericalResearch.solvers.sparseSystems import ReuseSettings,ReusedLinearSystems
from numericalResearch.solvers.blockSchur import SchurSettings
from numericalResearch.solvers.conservation import ConservationSettings
from numericalResearch.solvers.nonlinear import AndersonSettings
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.materials import Water
from numericalResearch.execution import ExecutionSettings
H=Path(__file__).resolve().parent; O=H/'results';O.mkdir(exist_ok=True)
a,b,L,U,rho,mu,k,cp,q,Tin=.00381,.008,.0254,.05,1000.,.001,.6,4180.,5000.,293.15
log=np.log(b/a);G=8*mu*U/(a*a+b*b-(b*b-a*a)/log)
def uexact(x,t=0):
    r=np.linalg.norm(x[:,:2],axis=1);u=G/(4*mu)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/log)
    return np.column_stack((0*u,0*u,u))
def pexact(x,t=0):return G*(L-x[:,2])
def developedTraction(x,t=0):
    r=np.linalg.norm(x[:,:2],axis=1)
    shear=G/4*(-2*r+(b*b-a*a)/(r*log))
    return np.column_stack((shear[:,None]*x[:,:2]/r[:,None],np.zeros(len(r))))
def reference():
    return solveSteadyAnnularEnergy(a,b,L,U,rho,mu,k,cp,q,gradedRadius(a,b,128,2.5),L*np.linspace(0,1,257)**2)
def metrics(s,u,p,T,diag,ref):
    f=s.fe;m=f.mesh
    def face(tag):
        A=flux=enth=pr=wall=0.
        for fi in f.topology.faceIds(m.surface(tag).facets,True):
            for ids,N,_,av in f.faceRule(fi):
                da=np.linalg.norm(av);v=float((N@u[ids])@av);tr=N@(T[ids]-Tin)
                A+=da;flux+=v;enth+=v*tr;pr+=da*(N@p[ids]);wall+=da*tr
        return A,flux,enth,pr/A,wall/A
    ai,vi,hi,pi,_=face('inlet');ao,vo,ho,po,_=face('outlet');ap,_,_,_,tw=face('pin')
    # Independently evaluate true physical gradients at the element face quadrature.
    wg=[];wa=[];cond=0.
    g,w=np.polynomial.legendre.leggauss(3)
    for tag in ['inlet','outlet','pin']:
      for fi in f.topology.faceIds(m.surface(tag).facets,True):
        c=m.cells[f.topology.owner[fi]].reshape(3,8);x=m.section['points'][c[0]%m.nSection][None];zz=m.points[c[[0,2],0],2][None]
        local=f.topology.local[fi]
        if tag!='pin':
            sig=-1 if tag=='inlet' else 1
            for r,t,ww in transverseRule(8):
                _,gg,_,_,J=cellRule(x,zz,np.inf,r,t,float(sig));A=np.cross(J[0,:,0],J[0,:,1])*sig*ww
                cond-=k*(T[c.ravel()]@gg[0])@A
        else:
            # Inner face is local transverse side 3 (r=-1).
            for t,wt in zip(g,w):
                for z,wz in zip(g,w):
                    _,gg,_,_,J=cellRule(x,zz,np.inf,-1.,t,z)
                    A=-np.cross(J[0,:,1],J[0,:,2]);da=np.linalg.norm(A)
                    wg.append((T[c.ravel()]@gg[0])@A/da);wa.append(da*wt*wz)
    wg,wa=np.array(wg),np.array(wa)
    adv=rho*cp*(hi+ho);power=q*ap
    # Quadrature comparison to analytic velocity at physical quadrature coordinates.
    N=f.N;xyz=f.at(m.points);exact=uexact(xyz.reshape(-1,3)).reshape(xyz.shape);uv=f.at(u);W=f.W
    l2=np.sqrt(np.sum(W*np.sum((uv-exact)**2,axis=-1))/np.sum(W*np.sum(exact**2,axis=-1)))
    interior=xyz[...,2]<.8*L
    li=np.sqrt(np.sum(W[interior]*np.sum((uv[interior]-exact[interior])**2,axis=-1))/np.sum(W[interior]*np.sum(exact[interior]**2,axis=-1)))
    r,z,Tr,ur,gr,mr=ref
    from scipy.interpolate import RegularGridInterpolator
    rt=RegularGridInterpolator((z,r),Tr,bounds_error=False,fill_value=None)
    coords=np.column_stack((m.points[:,2],np.clip(np.linalg.norm(m.points[:,:2],axis=1),a,b)))
    expected=rt(coords);err=T-Tin-expected;errq=f.at(err);refq=f.at(expected)
    wall=m.surface('pin').nodeIds;wallRise=T[wall]-Tin
    return dict(pressureDrop_Pa=pi-po,pressureInletMean_Pa=pi,pressureOutletMean_Pa=po,meanInletVelocity_m_s=-vi/ai,meanOutletVelocity_m_s=vo/ao,
                massError=abs(vi+vo)/abs(vi),peakWallRise_K=float(wallRise.max()),wallMeanRise_K=tw,bulkRise_K=ho/vo-hi/vi,
                gradientRelativeL2=float(np.sqrt(np.average((wg-q/k)**2,weights=wa))/(q/k)),minimumRise_K=float(T.min()-Tin),energyError=abs(adv+cond-power)/power,
                reactionEnergyError=abs(adv+diag['inletReactionHeat_W']-power)/power,heatInput_W=power,advectiveHeat_W=adv,conductiveEndHeat_W=cond,
                velocityL2=l2,velocityInteriorL2=li,maxCrossflow_m_s=float(np.linalg.norm(uv[...,:2],axis=-1).max()),temperatureL2=float(np.sqrt(np.sum(W*errq**2)/np.sum(W*refq**2))),
                wallMaxError_K=float(np.max(abs(err[wall]))),inletAreaError=abs(ai/(np.pi*(b*b-a*a))-1),pinAreaError=abs(ap/(2*np.pi*a*L)-1),**diag)
def run(args):
    name=f'{args.mode}_n{args.nt}_r{args.nr}_z{args.nz}'+("_consistent" if args.consistent else "")+("_mixed" if args.mixed else "")+args.tag;p=SimpleNamespace(radius=a,center=(0.,0.),wire=None)
    rE=gradedRadius(a,b,args.nr,args.radial_grade);t=np.linspace(0,1,args.nz+1);zE=L*t**args.axial_grade
    if args.outlet_grade:
        # Independent refinement of the finite pressure-outlet end layer.
        zE=L*t**args.axial_grade/(t**args.axial_grade+(1-t)**args.outlet_grade)
    section=normalContourSection(p,b,sectors=args.nt,radialEdges=rE)
    m=QuadraticSweepMesh(section,zE);row=dict(name=name,mode=args.mode,quadraticStrongResidual=args.consistent,mixedPressure=args.mixed,gradDiv=args.grad_div,axialGrade=args.axial_grade,radialGrade=args.radial_grade,outletGrade=args.outlet_grade,nt=args.nt,nr=args.nr,nz=args.nz,nodes=m.nodeCount,cells=m.cellCount,firstRadial_um=(rE[1]-a)*1e6,firstAxial_um=zE[1]*1e6,minimumSectionSJ=float(auditQ8(section['points'],section['quads'])['scaled'].min()))
    start=time.perf_counter();prog=SolverProgress(console=True,every=10)
    reducer=ReusedLinearSystems(ReuseSettings(method=args.method,reuse=not args.fresh,relativeTolerance=1e-9,maxCycles=6,restart=80,schur=SchurSettings(pressureMethod=args.pressure,velocityDropTolerance=.0003,velocityFillFactor=12,pressureDropTolerance=.0003,pressureFillFactor=12)),velocityUnknowns=3*m.nodeCount)
    try:
        s=IncompressibleSolver(m,{'inlet':Boundary.inlet(uexact,temperature=Tin),'outlet':Boundary.outlet(0.,traction=developedTraction if args.mode=='developed-traction' else None),'pin':Boundary.noSlip(heatFlux=q),'duct':Boundary.noSlip()},Water(density=rho,viscosity=mu,conductivity=k,specificHeat=cp),settings=FlowSettings(quadraticStrongResidual=args.consistent,quadraticMixedPressure=args.mixed,gradDiv=args.grad_div,tolerance=2e-5,maxIterations=60,relaxation=.8,linearTolerance=1e-9,conservation=ConservationSettings(massImbalanceTolerance=2e-6),anderson=AndersonSettings(enabled=True)),linearReducer=reducer,progress=prog,execution=ExecutionSettings('csr'))
        row.update(minimumVolumeSJ=float(s.fe.scaledJacobian.min()),setup_s=time.perf_counter()-start)
        print('MESH_READY',name,row,flush=True)
        state=s.initial(velocity=uexact,pressure=pexact,temperature=Tin);u,p=state.velocity,state.pressure
        if args.from_field:
            prior=np.load(args.from_field);assert np.allclose(prior['points'],m.points);u,p=prior['velocity'],prior['pressure'];row['rethermalOnly']=True
        elif args.mode!='exact-velocity':
            t=time.perf_counter();prog.begin(0,0);it=FlowIteration(s,state,None,None)
            f,n,ok,update,_=it.solve(np.zeros((m.nodeCount,3)),0.)
            row.update(hydraulicConverged=bool(ok),nonlinearIterations=n,nonlinearUpdate=update,hydraulic_s=time.perf_counter()-t,nonlinearDiagnostics=it.diagnostics)
            u,p=f['velocity'],f['pressure']
            if not ok:raise RuntimeError('Nonlinear or mass gate failed')
        else:row['hydraulicConverged']=None
        ref=reference()
        for scheme in args.schemes.split(','):
            t=time.perf_counter();T,d=steadyEnergy(s,u,scheme=scheme);r=metrics(s,u,p,T,d,ref);r['thermal_s']=time.perf_counter()-t
            row[scheme]=r
            np.savez_compressed(O/(name+'_'+scheme+'.npz'),points=m.points,sectionPoints=section['points'],quads=section['quads'],z=m.fieldZ,velocity=u,pressure=p,temperature=T)
            print('THERMAL',scheme,r,flush=True)
    except Exception as exc:row['error']=str(exc)
    row['elapsed_s']=time.perf_counter()-start;row['linear']=reducer.statistics
    (O/(name+'.json')).write_text(json.dumps(row,indent=2,default=lambda x:x.item() if hasattr(x,'item') else str(x)));prog.save(O/(name+'_progress.csv'));print('RESULT',name,row,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--mode',choices=['coupled','developed-traction','exact-velocity'],default='coupled');p.add_argument('--nt',type=int,default=8);p.add_argument('--nr',type=int,default=8);p.add_argument('--nz',type=int,default=8);p.add_argument('--method',default='lu');p.add_argument('--pressure',default='ilu');p.add_argument('--schemes',default='conservative-supg');p.add_argument('--tag',default='');p.add_argument('--consistent',action='store_true');p.add_argument('--from-field');p.add_argument('--mixed',action=argparse.BooleanOptionalAction,default=True);p.add_argument('--fresh',action='store_true');p.add_argument('--axial-grade',type=float,default=2.);p.add_argument('--radial-grade',type=float,default=2.5);p.add_argument('--grad-div',type=float,default=0.);p.add_argument('--outlet-grade',type=float,default=0.);run(p.parse_args())
