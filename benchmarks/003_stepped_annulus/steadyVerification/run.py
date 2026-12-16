"""Benchmark 003 steady mixed volume vs independent meridional Q2/Q1 reference."""
import argparse,json,time
from pathlib import Path
import numpy as np
from numericalResearch.meshing.quadraticStep import steppedQuadraticMesh,partition
from numericalResearch.solvers.steadyAxisymmetricStep import AxisymmetricStep
from numericalResearch.solvers.incompressible import IncompressibleSolver,FlowSettings
from numericalResearch.solvers.flowBoundary import Boundary
from numericalResearch.solvers.flowIteration import FlowIteration
from numericalResearch.solvers.steadyEnergy import steadyEnergy
from numericalResearch.solvers.sparseSystems import ReuseSettings,ReusedLinearSystems
from numericalResearch.solvers.conservation import ConservationSettings
from numericalResearch.solvers.nonlinear import AndersonSettings
from numericalResearch.diagnostics.progress import SolverProgress
from numericalResearch.execution import ExecutionSettings
from numericalResearch.materials import Water
H=Path(__file__).resolve().parent;O=H/'results';O.mkdir(exist_ok=True)
a,c,b,z0,z1,L=.00762,.01016,.0127,.01016,.01524,.0254
U,rho,mu,k,cp,q,Tin=.05,1000.,.001,.6,4180.,20000.,293.15
Q=U*np.pi*(b*b-a*a);gamma=8*mu*U/(a*a+b*b-(b*b-a*a)/np.log(b/a))
def velocity(r):
    return gamma/(4*mu)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/np.log(b/a))
def shear(r):return gamma/4*(-2*r+(b*b-a*a)/(r*np.log(b/a)))
def metrics(rules,u,p,T):
    area={};flux={};enth={};pressure={};wall=0.;power=0.;cond=0.;err=0.;wg=0.;wallPeak=-np.inf;outletBackflow=0.;outletForward=0.
    for ids,pi,N,G,P,x,A,tag in rules:
        da=np.linalg.norm(A);v=(N@u[ids])@A;t=N@T[ids];g=(T[ids]@G)@A/da
        area[tag]=area.get(tag,0)+da;flux[tag]=flux.get(tag,0)+v;enth[tag]=enth.get(tag,0)+v*t;pressure[tag]=pressure.get(tag,0)+da*(P@p[pi])
        if tag in ('inlet','outlet'):cond-=k*g*da
        if tag=='outlet':
            outletBackflow+=max(0.,-v);outletForward+=max(0.,v)
        if tag in ('heated','pin','stepWall','stepShoulders'):
            wall+=t*da;power+=q*da;err+=(g-q/k)**2*da;wg+=da
            wallPeak=max(wallPeak,float(np.max(T[ids[abs(N)>1e-12]])))
    adv=rho*cp*(enth['inlet']+enth['outlet'])
    return dict(pressureDrop_Pa=pressure['inlet']/area['inlet']-pressure['outlet']/area['outlet'],peakWallRise_K=wallPeak,wallMeanRise_K=wall/wg,bulkRise_K=enth['outlet']/flux['outlet']-enth['inlet']/flux['inlet'],
                gradientRelativeL2=np.sqrt(err/wg)/(q/k),energyError=abs(adv+cond-power)/power,massError=abs(flux['inlet']+flux['outlet'])/abs(flux['inlet']),
                minimumRise_K=T.min(),outletBackflowFraction=outletBackflow/max(outletForward,1e-30),heatInput_W=power,advectiveHeat_W=adv,conductiveEndHeat_W=cond,flow_m3s=-flux['inlet'],heatedArea_m2=wg)
def run(args):
    global L
    L=.0254+args.outlet_extension
    start=time.perf_counter();prog=None;name=f'{args.dim}d_r{args.nr}_z{args.nz}_t{args.nt}'+args.tag
    row=dict(name=name,dimension=args.dim,nr=args.nr,nz=args.nz,nt=args.nt,stretch=args.stretch,heatFlux=q,length_m=L,outletExtension_m=args.outlet_extension)
    try:
        if args.dim==2:
            r=partition([a,c,b],[args.nr,args.nr],args.stretch);z=partition([0,z0,z1,L],[args.nz,max(2,args.nz//2),args.nz],args.stretch)
            m=AxisymmetricStep(r,z,a,c,b,z0,z1)
            flow=-sum((N@velocity(m.points[ids,0]))*A[1] for ids,pi,N,G,P,x,A,tag in m.faceRules() if tag=='inlet');scale=Q/flow
            row.update(nodes=m.n,cells=len(m.cells),pressureNodes=m.np,setup_s=time.perf_counter()-start)
            t=time.perf_counter()
            u,p,T,d=m.solve(nu=mu/rho,alpha=k/(rho*cp),rho=rho,cp=cp,k=k,heat=q,Tin=Tin,inlet=lambda r:scale*velocity(r),shear=shear)
            row.update(d,solve_s=time.perf_counter()-t,**metrics(m.faceRules(),u,p,T),rmsVelocity_m_s=np.sqrt(np.sum(m.W*np.sum(m.at(u)**2,axis=-1))/m.W.sum()))
            np.savez_compressed(O/(name+'.npz'),points=m.points,cells=m.cells,velocity=u,pressure=m.pressureNodes(p),temperature=T,r=r,z=z)
        else:
            m,r,z=steppedQuadraticMesh(a,c,b,z0,z1,L,nr=args.nr,nz=args.nz,nt=args.nt,stretch=args.stretch)
            scale=1.
            def inlet(x,t=0):
                v=scale*velocity(np.linalg.norm(x[:,:2],axis=1));return np.column_stack((0*v,0*v,v))
            def traction(x,t=0):
                rr=np.linalg.norm(x[:,:2],axis=1);s=shear(rr);return np.column_stack((s[:,None]*x[:,:2]/rr[:,None],np.zeros(len(x))))
            bc={'inlet':Boundary.inlet(inlet,temperature=Tin),'outlet':Boundary.outlet(0.,traction=traction),'duct':Boundary.noSlip()}
            bc.update({tag:Boundary.noSlip(heatFlux=q) for tag in ('pin','stepWall','stepShoulders')})
            prog=SolverProgress(console=True,every=10)
            reducer=ReusedLinearSystems(ReuseSettings(method=args.method,reuse=False,relativeTolerance=1e-9,maxCycles=8,restart=80),velocityUnknowns=3*m.nodeCount)
            s=IncompressibleSolver(m,bc,Water(density=rho,viscosity=mu,conductivity=k,specificHeat=cp),
                settings=FlowSettings(quadraticMixedPressure=True,gradDiv=args.grad_div,tolerance=2e-5,maxIterations=90,relaxation=.7,pseudoIterations=args.pseudo,pseudoTimeStep=.005,pseudoGrowth=1.8,
                conservation=ConservationSettings(massImbalanceTolerance=2e-6),anderson=AndersonSettings(enabled=True)),
                progress=prog,linearReducer=reducer,execution=ExecutionSettings('csr'))
            f=s.fe
            scale=Q/(-sum(float((N@inlet(m.points[ids]))@A) for face in m.faceTopology().faceIds(m.surface('inlet').facets,True) for ids,N,x,A in f.faceRule(face)))
            row.update(nodes=m.nodeCount,cells=m.cellCount,hex24=len(m.hex24),wedge18=len(m.wedge18),pressureNodes=f.pressureProlongation().shape[1],minScaledJacobian=float(f.scaledJacobian.min()),setup_s=time.perf_counter()-start,gradDiv=args.grad_div,pseudoIterations=args.pseudo)
            print("MESH",row,flush=True)
            t=time.perf_counter();state=s.initial(velocity=inlet,pressure=lambda x,t:gamma*(L-x[:,2]),temperature=Tin)
            prog.begin(0,0);it=FlowIteration(s,state,None,None);fields,n,ok,update,_=it.solve(np.zeros((m.nodeCount,3)),0.)
            row.update(hydraulic_s=time.perf_counter()-t,iterations=n,nonlinearUpdate=update,hydraulicConverged=bool(ok),linear=reducer.statistics)
            if not ok:raise RuntimeError("3D nonlinear/mass gate failed")
            u,p=fields['velocity'],fields['pressure'];t=time.perf_counter();T,d=steadyEnergy(s,u,scheme='conservative-supg');T=T-Tin
            def rules():
                for tag in m.surfaceNames:
                    for fi in m.faceTopology().faceIds(m.surface(tag).facets,True):
                        for ids,N,x,A,G in f.faceRule(fi,derivatives=True):yield ids,ids,N,G,N,x,A,tag
            row.update(thermal_s=time.perf_counter()-t,**d,**metrics(rules(),u,p,T),rmsVelocity_m_s=np.sqrt(np.sum(f.W*np.sum(f.at(u)**2,axis=-1))/f.W.sum()))
            row["solve_s"]=row["hydraulic_s"]+row["thermal_s"]
            np.savez_compressed(O/(name+'.npz'),points=m.points,cells=m.cells,widths=m.widths,velocity=u,pressure=p,temperature=T,r=r,z=z,sectionPoints=m.section['points'],quads=m.section['quads'],tri=m.section['tri'])
            prog.save(O/(name+'_progress.csv'))
    except Exception as ex:row['error']=str(ex)
    if prog is not None:prog.save(O/(name+'_progress.csv'))
    if "gradientRelativeL2" in row:
        row["gates"]={k:bool(v) for k,v in dict(mass=row["massError"]<2e-6,gradient=row["gradientRelativeL2"]<.01,energy=row["energyError"]<.001,minimum=row["minimumRise_K"]>=-.001,backflow=row["outletBackflowFraction"]<1e-5).items()}
        row["physicalPassed"]=all(row["gates"].values())
    row['elapsed_s']=time.perf_counter()-start
    (O/(name+'.json')).write_text(json.dumps(row,indent=2,default=float));print("RESULT",name,row,flush=True)
    if 'error' in row:raise RuntimeError(row['error'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--dim',type=int,choices=[2,3],required=True);p.add_argument('--nr',type=int,default=4);p.add_argument('--nz',type=int,default=6);p.add_argument('--nt',type=int,default=8);p.add_argument('--stretch',type=float,default=2.5);p.add_argument('--grad-div',type=float,default=0);p.add_argument('--pseudo',type=int,default=6);p.add_argument('--method',default='lu');p.add_argument('--outlet-extension',type=float,default=0.,help='Separate diagnostic geometry; fully heated added downstream length in m');p.add_argument('--tag',default='');run(p.parse_args())
