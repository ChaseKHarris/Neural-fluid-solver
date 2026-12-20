"""Benchmark 003 steady mixed volume vs independent meridional Q2/Q1 reference."""
import argparse,json,time
from dataclasses import replace
from pathlib import Path
import numpy as np
from numericalResearch.meshing.quadraticStep import steppedQuadraticMesh,steppedPartitions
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
from numericalResearch.diagnostics.steppedInterpolation import interpolateStep, warmStartAngular, warmStartNestedRadial, warmStartNestedCorner
from numericalResearch.solvers.blockSchur import SchurSettings
from numericalResearch.solvers.rotationalOrbit import RotationalOrbitReducer,spillQuadratureBacking
from numericalResearch.solvers.allAngular import AllAngularReducer
from numericalResearch.materials import Water
H=Path(__file__).resolve().parent;O=H/'results';O.mkdir(exist_ok=True)
a,c,b,z0,z1,L=.00762,.01016,.0127,.01016,.01524,.0254
U,rho,mu,k,cp,q,Tin=.05,1000.,.001,.6,4180.,20000.,293.15
Q=U*np.pi*(b*b-a*a);gamma=8*mu*U/(a*a+b*b-(b*b-a*a)/np.log(b/a))
def velocity(r):
    return gamma/(4*mu)*(b*b-r*r-(b*b-a*a)*np.log(b/r)/np.log(b/a))
def shear(r):return gamma/4*(-2*r+(b*b-a*a)/(r*np.log(b/a)))
def metrics(rules,u,p,T):
    area={};flux={};enth={};pressure={};wall=0.;power=0.;cond=0.;condIn=0.;condOut=0.;err=0.;wg=0.;wallPeak=-np.inf;outletBackflow=0.;outletForward=0.;cornerErr=0.;cornerArea=0.;outerErr=0.;outerArea=0.
    cornerEdges=np.array([0.,1e-6,1e-5,2.5e-5,1e-4]);cornerTerms=np.zeros((2,4));cornerAreas=np.zeros((2,4))
    for ids,pi,N,G,P,x,A,tag in rules:
        da=np.linalg.norm(A);v=(N@u[ids])@A;t=N@T[ids];g=(T[ids]@G)@A/da
        area[tag]=area.get(tag,0)+da;flux[tag]=flux.get(tag,0)+v;enth[tag]=enth.get(tag,0)+v*t;pressure[tag]=pressure.get(tag,0)+da*(P@p[pi])
        if tag=='inlet':condIn-=k*g*da
        if tag=='outlet':condOut-=k*g*da
        if tag in ('inlet','outlet'):cond-=k*g*da
        if tag=='outlet':
            outletBackflow+=max(0.,-v);outletForward+=max(0.,v)
        if tag in ('heated','pin','stepWall','stepShoulders'):
            wall+=t*da;power+=q*da;err+=(g-q/k)**2*da;wg+=da
            radius=x[0] if len(x)==2 else np.linalg.norm(x[:2])
            distances=(np.hypot(radius-c,x[-1]-z0),np.hypot(radius-c,x[-1]-z1))
            nearest=0 if distances[0]<=distances[1] else 1
            distance=distances[nearest]
            j=np.searchsorted(cornerEdges,distance,side='right')-1
            if 0<=j<4:
                cornerTerms[nearest,j]+=(g-q/k)**2*da
                cornerAreas[nearest,j]+=da
            if distance<.0001:cornerErr+=(g-q/k)**2*da;cornerArea+=da
            else:outerErr+=(g-q/k)**2*da;outerArea+=da
            wallPeak=max(wallPeak,float(np.max(T[ids[abs(N)>1e-12]])))
    adv=rho*cp*(enth['inlet']+enth['outlet'])
    return dict(pressureDrop_Pa=pressure['inlet']/area['inlet']-pressure['outlet']/area['outlet'],peakWallRise_K=wallPeak,wallMeanRise_K=wall/wg,bulkRise_K=enth['outlet']/flux['outlet']-enth['inlet']/flux['inlet'],
                gradientRelativeL2=np.sqrt(err/wg)/(q/k),gradientAwayFromCornerL2=np.sqrt(outerErr/outerArea)/(q/k),cornerGradientErrorFraction=cornerErr/max(err,1e-30),cornerAreaFraction=cornerArea/wg,cornerGradientBands=[dict(shoulder=corner,low_um=float(cornerEdges[j]*1e6),high_um=float(cornerEdges[j+1]*1e6),squaredErrorFraction=float(cornerTerms[i,j]/max(err,1e-30)),areaFraction=float(cornerAreas[i,j]/wg)) for i,corner in enumerate(('upstream','downstream')) for j in range(4)],energyError=abs(adv+cond-power)/power,massError=abs(flux['inlet']+flux['outlet'])/abs(flux['inlet']),
                minimumRise_K=T.min(),outletBackflowFraction=outletBackflow/max(outletForward,1e-30),heatInput_W=power,advectiveHeat_W=adv,conductiveEndHeat_W=cond,conductiveInletHeat_W=condIn,conductiveOutletHeat_W=condOut,signedBoundaryEnergyImbalance_W=adv+cond-power,flow_m3s=-flux['inlet'],heatedArea_m2=wg)
def run(args):
    if args.hydraulic_checkpoint_only and (args.dim!=3 or args.method!='orbit' or args.thermal_replay or args.grad_div or args.check_unaugmented):
        raise ValueError('Hydraulic checkpoint stage requires original full orbit hydraulics')
    global L
    L=.0254+args.outlet_extension
    start=time.perf_counter();prog=None;name=f'{args.dim}d_r{args.nr}_z{args.nz}_t{args.nt}'+args.tag
    row=dict(name=name,dimension=args.dim,nr=args.nr,nz=args.nz,nt=args.nt,stretch=args.stretch,heatFlux=q,length_m=L,outletExtension_m=args.outlet_extension)
    grid=dict(nr=args.nr,nz=args.nz,stretch=args.stretch,radialStretch=args.radial_stretch,axialStretch=args.axial_stretch,downstreamSplit=args.downstream_split,cornerLayers=args.corner_layers,cornerRatio=args.corner_ratio,collarAxialExtra=args.collar_axial_extra,collarFromInlet=args.collar_from_inlet,midOutletFromInlet=args.mid_outlet_from_inlet,shoulderOutletFromInlet=args.shoulder_outlet_from_inlet,outerRadialBias=args.outer_radial_bias,inletShoulderShift=args.inlet_shoulder_shift,inletShoulderWindow=args.inlet_shoulder_window,coldPocketRadius=args.cold_pocket_radius,downstreamCornerRatio=args.downstream_corner_ratio,radialCornerRatio=args.radial_corner_ratio,coldPocketZ=args.cold_pocket_z,secondPocketRadial=args.second_pocket_radial,radialRefineAt=args.radial_refine_at,cornerTipRatio=args.corner_tip_ratio)
    row.update(radialStretch=args.radial_stretch,axialStretch=args.axial_stretch,downstreamSplit=args.downstream_split,initialization=args.initial,linearMethod=args.method,cornerLayers=args.corner_layers,cornerRatio=args.corner_ratio,collarAxialExtra=args.collar_axial_extra,collarFromInlet=args.collar_from_inlet,midOutletFromInlet=args.mid_outlet_from_inlet,shoulderOutletFromInlet=args.shoulder_outlet_from_inlet,outerRadialBias=args.outer_radial_bias,inletShoulderShift=args.inlet_shoulder_shift,inletShoulderWindow=args.inlet_shoulder_window,coldPocketRadius=args.cold_pocket_radius,downstreamCornerRatio=args.downstream_corner_ratio,radialCornerRatio=args.radial_corner_ratio,coldPocketZ=args.cold_pocket_z,secondPocketRadial=args.second_pocket_radial,radialRefineAt=args.radial_refine_at,cornerTipRatio=args.corner_tip_ratio)
    prior=np.load(args.initial) if args.initial else None
    try:
        if args.lifted_flow and not args.thermal_replay:raise ValueError('Lifted flow is a replay diagnostic only')
        if args.thermal_scheme=='conservative-supg-localdiffusion':
            if args.dim!=3 or args.method=='sector':
                raise ValueError('Local diffusion requires original full 3D equations')
        elif (args.thermal_replay or args.thermal_scheme!='conservative-supg') and (not args.thermal_replay or args.dim!=3):
            raise ValueError('Other alternate thermal schemes are 3D replay diagnostics only')
        row.update(thermalScheme=args.thermal_scheme,thermalTauScale=args.thermal_tau_scale)
        if args.dim==2:
            r,z=steppedPartitions(a,c,b,z0,z1,L,**grid)
            row.update(minRadial_um=float(np.diff(r).min()*1e6),minAxial_um=float(np.diff(z).min()*1e6),radialCells=len(r)-1,axialCells=len(z)-1)
            m=AxisymmetricStep(r,z,a,c,b,z0,z1)
            flow=-sum((N@velocity(m.points[ids,0]))*A[1] for ids,pi,N,G,P,x,A,tag in m.faceRules() if tag=='inlet');scale=Q/flow
            row.update(nodes=m.n,cells=len(m.cells),pressureNodes=m.np,setup_s=time.perf_counter()-start)
            row["status"]="mesh-built"
            (O/(name+'.json')).write_text(json.dumps(row,indent=2,default=float))
            print("2D MESH CHECKPOINT",row,flush=True)
            def checkpoint(sol,fraction,residual):
                # Momentum initializer only. Never used by the verification gate.
                restart=O/(name+'_restart.npz')
                temporary=O/(name+'_restart.tmp.npz')
                np.savez_compressed(temporary,points=m.points,cells=m.cells,velocity=sol[:2*m.n].reshape(2,m.n).T,pressure=m.pressureNodes(sol[2*m.n:]*rho),temperature=np.zeros(m.n),r=r,z=z,fraction=fraction,scaledResidual=residual,qualified=False)
                temporary.replace(restart)
            t=time.perf_counter()
            u,p,T,d=m.solve(nu=mu/rho,alpha=k/(rho*cp),rho=rho,cp=cp,k=k,heat=q,Tin=Tin,inlet=lambda r:scale*velocity(r),shear=shear,initial=interpolateStep(prior,m.points) if prior is not None else None,checkpoint=checkpoint)
            row.update(d,solve_s=time.perf_counter()-t,**metrics(m.faceRules(),u,p,T),rmsVelocity_m_s=np.sqrt(np.sum(m.W*np.sum(m.at(u)**2,axis=-1))/m.W.sum()))
            np.savez_compressed(O/(name+'.npz'),points=m.points,cells=m.cells,velocity=u,pressure=m.pressureNodes(p),temperature=T,r=r,z=z)
        else:
            m,r,z=steppedQuadraticMesh(a,c,b,z0,z1,L,nt=args.nt,sector=args.method=="sector",**grid)
            row.update(minRadial_um=float(np.diff(r).min()*1e6),minAxial_um=float(np.diff(z).min()*1e6),radialCells=len(r)-1,axialCells=len(z)-1)
            # Preserve physical mesh metadata before allocating quadrature and
            # sparse assembly, even if the runner is killed by a memory limit.
            row.update(sector=args.method=="sector",nodes=m.nodeCount,cells=m.cellCount,hex24=len(m.hex24),wedge18=len(m.wedge18),meshFingerprint=m.fingerprint(),physicalSurfaces=list(m.surfaceNames),meshSetup_s=time.perf_counter()-start,quadratureCacheLowerBound_bytes=int(m.cellCount*27*(24+24*3+1+9)*8),status="mesh-built")
            (O/(name+'.json')).write_text(json.dumps(row,indent=2,default=float))
            print("MESH CHECKPOINT",row,flush=True)
            scale=1.
            def inlet(x,t=0):
                v=scale*velocity(np.linalg.norm(x[:,:2],axis=1));return np.column_stack((0*v,0*v,v))
            def traction(x,t=0):
                rr=np.linalg.norm(x[:,:2],axis=1);s=shear(rr);return np.column_stack((s[:,None]*x[:,:2]/rr[:,None],np.zeros(len(x))))
            bc={'inlet':Boundary.inlet(inlet,temperature=Tin),'outlet':Boundary.outlet(0.,traction=traction),'duct':Boundary.noSlip()}
            bc.update({tag:Boundary.noSlip(heatFlux=q) for tag in ('pin','stepWall','stepShoulders')})
            prog=SolverProgress(console=True,every=10)
            reducer=ReusedLinearSystems(ReuseSettings(method="lu" if args.method in ("orbit","sector","all-angle") else args.method,reuse=args.reuse,relativeTolerance=1e-9,maxCycles=12,restart=80,schur=SchurSettings(pressureMethod=args.pressure,velocityDropTolerance=.0003,velocityFillFactor=12,pressureDropTolerance=.0003,pressureFillFactor=12)),velocityUnknowns=3*m.nodeCount)
            s=IncompressibleSolver(m,bc,Water(density=rho,viscosity=mu,conductivity=k,specificHeat=cp),
                settings=FlowSettings(quadraticMixedPressure=True,memoryBoundedMomentum=args.memory_bounded_momentum,gradDiv=args.grad_div,tolerance=2e-5,maxIterations=150,relaxation=.7,pseudoIterations=args.pseudo,pseudoTimeStep=.005,pseudoGrowth=1.8,
                conservation=ConservationSettings(massImbalanceTolerance=2e-6),anderson=AndersonSettings(enabled=True,depth=args.anderson_depth)),
                progress=prog,linearReducer=reducer,execution=ExecutionSettings('csr'))
            f=s.fe
            if args.method in ("orbit","sector","all-angle"):
                reducer=(AllAngularReducer if args.method=="all-angle" else RotationalOrbitReducer)(m.points,f.pressureProlongation(),args.nt,sector=args.method=="sector",reuse=args.reuse,projectionRows=args.orbit_projection_rows,spillFullMomentum=args.spill_full_momentum,directFilePack=args.direct_file_pack)
                if args.spill_momentum_blocks and not args.direct_file_pack:raise ValueError('Momentum block spill requires direct full packing')
                reducer.spillMomentumBlocks=args.spill_momentum_blocks
                s.linearReducer=reducer
                if args.spill_quadrature:
                    if args.method not in ('orbit','all-angle') or not args.spill_full_momentum:
                        raise ValueError('Disk quadrature requires disk-backed full orbit momentum')
                    row['diskBackedQuadratureBytes']=spillQuadratureBacking(f)
                    reducer.dormantQuadrature=(f.N,f.G)
                    print('ORBIT_PHASE: static exact N/G disk bytes',row['diskBackedQuadratureBytes'],flush=True)
            scale=(Q/args.nt if args.method=="sector" else Q)/(-sum(float((N@inlet(m.points[ids]))@A) for face in m.faceTopology().faceIds(m.surface('inlet').facets,True) for ids,N,x,A in f.faceRule(face)))
            row.update(sector=args.method=="sector",nodes=m.nodeCount,cells=m.cellCount,hex24=len(m.hex24),wedge18=len(m.wedge18),pressureNodes=f.pressureProlongation().shape[1],minScaledJacobian=float(f.scaledJacobian.min()),setup_s=time.perf_counter()-start,gradDiv=args.grad_div,pseudoIterations=args.pseudo)
            print("MESH",row,flush=True)
            t=time.perf_counter()
            if args.thermal_replay:
                if args.method!='orbit' or args.dim!=3 or not args.initial:
                    raise ValueError("Thermal replay requires archived full-volume orbit hydraulics")
                original=json.loads(Path(args.initial).with_suffix('.json').read_text())
                if original.get('status')!='solved' or not original.get('hydraulicConverged') or original.get('sector'):
                    raise ValueError("Expected a completed full-volume hydraulic solution")
                if m.fingerprint()!=original.get('meshFingerprint'):
                    raise ValueError("Replay mesh fingerprint differs from original")
                for key, actual in dict(points=m.points,cells=m.cells,widths=m.widths,r=r,z=z).items():
                    np.testing.assert_array_equal(prior[key],actual,err_msg=key)
                prog.begin(0,0)
                u,p=prior['velocity'],prior['pressure']
                if u.shape!=(m.nodeCount,3) or p.shape!=(m.nodeCount,) or not (np.isfinite(u).all() and np.isfinite(p).all()):
                    raise ValueError("Invalid archived hydraulics")
                if args.lifted_flow:
                    src=Path(args.lifted_flow)
                    meta=json.loads(src.with_suffix('.json').read_text())
                    if meta.get('status')!='solved' or not meta.get('physicalPassed') or not meta.get('nonlinearUpdate',1.)<1e-9:
                        raise ValueError('Expected independently solved physical 2D reference')
                    rr=np.linalg.norm(m.points[:,:2],axis=1)
                    with np.load(src,allow_pickle=False) as mref:
                        meridional=interpolateStep(mref,np.column_stack((rr,m.points[:,2])))['velocity']
                    lifted=np.column_stack((meridional[:,0,None]*m.points[:,:2]/rr[:,None],meridional[:,1]))
                    ids,values=s.bc.fixed('velocity',0.,s.wallOmega)
                    np.testing.assert_allclose(u[ids],values,rtol=0.,atol=1e-12)
                    row['maxLiftBoundaryProjection_m_s']=float(np.max(np.abs(lifted[ids]-values)))
                    lifted[ids]=values
                    row['liftVelocityNodalL2']=float(np.linalg.norm(lifted-u)/np.linalg.norm(u))
                    u=lifted
                row.update(liftedFlow=bool(args.lifted_flow),flowSource='independent-2d-diagnostic' if args.lifted_flow else 'archived-3d',hydraulic_s=0.,iterations=0,nonlinearUpdate=original['nonlinearUpdate'],hydraulicConverged=not bool(args.lifted_flow),linear=reducer.statistics,thermalReplay=True,diagnosticOnly=True,sourceMeshFingerprint=original['meshFingerprint'],thermalScheme=args.thermal_scheme,thermalTauScale=args.thermal_tau_scale)
            else:
                if prior is None:state=s.initial(velocity=inlet,pressure=lambda x,t:gamma*(L-x[:,2]),temperature=Tin)
                else:
                    if args.corner_warm_interpolation:
                        meta=json.loads(Path(args.initial).with_suffix('.json').read_text())
                        if args.dim!=3 or args.method!='orbit' or args.corner_tip_ratio is None or args.thermal_replay or args.angular_warm_source_nt:
                            raise ValueError('Corner warm start requires independent full-volume corner refinement')
                        if meta.get('status')!='solved' or not meta.get('physicalPassed') or meta.get('sector') or meta.get('nt')!=args.nt:
                            raise ValueError('Corner warm start needs a physically passed full-volume source')
                        for key in ('length_m','heatFlux','thermalScheme','thermalTauScale'):
                            if meta.get(key)!=row.get(key):raise ValueError('Corner source mismatch: '+key)
                        for old,new in ((prior['r'],r),(prior['z'],z)):
                            if len(new)<=len(old) or np.max(np.min(abs(old[:,None]-new[None,:]),axis=1))>1.e-14:
                                raise ValueError('Corner refinement must preserve all existing edges')
                        uv,pp,dist=warmStartNestedCorner(prior['points'],prior['velocity'],prior['pressure'],m.points,args.nt,reducer.scalar.indices)
                        fixed,values=s.bc.fixed('velocity',0.)
                        uv[fixed]=values
                        guess={'pressure':pp}
                        row.update(cornerWarmMaxNearest_m=dist)
                        print('CORNER WARM START: one initial guess per rotational orbit; target BCs regenerated',dist,flush=True)
                    elif args.angular_warm_source_nt:
                        if args.dim!=3 or args.method!='orbit' or ((args.angular_warm_source_nt==args.nt) != (args.axial_warm_interpolation or args.radial_warm_interpolation)) or args.thermal_replay:
                            raise ValueError('Angular warm input is for distinct full-volume counts only')
                        meta=json.loads(Path(args.initial).with_suffix('.json').read_text())
                        if meta.get('status')!='solved' or not meta.get('hydraulicConverged') or meta.get('nt')!=args.angular_warm_source_nt or meta.get('sector'):
                            raise ValueError('Angular warm input requires finite verified source hydraulics')
                        if args.radial_warm_interpolation:
                            if args.axial_warm_interpolation or args.angular_warm_source_nt!=args.nt:
                                raise ValueError('Radial warm transfer must change radial spacing alone')
                            np.testing.assert_allclose(prior['z'],z,rtol=0.,atol=1e-14)
                            old=prior['r']
                            if len(r)<=len(old) or np.max(np.min(abs(old[:,None]-r[None,:]),axis=1))>1e-14:
                                raise ValueError('Expected strictly nested radial refinement')
                        else:
                            np.testing.assert_array_equal(prior['r'],r)
                        if args.axial_warm_interpolation:
                            if prior['z'][0]!=z[0] or prior['z'][-1]!=z[-1] or np.array_equal(prior['z'],z):
                                raise ValueError('Expected a changed axial mesh on identical boundaries')
                            src=prior['points']; srcV=prior['velocity']; srcP=prior['pressure']
                            planes=np.unique(src[:,2]); dest=m.points
                            hi=np.searchsorted(planes,dest[:,2]).clip(0,len(planes)-1)
                            lo=np.where(planes[hi]==dest[:,2],hi,np.maximum(hi-1,0))
                            if not np.all((planes[lo]<=dest[:,2])&(dest[:,2]<=planes[hi])):raise ValueError('Unbracketed warm start')
                            first=dest.copy(); first[:,2]=planes[lo]
                            second=dest.copy(); second[:,2]=planes[hi]
                            uv,pp,dist=warmStartAngular(src,srcV,srcP,first,args.nt,args.nt)
                            uv1,pp1,dist1=warmStartAngular(src,srcV,srcP,second,args.nt,args.nt)
                            f=np.divide(dest[:,2]-first[:,2],second[:,2]-first[:,2],out=np.zeros(len(dest)),where=hi!=lo)
                            uv+=(uv1-uv)*f[:,None]; pp+=(pp1-pp)*f
                            dist=max(dist,dist1)
                            del first,second,src,srcV,srcP,uv1,pp1,planes,hi,lo,f
                        elif args.radial_warm_interpolation:
                            uv,pp,dist=warmStartNestedRadial(prior['points'],prior['velocity'],prior['pressure'],m.points,args.nt,reducer.scalar.indices)
                            print('RADIAL WARM START: one interpolant per complete target orbit',flush=True)
                        else:
                            np.testing.assert_array_equal(prior['z'],z)
                            uv,pp,dist=warmStartAngular(prior['points'],prior['velocity'],prior['pressure'],m.points,args.angular_warm_source_nt,args.nt)
                        fixed,values=s.bc.fixed('velocity',0.)
                        uv[fixed]=values
                        guess={'pressure':pp}
                        row.update(angularWarmStartSourceNt=args.angular_warm_source_nt,angularWarmMaxNearest_m=dist)
                        print('ANGULAR WARM START: transferred only initial guess; regenerated target BCs',dist,flush=True)
                    elif prior['points'].shape[1]==3:
                        if str(args.initial).endswith('_restart.npz'):
                            for key,actual in dict(points=m.points,cells=m.cells,widths=m.widths,r=r,z=z).items():
                                np.testing.assert_array_equal(prior[key],actual,err_msg=key)
                            if not bool(prior['hydraulicConverged']) or bool(prior['qualified']):
                                raise ValueError('Expected a hydraulic-only restart checkpoint')
                            print('Verified exact same-mesh hydraulic checkpoint; rerunning original hydraulic gates',flush=True)
                        elif not np.allclose(prior['points'],m.points):raise ValueError("3D warm start must match mesh")
                        uv=prior['velocity'];guess={'pressure':prior['pressure']}
                    else:
                        rr=np.linalg.norm(m.points[:,:2],axis=1);guess=interpolateStep(prior,np.column_stack((rr,m.points[:,2])))
                        uv=np.column_stack((guess['velocity'][:,0,None]*m.points[:,:2]/rr[:,None],guess['velocity'][:,1]))
                    state=s.initial(velocity=uv,pressure=guess['pressure'],temperature=Tin)
                prog.begin(0,0);it=FlowIteration(s,state,None,None);fields,n,ok,update,_=it.solve(np.zeros((m.nodeCount,3)),0.)
                row.update(hydraulic_s=time.perf_counter()-t,iterations=n,nonlinearUpdate=update,hydraulicConverged=bool(ok),linear=reducer.statistics)
                if not ok:raise RuntimeError("3D nonlinear/mass gate failed")
                u,p=fields['velocity'],fields['pressure']
                # Preserve a same-mesh momentum initializer even when scalar
                # assembly/solve fails. Never a temperature or verification NPZ.
                restart=O/(name+'_restart.npz');temporary=O/(name+'_restart.tmp.npz')
                np.savez_compressed(temporary,points=m.points,cells=m.cells,widths=m.widths,velocity=u,pressure=p,r=r,z=z,qualified=False,hydraulicConverged=bool(ok))
                temporary.replace(restart)
                if args.hydraulic_checkpoint_only:
                    row.update(status='hydraulic-checkpoint',elapsed_s= time.perf_counter()-start)
                    prog.save(O/(name+'_progress.csv'))
                (O/(name+'.json')).write_text(json.dumps(row,indent=2,default=float))
                if args.hydraulic_checkpoint_only:
                    print('HYDRAULIC CHECKPOINT',name,row,flush=True)
                    return
            if args.check_unaugmented:
                if args.thermal_replay or not args.grad_div or args.method!='orbit':
                    raise ValueError('Unaugmented map check requires a full-volume stabilized flow solve')
                # The consistent grad-div term vanishes for divergence-free exact
                # flow. Separately probe the original DISCRETE map without it.
                settings=s.settings
                try:
                    s.settings=replace(settings,gradDiv=0.,maxIterations=1,pseudoIterations=0,
                                       anderson=AndersonSettings(enabled=False))
                    check=FlowIteration(s,s.initial(velocity=u,pressure=p,temperature=Tin),None,None)
                    _,_,origOK,origUpdate,_=check.solve(np.zeros((m.nodeCount,3)),0.)
                    row.update(unaugmentedMapUpdate=origUpdate,unaugmentedMapPassed=bool(origOK),
                               diagnosticOnly=not bool(origOK))
                    print("UNAugmented momentum map",origUpdate,origOK,flush=True)
                finally:
                    s.settings=settings
            if args.thermal_replay or args.check_unaugmented:
                div=np.trace(f.grad(u),axis1=-2,axis2=-1)
                row['divergenceRms_per_s']=float(np.sqrt(np.sum(f.W*div**2)/np.sum(f.W)))
                row['meanSignedDivergence_per_s']=float(np.sum(f.W*div)/np.sum(f.W))
                del div
            t=time.perf_counter();T,d=steadyEnergy(s,u,scheme=args.thermal_scheme,tauScale=args.thermal_tau_scale,linearReducer=reducer if args.method in ("orbit","sector","all-angle") else None);T=T-Tin
            if args.thermal_scheme=='conservative-supg-localdiffusion' and not args.thermal_replay:
                if not d['localDiffusion']['targetMet']:
                    raise RuntimeError('Local diffusion activation target not attained; no qualified solution')
            if args.thermal_replay and not args.lifted_flow and args.thermal_scheme=='conservative-supg':
                row['baselineMaxAbs_K']=float(np.max(np.abs(T-prior['temperature'])))
                print(f'THERMAL_REPLAY: tau scale={args.thermal_tau_scale:g}; archived baseline max difference {row["baselineMaxAbs_K"]:.12g} K',flush=True)
                if args.thermal_tau_scale == 1.:
                    np.testing.assert_allclose(T,prior['temperature'],rtol=0.,atol=1e-7)
            def rules():
                for tag in m.surfaceNames:
                    if tag in m.periodicSurfaceNames:continue
                    for fi in m.faceTopology().faceIds(m.surface(tag).facets,True):
                        for ids,N,x,A,G in f.faceRule(fi,derivatives=True):yield ids,ids,N,G,N,x,A*(args.nt if args.method=="sector" else 1),tag
            if args.method=="sector":d["inletReactionHeat_W"]*=args.nt
            row.update(thermal_s=time.perf_counter()-t,**d,**metrics(rules(),u,p,T),rmsVelocity_m_s=np.sqrt(np.sum(f.W*np.sum(f.at(u)**2,axis=-1))/f.W.sum()))
            if args.downstream_corner_ratio is not None or args.radial_corner_ratio is not None:
                # Diagnostic only: re-integrate unchanged downstream heated
                # faces that touch the corner neighborhood. The original
                # three-point evaluation alone feeds the standard gate.
                audit={}
                for order in (3,5):
                    err=area=0.; nface=0
                    for tag in ('pin','stepWall','stepShoulders'):
                        for fi in m.faceTopology().faceIds(m.surface(tag).facets,True):
                            xx=m.points[f.topology.faces[fi]]
                            rad=np.linalg.norm(xx[:,:2],axis=1)
                            if np.hypot(rad-c,xx[:,2]-z1).min()>1e-4:continue
                            nface+=1
                            for ids,N,x,A,G in f.faceRule(fi,derivatives=True,order=order):
                                da=np.linalg.norm(A)
                                g=(T[ids]@G)@A/da
                                err+=(g-q/k)**2*da;area+=da
                    audit[str(order)]=dict(faces=nface,area_m2=area,integratedGradientSquaredError=err,gradientL2=float(np.sqrt(err/area)/(q/k)))
                row['downstreamFaceQuadratureAudit']=audit
            if args.thermal_replay and d.get('conservativeTransport'):
                row['signedDiscreteEnergyImbalance_W']=d['discreteBoundaryAdvection_W']+d['inletReactionHeat_W']-d['sourceLoad_W']
                row['reactionVsBoundaryConduction_W']=d['inletReactionHeat_W']-row['conductiveEndHeat_W']
            row["solve_s"]=row["hydraulic_s"]+row["thermal_s"]
            np.savez_compressed(O/(name+'.npz'),points=m.points,cells=m.cells,widths=m.widths,velocity=u,pressure=p,temperature=T,r=r,z=z,sectionPoints=m.section['points'],quads=m.section['quads'],tri=m.section['tri'])
            prog.save(O/(name+'_progress.csv'))
    except Exception as ex:row['error']=str(ex)
    if prog is not None:prog.save(O/(name+'_progress.csv'))
    if "gradientRelativeL2" in row:
        row["gates"]={k:bool(v) for k,v in dict(mass=row["massError"]<2e-6,gradient=row["gradientRelativeL2"]<.01,energy=row["energyError"]<.001,minimum=row["minimumRise_K"]>=-.001,backflow=row["outletBackflowFraction"]<1e-5).items()}
        row["physicalPassed"]=all(row["gates"].values())
    row['status']='failed' if 'error' in row else 'solved'
    row['elapsed_s']=time.perf_counter()-start
    (O/(name+'.json')).write_text(json.dumps(row,indent=2,default=float));print("RESULT",name,row,flush=True)
    if 'error' in row:raise RuntimeError(row['error'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--dim',type=int,choices=[2,3],required=True);p.add_argument('--nr',type=int,default=4);p.add_argument('--nz',type=int,default=6);p.add_argument('--nt',type=int,default=8);p.add_argument('--stretch',type=float,default=2.5);p.add_argument('--check-unaugmented',action='store_true');p.add_argument('--grad-div',type=float,default=0);p.add_argument('--pseudo',type=int,default=0);p.add_argument('--anderson-depth',type=int,default=8);p.add_argument('--method',default='lu');p.add_argument('--initial');p.add_argument('--reuse',action='store_true');p.add_argument('--pressure',choices=['ilu','amg'],default='ilu');p.add_argument('--radial-stretch',type=float);p.add_argument('--axial-stretch',type=float);p.add_argument('--downstream-split',type=float);p.add_argument('--corner-layers',type=int,default=0);p.add_argument('--corner-ratio',type=float,default=.25);p.add_argument('--corner-tip-ratio',type=float,help='Split the smallest existing corner cell at this fraction without removing edges.');p.add_argument('--collar-axial-extra',type=int,default=0,help='Move this many far-outlet elements to the collar while preserving total axial cell count.');p.add_argument('--collar-from-inlet',type=int,default=0,help='Transfer upstream cells to the collar without changing the outlet mesh.');p.add_argument('--mid-outlet-from-inlet',type=int,default=0,help='Move inlet cells into the 14.6-mm development window after the outlet split.');p.add_argument('--shoulder-outlet-from-inlet',type=int,default=0,help='Move inlet cells to the first 4.76 mm downstream of the shoulder.');p.add_argument('--outer-radial-bias',type=float,default=0.,help='Bias interior expanded-annulus radial nodes toward the step.');p.add_argument('--lifted-flow',help='Read independent 2D velocity for a non-qualifying frozen thermal diagnostic.');p.add_argument('--thermal-replay',action='store_true');p.add_argument('--thermal-scheme',choices=['conservative-supg','conservative-supg-rz','conservative-galerkin','conservative-supg-localdiffusion'],default='conservative-supg');p.add_argument('--inlet-shoulder-shift',type=int,default=0,help='Reallocate middle-inlet planes near the upstream step without changing downstream spacing.');p.add_argument('--memory-bounded-momentum',action='store_true');p.add_argument('--spill-quadrature',action='store_true');p.add_argument('--spill-full-momentum',action='store_true');p.add_argument('--orbit-projection-rows',type=int,default=16384);p.add_argument('--inlet-shoulder-window',type=float,default=.00216,help='Width in metres of the upstream step refinement window.');p.add_argument('--cold-pocket-radius',type=float,help='Refine both cells beside measured pocket radius; preserve total radial count.');p.add_argument('--downstream-corner-ratio',type=float,help='Override only the axial corner ratio on both sides of the downstream step.');p.add_argument('--radial-corner-ratio',type=float,help='Override only the nested step radial grading.');p.add_argument('--cold-pocket-z',type=float,help='Trisect one collar cell at measured cold spot using two upstream planes.');p.add_argument('--second-pocket-radial',action='store_true',help='Bisect the larger outward radial neighbor of measured pocket.');p.add_argument('--pocket-inboard',dest='second_pocket_radial',action='store_const',const='inboard',help='Bisect the steep thermal-front cell inside the measured cold radius.');p.add_argument('--radial-refine-at',type=float,help='Bisect cells adjoining an interior radial edge without removing any edges.');p.add_argument('--radial-warm-interpolation',action='store_true',help='Transfer nearby nodes on a strictly nested radial grid.');p.add_argument('--thermal-tau-scale',type=float,default=1.);p.add_argument('--spill-momentum-blocks',action='store_true');p.add_argument('--direct-file-pack',action='store_true');p.add_argument('--hydraulic-checkpoint-only',action='store_true');p.add_argument('--axial-warm-interpolation',action='store_true');p.add_argument('--corner-warm-interpolation',action='store_true');p.add_argument('--angular-warm-source-nt',type=int,default=0);p.add_argument('--outlet-extension',type=float,default=.0508,help='Separate diagnostic geometry; fully heated added downstream length in m');p.add_argument('--tag',default='');run(p.parse_args())
