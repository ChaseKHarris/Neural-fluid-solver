"""Targeted, conforming swept prism strategy for isolated wrapped pins.

Mesh policy is separate from geometry, mesh storage, plotting and CFD.
The support rings are stationary for bundles and rotate rigidly for one
centered pin. Shape and size are verified separately from flow convergence.
"""
from dataclasses import dataclass, field
from itertools import product
from time import perf_counter
import numpy as np
import shapely as sh
from numericalResearch.geometry import Domain
from numericalResearch.geometry.domainProfiles import bundleProfile
from .mesh import PrismMesh, SectionMesh
from .topology import simplexTopology
from .quality import elementQuality, prismQuality
from .qualityCore import qualityCore
from .prisms import buildPrismMesh
from .inflation import InflationZone
from .radialPrisms import _radialProfile
from .targetedSizing import AngularDistribution, GapGrading, WakeSizing, CoreGuideField
from .targetedRing import TargetedRing
from .metricQuality import metricPrismQuality, metricSummary, sweptMetricBasis


@dataclass(frozen=True)
class TargetMeshQuality:
    """Mesh-only acceptance: positivity + independent distortion/metric gates."""
    minimumMetricQuality: float=.08
    minimumScaledJacobian: float=.08
    maximumSkewness: float=.985
    maxWallResidual: float=75e-6

    def __post_init__(self):
        if not 0<self.minimumMetricQuality<=1 or not 0<self.minimumScaledJacobian<=1 or not 0<self.maximumSkewness<1 or self.maxWallResidual<=0:
            raise ValueError("Invalid target mesh quality policy")

    def accepts(self,summary: dict,wallResidual: float) -> bool:
        return bool(summary["minimumDeterminant"]["min"]>0 and
                    summary["metricQuality"]["min"]>=self.minimumMetricQuality and
                    summary["scaledJacobian"]["min"]>=self.minimumScaledJacobian and
                    summary["skewness"]["max"]<=self.maximumSkewness and wallResidual<=self.maxWallResidual)


@dataclass(frozen=True)
class TargetedSweepSettings:
    """Independent resolution controls, compatible with Model.generateMesh."""
    gapTarget: int=6
    angularPoints: int=80
    axialSpacing: float=.0008
    coreSpacing: float=.001
    coreSizeFactor: float=2.5
    pinInflationThickness: float=.00012
    wireInflationThickness: float=.00005
    inflationLayers: int=3
    chordTolerance: float=20e-6
    angular: AngularDistribution=field(default_factory=AngularDistribution)
    grading: GapGrading=field(default_factory=GapGrading)
    wake: WakeSizing=field(default_factory=WakeSizing)
    quality: TargetMeshQuality=field(default_factory=TargetMeshQuality)
    maxElements: int=900_000

    def __post_init__(self):
        if self.gapTarget<2 or self.angularPoints<24 or self.inflationLayers<1 or self.maxElements<1:
            raise ValueError("Invalid target resolution")
        if not np.isfinite([self.axialSpacing,self.coreSpacing,self.coreSizeFactor,self.pinInflationThickness,self.wireInflationThickness,self.chordTolerance]).all() or min(self.axialSpacing,self.coreSpacing,self.pinInflationThickness,self.wireInflationThickness,self.chordTolerance)<=0 or self.coreSizeFactor<1:
            raise ValueError("Invalid target lengths")

    def generate(self,geometry: Domain) -> PrismMesh:
        return TargetedSweepMesher(self).generate(geometry)


class TargetedSweepMesher:
    def __init__(self,settings: TargetedSweepSettings):
        self.settings=settings

    @staticmethod
    def _phases(pin,z):
        return np.array([pin.wire.angle(float(a))-pin.wire.angle(0.) for a in z]) if pin.wire else np.zeros(len(z))

    def _zones(self,pin):
        s=self.settings
        result=[InflationZone.fromThickness(pin.name,s.pinInflationThickness,s.inflationLayers,s.grading.growth)]
        if pin.wire:result.append(InflationZone.fromThickness(pin.wire.name,s.wireInflationThickness,s.inflationLayers,s.grading.growth))
        return tuple(result)

    def _plan(self,pin,g,limit,rigid):
        s=self.settings; profile=_radialProfile(pin,0.,s.chordTolerance); zones=self._zones(pin)
        rows=max(s.gapTarget if rigid else int(np.ceil(s.gapTarget/2))+s.inflationLayers,
                 s.inflationLayers+2)
        rows+=rows%2  # wire-tip direction is present in the reference wall row
        reach=pin.radius+(pin.wire.protrusion if pin.wire else 0.)
        if limit<=reach:raise ValueError("No isolated support neighborhood")
        phases=np.zeros(1) if rigid else self._phases(pin,np.linspace(0.,g.length,65))
        best=None; audit=[]
        # Candidate generation does not enforce the isotropic 0.30 criterion
        # inside a thin, deliberately anisotropic wall layer.
        for N in sorted(set(int(np.ceil(s.angularPoints*f/8))*8 for f in (1,1.25,1.5,2))):
            radius=limit if rigid else min(reach+.65*(limit-reach),limit/(1+.55*2*np.pi/N))
            if radius<=reach:continue
            for nr in (rows,rows+2):
                plan=TargetedRing(pin,profile,radius,N,nr,zones,s.angular,s.grading,s.chordTolerance,rigid=rigid)
                base,target,_=plan.geometry(phases)
                # Resolve the actual curved wall before spending cells on
                # the gap. Check the wall chord midpoints at every design phase.
                solid=pin.solidSection(0.,s.chordTolerance)
                wall=base[:,0]
                mid=(wall+np.roll(wall,-1,axis=1))/2-np.asarray(pin.center)
                cp,ss=np.cos(phases)[:,None],np.sin(phases)[:,None]
                local=np.stack((cp*mid[...,0]+ss*mid[...,1],-ss*mid[...,0]+cp*mid[...,1]),axis=-1)+pin.center
                chordError=float(sh.distance(sh.points(local.reshape(-1,2)),solid.boundary).max())
                if chordError>.8*s.quality.maxWallResidual:
                    audit.append(dict(angularPoints=N,radialRows=nr,normalBlend=None,minTriangleQuality=None,wallChordError=chordError,valid=False))
                    continue
                tri=plan.triangles(np.arange((nr+1)*N).reshape(nr+1,N))
                for blend in (1.,.75,.5,.25):
                    xy=base+blend*(target-base)
                    # No fallback to a zero-normal-offset strategy.
                    qmin=min(float(elementQuality(x.reshape(-1,2),tri)["quality"].min()) for x in xy)
                    positive=qmin>0
                    if positive:
                        # Reject actual interior nodes entering the faceted solid.
                        solid=pin.solidSection(0.,s.chordTolerance)
                        for p,phase in zip(xy,phases):
                            c,ss=np.cos(phase),np.sin(phase)
                            interior=(p[1:].reshape(-1,2)-pin.center)@np.array([[c,-ss],[ss,c]])+pin.center
                            if np.any(sh.contains_xy(solid,*interior.T)):positive=False;break
                    audit.append(dict(angularPoints=N,radialRows=nr,normalBlend=blend,minTriangleQuality=qmin,wallChordError=chordError,valid=bool(positive)))
                    if not positive or qmin<.025:continue
                    score=N*nr*(1+3*(1-blend))*(1+.02/max(qmin,.025))
                    if best is None or score<best[0]:
                        plan.blend=blend;best=(score,plan)
                    break
            if best is not None and best[1].blend>=.75:break
        if best is None:raise RuntimeError(f"No positive targeted ring for {pin.name}; {len(audit)} candidates")
        return best[1],audit

    def _metricTargets(self,mesh,plans,blocks,coreCount):
        """Prescribed design scales, not an edge-length fit to the generated mesh.

        Ring cells use requested normal layer thickness and local angular
        target spacing; remaining gap rows use nominal radial extent per row.
        The normal basis is obtained from the analytic contour ray, not the
        element's edges. Stationary core uses an isotropic transverse target.
        """
        s=self.settings; z=np.asarray(mesh.metrics["axialPlaneCoordinates"])
        nz=len(z)-1; ntri=mesh.cellCount//nz
        center=mesh.points[mesh.cells].mean(axis=1)
        axes=np.broadcast_to(np.eye(3),(mesh.cellCount,3,3)).copy()
        spacing=np.broadcast_to([s.coreSpacing*s.coreSizeFactor,s.coreSpacing*s.coreSizeFactor,s.axialSpacing],
                                (mesh.cellCount,3)).copy()
        zmid=(z[:-1]+z[1:])/2
        for plan,start,stop in blocks:
            ids=np.arange(start*nz,stop*nz)
            p=center[ids,:2]-plan.pin.center
            theta=np.arctan2(p[:,1],p[:,0])
            phase=self._phases(plan.pin,zmid)[np.arange(len(ids))%nz]
            # _wall accepts arbitrary broadcast-compatible coordinate arrays.
            r,_,normal,tags=plan._wall(theta,phase)
            strip=np.repeat(np.arange(plan.rows),2*plan.count*nz)
            gap=plan.radius-r
            L=plan.inflationLayers
            near=strip<L
            er=np.column_stack((np.cos(theta),np.sin(theta)))
            et=np.column_stack((-np.sin(theta),np.cos(theta)))
            radialPosition=np.linalg.norm(p,axis=1)
            normalSize=gap/plan.rows
            H=np.full(len(ids),0.)
            for zone in plan.zones:
                selected=tags==zone.surface
                j=np.minimum(strip,zone.layers-1)
                target=zone.firstHeight*zone.growth**j
                normalSize=np.where(selected&near,target,normalSize)
                H=np.where(selected,zone.distances[-1],H)
            # Gap rows have their own radial length scale and a less
            # aggressive metric than the wall-normal blocks.
            offsets=plan.grading.fractions(plan.rows-L,plan.rigid)
            k=np.clip(strip-L,0,len(offsets)-2)
            normalSize=np.where(near,normalSize,np.maximum(gap-H,.05*gap)*(offsets[k+1]-offsets[k]))
            origin=plan.pin.wire.angle(0.) if plan.pin.wire else 0.
            hand=plan.pin.wire.handedness if plan.pin.wire else 1
            kappa=hand*2*np.pi/plan.pin.wire.pitchLength if plan.pin.wire else 0.
            # Wall-normal basis must follow the 3D screw surface, not just
            # the XY polygon normal. A thin layer may legitimately translate
            # by many layer heights between axial stations.
            n2=np.where(near[:,None],normal,er)
            derivative=plan.angular.derivative(theta,phase+origin,hand)
            taper=np.clip((strip-L+.5)/(plan.rows-L),0.,1.)
            thetaRate=np.full(len(ids),kappa) if plan.rigid else kappa*(1-derivative)*(1-taper)
            # At constant local ray: r_theta=-r*n·e_theta/(n·e_r).
            dotR=np.maximum(np.sum(normal*er,axis=1),.12)
            rTheta=-r*np.sum(normal*et,axis=1)/dotR
            radialRate=rTheta*(thetaRate-kappa)*(1-taper)
            sweepRate=radialRate[:,None]*er+(radialPosition*thetaRate)[:,None]*et
            basis,nscale,zscale=sweptMetricBasis(n2,sweepRate)
            axes[ids]=basis
            spacing[ids,0]=np.maximum(normalSize/nscale,1e-8)
            angularScale=np.where(plan.rigid,derivative,derivative+(1-derivative)*taper)
            arcFactor=np.where(near,1/dotR,1.)
            tang=2*np.pi/plan.count*radialPosition*angularScale*arcFactor
            spacing[ids,1]=np.maximum(tang,1e-8)
            spacing[ids,2]=s.axialSpacing*zscale
        return axes,spacing

    def generate(self,geometry: Domain) -> PrismMesh:
        s=self.settings; g=bundleProfile(geometry)
        if any(p.wire is None or p.wire.secondaryJunctionFill for p in g.pins):
            raise ValueError("Targeted sweep currently requires isolated wrapped pins")
        rigid=len(g.pins)==1 and g.duct.shape=="circle" and np.linalg.norm(g.pins[0].center)<1e-12
        centers=np.array([p.center for p in g.pins]); duct=g.duct.section(s.chordTolerance)
        plans=[]; audits={}
        for i,p in enumerate(g.pins):
            dist=np.linalg.norm(centers-centers[i],axis=1);dist[i]=np.inf
            limit=g.duct.size if rigid else min(dist.min()/2,duct.boundary.distance(sh.Point(p.center)))
            plan,audit=self._plan(p,g,limit,rigid);plans.append(plan);audits[p.name]=audit
        guides=None
        if rigid:
            points=np.empty((0,2));core=np.empty((0,3),int);outerIds=[]
            coreStats=dict(targetMet=True,minimumQuality=None)
        else:
            rings=[p.coords([0.])[0,-1] for p in plans]
            guides=CoreGuideField(g,s.coreSpacing,s.gapTarget,s.wake,s.chordTolerance)
            points,core,outerIds,coreStats=qualityCore(duct,rings,s.coreSpacing*s.coreSizeFactor,
                s.coreSpacing,.28,3,1.5,targetField=guides,maxPasses=8)
        triParts=[core];blocks=[];metricBlocks=[];start=len(core)
        for i,plan in enumerate(plans):
            nr=plan.rows+1 if rigid else plan.rows
            ids=np.arange(len(points),len(points)+nr*plan.count).reshape(nr,plan.count)
            points=np.vstack((points,np.zeros((ids.size,2))))
            if not rigid:ids=np.vstack((ids,outerIds[i]))
            t=plan.triangles(ids);triParts.append(t);blocks.append((plan,ids))
            metricBlocks.append((plan,start,start+len(t)));start+=len(t)
        tri=np.vstack(triParts);n=len(points);wedge=np.column_stack((tri,tri+n))
        bd,_,_,nc=simplexTopology(tri,n)
        if nc!=1:raise RuntimeError("Disconnected targeted section")
        def sectionsAt(z):
            z=np.asarray(z); xy=np.repeat(points[None],len(z),axis=0)
            for plan,ids in blocks:
                phase=self._phases(plan.pin,z)
                if rigid:
                    ref=plan.coords([0.])[0];c,ss=np.cos(phase),np.sin(phase)
                    coord=np.stack((c[:,None,None]*ref[...,0]-ss[:,None,None]*ref[...,1],
                                    ss[:,None,None]*ref[...,0]+c[:,None,None]*ref[...,1]),axis=-1)
                    xy[:,ids.ravel()]=coord.reshape(len(z),-1,2)
                else:
                    coord=plan.coords(phase)
                    xy[:,ids[:-1].ravel()]=coord[:,:-1].reshape(len(z),-1,2)
            return np.concatenate((xy,np.broadcast_to(z[:,None,None],(len(z),n,1))),axis=2)
        # Axial refinement only to meet physical positivity and sampled
        # nonorthogonality. Thin cells do not force isotropic axial spacing.
        minimum=int(np.ceil(g.length/s.axialSpacing)); audit=[];best=None
        for count in sorted(set(int(np.ceil(minimum*f)) for f in (1.,1.5,2.,3.,4.))):
            if len(tri)*count>s.maxElements:continue
            z=np.linspace(0.,g.length,count+1);sections=sectionsAt(z)
            if any(np.any(elementQuality(a[:,:2],tri)["measure"]<=0) for a in sections):
                audit.append(dict(intervals=count,positive=False));continue
            # Complete interval check, no phase sampling for acceptance.
            minimumJ=np.inf;minSJ=1.;minQ=1.
            for a,b in zip(sections[:-1],sections[1:]):
                q=prismQuality(np.vstack((a,b)),wedge)
                minimumJ=min(minimumJ,float(q["minimumDeterminant"].min()))
                minSJ=min(minSJ,float(q["scaledJacobian"].min()))
                minQ=min(minQ,float(q["quality"].min()))
            audit.append(dict(intervals=count,minimumJacobian=minimumJ,minimumScaledJacobian=minSJ,minimumQuality=minQ,positive=bool(minimumJ>0)))
            if minimumJ>0:
                if best is None or minSJ>best[0]:best=(minSJ,z,sections)
                if minSJ>=s.quality.minimumScaledJacobian:best=(minSJ,z,sections);break
        if best is None:raise RuntimeError(f"No positive swept candidate within budget: {audit}")
        _,z,sections=best
        _,tags=g.clearance(sections[0][bd].mean(axis=1))
        inflation=[]
        for plan in plans:inflation.extend(plan.stats([0.] if rigid else self._phases(plan.pin,z[::max(1,len(z)//9)])))
        section=SectionMesh(0.,sections[0][:,:2],tri,bd,
            dict(inflationZones=inflation,coreElements=len(core),minimumTriangleQuality=float(elementQuality(sections[0][:,:2],tri)["quality"].min())))
        section.bindSurfaces(g.components,{c.name:bd[tags==c.name] for c in g.components},approximate=True)
        mesh=buildPrismMesh(g,section,sections.reshape(-1,3),z,0.,dynamicWallTags=not rigid)
        mesh.bindDomain(geometry)
        axes,spacing=self._metricTargets(mesh,plans,metricBlocks,len(core))
        values=metricPrismQuality(mesh.points,mesh.cells,axes,spacing)
        summary=metricSummary(values)
        mesh.targetQualityValues=values
        mesh.targetMetricAxes=axes;mesh.targetMetricSpacing=spacing
        mesh.metrics.update(targetMeshQuality=summary,qualityTargetMet=s.quality.accepts(summary,mesh.metrics["wallCentroidResidualMax"]),
            gapTarget=s.gapTarget,coreSizeFactor=s.coreSizeFactor,coreQuality=coreStats,
            boundaryLayerQualified=False,targetedMesh=True,
            ringDesign=[dict(pin=p.pin.name,angularPoints=p.count,radialRows=p.rows,supportRadius=p.radius,
                normalBlend=p.blend,wireBias=s.angular.wireBias,wakeBias=s.angular.wakeBias) for p in plans],
            ringSearch=audits,axialQualitySearch=audit,
            geometryRefinement="nested patch-specific offset contours and aligned columns; rigid screw sweep" if rigid else "nested phase-dependent patch offsets; stationary guided core",
            wakeGuidePaths=[] if guides is None else guides.wakePaths,
            gapGuidePaths=[] if guides is None else guides.gapPaths)
        return mesh
