"""Targeted, conforming swept prism strategy for isolated wrapped pins.

Mesh policy is separate from geometry, mesh storage, plotting and CFD.
The support rings are stationary for bundles and rotate rigidly for one
centered pin. Shape and size are verified separately from flow convergence.
"""
from dataclasses import dataclass, field, replace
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
from .ringTransition import RingTransition
from .phaseStrip import PhaseStripTopology
from .metricQuality import metricPrismQuality, metricSummary, sweptMetricBasis
from .triangleAngles import triangleAngles, transverseMetricTriangles, wireRegionMasks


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
    rowStagger: float=.5
    inflationStagger: float=.5
    optimizeStagger: bool=True
    arcStagger: bool=True
    minimumBundleTransitionRows: int=2
    transition: RingTransition=field(default_factory=RingTransition)
    phaseAwareTopology: bool=True
    phaseTopology: PhaseStripTopology=field(default_factory=PhaseStripTopology)

    def __post_init__(self):
        if self.gapTarget<2 or self.angularPoints<24 or self.inflationLayers<1 or self.maxElements<1:
            raise ValueError("Invalid target resolution")
        if not np.isfinite([self.axialSpacing,self.coreSpacing,self.coreSizeFactor,self.pinInflationThickness,self.wireInflationThickness,self.chordTolerance]).all() or min(self.axialSpacing,self.coreSpacing,self.pinInflationThickness,self.wireInflationThickness,self.chordTolerance)<=0 or self.coreSizeFactor<1:
            raise ValueError("Invalid target lengths")
        if self.minimumBundleTransitionRows<2:
            raise ValueError('At least two bundle transition rows required')
        if not 0<=self.rowStagger<=.5 or not 0<=self.inflationStagger<=.5:
            raise ValueError("Stagger must be between zero and half a cell")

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
        if not rigid:rows=max(rows,s.inflationLayers+s.minimumBundleTransitionRows)
        rows+=rows%2  # wire-tip direction is present in the reference wall row
        reach=pin.radius+(pin.wire.protrusion if pin.wire else 0.)
        if limit<=reach:raise ValueError("No isolated support neighborhood")
        phases=np.zeros(1) if rigid else self._phases(pin,np.linspace(0.,g.length,65))
        best=None; audit=[]
        # Candidate generation does not enforce the isotropic 0.30 criterion
        # inside a thin, deliberately anisotropic wall layer.
        counts=sorted(set(int(np.ceil(s.angularPoints*f/8))*8 for f in (1,1.25,1.5,2)))
        for biasScale in ((1.,) if rigid else (1.,.7,.4,.15)):
            angular=replace(s.angular,wireBias=s.angular.wireBias*biasScale,wakeBias=s.angular.wakeBias*biasScale)
            for N in counts:
                radius=limit if rigid else min(reach+.65*(limit-reach),limit/(1+.55*2*np.pi/N))
                if radius<=reach:continue
                for nr in ((rows,rows+2) if rigid else (rows,rows+2,rows+4)):
                    plan=TargetedRing(pin,profile,radius,N,nr,zones,angular,s.grading,s.chordTolerance,rigid=rigid,stagger=s.rowStagger,inflationStagger=s.inflationStagger,arcStagger=s.arcStagger)
                    base,target,_=plan.geometry(phases)
                    solid=pin.solidSection(0.,s.chordTolerance)
                    wall=base[:,0]
                    mid=(wall+np.roll(wall,-1,axis=1))/2-np.asarray(pin.center)
                    cp,ss=np.cos(phases)[:,None],np.sin(phases)[:,None]
                    local=np.stack((cp*mid[...,0]+ss*mid[...,1],-ss*mid[...,0]+cp*mid[...,1]),axis=-1)+pin.center
                    chordError=float(sh.distance(sh.points(local.reshape(-1,2)),solid.boundary).max())
                    if chordError>.8*s.quality.maxWallResidual:
                        audit.append(dict(angularPoints=N,radialRows=nr,biasScale=biasScale,normalBlend=None,minTriangleQuality=None,wallChordError=chordError,valid=False))
                        continue
                    tri=plan.triangles(np.arange((nr+1)*N).reshape(nr+1,N))
                    for blend in (1.,.85,.7,.5,.25):
                        xy=base+blend*(target-base)
                        qmin=min(float(elementQuality(x.reshape(-1,2),tri)["quality"].min()) for x in xy)
                        positive=qmin>0
                        if positive:
                            for p,phase in zip(xy,phases):
                                c,ss=np.cos(phase),np.sin(phase)
                                interior=(p[1:].reshape(-1,2)-pin.center)@np.array([[c,-ss],[ss,c]])+pin.center
                                if np.any(sh.contains_xy(solid,*interior.T)):positive=False;break
                        audit.append(dict(angularPoints=N,radialRows=nr,biasScale=biasScale,normalBlend=blend,minTriangleQuality=qmin,wallChordError=chordError,valid=bool(positive)))
                        # The search floor excludes near-degenerate 2D
                        # triangles, not intentional anisotropic aspect ratio.
                        # All final physical and metric gates are unchanged.
                        if not positive or qmin<.004:continue
                        plan.blend=blend
                        screen=self._sampleRingMetric(plan,g,tri,xy)
                        metric=screen["metricQuality"]
                        audit[-1].update(sampledMetricQuality=metric,sampledScaledJacobian=screen["scaledJacobian"],sampledSkewness=screen["skewness"])
                        if not screen["positive"]:continue
                        score=N*nr*(1+4*(1-blend))*(1+.4*(1-biasScale))*(1+.08/max(metric,.001))
                        # Prefer the candidate meeting the unchanged metric
                        # gate, then the best cell-count/quality compromise.
                        failed=(metric<s.quality.minimumMetricQuality or screen['scaledJacobian']<s.quality.minimumScaledJacobian or screen['skewness']>s.quality.maximumSkewness)
                        key=(failed,score)
                        if best is None or key<best[0]:
                            best=(key,replace(plan))
                        # Retain full-normal candidate when possible; for
                        # a failed metric sample try a less abrupt transition.
                        if not failed:break
                if best is not None and not best[0][0] and best[1].blend>=.85:break
            if best is not None and (not best[0][0] or biasScale<=.4):break
        if best is None:
            if s.optimizeStagger and s.rowStagger>0:
                return TargetedSweepMesher(replace(s,rowStagger=.25,inflationStagger=.25,optimizeStagger=False))._plan(pin,g,limit,rigid)
            validQ=[r["minTriangleQuality"] for r in audit if r["minTriangleQuality"] is not None]
            raise RuntimeError(f"No positive targeted ring for {pin.name}; {len(audit)} candidates; best triangle q={max(validQ,default=-1.):.5g}")
        selected=best[1]
        if s.optimizeStagger:
            selected,comparison=self._chooseStagger(selected,g,phases)
            audit.append(dict(staggerComparison=comparison))
        if not rigid and s.phaseAwareTopology:
            selected,comparison=self._choosePhaseRing(selected,g,phases)
            audit.append(dict(phaseRingComparison=comparison))
        return selected,audit

    def _choosePhaseRing(self,plan,g,phases):
        """Generate pin/wire neighborhoods before building the stationary core.

        Compare the original coordinate policy and new arc maps with fixed
        node counts. Select a single triangulation over the complete phase
        design batch; actual axial slabs are validated again after assembly.
        """
        s=self.settings;quality=s.quality
        ids=np.arange((plan.rows+1)*plan.count).reshape(plan.rows+1,plan.count)
        solid=plan.pin.solidSection(0.,plan.chordTolerance)
        results=[];candidates=[]
        def evaluate(trial,coords,tri):
            vertices=coords.reshape(len(coords),-1,2)[:,tri]
            q,a=s.phaseTopology.quality(vertices)
            split=2*trial.count*trial.inflationLayers
            wall=coords[:,0];mid=(wall+np.roll(wall,-1,axis=1))/2-plan.pin.center
            cp,ss=np.cos(phases)[:,None],np.sin(phases)[:,None]
            local=np.stack((cp*mid[...,0]+ss*mid[...,1],-ss*mid[...,0]+cp*mid[...,1]),axis=-1)+plan.pin.center
            chordError=float(sh.distance(sh.points(local.reshape(-1,2)),solid.boundary).max())
            row=dict(phaseArc=trial.phaseArc,phaseTransition=trial.phaseTransition,normalBlend=trial.blend,
                gapStagger=trial.stagger,inflationStagger=trial.inflationStagger,
                phaseTopology=trial.phaseTriangles is not None,wallChordError=chordError,
                minInflationQuality=float(q[:split].min()),minTransitionQuality=float(q[split:].min()),
                inflationQualityP01=float(np.quantile(q[:split],.01)),transitionQualityP01=float(np.quantile(q[split:],.01)),
                medianTransitionQuality=float(np.median(q[split:])),positive=bool(np.all(a>0)))
            if not row["positive"]:return row
            for xy,phase in zip(coords,phases):
                c,ss=np.cos(phase),np.sin(phase)
                interior=(xy[1:-1].reshape(-1,2)-plan.pin.center)@np.array([[c,-ss],[ss,c]])+plan.pin.center
                if np.any(sh.contains_xy(solid,*interior.T)):
                    row["positive"]=False;return row
            screen=self._sampleRingMetric(trial,g,tri,coords)
            row.update(sampledMetricQuality=screen["metricQuality"],sampledScaledJacobian=screen["scaledJacobian"],
                       sampledSkewness=screen["skewness"],positive=screen["positive"])
            return row
        original=plan.coords(phases);base=evaluate(plan,original,plan.triangles(ids));results.append(base)
        def consider(trial,row):
            if not row["positive"]:return
            failed=(row["sampledMetricQuality"]<quality.minimumMetricQuality or row["sampledScaledJacobian"]<quality.minimumScaledJacobian or
                    row["sampledSkewness"]>quality.maximumSkewness or row["wallChordError"]>quality.maxWallResidual)
            # Prioritize the lower tail in both the inflation and transition
            # neighborhoods. Keep geometry fidelity independent of quality.
            score=2*row["minInflationQuality"]+row["inflationQualityP01"]+2*row["minTransitionQuality"]+row["transitionQualityP01"]+.25*row["medianTransitionQuality"]+row["sampledMetricQuality"]
            candidates.append(((failed,-score),trial,row))
        consider(plan,base)
        variants=[(0.,0.,plan.blend,plan.stagger,plan.inflationStagger),
                  (.5,0.,plan.blend,.5,.5),(1.,0.,plan.blend,.5,.5),
                  (1.,.5,plan.blend,.5,.5),(1.,1.,plan.blend,.5,.5),
                  (1.,.5,1.,.5,.5),(1.,.5,.85,.5,.5)]
        for arc,transition,blend,stagger,wall in variants:
            trial=replace(plan,phaseArc=arc,phaseTransition=transition,phaseTriangles=None,
                          blend=blend,stagger=stagger,inflationStagger=wall)
            coords=trial.coords(phases)
            try:
                tri=s.phaseTopology.rings(coords)
            except RuntimeError as exc:
                results.append(dict(phaseArc=arc,phaseTransition=transition,normalBlend=blend,positive=False,error=str(exc)))
                continue
            trial=replace(trial,phaseTriangles=tri)
            row=evaluate(trial,coords,tri);results.append(row)
            if not row["positive"]:continue
            # A topology change must not materially sacrifice the independent
            # 3D screening metric or wall geometry, unless it passes all gates.
            passed=(row["sampledMetricQuality"]>=quality.minimumMetricQuality and row["sampledScaledJacobian"]>=quality.minimumScaledJacobian and
                    row["sampledSkewness"]<=quality.maximumSkewness and row["wallChordError"]<=quality.maxWallResidual)
            if not passed and base["positive"] and (row["sampledMetricQuality"]<.9*base["sampledMetricQuality"] or
                              row["sampledScaledJacobian"]<.9*base["sampledScaledJacobian"] or
                              row["wallChordError"]>max(quality.maxWallResidual,base["wallChordError"])):
                row["rejectedByScreen"]=True;continue
            consider(trial,row)
        if not candidates:return plan,results
        _,selected,row=min(candidates,key=lambda x:x[0]);row["selected"]=True
        return selected,results

    def _optimizeSweptTransitions(self,sections,blocks,z,audits):
        """Improve the existing *complete* sweep, with no new nodes or cells.

        The original topology and axial discretization are selected before
        relocation. All candidate comparisons use every actual section and
        slab, and the unchanged independent metric. A bad trial cannot
        induce axial subdivision or larger ring counts.
        """
        s=self.settings
        if not (s.transition.iterations or s.transition.contourBlend):return sections
        nz=len(z)-1;dz=float((z[-1]-z[0])/nz)
        for plan,ids in blocks:
            if plan.rigid:continue
            original=sections[:,ids.ravel(),:2].reshape(len(z),*ids.shape,2).copy()
            tri=plan.triangles(np.arange(ids.size).reshape(ids.shape));n=ids.size
            start=2*plan.count*plan.inflationLayers
            shifts=plan.angles[:,0]/(2*np.pi/plan.count)
            fractions=plan.grading.fractions(plan.rows-plan.inflationLayers,False)
            strip=np.repeat(np.arange(plan.rows),2*plan.count*nz)
            phase=self._phases(plan.pin,(z[:-1]+z[1:])/2)[np.arange(len(tri)*nz)%nz]
            cellIds=(tri[:,None,:]+np.arange(nz)[None,:,None]*n).reshape(-1,3)
            wedge=np.column_stack((cellIds,cellIds+n))
            def evaluate(rows):
                p=rows.reshape(len(z),n,2)
                xyz=np.concatenate((p,np.broadcast_to(z[:,None,None],(len(z),n,1))),axis=-1).reshape(-1,3)
                q=np.stack([elementQuality(x,tri)["quality"] for x in p]);region=q[:,start:]
                center=xyz[wedge].mean(axis=1)
                axes,spacing=self._ringMetricTargets(plan,center,phase,strip,dz)
                v=metricPrismQuality(xyz,wedge,axes,spacing)
                return dict(minimumTransitionQuality=float(region.min()),
                    transitionQualityP01=float(np.quantile(region,.01)),medianTransitionQuality=float(np.median(region)),
                    minimumInflationQuality=float(q[:,:start].min()),
                    sampledMetricQuality=float(v["metricQuality"].min()),
                    sampledScaledJacobian=float(v["scaledJacobian"].min()),
                    sampledSkewness=float(v["skewness"].max()),
                    positive=bool(np.all(v["minimumDeterminant"]>0) and np.all(q>0)))
            base=evaluate(original)
            base.update(iterations=0,contourBlend=0.,displacementBlend=0.)
            results=[base];best=(0.,original,base)
            quality=s.quality
            def shapeGate(row):
                return (row["positive"] and row["sampledMetricQuality"]>=quality.minimumMetricQuality
                        and row["sampledScaledJacobian"]>=quality.minimumScaledJacobian
                        and row["sampledSkewness"]<=quality.maximumSkewness)
            def score(row):
                return (2*row["minimumTransitionQuality"]+row["transitionQualityP01"]+.25*row["medianTransitionQuality"])
            for policy in (s.transition,replace(s.transition,contourBlend=.5)):
                target=policy.improve(original,tri,plan.inflationLayers,shifts,fractions)
                displacement=policy.coherentDisplacement(target-original)
                if not np.any(displacement):continue
                for alpha in (1.,.5,.25,.125):
                    trial=original+alpha*displacement
                    row=evaluate(trial)
                    row.update(iterations=policy.iterations,contourBlend=policy.contourBlend,displacementBlend=alpha)
                    results.append(row)
                    # Require the full swept shape gates to remain passed,
                    # or for an already failed geometry prevent any substantial
                    # deterioration of the independent 3D shape metrics.
                    good=(row["positive"] and (not shapeGate(base) or shapeGate(row))
                          and row["sampledMetricQuality"]>=.98*base["sampledMetricQuality"]
                          and row["sampledScaledJacobian"]>=.98*base["sampledScaledJacobian"]
                          and row["sampledSkewness"]<=min(1.,base["sampledSkewness"]+.002)
                          and row["minimumTransitionQuality"]>=base["minimumTransitionQuality"]
                          and row["transitionQualityP01"]>=base["transitionQualityP01"])
                    if good:
                        improvement=score(row)-score(base)
                        if improvement>best[0]:best=(improvement,trial,row)
                        break
            _,chosen,row=best;row["selected"]=True
            sections[:,ids.ravel(),:2]=chosen.reshape(len(z),-1,2)
            audits[plan.pin.name].append(dict(transitionComparison=results,allAxialStations=True))
        return sections

    def _chooseStagger(self,plan,g,phases):
        """Compare offsets at identical node counts, angular bias and inflation blend."""
        results=[];candidates=[];solid=plan.pin.solidSection(0.,plan.chordTolerance)
        for gap,wall,arc in sorted(set(((0.,0.,False),(.25,.25,True),(.5,.25,True),(.5,.5,False),(.5,.5,True),(plan.stagger,plan.inflationStagger,plan.arcStagger)))):
            trial=replace(plan,stagger=gap,inflationStagger=wall,arcStagger=arc)
            xy=trial.coords(phases)
            tri=trial.triangles(np.arange((trial.rows+1)*trial.count).reshape(trial.rows+1,trial.count))
            qmin=min(float(elementQuality(p.reshape(-1,2),tri)["quality"].min()) for p in xy)
            row=dict(stagger=gap,inflationStagger=wall,arcStagger=arc,minimumTriangleQuality=qmin,valid=False)
            results.append(row)
            if qmin<=.004:continue
            valid=True
            for p,phase in zip(xy,phases):
                c,ss=np.cos(phase),np.sin(phase)
                interior=(p[1:-1].reshape(-1,2)-plan.pin.center)@np.array([[c,-ss],[ss,c]])+plan.pin.center
                if np.any(sh.contains_xy(solid,*interior.T)):valid=False;break
            if not valid:continue
            screen=self._sampleRingMetric(trial,g,tri,xy)
            metric=screen["metricQuality"]
            if not screen["positive"]:continue
            # Compare transverse angle deviations near the wire over all
            # sampled phases, without changing the prescribed metric scales.
            values=[];physical=[]
            for p,phase in zip(xy,phases):
                pts=p.reshape(-1,2);cent=pts[tri].mean(axis=1)
                zz=0. if not plan.pin.wire else phase/(plan.pin.wire.handedness*2*np.pi/plan.pin.wire.pitchLength)
                mask=wireRegionMasks(plan.pin,float(zz),cent)["nearWire"]
                if not mask.any():continue
                strip=np.repeat(np.arange(plan.rows),2*plan.count)
                axes,spacing=self._ringMetricTargets(trial,np.column_stack((cent,np.zeros(len(cent)))),np.full(len(cent),phase),strip,self.settings.axialSpacing)
                a=triangleAngles(transverseMetricTriangles(np.column_stack((pts,np.zeros(len(pts)))),tri,axes,spacing))
                values.extend(np.max(np.abs(a[mask]-60.),axis=1))
                physical.extend(triangleAngles(pts[tri])[mask].min(axis=1))
            deviation=float(np.quantile(values,.90)) if values else 60.
            row.update(valid=True,sampledMetricQuality=metric,sampledScaledJacobian=screen['scaledJacobian'],sampledSkewness=screen['skewness'],regionalAngleDeviation=deviation,
                       regionalPhysicalMinAngleP01=float(np.quantile(physical,.01)) if physical else 0.)
            quality=self.settings.quality
            failed=(metric<quality.minimumMetricQuality or screen['scaledJacobian']<quality.minimumScaledJacobian or screen['skewness']>quality.maximumSkewness)
            candidates.append(((failed,deviation+12*(1-metric)+8*(1-screen['scaledJacobian'])-2*gap),trial,row))
        if not candidates:return plan,results
        _,selected,row=min(candidates,key=lambda v:v[0]);row["selected"]=True
        return selected,results

    def _ringMetricTargets(self,plan,center,phase,strip,dz):
        """Geometry-derived directional target lengths at local cell centers."""
        p=center[:,:2]-plan.pin.center
        theta=np.arctan2(p[:,1],p[:,0])
        # _wall accepts arbitrary broadcast-compatible coordinate arrays.
        r,_,normal,tags=plan._wall(theta,phase)
        gap=plan.radius-r
        L=plan.inflationLayers
        near=strip<L
        er=np.column_stack((np.cos(theta),np.sin(theta)))
        et=np.column_stack((-np.sin(theta),np.cos(theta)))
        radialPosition=np.linalg.norm(p,axis=1)
        normalSize=gap/plan.rows
        H=np.full(len(center),0.)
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
        thetaRate=np.full(len(center),kappa) if plan.rigid else kappa*(1-derivative)*(1-taper)
        if plan.phaseArc:
            # Geometry-defined arc-map derivatives, not a fit to element edges.
            # Use the strip's inner reference contour for the local design.
            for j in range(plan.rows):
                mask=strip==j
                if not mask.any():continue
                weight=plan.phaseArc*(1-np.clip((j-L)/(plan.rows-L),0.,1.))
                u,arcDerivative=plan._arcMaps[j].derivativeAtAngle(theta[mask]-phase[mask],weight)
                t=np.clip((j-L)/(plan.rows-L),0.,1.)
                # Invert the tapered angular density map before differentiating.
                raw=u.copy()
                for _ in range(8):
                    mapped=plan.angular.map(raw,origin,hand)
                    d=t+(1-t)*plan.angular.derivative(raw,origin,hand)
                    raw-=(t*raw+(1-t)*mapped-u)/d
                derivative[mask]=arcDerivative*d
                thetaRate[mask]=kappa*(1-derivative[mask])
        # At constant local ray: r_theta=-r*n·e_theta/(n·e_r).
        dotR=np.maximum(np.sum(normal*er,axis=1),.12)
        rTheta=-r*np.sum(normal*et,axis=1)/dotR
        radialRate=rTheta*(thetaRate-kappa)*(1-taper)
        sweepRate=radialRate[:,None]*er+(radialPosition*thetaRate)[:,None]*et
        basis,nscale,zscale=sweptMetricBasis(n2,sweepRate)
        axes=basis
        spacing=np.empty((len(center),3))
        spacing[:,0]=np.maximum(normalSize/nscale,1e-8)
        angularScale=derivative if plan.phaseArc else np.where(plan.rigid,derivative,derivative+(1-derivative)*taper)
        arcFactor=np.where(near,1/dotR,1.)
        tang=2*np.pi/plan.count*radialPosition*angularScale*arcFactor
        spacing[:,1]=np.maximum(tang,1e-8)
        spacing[:,2]=dz*zscale
        return axes,spacing

    def _sampleRingMetric(self,plan,g,tri,xy):
        """Test the same prescribed metric before choosing ring topology.

        Sample one representative slab for rigid screw symmetry, or five
        physical phase intervals for the moving neighborhoods. Full volume
        quality is still checked independently after assembly.
        """
        n=xy.shape[1]*xy.shape[2]
        dz=g.length/int(np.ceil(g.length/self.settings.axialSpacing))
        starts=np.array([0.]) if plan.rigid else np.linspace(0.,g.length-dz,5)
        wedge=np.column_stack((tri,tri+n))
        strip=np.repeat(np.arange(plan.rows),2*plan.count)
        minimum=1.;minSJ=1.;maxSkew=0.;positive=True
        for z in starts:
            phase=self._phases(plan.pin,[z,z+dz])
            if plan.rigid:
                ref=xy[0].reshape(-1,2); c,ss=np.cos(phase),np.sin(phase)
                coord=np.stack((c[:,None]*ref[:,0]-ss[:,None]*ref[:,1],ss[:,None]*ref[:,0]+c[:,None]*ref[:,1]),axis=-1)
            else:
                coord=plan.coords(phase).reshape(2,n,2)
            points=np.vstack((np.column_stack((coord[0],np.full(n,z))),np.column_stack((coord[1],np.full(n,z+dz)))))
            center=points[wedge].mean(axis=1)
            midPhase=np.full(len(tri),self._phases(plan.pin,[z+dz/2])[0])
            axes,spacing=self._ringMetricTargets(plan,center,midPhase,strip,dz)
            q=metricPrismQuality(points,wedge,axes,spacing)
            minimum=min(minimum,float(q["metricQuality"].min()))
            minSJ=min(minSJ,float(q["scaledJacobian"].min()))
            maxSkew=max(maxSkew,float(q["skewness"].max()))
            positive=positive and bool(np.all(q["minimumDeterminant"]>0))
        return dict(metricQuality=minimum,scaledJacobian=minSJ,skewness=maxSkew,positive=positive)

    def _metricTargets(self,mesh,plans,blocks,coreCount):
        s=self.settings;z=np.asarray(mesh.metrics["axialPlaneCoordinates"])
        nz=len(z)-1;center=mesh.points[mesh.cells].mean(axis=1)
        axes=np.broadcast_to(np.eye(3),(mesh.cellCount,3,3)).copy()
        dz=float((z[-1]-z[0])/nz)
        spacing=np.broadcast_to([s.coreSpacing*s.coreSizeFactor,s.coreSpacing*s.coreSizeFactor,dz],
                                (mesh.cellCount,3)).copy()
        zmid=(z[:-1]+z[1:])/2
        for plan,start,stop in blocks:
            ids=np.arange(start*nz,stop*nz)
            phase=self._phases(plan.pin,zmid)[np.arange(len(ids))%nz]
            strip=np.repeat(np.arange(plan.rows),2*plan.count*nz)
            axes[ids],spacing[ids]=self._ringMetricTargets(plan,center[ids],phase,strip,dz)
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
        if not rigid:sections=self._optimizeSweptTransitions(sections,blocks,z,audits)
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
        mesh.targetRingNodeIds=[ids.copy() for _,ids in blocks]
        mesh.targetQualityValues=values
        mesh.targetMetricAxes=axes;mesh.targetMetricSpacing=spacing
        mesh.metrics.update(targetMeshQuality=summary,qualityTargetMet=s.quality.accepts(summary,mesh.metrics["wallCentroidResidualMax"]),
            gapTarget=s.gapTarget,coreSizeFactor=s.coreSizeFactor,coreQuality=coreStats,
            prismReferenceOrientation="same-row edge first in ring triangles",
            boundaryLayerQualified=False,targetedMesh=True,
            ringDesign=[dict(pin=p.pin.name,angularPoints=p.count,radialRows=p.rows,supportRadius=p.radius,
                normalBlend=p.blend,wireBias=p.angular.wireBias,wakeBias=p.angular.wakeBias,
                rowStagger=p.stagger,inflationStagger=p.inflationStagger,arcStagger=p.arcStagger,
                phaseArc=p.phaseArc,phaseTransition=p.phaseTransition,phaseTopology=p.phaseTriangles is not None,
                transitionIterations=next((v["iterations"] for a in audits[p.pin.name] for v in a.get("transitionComparison",[]) if v.get("selected")),0),
                transitionContourBlend=next((v["contourBlend"] for a in audits[p.pin.name] for v in a.get("transitionComparison",[]) if v.get("selected")),0.)) for p in plans],
            ringSearch=audits,axialQualitySearch=audit,
            geometryRefinement="nested patch-specific offset contours and quality-selected staggered rows; rigid screw sweep" if rigid else "phase-coherent contour topology; nested patch offsets; stationary guided core",
            wakeGuidePaths=[] if guides is None else guides.wakePaths,
            gapGuidePaths=[] if guides is None else guides.gapPaths)
        return mesh
