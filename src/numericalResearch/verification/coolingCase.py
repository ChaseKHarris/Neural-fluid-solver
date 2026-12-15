"""Independent half-pitch reference geometry and mesh policies."""
from dataclasses import dataclass, replace
import numpy as np
from numericalResearch.geometry import (Cylinder, HelicalWire, PolygonSurface,
    FluidDomain, StructuralDomain, RingPositionGrid)
from numericalResearch.meshing import (SingleHelixMeshSettings, VolumeMeshSettings,
    SurfaceSeed, InflationZone, RefinementSettings)


@dataclass(frozen=True)
class CoolingCase:
    addresses: tuple
    pitch: float=.0508
    spanFraction: float=.5
    pinDiameter: float=.00762
    wireDiameter: float=.0015
    overlap: float=.0001
    wireFill: float=.7
    pinPitch: float=.0127
    ductClearance: float=.0012
    meanSpeed: float=.8
    heatFlux: float=50_000.
    inletTemperature: float=293.15
    inletRamp: float=.0002
    inletSkew: float=.5
    inletIntensity: float=.05
    inletPulse: float=.10

    def __post_init__(self):
        if self.spanFraction<.5 or not 0<=self.inletPulse<1:
            raise ValueError("At least half pitch and a bounded inlet perturbation required")
        if self.addresses not in (((1,1),),((1,1),(2,1),(2,2))):
            raise ValueError("Choose single pin or specified triangular ring-position addresses")

    @property
    def length(self): return self.pitch*self.spanFraction

    def geometry(self):
        grid=RingPositionGrid(self.pinPitch,rings=1)
        centers=np.asarray([grid.xy(*a) for a in self.addresses])
        centers-=centers.mean(axis=0)
        radius=self.pinDiameter/2
        envelope=radius+self.wireDiameter-self.overlap
        if len(centers)==1:
            shape=Cylinder(envelope+.0004)
        else:
            unit=PolygonSurface(apothem=1.,sides=6)
            apothem=float(np.max(centers@unit.normals.T)+envelope+self.ductClearance)
            shape=PolygonSurface(apothem=apothem,sides=6)
            if self.pinPitch<=2*envelope: raise ValueError("Overlapping swept envelopes")
        geometry=FluidDomain("duct",shape,self.length)
        pins=[]; wires=[]; descriptions=[]
        for a,c in zip(self.addresses,centers):
            name="pin" if len(centers)==1 else f"pin-r{a[0]}-p{a[1]}"
            wname="wire" if len(centers)==1 else f"wire-r{a[0]}-p{a[1]}"
            center=tuple(c)
            pin=StructuralDomain(name,Cylinder(radius,center),self.length)
            orbit=radius+self.wireDiameter/2-self.overlap
            wire=StructuralDomain(wname,HelicalWire(orbitRadius=orbit,diameter=self.wireDiameter,
                pitchLength=self.pitch,clockingDeg=0.,handedness=1,axisCenter=center,
                pinRadius=radius,junctionFill=self.wireFill),self.length)
            geometry=geometry-(pin+wire)
            pins.append(pin);wires.append(wire)
            descriptions.append(dict(name=name,wire=wname,center=center,phase=0.,
                                     orbit=orbit,wireDiameter=self.wireDiameter))
        return geometry,tuple(pins),tuple(wires),descriptions


def meshCandidates(case):
    """Independent geometry-conforming refinements, not just subdivision of chords.

    Axial candidate minima increase with transverse refinement. Actual mesh
    quality/cost and the physical comparisons determine whether a level is usable.
    """
    _,pins,wires,_=case.geometry()
    if len(pins)==1:
        # Half-pitch counts; each level independently re-samples curved walls.
        scale=case.spanFraction/.5
        levels=((.0012,.00020,35e-6,24),(.00085,.00015,22e-6,36),
                (.00060,.00010,12e-6,52),(.00043,.000075,7e-6,76))
        return tuple((f"L{i}",SingleHelixMeshSettings(
            sizeCandidates=(h,h*.9),offsetCandidates=(first,first*1.1,first*1.2),
            gapRatios=(.8,1.),axialIntervalCandidates=tuple(sorted(set(
                int(np.ceil(n*scale*f)) for f in (1,1.25,1.5,1.75,2,2.5,3)))),
            chordTolerance=chord,minQuality=.30,minTriangleQuality=.30,
            maxWallResidual=75e-6,maxElements=900_000))
            for i,(h,first,chord,n) in enumerate(levels))
    levels=((.0012,32,12,16,96,3,1.e-3,20e-6),
            (.00085,44,16,22,120,4,.7e-3,14e-6),
            (.00060,64,24,32,160,5,.5e-3,9e-6),
            (.00043,88,32,44,208,6,.35e-3,6e-6))
    return tuple((f"L{i}",VolumeMeshSettings(size=h,algorithm="qualityRadial",
        axialPlanes=5,axialSpacing=dz,optimizeAxialQuality=True,
        angularPoints=angular,radialCells=radial,supportFraction=.8,
        surfaceSeeds=(SurfaceSeed("duct",pointsPerFace=faceN),
                      *(SurfaceSeed(p,circumferentialPoints=pinN) for p in pins),
                      *(SurfaceSeed(w,circumferentialPoints=wireN) for w in wires)),
        inflation=tuple(InflationZone.fromThickness(w.name,totalThickness=.05e-3,
            layers=3,growth=1.35,tangentialSpacing=h*.3) for w in wires),
        refinement=RefinementSettings(iterations=3,targetQuality=.35,maxSizeRatio=4.,
            maxSplitFraction=.12,maxSplits=300,maxSmooth=1000,maxFlips=300,
            maxCollapses=100,maxElementSize=h),
        chordTolerance=chord,minimumGapCells=2,maximumGapCells=4,
        gradingLevels=2,sizeGrowth=1.5,minQuality=.30,maxElements=900_000))
        for i,(h,pinN,wireN,faceN,angular,radial,dz,chord) in enumerate(levels))
