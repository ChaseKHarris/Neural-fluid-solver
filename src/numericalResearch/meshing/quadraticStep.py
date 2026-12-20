"""Wall-fitted mixed quadratic volume mesh of a concentric annular step."""
import numpy as np
from types import SimpleNamespace
from .normalContourSection import normalContourSection
from .quadraticSweep import QuadraticSweepMesh
from .quadraticBasis import certifyT6,q8Basis

def partition(ends,counts,stretch=2.5):
    chunks=[]
    for a,b,n in zip(ends[:-1],ends[1:],counts):
        if n<2:raise ValueError("At least two cells per geometric partition")
        t=np.linspace(0,1,n+1)
        f=t if stretch==0 else .5+.5*np.tanh(stretch*(2*t-1))/np.tanh(stretch)
        chunks.append((a+(b-a)*f)[:-1])
    return np.r_[np.concatenate(chunks),ends[-1]]

def steppedPartitions(a,c,b,z0,z1,length,*,nr,nz,stretch=2.5,radialStretch=None,axialStretch=None,downstreamSplit=None,cornerLayers=0,cornerRatio=.25,collarAxialExtra=0,collarFromInlet=0,midOutletFromInlet=0,shoulderOutletFromInlet=0,outerRadialBias=0.,inletShoulderShift=0,inletShoulderWindow=.00216,coldPocketRadius=None,downstreamCornerRatio=None,radialCornerRatio=None,coldPocketZ=None,secondPocketRadial=False,radialRefineAt=None,cornerTipRatio=None):
    """Exact radial/shoulder partitions; optional downstream near-step grading.
    
    Partition each geometric gap independently. Tanh grading creates paired
    wall-normal inflation zones with progressively increasing core spacing.
    Splitting the long outlet gives an independent near-shoulder axial layer.
    """
    rs=stretch if radialStretch is None else radialStretch
    zs=stretch if axialStretch is None else axialStretch
    r=partition([a,c,b],[nr,nr],rs)
    if not np.isfinite(outerRadialBias) or not 0<=outerRadialBias<1:
        raise ValueError("Expanded-annulus radial bias must be in [0,1)")
    if outerRadialBias:
        # Hold the first cell on each wall and the exact shoulder edge.
        # Move only interior outer-annulus nodes toward the step radius.
        lo,hi=r[nr+1],r[-2]
        if hi<=lo:
            raise ValueError("At least four outer radial cells are required for redistribution")
        interior=r[nr+2:-2]
        t=(interior-lo)/(hi-lo)
        interior-=outerRadialBias*(hi-lo)*np.sin(np.pi*t)/np.pi
    if coldPocketRadius is not None:
        # Split both radial intervals that meet at the measured cold-pocket
        # radius. Remove two nonadjacent far-side nodes to keep cost fixed.
        j=int(np.argmin(abs(r-coldPocketRadius)))
        if not nr+3<=j<len(r)-5 or abs(r[j]-coldPocketRadius)>3e-9:
            raise ValueError('Cold-pocket radius must identify a protected interior mesh edge')
        donor=np.flatnonzero((r>=max(c+.0016,r[j+1]))&(np.arange(len(r))<len(r)-4))
        donor=donor[donor>j+1]
        eligible=donor[np.argsort(r[donor+1]-r[donor-1],kind='stable')]
        selected=[]
        for k in eligible:
            if all(abs(k-h)>1 for h in selected):selected.append(k)
            if len(selected)==2:break
        if len(selected)!=2:raise ValueError('Need two far-side radial donor nodes')
        splits=[.5*(r[j-1]+r[j]),.5*(r[j]+r[j+1])]
        r=np.sort(np.r_[np.delete(r,selected),splits])
    if secondPocketRadial:
        if coldPocketRadius is None:raise ValueError('Second pocket cut requires the measured radial edge')
        j=int(np.argmin(abs(r-coldPocketRadius)))
        candidates=np.flatnonzero((r>=c+.0016)&(np.arange(len(r))<len(r)-4)&(np.arange(len(r))>j+1))
        if not len(candidates):raise ValueError('No far-radius node to move to the cold pocket')
        donor=candidates[np.argmin(r[candidates+1]-r[candidates-1])]
        if secondPocketRadial!='inboard' and r[j+1]-r[j] < r[j]-r[j-1]:
            raise ValueError('Outward pocket cell is not the coarser neighbor')
        split=.5*(r[j]+r[j-1 if secondPocketRadial=='inboard' else j+1])
        r=np.sort(np.r_[np.delete(r,donor),split])
    if type(collarAxialExtra) is not int or collarAxialExtra < 0:
        raise ValueError('Nonnegative integer collar axial extra required')
    if type(collarFromInlet) is not int or not 0<=collarFromInlet<=nz-2:
        raise ValueError('Invalid number of inlet cells to move to collar')
    if type(midOutletFromInlet) is not int or midOutletFromInlet<0 or collarFromInlet+midOutletFromInlet>nz-2:
        raise ValueError('Invalid number of inlet cells to move to mid-outlet')
    if type(shoulderOutletFromInlet) is not int or shoulderOutletFromInlet<0 or collarFromInlet+midOutletFromInlet+shoulderOutletFromInlet>nz-2:
        raise ValueError('Invalid inlet transfer to outlet shoulder')
    if (collarAxialExtra or collarFromInlet or midOutletFromInlet or shoulderOutletFromInlet) and downstreamSplit is None:
        raise ValueError('Collar axial redistribution requires a split outlet')
    if downstreamSplit is None:
        z=partition([0,z0,z1,length],[nz,max(2,nz//2),nz],zs)
    else:
        split=z1+downstreamSplit
        if not z1<split<length:raise ValueError("Invalid downstream split")
        tail=max(2,nz//2)-collarAxialExtra
        if tail<2:raise ValueError('Collar redistribution leaves fewer than two far-outlet cells')
        z=partition([0,z0,z1,split,length],[nz-collarFromInlet-midOutletFromInlet-shoulderOutletFromInlet,max(2,nz//2)+collarAxialExtra+collarFromInlet,nz,tail],zs)
        if midOutletFromInlet:
            # Bisect the widest existing cells in the hot development
            # zone; do not shift the original far-outlet planes.
            end=split+.0146
            widths=np.diff(z)
            eligible=np.flatnonzero((z[:-1]>=split)&(z[1:]<=end))
            if len(eligible)<midOutletFromInlet:
                raise ValueError('Insufficient cells in mid-outlet refinement window')
            chosen=eligible[np.argsort(-widths[eligible],kind='stable')[:midOutletFromInlet]]
            z=np.sort(np.r_[z,(z[chosen]+z[chosen+1])*.5])
        if shoulderOutletFromInlet:
            # Keep every original outlet plane; resolve the first 4.76 mm
            # downstream of the shoulder without coarsening the collar.
            widths=np.diff(z)
            eligible=np.flatnonzero((z[:-1]>z1)&(z[1:]<=min(split,z1+.00476)))
            if len(eligible)<shoulderOutletFromInlet:
                raise ValueError('Insufficient cells in shoulder-outlet refinement window')
            chosen=eligible[np.argsort(-widths[eligible],kind='stable')[:shoulderOutletFromInlet]]
            z=np.sort(np.r_[z,(z[chosen]+z[chosen+1])*.5])
    if type(inletShoulderShift) is not int or inletShoulderShift<0:
        raise ValueError('Invalid inlet shoulder shift')
    if inletShoulderShift and (not np.isfinite(inletShoulderWindow) or not 0<inletShoulderWindow<.25*z0):
        raise ValueError('Invalid upstream shoulder window')
    if inletShoulderShift:
        # Keep the inlet and the original shoulder-adjacent cell intact.
        # Thin a bounded middle upstream region, not the far outlet.
        donors=np.flatnonzero((z>=.055*z0)&(z<=.72*z0))
        recipients=np.flatnonzero((z[:-1]>=z0-inletShoulderWindow)&(z[1:]<z0))
        if len(donors)<2*inletShoulderShift-1 or len(recipients)<inletShoulderShift:
            raise ValueError('Insufficient separated donor or shoulder recipient cells')
        selected=[]
        for i in donors[np.argsort(z[donors+1]-z[donors-1],kind='stable')]:
            if all(abs(i-j)>1 for j in selected):selected.append(i)
            if len(selected)==inletShoulderShift:break
        if len(selected)!=inletShoulderShift:
            raise ValueError('Not enough nonadjacent inlet donors')
        widths=np.diff(z)
        target=recipients[np.argsort(-widths[recipients],kind='stable')[:inletShoulderShift]]
        new=(z[target]+z[target+1])*.5
        z=np.sort(np.r_[np.delete(z,selected),new])
    # Insert nested geometric layers only beside the step discontinuity.
    # The global tensor grid still has conforming constant-z planes.
    if cornerTipRatio is not None and (cornerLayers<1 or not 0<cornerTipRatio<1):
        raise ValueError('Corner tip split requires existing layers and ratio in (0,1)')
    def cornerRefine(edges,locations,ratios):
        extra=[]
        for loc,ratio in zip(locations,ratios):
            j=int(np.argmin(abs(edges-loc)))
            if not np.isclose(edges[j],loc,atol=1e-12):raise ValueError("Corner must be a partition edge")
            for k in (j-1,j+1):
                if 0<=k<len(edges):
                    extra.extend(loc+(edges[k]-loc)*ratio**np.arange(1,cornerLayers+1))
                    if cornerTipRatio is not None:
                        extra.append(loc+(edges[k]-loc)*ratio**cornerLayers*cornerTipRatio)
        return np.sort(np.r_[edges,extra])
    if cornerLayers:
        if not 0<cornerRatio<1:raise ValueError("Invalid corner ratio")
        downstream=cornerRatio if downstreamCornerRatio is None else downstreamCornerRatio
        if not 0<downstream<1:raise ValueError('Invalid downstream corner ratio')
        radial=cornerRatio if radialCornerRatio is None else radialCornerRatio
        if not 0<radial<1:raise ValueError('Invalid radial corner ratio')
        r=cornerRefine(r,[c],[radial]);z=cornerRefine(z,[z0,z1],[cornerRatio,downstream])
    if coldPocketZ is not None:
        if not z0+1e-4<coldPocketZ<z1:
            raise ValueError('Measured cold-pocket axial coordinate must be inside the collar away from corner layers')
        j=int(np.searchsorted(z,coldPocketZ)-1)
        lo,hi=z[j:j+2]
        donors=np.flatnonzero((z>=.055*z0)&(z<=.72*z0))
        selected=[]
        for k in donors[np.argsort(z[donors+1]-z[donors-1],kind='stable')]:
            if all(abs(k-other)>1 for other in selected):selected.append(k)
            if len(selected)==2:break
        if len(selected)!=2:raise ValueError('Need two upstream axial donor planes')
        z=np.sort(np.r_[np.delete(z,selected),lo+(hi-lo)/3,hi-(hi-lo)/3])
    if radialRefineAt is not None:
        # Strict refinement of a measured interior cold cell: retain every
        # existing edge and bisect the two neighboring radial intervals.
        if not c<radialRefineAt<b:raise ValueError('Radial refinement must lie in the outer annulus')
        j=int(np.argmin(abs(r-radialRefineAt)))
        if not 0<j<len(r)-1 or abs(r[j]-radialRefineAt)>1e-10:
            raise ValueError('Radial refinement must identify an existing interior edge')
        r=np.sort(np.r_[r,.5*(r[j-1]+r[j]),.5*(r[j]+r[j+1])])
    return r,z

def steppedQuadraticMesh(a,c,b,z0,z1,length,*,nr,nz,nt,stretch=2.5,mixed=True,radialStretch=None,axialStretch=None,downstreamSplit=None,cornerLayers=0,cornerRatio=.25,collarAxialExtra=0,collarFromInlet=0,midOutletFromInlet=0,shoulderOutletFromInlet=0,outerRadialBias=0.,inletShoulderShift=0,inletShoulderWindow=.00216,coldPocketRadius=None,downstreamCornerRatio=None,radialCornerRatio=None,coldPocketZ=None,secondPocketRadial=False,radialRefineAt=None,cornerTipRatio=None,sector=False):
    """nr per radial partition, nz per upstream/downstream; half nz on collar.
    Retain exact shoulder planes, both curved Q8 and certified T6 section cells.
    """
    r,z=steppedPartitions(a,c,b,z0,z1,length,nr=nr,nz=nz,stretch=stretch,radialStretch=radialStretch,axialStretch=axialStretch,downstreamSplit=downstreamSplit,cornerLayers=cornerLayers,cornerRatio=cornerRatio,collarAxialExtra=collarAxialExtra,collarFromInlet=collarFromInlet,midOutletFromInlet=midOutletFromInlet,shoulderOutletFromInlet=shoulderOutletFromInlet,outerRadialBias=outerRadialBias,inletShoulderShift=inletShoulderShift,inletShoulderWindow=inletShoulderWindow,coldPocketRadius=coldPocketRadius,downstreamCornerRatio=downstreamCornerRatio,radialCornerRatio=radialCornerRatio,coldPocketZ=coldPocketZ,secondPocketRadial=secondPocketRadial,radialRefineAt=radialRefineAt,cornerTipRatio=cornerTipRatio)
    s=normalContourSection(SimpleNamespace(radius=a,center=(0.,0.),wire=None),b,sectors=nt,radialEdges=r)
    if mixed:
        # Split a central radial band into conforming T6 pairs; use the Q8
        # reference diagonal midpoint. Never introduce hanging side nodes.
        points=s["points"].tolist();quads=[];tri=[]
        band=nr//2
        for i,q in enumerate(s["quads"]):
            if i//nt==band:
                A,B,C,D,ab,bc,cd,da=q
                m=len(points);mid=q8Basis(0.,0.)@s["points"][q]
                cand=np.array([[A,B,C,ab,bc,m],[A,C,D,m,cd,da]])
                trial=np.array(points+[mid.tolist()])
                if np.min(certifyT6(trial,cand))>0:
                    points.append(mid.tolist());tri.extend(cand);continue
            quads.append(q)
        s["points"]=np.asarray(points);s["quads"]=np.asarray(quads,int);s["tri"]=np.asarray(tri,int).reshape(-1,6)
        if not len(tri):raise ValueError("Mixed section had no certified T6 split")
    def active(corners,zz):
        lo=np.linalg.norm(corners,axis=-1).min(axis=1)
        keep=~(((zz>z0)&(zz<z1))[:,None] & (lo<c-1e-12)[None,:])
        if sector:
            centers=corners.mean(axis=1);angle=np.mod(np.arctan2(centers[:,1],centers[:,0]),2*np.pi)
            keep=keep&(angle[None,:]<2*np.pi/nt)
        return keep
    m=QuadraticSweepMesh(s,z,active=active,periodicAngle=2*np.pi/nt if sector else None)
    return m,r,z
