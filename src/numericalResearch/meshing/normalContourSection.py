"""Quadratic wall-fitted single-pin section with normal offsets on each primitive."""
import numpy as np

def normalContourSection(pin, ductRadius, sectors=96, layers=8, thickness=0.00020,
                         growth=1.28, coreRows=12, ductLayers=5, ductThickness=0.00008,
                         wireDensity=2.0, coreNormalBlend=.5, coreGrading=0., adaptiveCore=False, radialEdges=None):
    """Use exact shifted pin/bridge intersection, tangent wire and two-sided inflation.

    Each half contour is parameterized by physical primitive arclength, not polar
    rays. A single conforming line of nodes follows each moving junction.
    Restricted to a centered pin and symmetric tangent-filled wire at phase zero.
    """
    R=pin.radius; wire=pin.wire
    if sectors<8 or sectors%2 or min(layers,coreRows,ductLayers)<1 or min(thickness,ductThickness)<=0 or growth<1 or wireDensity<=0 or coreGrading<0 or not 0<=adaptiveCore<=1 or not 0<=coreNormalBlend<=1 or np.linalg.norm(pin.center)>1e-12: raise ValueError("Invalid resolution")
    if wire:
        c=np.asarray(wire.center(pin,0)); bridge=wire.bridge(pin,0)
        if bridge is None:raise ValueError("Tangent bridge required")
        P,W=np.asarray(bridge)[:2]
        rw=wire.diameter/2; normal=(W-c)/rw; beta=np.arctan2(normal[1],normal[0]); h=normal@W
        tangent=np.array([-normal[1],normal[0]])
        alpha=np.arctan2(P[1],P[0])
        if abs(c[1])>1e-12: raise ValueError("Phase zero required")
        weights=np.array([rw*beta*wireDensity,np.linalg.norm(W-P)*wireDensity,R*(np.pi-alpha)])
        lens=np.maximum(1,np.floor(weights/weights.sum()*(sectors//2)).astype(int))
        while lens.sum()<sectors//2:lens[np.argmax(weights/lens)]+=1
        if lens.sum()!=sectors//2:raise ValueError("Too few sectors")
    else:
        lens=np.array([sectors//2])
    # Logical coordinate: integer segment boundaries align at every layer.
    t=np.concatenate([j+np.arange(n)/n for j,n in enumerate(lens)])
    t=np.r_[t,len(lens),2*len(lens)-t[:0:-1]]
    n=len(t)
    if n!=sectors:raise ValueError("Count mismatch")
    periodic=2*len(lens)
    def contour(d,t):
        t=np.mod(t,periodic); mirror=t>len(lens);u=np.where(mirror,periodic-t,t)
        if not wire:
            a=np.pi*u;xy=(R+d)*np.stack([np.cos(a),np.sin(a)],-1)
        else:
            hd=h+d; rd=R+d
            pp=hd*normal-np.sqrt(rd*rd-hd*hd)*tangent
            ww=W+d*normal;aa=np.arctan2(pp[1],pp[0])
            if (ww-pp)@tangent > 0:raise ValueError("Unexpected bridge orientation")
            a=beta*u
            xy=c+(rw+d)*np.stack([np.cos(a),np.sin(a)],-1)
            line=(u>=1)&(u<2);f=u[line]-1
            xy[line]=(1-f[:,None])*ww+f[:,None]*pp
            arc=u>=2;a=aa+(np.pi-aa)*(u[arc]-2)
            xy[arc]=rd*np.stack([np.cos(a),np.sin(a)],-1)
        xy[mirror,1]*=-1
        return xy
    ds=np.r_[0,thickness*np.cumsum(growth**np.arange(layers))/np.sum(growth**np.arange(layers))]
    os=np.r_[0,ductThickness*np.cumsum(growth**np.arange(ductLayers))/np.sum(growth**np.arange(ductLayers))]
    nr=layers+coreRows+ductLayers
    if radialEdges is not None:
        if wire is not None:raise ValueError("Explicit radial faces require bare pin")
        radii=np.asarray(radialEdges,float)
        if radii.ndim!=1 or len(radii)<3 or np.any(np.diff(radii)<=0) or not np.isclose(radii[0],R,atol=1e-12) or not np.isclose(radii[-1],ductRadius,atol=1e-12):
            raise ValueError("Invalid radial face coordinates")
        nr=len(radii)-1;ds=radii-R;os=ductRadius-radii[::-1]
    def p(j,t):
        if radialEdges is not None:return contour(radii[j]-R,np.asarray(t))
        t=np.asarray(t);inner=contour(thickness,t); unit=inner/np.linalg.norm(inner,axis=1)[:,None]
        if np.max(np.linalg.norm(inner,axis=1))>=ductRadius-ductThickness:raise ValueError("Inflation exhausts gap")
        if j<=layers:return contour(ds[j],t)
        if j>=layers+coreRows:return (ductRadius-os[nr-j])*unit
        f=(j-layers)/coreRows
        if coreGrading:f=.5+.5*np.tanh(coreGrading*(2*f-1))/np.tanh(coreGrading)
        outer=(ductRadius-ductThickness)*unit
        # Cubic Hermite transition: carry wall-normal orientation into core,
        # progressively recover radial orientation at the outer inflation.
        delta=outer-inner
        if adaptiveCore:
            gap=np.linalg.norm(delta,axis=1)
            a=np.clip(coreRows*np.linalg.norm(inner-contour(ds[-2],t),axis=1)/gap,.15,2.5)
            b=np.clip(coreRows*(os[-1]-os[-2])/gap,.15,2.5)
            scale=np.minimum(1.,2.8/(a+b));a*=scale;b*=scale
            f=((1-adaptiveCore)*f+adaptiveCore*(3*f*f-2*f*f*f+a*f*(1-f)**2-b*f*f*(1-f)))[:,None]
        v=(contour(thickness+1e-8,t)-inner)/1e-8
        v/=np.linalg.norm(v,axis=1)[:,None]
        tang=np.linalg.norm(delta,axis=1)[:,None]*v
        return (1-f)*inner+f*outer+coreNormalBlend*f*(1-f)**2*(tang-delta)
    t1=np.r_[t[1:],periodic];tm=(t+t1)/2
    pts=list(np.vstack([p(j,t) for j in range(nr+1)]));midpoints={};quads=[];edges=[];tags=[]
    def mid(a,b,x):
        k=tuple(sorted((a,b)))
        if k not in midpoints:midpoints[k]=len(pts);pts.append(x)
        return midpoints[k]
    for j in range(nr):
        lo=p(j,tm);hi=p(j+1,tm);rad=(p(j,t)+p(j+1,t))/2
        if radialEdges is None and j<layers:rad=contour((ds[j]+ds[j+1])/2,t)
        for i in range(n):
            k=(i+1)%n;A=j*n+i;B=(j+1)*n+i;C=(j+1)*n+k;D=j*n+k
            M=[mid(A,B,rad[i]),mid(B,C,hi[i]),mid(C,D,rad[k]),mid(D,A,lo[i])]
            quads.append([A,B,C,D,*M])
            if j==0:
                u=min(tm[i],periodic-tm[i]);edges.append([D,A,M[3]]);tags.append('wire' if wire and u<2 else 'pin')
            if j==nr-1:edges.append([B,C,M[1]]);tags.append('duct')
    return dict(points=np.array(pts),quads=np.array(quads),tri=np.empty((0,6),int),edges=np.array(edges),tags=np.array(tags),
                distances=ds,ductDistances=os,pitch=np.inf if not wire else wire.pitchLength/wire.handedness)

def linearizeNormalContourSection(section):
    """Independent P1 triangle section from the wall-fitted Q8 corner lattice.

    Keeps two-sided inflation and junction-aligned corners. The linear wall
    geometry is chordal; this is not the historical unstructured mesh.
    """
    p=section['points'];q=section['quads'][:,:4]
    def areaRatio(a,b,c):
        x,y,z=p[np.stack((a,b,c),axis=1)].transpose(1,0,2);e=y-x;f=z-x
        return (e[:,0]*f[:,1]-e[:,1]*f[:,0])/np.maximum(np.sum(e*e+f*f+(e-f)**2,axis=1),1e-30)
    a,b,c,d=q.T
    ac=np.minimum(areaRatio(a,b,c),areaRatio(a,c,d))>=np.minimum(areaRatio(a,b,d),areaRatio(b,c,d))
    t=np.vstack((np.column_stack((a[ac],b[ac],c[ac])),np.column_stack((a[ac],c[ac],d[ac])),
                 np.column_stack((a[~ac],b[~ac],d[~ac])),np.column_stack((b[~ac],c[~ac],d[~ac]))))
    active=np.unique(t);remap=np.full(len(p),-1,int);remap[active]=np.arange(len(active))
    return dict(points=p[active],tri=remap[t],edges=remap[section['edges'][:,:2]],tags=section['tags'].copy(),pitch=section['pitch'])
