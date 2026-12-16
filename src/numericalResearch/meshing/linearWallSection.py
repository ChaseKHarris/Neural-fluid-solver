"""Conforming P1 triangulation of the wall-graded circular section corners.

Only linear triangles are returned, for the independent six-node-prism
sweep. Boundary nodes are genuine analytical corner samples; no curved
midside coordinates are used in the P1 solution or geometry.
"""
import numpy as np


def linearWallSection(section):
    tri=[list(t[:3]) for t in section['tri']]
    p=section['points']
    for a,b,c,d,*_ in section['quads']:
        alternatives=(((a,b,c),(a,c,d)),((a,b,d),(b,c,d)))
        def score(pair):
            q=p[np.asarray(pair)]
            v=q[:,1]-q[:,0];w=q[:,2]-q[:,0]
            signed=v[:,0]*w[:,1]-v[:,1]*w[:,0]
            return np.min(signed/(np.sum(v*v,axis=1)+np.sum(w*w,axis=1)+np.sum((w-v)**2,axis=1)))
        tri.extend(max(alternatives,key=score))
    tri=np.asarray(tri,int)
    edge=np.asarray(section['edges'],int)[:,:2]
    active=np.unique(tri)
    ids=np.full(len(p),-1,int);ids[active]=np.arange(len(active))
    if np.any(ids[edge]<0):raise ValueError("Unattached wall edge")
    q=p[tri]; v=q[:,1]-q[:,0];w=q[:,2]-q[:,0]
    if np.any(v[:,0]*w[:,1]-v[:,1]*w[:,0]<=0):raise ValueError("Nonpositive corner triangle")
    return dict(points=p[active],tri=ids[tri],edges=ids[edge],tags=section['tags'].copy(),pitch=section['pitch'])
