import numpy as np
from scipy.spatial import Delaunay
from numericalResearch.meshing.coarsening import collapseTriangleEdges
from numericalResearch.meshing.quality import elementQuality

def test_collapse_respects_quality_size_and_fixed_nodes():
    p=np.array([[0.,0.],[1.,0.],[1.,1.],[0.,1.],[.5,.5],[.51,.5]])
    t=Delaunay(p).simplices.copy()
    d=elementQuality(p,t); t[d['measure']<0]=t[d['measure']<0][:,[0,2,1]]
    before=elementQuality(p,t)
    after,count=collapseTriangleEdges(p,t,(),1.0,10)
    assert count==1
    q=elementQuality(p,after)
    assert np.all(q['measure']>0) and q['quality'].min()>before['quality'].min()
    assert np.isclose(q['measure'].sum(),1.) and q['size'].max()<=1.+1e-12
    assert collapseTriangleEdges(p,t,{4},1.0,10)[1]==0
    assert collapseTriangleEdges(p,t,(),.9,10)[1]==0
