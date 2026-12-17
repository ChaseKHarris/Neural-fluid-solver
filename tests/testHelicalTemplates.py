import numpy as np

from numericalResearch.solvers.helicalTemplates import HelicalTemplates


def test_identical_helix_templates_do_not_combine_unequal_spans_or_sections():
    cells=np.array([[1,2],[3,4],[1,2],[3,4],[1,2],[3,4]])
    z=np.repeat([[0.,.25],[.25,.5],[.5,1.]],2,axis=0)
    t=HelicalTemplates(cells,z)
    assert len(t.representatives)==4
    assert t.indices[0]==t.indices[2]
    assert t.indices[0]!=t.indices[1]
    assert t.indices[0]!=t.indices[4]
    g=np.tile([1.,0.,3.],(4,1,1))
    out=t.gradient(g,1.)
    np.testing.assert_allclose(out[0,0],[1.,0.,3.],atol=1e-14)
    np.testing.assert_allclose(out[2,0],[0.,1.,3.],atol=1e-14)
