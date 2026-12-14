from numericalResearch.geometry import RingPositionGrid
import numpy as np
import pytest

def test_ring_grid_roundtrip():
    grid=RingPositionGrid(.0127,3,-30.,(.001,.002))
    assert len(grid.addresses())==37
    assert grid.xy(1,1)==(.001,.002)
    assert np.allclose(grid.xy(2,1),np.array(grid.origin)+.0127*np.array([np.sqrt(3)/2,.5]))
    for address in grid.addresses():
        assert grid.address(grid.axial(*address))==address
        assert grid.addressFromXY(grid.xy(*address))==address
    with pytest.raises(ValueError): grid.xy(2,7)
    with pytest.raises(ValueError): grid.addressFromXY((.0011,.002))
