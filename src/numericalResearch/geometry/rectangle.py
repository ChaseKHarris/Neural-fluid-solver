from dataclasses import dataclass
import numpy as np

@dataclass(frozen=True)
class RectangleGrid:
    """Uniform rectangular interior-node mesh. lengthX, lengthY [m]; cellsX, cellsY are interior node counts [1]."""
    lengthX: float = 1.0
    lengthY: float = 1.0
    cellsX: int = 31
    cellsY: int = 31

    def __post_init__(self):
        if not all(np.isfinite(v) and v > 0 for v in (self.lengthX,self.lengthY)):
            raise ValueError('Lengths must be positive and finite')
        if not all(isinstance(n,int) and n >= 2 for n in (self.cellsX,self.cellsY)):
            raise ValueError('At least two interior nodes per direction required')

    def coordinates(self):
        """Return interior coordinates x, y [m], with shape (cellsY, cellsX)."""
        return np.meshgrid(np.linspace(0,self.lengthX,self.cellsX+2)[1:-1],np.linspace(0,self.lengthY,self.cellsY+2)[1:-1])
