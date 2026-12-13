"""Historical one-step input adapter. New cases use annularDomain."""
from .annularDomain import AnnularDomain, annularDomain


def StepGeometry(a: float = .00762, b: float = .0127, c: float = .01016,
                 length: float = .0254, z0: float = .01016, z1: float = .01524) -> AnnularDomain:
    """Translate historical inputs to the generic annular geometry."""
    return annularDomain(a, b, length, ((z0, c), (z1, a)))
