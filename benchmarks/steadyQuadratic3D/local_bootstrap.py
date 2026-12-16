"""Offline local experiment only; ordinary repository execution imports normally."""
import sys, types
from pathlib import Path
def activate():
    try:
        import shapely
    except ImportError:
        import numericalResearch
        root=Path(numericalResearch.__file__).parent
        for name in ["meshing","solvers","geometry"]:
            mod=types.ModuleType("numericalResearch."+name);mod.__path__=[str(root/name)]
            sys.modules[mod.__name__]=mod
