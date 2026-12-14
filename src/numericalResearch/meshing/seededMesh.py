"""Geometry-derived core size and plane-preserving wall-layer meshes."""
from .inflation import meshInflatedSection, meshInflatedVolume
from .seeds import BundleSeeds
from .fittedSection import meshFittedSection


def meshSeededSection(geometry, coordinate, seeds=BundleSeeds(), zones=(), axis='z', **options):
    """Generate directly from the selected physical plane, never from volume cells.

    XY uses independent wall and gap seeds, optional inflation and core refinement.
    X/Y-normal planes are meshed independently from implicit geometry contours;
    circular transverse seeds and wall inflation do not apply to those cuts.
    """
    h=seeds.fluidSpacing(geometry)
    if axis=='z':
        return meshInflatedSection(geometry,coordinate,h,zones,seeds=seeds,**options)
    if zones or seeds.surfaceSeeds:
        raise ValueError('Inflation and named transverse surface seeds require a transverse plane')
    return meshFittedSection(geometry,coordinate,h,axis=axis,**options)


def meshSeededVolume(geometry,zRange,seeds=BundleSeeds(),zones=(),elementType="prism",**options):
    """Every node is on one of seeds.axialPlanes uniformly spaced z stations."""
    seeds = seeds.forSpan(geometry, zRange[1]-zRange[0])
    h=seeds.fluidSpacing(geometry); dz=(zRange[1]-zRange[0])/(seeds.axialPlanes-1)
    return meshInflatedVolume(geometry,h,dz,zRange,zones,seeds=seeds,elementType=elementType,**options)
