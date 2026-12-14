"""Immutable geometry components and parametric assembly factories."""
from .components import Pin, Wire, Duct, BundleGeometry
from .helicalBundle import HelicalBundle

from .geometryIO import exportGeometry, importGeometry, geometryFingerprint

from .secondary import secondaryBridges

from .fields import clearance

from .planes import AxisPlane, planePolygon

from .annularDomain import AnnularDomain, annularDomain

from .shapes import Cylinder, PolygonSurface, HelicalWire, Rectangle

from .domains import Domain, DomainKind, PrimitiveDomain, BooleanDomain, FluidDomain, StructuralDomain

from .lattice import RingPositionGrid
