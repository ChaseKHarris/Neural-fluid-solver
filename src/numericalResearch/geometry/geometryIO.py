"""Versioned SI bundle geometry interchange; no executable content."""
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
from .components import BundleGeometry, Duct, Pin, Wire
from .domains import Domain, PrimitiveDomain, BooleanDomain, DomainKind
from .shapes import Cylinder, PolygonSurface, HelicalWire, Rectangle


def _domainData(region: Domain) -> dict:
    """Canonical recursive geometry and physical-role representation."""
    if isinstance(region, PrimitiveDomain):
        return dict(type="primitive", name=region.name, role=region.kind.value,
                    shape=type(region.shape).__name__, dimensions=asdict(region.shape),
                    z0=region.z0, z1=region.z1, surfaceName=region.surfaceName)
    return dict(type=region.operation, left=_domainData(region.left), right=_domainData(region.right))


def _readDomain(data: dict) -> Domain:
    if data["type"] == "primitive":
        shapes = {cls.__name__: cls for cls in (Cylinder, PolygonSurface, HelicalWire, Rectangle)}
        shape = shapes[data["shape"]](**data["dimensions"])
        return PrimitiveDomain(data["name"], shape, DomainKind(data["role"]),
                               data["z0"], data["z1"], data["surfaceName"])
    return BooleanDomain(data["type"], _readDomain(data["left"]), _readDomain(data["right"]))


def geometryData(geometry):
    """Canonical expanded components, including independently configured wires."""
    if isinstance(geometry, Domain):
        return dict(schema="domain-csg-v1", units="m,deg", expression=_domainData(geometry))
    return dict(schema='bundle-geometry-v1', units='m,deg', length=float(geometry.length),
                duct=asdict(geometry.duct), pins=[asdict(p) for p in geometry.pins])


def geometryFingerprint(geometry):
    raw=json.dumps(geometryData(geometry),sort_keys=True,separators=(',',':'),allow_nan=False)
    return hashlib.sha256(raw.encode()).hexdigest()


def exportGeometry(geometry,path):
    path=Path(path); path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(geometryData(geometry),indent=2,allow_nan=False)+'\n'); return path


def importGeometry(path):
    d=json.loads(Path(path).read_text())
    if d.get('schema') == 'domain-csg-v1' and d.get('units') == 'm,deg':
        return _readDomain(d['expression'])
    if d.pop('schema')!='bundle-geometry-v1' or d.pop('units')!='m,deg': raise ValueError('Unsupported geometry schema/units')
    pins=[]
    for p in d['pins']:
        w=p.pop('wire'); pins.append(Pin(**p,wire=Wire(**w) if w else None))
    return BundleGeometry(tuple(pins),Duct(**d['duct']),d['length'])
