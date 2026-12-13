"""Versioned SI bundle geometry interchange; no executable content."""
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
from .components import BundleGeometry, Duct, Pin, Wire


def geometryData(geometry):
    """Canonical expanded components, including independently configured wires."""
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
    if d.pop('schema')!='bundle-geometry-v1' or d.pop('units')!='m,deg': raise ValueError('Unsupported geometry schema/units')
    pins=[]
    for p in d['pins']:
        w=p.pop('wire'); pins.append(Pin(**p,wire=Wire(**w) if w else None))
    return BundleGeometry(tuple(pins),Duct(**d['duct']),d['length'])
