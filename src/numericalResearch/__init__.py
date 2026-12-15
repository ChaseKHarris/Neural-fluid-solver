"""Independent numerical research toolkit.

Lazy public exports allow execution configuration before importing numeric
libraries. Public Model and material imports remain normal Python imports.
"""
from importlib import import_module

_EXPORTS={
    **{name:".model" for name in ("Model","ModelResults","ProjectionSettings","DevelopedInlet")},
    **{name:".materials" for name in ("Material","Liquid","Water","LiquidSodium","Solid","Steel")},
}
__all__=list(_EXPORTS)


def __getattr__(name):
    if name not in _EXPORTS:
        raise AttributeError(name)
    value=getattr(import_module(_EXPORTS[name],__name__),name)
    globals()[name]=value
    return value
