import numpy as np
from types import SimpleNamespace
def pin(wrapped):
    # Use the public Pin/Wire geometry API when project dependencies are available.
    try:
        from numericalResearch.geometry.components import Pin,Wire
        return Pin("pin",(0.,0.),.00762,Wire("wire",.0015,.0508,overlap=.0001,junctionFill=.7) if wrapped else None)
    except ImportError:
        # Minimal geometry-only fixture for offline standalone execution; the
        # tangent endpoints are the same equations as HelicalWire.bridge.
        R=.00381;r=.00075;d=R+r-.0001
        xi=(d*d+R*R-r*r)/(2*d);yi=np.sqrt(R*R-xi*xi)
        beta=.3*np.arctan2(yi,xi-d)+.7*np.arccos((R-r)/d)
        n=np.array([np.cos(beta),np.sin(beta)]);t=np.array([-n[1],n[0]])
        W=np.array([d,0.])+r*n;h=d*n[0]+r;P=h*n-np.sqrt((R-h)*(R+h))*t
        bridge=np.array([P,W,W*[1,-1],P*[1,-1]])
        wire=SimpleNamespace(diameter=2*r,pitchLength=.0508,handedness=1,center=lambda p,z:np.array([d,0.]),bridge=lambda p,z:bridge)
        return SimpleNamespace(radius=R,center=(0.,0.),wire=wire if wrapped else None)

