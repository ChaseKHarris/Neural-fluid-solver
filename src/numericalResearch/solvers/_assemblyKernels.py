"""FP64 CPU kernels. Independent element and CSR-entry outputs are race-free."""
import numpy as np
from numba import njit, prange


@njit(cache=True,parallel=True)
def bilinear(weights,a,b):
    ne,nq,na=a.shape
    out=np.empty((ne,na,na),np.float64)
    for e in prange(ne):
        for i in range(na):
            for j in range(na):
                value=0.
                for q in range(nq):
                    value+=weights[e,q]*a[e,q,i]*b[e,q,j]
                out[e,i,j]=value
    return out


@njit(cache=True,parallel=True)
def diffusion(weights,coefficient,gradient):
    ne,nq,na,nd=gradient.shape
    out=np.empty((ne,na,na),np.float64)
    for e in prange(ne):
        for i in range(na):
            for j in range(na):
                value=0.
                for q in range(nq):
                    for d in range(nd):
                        value+=weights[e,q]*coefficient[e,q]*gradient[e,q,i,d]*gradient[e,q,j,d]
                out[e,i,j]=value
    return out


@njit(cache=True,parallel=True)
def load(weights,test,value):
    ne,nq,na=test.shape
    out=np.empty((ne,na),np.float64)
    for e in prange(ne):
        for i in range(na):
            v=0.
            for q in range(nq):
                v+=weights[e,q]*test[e,q,i]*value[e,q]
            out[e,i]=v
    return out


@njit(cache=True,parallel=True)
def gather(values,order,offsets):
    out=np.empty(len(offsets)-1,np.float64)
    for i in prange(len(out)):
        v=0.
        for k in range(offsets[i],offsets[i+1]):
            v+=values[order[k]]
        out[i]=v
    return out
