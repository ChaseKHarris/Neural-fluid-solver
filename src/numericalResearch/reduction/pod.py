import numpy as np

def fitPod(snapshots, rank):
    """Fit centered POD to a (sample, feature) array [U], rank [1]. Return mean [U], orthonormal basis [1], singular values [U]. All features must share a consistent unit U."""
    data=np.asarray(snapshots,dtype=float)
    if data.ndim!=2 or not np.isfinite(data).all() or not 1<=rank<=min(data.shape):
        raise ValueError('Invalid snapshots or rank')
    mean=data.mean(axis=0); _,s,v=np.linalg.svd(data-mean,full_matrices=False)
    return mean,v[:rank].T,s

def reconstructPod(snapshots, mean, basis):
    """Project and reconstruct snapshots [U] using mean [U] and basis [1]."""
    return (np.asarray(snapshots)-mean)@basis@basis.T+mean
