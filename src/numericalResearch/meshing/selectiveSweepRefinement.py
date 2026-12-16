"""Conforming, frozen-metric refinement of matching swept triangles.

Only interior transverse edges are bisected. Both adjacent triangles must be
eligible and each parent may be split at most once per pass. New axial control
points are exact midpoints of the original curves; no geometric boundary moves.
"""
from dataclasses import dataclass
import numpy as np
from .cubicSweep import CubicSweep
from .sweptGeometryAudit import metricAudit

@dataclass(frozen=True)
class RefinementResult:
    mapping: CubicSweep
    axes: np.ndarray
    spacing: np.ndarray
    parent: np.ndarray
    eligible: np.ndarray
    report: dict


def _mapping(source, edges, triangles):
    edges = np.asarray(edges, dtype=int).reshape(-1, 2)
    triangles = np.asarray(triangles, dtype=int).reshape(-1, 3)
    p = source.points.reshape(len(source.z), source.n, 3)
    mid = p[:, edges].mean(axis=2)
    points = np.concatenate((p, mid), axis=1)
    n = points.shape[1]
    nz = len(source.z)-1
    cells = (np.column_stack((triangles, triangles+n))[:, None, :]
             + np.arange(nz)[None, :, None]*n).reshape(-1, 6)
    out = CubicSweep(points.reshape(-1, 3), cells, source.blend)
    controls = np.concatenate((source.controls, source.controls[:, :, edges].mean(axis=3)), axis=2)
    object.__setattr__(out, 'controls', controls)
    return out


def refineSweep(mapping: CubicSweep, axes: np.ndarray, spacing: np.ndarray,
                eligible: np.ndarray, threshold: float=.08, maxEdges: int|None=None,
                minImprovement: float=1e-6, batchSize: int=128) -> RefinementResult:
    """One coherent pass with inherited, never re-fitted target metrics.

    A candidate must not increase failures or reduce the minimum metric quality
    for either parent separately. At least one failure must disappear or the
    worst quality of the pair must improve. Nonconflicting candidates are ranked
    by removed failures then improvement. Boundary and ineligible-core edges
    cannot be split. All output parent indices refer to this pass's input.
    """
    nt, nz = len(mapping.tri), len(mapping.z)-1
    A = np.asarray(axes).reshape(nt, nz, 3, 3)
    S = np.asarray(spacing).reshape(nt, nz, 3)
    eligible = np.asarray(eligible, dtype=bool)
    if eligible.shape != (nt,) or not 0 < threshold <= 1 or batchSize < 1 or minImprovement <= 0 or (maxEdges is not None and maxEdges < 0):
        raise ValueError('Invalid refinement policy')
    if not np.all(np.isfinite(A)) or not np.all(np.isfinite(S)) or np.any(S <= 0):
        raise ValueError('Invalid frozen metric')
    old = metricAudit(mapping, A, S)['metric']
    bad = (old < threshold).any(axis=1)
    incidence = {}
    for i, tri in enumerate(mapping.tri):
        for j in range(3):
            u, v, w = map(int, np.roll(tri, -j))
            incidence.setdefault(tuple(sorted((u,v))), []).append((i,u,v,w))
    candidates = [(edge, pair) for edge,pair in incidence.items() if len(pair)==2
                  and all(eligible[p[0]] for p in pair) and any(bad[p[0]] for p in pair)]
    if maxEdges == 0:
        candidates = []
    ranked = []
    for start in range(0,len(candidates),batchSize):
        batch = candidates[start:start+batchSize]
        tris, parents = [], []
        for j,(edge,pair) in enumerate(batch):
            m = mapping.n+j
            for i,u,v,w in pair:
                tris.extend(((u,m,w),(m,v,w)))
                parents.extend((i,i))
        ids = np.asarray(parents)
        # Exact midpoint curves. Audit children with their respective parent metric.
        trial = _mapping(mapping, [x[0] for x in batch], tris)
        q = metricAudit(trial,A[ids],S[ids])['metric'].reshape(-1,2,2,nz)
        prev = old[ids[::2]].reshape(-1,2,nz)
        counts = (prev<threshold).sum(axis=2)-(q<threshold).sum(axis=(2,3))
        delta = q.min(axis=(2,3))-prev.min(axis=2)
        improvement = q.min(axis=(1,2,3))-prev.min(axis=(1,2))
        for j in np.flatnonzero((counts>=0).all(axis=1)&(delta>=-1e-12).all(axis=1)
                                &((counts.sum(axis=1)>0)|(improvement>=minImprovement))):
            ranked.append((int(counts[j].sum()),float(improvement[j]),start+int(j)))
    used, edges, replacement = set(), [], {}
    for _,_,j in sorted(ranked, reverse=True):
        edge,pair = candidates[j]
        if any(p[0] in used for p in pair):
            continue
        m = mapping.n+len(edges)
        edges.append(edge)
        for i,u,v,w in pair:
            used.add(i)
            replacement[i] = ((u,m,w),(m,v,w))
        if maxEdges is not None and len(edges)>=maxEdges:
            break
    tris, parents = [], []
    for i,tri in enumerate(mapping.tri):
        children = replacement.get(i,(tuple(tri),))
        tris.extend(children); parents.extend([i]*len(children))
    parent = np.asarray(parents)
    out = _mapping(mapping,edges,tris) if edges else mapping
    q = metricAudit(out,A[parent],S[parent])['metric']
    cert = out.determinantBounds()
    if cert['uncertifiedCells'] or (q<threshold).sum()>(old<threshold).sum():
        raise RuntimeError('Refinement failed final quality/positivity audit')
    report = dict(candidateEdges=len(candidates),acceptedCandidates=len(ranked),splitEdges=len(edges),
                  nodesBefore=len(mapping.points),nodesAfter=len(out.points),
                  cellsBefore=nt*nz,cellsAfter=len(out.tri)*nz,
                  failuresBefore=int((old<threshold).sum()),failuresAfter=int((q<threshold).sum()),
                  minimumBefore=float(old.min()),minimumAfter=float(q.min()),
                  bernsteinLowerBound=cert['bernsteinLowerBound'],volume=cert['volume'])
    return RefinementResult(out,A[parent],S[parent],parent,eligible[parent],report)
