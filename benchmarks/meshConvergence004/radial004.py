"""Geometry and FE sampling for the controlled quadratic 004 radial study."""
import hashlib

import numpy as np

from numericalResearch.meshing.quadraticBasis import certifyQ8, certifyT6, derivative, q8Basis
from numericalResearch.solvers.quadraticFlowElements import axial, cellRule, transverseRule


def _columns(mesh):
    section = mesh.section
    count = len(section['angles'])
    connectivity = section['quads'].reshape(-1, count, 8)
    return connectivity, section['points'][connectivity]


def _digest(*arrays):
    out = hashlib.sha256()
    for array in arrays:
        out.update(np.ascontiguousarray(array).tobytes())
    return out.hexdigest()


def audit_layers(mesh):
    """Measure layer-centerline spacing projected on the mapped wall normal."""
    section = mesh.section
    ids, xy = _columns(mesh)
    layers, sectors = ids.shape[:2]
    flat = xy.reshape(-1,8,2)
    wall = q8Basis(-1., 0.) @ xy[0]
    tangent = derivative(q8Basis, -1., 0.)[:, 1] @ xy[0]
    sweep = np.column_stack((-wall[:, 1], wall[:, 0])) * (2*np.pi/section['pitch'])
    transverse = np.column_stack((tangent, np.zeros(sectors)))
    axial_tangent = np.column_stack((sweep, np.ones(sectors)))
    normals = np.cross(transverse, axial_tangent)
    normals /= np.linalg.norm(normals,axis=1)[:,None]
    corners = np.vstack((wall[None], q8Basis(1.,0.) @ xy))
    normal_offsets = np.einsum('lsi,si->ls', corners-wall, normals[:,:2])
    midsides = np.einsum('lsi,si->ls', q8Basis(0.,0.)@xy-wall,normals[:,:2])
    steps = np.diff(normal_offsets,axis=0)

    edge_tags = {tuple(sorted(e[:2])): str(tag) for e,tag in zip(section['edges'],section['tags'])}
    tags = np.array([edge_tags[tuple(sorted((q[0],q[3])))] for q in ids[0]])
    outer_edges = section['edges'][section['tags']=='duct']
    duct = np.linalg.norm(section['points'][outer_edges[0,0]])
    wall_radius = np.linalg.norm(wall,axis=1)
    gap = duct-wall_radius
    normal_xy = normals[:,:2]
    normal_xy2 = np.einsum('si,si->s',normal_xy,normal_xy)
    radial_product = np.einsum('si,si->s',wall,normal_xy)
    normal_gap = (np.sqrt(radial_product**2+normal_xy2*(duct**2-wall_radius**2))
                  -radial_product)/normal_xy2
    first_spoke = corners[1]-wall
    cosine = steps[0]/np.linalg.norm(first_spoke,axis=1)
    first_normal_angle = np.rad2deg(np.arccos(np.clip(cosine,-1.,1.)))

    # This is the same positive-volume quadrature quality used by the flow code.
    # Rotation leaves the screw-map quality invariant along each axial element.
    short = min(np.diff(mesh.elementZ))
    long = max(np.diff(mesh.elementZ))
    scaled = np.ones(len(flat))
    for length in (short,long):
        z = np.broadcast_to([0., length],(len(flat),2))
        for r,s,_ in transverseRule(8):
            _,_,det,_,jac = cellRule(flat,z,float(section['pitch']),r,s,0.)
            scaled = np.minimum(scaled,det/np.prod(np.linalg.norm(jac,axis=1),axis=1))
    scaled = scaled.reshape(layers,sectors)

    def spread(values, scale=1.):
        return [float(v)*scale for v in (values.min(),np.median(values),values.max())]

    groups = {}
    for name,select in (
        ('pin', tags=='pin'),
        ('wire_and_bridge', tags=='wire'),
        ('narrowest_eight_sectors', np.isin(np.arange(sectors),np.argsort(gap)[:8])),
    ):
        groups[name] = {
            'sectorCount': int(select.sum()),
            'firstCornerStep_um': spread(steps[0,select],1e6),
            'firstMidsideStep_um': spread(midsides[0,select],1e6),
            'layerStep_um_minMedianMax': [spread(step[select],1e6) for step in steps],
            'inflationCoverage_um': spread(normal_offsets[-1,select],1e6),
            'radialDuctClearance_um': spread(gap[select],1e6),
            'normalDuctClearance_um': spread(normal_gap[select],1e6),
            'firstSpokeAngleFromWallNormal_deg': spread(first_normal_angle[select]),
            'firstCellScaledJacobian': spread(scaled[0,select]),
            'allLayerScaledJacobian': spread(scaled[:,select]),
            'cornerLayersWithin100um': spread((normal_offsets[1:,select]<=100e-6).sum(axis=0)),
            'fieldPointsWithin100um': spread(
                (normal_offsets[1:,select]<=100e-6).sum(axis=0)
                +(midsides[:,select]<=100e-6).sum(axis=0)),
        }
    return {
        'sectors': sectors, 'layers': layers,
        'nominalOffsets_um': (1e6*section['distances']).tolist(),
        'wallAndAngularHash': _digest(section['angles'], xy[0][:,[0,3,7]], section['points'][outer_edges]),
        'coreGeometryHash': _digest(section['points'][section['tri']]),
        'axialHash': _digest(mesh.elementZ,mesh.fieldZ),
        'minimumQ8JacobianCertificate_m2': float(certifyQ8(section['points'],section['quads']).min()),
        'minimumT6JacobianCertificate_m2': float(certifyT6(section['points'],section['tri']).min()),
        'groups': groups,
    }


def _shape_on_spoke(coords, point, s, wall, unit):
    """Invert the physical iso-parametric map in the layer containing point."""
    radial_nodes = (coords-wall) @ unit
    ends = radial_nodes @ q8Basis(1.,s)
    distance = (point-wall) @ unit
    guess = min(int(np.searchsorted(ends,distance)),len(ends)-1)
    for j in (guess,guess-1,guess+1):
        if not 0<=j<len(ends):
            continue
        start = q8Basis(-1.,s) @ radial_nodes[j]
        radial = 2*(distance-start)/(ends[j]-start)-1
        reference = np.array([radial,s])
        for _ in range(8):
            shape = q8Basis(*reference)
            difference = shape @ coords[j]-point
            if np.linalg.norm(difference)<5e-14:
                if np.max(abs(reference)) <= 1+1e-7:
                    return j,shape
                break
            jacobian = coords[j].T @ derivative(q8Basis,*reference)
            reference -= np.linalg.solve(jacobian,difference)
    raise ValueError('Physical sample outside the matched inflation column')


def temperature_profiles(mesh, temperature, inlet_temperature):
    """Evaluate the actual quadratic field on fixed exposed-pin radial lines."""
    ids, xy = _columns(mesh)
    wall = q8Basis(-1.,0.) @ xy[0]
    radius = np.linalg.norm(wall,axis=1)
    angle = np.mod(np.arctan2(wall[:,1], wall[:,0]),2*np.pi)
    exposed = np.isclose(radius,radius.min(),rtol=0.,atol=1e-10)
    candidates = np.flatnonzero(exposed)
    distances = np.array([0.,5.,10.,20.,30.,50.,75.,100.,150.,200.,285.])
    field = np.asarray(temperature).reshape(len(mesh.fieldZ),mesh.nSection)
    profiles = []
    for target in (20.,65.,180.,295.,340.):
        delta = np.angle(np.exp(1j*(angle[candidates]-np.deg2rad(target))))
        i = candidates[np.argmin(abs(delta))]
        nodes = ids[:,i]
        coords = xy[:,i]
        direction = wall[i]/radius[i]
        sampling = []
        for distance in distances*1e-6:
            point = wall[i]+distance*direction
            j,shape = _shape_on_spoke(coords,point,0.,wall[i],direction)
            sampling.append((nodes[j],shape))
        for fraction in (.1,.5,.9):
            z = mesh.elementZ[0]+fraction*np.ptp(mesh.elementZ)
            j = int(np.searchsorted(mesh.elementZ,z)-1)
            t = 2*(z-mesh.elementZ[j])/(mesh.elementZ[j+1]-mesh.elementZ[j])-1
            planes = field[2*j:2*j+3]
            values = axial(t)[0] @ planes
            z_bounds = mesh.elementZ[j:j+2][None]
            _,grad,_,_,jac = cellRule(coords[:1],z_bounds,float(mesh.section['pitch']),-1.,0.,t)
            normal = np.cross(jac[0,:,1],jac[0,:,2])
            normal /= np.linalg.norm(normal)
            derivative_normal = -(planes[:,nodes[0]].ravel() @ grad[0]) @ normal
            profiles.append({'theta_deg': float(np.rad2deg(angle[i])), 'zOverL': fraction,
                             'wallOutwardGradient_K_m': float(derivative_normal),
                             'rise_K': [float(shape @ values[ids0]-inlet_temperature)
                                        for ids0,shape in sampling]})
    return {'distance_um': distances.tolist(), 'profiles': profiles}


def transfer_initializer(source, target, values):
    """Interpolate the old Q8 field along shared spokes on identical axial planes."""
    from scipy.sparse import csr_matrix
    from scipy.spatial import cKDTree

    source_ids = source['quads'].reshape(-1,len(source['angles']),8)
    target_ids = target['quads'].reshape(-1,len(target['angles']),8)
    nearest, match = cKDTree(source['points']).query(target['points'])
    matched = nearest <= 1e-14
    rows = np.flatnonzero(matched).tolist()
    cols = match[matched].tolist()
    weights = [1.]*len(rows)
    for i in range(len(source['angles'])):
        for s, indexes in ((-1., [0,4,1]), (0., [7,5])):
            ids = source_ids[:,i]
            coords = source['points'][ids]
            nodes = np.unique(target_ids[:,i][:,indexes])
            wall = q8Basis(-1.,s) @ coords[0]
            unit = wall/np.linalg.norm(wall)
            for node in nodes[~matched[nodes]]:
                j,shape = _shape_on_spoke(coords,target['points'][node],s,wall,unit)
                rows.extend([node]*len(shape))
                cols.extend(ids[j])
                weights.extend(shape)
                matched[node] = True
    if not np.all(matched):
        raise ValueError('Radial initializer requires identical wall angles and core geometry')
    mapping = csr_matrix((weights,(rows,cols)),shape=(len(target['points']),len(source['points'])))
    return np.stack([mapping @ plane for plane in values])


def interior_minimum(elements, temperature):
    """Locate the minimum on the same positive-weight quadrature used by the gate."""
    mesh = elements.mesh
    sampled = np.where(elements.W>0,elements.at(temperature),np.inf)
    cell,point = np.unravel_index(sampled.argmin(),sampled.shape)
    width = int(mesh.widths[cell])
    ids = mesh.cells[cell,:3*width].reshape(3,width)
    xy = mesh.section['points'][ids[0]%mesh.nSection][None]
    z_bounds = mesh.points[ids[[0,2],0],2][None]
    r,s,_ = transverseRule(width)[point//3]
    t = np.polynomial.legendre.leggauss(3)[0][point%3]
    pitch = float(mesh.section['pitch'])
    _,_,_,xyz,_ = cellRule(xy,z_bounds,pitch,r,s,t)
    x,y,z = xyz[0]
    return {
        'temperature_K': float(sampled[cell,point]),
        'zOverL': float((z-mesh.elementZ[0])/np.ptp(mesh.elementZ)),
        'coRotatingTheta_deg': float(np.rad2deg((np.arctan2(y,x)-2*np.pi*z/pitch)%(2*np.pi))),
        'radius_mm': float(1e3*np.hypot(x,y)),
    }
