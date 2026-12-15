# Measured spatial field gallery

Selected steady POD. Rendered directly from retained NPZ archives, without a CFD rerun.

The velocity arrows and scalar limits share a scale across matched closures; 004 and 007 share limits. Signed axial curl is calculated from the physical triangular velocity gradient. Wall maps show actual exposed nodes in wire-relative coordinates.

## Wall maps

![Wire-relative wall temperature](wallMaps.png)

## Laminar

![Velocity, vorticity and temperature](laminar.png)

![Matched POD error](laminarError.png)

## Prescribed SST

![Velocity, vorticity and temperature](prescribed_sst.png)

![Matched POD error](prescribed_sstError.png)

## Transported SST

![Velocity, vorticity and temperature](k_omega_sst.png)

![Matched POD error](k_omega_sstError.png)

## Provenance

| Closure | Artifact | Source workflow |
|---|---|---|
| laminar | `pod-laminar-0.5` (ID 16782595695) | [Run 49337895386](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49337895386) |
| prescribed_sst | `mixed-pod-prescribed_sst-0.125` (ID 16782449762) | [Run 49338656039](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49338656039) |
| k_omega_sst | `pod-k_omega_sst-0.25` (ID 16779689811) | [Run 49337895386](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49337895386) |
