# Measured spatial field gallery

Cartesian steady. Rendered directly from retained NPZ archives, without a CFD rerun.

The velocity arrows and scalar limits share a scale across matched closures; 004 and 007 share limits. Signed axial curl is calculated from the physical triangular velocity gradient. Wall maps show actual exposed nodes in wire-relative coordinates.

## Wall maps

![Wire-relative wall temperature](wallMaps.png)

## Laminar

![Velocity, vorticity and temperature](laminar.png)

## Prescribed SST

![Velocity, vorticity and temperature](prescribed_sst.png)

## Transported SST

![Velocity, vorticity and temperature](k_omega_sst.png)

## Provenance

| Closure | Artifact | Source workflow |
|---|---|---|
| laminar | `wrapped-pin-laminar` (ID 16770000739) | [Run 49319171793](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49319171793) |
| prescribed_sst | `wrapped-pin-prescribed_sst` (ID 16767389028) | [Run 49319171793](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49319171793) |
| k_omega_sst | `wrapped-pin-k_omega_sst` (ID 16768544100) | [Run 49319171793](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49319171793) |
