# Measured spatial field gallery

257-plane mapped steady. Rendered directly from retained NPZ archives, without a CFD rerun.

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
| laminar | `helical-laminar-257` (ID 16778516272) | [Run 49331909299](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49331909299) |
| prescribed_sst | `helical-prescribed_sst-257` (ID 16780135270) | [Run 49331909299](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49331909299) |
| k_omega_sst | `helical-k_omega_sst-257` (ID 16778221702) | [Run 49331909299](https://github.com/ChaseKHarris/Neural-fluid-solver/actions/runs/49331909299) |
