# 003 / C — Latest periodic radial, axial and angular refinement

**Six additional runs, 400 timesteps; thermal convergence still open.** [Main benchmark](../../../README.md)

## 1. Geometry and mesh

![Heated concentric constriction](../../../case.svg)
![Graded meridional mesh of preceding study](../../plots/mesh-meridional.svg)
20 kW/m²; 0.35 mm inflation thickness, growth 1.25. Latest solved L4 A192: 2,027,520 full-equivalent prisms, 10,978 independent periodic nodes. L5 and A384 are mesh-only.

## 2. Mesh quality and refinement

![Minimum mean-ratio quality](plots/quality-minQ.svg)

![First percentile quality](plots/quality-q01.svg)

![Actual worst prism triangle](plots/worstTriangle.svg)

## 3. Steady/transient spatial and timestep sensitivity

![Pressure mesh comparison](plots/mesh-dp.svg)

![Mean wall convergence](plots/mesh-wallMean.svg)

![Peak wall convergence](plots/mesh-wallMax.svg)

![Bulk temperature convergence](plots/mesh-bulkRise.svg)

![Velocity convergence](plots/mesh-rmsU.svg)

![Spatial and temporal relative field differences](plots/fieldConvergence.svg)

![Spatial thermal difference](plots/meshTemperatureDifference.svg)

L3→L4: ≈7.5% velocity and ≈13.6% thermal-field changes. No accepted thermal reference.

## 4. Results

![Mean wall temperature history](plots/history-wallMean.svg)

![Peak wall temperature history](plots/history-wallMax.svg)

![Bulk rise history](plots/history-bulkRise.svg)

![Pressure loss history](plots/history-dp.svg)

![Velocity history](plots/history-rmsU.svg)

![Closure velocity differences](plots/modelVelocityDifference.svg)

![Closure temperature differences](plots/modelTemperatureDifference.svg)

[Mesh quality CSV](meshQuality.csv) · [Final results](finalResults.csv) · [Histories](histories.csv) · [Field samples](fieldSamples.csv) · [Detailed record](DETAILS.md)
