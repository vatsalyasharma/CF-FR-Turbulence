# Kimmel cone, Tu 1.0 %, P2 with subcell order blending on the sharp tip

| | |
|---|---|
| Model | SST γ-α, model version 2025, the same settings as `../Tu100` (P1) |
| Mesh | `meshes/kimmel_cone/kimmel_cone_q2_tip.msh`: the same 7,560 Q2 cells (30,623 nodes) as P1. The order is raised on this mesh at start-up; no cell is split |
| Order | P2 (9 solution points per cell, 68,040 in all) |
| Shock capturing | subcell order blending (LLAV off) |
| Reference run | 16 MPI ranks, 3000 steps, 9.6 h |

## Files

- `case.CFcase`, `solver.xml`: the P2 case.
- `reference_wall.dat`: the wall heat flux at step 3000 (same columns as the other cases).
- `reference_solution.CFmesh`: the P2 solution at step 3000 (mesh and solution together, `SOL_POLYORDER 2`). It is the start for a P3 run.

## Build requirement

Order blending asks for a blended version of each wall command. The γ-α wall's blended command, `ConvBndCorrectionsRHSJacobGAWallSubcellBlending`, is registered in `source/extra_plugins/WallFluxProbeGA.cxx`. Build `libWallFluxProbeGA.so` from this source (compile line in `build/README.md`). With an older library the solver falls back without an error to the generic blended wall command and loses the γ-α wall treatment. Check `run.log` after start-up:

```
grep -a -E "convective command|^ConvBndCorrections|Choosing" run.log
```

It must show `ConvRHSJacobNSSubcellBlending` and `ConvBndCorrectionsRHSJacobGAWallSubcellBlending`, and no line with `Choosing`.

## Run from the P1 result (the route of the reference)

```
export CF_BUILD=/path/to/build-fr
cd testcases/gamma_alpha_cones/kimmel_cone/Tu100_P2_OB
cp ../start_solution.CFmesh restart.CFmesh      # the settled P1 Tu 1.0 % solution
mpirun -np 16 $CF_BUILD/apps/Solver/coolfluid-solver --conf solver.xml \
    --bdir $PWD --scase $PWD/case.CFcase --ldir $CF_BUILD/dso
```

The case has two subsystems. `SubSysMesh` reads `restart.CFmesh` on rank 0, raises it to P2 (`MeshUpgrade.PolynomialOrder = P2`, `UpgradeInit = true`, `DivideElements = 1`, `GeoPolynomialOrder = P2`) and writes `upgraded.CFmesh`; the solver subsystem reads that file. For P3, start from `reference_solution.CFmesh` with `PolynomialOrder = P3`, `VCJH.CFactor = 0.000952381` and `Wall.WallDist = 2.083e-6`.

## Run from scratch: the full chain

Each stage is a separate run that starts from the previous stage's last `final-iter_*.CFmesh` (copied to `restart.CFmesh`): the options are read at start-up. The P1 start solution of this folder was made this way (on an earlier version of the mesh without the tip refinement, then carried over).

1. **P0, laminar, from the free stream.** Read the Gmsh mesh on rank 0: `SubSysMesh.CFmeshFileReader.convertFrom = Gmsh2CFmesh`, `Gmsh2CFmesh.Discontinuous = true`, `MeshUpgrade.PolynomialOrder = P0`, `GeoPolynomialOrder = P2`, `UpgradeInit = false`. Fill the domain with the inflow state: `FluxReconstruction.InitNames = InField`, `InField.Def` = p, u, v, T, k, ln ω, γ = 1, α. Laminar switches on: `Data.Wall.EnforceLaminar = true`, `Source.WallLawLaminarUntilX = 1e30`. No LLAV at P0: `ConvSolveCom = ConvDiffRHSJacobTurb`, `AddArtificialViscosity = false`. `Wall.WallDist` = half the first cell height (1.5e-5 m). CFL 0.5, ×1.02 up to 50; 1000–2000 steps.
2. **P1, laminar, from the P0 solution.** `MeshUpgrade.PolynomialOrder = P1`, `UpgradeInit = true`, `InitNames = NoInit`. Laminar switches still on. LLAV on: `ConvSolveCom = ConvDiffLLAVRHSJacobTurb`, `AddArtificialViscosity = true`, `S0 = -1`, `Kappa = 1`, `Peclet = 2`, `UseWallCutOff = true`, `WallCutOffDistance = 0.0001`. `Wall.WallDist = 6.34e-6`. CFL 5, ×1.01 up to 30; about 1500 steps, until the laminar heat flux stops changing.
3. **P1, transition on, from the P1 laminar solution** (= `../Tu100/case.CFcase`): no upgrade; `EnforceLaminar = false` and the `WallLawLaminarUntilX` line removed; the target inlet Tu in `Data.Inlet.TurbVars` (k = 1.5 (Tu U)², ω = ρk/(200 μ), γ = 1, α = α_cr(Tu, M)); `EGammaWallSource = true`, `KarschSpotGrowth = true`, `EGammaArtificialDiffusion = 1.0`, `EGammaADWallGammaStart = 0.5`. CFL 2, ×1.005 up to 10; 3000–6000 steps, until the wall heat flux changes by less than about 0.1 % over 500 steps.
4. **P2 with order blending, from the stage-3 solution:** this case.

A run of the Tu 1.0 % case from a fully laminar boundary layer re-forms the transition at the same place as from a transitional start (see `../README.md`), so the start solution does not set the result.

## What this case changes against the P1 case

| Case-file key | P1 (`../Tu100`) | P2 (this case) | Why |
|---|---|---|---|
| order | read as P1 | `SubSysMesh` + `MeshUpgrade.PolynomialOrder = P2`, `UpgradeInit = true` | raise the order on the same mesh |
| `Data.AddArtificialViscosity` | `true` (LLAV) | `false` | LLAV is off within 0.1 mm of the wall, where the tip shock starts |
| `UseSubcellBlending`, `PreProcessCom` | — | `true`, `OrderBlending` | order blending |
| `OrderBlending.*` | — | `ModalMonitoredExpression = p`, `S0 = 3.0`, `Kappa = 1.0`, `AlphaMin = 0.01`, `AlphaMax = 1.0`, `NeighborWeight = 0.5`, `NbSweeps = 1`, `RelaxationFactor = 0.5` | shock sensor on pressure |
| `ConvRHSJacobNSSubcellBlending.*` | — | `FaceFluxBlending = true`, `SubcellReconstruction = Linear`, `SubcellLimiter = VanAlbada`, `SubcellReconstructionVar = Puvt`, `SubcellReconstructionMachMax = 1.0` | robust sub-cell finite volumes |
| `ConvSolveCom`, `DiffSolveCom` | `ConvDiffLLAVRHSJacobTurb`, `Null` | `ConvRHSJacobNS`, `DiffRHSJacobTurb` | the LLAV command has no blended form |
| `Data.VCJH.CFactor` | `0` | `0.0296296` | spectral-difference value at P2 |
| `Data.Wall.WallDist` | `6.3397e-6` | `3.381e-6` | first P2 solution point of the 3e-5 m wall cell |
| `PhysicalityEuler2D.MinTurbVars` | `-1e30 -1e30 -1e30 -1e30` | `-1e30 -1e30 -1e30 12458.0` | α floor 0.3 α∞ |
| `PhysicalityCFLUpdateSol.BoundedVars`, `BoundedVarsEtaMax` | — | `7`, `0.5` | α changes by at most 50 % per update |
| `PETSC.Data.PCType`, `NbKrylovSpaces` | `PCBJACOBI`, `50` | `PCASM`, `100` | block Jacobi failed at P2 |
| `NewtonIterator.Data.CFL.Value` | `2.0` | `0.5` (×1.005 up to 10) | gentle start after the upgrade |

## Result and convergence

Onset 3.04e6 and peak 4.19e6 (St 1.56e-3), against 3.13e6 / 4.25e6 at P1. The wall heat flux stopped changing from about step 1000 (largest change over the last 250 steps 1.2 %). The residuals do not fall: the step size reaches CFL 10 and is cut back to 1 four times (steps 881, 2047, 2511, 2986); the damped updates sit in the shock layer at x = 0.08–0.11 m. Details in `../README.md`.
