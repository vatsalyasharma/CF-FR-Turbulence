# Kimmel cone, Tu 1.0 %, P3 with subcell order blending on the sharp tip

The P2 order-blending case (`../Tu100_P2_OB`, whose README gives the full recipe, the build requirement and the run chain) with only these lines changed:

| Case-file key | P2 | P3 |
|---|---|---|
| `Simulator.SubSysMesh.Null.MeshUpgrade.PolynomialOrder` | `P2` | `P3` |
| `Simulator.SubSystem.FluxReconstruction.Data.VCJH.CFactor` | `0.0296296` | `0.000952381` |
| `Simulator.SubSystem.FluxReconstruction.Data.Wall.WallDist` | `3.381e-6` | `2.0829553e-6` |
| `Simulator.SubSystem.AbsoluteNormAndMaxIter.MaxIter` | `3000` | `2500` |

`CFactor` is the VCJH spectral-difference value c_SD(p) = 2p / ((2p+1)(p+1)(a_p p!)^2), a_p = (2p)! / (2^p (p!)^2). `WallDist` is the first Gauss-Legendre point of the 3e-5 m wall cell, 3e-5 (1 + ξ_1) / 2.

## Run

```
cd testcases/gamma_alpha_cones/kimmel_cone/Tu100_P3_OB
cp ../Tu100_P2_OB/reference_solution.CFmesh restart.CFmesh    # P2 result, raised to P3 on reading
mpirun -np 24 $CF_BUILD/apps/Solver/coolfluid-solver --conf solver.xml \
    --bdir $PWD --scase $PWD/case.CFcase --ldir $CF_BUILD/dso
```

Check `run.log` as for P2: the wall command must be `ConvBndCorrectionsRHSJacobGAWallSubcellBlending`, with no `Choosing` fallback.

## Files

- `reference_wall.dat`: wall heat flux at step 2500 (540 points).
- `reference_solution.CFmesh`: the P3 solution at step 2500 (`SOL_POLYORDER 3`), the start for P4.

## Result and convergence

Onset 3.05e6 and peak 4.16e6 (P2: 3.04e6 / 4.19e6; P1: 3.13e6 / 4.25e6). Peak St 1.1 % below P2, laminar within 0.3 % at x 0.2-0.45 m, turbulent 1.1-1.6 % lower. Reference run: 24 ranks, 19.4 h; four step-size cuts (steps 534, 993, 1842, 2123), CFL never above 8.6; wall heat flux over the last 250 steps changed by a median 0.05 %, up to 3 % near the tip.
