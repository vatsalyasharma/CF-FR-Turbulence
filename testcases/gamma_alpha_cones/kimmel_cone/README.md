# Kimmel cone: 7°, M 7.93, Tu sweep

- Mesh: `meshes/kimmel_cone/kimmel_cone_q2_tip.msh` (7,560 Q2 cells, refined at the tip).
- `start_solution.CFmesh`: a settled P1 solution at Tu 1.0 % with the same settings. Every case starts from it.
- Cases: `Tu100`, `Tu075`, `Tu050`, `Tu025` (Tu 1.0, 0.75, 0.5 and 0.25 %), 3000 steps each.
- `Tu075` was run in two stages: 3000 steps from `start_solution.CFmesh`, then another 3000 steps from the result of the first stage (copied to `restart.CFmesh`). Its `reference_wall.dat` is the end of the second stage.

## Result

Onset and peak by the rule in `../README.md`, as Re_s (free-stream Reynolds number on the length along the surface):

| Tu | This code (P1): onset / peak (St at the peak) | Vandenhoeck's thesis (FR P3, Fig. 8.26b): onset / peak |
|---|---|---|
| 1.0 % | 3.13e6 / 4.25e6 (1.57e-3) | 1.61e6 / 2.25e6 |
| 0.75 % | 4.42e6 / 5.72e6 (1.50e-3) | 1.92e6 / 2.74e6 |
| 0.5 % | laminar to the end of the cone | 2.91e6 / 3.96e6 |
| 0.25 % | laminar to the end of the cone | laminar |

Vandenhoeck's figure also has Tu 0.375 % (4.08e6 / 5.48e6) and 0.625 % (2.30e6 / 3.23e6).

## Experiment

Kimmel's measurements, as plotted in McKeel's thesis (Virginia Tech, 1996, Fig. 4.28) and in Vandenhoeck's thesis (Fig. 8.26b), ±10 %. Re is 6.6e6 per metre of the plotted x, within 1 % of Re_s.

- St stays at the laminar level, with scatter, up to Re ≈ 3.0e6.
- It rises steeply between 3.2e6 and 4.0e6.
- It peaks at 1.50–1.56e-3 at Re 4.0–4.35e6, then falls to 1.2–1.5e-3.
- The free-stream Tu of the tunnel is not known.

## Comparison

- At Tu 1.0 % this code puts the heat-flux peak where the experiment has it: 4.25e6 against 4.0–4.35e6, at about the measured level (1.57e-3 against 1.50–1.56e-3).
- Vandenhoeck's P3 results agree with the experiment at Tu 0.5 %, the value he chose in his thesis.
- So for the same transition location this code needs about twice the Tu of Vandenhoeck's results.

## P2 with order blending (`Tu100_P2_OB`)

The Tu 1.0 % case at P2: the P1 start solution is upgraded to P2 on reading (`MeshUpgrade`), and the shock is captured by subcell order blending instead of LLAV. Run it like the others (`cp ../start_solution.CFmesh restart.CFmesh`); the reference used 16 ranks and 3000 steps (9.6 h).

- **What makes P2 work on the sharp tip:**
  - order blending (`UseSubcellBlending = true`, `PreProcessCom = OrderBlending`, sensor on p, S0 3, Kappa 1, VanAlbada subcell finite volumes below Mach 1), with `ConvSolveCom = ConvRHSJacobNS` and `DiffSolveCom = DiffRHSJacobTurb`;
  - the blended γ-α wall command `ConvBndCorrectionsRHSJacobGAWallSubcellBlending`, registered in `extra_plugins/WallFluxProbeGA.cxx`; without it the solver falls back silently to a generic blended wall;
  - VCJH `CFactor = 0.0296296` (the spectral-difference value at P2), an α floor of 0.3 α∞ (`PhysicalityEuler2D.MinTurbVars`), at most 50 % change of α per update (`BoundedVars = 7`, `BoundedVarsEtaMax = 0.5`), PCASM with 100 Krylov vectors, CFL from 0.5 to 10, `Wall.WallDist` = the first P2 solution point (3.381e-6 m).
- **Result:** onset 3.04e6 and peak 4.19e6 (St 1.56e-3), against 3.13e6 / 4.25e6 at P1 (one wall point). Laminar heat flux 0.2-1.3 % below P1, turbulent within 1-3 %. P2 confirms the P1 transition.
- **Convergence:** the wall heat flux stopped changing from about step 1000 (largest change over the last 250 steps 1.2 %). The residuals do not fall: the step size reaches CFL 10 and is cut back to 1 four times (steps 881, 2047, 2511, 2986); the damped updates sit in the shock layer at x = 0.08-0.11 m, not at the tip or in the transition zone.

## P3 with order blending (`Tu100_P3_OB`)

The P2 case with four lines changed: `MeshUpgrade.PolynomialOrder = P3`, `Data.VCJH.CFactor = 0.000952381` (the spectral-difference value at P3), `Data.Wall.WallDist = 2.0829553e-6` (the first P3 solution point of the 3e-5 m wall cell) and `MaxIter = 2500`. It starts from the P2 solution: `cp ../Tu100_P2_OB/reference_solution.CFmesh restart.CFmesh`. The reference used 24 ranks, 2500 steps, 19.4 h. `reference_solution.CFmesh` in the folder is the P3 result (the start for P4).

- **Result:** onset 3.05e6 (P2 3.04e6, the same wall point), peak 4.16e6 (P2 4.19e6, one wall point), peak St 1.1 % below P2; laminar heat flux at x 0.2-0.45 m within 0.3 % of P2, turbulent 1.1-1.6 % lower. The onset moves 3 % from P1 to P2 and 0.1 % from P2 to P3: the result is converged in order.
- **Convergence:** less clean than P2. Four step-size cuts to a tenth (steps 534, 993, 1842, 2123), CFL never above 8.6. Over the last 250 steps the wall heat flux changed by a median 0.05 %; the tip region (x 0.05-0.2 m) still moved by up to 3 %, and the turbulent heat flux drifted about 1 % down over the run, levelling off.

## Start-solution check

The Tu 1.0 % case was also run from a fully laminar start: 1500 steps with the wall forced laminar (`Data.Wall.EnforceLaminar = true`, `Source.WallLawLaminarUntilX = 1e30`), which made the boundary layer laminar along the whole cone, then 3000 steps of the Tu 1.0 % case. The transition re-formed at the same place: onset 3.13e6, peak 4.25e6, wall heat flux within 0.02 % of `Tu100/reference_wall.dat`. The transition point does not depend on the start solution.
