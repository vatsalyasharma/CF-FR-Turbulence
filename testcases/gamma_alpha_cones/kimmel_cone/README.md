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

## Start-solution check

The Tu 1.0 % case was also run from a fully laminar start: 1500 steps with the wall forced laminar (`Data.Wall.EnforceLaminar = true`, `Source.WallLawLaminarUntilX = 1e30`), which made the boundary layer laminar along the whole cone, then 3000 steps of the Tu 1.0 % case. The transition re-formed at the same place: onset 3.13e6, peak 4.25e6, wall heat flux within 0.02 % of `Tu100/reference_wall.dat`. The transition point does not depend on the start solution.
