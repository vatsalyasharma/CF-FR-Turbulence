# Kimmel cone: 7°, M 7.93, Tu sweep

- Mesh: `meshes/kimmel_cone/kimmel_cone_q2_tip.msh` (7,560 Q2 cells, refined at the tip; made by `meshes/kimmel_cone/make_cone_mesh.py`).
- `start_solution.CFmesh`: a settled P1 solution at Tu 1.0 % with the same settings. Every case starts from it.
- Cases: `Tu100`, `Tu075`, `Tu050`, `Tu025` (Tu 1.0, 0.75, 0.5 and 0.25 %), 3000 steps each.
- `Tu075` was run in two stages: 3000 steps from `start_solution.CFmesh`, then another 3000 steps from the result of the first stage (copied to `restart.CFmesh`). Its `reference_wall.dat` is the end of the second stage.

## Result

Transition onset (start of the heat-flux rise), as Re based on free-stream conditions and length along the surface:

| Tu | This code (P1) | Vandenhoeck's thesis (FR P3, same model family) |
|---|---|---|
| 1.0 % | 3.3e6 (Kimmel's experiment: about 3.3e6) | 1.7e6 |
| 0.75 % | 5.0e6 | 2.0e6 |
| 0.5 % | laminar to the end of the cone | 3.0e6 |
| 0.25 % | laminar to the end of the cone | laminar |

At Tu 1.0 % this code matches the experiment. For a given transition location it needs about twice the Tu of Vandenhoeck's results.
