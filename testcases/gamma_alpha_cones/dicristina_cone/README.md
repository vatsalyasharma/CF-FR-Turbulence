# DiCristina cone: 8°, M 10.2, AoA 0, Tu sweep

- Mesh: `meshes/dicristina_cone/dicristina_cone_q2_tip.msh` (7,560 Q2 cells; the Kimmel mesh made at 8° with the same cell layout: `CONE_DEG=8 OUTER_DEG=14 X_END=1.0 python3 make_cone_mesh.py 120 56 3.0e-3 3.0e-5 dicristina_cone_q2_tip 3e-4 10`).
- `start_solution.CFmesh`: the settled Kimmel Tu 1.0 % solution mapped onto this mesh (same node numbering) and scaled to these conditions (pressure, temperature, velocity and turbulence by the ratios of the free-stream and wall values). Every case starts from it.
- Cases, 6000 steps each:

| Folder | Tu | Notes |
|---|---|---|
| `Tu100` | 1.0 % | |
| `Tu075` | 0.75 % | |
| `Tu075_nsigma4` | 0.75 % | `SpotGrowthScale = 0.25` (β/4, i.e. nσ/16 as in Vandenhoeck's thesis, section 8.5.1) |
| `Tu050` | 0.5 % | |
| `Tu037` | 0.37 % | |

## Result

Re_x below is based on the boundary-layer edge conditions, Re_e = 1.50 Re∞ (Taylor–Maccoll, shock 10.3°), times the length along the surface; this is the convention under which the laminar heat flux agrees with Vandenhoeck's thesis (Fig. 8.44) to about 3 %.

| Case | This code (P1): heat-flux rise at Re_x | Vandenhoeck (FR P3) | Settled? |
|---|---|---|---|
| Tu 1.0 % | about 5.5e6; turbulent St 1.9e-3 falling to 1.7e-3 | 1.8e6 | in practice yes; the start of the rise still moves slightly |
| Tu 0.75 % | about 8e6, the last 5 % of the cone | 2.3e6 | no: the short turbulent patch at the end keeps changing |
| Tu 0.75 %, nσ/4 | laminar to the end | 3.0e6 | yes |
| Tu 0.5 % | laminar to the end | 4.2e6 | yes |
| Tu 0.37 % | laminar to the end | 5.5e6 | yes |

The experiment (DiCristina) starts transition at about Re_x 5.5–6e6. As on the Kimmel cone, this code transitions much later than Vandenhoeck's results for the same Tu. The run logs show that the onset criterion (τ_w* ≤ α) is met late, so the difference is mostly in the onset, not in the growth after it.
