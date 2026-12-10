# DiCristina cone: 8°, M 10.2, AoA 0, Tu sweep

- Mesh: `meshes/dicristina_cone/dicristina_cone_q2_tip.msh` (7,560 Q2 cells; the Kimmel mesh at 8°, with the same cell layout and numbering).
- `start_solution.CFmesh`: the settled Kimmel Tu 1.0 % solution mapped onto this mesh (same node numbering) and scaled to these conditions (pressure, temperature, velocity and turbulence by the ratios of the free-stream and wall values). Every case starts from it.
- Cases, 6000 steps each:

| Folder | Tu | Notes |
|---|---|---|
| `Tu100` | 1.0 % | |
| `Tu075` | 0.75 % | |
| `Tu075_beta4` | 0.75 % | `SpotGrowthScale = 0.25`: the spot-growth parameter β divided by 4, Vandenhoeck's "β/4" setting (thesis section 8.5.1). Since β ∝ √(nσ), this is the curve labelled nσ/16 in his Fig. 8.44. |
| `Tu050` | 0.5 % | |
| `Tu037` | 0.37 % | |

- `ConvTerm.rhoInf` in the case files was corrected on 2026-12-10 from the Kimmel value to 0.014973 kg/m³ (= p∞ / (R T∞)). The solver reads this key only for purely incompressible flow, so the reference results are unchanged.

## Result

Onset and peak by the rule in `../README.md`, as Re_s = 6.89e6 s (free-stream; the `Re_s` column of `reference_wall.dat`).

Vandenhoeck's Fig. 8.44 plots St against a Reynolds number based on the boundary-layer edge conditions: our laminar heat flux falls on his curves only when Re_s is multiplied by Re_e/Re∞ = 1.50 (Taylor–Maccoll, shock 10.3°). His values and the measured ones below are therefore divided by 1.50.

| Case | This code (P1): onset / peak (St at the peak) | Vandenhoeck (FR P3, Fig. 8.44): onset / peak | Settled? |
|---|---|---|---|
| Tu 1.0 % | 3.41e6 / 4.81e6 (1.90e-3); St 1.64e-3 at the end of the cone | 1.16e6 / 1.72e6 | in practice yes; the start of the rise still moves slightly |
| Tu 0.75 % | 5.19e6; no usable peak | 1.49e6 / 2.12e6 | no: the short turbulent patch at the end of the cone keeps changing |
| Tu 0.75 %, β/4 | laminar to the end | 2.59e6 / 4.33e6 | yes |
| Tu 0.5 % | laminar to the end | 2.59e6 / 3.67e6 | yes |
| Tu 0.37 % | laminar to the end | 3.50e6 / 4.77e6 | yes |

## Experiment

DiCristina's measurements at AoA 0 (rays φ = 0 and 180°), as plotted in Vandenhoeck's thesis (Figs. 8.36 and 8.44), converted to Re_s:

- St falls to a laminar minimum of about 8e-4 at Re_s 2.4–2.7e6.
- It creeps up to 0.9–1.0e-3 by 3.8e6, then rises steeply between 3.8e6 and 4.2e6.
- It peaks at 1.6–1.7e-3 at Re_s 4.9–5.3e6, then falls to 1.3–1.55e-3.

## Comparison

- At Tu 1.0 % this code's onset (3.41e6) lies between the measured minimum and the start of the steep rise, and its peak position is close to the measured one (4.81e6 against 4.9–5.3e6). Its peak St is 12–19 % above the measurements.
- At Tu 1.0 % this code gives almost the same onset and peak as Vandenhoeck's Tu 0.37 % curve (3.41e6 / 4.81e6 against 3.50e6 / 4.77e6), which also follows the measured steep rise.
- Vandenhoeck chose Tu 0.75 % with β/4 to match the experiment. At Tu 0.75 % this code transitions only at the end of the cone, and with β/4 not at all.
- As on the Kimmel cone, this code transitions much later than Vandenhoeck's results at the same Tu: here it needs about 2.7 times his Tu for the same transition location (about 2 times on the Kimmel cone). The run logs show that the onset criterion (τ_w* ≤ α) is met late, so the difference is mostly in the onset, not in the growth after it.
