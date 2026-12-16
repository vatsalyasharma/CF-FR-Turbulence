# Test cases: ERCOFTAC T3A flat plate and hypersonic cones

Each case has its own folder with:

| File | Content |
|---|---|
| `case.CFcase` | the full solver input |
| `solver.xml` | an empty solver configuration that the command line needs |
| `restart.CFmesh` | the start solution (mesh and solution together); the P0 case links the Gmsh mesh instead |
| `reference_solution.CFmesh`, `reference_wall.dat` | the reference result |
| `README.md` | the case, its mesh, how to run it, and the expected result |

## γ–Re_θ (Langtry–Menter 2009), NASA TMR set-up: the main result

A P0 → P1 → P2 → P5 sequence. Each case starts from the previous one.

| Case | Mesh | Order | Transition, C_f = 3e-3 at Re_x |
|---|---|---|---|
| `gamma_retheta_LM2009/T3A_TMR_P0_t3a_small` | `t3a_small` | P0 | none (first order, turbulent) |
| `gamma_retheta_LM2009/T3A_TMR_P1_t3a_small` | `t3a_small` | P1 | 1.22e5 |
| `gamma_retheta_LM2009/T3A_TMR_P2_t3a_small` | `t3a_small` | P2 | **1.65e5** |
| `gamma_retheta_LM2009/T3A_TMR_P5_t3a_p5r` | `t3a_p5r` | P5 | **1.70e5** |
| NASA OVERFLOW (TMR), same model | 2817 × 1537 points | — | 1.69e5 |

No tuning and no ad hoc change to the published model.

## SST γ-α, experiment's conditions

| Case | Mesh | Order | LaminarFlowShare | Transition at Re_x | ERCOFTAC within 10 % |
|---|---|---|---|---|---|
| `gamma_alpha/T3A_EXP_P1_t3a_small_exp_share025` | `t3a_small_exp` | P1 | 0.25 | 2.23e5 | 16/16 |
| `gamma_alpha/T3A_EXP_P2_t3a_small_exp_share025` | `t3a_small_exp` | P2 | 0.25 | 2.16e5 | 15/16 |
| `gamma_alpha/T3A_EXP_P5_t3a_p5r_exp_share025` | `t3a_p5r_exp` | P5 | 0.25 | 2.17e5 | 15/16 |
| `gamma_alpha/T3A_EXP_P1_jatayu_L3_share1` | `t3a_exp_jl3` | P1 | 1 (as published) | 2.75e5 | 6/16 |

- The experiment's transition is about 2.1e5.
- LaminarFlowShare = 0.25 is a calibrated value, not part of the published model. The share-1 case shows the model as published.

## SST γ-α, hypersonic sharp cones

Axisymmetric P1 Tu sweeps on two cones; see `gamma_alpha_cones/README.md`. Each cone folder holds one shared `start_solution.CFmesh`, copied to `restart.CFmesh` before a run.

| Folder | Cone | Cases |
|---|---|---|
| `gamma_alpha_cones/kimmel_cone` | 7°, M 7.93 | Tu 1.0, 0.75, 0.5, 0.25 %; Tu 1.0 % also at P2 and P3 with order blending |
| `gamma_alpha_cones/dicristina_cone` | 8°, M 10.2 | Tu 1.0, 0.75 (also with β/4), 0.5, 0.37 % |

- At Tu 1.0 % the Kimmel case puts the heat-flux peak where Kimmel's experiment has it (Re_s 4.25e6 against 4.0–4.35e6).
- On both cones the model transitions later than in Vandenhoeck's thesis at the same Tu: it needs about 2 (Kimmel) to 2.7 (DiCristina) times his Tu for the same transition location.
- Onset, peak and Reynolds number are defined in `gamma_alpha_cones/README.md`.

## Notes

- **Correction function:** every case uses the VCJH correction function with `CFactor = 0`, the DG scheme. Vandenhoeck used the spectral-difference values (about 0.33 at P1 and 0.03 at P2); the order-blending P2 and P3 cone cases use them (0.0296296 and 0.000952381).
- **Build of the reference runs:**
  - The γ–Re_θ P5 case and the γ-α P2 and Jatayu-grid cases were run with exactly this source.
  - The other references came from earlier builds of the same model code.
  - Re-running two of them on this source reproduced them: the γ–Re_θ P5 to within 0.02 %, and the γ-α P1 as well.
- **Ranks:** any number of MPI ranks works. The reference rank counts are listed in each README.
