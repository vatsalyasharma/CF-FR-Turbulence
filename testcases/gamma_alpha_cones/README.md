# SST γ-α on hypersonic sharp cones (axisymmetric, P1)

Two sharp cones at zero angle of attack, each run at several free-stream turbulence levels (Tu):

| Folder | Cone | Conditions | Steps per case |
|---|---|---|---|
| `kimmel_cone` | 7° half-angle, 1 m long | M 7.93, Re 6.6e6 /m, T∞ 53.18 K, isothermal wall 303.24 K | 3000 |
| `dicristina_cone` | 8° half-angle, 1 m long | M 10.2, Re 6.89e6 /m, T∞ 48.4 K, isothermal wall 285 K | 6000 |

## Common settings

- Model: SST γ-α, model version 2025 (`NavierStokes2DGammaAlpha`), with the onset function, the wall law for γ, the Karsch spot-growth factor and LaminarFlowShare = 0.25 (a calibrated value, not in the published model; see `../README.md`).
- Inlet turbulence: k = 1.5 (Tu U∞)², ω = ρ k / (200 μ) (μt/μ = 200), α from the thesis correlation α_cr(Tu, M) at free-stream conditions.
- Order P1, axisymmetric (`Data.Axisymmetric = true`, `Source.IsAxiSym = true`).
- Correction function: VCJH with `CFactor = 0` (the DG scheme), as in every case of this repository. Vandenhoeck used the spectral-difference values (about 0.33 at P1 and 0.03 at P2). Reruns of the Kimmel P1 cases with 0.33 (not included here) kept the onset within one wall point and lowered the turbulent St slightly.
- Pseudo-time stepping: implicit Newton with PETSc GMRES; CFL 2, growing ×1.005 per step up to 10, with the physicality check of `PhysicalityCFLUpdateSol`.
- Reference runs: 8 MPI ranks each.
- Residuals do not fall far on these cases; they level off and swing about a fixed value. The references were taken once the wall heat flux had stopped changing.

## Run

Each case folder has `case.CFcase` and `solver.xml`. The case reads `restart.CFmesh`; copy the cone's shared start solution in first:

```
export CF_BUILD=/path/to/build-fr
cd testcases/gamma_alpha_cones/dicristina_cone/Tu100
cp ../start_solution.CFmesh restart.CFmesh
mpirun -np 8 $CF_BUILD/apps/Solver/coolfluid-solver --conf solver.xml \
    --bdir $PWD --scase $PWD/case.CFcase --ldir $CF_BUILD/dso
```

The solver writes `final-iter_*.CFmesh` every 100 steps, `convergence.plt*`, and the wall output `wall-flux-*.csv`.

`CheckedParSolveSys` stops a run on any failed linear solve. If that happens (it can depend on the number of ranks), restart from the last `final-iter_*.CFmesh`.

## Reference result

`reference_wall.dat` in each case folder, Tecplot ASCII, at the last step of the reference run. Columns: x, r, s (length along the cone surface), Re_s = Re∞ s, St, q_w [W/m²], γ at the wall, quadrature weight. St = |q_w| / (ρ∞ U∞ c_p (T0 − T_w)).

## How onset and peak are measured

- **Reynolds number:** Re_s = Re∞ s, the free-stream Reynolds number on the length s along the surface (s = x / cos of the half-angle). This is the `Re_s` column of `reference_wall.dat`.
- **Onset:** the St local minimum (the smallest value within ±3 wall points, x > 0.03 m) that is followed by a rise of at least 20 % within 0.45 m.
- **Peak:** the St maximum within those 0.45 m.
- **Vandenhoeck's curves** (digitised from his thesis figures, about ±1 %): they are smooth, but the digitising adds pixel noise, so their onset is the minimum before the peak, with the leading-edge region left out.
- **Measured data:** their scatter can put a local minimum well ahead of the transition, so the rule above is not used on them. Their minimum, steep rise and peak are given instead.

## Model version: use 2025

Every case here uses the γ-α model version 2025 (`Source.ModelVersion = 2025`). The 2018 version (Vandenhoeck's thesis formulation) was tested on the same meshes, start solutions and numerics and does not hold a laminar boundary layer on these cones:

| 2018 variant (Kimmel, Tu 1.0 and 0.5 %; DiCristina, Tu 1.0 and 0.37 %) | Result |
|---|---|
| As published, with the 2018 wall rule (`GammaThreshold = 0.05`, laminar forced for x ≤ 5 cm) | Transitional right behind x = 5 cm at every Tu; no laminar part left |
| Wall rule's latch off (`GammaThreshold = 2`, Kimmel only) | Wall γ held at 0.01 along the whole cone, yet turbulent-like heating from the tip at both Tu |
| γ production gated by the onset test (`OnsetFunction = true`, Kimmel only) | The onset test fires at Tu-dependent places (x = 0.16 m at Tu 1.0 %, 0.30 m at Tu 0.5 %), but the layer still turns turbulent from the tip |

- **Cause:** the 2018 version produces γ everywhere, and its γ sink is capped by γ production (−17 |P_γ|). Where production is small or switched off, the sink vanishes too, and free-stream γ seeps into the laminar layer. The 2025 version switches production off ahead of the onset and has no such cap, so its sink keeps the layer laminar.
- **Consequence:** in this solver the 2018 version cannot be compared with Vandenhoeck's 2018 results, whose onsets depend on Tu; his code (explicit solver, different diffusion operator) behaves differently. Making 2018 usable here needs a code change to the sink cap.
- At Tu 1.0 % the 2025 version puts the heat-flux peak where both experiments have it. Vandenhoeck's results reach the same places with 2 (Kimmel) to 2.7 (DiCristina) times lower Tu; the reason for that difference is open.

See the README in each cone's folder for the results and how they compare with Vandenhoeck's results and the experiments.
