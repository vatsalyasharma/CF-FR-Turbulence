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

## Reference result

`reference_wall.dat` in each case folder, Tecplot ASCII, at the last step of the reference run. Columns: x, r, s (length along the cone surface), Re_s = Re∞ s, St, q_w [W/m²], γ at the wall, quadrature weight. St = |q_w| / (ρ∞ U∞ c_p (T0 − T_w)).

See the README in each cone's folder for the results and how they compare with the experiments.
