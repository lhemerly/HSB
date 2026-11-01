# FDA nozzle inlet velocity research comparison

## Protocol

The [FDA benchmark](https://www.fda.gov/medical-devices/regulatory-science-tools-catalog/benchmark-dataset-validating-computational-fluid-dynamic-cfd-simulation-blood-flow-through) contains particle-image-velocimetry measurements in a simplified rigid nozzle. The pinned [experimental archive](https://github.com/OSEL-DAM/CFD-and-Blood-Damage-Benchmarks/blob/76cdd3423845a398fc75f8121be4130caca4de90/Nozzle/Data/SE_exp_0500.zip) is the sudden-expansion case at throat Reynolds number 500. Compare only its upstream axial-velocity profiles at `z=-0.088 m` in the nominal 12-mm-diameter inlet. The full nozzle, contraction, throat, expansion, pressure losses and jet are **not modeled**. The upstream comparison assumes a straight, fully developed, steady, axisymmetric profile; that is a modeling assumption rather than an established boundary condition for each experiment. It is a device-flow benchmark, not patient data or clinical validation.

Use the five supplied code-labeled profiles without treating the codes as independently verified laboratory identities. Archive metadata gives density `1056 kg/m³`, dynamic viscosity `0.0035 Pa s` and volumetric flow `5.20624e-6 m³/s`. Set radius `0.006 m`, mean axial flow using that nominal rate, and the body acceleration for the analytical fully developed Poiseuille solution. Do not adjust radius, center position, driving force or waveform to fit profile values. Initialize the existing D3Q19 voxel solver from this parabolic solution and simulate a periodic straight tube, not the nozzle geometry. Use two lattice widths N=32 and N=48 with fixed physical radius and a three-cell periodic axial extent; select the time step so the prescribed analytic peak speed is 0.05 lattice units. Run two consecutive 2,000-step blocks and report relative change between blocks, actual flow against nominal, maximum Mach and mass drift. The analytic initialization is itself an idealized inlet assumption; do not present the resulting profile as a prediction of entrance development.

Use the profile's signed radial coordinates as published, without recentering. At every data point with `|r| <= 0.0045 m`, sample the final simulated profile by bilinear interpolation on the tube's central plane, and compare with measured axial velocity. Use the same fixed physical interior domain for both grids and all five profiles; do not include excluded wall/outside points as zero velocity. Report per-code velocity RMSE and bias, plus model-vs-analytic difference, flow error and the block-to-block difference. Scores are descriptive; no experimental uncertainty or clinical acceptance threshold is supplied. Require bounded solver admission, finite fields, Mach at most 0.15, and per-block relative mass drift at most 0.002; if a solver admission or commit fails, preserve the failure and do not report it as a result. A useful comparison also requires the relative block-to-block maximum velocity change to be no more than 0.03; report a failure if it exceeds this predeclared steady-approximation indicator. Distinguish that indicator from experimental agreement.

## Initial observation and post-hoc duration control

The initial 4,000-step runs passed the declared block-change indicator (N=32: `0.002285`; N=48: `0.006124`), but used different simulated physical times (`1.629 s` and `1.086 s`). Their flow errors were `+0.705%` and `-3.286%`, respectively, and the finer model's interior difference from the analytic profile was larger. The two runs therefore do not establish spatial convergence; the small last-block change alone is insufficient to establish steady state or flow-rate accuracy.

After observing this, repeat the N=48 case at 6,000 total steps to match the N=32 duration of about 1.629 s, then run N=32 for 8,000 and N=48 for 12,000 steps to compare both grids at about 3.259 s. Keep the same body force, initialization and measurements, and report all original results alongside these controls. Each new case uses two equal trial blocks and retains the same numerical admission criteria. This is a post-hoc diagnostic, not a new prespecified accuracy pass.

The equal-duration controls still showed a larger N=48 error, with nominal-flow differences of `-3.80%` at 1.629 s and `-4.65%` at 3.259 s; the N=32 differences were `+0.71%` and `+0.99%`. The model–analytic interior RMSE was also larger at N=48 at both matched times. To distinguish a single rasterization anomaly from a monotonic trend, an additional post-hoc N=64 run will use the same physical times and unchanged case assumptions. This still cannot establish general convergence or validate a nozzle flow field.

## Observed results

All original solver trials completed and passed their stated Mach, mass-drift and block-change checks. The five data files each contain an upstream profile; one lists radii in descending order, so the reader accepts either strictly increasing or strictly decreasing coordinates. The archives' data columns do not themselves state units. The SI interpretation is consistent with their density, viscosity, flow-rate values, nominal inlet geometry and the throat-Reynolds-number label, but it still requires confirmation against the experiment's primary data documentation.

At a matched simulated duration of 1.629 s, the post-hoc three-grid control gave:

| Grid width | Flow error versus nominal | Model–Poiseuille interior velocity RMSE | PIV profile RMSE range |
| ---: | ---: | ---: | ---: |
| 32 | +0.71% | 0.000747 m/s | 0.00125–0.00666 m/s |
| 48 | -3.80% | 0.001614 m/s | 0.00159–0.00588 m/s |
| 64 | -0.57% | 0.000425 m/s | 0.00093–0.00698 m/s |

At 3.259 s the flow errors were `+0.99%`, `-4.65%` and `-0.68%`, respectively. The model–analytic interior errors were `0.000524`, `0.002290` and `0.000516 m/s`. The non-monotonic grid behavior and continuing flow changes mean that convergence and a fully steady numerical solution are **not established**, despite the original block-change indicator passing. The cause has not been isolated; rasterized wall geometry, finite simulation duration, numerical parameters and other effects require examination. The PIV ranges are descriptive, use the fixed interior points, and do not include measurement uncertainty. Smaller error to one profile than another is not proof of correct model or input assumptions.

The independently checked comparison reassembles each simulated fluid mask and integrated flow from its saved field, validates the pinned archive hash, accepts either radial ordering, and rejects modified archive bytes. Earlier N=32 and N=48 outputs were replayed byte for byte using the final executable. [Evidence](evidence/fda-nozzle-inlet-piv.json) records hashes, initial and follow-up results. The experiment represents an idealized periodic inlet tube initialized with an analytical profile, not the whole FDA nozzle, not a resolved inlet/outlet or pressure calculation, and not medical validation.

A [subsequent independent wall-mask control](fda-nozzle-voxel-wall-diagnostic.md) supports rasterization as a contributing factor but does not resolve the non-monotonic result.

## Reproduce

Obtain the FDA archive from the pinned link above and verify its SHA-256 `c33d8d604c072edd0298890274e9b8d625bb39281e2b691c51dac639aaf95d58`. Paths must not already exist. The example and comparator use Rust and Python's standard library; the FDA archive is not redistributed here.

```sh
cargo build --release -p hemo-solver-3d --example fda_nozzle_inlet --locked
RAYON_NUM_THREADS=4 ./target/release/examples/fda_nozzle_inlet 32 /tmp/fda-n32 2000
RAYON_NUM_THREADS=4 ./target/release/examples/fda_nozzle_inlet 48 /tmp/fda-n48 2000
python3 scripts/compare_fda_nozzle_inlet.py /path/to/SE_exp_0500.zip /tmp/fda-n32 /tmp/fda-n48 /tmp/fda-initial.json
# Post-hoc matched-duration controls:
RAYON_NUM_THREADS=4 ./target/release/examples/fda_nozzle_inlet 48 /tmp/fda-n48-matched 3000
RAYON_NUM_THREADS=4 ./target/release/examples/fda_nozzle_inlet 64 /tmp/fda-n64-matched 4000
python3 scripts/compare_fda_nozzle_inlet.py /path/to/SE_exp_0500.zip /tmp/fda-n32 /tmp/fda-n48-matched /tmp/fda-matched.json --n64 /tmp/fda-n64-matched
RAYON_NUM_THREADS=4 ./target/release/examples/fda_nozzle_inlet 32 /tmp/fda-n32-long 4000
RAYON_NUM_THREADS=4 ./target/release/examples/fda_nozzle_inlet 48 /tmp/fda-n48-long 6000
RAYON_NUM_THREADS=4 ./target/release/examples/fda_nozzle_inlet 64 /tmp/fda-n64-long 8000
python3 scripts/compare_fda_nozzle_inlet.py /path/to/SE_exp_0500.zip /tmp/fda-n32-long /tmp/fda-n48-long /tmp/fda-long.json --n64 /tmp/fda-n64-long
```
