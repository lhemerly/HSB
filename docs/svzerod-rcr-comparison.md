# External svZeroDSolver R–RCR comparison

This is a cross-solver numerical check for one **synthetic 0D model**, not a
whole-heart, 3D FSI, physiological or clinical validation. We ran the
published `pulsatileFlow_R_RCR` regression input from
[svZeroDSolver v3.2](https://github.com/SimVascular/svZeroDSolver/tree/62aecfece16302879257dc4b6a8a93ea19ebf19d)
(tag resolves to commit `62aecfece16302879257dc4b6a8a93ea19ebf19d`) using
the v3.2 Linux CPython 3.14 wheel distributed through PyPI. The wheel hash is
`440a24d143efbfc71d540621bf4ad6b82721f3c985aa8aa87683f8d8193d5ab8`;
the extracted module hash and the pinned source-input and published-reference
hashes are recorded in the [result](evidence/svzerod-rcr-comparison.json).
The published wheel is an independently distributed release artifact; we did
not independently rebuild it from the tagged source.

## Matched model and independent solution

The source test uses a 1-second, 101-point piecewise-linear periodic inflow,
ten cycles, a vessel resistance of 100 and an RCR with proximal resistance
1,000, distal resistance 1,000, compliance 0.0001, and distal pressure zero.
Its steady initial condition is capacitor pressure 2,200. The Heart example
combines the serial vessel and proximal resistances into 1,100, and starts
with the same capacitor pressure. For input flow `q`, the two reported
pressures are `Pc + 1100 q` and `Pc + 1000 q`; capacitor pressure solves
`C dPc/dt = q - Pc/Rd`. The waveform includes negative flow, which is not
clamped. The initial and boundary conditions and these equations are matched;
Heart uses adaptive RK4 with step doubling and svZeroDSolver uses its own
generalized-alpha integration, so their time discretizations differ.

The upstream case does not establish a physical unit system in its test
input. For this mathematical comparison the same numerical values are passed
to both solvers, with Heart treating them as SI values; the reported numbers
are **source numerical units**, not verified patient pressures or flows. A
piecewise exact exponential solution integrates the same linear inflow and
provides an independent third reference. A separate midpoint-quadrature test
checks the exact-step formula.

## Results

At the upstream 200 intervals per cycle, the external solver reproduced its
checked-in reference within `5.1e-11` for both pressures and `4.92e-11` for
both flows. Maximum absolute pressure differences over all ten cycles were:

| Intervals per cycle | Heart vs svZeroDSolver | Heart vs exact | svZeroDSolver vs exact |
| ---: | ---: | ---: | ---: |
| 200 | 0.151113 | 1.26e-9 | 0.151113 |
| 400 | 0.0378221 | 1.12e-9 | 0.0378221 |
| 800 | 0.00946388 | 1.12e-9 | 0.00946388 |
| 1600 | 0.00236706 | 1.13e-9 | 0.00236706 |

The pressure errors in the table use the larger of the inlet and outlet
values; halving the external time step reduces its maximum difference from
the exact solution by approximately four. Source inflow and outflow were
compared against the input waveform at every output time. These are bounded
observations for this case; the thresholds in the output were selected
**after** the first run and are diagnostic checks, not a preregistered
scientific acceptance gate. They do not establish external agreement for
other circuits or the coupled 0D/1D/3D system.

## Reproduce

On Linux x86-64 with CPython 3.14 and Rust, fetch the v3.2 wheel from PyPI and
the tagged source archive from GitHub. Verify the wheel hash above before
extracting it; the comparison also refuses source, published-reference or
module hashes different from those pinned in its script. Extract the wheel
and source separately, build Heart and run:

```sh
cargo build --release -p hemo-solver-0d --example svzerod_rcr_reference --locked
python3 scripts/test_compare_svzerod_rcr.py
python3 scripts/compare_svzerod_rcr.py \
  /path/to/svZeroDSolver-62aecfece16302879257dc4b6a8a93ea19ebf19d \
  /path/to/extracted-wheel/svzerod.cpython-314-x86_64-linux-gnu.so \
  target/release/examples/svzerod_rcr_reference /tmp/heart-svzerod-rcr-result.json
```

The output must not exist beforehand. Both solvers run from the exact pinned
waveform, and the 400/800/1600 cases change only the external output/time-step
count. The script verifies sample counts and times, source flow, reference
reproduction and post-hoc diagnostic thresholds. The optional external module
is not a runtime dependency of Heart. Further work includes nonlinear and
chamber models, coupled benchmark cases, physical-unit provenance, mesh/time
studies for 3D FSI and patient-specific clinical validation.
