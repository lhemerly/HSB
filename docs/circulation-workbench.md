# Circulation research workbench

`hemo-sim demo-suite` makes the existing circulation features runnable as one synthetic experiment set. It uses the native upstream solvers, existing Rust run/comparison/report implementations and embedded public example inputs. There is no Python runtime dependency and no new numerical solver.

On Linux, build `cargo build --release -p hemo-sim --locked`, then run:

```sh
target/release/hemo-sim demo-suite \
  --solver-0d /path/to/svzerodsolver \
  --solver-1d /path/to/OneDSolver \
  --output /tmp/heart-circulation-demo
```

Use trusted native solver builds and a new output directory. The native [0D build instructions](svzerod-cli.md#tested-native-solver-build) and [1D requirements](svoned-cli.md) still apply, including `prlimit`, runtime libraries and each run's resource limits. The six stages run sequentially; individual solver subprocesses retain their existing 120-second wall and 90-second CPU limits. Those are per-run limits, not a suite-wide budget. User-supplied patient data are not part of this command.

Open `index.html` from the output directory. The suite runs:

1. The bundled 30-cycle four-chamber svZeroDSolver case.
2. The same case with systemic artery resistance changed from 596.82 to 656.502, a 10% increase in unverified source units.
3. A baseline/candidate comparison on the exact common time grid.
4. A final-period left-ventricle pressure–volume–flow report using explicitly fixed example field names.
5. A sampled one-inflow/one-outflow chamber-volume balance with the explicitly assumed conversion factor 1.
6. The separate upstream svOneDSolver bifurcation example, including pressure, flow and area plots at segment endpoints.

The final-cycle start is fixed at `29 × cardiac_period` for this exact bundled input. The example fields, signs and conversion factor are not defaults for arbitrary anatomy. Use the individual commands and independently established conventions for other research cases. The 0D and 1D models exchange no data; this is a shared experiment workflow, not multiscale coupling.

Each stage has its own directory. Inputs and their upstream license texts are retained in `sources/`; execution records, original solver outputs, CSV files and plots remain in their stage directories. `suite.json` records stage status, native executable hashes, the cycle and balance summaries, and a final sorted SHA-256 manifest of the 47 experiment artifacts observed in the tested builds. Counts can differ with solver-generated auxiliary files; the manifest is bounded to 512 files, each at most 128 MiB. Hashes record file identity, not source authentication or medical validity. Directories are owner-only on Unix; native solver-created files can retain the caller's umask inside those private directories.

`index.html` and `suite.json` are replaced after each stage transition. A command failure marks that stage and the suite failed, retains prior results and the failing run's diagnostics, and leaves later stages `not_run`. The command exits unsuccessfully. An interrupted process can leave a `running` checkpoint; it is not a completed run. The command does not resume or overwrite an existing destination. Reload the offline index to read its latest saved checkpoint; it does not poll or use a server.

The 1D plots retain the saved column index rather than inventing timestamps. They show two endpoint nodes for each segment; all admitted nodes are in `results.csv`. Unit labels remain unverified. The workbench's numerical summaries apply no physiological acceptance thresholds. Completion means command execution and software admission, not physiological accuracy, a patient-specific heart model or clinical validation.

## Verification

The native synthetic run completed all six stages. Independent checks verified all 47 artifact hashes, the sole parameter change, all 3,618 plotted 1D values in 18 endpoint fields, 689 cycle samples and all 688 balance intervals. The sampled whole-cycle balance residual was approximately `4.55e-13` and the maximum absolute interval residual `0.00870`, in unverified numerical volume units. These are arithmetic checks, not clinical thresholds. The [evidence record](evidence/circulation-workbench.json) records the tested binary and inputs.

Rust integration tests check failed-stage retention, later-stage suppression, refusal to overwrite, and endpoint-plot extraction against fabricated solver output. These fixtures are not external solver validation. The package passes `hemo-sim` tests, Clippy and a Rust 1.88 compatibility check. Visual verification remains open: the local headless Firefox process crashed before rendering, and the in-app browser was unavailable. Numeric plot-data checks do not establish browser behavior.
