# Benchmark failure-exit correction

The initial direct-flow benchmark passed its predeclared gates. The separate
Beltrami benchmark completed its numerical runs but failed both CPU and Vulkan
pressure-refinement gates. Both existing result JSON files recorded their true
gate status; however, the benchmark drivers returned process exit code 0 even
when a gate failed. That exit behavior could be mistaken for acceptance by an
automated caller.

Before changing either driver, preserve the original plans, sources, binaries,
outputs and audits. Change only the drivers' process result: exit 0 when all
declared gates pass, exit 2 when a completed campaign fails a gate, and retain a
nonzero error for infrastructure failures. Always write the full result JSON
before returning the gate status. No solver equations, cases, thresholds,
resource limits, data, or training are changed.

Rerun the complete original and Beltrami campaigns once with the same solver
binaries and frozen case inputs. For each backend and case, compare the initial
and final f32 distributions, physical velocity and density bytes with the
corresponding original run; report every discrepancy and keep both attempts.
The original analytical errors and the Beltrami failure must remain visible.
The second timings are descriptive replays for this regression check, not a
replacement for the original performance measurements or a basis for choosing
more favorable results. No upload or publication is authorized or performed.
