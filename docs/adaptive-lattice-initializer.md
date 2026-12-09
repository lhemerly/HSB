# Adaptive stopping for the periodic lattice initializer

The research initializer can now stop early after two consecutive 32-iteration
checkpoint changes are each at most `1e-5` of the total population change.
It is capped at the original `2*N*N` iterations; an indeterminate or unmet
criterion falls back to the fixed result. The [fixed plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/adaptive-lattice-initializer-plan.md)
specifies the calculation and comparison thresholds. The rule is a practical
residual check, not a proof of convergence for arbitrary fields.

On the five previously tested mixed-flow cases and three already-observed
Beltrami cases, every adaptive run met the declared physics and fixed-result
comparison checks on CPU and Vulkan. The largest adaptive-to-fixed pressure
difference was 0.144% of its reference pressure norm, and the largest velocity
difference was 0.0000531% of its reference velocity norm. The holdout's
refinement, accuracy, sensitivity and parity checks continued to pass. These
are replays of previously observed periodic fields; the original frozen
Beltrami pressure-refinement failure remains unchanged.

For the matched 48³ mixed case, the adaptive initializer stopped after 288 of
4,608 allowed iterations. Its process took 4.19 s versus 65.34 s for the
fixed-iteration process on the same machine and executable, a 15.61× ratio for
this single pair of runs. The matched fixed run reproduced its archived f32,
f64 and halfway arrays bit for bit. The adaptive initialization process used
128,436 KiB peak RSS; its subsequent Vulkan solver process took 0.258 s. These
are separate process timings, not an end-to-end GPU speedup or a timing
guarantee for other fields.

The [results](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/adaptive-lattice-initializer.json) retain every stop
decision, run and resource measurement. An [independent audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/adaptive-lattice-initializer-audit.json)
recomputes the final two checkpoint ratios, moment preservation, archived
comparisons, refinement, sensitivity and CPU/Vulkan parity. No benchmark case
used the fallback. A deliberately nonphysical tiny-density fixture separately
exercises the indeterminate-denominator fallback and verifies its output
matches the fixed iteration result. The [build record](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/adaptive-lattice-initializer-build.json)
also records CPU-only solver tests, focused Clippy checks on Rust 1.88 and
1.99, and the unchanged original fixed-case replay. The GPU benchmark used the
archived hardware Vulkan path; the build record does not claim hardware test
execution.

The first campaign attempt encountered a full local filesystem and later an
incorrect archived seed path; its partial files remain local. Rebuildable
`hemo-solver-3d` and `hemo-research` build artifacts were cleared with Cargo,
the path was corrected, and the fixed plan was rerun in a separate directory.
No thresholds were changed. The initializer is still a periodic research
prototype and has not been adopted for general boundaries, anatomy, coupled
circulation, FSI or clinical use.
