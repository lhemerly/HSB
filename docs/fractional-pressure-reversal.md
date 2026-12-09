# N=16 pressure-sign reversal diagnostic

The [fixed reversal test](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/fractional-pressure-reversal-plan.md) negated the
prescribed cap pressures and the initial linear pressure on the same shifted
synthetic N=16 geometry, node mapping, fractions and physical duration. The
expected analytical pressure and velocity also reverse. This swaps inlet and
outlet roles without changing the mesh; it is a diagnostic on previously
observed geometry, not an independent physical or anatomical validation.

**The pressure odd-response gate failed at all three step sizes on both
backends.** Norms of forward-plus-reverse fields are normalized by the
corresponding analytical reference norm:

| Steps | Velocity sum | Pressure sum | Forward mean pressure error | Reverse mean pressure error |
| --- | ---: | ---: | ---: | ---: |
| 1x | 0.97% | 5.75% | +0.0146 Pa | -0.0270 Pa |
| 2x | 0.75% | 10.76% | +0.0359 Pa | -0.0603 Pa |
| 4x | 0.54% | 15.11% | +0.0962 Pa | -0.1307 Pa |

The predeclared limit was 5% for each normalized sum. Velocity passed; pressure
failed. The mean pressure offset reverses sign, consistent with a
pressure-driven component, but the magnitudes differ and the non-odd
component grows as the step shrinks. The reversed axial profile remains weak:
at 4x its fitted slope relative to the reversed reference is 0.836. These facts
do not isolate the contribution of cap geometry, the reconstruction, walls,
relaxation or weak-compressibility effects. In particular, the full numerical
scheme is nonlinear and is not expected to have exact sign symmetry.

The independent audit verified identical masks, node triples, fractions and
pull sources, a negated initial seed, the first f64 step, selected per-cap
transfer and collision ledger, final fields and the forward/reverse error
components. All six CPU–Vulkan parity and mass/Mach checks passed. Linkwise
true-crossing cap values are recorded as linear proxies, not physical surface
measurements. The [run manifest](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-pressure-reversal-run.json),
[audit](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-pressure-reversal-audit.json), and
[reports](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/evidence/fractional-pressure-reversal-reports.json) preserve results
and hashes. Six processes took 6.55 s; the audit took 1.48 s and about 672 MiB
peak RSS. Raw arrays, source snapshots, executable and logs remain local.

The prior angle and timestep gates remain failed. No anatomical pressure
simulation or clinical claim follows from this result.
