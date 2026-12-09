# Grad-div tetrahedral Oseen experiment

An opt-in `Model::with_grad_div(gamma_pa_s)` adds the consistent term
`gamma * integral(div u div v)` to the MINI tetrahedral solver. It includes
both nodal and bubble gradients; the resulting 3-by-3 element bubble block
is condensed and recovered with cross-component terms. The coefficient must
be finite and positive, and the option requires MINI. Existing equal-order,
MINI Stokes and Oseen controls replayed exactly. This remains a bounded,
lagged-convection CPU research path.

**The fixed grad-div experiment failed.** At the predeclared `gamma = 3 Pa s`,
the finest-grid full-field divergence L2 decreased from `0.11236` to
`0.10416 s⁻¹`, still above the fixed `0.10 s⁻¹` limit. The finest full-field
pressure error increased from 106.52% to 455.34%, above the 50% limit, and
velocity error increased from 20.49% to 25.74%. The original nodal velocity
refinement and fine pressure gates also failed. These results apply to the
specified coefficient and reused synthetic case; they do not establish how
other coefficients or geometries behave.

| Subdivisions | Grad-div velocity volume error | Grad-div pressure volume error | Divergence L2 (s⁻¹) |
| ---: | ---: | ---: | ---: |
| 2 | 57.86% | 698.86% | 0.18408 |
| 3 | 38.77% | 630.66% | 0.13988 |
| 4 | 25.74% | 455.34% | 0.10416 |

The independent uncondensed assembly used tetrahedral quadrature for the full
grad-div block and matched all unknowns within `3.04e-13`; the second-step
comparison agreed within `1.19e-13`. Eight- and twelve-point volume quadratures
agreed within `3.53e-13` in the reported metrics. Weak nodal divergence passed
its fixed limit, but that is not pointwise or cellwise incompressibility.
The [plan](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/tetra-oseen-grad-div-plan.md),
[audit](../../validation/tetra-oseen-grad-div-v2/audit.json),
[run record](../../validation/tetra-oseen-grad-div-v2/run.json) and
[verification](../../validation/tetra-oseen-grad-div-verification-v2/verification.json)
retain the controls, gates and failure. V1 is preserved; V2 reproduces its
numerical output after a lint-only refactor and an added input test. Selected
sources do not constitute a complete build dependency closure.

A separate [exact-body-force counterfactual](../../validation/tetra-oseen-source-diagnostic-v2/result.json)
integrated the known continuous force on the original Oseen systems. On the
finest grid, volume pressure error changed only from 106.52% to 104.75%; the
8/12-point systems and metrics agreed within `1.66e-12`. Its [verification](../../validation/tetra-oseen-source-verification-v2/verification.json)
records the inputs and repeat. This post-hoc calculation is not a production
solve or proof of the error's cause.

Neither experiment establishes general Navier–Stokes accuracy, pressure
outlets, moving walls, circulation coupling, scalable/GPU execution, anatomical
validity or clinical acceptance. The earlier failed Oseen result remains failed.
