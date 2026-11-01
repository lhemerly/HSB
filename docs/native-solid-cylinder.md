# Pressure-cylinder feature and refinement

`prepare-solid-demo --shape cylinder` generates a quarter thick cylinder with
explicit inner pressure faces and plane-strain constraints for the native
[solid command](native-solid.md). Geometry preparation and native execution stay
in Rust; NumPy is used only for the independent development audit.

The example has 5/10 mm inner/outer radii, 5 mm length, E=100,000 Pa, nu=0.3
and 100 Pa internal pressure. It is an idealized linear-elastic load study, not
a physiological vessel or myocardial model. Both axial ends have zero normal
motion and free tangential motion; this is plane strain, not closed-end loading.

```sh
target/release/hemo-sim prepare-solid-demo \
  --shape cylinder --divisions 16 --pressure-pa 100 \
  --output /tmp/heart-cylinder-case
```

Run `solid-3d` with that `case.json`, the trusted native solver/runtime arguments
shown in the [solid instructions](native-solid.md#try-the-included-analytical-example),
and a new output directory. Open its `index.html` for the original/deformed
surface view. The generator accepts 2, 4, 8 or 16 radial divisions and uses
4n angular and n axial divisions, six linear tetrahedra per grid cell. The
default n=4 is a coarse experiment and does not meet the stress-accuracy gate
below. The original cube generator still accepts 2, 4 or 8 divisions and its
committed inputs remain byte-for-byte unchanged.

## Observed acceptance

The [predeclared plan](native-solid-cylinder-plan.md) uses the plane-strain
specialization of [Bower's pressure-cylinder solution, section 4.1.9](https://solidmechanics.org/Text/Chapter4_1/Chapter4_1.php).
The independent audit reconstructs strain/stress from displacement, integrates
elastic energy, checks nodal forces and support reactions, and compares both
static pseudo-steps. L2 field errors are four-point quadrature estimates on the
faceted volume; energy is compared with the exact curved-domain solution.
Geometry and P1 interpolation errors change together in this refinement.

| Radial divisions | Vertices / tetrahedra | Displacement L2 error | Stress L2 error | Energy error |
| --- | --- | --- | --- | --- |
| 2 | 81 / 192 | 8.898% | 40.599% | 10.372% |
| 4 | 425 / 1,536 | 2.653% | 23.596% | 3.158% |
| 8 | 2,673 / 12,288 | 0.703% | 12.448% | 0.846% |
| 16 | 18,785 / 98,304 | 0.179% | 6.330% | 0.216% |

The original n=2/4/8 study **fails** its final <=10% stress gate. Its balance,
energy/work and pseudo-step checks pass. Before running n=16, a finer n=4/8/16
follow-up was declared with all thresholds unchanged: <=0.65 error-reduction
ratios at each doubling, <=2% displacement, <=10% stress and <=2% energy on the
final mesh, plus all original force/work/repeat limits. That follow-up **passes**.
Its final refinement ratios are 0.2544 for displacement, 0.5085 for stress and
0.2554 for energy. These suggest approximately second-order displacement/energy
and first-order stress over these levels; they do not prove asymptotic or
general convergence.

The [retained evidence](evidence/native-solid-cylinder.json) includes the failed
original study, the follow-up reusing n=4/8 and a subsequent fresh end-to-end
n=4/8/16 run of the reproduction driver. Exact artifact hashes and per-case
native/runner identities are retained. The fresh 18,785-node solve took about
4.46 seconds locally; that is one observed single-rank runtime, not a cross-host
performance guarantee. One exact [final n=16 VTU](evidence/native-solid-cylinder-result.vtu)
is retained. Other full run directories remain local validation artifacts.

The initial driver had a summary-key error after all three original native
solves. The standalone auditor retained the numerical failure, and the driver
was fixed before the successful fresh follow-up.

To reproduce the finer accepted study:

```sh
python3 scripts/run_native_solid_acceptance.py \
  --shape cylinder --first-divisions 4 \
  --heart target/release/hemo-sim \
  --solver /path/to/svmultiphysics \
  --runtime-prefix /path/to/openmpi \
  --library-dir /path/to/openmpi/lib \
  --library-dir /path/to/vtk/lib \
  --build-record /path/to/source-build/build.json \
  --output /tmp/heart-cylinder-refinement
```

This development command requires NumPy. Without `--first-divisions 4`, the
cylinder driver reproduces the original n=2/4/8 study and should report its
stress-gate failure. A retained suite can be audited separately with
`scripts/audit_native_solid_cylinder.py --suite DIRECTORY --first-divisions 4
--output NEW_JSON`. Run `node scripts/test_native_solid_report.js DIRECTORY`
for embedded-data and drawing/interaction logic checks. Browser appearance
remains unverified under the existing local-file browser policy restriction.

This accepts one static linear-elastic curved load case at the stated mesh and
tolerances. It does not accept native full-stress recovery, nonlinear cardiac
tissue, dynamics, patient anatomy or medical use. Next is a native nonlinear
tissue benchmark, followed by reviewed anatomical boundaries and loading.

The [upstream idealized NeoHookean LV inputs and reference](evidence/svmultiphysics-lv-preflight.json)
have been downloaded at the pinned solver revision and checked against Git/LFS
hashes. That nonlinear benchmark has not been executed yet; its upstream CGS
units must be preserved for reproduction.
