# Source-pinned active LV example

`input/` contains the eleven original svMultiPhysics active-LV test files at
revision `100b5ac4ea54e501e7750efb669339c63963fc14`, including the one-step
reference. `mixed-input/` contains the corresponding original mixed
displacement-pressure (`ustruct`) case, with the same mesh, fibers and loading
tables. Its stabilization coefficients remain unchanged. `published-loads/`
contains independently checked solutions of the published loading equations.
The BSD-3-Clause notice applies to both original upstream cases and is retained
beside this file.

See the [benchmark assessment](https://github.com/lhemerly/HSB/blob/a21e29aaef95c66fa3b333b456572dbdc20a2784/docs/active-lv-benchmark.md) for verified
startup results, independent comparison protocol and remaining work. This
idealized case uses prescribed nonphysiological pressure and active tension;
it is not a patient or medical model. The original input runs one 1ms step.

The production Rust `contract-lv` command currently admits `input/` only. The
mixed variant is assessed through the development launcher and has no accepted
full-cycle dynamics or Rust runtime admission yet.
