# Experimental moving FSI run checkpoints

`Run::to_checkpoint_bytes` records an accepted moving P2 fluid, solid and
circulation run. It retains the deformed fluid mesh and state, structural
Newmark state and endpoint force, circuit and 1D network state, port pressures
and traction offsets, step diagnostics, volume baseline, history, usage and
failed-retry reservations. It stores a fingerprint of the reference interface;
the caller reconstructs the matching or mortar interface for restore, including
any explicitly paired [faceted patches](faceted-mortar.md).
Provisional `Trial` values cannot be passed to this API.

`checkpoint::restore_checkpoint` requires caller-supplied reference fluid and
solid models, interface, circulation template, continuation options, mesh and
structural tolerances, byte limits and maximum acceptable run budgets. It
checks the interface fingerprint, component layouts, clocks, geometry,
pressures, history counters, volume ledger and work limits. The reconstructed
run retains its original limits and can be passed to the existing continuation
or retry functions. Future force and boundary inputs remain caller-supplied;
the old external solid load must agree with the restored force history.

The version-1 bounded envelope uses JSON metadata, the existing raw component
formats and a SHA-256 digest. **The digest is not authentication or rollback
protection.** A test modifies a saved budget, recomputes the digest and restores
the altered run within policy. Callers must bind the snapshot to a trusted
solver build and configuration, use authenticated and atomic storage, prevent
rollback and enforce their own resource policy. The library performs no file
I/O. JSON decoding and component model construction are not wall-clock
bounded; the component network helpers do not support cancellation internally.

Synthetic tests cover matching and crossed coplanar interfaces, port traction
history, malformed data, budget limits and a failed retry reservation. A
separate-process writer and reader split a mortar run after a charged failed
retry and compare the complete resumed checkpoint bytes with an uninterrupted
continuation. The [validation record](../../validation/mortar-joint-checkpoint-v1/run.json)
contains the source snapshots and checks. These fixtures do not establish
general curved-interface behavior, full-cycle convergence or clinical validity.
