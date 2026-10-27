# Coupled pressure-reservoir failure contract

Predeclare this software contract and its verification before implementation.
The two-reservoir channel remains a synthetic, CPU-only research component,
not an accepted general 3D/0D/1D solver. Trials must not mutate the committed
channel, reservoir volumes or time; a failure must never return a committable
partial state. Callbacks are observational, thread-safe and may be polled
multiple times; no hidden side effects are permitted.

Add an optional progress-aware cancellation observation receiving the number
of fully completed coupled steps in the current uncommitted trial. Preserve
the existing zero-argument callback API. Calls inside either channel trial use
the same completed-step count until a whole coupled step has succeeded. On
failure, include the last fully completed step's diagnostic, if any, explicitly
marked as uncommitted diagnostic only, along with the existing cause and
completed-step count. Cancellation after the last numerical step still refuses
commit. No intermediate channel/reservoir state may be returned through an
error. Do not add retries, weaken limits, or claim interface iteration.

Test both legacy and corrected collision modes for cancellation at zero, after
two completed steps, and immediately before final commit. Compare the last
diagnostic with an independently completed two-step trial; assert unchanged
original populations, volumes, mode and time, and exact successful replay after
failure. Test invalid chamber law, nonfinite pressure, nonfinite/negative
volume and unstressed volume, nonfinite or nonpositive tolerance, finite
pressure outside the channel range, pressure arithmetic overflow, excessive
work, strict acceptance and existing boundary mismatch. Match explicit error
classes and no diagnostics before a completed step. Test split equivalence,
clone independence and old callback compatibility. Use no non-observational
callbacks in the progress tests.

Run affected tests and strict Clippy on Rust 1.88 and 1.99, workspace check,
and verify that default dependency trees remain unchanged. Repeat the already
frozen reversed-flow holdout against the current source/binary; preserve its
original result and require the same numerical gates and identical initial and
final population hashes and step histories (except wall-time metadata). Save
source, binary, command, result and resource hashes. Its CPU-only synthetic
scope and the original legacy/Beltrami failures remain unchanged.
