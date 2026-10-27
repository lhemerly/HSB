# Scenario sensitivity for local comparison bundles

Fix this plan before implementation and evaluation. Add a bounded, local
postprocessor for completed `hemo-research` synthetic comparison bundles. It
must use the existing bundle integrity verification, recheck the exact manifest
and report bytes against the verified hashes after reading, and reject malformed
or mismatched scenario/candidate order, identifiers, array lengths and numeric
values. Checksums do not authenticate a bundle. No patient data, upload, search,
or clinical ranking is involved.

Let the user select up to 32 uniquely named metrics by typed kind and index:
last-cycle mean signed connection flow, sampled minimum compartment pressure,
sampled maximum compartment pressure, or final compartment volume. Define SI
units and indices from the common baseline graph. For each candidate and each
declared scenario, report the baseline value, candidate value, and paired
candidate-minus-baseline difference. Calculate values from each run's summary,
not a supplied difference. Track numerical statuses. Only when all the relevant
baseline and candidate runs are numerically passing and valid, report the
minimum and maximum of the paired differences and their scenario identifiers;
otherwise return no envelope while retaining each usable paired value and each
missing status. Scenario coverage is explicit and incomplete cases are never
silently dropped. A finite scenario envelope is not a probabilistic confidence
interval, a bound outside the supplied scenarios, a benefit judgment, or a
clinical recommendation. No aggregate ranking is permitted.

The command takes an existing bundle, strict bounded JSON metric selection,
and a new output file; it must not overwrite an existing file or mutate the
bundle. Record manifest/report/selection and executable hashes in the result.
Do not add new HTTP or MCP surfaces during this local verification.

Run the existing three-scenario, two-candidate synthetic shunt manifest with
the same accepted numerical criteria. For shunt mean flow (connection 8), left
and right ventricular sampled maxima (compartments 0 and 4), and final left
ventricular volume (compartment 0), independently reconstruct all 24 paired
differences from raw volumes, integrated transfers and the manifest pressure
laws. Match flow differences within 1e-12 m³/s, pressures within 1e-8 Pa and
volume within 1e-12 m³. Verify envelopes and scenario provenance exactly.
Exercise invalid metrics and indices, duplicate IDs, oversized selection,
missing scenario/candidate, malformed and nonfinite data, failed baselines or
candidates, partial coverage, output-overwrite rejection and bundle corruption.
Full valid output must include all six candidate/scenario pairs; incomplete cases
must not produce an envelope. Preserve source hashes, raw inputs and results,
resource measurements and failures. Validate Rust 1.88 and 1.99 focused tests
and Clippy, with <=120 s and 2 GiB per process and <=1800 s campaign. This
reuses observed synthetic cases and does not change the failed 3D flow gate.
