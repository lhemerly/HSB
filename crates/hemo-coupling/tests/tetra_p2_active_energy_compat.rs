#![cfg(feature = "p2-fsi-circulation")]
use hemo_coupling::tetra_p2_fsi::CoupledEnergyDiagnostics;

#[test]
fn old_energy_diagnostics_remain_readable_and_active_work_round_trips() {
    let old: serde_json::Value =
        serde_json::from_str(include_str!("fixtures/legacy_fsi_energy.json")).unwrap();
    assert!(old.get("active_solid_work_j").is_none());
    let mut diagnostics: CoupledEnergyDiagnostics = serde_json::from_value(old.clone()).unwrap();
    assert_eq!(diagnostics.active_solid_work_j, None);
    assert_eq!(serde_json::to_value(diagnostics).unwrap(), old);
    diagnostics.active_solid_work_j = Some(0.125);
    let encoded = serde_json::to_value(diagnostics).unwrap();
    assert_eq!(encoded["active_solid_work_j"], 0.125);
    let restored: CoupledEnergyDiagnostics = serde_json::from_value(encoded).unwrap();
    assert_eq!(restored.active_solid_work_j, Some(0.125));
}
