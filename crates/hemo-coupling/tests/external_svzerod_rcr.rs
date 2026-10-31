#![cfg(all(feature = "external-svzerod", target_os = "linux"))]
use hemo_coupling::external_svzerod_rcr::{ArtifactHashes, ExternalRcr, Initial, Parameters};
use sha2::{Digest, Sha256};
use std::{
    os::unix::fs::PermissionsExt,
    path::{Path, PathBuf},
    time::{Duration, SystemTime, UNIX_EPOCH},
};

fn hash(path: &Path) -> [u8; 32] {
    Sha256::digest(std::fs::read(path).unwrap()).into()
}
fn parameters() -> Parameters {
    Parameters {
        proximal_pa_s_per_m3: 8e6,
        distal_pa_s_per_m3: 1.2e8,
        compliance_m3_per_pa: 1.5e-9,
        distal_pressure_pa: 500.,
    }
}
fn initial() -> Initial {
    Initial {
        time_seconds: 0.,
        capacitor_pressure_pa: 10_000.,
        flow_m3_s: 1e-5,
        flow_rate_m3_s2: 0.,
    }
}
fn hashes(worker: &Path, library: &Path) -> ArtifactHashes {
    ArtifactHashes {
        worker_sha256: hash(worker),
        library_sha256: hash(library),
    }
}

struct Fixture(PathBuf);
impl Fixture {
    fn new(script: &str) -> (Self, PathBuf, PathBuf) {
        let id = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir =
            std::env::temp_dir().join(format!("heart-external-rcr-{}-{id}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let worker = dir.join("worker");
        let library = dir.join("library");
        std::fs::write(&worker, format!("#!/bin/sh\n{script}\n")).unwrap();
        std::fs::set_permissions(&worker, std::fs::Permissions::from_mode(0o700)).unwrap();
        std::fs::write(&library, b"test library").unwrap();
        (Self(dir), worker, library)
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn rejects_wrong_hash_and_invalid_inputs_before_launch() {
    let (_fixture, worker, library) = Fixture::new("exit 9");
    let mut wrong = hashes(&worker, &library);
    wrong.worker_sha256[0] ^= 1;
    assert!(
        ExternalRcr::spawn(
            &worker,
            &library,
            wrong,
            parameters(),
            initial(),
            50,
            Duration::from_secs(1)
        )
        .is_err()
    );
    let mut invalid = parameters();
    invalid.compliance_m3_per_pa = 0.;
    assert!(
        ExternalRcr::spawn(
            &worker,
            &library,
            hashes(&worker, &library),
            invalid,
            initial(),
            50,
            Duration::from_secs(1)
        )
        .is_err()
    );
    let mut overflow = initial();
    overflow.flow_m3_s = f64::MAX;
    assert!(
        ExternalRcr::spawn(
            &worker,
            &library,
            hashes(&worker, &library),
            parameters(),
            overflow,
            50,
            Duration::from_secs(1)
        )
        .is_err()
    );
}

#[test]
fn malformed_closed_oversized_and_timed_out_workers_are_poisoned() {
    for body in [
        "printf 'BROKEN\\n'",
        "exit 0",
        "printf '%1100s\\n' x",
        "while :; do :; done",
    ] {
        let script =
            format!("printf 'READY 0 0.00001 10080 10000\\n'\nIFS= read -r command\n{body}");
        let (_fixture, worker, library) = Fixture::new(&script);
        let mut external = ExternalRcr::spawn(
            &worker,
            &library,
            hashes(&worker, &library),
            parameters(),
            initial(),
            50,
            Duration::from_millis(100),
        )
        .unwrap();
        let before = external.endpoint();
        assert!(external.trial(0.005, 2e-5).is_err(), "{body}");
        assert_eq!(external.endpoint(), before);
        assert!(external.trial(0.005, 2e-5).is_err());
    }
}

#[test]
fn lost_commit_acknowledgement_and_dropped_trial_do_not_publish_state() {
    for request in ["commit", "drop"] {
        let script = "printf 'READY 0 0.00001 10080 10000\\n'\nIFS= read -r command\nprintf 'TRIAL 0.005 0.00002 9949 9789\\n'\nexit 0";
        let (_fixture, worker, library) = Fixture::new(script);
        let mut external = ExternalRcr::spawn(
            &worker,
            &library,
            hashes(&worker, &library),
            parameters(),
            initial(),
            50,
            Duration::from_secs(1),
        )
        .unwrap();
        let before = external.endpoint();
        let trial = external.trial(0.005, 2e-5).unwrap();
        if request == "commit" {
            assert!(trial.commit().is_err());
        } else {
            drop(trial);
        }
        assert_eq!(external.endpoint(), before);
        assert!(external.trial(0.005, 2e-5).is_err());
    }
}

#[test]
fn near_zero_flow_allows_roundoff_but_rejects_material_mismatch() {
    for (flow, accepted) in [("-2.273736754432319e-20", true), ("1e-10", false)] {
        let script = format!(
            "printf 'READY 0 0 10000 10000\\n'\nIFS= read -r command\nprintf 'TRIAL 0.000025 {flow} 9998 9998\\n'\nIFS= read -r command\nprintf 'OK\\n'"
        );
        let (_fixture, worker, library) = Fixture::new(&script);
        let mut zero = initial();
        zero.flow_m3_s = 0.;
        let mut external = ExternalRcr::spawn(
            &worker,
            &library,
            hashes(&worker, &library),
            parameters(),
            zero,
            50,
            Duration::from_secs(1),
        )
        .unwrap();
        let result = external.trial(0.000025, 0.);
        match result {
            Ok(trial) => {
                assert!(accepted);
                trial.reject().unwrap();
            }
            Err(_) => assert!(!accepted),
        }
    }
}

fn exact_pc(pc: f64, q0: f64, q1: f64, dt: f64, p: Parameters) -> f64 {
    let tau = p.distal_pa_s_per_m3 * p.compliance_m3_per_pa;
    let x = -(-dt / tau).exp_m1();
    p.distal_pressure_pa
        + (pc - p.distal_pressure_pa) * (1. - x)
        + p.distal_pa_s_per_m3 * (q0 * x + (q1 - q0) / dt * (dt - tau * x))
}

#[test]
fn network_terminal_flow_sign_and_single_port_are_checked() {
    use hemo_core::{
        Area, DynamicViscosity, Length, MassDensity, Pressure, VolumeRate,
        uom::si::{
            area::square_meter, dynamic_viscosity::pascal_second, length::meter,
            mass_density::kilogram_per_cubic_meter, pressure::pascal,
            volume_rate::cubic_meter_per_second,
        },
    };
    use hemo_coupling::external_svzerod_network::terminal_outflow;
    use hemo_solver_1d::{
        CellState, Tube,
        network::{Network, NetworkNode, NetworkSegment},
    };
    let tube = Tube::new(
        Length::new::<meter>(0.1),
        Area::new::<square_meter>(1e-4),
        Pressure::new::<pascal>(10000.),
        Pressure::new::<pascal>(50000.),
        MassDensity::new::<kilogram_per_cubic_meter>(1000.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    let state = CellState {
        area: Area::new::<square_meter>(1e-4),
        flow: VolumeRate::new::<cubic_meter_per_second>(1e-6),
    };
    let network = |nodes| {
        Network::new(
            vec![NetworkSegment::new(1, 0, 1, tube, vec![state; 20]).unwrap()],
            nodes,
            Default::default(),
        )
        .unwrap()
    };
    let end = network(vec![NetworkNode::Closed, NetworkNode::External]);
    let start = network(vec![NetworkNode::External, NetworkNode::Closed]);
    assert!((terminal_outflow(&end, 1, 10000.).unwrap() - 1e-6).abs() < 1e-15);
    assert!((terminal_outflow(&start, 0, 10000.).unwrap() + 1e-6).abs() < 1e-15);
    let two = network(vec![NetworkNode::External, NetworkNode::External]);
    assert!(terminal_outflow(&two, 0, 10000.).is_err());
}

#[test]
#[ignore = "requires the separately built pinned native library and worker"]
fn real_native_solver_trials_reject_replay_and_commit() {
    let worker = PathBuf::from(std::env::var_os("HEART_SVZERO_WORKER").expect("worker path"));
    let library = PathBuf::from(std::env::var_os("HEART_SVZERO_LIBRARY").expect("library path"));
    let p = parameters();
    let mut solver = ExternalRcr::spawn(
        &worker,
        &library,
        hashes(&worker, &library),
        p,
        initial(),
        50,
        Duration::from_secs(5),
    )
    .unwrap();
    let start = solver.endpoint();
    assert!(solver.trial(0., 2e-5).is_err());
    assert!(solver.trial(0.005, f64::NAN).is_err());
    assert_eq!(solver.endpoint(), start);
    let first = {
        let trial = solver.trial(0.005, 2e-5).unwrap();
        trial.endpoint()
    };
    assert_eq!(solver.endpoint(), start);
    let different = solver.trial(0.005, 3.5e-5).unwrap();
    assert!((different.endpoint().pressure_pa - first.pressure_pa).abs() > 1.);
    different.reject().unwrap();
    assert_eq!(solver.endpoint(), start);
    let replay = solver.trial(0.005, 2e-5).unwrap();
    assert_eq!(replay.endpoint(), first);
    let committed = replay.commit().unwrap();
    assert_eq!(solver.endpoint(), committed);
    let exact1 = exact_pc(initial().capacitor_pressure_pa, 1e-5, 2e-5, 0.005, p)
        + p.proximal_pa_s_per_m3 * 2e-5;
    let err1 = (committed.pressure_pa - exact1).abs() / exact1.abs().max(1.);
    assert!(err1 < 1e-5, "first relative error {err1}");
    let second = solver.trial(0.005, 3e-5).unwrap().commit().unwrap();
    let exact2 = exact_pc(committed.capacitor_pressure_pa, 2e-5, 3e-5, 0.005, p)
        + p.proximal_pa_s_per_m3 * 3e-5;
    let err2 = (second.pressure_pa - exact2).abs() / exact2.abs().max(1.);
    assert!(err2 < 1e-5, "second relative error {err2}");
    assert_eq!(second.time_seconds, 0.01);
    println!(
        "first_pressure={} exact={} normalized_error={} second_pressure={} exact={} normalized_error={}",
        committed.pressure_pa, exact1, err1, second.pressure_pa, exact2, err2
    );
}

#[test]
#[ignore = "requires the separately built pinned native library and worker"]
fn real_native_solver_handles_flow_reversal_and_changed_window() {
    let worker = PathBuf::from(std::env::var_os("HEART_SVZERO_WORKER").expect("worker path"));
    let library = PathBuf::from(std::env::var_os("HEART_SVZERO_LIBRARY").expect("library path"));
    let p = parameters();
    let mut init = initial();
    init.capacitor_pressure_pa = 5000.;
    init.flow_m3_s = -5e-6;
    let mut solver = ExternalRcr::spawn(
        &worker,
        &library,
        hashes(&worker, &library),
        p,
        init,
        17,
        Duration::from_secs(5),
    )
    .unwrap();
    let first = solver.trial(0.002, 1e-6).unwrap().commit().unwrap();
    let expected = exact_pc(init.capacitor_pressure_pa, init.flow_m3_s, 1e-6, 0.002, p)
        + p.proximal_pa_s_per_m3 * 1e-6;
    assert!((first.pressure_pa - expected).abs() / expected.abs().max(1.) < 1e-5);
    let second = solver.trial(0.01, -2e-6).unwrap().commit().unwrap();
    let expected = exact_pc(first.capacitor_pressure_pa, 1e-6, -2e-6, 0.01, p)
        + p.proximal_pa_s_per_m3 * -2e-6;
    assert!((second.pressure_pa - expected).abs() / expected.abs().max(1.) < 1e-5);
    assert!(second.flow_m3_s < 0.);
    println!(
        "reverse-flow pressure={} exact={} time={}",
        second.pressure_pa, expected, second.time_seconds
    );
}

#[test]
#[ignore = "requires the separately built pinned native library and worker"]
fn real_native_solver_couples_transactionally_to_1d_network() {
    use hemo_core::{
        Area, DynamicViscosity, Length, MassDensity, Pressure, VolumeRate,
        uom::si::{
            area::square_meter, dynamic_viscosity::pascal_second, length::meter,
            mass_density::kilogram_per_cubic_meter, pressure::pascal,
            volume_rate::cubic_meter_per_second,
        },
    };
    use hemo_coupling::external_svzerod_network::{self, Limits};
    use hemo_solver_1d::{
        CellState, Tube,
        network::{AdvanceBudget, Network, NetworkNode, NetworkSegment},
    };
    use std::cell::Cell;

    let worker = PathBuf::from(std::env::var_os("HEART_SVZERO_WORKER").expect("worker path"));
    let library = PathBuf::from(std::env::var_os("HEART_SVZERO_LIBRARY").expect("library path"));
    let p = parameters();
    let mut init = initial();
    init.flow_m3_s = 0.;
    let mut external = ExternalRcr::spawn(
        &worker,
        &library,
        hashes(&worker, &library),
        p,
        init,
        50,
        Duration::from_secs(5),
    )
    .unwrap();
    let tube = Tube::new(
        Length::new::<meter>(0.1),
        Area::new::<square_meter>(1e-4),
        Pressure::new::<pascal>(10000.),
        Pressure::new::<pascal>(50000.),
        MassDensity::new::<kilogram_per_cubic_meter>(1000.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    let state = CellState {
        area: Area::new::<square_meter>(1e-4),
        flow: VolumeRate::new::<cubic_meter_per_second>(0.),
    };
    let segment = NetworkSegment::new(1, 0, 1, tube, vec![state; 20]).unwrap();
    let mut network = Network::new(
        vec![segment],
        vec![NetworkNode::Closed, NetworkNode::External],
        Default::default(),
    )
    .unwrap();
    let limits = Limits {
        maximum_iterations: 32,
        relaxation: 0.5,
        flow_tolerance_m3_s: 2e-9,
        exchange_volume_tolerance_m3: 1e-14,
        network_balance_tolerance_m3: 1e-13,
        network_budget: AdvanceBudget {
            maximum_steps: 100,
            maximum_attempts: 200,
        },
    };
    let snapshot = || {
        network.segments()[0]
            .vessel()
            .cells()
            .map(|s| (s.area.value, s.flow.value))
            .collect::<Vec<_>>()
    };
    let before = snapshot();
    let endpoint = external.endpoint();
    let mut wrong_clock = init;
    wrong_clock.time_seconds = 0.0001;
    let mut mismatched = ExternalRcr::spawn(
        &worker,
        &library,
        hashes(&worker, &library),
        p,
        wrong_clock,
        50,
        Duration::from_secs(5),
    )
    .unwrap();
    assert!(
        external_svzerod_network::advance(&mut network, &mut mismatched, 1, 0.0001, limits, || Ok(
            ()
        ))
        .is_err()
    );
    assert_eq!(network.time_seconds(), 0.);
    let count = Cell::new(0);
    let cancelled =
        external_svzerod_network::advance(&mut network, &mut external, 1, 0.0001, limits, || {
            count.set(count.get() + 1);
            if count.get() >= 3 {
                Err(hemo_core::Error::Cancelled)
            } else {
                Ok(())
            }
        });
    assert!(matches!(cancelled, Err(hemo_core::Error::Cancelled)));
    assert_eq!(external.endpoint(), endpoint);
    assert_eq!(network.time_seconds(), 0.);
    assert_eq!(
        network.segments()[0]
            .vessel()
            .cells()
            .map(|s| (s.area.value, s.flow.value))
            .collect::<Vec<_>>(),
        before
    );
    let mut strict = limits;
    strict.maximum_iterations = 1;
    strict.flow_tolerance_m3_s = 1e-25;
    strict.exchange_volume_tolerance_m3 = 1e-25;
    assert!(
        external_svzerod_network::advance(
            &mut network,
            &mut external,
            1,
            0.0001,
            strict,
            || Ok(())
        )
        .is_err()
    );
    assert_eq!(external.endpoint(), endpoint);
    assert_eq!(network.time_seconds(), 0.);
    assert_eq!(
        network.segments()[0]
            .vessel()
            .cells()
            .map(|s| (s.area.value, s.flow.value))
            .collect::<Vec<_>>(),
        before
    );
    for _ in 0..2 {
        let old = external.endpoint();
        let old_volume = network.stored_volume().value;
        let old_port_flow =
            external_svzerod_network::terminal_outflow(&network, 1, old.pressure_pa).unwrap();
        let report = external_svzerod_network::advance(
            &mut network,
            &mut external,
            1,
            0.0001,
            limits,
            || Ok(()),
        )
        .unwrap();
        let exact = exact_pc(
            old.capacitor_pressure_pa,
            old.flow_m3_s,
            report.endpoint.flow_m3_s,
            0.0001,
            p,
        );
        assert!((report.endpoint.capacitor_pressure_pa - exact).abs() / exact.abs().max(1.) < 1e-5);
        let flow_integral = 0.5 * (old.flow_m3_s + report.endpoint.flow_m3_s) * 0.0001;
        let distal_integral =
            flow_integral - p.compliance_m3_per_pa * (exact - old.capacitor_pressure_pa);
        let balance = network.stored_volume().value - old_volume
            + p.compliance_m3_per_pa
                * (report.endpoint.capacitor_pressure_pa - old.capacitor_pressure_pa)
            + distal_integral;
        assert!(balance.abs() < 1e-13, "combined balance {balance}");
        assert!(report.exchange_volume_error_m3.abs() <= limits.exchange_volume_tolerance_m3);
        assert!(report.endpoint_flow_error_m3_s.abs() <= limits.flow_tolerance_m3_s);
        assert!(
            report.network.volume_balance_error.value.abs() <= limits.network_balance_tolerance_m3
        );
        assert_eq!(network.time_seconds(), report.endpoint.time_seconds);
        let end_port_flow =
            external_svzerod_network::terminal_outflow(&network, 1, report.endpoint.pressure_pa)
                .unwrap();
        println!(
            "COUPLED_WINDOW {}",
            serde_json::json!({
                "time_start":old.time_seconds,"time_end":report.endpoint.time_seconds,
                "q_start":old.flow_m3_s,"q_end":report.endpoint.flow_m3_s,
                "pressure_start":old.pressure_pa,"pressure_end":report.endpoint.pressure_pa,
                "pc_start":old.capacitor_pressure_pa,"pc_end":report.endpoint.capacitor_pressure_pa,
                "network_volume_start":old_volume,"network_volume_end":network.stored_volume().value,
                "network_volume_out":-report.network.external_volume_in.value,
                "network_balance":report.network.volume_balance_error.value,
                "port_flow_start":old_port_flow,"port_flow_end":end_port_flow,
                "reported_volume_error":report.exchange_volume_error_m3,
                "reported_flow_error":report.endpoint_flow_error_m3_s,
                "reported_combined_balance":balance,"iterations":report.iterations,
                "network_steps":report.network.steps,"network_attempts":report.network.attempts
            })
        );
    }
}

#[test]
#[ignore = "requires the separately built pinned native library and worker"]
fn real_native_solver_network_temporal_refinement() {
    use hemo_core::{
        Area, DynamicViscosity, Length, MassDensity, Pressure, VolumeRate,
        uom::si::{
            area::square_meter, dynamic_viscosity::pascal_second, length::meter,
            mass_density::kilogram_per_cubic_meter, pressure::pascal,
            volume_rate::cubic_meter_per_second,
        },
    };
    use hemo_coupling::external_svzerod_network::{self, Limits};
    use hemo_solver_1d::{
        CellState, Tube,
        network::{AdvanceBudget, Network, NetworkNode, NetworkSegment},
    };
    let worker = PathBuf::from(std::env::var_os("HEART_SVZERO_WORKER").expect("worker path"));
    let library = PathBuf::from(std::env::var_os("HEART_SVZERO_LIBRARY").expect("library path"));
    let limits = Limits {
        maximum_iterations: 32,
        relaxation: 0.5,
        flow_tolerance_m3_s: 2e-9,
        exchange_volume_tolerance_m3: 1e-14,
        network_balance_tolerance_m3: 1e-13,
        network_budget: AdvanceBudget {
            maximum_steps: 100,
            maximum_attempts: 200,
        },
    };
    let mut records = Vec::new();
    for count in [2, 4, 8] {
        let tube = Tube::new(
            Length::new::<meter>(0.1),
            Area::new::<square_meter>(1e-4),
            Pressure::new::<pascal>(10000.),
            Pressure::new::<pascal>(50000.),
            MassDensity::new::<kilogram_per_cubic_meter>(1000.),
            DynamicViscosity::new::<pascal_second>(0.004),
        )
        .unwrap();
        let state = CellState {
            area: Area::new::<square_meter>(1e-4),
            flow: VolumeRate::new::<cubic_meter_per_second>(0.),
        };
        let segment = NetworkSegment::new(1, 0, 1, tube, vec![state; 20]).unwrap();
        let mut network = Network::new(
            vec![segment],
            vec![NetworkNode::Closed, NetworkNode::External],
            Default::default(),
        )
        .unwrap();
        let mut init = initial();
        init.flow_m3_s = 0.;
        let mut external = ExternalRcr::spawn(
            &worker,
            &library,
            hashes(&worker, &library),
            parameters(),
            init,
            50,
            Duration::from_secs(5),
        )
        .unwrap();
        let mut windows = Vec::new();
        let dt = 0.0002 / (count as f64);
        for _ in 0..count {
            let r = external_svzerod_network::advance(
                &mut network,
                &mut external,
                1,
                dt,
                limits,
                || Ok(()),
            )
            .unwrap();
            windows.push(serde_json::json!({"volume_error":r.exchange_volume_error_m3,
                "flow_error":r.endpoint_flow_error_m3_s,"network_balance":r.network.volume_balance_error.value,
                "iterations":r.iterations}));
        }
        let cells = network.segments()[0].vessel().cells().collect::<Vec<_>>();
        records.push(
            serde_json::json!({"steps":count,"time":network.time_seconds(),
            "capacitor_pressure":external.endpoint().capacitor_pressure_pa,
            "areas":cells.iter().map(|v|v.area.value).collect::<Vec<_>>(),
            "flows":cells.iter().map(|v|v.flow.value).collect::<Vec<_>>(),"windows":windows}),
        );
    }
    let areas = |i: usize| {
        records[i]["areas"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect::<Vec<_>>()
    };
    let flows = |i: usize| {
        records[i]["flows"]
            .as_array()
            .unwrap()
            .iter()
            .map(|x| x.as_f64().unwrap())
            .collect::<Vec<_>>()
    };
    let (a0, a1, a2) = (areas(0), areas(1), areas(2));
    let (q0, q1, q2) = (flows(0), flows(1), flows(2));
    let peak = |v: &[f64], floor: f64| v.iter().fold(floor, |m, x| m.max(x.abs()));
    let delta = |a: &[f64], b: &[f64], scale: f64| {
        a.iter()
            .zip(b)
            .map(|(x, y)| (x - y).abs() / scale)
            .fold(0., f64::max)
    };
    let area_scale = peak(&a2, 1e-4);
    let flow_scale = peak(&q2, 1e-8);
    let area_coarse = delta(&a0, &a1, area_scale);
    let area_fine = delta(&a1, &a2, area_scale);
    let flow_coarse = delta(&q0, &q1, flow_scale);
    let flow_fine = delta(&q1, &q2, flow_scale);
    let pc = |i: usize| records[i]["capacitor_pressure"].as_f64().unwrap();
    let pc_scale = pc(2).abs().max(1.);
    let pc_coarse = (pc(0) - pc(1)).abs() / pc_scale;
    let pc_fine = (pc(1) - pc(2)).abs() / pc_scale;
    println!(
        "REFINEMENT {}",
        serde_json::json!({"runs":records,"area_coarse":area_coarse,"area_fine":area_fine,
        "flow_coarse":flow_coarse,"flow_fine":flow_fine,"pc_coarse":pc_coarse,"pc_fine":pc_fine})
    );
    assert!(area_fine < 1e-4 && flow_fine < 0.05 && pc_fine < 1e-3);
    assert!(area_fine < area_coarse && flow_fine < flow_coarse && pc_fine < pc_coarse);
}
