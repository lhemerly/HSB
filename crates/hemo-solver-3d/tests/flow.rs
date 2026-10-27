use hemo_core::Error;
use hemo_solver_3d::{Acceptance, Config, DIRECTIONS, OPPOSITE, Q, State, WEIGHTS};
use std::sync::atomic::{AtomicUsize, Ordering};

fn config(wall_y: bool) -> Config {
    Config {
        dimensions: [8, 8, 8],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y,
    }
}
fn state(wall: bool) -> State {
    let c = config(wall);
    State::initialize(c, &vec![1.; 512], &vec![[0.; 3]; 512]).unwrap()
}
fn limits() -> Acceptance {
    Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.002,
    }
}

#[test]
fn quadrature_is_symmetric_and_normalized() {
    let sum: f64 = WEIGHTS.iter().map(|&v| f64::from(v)).sum();
    assert!((sum - 1.).abs() < 5e-8);
    for q in 0..Q {
        assert_eq!(OPPOSITE[OPPOSITE[q]], q);
        assert_eq!(DIRECTIONS[q].map(|x| -x), DIRECTIONS[OPPOSITE[q]]);
        assert_eq!(WEIGHTS[q], WEIGHTS[OPPOSITE[q]]);
    }
    for axis in [0usize, 1, 2] {
        let second: f64 = (0..Q)
            .map(|q| f64::from(WEIGHTS[q]) * f64::from(DIRECTIONS[q][axis].pow(2)))
            .sum();
        assert!((second - 1. / 3.).abs() < 2e-8);
    }
}

#[test]
fn stationary_uniform_equilibrium_preserves_mass_and_independence() {
    for wall in [false, true] {
        let initial = state(wall);
        let snapshot = initial.populations().to_vec();
        let a = initial.trial_cpu(8, || false).unwrap();
        let b = initial.trial_cpu(8, || false).unwrap();
        assert_eq!(initial.steps(), 0);
        assert_eq!(initial.populations(), snapshot);
        assert_eq!(a.state().populations(), b.state().populations());
        assert!(
            (a.diagnostics().final_mass_lattice / a.diagnostics().initial_mass_lattice - 1.).abs()
                < 2e-5
        );
        assert!(a.diagnostics().maximum_mach < 1e-6);
        assert!(
            a.state()
                .fields()
                .unwrap()
                .velocity_m_s
                .iter()
                .flatten()
                .all(|x| x.abs() < 1e-7)
        );
        let committed = a.commit(limits()).unwrap();
        assert_eq!(committed.steps(), 8);
        let restored = State::from_populations(config(wall), snapshot.clone(), 0).unwrap();
        assert_eq!(restored.populations(), initial.populations());
    }
}

#[test]
fn forcing_produces_outward_oriented_nonzero_flow() {
    let mut c = config(true);
    c.acceleration_x_m_s2 = 100. / 1060.;
    let initial = State::initialize(c, &vec![1.; 512], &vec![[0.; 3]; 512]).unwrap();
    let trial = initial.trial_cpu(40, || false).unwrap();
    let fields = trial.state().fields().unwrap();
    assert!(fields.velocity_m_s.iter().all(|u| u[0] > 0.));
    let q = fields.velocity_m_s.iter().map(|u| u[0]).sum::<f64>() / 512. * 0.004f64.powi(2);
    assert!(q > 0. && (-q + q).abs() < 1e-15);
    trial.commit(limits()).unwrap();
}

#[test]
fn invalid_inputs_and_resource_limits_are_rejected() {
    let mut c = config(true);
    c.dimensions = [512, 512, 2];
    assert!(c.cells().is_err());
    c.dimensions = [512, 512, 512];
    assert!(c.cells().is_err());
    c = config(true);
    c.spacing_m = 0.;
    assert!(c.cells().is_err());
    c = config(true);
    c.timestep_s = f64::NAN;
    assert!(c.cells().is_err());
    c = config(true);
    c.acceleration_x_m_s2 = f64::INFINITY;
    assert!(c.cells().is_err());
    c = config(true);
    c.timestep_s = 1e-12;
    assert!(c.cells().is_err());
    assert!(State::initialize(config(true), &[1.], &[[0.; 3]]).is_err());
    assert!(State::initialize(config(true), &vec![f64::NAN; 512], &vec![[0.; 3]; 512]).is_err());
    assert!(State::initialize(config(true), &vec![1.; 512], &vec![[1e9, 0., 0.]; 512]).is_err());
    let s = state(true);
    assert!(s.trial_cpu(0, || false).is_err());
    assert!(s.trial_cpu(8193, || false).is_err());
    assert!(State::from_populations(config(true), vec![f32::NAN; 512 * Q], 0).is_err());
}

#[test]
fn cancellation_and_failed_acceptance_never_mutate_committed_state() {
    let mut c = config(true);
    c.acceleration_x_m_s2 = 100. / 1060.;
    let initial = State::initialize(c, &vec![1.; 512], &vec![[0.; 3]; 512]).unwrap();
    let before = initial.populations().to_vec();
    assert!(matches!(
        initial.trial_cpu(4, || true),
        Err(Error::Cancelled)
    ));
    let calls = AtomicUsize::new(0);
    assert!(matches!(
        initial.trial_cpu(20, || calls.fetch_add(1, Ordering::SeqCst) >= 2),
        Err(Error::Cancelled)
    ));
    assert_eq!(initial.populations(), before);
    let trial = initial.trial_cpu(4, || false).unwrap();
    let staged = trial.state().clone();
    assert!(!staged.is_committed());
    assert!(matches!(
        staged.trial_cpu(1, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(trial.diagnostics().maximum_mach > 0.);
    let mut detached = *trial.diagnostics();
    detached.maximum_mach = 0.;
    assert_eq!(detached.maximum_mach, 0.);
    assert!(matches!(
        trial.commit(Acceptance {
            maximum_mach: 0.,
            maximum_relative_mass_drift: 0.002
        }),
        Err(Error::Numerical(_))
    ));
    assert_eq!(initial.populations(), before);
    assert_eq!(initial.steps(), 0);
    let accepted = initial
        .trial_cpu(4, || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    assert!(accepted.is_committed());
    assert!(accepted.trial_cpu(1, || false).is_ok());
}

#[test]
#[cfg(feature = "gpu")]
#[ignore = "requires an actual hardware Vulkan device"]
fn hardware_one_step_matches_cpu_and_rejects_cancelled_trial() {
    use hemo_solver_3d::gpu::GpuSolver;
    let mut c = config(true);
    c.acceleration_x_m_s2 = 100. / 1060.;
    let density: Vec<_> = (0..512)
        .map(|i| 1. + 0.001 * ((i as f64) * 0.03).sin())
        .collect();
    let velocities: Vec<_> = (0..512)
        .map(|i| [0.001 * ((i as f64) * 0.11).sin(), 0.0002, 0.0001])
        .collect();
    let initial = State::initialize(c, &density, &velocities).unwrap();
    let before = initial.populations().to_vec();
    let gpu = GpuSolver::new_vulkan().unwrap();
    assert_eq!(gpu.identity().backend, "Vulkan");
    assert!(matches!(
        gpu.trial(&initial, 1, || true),
        Err(Error::Cancelled)
    ));
    let cpu = initial.trial_cpu(1, || false).unwrap();
    let (device, timing) = gpu.trial(&initial, 1, || false).unwrap();
    let staged = device.state().clone();
    assert!(!staged.is_committed());
    assert!(matches!(
        gpu.trial(&staged, 1, || false),
        Err(Error::InvalidInput(_))
    ));
    assert_eq!(initial.populations(), before);
    for (&a, &b) in cpu
        .state()
        .populations()
        .iter()
        .zip(device.state().populations())
    {
        assert!((a - b).abs() <= 2e-6);
    }
    assert!(timing.allocated_buffer_bytes < 128 * 1024 * 1024);
    cpu.commit(limits()).unwrap();
    let accepted = device.commit(limits()).unwrap();
    assert!(accepted.is_committed());
    assert!(gpu.trial(&accepted, 1, || false).is_ok());
}
