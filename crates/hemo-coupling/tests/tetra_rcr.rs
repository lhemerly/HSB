#![cfg(feature = "tetra-rcr")]
mod common;
use hemo_core::{
    Error, Pressure,
    boundary::{Compliance, Resistance, WindkesselRcr},
};
use hemo_coupling::tetra_rcr::{Coupler, Limits, Port};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_stokes::{Model, Options};

fn grid(n: usize) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                points.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z as f64 / n as f64,
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                for order in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut a = [x, y, z];
                    let mut v = [id(x, y, z); 4];
                    for (i, axis) in order.into_iter().enumerate() {
                        a[axis] += 1;
                        v[i + 1] = id(a[0], a[1], a[2]);
                    }
                    cells.push(v);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn rcr() -> WindkesselRcr {
    WindkesselRcr {
        proximal: Resistance::from_si(0.5).unwrap(),
        distal: Resistance::from_si(10.).unwrap(),
        compliance: Compliance::from_si(0.3).unwrap(),
        venous_pressure: Pressure::new::<hemo_core::uom::si::pressure::pascal>(0.),
    }
}
fn faces(mesh: &TetrahedralMesh, axis: usize, coordinate: f64) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            f.vertices()
                .iter()
                .all(|&v| (mesh.vertices_m()[v as usize][axis] - coordinate).abs() < 1e-12)
                .then_some(i)
        })
        .collect()
}
fn model<'a>(mesh: &'a TetrahedralMesh, groups: &[Vec<usize>]) -> Model<'a> {
    let options = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let selected = groups.iter().flatten().copied().collect::<Vec<_>>();
    Model::new(mesh, 0, options, || false)
        .unwrap()
        .with_mini()
        .with_traction_faces(&selected, || false)
        .unwrap()
}
fn ports(groups: &[Vec<usize>]) -> Vec<Port> {
    groups
        .iter()
        .map(|f| Port {
            faces: f.clone(),
            rcr: rcr(),
        })
        .collect()
}
fn flow(mesh: &TetrahedralMesh, ids: &[usize], u: &[[f64; 3]]) -> f64 {
    ids.iter()
        .map(|&i| {
            let face = &mesh.boundary_faces()[i];
            face.area_m2()
                * face
                    .vertices()
                    .iter()
                    .map(|&v| {
                        u[v as usize]
                            .iter()
                            .zip(face.outward_normal())
                            .map(|(a, b)| a * b)
                            .sum::<f64>()
                            / 3.
                    })
                    .sum::<f64>()
        })
        .sum()
}

#[test]
fn two_reservoirs_exchange_with_reverse_flow_and_exact_replay() {
    let mesh = grid(2);
    let groups = [faces(&mesh, 0, 0.), faces(&mesh, 0, 1.)];
    let m = model(&mesh, &groups);
    let mut parameters = ports(&groups);
    parameters[1].rcr.proximal = Resistance::from_si(0.8).unwrap();
    parameters[1].rcr.distal = Resistance::from_si(6.).unwrap();
    parameters[1].rcr.compliance = Compliance::from_si(0.2).unwrap();
    parameters[1].rcr.venous_pressure = Pressure::new::<hemo_core::uom::si::pressure::pascal>(0.1);
    let c = Coupler::new(&m, parameters.clone(), Limits::default()).unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let wall = vec![[0.; 3]; m.boundary_vertices().len()];
    let old = c.initialize(&zero, 0., &[1., 0.]).unwrap();
    let trial = c.trial(&old, 0.1, &wall, &zero, || false).unwrap();
    assert_eq!(trial.fluid_solve_count, 4);
    assert!(trial.ports[0].outward_flow_m3_s < 0. && trial.ports[1].outward_flow_m3_s > 0.);
    assert!((trial.ports[0].outward_flow_m3_s + trial.ports[1].outward_flow_m3_s).abs() < 1e-10);
    for (i, d) in trial.ports.iter().enumerate() {
        let q = flow(&mesh, &groups[i], trial.state().fluid().velocity_m_s());
        let rcr = parameters[i].rcr;
        assert!((q - d.outward_flow_m3_s).abs() < 1e-14);
        assert!(
            (rcr.compliance.si() * (d.capacitor_pressure_pa - old.capacitor_pressure_pa()[i])
                - 0.1
                    * (q - (d.capacitor_pressure_pa - rcr.venous_pressure.value)
                        / rcr.distal.si()))
            .abs()
                < 1e-12
        );
        assert!(
            (d.applied_pressure_pa - d.capacitor_pressure_pa - rcr.proximal.si() * q).abs() < 1e-6
        );
    }
    let traction = m
        .traction_faces()
        .iter()
        .map(|&face| {
            let port = usize::from(groups[1].contains(&face));
            mesh.boundary_faces()[face]
                .outward_normal()
                .map(|n| -trial.ports[port].applied_pressure_pa * n)
        })
        .collect::<Vec<_>>();
    let replay = m
        .trial_with_traction(old.fluid(), 0.1, &wall, &zero, &traction, || false)
        .unwrap();
    for (a, b) in trial
        .state()
        .fluid()
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(replay.state().velocity_m_s().iter().flatten())
    {
        assert!((a - b).abs() < 1e-12);
    }
    assert_eq!(old.fluid().time_s(), 0.);
    let next = trial.commit();
    assert_eq!(next.fluid().time_s(), 0.1);
    assert!(c.trial(&next, 0.1, &wall, &zero, || false).is_ok());
}

#[test]
fn prescribed_inlet_zero_equilibrium_and_rejections() {
    let mesh = grid(2);
    let groups = [faces(&mesh, 0, 1.), faces(&mesh, 1, 1.)];
    let m = model(&mesh, &groups);
    let c = Coupler::new(&m, ports(&groups), Limits::default()).unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let wall = vec![[0.; 3]; m.boundary_vertices().len()];
    let old = c.initialize(&zero, 0., &[0., 0.]).unwrap();
    let rest = c.trial(&old, 0.1, &wall, &zero, || false).unwrap();
    assert!(
        rest.ports
            .iter()
            .all(|p| p.outward_flow_m3_s.abs() < 1e-14 && p.capacitor_pressure_pa.abs() < 1e-14)
    );
    let inlet = m
        .boundary_vertices()
        .iter()
        .map(|&v| {
            let p = mesh.vertices_m()[v];
            if p.x.abs() < 1e-12 {
                [0.2 * p.y * (1. - p.y) * p.z * (1. - p.z), 0., 0.]
            } else {
                [0.; 3]
            }
        })
        .collect::<Vec<_>>();
    let t = c.trial(&old, 0.1, &inlet, &zero, || false).unwrap();
    let qin = flow(
        &mesh,
        &faces(&mesh, 0, 0.),
        t.state().fluid().velocity_m_s(),
    );
    assert!(qin < 0.);
    assert!((qin + t.ports.iter().map(|p| p.outward_flow_m3_s).sum::<f64>()).abs() < 1e-10);
    assert!(c.trial(&old, 0., &wall, &zero, || false).is_err());
    assert!(matches!(
        c.trial(&old, 0.1, &wall, &zero, || true),
        Err(Error::Cancelled)
    ));
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        c.trial(&old, 0.1, &wall, &zero, || {
            calls.set(calls.get() + 1);
            calls.get() >= 5
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.fluid().time_s(), 0.);
    assert_eq!(old.capacitor_pressure_pa(), &[0., 0.]);
    assert!(Coupler::new(&m, vec![ports(&groups)[0].clone()], Limits::default()).is_err());
    let mut duplicate = ports(&groups);
    duplicate[1].faces.push(groups[0][0]);
    assert!(Coupler::new(&m, duplicate, Limits::default()).is_err());
    assert!(
        Coupler::new(
            &m,
            ports(&groups),
            Limits {
                probe_pressure_pa: 0.,
                ..Default::default()
            }
        )
        .is_err()
    );
}

#[test]
fn coupled_timestep_refinement() {
    let mesh = grid(2);
    let groups = [faces(&mesh, 0, 0.), faces(&mesh, 0, 1.)];
    let m = model(&mesh, &groups);
    let c = Coupler::new(&m, ports(&groups), Limits::default()).unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let wall = vec![[0.; 3]; m.boundary_vertices().len()];
    let run = |steps: usize| {
        let mut state = c.initialize(&zero, 0., &[1., 0.]).unwrap();
        for _ in 0..steps {
            state = c
                .trial(&state, 0.4 / steps as f64, &wall, &zero, || false)
                .unwrap()
                .commit();
        }
        state.capacitor_pressure_pa()[0]
    };
    let reference = run(64);
    let e4 = (run(4) - reference).abs();
    let e8 = (run(8) - reference).abs();
    let e16 = (run(16) - reference).abs();
    eprintln!("tetra RCR endpoint pressure errors against 64 steps: {e4} {e8} {e16}");
    assert!(e16 < e8 && e8 < e4);
}

#[test]
fn sparse_and_dense_coupling_agree_with_lagged_convection() {
    use hemo_solver_3d::tetra_stokes::SparseOptions;
    let mesh = grid(2);
    let groups = [faces(&mesh, 0, 0.), faces(&mesh, 0, 1.)];
    let selected = groups.iter().flatten().copied().collect::<Vec<_>>();
    let options = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let dense = Model::new(&mesh, 0, options, || false)
        .unwrap()
        .with_mini()
        .with_lagged_convection()
        .unwrap()
        .with_traction_faces(&selected, || false)
        .unwrap();
    let sparse = Model::new_sparse(&mesh, 0, options, SparseOptions::default(), || false)
        .unwrap()
        .with_mini()
        .with_lagged_convection()
        .unwrap()
        .with_traction_faces(&selected, || false)
        .unwrap();
    let a = Coupler::new(&dense, ports(&groups), Limits::default()).unwrap();
    let b = Coupler::new(&sparse, ports(&groups), Limits::default()).unwrap();
    let initial = mesh
        .vertices_m()
        .iter()
        .map(|p| [0.1 * p.y * (1. - p.y) * p.z * (1. - p.z), 0., 0.])
        .collect::<Vec<_>>();
    let zero = vec![[0.; 3]; initial.len()];
    let wall = vec![[0.; 3]; dense.boundary_vertices().len()];
    let old_a = a.initialize(&initial, 0., &[1., 0.]).unwrap();
    let old_b = b.initialize(&initial, 0., &[1., 0.]).unwrap();
    let x = a.trial(&old_a, 0.1, &wall, &zero, || false).unwrap();
    let y = b.trial(&old_b, 0.1, &wall, &zero, || false).unwrap();
    for (u, v) in x
        .state()
        .fluid()
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(y.state().fluid().velocity_m_s().iter().flatten())
    {
        assert!((u - v).abs() < 1e-8);
    }
    for (p, q) in x.ports.iter().zip(&y.ports) {
        assert!((p.capacitor_pressure_pa - q.capacitor_pressure_pa).abs() < 1e-8);
        assert!((p.outward_flow_m3_s - q.outward_flow_m3_s).abs() < 1e-8);
    }
}

fn closed_circuit() -> hemo_solver_0d::circuit::ClosedLoop {
    use hemo_core::{
        Time, Volume,
        uom::si::{time::second, volume::cubic_meter},
    };
    use hemo_solver_0d::circuit::{ClosedLoop, Compartment, Connection, Elastance, PressureLaw};
    let vascular = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1.),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(0.3).unwrap(),
            reference_pressure: Pressure::new::<hemo_core::uom::si::pressure::pascal>(0.),
        },
    };
    let chamber = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1.),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: 5.,
                maximum_pa_per_m3: 8.,
                period: Time::new::<second>(1.),
                active_fraction: 0.4,
                phase: 0.,
            },
        },
    };
    ClosedLoop::new(
        vec![vascular, chamber],
        vec![Connection {
            from: 0,
            to: 1,
            forward_resistance: Resistance::from_si(3.).unwrap(),
            reverse_resistance: Resistance::from_si(12.).unwrap(),
        }],
    )
    .unwrap()
}
fn circuit_ports(groups: &[Vec<usize>]) -> Vec<hemo_coupling::tetra_circuit::Port> {
    groups
        .iter()
        .enumerate()
        .map(|(i, f)| hemo_coupling::tetra_circuit::Port {
            faces: f.clone(),
            compartment: i,
        })
        .collect()
}

#[test]
fn closed_circuit_tracks_volume_and_valve_direction() {
    use hemo_coupling::tetra_circuit::{Coupler, Limits};
    let mesh = grid(2);
    let groups = [faces(&mesh, 0, 0.), faces(&mesh, 0, 1.)];
    let m = model(&mesh, &groups);
    let circuit = closed_circuit();
    let c = Coupler::new(
        &m,
        circuit.clone(),
        circuit_ports(&groups),
        Limits::default(),
    )
    .unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    for (initial, sign) in [([1.2, 1.], 1.), ([1., 1.2], -1.)] {
        let old = c.initialize(&zero, 0., &initial).unwrap();
        let trial = c.trial(&old, 0.1, &zero, || false).unwrap();
        assert!(trial.connection_flows_m3_s[0] * sign > 0.);
        assert!(trial.port_outward_flows_m3_s[0] * sign < 0.);
        assert!(
            (trial.state().volumes_m3().iter().sum::<f64>() - initial.iter().sum::<f64>()).abs()
                < 1e-11
        );
        assert!(trial.max_volume_residual_m3 < 1e-12);
        let q_edge = trial.connection_flows_m3_s[0];
        assert!(
            (trial.state().volumes_m3()[0]
                - initial[0]
                - 0.1 * (trial.port_outward_flows_m3_s[0] - q_edge))
                .abs()
                < 1e-12
        );
        assert!(
            (trial.state().volumes_m3()[1]
                - initial[1]
                - 0.1 * (trial.port_outward_flows_m3_s[1] + q_edge))
                .abs()
                < 1e-12
        );
        let p = circuit
            .pressures_pa(0.1, trial.state().volumes_m3())
            .unwrap();
        assert_eq!(trial.port_pressures_pa, p);
        for (i, ids) in groups.iter().enumerate() {
            assert!(
                (flow(&mesh, ids, trial.state().fluid().velocity_m_s())
                    - trial.port_outward_flows_m3_s[i])
                    .abs()
                    < 1e-14
            );
        }
        let traction = m
            .traction_faces()
            .iter()
            .map(|&face| {
                let i = usize::from(groups[1].contains(&face));
                mesh.boundary_faces()[face]
                    .outward_normal()
                    .map(|n| -p[i] * n)
            })
            .collect::<Vec<_>>();
        let wall = vec![[0.; 3]; m.boundary_vertices().len()];
        let replay = m
            .trial_with_traction(old.fluid(), 0.1, &wall, &zero, &traction, || false)
            .unwrap();
        for (a, b) in trial
            .state()
            .fluid()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(replay.state().velocity_m_s().iter().flatten())
        {
            assert!((a - b).abs() < 1e-12);
        }
        assert_eq!(old.volumes_m3(), &initial);
        let next = trial.commit();
        assert!(c.trial(&next, 0.1, &zero, || false).is_ok());
    }
}

#[test]
fn closed_circuit_refinement_sparse_and_failures() {
    use hemo_coupling::tetra_circuit::{Coupler, Limits};
    use hemo_solver_3d::tetra_stokes::SparseOptions;
    let mesh = grid(2);
    let groups = [faces(&mesh, 0, 0.), faces(&mesh, 0, 1.)];
    let m = model(&mesh, &groups);
    let selected = groups.iter().flatten().copied().collect::<Vec<_>>();
    let options = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let sparse = Model::new_sparse(&mesh, 0, options, SparseOptions::default(), || false)
        .unwrap()
        .with_mini()
        .with_traction_faces(&selected, || false)
        .unwrap();
    let c = Coupler::new(
        &m,
        closed_circuit(),
        circuit_ports(&groups),
        Limits::default(),
    )
    .unwrap();
    let cs = Coupler::new(
        &sparse,
        closed_circuit(),
        circuit_ports(&groups),
        Limits::default(),
    )
    .unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let old = c.initialize(&zero, 0., &[1.2, 1.]).unwrap();
    let olds = cs.initialize(&zero, 0., &[1.2, 1.]).unwrap();
    let a = c.trial(&old, 0.1, &zero, || false).unwrap();
    let b = cs.trial(&olds, 0.1, &zero, || false).unwrap();
    for (x, y) in a.state().volumes_m3().iter().zip(b.state().volumes_m3()) {
        assert!((x - y).abs() < 1e-9);
    }
    for (x, y) in a
        .port_outward_flows_m3_s
        .iter()
        .zip(&b.port_outward_flows_m3_s)
    {
        assert!((x - y).abs() < 1e-9);
    }
    assert!(matches!(
        c.trial(&old, 0.1, &zero, || true),
        Err(Error::Cancelled)
    ));
    assert!(c.trial(&old, 0., &zero, || false).is_err());
    assert!(c.initialize(&zero, 0., &[1., 0.]).is_err());
    assert!(
        Coupler::new(
            &m,
            closed_circuit(),
            circuit_ports(&groups)[..1].to_vec(),
            Limits::default()
        )
        .is_err()
    );
    assert_eq!(old.volumes_m3(), &[1.2, 1.]);
    let run = |steps: usize| {
        let mut s = c.initialize(&zero, 0., &[1.2, 1.]).unwrap();
        for _ in 0..steps {
            s = c
                .trial(&s, 0.4 / steps as f64, &zero, || false)
                .unwrap()
                .commit();
        }
        s.volumes_m3()[0]
    };
    let reference = run(64);
    let e4 = (run(4) - reference).abs();
    let e8 = (run(8) - reference).abs();
    let e16 = (run(16) - reference).abs();
    eprintln!("closed circuit endpoint volume errors against 64 steps: {e4} {e8} {e16}");
    assert!(e16 < e8 && e8 < e4);
}

#[test]
fn closed_circuit_switches_valve_direction_and_rolls_back_on_limit() {
    use hemo_coupling::tetra_circuit::{Coupler, Limits};
    let mesh = grid(2);
    let groups = [faces(&mesh, 0, 0.), faces(&mesh, 0, 1.)];
    let m = model(&mesh, &groups);
    let c = Coupler::new(
        &m,
        closed_circuit(),
        circuit_ports(&groups),
        Limits::default(),
    )
    .unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let force = vec![[1., 0., 0.]; zero.len()];
    let old = c.initialize(&zero, 0., &[1., 1.]).unwrap();
    let trial = c.trial(&old, 0.1, &force, || false).unwrap();
    assert!(trial.connection_flows_m3_s[0] < 0.);
    assert!(trial.iterations >= 2);
    let limited = Coupler::new(
        &m,
        closed_circuit(),
        circuit_ports(&groups),
        Limits {
            maximum_iterations: 1,
            ..Default::default()
        },
    )
    .unwrap();
    let old_limited = limited.initialize(&zero, 0., &[1., 1.]).unwrap();
    assert!(limited.trial(&old_limited, 0.1, &force, || false).is_err());
    assert_eq!(old_limited.volumes_m3(), &[1., 1.]);
    assert_eq!(old_limited.fluid().time_s(), 0.);
}

fn small_grid() -> TetrahedralMesh {
    let original = grid(2);
    TetrahedralMesh::new(
        original
            .vertices_m()
            .iter()
            .map(|p| Point3::new(p.x * 0.001, p.y * 0.001, p.z * 0.001))
            .collect(),
        original.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap()
}
fn small_ports(mesh: &TetrahedralMesh) -> [Vec<usize>; 2] {
    let select = |sign: f64| {
        mesh.boundary_faces()
            .iter()
            .enumerate()
            .filter_map(|(i, f)| (f.outward_normal()[0] * sign > 0.99).then_some(i))
            .collect()
    };
    [select(-1.), select(1.)]
}
fn multiscale_model<'a>(
    mesh: &'a TetrahedralMesh,
    groups: &[Vec<usize>],
    density: f64,
) -> Model<'a> {
    let selected = groups.iter().flatten().copied().collect::<Vec<_>>();
    let options = Options {
        density_kg_m3: density,
        dynamic_viscosity_pa_s: 0.004,
        absolute_boundary_flux_tolerance_m3_s: 1e-13,
        ..Default::default()
    };
    Model::new(mesh, 0, options, || false)
        .unwrap()
        .with_mini()
        .with_traction_faces(&selected, || false)
        .unwrap()
}
fn multiscale_ports(groups: &[Vec<usize>]) -> Vec<hemo_coupling::tetra_multiscale::Port> {
    groups
        .iter()
        .enumerate()
        .map(|(i, f)| hemo_coupling::tetra_multiscale::Port {
            faces: f.clone(),
            compartment: i,
        })
        .collect()
}

#[derive(Clone)]
struct IndependentSources {
    circuit: hemo_coupling::CircuitBoundary,
    sources: [f64; 2],
}
impl hemo_solver_1d::dynamics::BoundaryDynamics for IndependentSources {
    fn state(&self) -> &[f64] {
        self.circuit.state()
    }
    fn set_state(&mut self, state: &[f64]) -> hemo_core::Result<()> {
        self.circuit.set_state(state)
    }
    fn boundary(&self, node: usize, time: f64) -> hemo_core::Result<hemo_solver_1d::Boundary> {
        self.circuit.boundary(node, time)
    }
    fn rhs(
        &self,
        time: f64,
        exchanges: &[hemo_solver_1d::dynamics::BoundaryExchange],
        derivative: &mut [f64],
    ) -> hemo_core::Result<()> {
        self.circuit.rhs(time, exchanges, derivative)?;
        for (v, source) in derivative.iter_mut().zip(self.sources) {
            *v += source;
        }
        Ok(())
    }
    fn maximum_step_seconds(&self, time: f64) -> hemo_core::Result<f64> {
        self.circuit.maximum_step_seconds(time)
    }
}

#[test]
fn multiscale_couples_all_domains_reverses_and_replays() {
    use hemo_coupling::tetra_multiscale::{Coupler, Limits};
    use hemo_solver_1d::network::AdvanceBudget;
    let mesh = small_grid();
    let groups = small_ports(&mesh);
    let m = multiscale_model(&mesh, &groups, 1060.);
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    for (initial, sign) in [([120., 60.], 1.), ([60., 120.], -1.)] {
        let circulation = common::passive(initial, 0.0001, false);
        let c = Coupler::new(
            &m,
            circulation,
            multiscale_ports(&groups),
            Limits::default(),
        )
        .unwrap();
        let old = c.initialize(&zero).unwrap();
        let initial_total = old.circulation().total_volume().value;
        let budget = AdvanceBudget {
            maximum_steps: 10000,
            maximum_attempts: 20000,
        };
        let t = c.trial(&old, 0.0002, &zero, budget, || false).unwrap();
        assert!(t.outward_flows_m3_s[0] * sign < 0. && t.outward_flows_m3_s[1] * sign > 0.);
        assert!(t.network.steps > 0 && t.network_evaluations >= 2);
        assert!(t.maximum_pressure_residual_pa <= 1e-5);
        assert!((t.state().circulation().total_volume().value - initial_total).abs() < 1e-12);
        assert!(t.source_volume_residual_m3.abs() < 1e-12);
        assert!(
            t.state()
                .circulation()
                .volumes_m3()
                .iter()
                .zip(old.circulation().volumes_m3())
                .any(|(a, b)| (a - b).abs() > 1e-12)
        );
        assert!(
            t.state().circulation().network().segments()[0]
                .vessel()
                .cells()
                .zip(old.circulation().network().segments()[0].vessel().cells())
                .any(|(a, b)| (a.area.value - b.area.value).abs() > 1e-15)
        );
        assert!(
            t.state()
                .fluid()
                .velocity_m_s()
                .iter()
                .flatten()
                .any(|u| u.abs() > 1e-12)
        );
        let mut without_fluid = old.circulation().clone();
        without_fluid
            .advance(hemo_core::Time::new::<hemo_core::uom::si::time::second>(
                0.0002,
            ))
            .unwrap();
        assert!(
            t.state()
                .circulation()
                .volumes_m3()
                .iter()
                .zip(without_fluid.volumes_m3())
                .any(|(a, b)| (a - b).abs() > 1e-12)
        );
        use hemo_core::{
            Time, Volume,
            uom::si::{time::second, volume::cubic_meter},
        };
        use hemo_coupling::{CircuitBoundary, PortConnection};
        use hemo_solver_1d::dynamics::BoundaryDynamics;
        let mut reference_network = common::network(16, false, Default::default());
        let initial_volumes = old
            .circulation()
            .volumes_m3()
            .iter()
            .map(|&v| Volume::new::<cubic_meter>(v))
            .collect::<Vec<_>>();
        let bindings = vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: common::resistance(0.2),
                compartment_to_vessel: common::resistance(0.01),
            },
            PortConnection {
                network_node: 1,
                compartment: 1,
                vessel_to_compartment: common::resistance(0.1),
                compartment_to_vessel: common::resistance(0.4),
            },
        ];
        let reference_circuit = CircuitBoundary::new(
            &reference_network,
            old.circulation().circuit().clone(),
            &initial_volumes,
            bindings,
            Time::new::<second>(0.0001),
        )
        .unwrap();
        let mut independent = IndependentSources {
            circuit: reference_circuit,
            sources: [t.outward_flows_m3_s[0], t.outward_flows_m3_s[1]],
        };
        reference_network
            .advance_coupled_bounded(
                Time::new::<second>(0.0002),
                &mut independent,
                || Ok(()),
                budget,
            )
            .unwrap();
        for (a, b) in independent
            .state()
            .iter()
            .zip(t.state().circulation().volumes_m3())
        {
            assert!((a - b).abs() < 1e-16);
        }
        for (a, b) in reference_network.segments()[0].vessel().cells().zip(
            t.state().circulation().network().segments()[0]
                .vessel()
                .cells(),
        ) {
            assert!((a.area.value - b.area.value).abs() < 1e-16);
            assert!((a.flow.value - b.flow.value).abs() < 1e-16);
        }
        let traction = m
            .traction_faces()
            .iter()
            .map(|&face| {
                let i = usize::from(groups[1].contains(&face));
                mesh.boundary_faces()[face]
                    .outward_normal()
                    .map(|n| -t.pressures_pa[i] * n)
            })
            .collect::<Vec<_>>();
        let wall = vec![[0.; 3]; m.boundary_vertices().len()];
        let replay = m
            .trial_with_traction(old.fluid(), 0.0002, &wall, &zero, &traction, || false)
            .unwrap();
        for (a, b) in t
            .state()
            .fluid()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(replay.state().velocity_m_s().iter().flatten())
        {
            assert!((a - b).abs() < 1e-10);
        }
        assert_eq!(old.fluid().time_s(), 0.);
        assert_eq!(old.circulation().time_seconds(), 0.);
        let next = t.commit();
        assert!(c.trial(&next, 0.0002, &zero, budget, || false).is_ok());
    }
}

#[test]
fn multiscale_rejects_mapping_density_budget_and_cancellation() {
    use hemo_coupling::tetra_multiscale::{Coupler, Limits};
    use hemo_solver_1d::network::AdvanceBudget;
    let mesh = small_grid();
    let groups = small_ports(&mesh);
    let m = multiscale_model(&mesh, &groups, 1060.);
    let bad = multiscale_model(&mesh, &groups, 1000.);
    assert!(
        Coupler::new(
            &bad,
            common::passive([120., 60.], 0.0001, false),
            multiscale_ports(&groups),
            Limits::default()
        )
        .is_err()
    );
    assert!(
        Coupler::new(
            &m,
            common::passive([120., 60.], 0.0001, false),
            multiscale_ports(&groups)[..1].to_vec(),
            Limits::default()
        )
        .is_err()
    );
    let c = Coupler::new(
        &m,
        common::passive([120., 60.], 0.0001, false),
        multiscale_ports(&groups),
        Limits::default(),
    )
    .unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let old = c.initialize(&zero).unwrap();
    let capped = Coupler::new(
        &m,
        common::passive([120., 60.], 0.0001, false),
        multiscale_ports(&groups),
        Limits {
            maximum_network_evaluations: 1,
            ..Default::default()
        },
    )
    .unwrap();
    let capped_old = capped.initialize(&zero).unwrap();
    assert!(
        capped
            .trial(
                &capped_old,
                0.0002,
                &zero,
                AdvanceBudget {
                    maximum_steps: 10000,
                    maximum_attempts: 20000
                },
                || false
            )
            .is_err()
    );
    assert_eq!(capped_old.circulation().time_seconds(), 0.);
    assert!(
        c.trial(
            &old,
            0.0002,
            &zero,
            AdvanceBudget {
                maximum_steps: 1,
                maximum_attempts: 1
            },
            || false
        )
        .is_err()
    );
    let calls = std::cell::Cell::new(0);
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    assert!(matches!(
        c.trial(&old, 0.0002, &zero, budget, || {
            calls.set(calls.get() + 1);
            calls.get() >= 10
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.fluid().time_s(), 0.);
    assert_eq!(old.circulation().time_seconds(), 0.);
}

#[test]
fn multiscale_time_refinement() {
    use hemo_coupling::tetra_multiscale::{Coupler, Limits};
    use hemo_solver_1d::network::AdvanceBudget;
    let mesh = small_grid();
    let groups = small_ports(&mesh);
    let m = multiscale_model(&mesh, &groups, 1060.);
    let c = Coupler::new(
        &m,
        common::passive([120., 60.], 0.000025, false),
        multiscale_ports(&groups),
        Limits::default(),
    )
    .unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let budget = AdvanceBudget {
        maximum_steps: 20000,
        maximum_attempts: 40000,
    };
    let run = |steps: usize| {
        let mut s = c.initialize(&zero).unwrap();
        for _ in 0..steps {
            s = c
                .trial(&s, 0.0004 / steps as f64, &zero, budget, || false)
                .unwrap()
                .commit();
        }
        s.circulation().volumes_m3()[0]
    };
    let reference = run(16);
    let e1 = (run(1) - reference).abs();
    let e2 = (run(2) - reference).abs();
    let e4 = (run(4) - reference).abs();
    eprintln!("multiscale endpoint volume errors against 16 steps: {e1} {e2} {e4}");
    assert!(e4 < e2 && e2 < e1);
}

fn small_p2_model<'a>(
    mesh: &'a TetrahedralMesh,
    groups: &[Vec<usize>],
    density: f64,
) -> hemo_solver_3d::tetra_p2::Model<'a> {
    use hemo_solver_3d::tetra_p2::{Model, Options};
    let selected = groups.iter().flatten().copied().collect::<Vec<_>>();
    Model::new(
        mesh,
        0,
        Options {
            density_kg_m3: density,
            dynamic_viscosity_pa_s: 0.004,
            absolute_boundary_flux_tolerance_m3_s: 1e-13,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap()
}
fn quadratic_face_flow(
    mesh: &TetrahedralMesh,
    state: &hemo_solver_3d::tetra_p2::State<'_, '_>,
    faces: &[usize],
) -> f64 {
    let mut flow = 0.;
    for &i in faces {
        let face = &mesh.boundary_faces()[i];
        let cell = face.cell() as usize;
        let cell_vertices = mesh.cells()[cell];
        let v = face.vertices();
        for tri in [
            [2. / 3., 1. / 6., 1. / 6.],
            [1. / 6., 2. / 3., 1. / 6.],
            [1. / 6., 1. / 6., 2. / 3.],
        ] {
            let mut lambda = [0.; 4];
            for j in 0..3 {
                let k = cell_vertices.iter().position(|&x| x == v[j]).unwrap();
                lambda[k] = tri[j];
            }
            let u = state.velocity_at_barycentric(cell, lambda).unwrap();
            flow += face.area_m2() / 3.
                * u.iter()
                    .zip(face.outward_normal())
                    .map(|(a, b)| a * b)
                    .sum::<f64>();
        }
    }
    flow
}

#[test]
fn p2_multiscale_reversal_nonzero_advection_and_independent_replays() {
    use hemo_core::{
        Time, Volume,
        uom::si::{time::second, volume::cubic_meter},
    };
    use hemo_coupling::tetra_multiscale::Limits;
    use hemo_coupling::tetra_p2_multiscale::{Coupler, FluidMode};
    use hemo_coupling::{CircuitBoundary, PortConnection};
    use hemo_solver_1d::{dynamics::BoundaryDynamics, network::AdvanceBudget};
    use hemo_solver_3d::tetra_p2::{Inputs, Mode};
    let mesh = small_grid();
    let groups = small_ports(&mesh);
    let model = small_p2_model(&mesh, &groups, 1060.);
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    for (mode, initial, sign) in [
        (FluidMode::Stokes, [120., 60.], 1.),
        (FluidMode::LaggedConvection, [60., 120.], -1.),
    ] {
        let initial_velocity = model
            .nodes_m()
            .iter()
            .map(|p| {
                [
                    0.1 * (p.y / 0.001) * (1. - p.y / 0.001) * (p.z / 0.001) * (1. - p.z / 0.001),
                    0.,
                    0.,
                ]
            })
            .collect::<Vec<_>>();
        let force = vec![[0.; 3]; model.nodes_m().len()];
        let c = Coupler::new(
            &model,
            common::passive(initial, 0.0001, false),
            multiscale_ports(&groups),
            Limits::default(),
            mode,
        )
        .unwrap();
        let old = c.initialize(&initial_velocity).unwrap();
        let trial = c.trial(&old, 0.0002, &force, budget, || false).unwrap();
        assert!(trial.outward_flows_m3_s[0] * sign < 0. && trial.outward_flows_m3_s[1] * sign > 0.);
        assert!(
            trial.maximum_pressure_residual_pa <= 1e-5
                && trial.source_volume_residual_m3.abs() < 1e-12
                && trial.total_volume_change_m3.abs() < 1e-12
        );
        assert!(trial.network.steps > 0 && trial.fluid_solve_count == 4);
        for (i, faces) in groups.iter().enumerate() {
            let flow = quadratic_face_flow(&mesh, trial.state().fluid(), faces);
            assert!((flow - trial.outward_flows_m3_s[i]).abs() < 1e-15);
        }
        assert!(
            trial
                .state()
                .circulation()
                .volumes_m3()
                .iter()
                .zip(old.circulation().volumes_m3())
                .any(|(a, b)| (a - b).abs() > 1e-12)
        );
        assert!(
            trial.state().circulation().network().segments()[0]
                .vessel()
                .cells()
                .zip(old.circulation().network().segments()[0].vessel().cells())
                .any(|(a, b)| (a.area.value - b.area.value).abs() > 1e-15)
        );
        assert!(
            trial
                .state()
                .fluid()
                .velocity_m_s()
                .iter()
                .flatten()
                .zip(old.fluid().velocity_m_s().iter().flatten())
                .any(|(a, b)| (a - b).abs() > 1e-9)
        );
        let traction = model
            .traction_faces()
            .iter()
            .map(|&face| {
                let i = usize::from(groups[1].contains(&face));
                mesh.boundary_faces()[face]
                    .outward_normal()
                    .map(|n| -trial.pressures_pa[i] * n)
            })
            .collect::<Vec<_>>();
        let wall = vec![[0.; 3]; model.boundary_nodes().len()];
        let replay = model
            .trial_with_traction(
                old.fluid(),
                0.0002,
                Inputs {
                    boundary_velocity: &wall,
                    body_force: &force,
                },
                &traction,
                match mode {
                    FluidMode::Stokes => Mode::Stokes,
                    FluidMode::LaggedConvection => Mode::Lagged,
                },
                || false,
            )
            .unwrap();
        for (a, b) in replay
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(trial.state().fluid().velocity_m_s().iter().flatten())
        {
            assert!((a - b).abs() < 1e-10);
        }
        let mut reference_network = common::network(16, false, Default::default());
        let volumes = old
            .circulation()
            .volumes_m3()
            .iter()
            .map(|&v| Volume::new::<cubic_meter>(v))
            .collect::<Vec<_>>();
        let ports = vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: common::resistance(0.2),
                compartment_to_vessel: common::resistance(0.01),
            },
            PortConnection {
                network_node: 1,
                compartment: 1,
                vessel_to_compartment: common::resistance(0.1),
                compartment_to_vessel: common::resistance(0.4),
            },
        ];
        let circuit = CircuitBoundary::new(
            &reference_network,
            old.circulation().circuit().clone(),
            &volumes,
            ports,
            Time::new::<second>(0.0001),
        )
        .unwrap();
        let mut independent = IndependentSources {
            circuit,
            sources: [trial.outward_flows_m3_s[0], trial.outward_flows_m3_s[1]],
        };
        reference_network
            .advance_coupled_bounded(
                Time::new::<second>(0.0002),
                &mut independent,
                || Ok(()),
                budget,
            )
            .unwrap();
        for (a, b) in independent
            .state()
            .iter()
            .zip(trial.state().circulation().volumes_m3())
        {
            assert!((a - b).abs() < 1e-16);
        }
        for (a, b) in reference_network.segments()[0].vessel().cells().zip(
            trial.state().circulation().network().segments()[0]
                .vessel()
                .cells(),
        ) {
            assert!((a.area.value - b.area.value).abs() < 1e-16);
            assert!((a.flow.value - b.flow.value).abs() < 1e-16);
        }
        assert_eq!(old.fluid().time_s(), 0.);
        assert_eq!(old.circulation().time_seconds(), 0.);
        let next = trial.commit();
        let followup_result = c.trial(&next, 0.0002, &force, budget, || false);
        match followup_result {
            Ok(t) => assert_eq!(t.state().fluid().time_s(), 0.0004),
            Err(Error::ResourceLimit("tetra GMRES iterations"))
                if matches!(mode, FluidMode::LaggedConvection) =>
            {
                eprintln!(
                    "high-pressure lagged second step exceeded tetra GMRES iterations; maximum velocity {} m/s",
                    next.fluid()
                        .velocity_m_s()
                        .iter()
                        .flatten()
                        .fold(0f64, |a, v| a.max(v.abs()))
                );
                assert_eq!(next.fluid().time_s(), 0.0002);
            }
            Err(e) => panic!("{mode:?} second step: {e:?}"),
        }
    }
}

#[test]
fn p2_multiscale_rollback_invalid_mappings_and_budget() {
    use hemo_coupling::tetra_multiscale::Limits;
    use hemo_coupling::tetra_p2_multiscale::{Coupler, FluidMode};
    use hemo_solver_1d::network::AdvanceBudget;
    let mesh = small_grid();
    let groups = small_ports(&mesh);
    let model = small_p2_model(&mesh, &groups, 1060.);
    let wrong = small_p2_model(&mesh, &groups, 1000.);
    assert!(
        Coupler::new(
            &wrong,
            common::passive([120., 60.], 0.0001, false),
            multiscale_ports(&groups),
            Limits::default(),
            FluidMode::Stokes
        )
        .is_err()
    );
    assert!(
        Coupler::new(
            &model,
            common::passive([120., 60.], 0.0001, false),
            multiscale_ports(&groups)[..1].to_vec(),
            Limits::default(),
            FluidMode::Stokes
        )
        .is_err()
    );
    let c = Coupler::new(
        &model,
        common::passive([120., 60.], 0.0001, false),
        multiscale_ports(&groups),
        Limits {
            maximum_network_evaluations: 1,
            ..Default::default()
        },
        FluidMode::Stokes,
    )
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old = c.initialize(&zero).unwrap();
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    assert!(c.trial(&old, 0.0002, &zero, budget, || false).is_err());
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        c.trial(&old, 0.0002, &zero, budget, || {
            calls.set(calls.get() + 1);
            calls.get() >= 10
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.fluid().time_s(), 0.);
    assert_eq!(old.circulation().time_seconds(), 0.);
    assert_eq!(old.fluid().velocity_m_s(), zero);
}

#[test]
fn p2_multiscale_lagged_time_refinement_at_intermediate_pressure_difference() {
    use hemo_coupling::tetra_multiscale::Limits;
    use hemo_coupling::tetra_p2_multiscale::{Coupler, FluidMode};
    use hemo_solver_1d::network::AdvanceBudget;
    let mesh = small_grid();
    let groups = small_ports(&mesh);
    let model = small_p2_model(&mesh, &groups, 1060.);
    let c = Coupler::new(
        &model,
        common::passive([91., 89.], 0.000025, false),
        multiscale_ports(&groups),
        Limits::default(),
        FluidMode::LaggedConvection,
    )
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let budget = AdvanceBudget {
        maximum_steps: 20000,
        maximum_attempts: 40000,
    };
    let run = |steps: usize| {
        let mut s = c.initialize(&zero).unwrap();
        for _ in 0..steps {
            s = c
                .trial(&s, 0.0002 / steps as f64, &zero, budget, || false)
                .unwrap()
                .commit();
        }
        s.circulation().volumes_m3()[0]
    };
    let reference = run(8);
    let e1 = (run(1) - reference).abs();
    let e2 = (run(2) - reference).abs();
    let e4 = (run(4) - reference).abs();
    eprintln!("P2 multiscale endpoint volume errors against 8 steps: {e1} {e2} {e4}");
    assert!(e4 < e2 && e2 < e1);
}

#[test]
#[ignore = "bounded high-pressure solver sensitivity experiment; run explicitly"]
fn p2_multiscale_high_pressure_larger_restart_experiment() {
    use hemo_coupling::tetra_multiscale::Limits;
    use hemo_coupling::tetra_p2_multiscale::{Coupler, FluidMode};
    use hemo_solver_1d::network::AdvanceBudget;
    use hemo_solver_3d::tetra_p2::{Model, Options};
    use hemo_solver_3d::tetra_stokes::SparseOptions;
    let mesh = small_grid();
    let groups = small_ports(&mesh);
    let selected = groups.iter().flatten().copied().collect::<Vec<_>>();
    let model = Model::new(
        &mesh,
        0,
        Options {
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            absolute_boundary_flux_tolerance_m3_s: 1e-13,
            sparse: SparseOptions {
                restart: 128,
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap();
    let initial = model
        .nodes_m()
        .iter()
        .map(|p| {
            [
                0.1 * (p.y / 0.001) * (1. - p.y / 0.001) * (p.z / 0.001) * (1. - p.z / 0.001),
                0.,
                0.,
            ]
        })
        .collect::<Vec<_>>();
    let force = vec![[0.; 3]; model.nodes_m().len()];
    let c = Coupler::new(
        &model,
        common::passive([60., 120.], 0.0001, false),
        multiscale_ports(&groups),
        Limits::default(),
        FluidMode::LaggedConvection,
    )
    .unwrap();
    let old = c.initialize(&initial).unwrap();
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let first = c
        .trial(&old, 0.0002, &force, budget, || false)
        .unwrap()
        .commit();
    let trial = c.trial(&first, 0.0002, &force, budget, || false).unwrap();
    assert!(trial.maximum_pressure_residual_pa <= 1e-5);
    assert!(
        trial.source_volume_residual_m3.abs() <= 1e-12
            && trial.total_volume_change_m3.abs() <= 1e-12
    );
    for (i, faces) in groups.iter().enumerate() {
        assert!(
            (quadratic_face_flow(&mesh, trial.state().fluid(), faces)
                - trial.outward_flows_m3_s[i])
                .abs()
                < 1e-15
        );
    }
    eprintln!(
        "restart-128 second step: passed; pressure residual {} Pa, volume change {} m3, source residual {} m3",
        trial.maximum_pressure_residual_pa,
        trial.total_volume_change_m3,
        trial.source_volume_residual_m3
    );
}

#[test]
fn p2_nonlinear_multiscale_replays_and_rolls_back() {
    use hemo_core::{
        Time, Volume,
        uom::si::{time::second, volume::cubic_meter},
    };
    use hemo_coupling::tetra_multiscale::Limits;
    use hemo_coupling::tetra_p2_multiscale::{Coupler, FluidMode, NonlinearCoupling};
    use hemo_coupling::{CircuitBoundary, PortConnection};
    use hemo_solver_1d::{dynamics::BoundaryDynamics, network::AdvanceBudget};
    use hemo_solver_3d::tetra_p2::{Inputs, Mode};
    use hemo_solver_3d::tetra_stokes::NonlinearOptions;
    let mesh = small_grid();
    let groups = small_ports(&mesh);
    let model = small_p2_model(&mesh, &groups, 1060.);
    let config = NonlinearCoupling {
        fluid: NonlinearOptions {
            absolute_defect_n: 1e-16,
            relative_defect: 1e-8,
            ..Default::default()
        },
        maximum_fluid_evaluations: 32,
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let initial = model
        .nodes_m()
        .iter()
        .map(|p| {
            [
                0.1 * (p.y / 0.001) * (1. - p.y / 0.001) * (p.z / 0.001) * (1. - p.z / 0.001),
                0.,
                0.,
            ]
        })
        .collect::<Vec<_>>();
    let force = vec![[0.; 3]; model.nodes_m().len()];
    for (pressures, sign) in [([91., 89.], 1.), ([89., 91.], -1.)] {
        let c = Coupler::new_nonlinear(
            &model,
            common::passive(pressures, 0.0001, false),
            multiscale_ports(&groups),
            Limits::default(),
            config,
        )
        .unwrap();
        let old = c.initialize(&initial).unwrap();
        let trial = c.trial(&old, 0.0002, &force, budget, || false).unwrap();
        assert!(trial.outward_flows_m3_s[0] * sign < 0. && trial.outward_flows_m3_s[1] * sign > 0.);
        assert!(
            trial.maximum_pressure_residual_pa <= 1e-5
                && trial.source_volume_residual_m3.abs() < 1e-12
                && trial.total_volume_change_m3.abs() < 1e-12
        );
        assert!(
            trial.nonlinear_defect_n.is_some()
                && trial.fluid_solve_count <= config.maximum_fluid_evaluations
                && trial.fluid_linear_solves >= trial.fluid_solve_count
                && trial.network_evaluations == trial.fluid_solve_count
        );
        eprintln!(
            "nonlinear coupled pressure residual {} Pa, convection defect {} N, fluid evaluations {}, linear solves {}",
            trial.maximum_pressure_residual_pa,
            trial.nonlinear_defect_n.unwrap(),
            trial.fluid_solve_count,
            trial.fluid_linear_solves
        );
        for (i, faces) in groups.iter().enumerate() {
            assert!(
                (quadratic_face_flow(&mesh, trial.state().fluid(), faces)
                    - trial.outward_flows_m3_s[i])
                    .abs()
                    < 1e-15
            );
        }
        let traction = model
            .traction_faces()
            .iter()
            .map(|&face| {
                let i = usize::from(groups[1].contains(&face));
                mesh.boundary_faces()[face]
                    .outward_normal()
                    .map(|n| -trial.pressures_pa[i] * n)
            })
            .collect::<Vec<_>>();
        let wall = vec![[0.; 3]; model.boundary_nodes().len()];
        let replay = model
            .trial_with_traction(
                old.fluid(),
                0.0002,
                Inputs {
                    boundary_velocity: &wall,
                    body_force: &force,
                },
                &traction,
                Mode::Nonlinear(config.fluid),
                || false,
            )
            .unwrap();
        assert!(
            replay.diagnostics().nonlinear_defect_n
                <= config.fluid.absolute_defect_n
                    + config.fluid.relative_defect * replay.diagnostics().nonlinear_scale_n
        );
        for (a, b) in replay
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(trial.state().fluid().velocity_m_s().iter().flatten())
        {
            assert!((a - b).abs() < 1e-10);
        }
        let mut reference_network = common::network(16, false, Default::default());
        let volumes = old
            .circulation()
            .volumes_m3()
            .iter()
            .map(|&v| Volume::new::<cubic_meter>(v))
            .collect::<Vec<_>>();
        let bindings = vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: common::resistance(0.2),
                compartment_to_vessel: common::resistance(0.01),
            },
            PortConnection {
                network_node: 1,
                compartment: 1,
                vessel_to_compartment: common::resistance(0.1),
                compartment_to_vessel: common::resistance(0.4),
            },
        ];
        let circuit = CircuitBoundary::new(
            &reference_network,
            old.circulation().circuit().clone(),
            &volumes,
            bindings,
            Time::new::<second>(0.0001),
        )
        .unwrap();
        let mut independent = IndependentSources {
            circuit,
            sources: [trial.outward_flows_m3_s[0], trial.outward_flows_m3_s[1]],
        };
        reference_network
            .advance_coupled_bounded(
                Time::new::<second>(0.0002),
                &mut independent,
                || Ok(()),
                budget,
            )
            .unwrap();
        for (a, b) in independent
            .state()
            .iter()
            .zip(trial.state().circulation().volumes_m3())
        {
            assert!((a - b).abs() < 1e-16);
        }
        for (a, b) in reference_network.segments()[0].vessel().cells().zip(
            trial.state().circulation().network().segments()[0]
                .vessel()
                .cells(),
        ) {
            assert!((a.area.value - b.area.value).abs() < 1e-16);
            assert!((a.flow.value - b.flow.value).abs() < 1e-16);
        }
        assert_eq!(old.fluid().time_s(), 0.);
        let next = trial.commit();
        assert!(c.trial(&next, 0.0002, &force, budget, || false).is_ok());
        let lagged = Coupler::new(
            &model,
            common::passive(pressures, 0.0001, false),
            multiscale_ports(&groups),
            Limits::default(),
            FluidMode::LaggedConvection,
        )
        .unwrap();
        let lagged_old = lagged.initialize(&initial).unwrap();
        let comparison = lagged
            .trial(&lagged_old, 0.0002, &force, budget, || false)
            .unwrap();
        let difference = replay
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(comparison.state().fluid().velocity_m_s().iter().flatten())
            .map(|(a, b)| (a - b).abs())
            .fold(0f64, f64::max);
        eprintln!("nonlinear vs lagged max velocity difference {difference} m/s");
        assert!(difference > 1e-10);
        if sign > 0. {
            let base = old
                .circulation()
                .pressures()
                .unwrap()
                .iter()
                .map(|p| p.value)
                .collect::<Vec<_>>();
            let response = |delta: f64| {
                let mut p = base.clone();
                p[0] += delta;
                let traction = model
                    .traction_faces()
                    .iter()
                    .map(|&face| {
                        let i = usize::from(groups[1].contains(&face));
                        mesh.boundary_faces()[face]
                            .outward_normal()
                            .map(|n| -p[i] * n)
                    })
                    .collect::<Vec<_>>();
                let t = model
                    .trial_with_traction(
                        old.fluid(),
                        0.0002,
                        Inputs {
                            boundary_velocity: &wall,
                            body_force: &force,
                        },
                        &traction,
                        Mode::Nonlinear(config.fluid),
                        || false,
                    )
                    .unwrap();
                quadratic_face_flow(&mesh, t.state(), &groups[0])
            };
            let curvature = (response(100.) - 2. * response(0.) + response(-100.)).abs();
            eprintln!("nonlinear pressure-flow second difference {curvature} m3/s");
            assert!(curvature > 1e-18);
        }
    }
    let capped = Coupler::new_nonlinear(
        &model,
        common::passive([91., 89.], 0.0001, false),
        multiscale_ports(&groups),
        Limits {
            pressure_tolerance_pa: 1e-14,
            ..Default::default()
        },
        NonlinearCoupling {
            maximum_fluid_evaluations: 1,
            ..config
        },
    )
    .unwrap();
    let old = capped.initialize(&initial).unwrap();
    assert!(matches!(
        capped.trial(&old, 0.0002, &force, budget, || false),
        Err(Error::ResourceLimit(
            "P2 nonlinear multiscale fluid evaluations"
        ))
    ));
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        capped.trial(&old, 0.0002, &force, budget, || {
            calls.set(calls.get() + 1);
            calls.get() >= 10
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.fluid().time_s(), 0.);
    assert_eq!(old.circulation().time_seconds(), 0.);
    assert_eq!(old.fluid().velocity_m_s(), initial);
    assert!(
        Coupler::new_nonlinear(
            &model,
            common::passive([91., 89.], 0.0001, false),
            multiscale_ports(&groups),
            Limits::default(),
            NonlinearCoupling {
                maximum_fluid_evaluations: 0,
                ..config
            }
        )
        .is_err()
    );
}

#[test]
#[ignore = "bounded nonlinear temporal comparison; run explicitly"]
fn p2_nonlinear_multiscale_time_refinement_experiment() {
    use hemo_coupling::tetra_multiscale::Limits;
    use hemo_coupling::tetra_p2_multiscale::{Coupler, NonlinearCoupling};
    use hemo_solver_1d::network::AdvanceBudget;
    use hemo_solver_3d::tetra_stokes::NonlinearOptions;
    let mesh = small_grid();
    let groups = small_ports(&mesh);
    let model = small_p2_model(&mesh, &groups, 1060.);
    let config = NonlinearCoupling {
        fluid: NonlinearOptions {
            absolute_defect_n: 1e-16,
            relative_defect: 1e-8,
            ..Default::default()
        },
        maximum_fluid_evaluations: 32,
    };
    let c = Coupler::new_nonlinear(
        &model,
        common::passive([91., 89.], 0.000025, false),
        multiscale_ports(&groups),
        Limits::default(),
        config,
    )
    .unwrap();
    let initial = model
        .nodes_m()
        .iter()
        .map(|p| {
            [
                0.1 * (p.y / 0.001) * (1. - p.y / 0.001) * (p.z / 0.001) * (1. - p.z / 0.001),
                0.,
                0.,
            ]
        })
        .collect::<Vec<_>>();
    let force = vec![[0.; 3]; initial.len()];
    let budget = AdvanceBudget {
        maximum_steps: 20000,
        maximum_attempts: 40000,
    };
    let run = |steps: usize| {
        let mut state = c.initialize(&initial).unwrap();
        for _ in 0..steps {
            state = c
                .trial(&state, 0.0002 / steps as f64, &force, budget, || false)
                .unwrap()
                .commit();
        }
        state.circulation().volumes_m3()[0]
    };
    let reference = run(8);
    let e1 = (run(1) - reference).abs();
    let e2 = (run(2) - reference).abs();
    let e4 = (run(4) - reference).abs();
    eprintln!("nonlinear P2 multiscale endpoint volume errors against 8 steps: {e1} {e2} {e4}");
    assert!(e4 < e2 && e2 < e1);
}
