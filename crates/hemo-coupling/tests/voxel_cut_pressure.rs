#![cfg(all(feature = "voxel-geometry", feature = "surface-traction"))]

use hemo_core::Error;
use hemo_coupling::{voxel_cut_pressure, voxel_pressure_map::MappingOptions};
use hemo_fields::disk_conforming_section;
use hemo_geom::{
    Point3,
    tetra_conforming_cut::SelectedCutPlane,
    tetra_cut_labels::{self, CapPorts},
    volume::TetrahedralMesh,
    voxel_links::FaceLabel,
    voxel_map::Grid,
};
use hemo_solver_3d::{
    Config,
    voxel::sparse::{
        SparseState,
        pressure::{Acceptance, PortPressure, PressureState},
    },
};

#[allow(dead_code)]
#[path = "../examples/support/pressure_channel_circulation.rs"]
mod circulation_fixture;

fn cube() -> TetrahedralMesh {
    let id = |p: [usize; 3]| (p[2] * 4 + p[1] * 2 + p[0]) as u32;
    let mut points = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                points.push(Point3::new(
                    x as f64 * 0.004,
                    y as f64 * 0.004,
                    z as f64 * 0.004,
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for axes in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut p = [0; 3];
        let mut cell = [0; 4];
        cell[0] = id(p);
        for (i, axis) in axes.into_iter().enumerate() {
            p[axis] += 1;
            cell[i + 1] = id(p);
        }
        cells.push(cell);
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

fn narrow_bridge() -> TetrahedralMesh {
    use std::collections::BTreeMap;
    let ys = [0., 0.004, 0.008, 0.0083];
    let mut indices = BTreeMap::new();
    let mut points = Vec::new();
    let mut cells = Vec::new();
    for x in 0..3 {
        for y in 0..3 {
            if x == 1 && y != 2 {
                continue;
            }
            for axes in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let mut p = [x, y, 0];
                let mut cell = [0; 4];
                for (i, slot) in cell.iter_mut().enumerate() {
                    if i > 0 {
                        p[axes[i - 1]] += 1;
                    }
                    let next = points.len() as u32;
                    *slot = *indices.entry(p).or_insert_with(|| {
                        points.push(Point3::new(
                            p[0] as f64 * 0.004,
                            ys[p[1]],
                            p[2] as f64 * 0.004,
                        ));
                        next
                    });
                }
                cells.push(cell);
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

#[test]
fn undersampled_bridge_withholds_pressure_domain() {
    let mesh = narrow_bridge();
    let cut = disk_conforming_section::build(
        &mesh,
        SelectedCutPlane {
            origin_m: [0.002, 0.0013, 0.002],
            normal: [0., 1., 0.],
            disk_radius_m: 0.003,
        },
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let original: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|f| {
            if f.vertices().iter().all(|&v| {
                let p = mesh.vertices_m()[v as usize];
                p.x >= 0.008 && p.y == 0.
            }) {
                FaceLabel::Port(3)
            } else {
                FaceLabel::Wall
            }
        })
        .collect();
    let labels = tetra_cut_labels::transfer(
        &mesh,
        cut.cut(),
        &original,
        &[3],
        CapPorts {
            positive: 10,
            negative: 11,
        },
        Default::default(),
        || false,
    )
    .unwrap();
    let domain_index = labels
        .domains()
        .iter()
        .position(|faces| {
            faces.contains(&FaceLabel::Port(3)) && faces.contains(&FaceLabel::Port(10))
        })
        .unwrap();
    let grid = Grid {
        origin_m: [-0.00183, -0.002, -0.00191],
        spacing_m: 0.001,
        dimensions: [16, 13, 8],
    };
    let config = Config {
        dimensions: grid.dimensions,
        spacing_m: grid.spacing_m,
        timestep_s: 0.0088,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let options = voxel_cut_pressure::Options {
        voxel: Default::default(),
        boundary_links: Default::default(),
        fluid_links: Default::default(),
        pressure: MappingOptions {
            port_ids: &[3, 10],
            minimum_nodes_per_port: 4,
            limits: Default::default(),
        },
    };
    let mapped =
        voxel_cut_pressure::map(&labels, domain_index, grid, config, options, || false).unwrap();
    assert!(mapped.clear_fluid_components() > 1);
    assert!(mapped.unresolved_boundary_links() > 0);
    assert!(mapped.mapping().ports.iter().all(|p| p.meets_minimum));
    assert!(mapped.mapping().pressure_domain.is_none());
}

#[test]
fn cut_domain_flows_through_classified_ports_to_cpu_pressure_solver() {
    let mesh = cube();
    let cut = disk_conforming_section::build(
        &mesh,
        SelectedCutPlane {
            origin_m: [0.0013, 0.002, 0.002],
            normal: [1., 0., 0.],
            disk_radius_m: 0.003,
        },
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let source_labels: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|face| {
            if face
                .vertices()
                .iter()
                .all(|&v| mesh.vertices_m()[v as usize].x == 0.004)
            {
                FaceLabel::Port(3)
            } else {
                FaceLabel::Wall
            }
        })
        .collect();
    let labels = tetra_cut_labels::transfer(
        &mesh,
        cut.cut(),
        &source_labels,
        &[3],
        CapPorts {
            positive: 10,
            negative: 11,
        },
        Default::default(),
        || false,
    )
    .unwrap();
    let domain_index = labels
        .domains()
        .iter()
        .position(|x| x.contains(&FaceLabel::Port(3)) && x.contains(&FaceLabel::Port(10)))
        .unwrap();
    let grid = Grid {
        origin_m: [-0.002, -0.00183, -0.00191],
        spacing_m: 0.0005,
        dimensions: [16; 3],
    };
    let config = Config {
        dimensions: grid.dimensions,
        spacing_m: grid.spacing_m,
        timestep_s: 0.0022,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let options = voxel_cut_pressure::Options {
        voxel: Default::default(),
        boundary_links: Default::default(),
        fluid_links: Default::default(),
        pressure: MappingOptions {
            port_ids: &[3, 10],
            minimum_nodes_per_port: 4,
            limits: Default::default(),
        },
    };
    assert!(matches!(
        voxel_cut_pressure::map(
            &labels,
            labels.domains().len(),
            grid,
            config.clone(),
            options,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let mut mismatch = config.clone();
    mismatch.spacing_m *= 2.;
    assert!(matches!(
        voxel_cut_pressure::map(&labels, domain_index, grid, mismatch, options, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        voxel_cut_pressure::map(&labels, domain_index, grid, config.clone(), options, || {
            true
        }),
        Err(Error::Cancelled)
    ));
    let missing = voxel_cut_pressure::Options {
        pressure: MappingOptions {
            port_ids: &[3],
            ..options.pressure
        },
        ..options
    };
    assert!(matches!(
        voxel_cut_pressure::map(&labels, domain_index, grid, config.clone(), missing, || {
            false
        }),
        Err(Error::InvalidInput(_))
    ));
    let too_few = voxel_cut_pressure::Options {
        pressure: MappingOptions {
            minimum_nodes_per_port: 500_000,
            ..options.pressure
        },
        ..options
    };
    let underresolved =
        voxel_cut_pressure::map(&labels, domain_index, grid, config.clone(), too_few, || {
            false
        })
        .unwrap();
    assert!(underresolved.mapping().pressure_domain.is_none());
    let absent = voxel_cut_pressure::Options {
        pressure: MappingOptions {
            port_ids: &[3, 10, 99],
            ..options.pressure
        },
        ..options
    };
    let missing_coverage =
        voxel_cut_pressure::map(&labels, domain_index, grid, config.clone(), absent, || {
            false
        })
        .unwrap();
    assert!(missing_coverage.mapping().pressure_domain.is_none());
    assert!(
        missing_coverage
            .mapping()
            .ports
            .iter()
            .any(|p| p.port_id == 99 && !p.meets_minimum)
    );
    let edge_grid = Grid {
        origin_m: [-0.002; 3],
        ..grid
    };
    let ambiguous = voxel_cut_pressure::map(
        &labels,
        domain_index,
        edge_grid,
        config.clone(),
        options,
        || false,
    )
    .unwrap();
    assert!(ambiguous.unresolved_boundary_links() > 0);
    assert!(ambiguous.mapping().pressure_domain.is_none());
    let mapped =
        voxel_cut_pressure::map(&labels, domain_index, grid, config, options, || false).unwrap();
    assert_eq!(mapped.domain_index(), domain_index);
    assert!(std::ptr::eq(
        mapped.voxel().mesh(),
        cut.cut().domains()[domain_index].mesh()
    ));
    assert_eq!(mapped.labels(), labels.domains()[domain_index]);
    assert!(!mapped.boundary_links().links.is_empty() && !mapped.fluid_links().links.is_empty());
    assert_eq!(mapped.unresolved_boundary_links(), 0);
    assert_eq!(mapped.clear_fluid_components(), 1);
    assert!(mapped.mapping().ports.iter().all(|p| p.meets_minimum));
    let domain = mapped.mapping().pressure_domain.as_ref().unwrap().clone();
    let state = PressureState::new(
        domain.clone(),
        SparseState::at_rest(domain.base().clone()).unwrap(),
    )
    .unwrap();
    let schedule = vec![
        vec![
            PortPressure {
                port_id: 3,
                gauge_pa: -0.01
            },
            PortPressure {
                port_id: 10,
                gauge_pa: 0.01
            }
        ];
        8
    ];
    let trial = state.trial_cpu(&schedule, || false).unwrap();
    let diagnostics = trial.diagnostics();
    assert_eq!(diagnostics.steps, 8);
    assert!(diagnostics.maximum_mach < 0.15);
    assert!(
        diagnostics.mass_balance_residual_kg.abs() / diagnostics.initial_interior_mass_kg < 1e-8
    );
    let exchange = &diagnostics.exchanges[1].ports;
    assert!(
        exchange
            .iter()
            .find(|p| p.port_id == 3)
            .unwrap()
            .outward_mass_kg
            > 0.
    );
    assert!(
        exchange
            .iter()
            .find(|p| p.port_id == 10)
            .unwrap()
            .outward_mass_kg
            < 0.
    );
    let committed = trial
        .commit(Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        })
        .unwrap();
    assert_eq!(state.sparse().steps(), 0);

    use hemo_core::{
        Pressure, Volume,
        boundary::Compliance,
        uom::si::{pressure::pascal, volume::cubic_meter},
    };
    use hemo_coupling::sparse_pressure_reservoir::{Limits as CouplingLimits, Reservoir, State};
    use hemo_solver_0d::circuit::{Compartment, PressureLaw};
    let initial = state
        .trial_cpu(&schedule[..1], || false)
        .unwrap()
        .commit(Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        })
        .unwrap();
    let compartment = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(5e-7).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    let reservoirs = vec![
        Reservoir {
            port_id: 10,
            compartment,
            volume: Volume::new::<cubic_meter>(1e-4 + 5e-7 * 0.01),
        },
        Reservoir {
            port_id: 3,
            compartment,
            volume: Volume::new::<cubic_meter>(1e-4 - 5e-7 * 0.01),
        },
    ];
    let coupled = State::new(initial.clone(), reservoirs.clone(), 1e-5, || false).unwrap();
    assert_eq!(
        coupled
            .reservoirs()
            .iter()
            .map(|r| r.port_id)
            .collect::<Vec<_>>(),
        [3, 10]
    );
    assert!(
        State::new(
            initial.clone(),
            vec![reservoirs[0], reservoirs[0]],
            1e-5,
            || false
        )
        .is_err()
    );
    assert!(State::new(initial.clone(), reservoirs.clone(), 1e-20, || false).is_err());
    assert!(matches!(
        State::new(initial, reservoirs, 1e-5, || true),
        Err(Error::Cancelled)
    ));
    let limits = CouplingLimits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-20,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: None,
        solver: Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    };
    let trial = coupled.trial_cpu(8, limits, |_| false).unwrap();
    assert_eq!(trial.steps().len(), 8);
    assert!(trial.steps().iter().all(|s| s.pressure_residual_pa < 1e-5
        && s.probe_transfer_max_difference_kg == 0.
        && s.global_mass_residual_kg.abs() < 1e-9 * 0.212));
    let first_source = trial
        .steps()
        .iter()
        .position(|s| s.exchange.collision_mass_change_kg != 0.)
        .unwrap();
    let limited = CouplingLimits {
        maximum_relative_collision_source: Some(0.),
        ..limits
    };
    let failure = coupled.trial_cpu(8, limited, |_| false).unwrap_err();
    assert!(matches!(failure.cause, Error::Numerical(_)));
    assert_eq!(failure.completed_steps, first_source);
    assert_eq!(coupled.relative_absolute_collision_source(), 0.);
    let finished = trial.commit();
    let a = coupled.trial_cpu(3, limits, |_| false).unwrap().commit();
    let b = a.trial_cpu(5, limits, |_| false).unwrap().commit();
    assert_eq!(
        finished.flow().sparse().shifted_populations(),
        b.flow().sparse().shifted_populations()
    );
    assert_eq!(
        finished
            .reservoirs()
            .iter()
            .map(|r| r.volume.value.to_bits())
            .collect::<Vec<_>>(),
        b.reservoirs()
            .iter()
            .map(|r| r.volume.value.to_bits())
            .collect::<Vec<_>>()
    );
    assert_eq!(
        finished.relative_absolute_collision_source().to_bits(),
        b.relative_absolute_collision_source().to_bits()
    );
    let failure = coupled
        .trial_cpu(8, limits, |completed| completed >= 2)
        .unwrap_err();
    assert!(matches!(failure.cause, Error::Cancelled));
    assert_eq!(failure.completed_steps, 2);
    assert_eq!(coupled.flow().sparse().steps(), 1);
    let reject = CouplingLimits {
        solver: Acceptance {
            maximum_mach: 0.,
            ..limits.solver
        },
        ..limits
    };
    assert!(coupled.trial_cpu(2, reject, |_| false).is_err());
    assert_eq!(coupled.flow().sparse().steps(), 1);
    assert_eq!(committed.sparse().steps(), 8);
    let first = state
        .trial_cpu(&schedule[..3], || false)
        .unwrap()
        .commit(Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        })
        .unwrap();
    let split = first
        .trial_cpu(&schedule[3..], || false)
        .unwrap()
        .commit(Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        })
        .unwrap();
    assert_eq!(
        split.sparse().shifted_populations(),
        committed.sparse().shifted_populations()
    );
    assert!(
        matches!(state.trial_cpu(&schedule, || true), Err(failure) if matches!(failure.cause, Error::Cancelled) && failure.completed_steps == 0)
    );
    assert_eq!(state.sparse().steps(), 0);
    // Reimport defines a caller-owned time-zero initial state after setting
    // pressure-node populations to the circulation's initial pressures.
    use hemo_coupling::sparse_pressure_reservoir::circulation::{Binding, MultiscaleState};
    use hemo_solver_3d::voxel::CollisionMode;
    let (_, circulation) = circulation_fixture::parts(8, 91, 100., 0.0005, false, 1060., None);
    let p = circulation.pressures().unwrap();
    let preseed = vec![
        PortPressure {
            port_id: 3,
            gauge_pa: p[1].value,
        },
        PortPressure {
            port_id: 10,
            gauge_pa: p[0].value,
        },
    ];
    let seeded = state
        .trial_cpu(&[preseed], || false)
        .unwrap()
        .commit(limits.solver)
        .unwrap();
    let reset = SparseState::from_shifted(
        domain.base().clone(),
        seeded.sparse().shifted_populations().to_vec(),
        0,
    )
    .unwrap()
    .with_collision_mode(CollisionMode::RestMassCorrection);
    let seeded = PressureState::new(domain, reset).unwrap();
    let multiscale = MultiscaleState::new(
        seeded,
        circulation,
        vec![
            Binding {
                port_id: 3,
                compartment: 1,
            },
            Binding {
                port_id: 10,
                compartment: 0,
            },
        ],
        1e-5,
        || false,
    )
    .unwrap();
    let joint = multiscale
        .trial_cpu(4, limits, circulation_fixture::budget(), |_| false)
        .unwrap();
    assert_eq!(joint.steps().len(), 4);
    assert!(
        joint
            .steps()
            .iter()
            .any(|s| s.exchange.ports.iter().any(|p| p.outward_mass_kg != 0.))
    );
    assert!(
        joint
            .steps()
            .iter()
            .all(|s| s.circulation_source_residual_m3.abs() < 1e-14
                && s.global_mass_residual_kg.abs() < 1e-9 * 0.3)
    );
    let joint = joint.commit();
    assert_eq!(multiscale.circulation().time_seconds(), 0.);
    assert!(joint.circulation().time_seconds() > 0.);
}
