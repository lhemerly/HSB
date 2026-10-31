//! Synthetic active-fiber matching FSI and 0D/1D cycle; not a physiological model.
#![recursion_limit = "256"]
use hemo_core::{
    Area, DynamicViscosity, Length, MassDensity, Pressure, Time, Volume, VolumeRate,
    boundary::{Compliance, Resistance},
    uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
        volume::cubic_meter, volume_rate::cubic_meter_per_second,
    },
};
use hemo_coupling::{
    Circulation, CirculationOptions, PortConnection,
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, ActiveHyperelasticOld, ActiveRunInput, Inputs, Options, RunBudget,
    },
    tetra_p2_hydrostatic::{self},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{Material, active, dynamics::DynamicBody},
};
use hemo_solver_0d::circuit::{ClosedLoop, Compartment, Elastance, PressureLaw};
use hemo_solver_1d::{
    CellState, Tube,
    network::{AdvanceBudget, Network, NetworkNode, NetworkOptions, NetworkSegment, SpatialScheme},
};
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};
use serde_json::json;
use std::io::Write;
fn height(x: f64, y: f64) -> f64 {
    0.01 * (x * x + y * y)
}
fn grid(n: usize, z0: f64, dz: f64) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                points.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z0 + dz * z as f64 / n as f64
                        + height(x as f64 / n as f64, y as f64 / n as f64),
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
                    let mut position = [x, y, z];
                    let mut cell = [id(x, y, z); 4];
                    for (i, axis) in order.into_iter().enumerate() {
                        position[axis] += 1;
                        cell[i + 1] = id(position[0], position[1], position[2]);
                    }
                    cells.push(cell);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

fn patch(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, face)| {
            face.vertices().iter().all(|v| {
                let p = mesh.vertices_m()[*v as usize];
                (p.z - 0.001 * height(p.x / 0.001, p.y / 0.001)).abs() < 1e-14
            })
        })
        .map(|(i, _)| i)
        .collect()
}

fn scaled(mesh: &TetrahedralMesh, factor: f64) -> TetrahedralMesh {
    TetrahedralMesh::new(
        mesh.vertices_m()
            .iter()
            .map(|p| Point3::new(p.x * factor, p.y * factor, p.z * factor))
            .collect(),
        mesh.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap()
}

fn circuit(vessel_cells: usize, scheme: SpatialScheme) -> hemo_core::Result<Circulation> {
    let volume = |v| Volume::new::<cubic_meter>(v);
    let pressure = |v| Pressure::new::<pascal>(v);
    let tube = Tube::new(
        Length::new::<meter>(0.002),
        Area::new::<square_meter>(std::f64::consts::PI * 0.0002_f64.powi(2)),
        pressure(0.1),
        pressure(100.),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )?;
    let vessel = NetworkSegment::new(
        1,
        0,
        1,
        tube,
        vec![
            CellState {
                area: tube.reference_area(),
                flow: VolumeRate::new::<cubic_meter_per_second>(0.),
            };
            vessel_cells
        ],
    )?;
    let network = Network::new(
        vec![vessel],
        vec![NetworkNode::External, NetworkNode::External],
        NetworkOptions::default(),
    )?
    .with_spatial_scheme(scheme)?;
    let model = ClosedLoop::new_components(
        vec![
            Compartment {
                unstressed_volume: volume(1e-9),
                pressure_law: PressureLaw::Chamber {
                    elastance: Elastance {
                        minimum_pa_per_m3: 1e8,
                        maximum_pa_per_m3: 3e8,
                        period: Time::new::<second>(0.008),
                        active_fraction: 0.5,
                        phase: 0.,
                    },
                },
            },
            Compartment {
                unstressed_volume: volume(1e-9),
                pressure_law: PressureLaw::Vascular {
                    compliance: Compliance::from_si(1e-8)?,
                    reference_pressure: pressure(0.),
                },
            },
        ],
        vec![],
    )?;
    let resistance = Resistance::from_si(1e10)?;
    Circulation::new_with_external_links(
        network,
        model,
        &[volume(2e-9), volume(2e-9)],
        vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: resistance,
                compartment_to_vessel: resistance,
            },
            PortConnection {
                network_node: 1,
                compartment: 1,
                vessel_to_compartment: resistance,
                compartment_to_vessel: resistance,
            },
        ],
        CirculationOptions {
            maximum_step: Time::new::<second>(0.0001),
            ..Default::default()
        },
        vec![[0, 1]],
    )
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: active_matching_cycle OUTPUT_JSON STEPS".into());
    }
    let steps: usize = args[2].parse()?;
    if !(4..=1024).contains(&steps) {
        return Err("steps must be in 4..=1024".into());
    }
    let vessel_cells = std::env::var("HEART_OBJECTIVE_VESSEL_CELLS")
        .ok()
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or(8);
    if !(8..=128).contains(&vessel_cells) {
        return Err("vessel cells must be in 8..=128".into());
    }
    let grid_n = std::env::var("HEART_ACTIVE_CYCLE_GRID_N")
        .ok()
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or(1);
    if !(1..=2).contains(&grid_n) {
        return Err("active cycle grid n must be in 1..=2".into());
    }
    let dense_fallback_dimension = std::env::var("HEART_ACTIVE_CYCLE_DENSE_FALLBACK_DIMENSION")
        .ok()
        .map(|s| s.parse::<usize>())
        .transpose()?
        .unwrap_or(0);
    if dense_fallback_dimension > 512 {
        return Err("dense fallback dimension must be in 0..=512".into());
    }
    let scheme_name =
        std::env::var("HEART_OBJECTIVE_VESSEL_SCHEME").unwrap_or_else(|_| "maccormack".to_owned());
    let scheme = match scheme_name.as_str() {
        "maccormack" => SpatialScheme::MacCormack,
        "minmod" => SpatialScheme::LimitedFiniteVolume,
        "mc" => SpatialScheme::MonotonizedCentral,
        _ => return Err("vessel scheme must be maccormack, minmod or mc".into()),
    };
    let run_steps = steps;
    let dt = 0.008 / steps as f64;
    let fluid = scaled(&grid(grid_n, 0., 1.), 0.001);
    let solid = scaled(&grid(grid_n, -1., 1.), 0.001);
    let ff = patch(&fluid);
    let sf = patch(&solid);
    let mut mapping = Vec::new();
    for &fi in &ff {
        let f = fluid.boundary_faces()[fi].vertices();
        let matched = sf
            .iter()
            .find_map(|&si| {
                let nodes = solid.boundary_faces()[si].vertices();
                let rows: Option<Vec<[f64; 3]>> = f
                    .iter()
                    .map(|&v| {
                        let p = fluid.vertices_m()[v as usize];
                        nodes
                            .iter()
                            .position(|&n| {
                                let q = solid.vertices_m()[n as usize];
                                (p.x - q.x).abs() < 1e-14
                                    && (p.y - q.y).abs() < 1e-14
                                    && (p.z - q.z).abs() < 1e-14
                            })
                            .map(|j| std::array::from_fn(|k| if k == j { 1. } else { 0. }))
                    })
                    .collect();
                rows.map(|r| FaceMapping {
                    fluid_face: fi,
                    structural_face: si,
                    structural_weights_at_fluid_vertices: [r[0], r[1], r[2]],
                })
            })
            .ok_or("matching interface not found")?;
        mapping.push(matched);
    }
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-12, 0.99, || false)?;
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| (p.z + 0.001 - 0.001 * height(p.x / 0.001, p.y / 0.001)).abs() < 1e-14)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1060.,
        &fixed,
        hemo_mechanics::hyperelastic::static_solve::Options {
            absolute_tolerance_n: 1e-14,
            relative_tolerance: 1e-10,
            ..Default::default()
        },
        || false,
    )?;
    let groups: Vec<Vec<usize>> = [0., 0.001]
        .into_iter()
        .map(|x| {
            fluid
                .boundary_faces()
                .iter()
                .enumerate()
                .filter_map(|(i, f)| {
                    f.vertices()
                        .iter()
                        .all(|&v| (fluid.vertices_m()[v as usize].x - x).abs() < 1e-15)
                        .then_some(i)
                })
                .collect()
        })
        .collect();
    let selected: Vec<_> = groups.iter().flatten().copied().collect();
    let model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            absolute_boundary_flux_tolerance_m3_s: 1e-18,
            sparse: hemo_solver_3d::tetra_stokes::SparseOptions {
                maximum_dense_fallback_dimension: dense_fallback_dimension,
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )?
    .with_traction_faces(&selected, || false)?;
    let zsolid = vec![[0.; 3]; solid.vertices_m().len()];
    let zfluid = vec![[0.; 3]; model.nodes_m().len()];
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let circuit = circuit(vessel_cells, scheme)?;
    let pressure = circuit.pressures()?;
    let face_pressure: Vec<_> = selected
        .iter()
        .map(|f| pressure[usize::from(!groups[0].contains(f))].value)
        .collect();
    let init_options = tetra_p2_hydrostatic::Options {
        maximum_iterations: 30,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-15,
        relative_displacement_tolerance: 0.,
        absolute_force_tolerance_n: 1e-12,
        relative_force_tolerance: 0.,
        ..Default::default()
    };
    let init = tetra_p2_hydrostatic::initialize_hyperelastic(
        &interface,
        &model,
        &body,
        pressure[0].value,
        &zsolid,
        init_options,
        || false,
    )?;
    let initial_model = Model::new(init.fluid_mesh(), 0, model.options(), || false)?
        .with_traction_faces(&selected, || false)?;
    let initial_fluid = init.fluid_state(&initial_model)?;
    let fibers = vec![[0., 0., 1.]; solid.cells().len()];
    let zero_tension = vec![0.; solid.cells().len()];
    let active_initial = body.initial_active_state(
        init.solid().displacement_m(),
        init.solid().velocity_m_s(),
        init.solid().force_n(),
        active::Field {
            reference_fibers: &fibers,
            tension_pa: &zero_tension,
        },
        || false,
    )?;
    let old = ActiveHyperelasticOld {
        interface: &interface,
        fluid: &initial_fluid,
        solid: &active_initial,
        circulation: &circuit,
        face_pressure_pa: &face_pressure,
    };
    let input = Inputs {
        dt_s: dt,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zfluid,
        port_traction_offsets: None,
        old_external_solid_force_n: &zsolid,
        new_external_solid_force_n: &zsolid,
    };
    let displacement_tolerance = std::env::var("HEART_OBJECTIVE_DISPLACEMENT_TOLERANCE")
        .ok()
        .map(|s| s.parse::<f64>())
        .transpose()?
        .unwrap_or(1e-14);
    let options = Options {
        ports: groups
            .iter()
            .enumerate()
            .map(|(i, f)| Port {
                faces: f.clone(),
                compartment: i,
            })
            .collect(),
        coupling: Limits {
            probe_pressure_pa: 0.01,
            pressure_tolerance_pa: 1e-7,
            volume_tolerance_m3: 1e-18,
            ..Default::default()
        },
        fsi: tetra_p2_fsi::Options {
            maximum_iterations: 50,
            relaxation: 0.1,
            relaxation_strategy: tetra_p2_fsi::RelaxationStrategy::Aitken {
                minimum: 0.001,
                maximum: 1.,
            },
            maximum_sparse_work: 100_000_000_000,
            maximum_structural_cell_applications: 3_000_000_000,
            maximum_harmonic_cell_applications: 2_000_000_000,
            maximum_total_jacobian_subintervals: 60_000_000,
            absolute_displacement_tolerance_m: displacement_tolerance,
            absolute_interface_velocity_tolerance_m_s: 1e-9,
            ..Default::default()
        },
        maximum_fsi_evaluations: 64,
        maximum_total_sparse_work: 6_400_000_000_000,
        maximum_total_structural_cell_applications: 192_000_000_000,
        maximum_total_harmonic_cell_applications: 128_000_000_000,
        maximum_total_jacobian_subintervals: 3_840_000_000,
        ..Default::default()
    };
    let tension_values: Vec<Vec<f64>> = (1..=steps)
        .map(|i| {
            let phase = std::f64::consts::PI * i as f64 / steps as f64;
            vec![0.5 * phase.sin().powi(2); solid.cells().len()]
        })
        .collect();
    let schedule: Vec<_> = tension_values
        .iter()
        .map(|t| ActiveRunInput {
            coupling: input,
            next_tension_pa: t,
        })
        .collect();
    let run_budget = RunBudget {
        maximum_steps: steps,
        maximum_fsi_evaluations: steps * 64,
        maximum_network_evaluations: steps * 64,
        maximum_network_steps: steps * 10000,
        maximum_network_attempts: steps * 20000,
        maximum_sparse_work: u64::MAX,
        maximum_structural_cell_applications: u64::MAX,
        maximum_harmonic_cell_applications: u64::MAX,
        maximum_jacobian_subintervals: u64::MAX,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    let xyz = |mesh: &TetrahedralMesh| {
        mesh.vertices_m()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect::<Vec<_>>()
    };
    let partial_path = format!("{}.partial.jsonl", args[1]);
    let mut partial = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(partial_path)?;
    let initial_volumes = (
        circuit.total_volume().value,
        init.fluid_mesh()
            .cell_geometry()
            .iter()
            .map(|c| c.volume_m3())
            .sum::<f64>(),
    );
    let vessel_metadata = json!({"length_m":0.002,"cells":vessel_cells,"spatial_scheme":scheme_name,"reference_area_m2":std::f64::consts::PI*0.0002_f64.powi(2),
            "reference_pressure_pa":0.1,"stiffness_pa":100.,"density_kg_m3":1060.,"viscosity_pa_s":0.004,
            "resistance_pa_s_m3":1e10,"cfl":0.5,"root_pressure_tolerance_pa":1e-6,
            "initial_cells":circuit.network().segments()[0].vessel().cells().map(|c|json!([c.area.value,c.flow.value])).collect::<Vec<_>>()});
    let mut output = json!({"schema":"active-matching-cycle-synthetic-v1","scope":"synthetic prescribed 3D fiber and 0D activation; not a physiological or anatomical heart","peak_active_tension_pa":0.5,"grid_n":grid_n,"maximum_dense_fallback_dimension":dense_fallback_dimension,
        "steps":steps,"period_s":0.008,"network_maximum_step_s":0.0001,"network_effective_circuit_maximum_step_s":circuit.maximum_circuit_step_seconds(),"fsi_displacement_tolerance_m":displacement_tolerance,"initial_circuit_volume_m3":initial_volumes.0,
        "initial_fluid_volume_m3":initial_volumes.1,"initial_compartment_volumes_m3":circuit.volumes_m3(),
        "initial_compartment_pressures_pa":pressure.iter().map(|p|p.value).collect::<Vec<_>>(),
        "fluid_cells":fluid.cells(),"initial_fluid_vertices":xyz(init.fluid_mesh()),
        "initial_boundary_faces":init.fluid_mesh().boundary_faces().iter().map(|f|json!({"vertices":f.vertices(),"normal":f.outward_normal(),"area":f.area_m2()})).collect::<Vec<_>>(),
        "solid_reference":xyz(&solid),
        "solid_cells":solid.cells(),"solid_mass_kg":body.lumped_mass_kg(),
        "solid_fixed_dofs":fixed.iter().map(|d|[d.vertex,d.axis]).collect::<Vec<_>>(),
        "solid_young_pa":1e6,"solid_poisson":0.3,"initial_solid_displacement":init.solid().displacement_m(),
        "initial_solid_velocity":init.solid().velocity_m_s(),"initial_solid_acceleration":init.solid().acceleration_m_s2(),
        "initial_solid_force":init.solid().force_n(),
        "initial_active_force":active_initial.active_force_n(),"initial_tension_pa":active_initial.tension_pa(),
        "reference_fibers":fibers,"solid_density_kg_m3":1060.,
        "initial_kinetic_energy_j":active_initial.kinetic_energy_j(),"initial_passive_strain_energy_j":active_initial.passive_strain_energy_j(),
        "initial_fluid_velocity":initial_fluid.velocity_m_s(),"initial_fluid_pressure":initial_fluid.pressure_pa(),
        "fluid_cell_nodes":(0..fluid.cells().len()).map(|i|model.cell_velocity_nodes(i).unwrap()).collect::<Vec<_>>(),
        "traction_faces":selected,"port_face_groups":groups,
        "face_nodes":selected.iter().map(|&i|(i,model.boundary_face_velocity_nodes(i).unwrap())).collect::<Vec<_>>(),
        "interface_nodes":interface.fluid_vertices(),
        "interface_face_nodes":ff.iter().map(|&i|model.boundary_face_velocity_nodes(i).unwrap()).collect::<Vec<_>>(),
        "rho":1060.,"mu":0.004,
        "compartments":{"unstressed_m3":[1e-9,1e-9],"chamber_min_pa_m3":1e8,"chamber_max_pa_m3":3e8,
            "vascular_compliance_m3_pa":1e-8,"active_fraction":0.5},
        "vessel":vessel_metadata,"observations":[]});
    serde_json::to_writer(&mut partial, &json!({"event":"initial", "data":&output}))?;
    writeln!(partial)?;
    partial.flush()?;
    let outcome = coupled::run_active_hyperelastic_observed(
        old,
        &schedule,
        &options,
        AdvanceBudget {
            maximum_steps: 10000,
            maximum_attempts: 20000,
        },
        run_budget,
        |fsi, circ, record| {
            eprintln!(
                "accepted step t={:.9} fsi_iterations={} pressure_residual_pa={:.3e}",
                record.time_s, record.fsi.iterations, record.maximum_pressure_residual_pa
            );
            let pressures = circ.pressures()?;
            let segment = &circ.network().segments()[0];
            let cells: Vec<_> = segment
                .vessel()
                .cells()
                .map(|c| json!([c.area.value, c.flow.value]))
                .collect();
            let row = json!({"time_s":record.time_s,"dt_s":record.dt_s,"port_pressures_pa":record.port_pressures_pa,
                "port_volumes_m3":record.port_relative_volumes_m3,"source_start_m3_s":record.port_source_start_m3_s,
                "source_end_m3_s":record.port_source_end_m3_s,"pressure_residual_pa":record.maximum_pressure_residual_pa,
                "cumulative_volume_change_m3":record.cumulative_volume_change_m3,"fsi_evaluations":record.fsi_evaluations,
                "network_steps":record.network_steps,"accepted_network_advance":record.network,"fluid_vertices":xyz(fsi.endpoint_mesh()),
                "boundary_faces":fsi.endpoint_mesh().boundary_faces().iter().map(|f|json!({"vertices":f.vertices(),"normal":f.outward_normal(),"area":f.area_m2()})).collect::<Vec<_>>(),
                "fluid_velocity":fsi.velocity_m_s(),
                "fluid_pressure":fsi.pressure_pa(),"stage_velocity":fsi.stage_velocity_m_s(),
                "stage_pressure":fsi.stage_pressure_pa(),"stage_momentum_residual":fsi.stage_momentum_residual_n(),
                "initial_mesh_velocity":fsi.initial_mesh_velocity_m_s(),"endpoint_mesh_velocity":fsi.endpoint_mesh_velocity_m_s(),
                "boundary_exchange":fsi.boundary_exchange(),"solid_displacement":fsi.solid().displacement_m(),
                "solid_velocity":fsi.solid().velocity_m_s(),"solid_acceleration":fsi.solid().acceleration_m_s2(),
                "solid_force":fsi.solid().force_n(),"solid_active_force":fsi.solid().active_force_n(),
                "solid_tension_pa":fsi.solid().tension_pa(),"solid_kinetic_energy_j":fsi.solid().kinetic_energy_j(),
                "solid_passive_strain_energy_j":fsi.solid().passive_strain_energy_j(),
                "compartment_volumes_m3":circ.volumes_m3(),"compartment_pressures_pa":pressures.iter().map(|p|p.value).collect::<Vec<_>>(),
                "vessel_cells":cells,"circulation_volume_m3":circ.total_volume().value,
                "fsi_diagnostics":record.fsi});
            serde_json::to_writer(&mut partial, &json!({"event":"accepted", "data":&row}))
                .map_err(|_| hemo_core::Error::Numerical("cycle trace output"))?;
            writeln!(partial).map_err(|_| hemo_core::Error::Numerical("cycle trace output"))?;
            partial
                .flush()
                .map_err(|_| hemo_core::Error::Numerical("cycle trace output"))?;
            Ok(row)
        },
        || false,
    );
    let (run, observations) = match outcome {
        Ok(value) => value,
        Err(error) => {
            serde_json::to_writer(
                &mut partial,
                &json!({"event":"failed", "error":error.to_string()}),
            )?;
            writeln!(partial)?;
            partial.flush()?;
            return Err(Box::new(error));
        }
    };
    serde_json::to_writer(
        &mut partial,
        &json!({"event":"completed", "steps":observations.len()}),
    )?;
    writeln!(partial)?;
    partial.flush()?;
    output["observations"] = json!(observations);
    let mut result = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[1])?;
    serde_json::to_writer_pretty(&mut result, &output)?;
    result.flush()?;
    eprintln!(
        "active matching cycle completed steps={} time={:.9} fsi_probes={} volume_error_m3={:.4e}",
        run_steps,
        run.fsi().solid().time_s(),
        run.usage().fsi_evaluations,
        run.steps().last().unwrap().cumulative_volume_change_m3
    );
    Ok(())
}
