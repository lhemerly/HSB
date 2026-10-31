//! Bounded matching-interface FSI trials on the converted pipe geometry.
//! It is not a matched upstream solver comparison or physical-unit claim.
use hemo_coupling::{
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_p2_fsi::{self, Inputs, Options, RelaxationStrategy},
};
use hemo_geom::volume::{TetrahedralMesh, VolumeLimits};
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use hemo_mechanics::{
    dynamics::{Acceptance, FixedDof},
    hyperelastic::{Material, dynamics::DynamicBody, static_solve},
};
use hemo_solver_3d::{
    tetra_harmonic,
    tetra_p2::{Mode, Model, Options as FluidOptions, ViscousForm, WeakContinuityLimits},
    tetra_stokes::{NonlinearOptions, SparseOptions},
};
use serde_json::{Value, json};
use std::{
    cell::RefCell,
    collections::{BTreeMap, BTreeSet},
    fs,
    io::Read,
    path::Path,
};

fn read(path: &Path, limit: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut bytes = Vec::new();
    fs::File::open(path)?
        .take(limit as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > limit {
        return Err("input exceeds probe byte limit".into());
    }
    Ok(bytes)
}
fn mesh(path: &Path) -> Result<TetrahedralMesh, Box<dyn std::error::Error>> {
    let source = read_tetrahedral(&read(path, 64_000_000)?, &[], VtuLimits::default(), || {
        false
    })?;
    Ok(source.into_si(1., VolumeLimits::default(), || false)?.mesh)
}
fn key(mut face: [u32; 3]) -> [u32; 3] {
    face.sort_unstable();
    face
}
fn tagged(
    mesh: &TetrahedralMesh,
    tags: &Value,
    name: &str,
) -> Result<Vec<usize>, Box<dyn std::error::Error>> {
    let lookup: BTreeMap<_, _> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .map(|(i, f)| (key(f.vertices()), i))
        .collect();
    let mut seen = BTreeSet::new();
    let mut result = Vec::new();
    for item in tags
        .get(name)
        .and_then(Value::as_array)
        .ok_or("missing face tag")?
    {
        let vertices: [u32; 3] = serde_json::from_value(item.clone())?;
        let face = *lookup
            .get(&key(vertices))
            .ok_or("tag is not a boundary face")?;
        if !seen.insert(face) {
            return Err("duplicate tagged face".into());
        }
        result.push(face);
    }
    if result.is_empty() {
        return Err("empty face tag".into());
    }
    Ok(result)
}
fn coord(mesh: &TetrahedralMesh, vertex: u32) -> [u64; 3] {
    let p = mesh.vertices_m()[vertex as usize];
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}
fn face_coords(mesh: &TetrahedralMesh, face: usize) -> [[u64; 3]; 3] {
    let mut result = mesh.boundary_faces()[face]
        .vertices()
        .map(|v| coord(mesh, v));
    result.sort_unstable();
    result
}
fn write_json_new(path: &Path, value: &Value) -> Result<(), Box<dyn std::error::Error>> {
    let output = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)?;
    serde_json::to_writer(output, value)?;
    Ok(())
}

// Diagnostic only: compare a committed fixed-point guess update to the
// preceding residual. This cannot by itself prove that an update was clipped.
fn previous_update_ratio(
    previous: &[[f64; 3]],
    current: &[[f64; 3]],
    residual: f64,
) -> Option<f64> {
    if previous.len() != current.len() || !residual.is_finite() || residual <= 0.0 {
        return None;
    }
    let mut maximum = 0.0_f64;
    for (a, b) in previous.iter().zip(current) {
        for k in 0..3 {
            let difference = (b[k] - a[k]).abs();
            if !difference.is_finite() {
                return None;
            }
            maximum = maximum.max(difference);
        }
    }
    let ratio = maximum / residual;
    ratio.is_finite().then_some(ratio)
}

fn final_guess_for_step(
    saved: &Option<(usize, usize, Vec<[f64; 3]>)>,
    step: usize,
    iteration: usize,
) -> Result<&[[f64; 3]], &'static str> {
    let (observed_step, observed_iteration, guess) =
        saved.as_ref().ok_or("missing final coupling guess")?;
    if *observed_step != step || *observed_iteration != iteration {
        return Err("final coupling guess does not match accepted step");
    }
    Ok(guess)
}

// Admit each possible fluid solve per coupling iteration, plus one initial
// harmonic extension. The caller supplies the bounded nonlinear solve count.
fn work_reservations(iterations: u64, fluid_solves: u64) -> (u64, u64, u64, u64) {
    (
        100_000_000_000 * iterations * fluid_solves,
        200_000_000 * iterations,
        100_000_000 * (iterations + 1),
        1_000_000 * iterations,
    )
}

#[cfg(test)]
mod observation_tests {
    use super::{final_guess_for_step, previous_update_ratio, work_reservations, write_json_new};
    #[test]
    fn final_guess_is_bound_to_step_and_iteration() {
        let saved = Some((2, 44, vec![[1., 2., 3.]]));
        assert_eq!(
            final_guess_for_step(&saved, 2, 44).unwrap(),
            &[[1., 2., 3.]]
        );
        assert!(final_guess_for_step(&saved, 1, 44).is_err());
        assert!(final_guess_for_step(&saved, 2, 43).is_err());
        assert!(final_guess_for_step(&None, 2, 44).is_err());
    }
    #[test]
    fn sequence_outputs_do_not_overwrite() {
        let unique = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let directory = std::env::temp_dir().join(format!(
            "heart-sequence-output-{}-{unique}",
            std::process::id()
        ));
        std::fs::create_dir(&directory).unwrap();
        let path = directory.join("step-001.json");
        write_json_new(&path, &serde_json::json!({"step_index":1})).unwrap();
        assert!(write_json_new(&path, &serde_json::json!({"step_index":2})).is_err());
        let read: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
        assert_eq!(read["step_index"], 1);
        std::fs::remove_dir_all(directory).unwrap();
    }
    #[test]
    fn extended_work_reservation_covers_each_iteration() {
        assert_eq!(
            work_reservations(80, 1),
            (8_000_000_000_000, 16_000_000_000, 8_100_000_000, 80_000_000)
        );
        assert_eq!(
            work_reservations(30, 1),
            (3_000_000_000_000, 6_000_000_000, 3_100_000_000, 30_000_000)
        );
        assert_eq!(work_reservations(80, 10).0, 80_000_000_000_000);
    }
    #[test]
    fn previous_update_ratio_reports_actual_relative_step() {
        let previous = [[1.0, 2.0, 3.0]];
        let current = [[1.25, 2.0, 2.5]];
        assert_eq!(previous_update_ratio(&previous, &current, 1.0), Some(0.5));
        assert_eq!(previous_update_ratio(&previous, &current, 0.0), None);
        assert_eq!(previous_update_ratio(&previous, &[], 1.0), None);
        assert_eq!(
            previous_update_ratio(&previous, &[[f64::NAN, 0.0, 0.0]], 1.0),
            None
        );
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 6
        || (args[4] != "preflight"
            && args[4] != "step"
            && args[4] != "aitken"
            && args[4] != "multisecant"
            && args[4] != "multisecant_warm"
            && args[4] != "multisecant_warm_fast"
            && args[4] != "multisecant_filtered"
            && args[4] != "multisecant_warm_cap2"
            && args[4] != "multisecant_warm_50"
            && args[4] != "multisecant_warm_tight"
            && args[4] != "multisecant_warm_80"
            && args[4] != "multisecant_warm_80_sequence"
            && args[4] != "preflight_strict"
            && args[4] != "multisecant_strict_80_sequence"
            && args[4] != "preflight_continuity"
            && args[4] != "multisecant_continuity_80_sequence"
            && args[4] != "preflight_filtered_continuity"
            && args[4] != "preflight_reused_filtered_continuity"
            && args[4] != "filtered_continuity_80_sequence"
            && args[4] != "reused_filtered_continuity_80_sequence"
            && args[4] != "preflight_nonlinear"
            && args[4] != "multisecant_nonlinear_80_sequence"
            && args[4] != "preflight_backflow"
            && args[4] != "multisecant_backflow_80_sequence"
            && args[4] != "preflight_backflow_continuity"
            && args[4] != "multisecant_backflow_continuity_80_sequence")
    {
        return Err("usage: svmultiphysics_pipe_fsi_probe FLUID.vtu FLUID_TAGS.json SOLID.vtu SOLID_TAGS.json preflight|step|aitken|multisecant|multisecant_warm|multisecant_warm_fast|multisecant_filtered|multisecant_warm_cap2|multisecant_warm_50|multisecant_warm_tight|multisecant_warm_80|multisecant_warm_80_sequence|preflight_strict|multisecant_strict_80_sequence|preflight_continuity|multisecant_continuity_80_sequence|preflight_filtered_continuity|preflight_reused_filtered_continuity|filtered_continuity_80_sequence|reused_filtered_continuity_80_sequence|preflight_nonlinear|multisecant_nonlinear_80_sequence|preflight_backflow|multisecant_backflow_80_sequence|preflight_backflow_continuity|multisecant_backflow_continuity_80_sequence NEW_OUTPUT".into());
    }
    let fluid = mesh(Path::new(&args[0]))?;
    let solid = mesh(Path::new(&args[2]))?;
    let ft: Value = serde_json::from_slice(&read(Path::new(&args[1]), 16_000_000)?)?;
    let st: Value = serde_json::from_slice(&read(Path::new(&args[3]), 16_000_000)?)?;
    let fluid_faces = tagged(&fluid, &ft, "interface")?;
    let solid_faces = tagged(&solid, &st, "interface")?;
    if fluid_faces.len() != solid_faces.len() {
        return Err("interface face count mismatch".into());
    }
    let mut by_geometry = BTreeMap::new();
    for face in solid_faces {
        if by_geometry
            .insert(face_coords(&solid, face), face)
            .is_some()
        {
            return Err("duplicate interface geometry".into());
        }
    }
    let mut mappings = Vec::with_capacity(fluid_faces.len());
    for fluid_face in fluid_faces {
        let solid_face = by_geometry
            .remove(&face_coords(&fluid, fluid_face))
            .ok_or("unmatched interface face")?;
        let solid_vertices = solid.boundary_faces()[solid_face].vertices();
        let mut weights = [[0.; 3]; 3];
        for (i, v) in fluid.boundary_faces()[fluid_face]
            .vertices()
            .into_iter()
            .enumerate()
        {
            let j = solid_vertices
                .iter()
                .position(|&s| coord(&solid, s) == coord(&fluid, v))
                .ok_or("unmatched interface vertex")?;
            weights[i][j] = 1.;
        }
        mappings.push(FaceMapping {
            fluid_face,
            structural_face: solid_face,
            structural_weights_at_fluid_vertices: weights,
        });
    }
    if !by_geometry.is_empty() {
        return Err("unmatched solid faces".into());
    }
    let interface = SurfaceMotion::new(&fluid, &solid, &mappings, 1e-8, 0.999_999, || false)?;
    let mut fixed_vertices = BTreeSet::new();
    for tag in ["start", "end"] {
        for face in tagged(&solid, &st, tag)? {
            fixed_vertices.extend(solid.boundary_faces()[face].vertices().map(|v| v as usize));
        }
    }
    let fixed: Vec<_> = fixed_vertices
        .into_iter()
        .map(|vertex| FixedDof { vertex, axis: 2 })
        .collect();
    let body = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 1e7,
            poisson_ratio: 0.3,
        },
        1.,
        &fixed,
        static_solve::Options {
            relative_tolerance: 1e-10,
            absolute_tolerance_n: 1e-6,
            linear_relative_tolerance: 1e-7,
            maximum_newton_iterations: 20,
            maximum_linear_iterations: 1_000,
            maximum_backtracks: 20,
            maximum_cell_applications: 200_000_000,
            ..Default::default()
        },
        || false,
    )?;
    let zero_solid = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body.initial_state(&zero_solid, &zero_solid, &zero_solid, || false)?;
    let mut ports = tagged(&fluid, &ft, "start")?;
    let inlet_count = ports.len();
    ports.extend(tagged(&fluid, &ft, "end")?);
    let backflow_continuity = args[4] == "preflight_backflow_continuity"
        || args[4] == "multisecant_backflow_continuity_80_sequence";
    let backflow = args[4] == "preflight_backflow"
        || args[4] == "multisecant_backflow_80_sequence"
        || backflow_continuity;
    let pressures: Vec<_> = (0..ports.len())
        .map(|i| if i < inlet_count { 50_000. } else { 0. })
        .collect();
    let filtered_continuity = args[4] == "preflight_filtered_continuity"
        || args[4] == "preflight_reused_filtered_continuity"
        || args[4] == "filtered_continuity_80_sequence"
        || args[4] == "reused_filtered_continuity_80_sequence";
    let reuse_filtered = args[4] == "preflight_reused_filtered_continuity"
        || args[4] == "reused_filtered_continuity_80_sequence";
    let continuity = args[4] == "preflight_continuity"
        || args[4] == "multisecant_continuity_80_sequence"
        || filtered_continuity
        || backflow_continuity;
    let tight = args[4] == "multisecant_warm_tight" || continuity;
    let model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.04,
            viscous_form: ViscousForm::SymmetricGradient,
            maximum_velocity_nodes: 65_536,
            maximum_relative_algebraic_residual: 1e-8,
            absolute_boundary_flux_tolerance_m3_s: 1e-7,
            relative_boundary_flux_tolerance: 1e-6,
            weak_continuity: continuity.then_some(WeakContinuityLimits {
                absolute_m3_s: 1e-10,
                relative: 1e-7,
            }),
            sparse: SparseOptions {
                maximum_nonzeros: 18_000_000,
                maximum_work: 100_000_000_000,
                relative_residual_tolerance: if tight { 1e-11 } else { 1e-9 },
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )?
    .with_traction_faces(&ports, || false)?;
    let model = if backflow {
        model.with_backflow_stabilization(&ports[..inlet_count], 0.2, || false)?
    } else {
        model
    };
    let zero_fluid = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model.initialize_with_momentum_residual(
        &zero_fluid,
        &vec![0.; fluid.vertices_m().len()],
        &zero_fluid,
        0.,
    )?;
    let aitken = args[4] == "aitken";
    let nonlinear_sequence = args[4] == "multisecant_nonlinear_80_sequence"
        || args[4] == "multisecant_backflow_80_sequence"
        || args[4] == "multisecant_backflow_continuity_80_sequence";
    let nonlinear = nonlinear_sequence
        || args[4] == "preflight_nonlinear"
        || args[4] == "preflight_backflow"
        || args[4] == "preflight_backflow_continuity";
    let strict =
        args[4] == "preflight_strict" || args[4] == "multisecant_strict_80_sequence" || continuity;
    let sequence = args[4] == "multisecant_warm_80_sequence"
        || args[4] == "multisecant_strict_80_sequence"
        || args[4] == "multisecant_continuity_80_sequence"
        || args[4] == "filtered_continuity_80_sequence"
        || args[4] == "reused_filtered_continuity_80_sequence"
        || nonlinear_sequence;
    let extended = args[4] == "multisecant_warm_80" || sequence || nonlinear || strict;
    let long = args[4] == "multisecant_warm_50" || extended;
    let filtered = args[4] == "multisecant_filtered" || filtered_continuity;
    let cap2 = args[4] == "multisecant_warm_cap2";
    let fast = args[4] == "multisecant_warm_fast" || filtered || cap2 || long || tight;
    let warm = !nonlinear && (args[4] == "multisecant_warm" || fast);
    let multisecant = args[4] == "multisecant" || warm || nonlinear;
    let options = Options {
        maximum_iterations: 20,
        relaxation: 0.5,
        absolute_displacement_tolerance_m: 1e-9,
        relative_displacement_tolerance: if strict { 0. } else { 1e-6 },
        absolute_interface_velocity_tolerance_m_s: 1e-4,
        absolute_pressure_iteration_tolerance_pa: Some(5.),
        absolute_energy_balance_tolerance_j: 1e-8,
        relative_energy_balance_tolerance: 1e-3,
        maximum_sparse_work: 2_000_000_000_000,
        maximum_structural_cell_applications: 4_000_000_000,
        maximum_harmonic_cell_applications: 2_100_000_000,
        harmonic: tetra_harmonic::Options {
            maximum_cell_applications: 100_000_000,
            ..Default::default()
        },
        structural_acceptance: Acceptance {
            relative_energy_residual: 1e-3,
            absolute_energy_residual_j: 1e-8,
        },
        ..Default::default()
    };
    let options = if aitken || multisecant {
        let iterations = if extended {
            80
        } else if long {
            50
        } else {
            30
        };
        let (sparse_work, structural_work, harmonic_work, jacobian_work) =
            work_reservations(iterations as u64, if nonlinear { 10 } else { 1 });
        Options {
            maximum_iterations: iterations,
            relaxation: 0.02,
            relaxation_strategy: if aitken {
                RelaxationStrategy::Aitken {
                    minimum: 0.005,
                    maximum: 0.05,
                }
            } else if filtered {
                RelaxationStrategy::FilteredMultisecant {
                    depth: 6,
                    filter: 1e-3,
                    step_limit: 0.5,
                }
            } else {
                RelaxationStrategy::Multisecant {
                    depth: 6,
                    regularization: 1e-10,
                    step_limit: if cap2 {
                        2.0
                    } else if fast {
                        0.5
                    } else {
                        0.1
                    },
                }
            },
            maximum_sparse_work: sparse_work,
            maximum_structural_cell_applications: structural_work,
            maximum_harmonic_cell_applications: harmonic_work,
            maximum_total_jacobian_subintervals: jacobian_work,
            ..options
        }
    } else {
        options
    };
    let mut result = json!({"schema":"heart-svmultiphysics-pipe-fsi-probe-v1", "completed":false,
        "fluid_vertices":fluid.vertices_m().len(), "fluid_cells":fluid.cells().len(),
        "fluid_nodes":model.nodes_m().len(), "solid_vertices":solid.vertices_m().len(),
        "solid_cells_count":solid.cells().len(), "interface_faces_count":mappings.len(),
        "fixed_dof_count":fixed.len(), "source_scale":1., "physical_units_verified":false,
        "external_solver_comparison":false, "coupling_method":if reuse_filtered { "reused_filtered_continuity_80" } else if filtered_continuity { "filtered_continuity_80" } else if backflow_continuity { "multisecant_backflow_continuity_80" } else if continuity { "multisecant_continuity_80" } else if strict { "multisecant_strict_80" } else if backflow { "multisecant_backflow_80" } else if nonlinear { "multisecant_nonlinear_80" } else if aitken { "aitken" } else if filtered { "filtered_multisecant" } else if extended { "multisecant_80" } else if long { "multisecant_50" } else if multisecant { "multisecant" } else { "fixed" },
        "maximum_iterations":options.maximum_iterations, "warm_start":warm,
        "filtered_history_reused":reuse_filtered,
        "fluid_sparse_relative_tolerance":if tight { 1e-11 } else { 1e-9 },
        "multisecant_step_limit":if multisecant { Some(if cap2 { 2.0 } else if fast { 0.5 } else { 0.1 }) } else { None }});
    if filtered_continuity {
        result["filtered_history_depth"] = json!(6);
        result["filtered_history_tolerance"] = json!(1e-3);
    }
    if strict {
        result["absolute_displacement_tolerance_m"] =
            json!(options.absolute_displacement_tolerance_m);
        result["relative_displacement_tolerance"] = json!(options.relative_displacement_tolerance);
    }
    if continuity {
        let limits = model
            .options()
            .weak_continuity
            .ok_or("missing continuity limits")?;
        result["weak_continuity_absolute"] = json!(limits.absolute_m3_s);
        result["weak_continuity_relative"] = json!(limits.relative);
    }
    if nonlinear {
        result["fluid_mode"] = json!("nonlinear");
        result["nonlinear_maximum_solves"] = json!(10);
        result["nonlinear_absolute_defect"] = json!(1e-15);
        result["nonlinear_relative_defect"] = json!(1e-6);
        result["maximum_sparse_work"] = json!(options.maximum_sparse_work);
        result["maximum_structural_cell_applications"] =
            json!(options.maximum_structural_cell_applications);
        result["maximum_harmonic_cell_applications"] =
            json!(options.maximum_harmonic_cell_applications);
        result["maximum_total_jacobian_subintervals"] =
            json!(options.maximum_total_jacobian_subintervals);
    }
    if backflow {
        result["backflow_coefficient"] = json!(model.backflow_coefficient());
        result["backflow_boundary_tag"] = json!("start");
        result["backflow_face_count"] = json!(model.backflow_faces().len());
        result["backflow_faces"] = json!(model.backflow_faces());
    }
    if sequence {
        let output_dir = Path::new(&args[5]);
        fs::create_dir(output_dir)?;
        let other = vec![[0.; 3]; fluid.vertices_m().len()];
        let inputs = Inputs {
            fluid_mode: if nonlinear_sequence {
                Mode::Nonlinear(NonlinearOptions {
                    maximum_solves: 10,
                    absolute_defect_n: 1e-15,
                    relative_defect: 1e-6,
                    ..Default::default()
                })
            } else {
                Mode::Stokes
            },
            other_fluid_increment_m: &other,
            fluid_body_force_n_m3: &zero_fluid,
            port_pressure_pa: &pressures,
            old_port_pressure_pa: None,
            port_traction_offsets: None,
            old_external_solid_force_n: &zero_solid,
            new_external_solid_force_n: &zero_solid,
        };
        let interface_faces: Vec<_> = mappings.iter().map(|m| json!({
            "fluid_nodes": model.boundary_face_velocity_nodes(m.fluid_face).expect("admitted face"),
            "solid_vertices": solid.boundary_faces()[m.structural_face].vertices(),
            "weights": m.structural_weights_at_fluid_vertices,
        })).collect();
        let solid_points: Vec<_> = solid.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
        let fluid_reference_points: Vec<_> =
            fluid.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
        let fixed_dofs: Vec<_> = fixed.iter().map(|d| [d.vertex, d.axis]).collect();
        let mut previous_guess: Option<(usize, Vec<[f64; 3]>, f64)> = None;
        let final_guess = RefCell::new(None::<(usize, usize, Vec<[f64; 3]>)>);
        let mut output_error: Option<Box<dyn std::error::Error>> = None;
        eprintln!("preflight passed; beginning five-step coupled sequence");
        macro_rules! run_sequence {
            ($sequence:path) => {
                $sequence(
                    &interface,
                    &old_fluid,
                    &old_solid,
                    1e-4,
                    inputs,
                    options,
                    5,
                    |index, observation| {
                        if strict && observation.check == tetra_p2_fsi::IterationCheck::KinematicsPassed {
                            *final_guess.borrow_mut() = Some((index, observation.iteration, observation.guess_displacement_m.to_vec()));
                        }
                        let previous_ratio = previous_guess.as_ref().and_then(|(step, guess, residual)| {
                            (*step == index)
                                .then(|| {
                                    previous_update_ratio(
                                        guess,
                                        observation.guess_displacement_m,
                                        *residual,
                                    )
                                })
                                .flatten()
                        });
                        previous_guess = Some((
                            index,
                            observation.guess_displacement_m.to_vec(),
                            observation.displacement_residual_m,
                        ));
                        eprintln!(
                            "step={} iteration={} check={:?} displacement={:.9e} tolerance={:.9e} wall={:?} pressure_change={:?} fluid_sparse_iterations={} previous_step_over_residual={:?}",
                            index,
                            observation.iteration,
                            observation.check,
                            observation.displacement_residual_m,
                            observation.displacement_tolerance_m,
                            observation.wall_velocity_mismatch_m_s,
                            observation.pressure_iteration_change_pa,
                            observation.fluid_sparse_iterations,
                            previous_ratio
                        );
                        Ok(())
                    },
                    |index, solid_trial| {
                        let scale = (solid_trial.initial_kinetic_energy_j
                            + solid_trial.initial_strain_energy_j)
                            .abs()
                            .max(
                                (solid_trial.final_kinetic_energy_j + solid_trial.final_strain_energy_j)
                                    .abs(),
                            )
                            .max(solid_trial.external_work_j.abs());
                        eprintln!(
                            "step={} solid_trial={} energy_residual={:.12e} energy_limit={:.12e} free_residual={:.12e}",
                            index,
                            solid_trial.iteration,
                            solid_trial.energy_residual_j,
                            1e-8_f64.max(1e-3 * scale),
                            solid_trial.free_residual_norm_n
                        );
                        Ok(())
                    },
                    |index, previous_fluid, previous_solid, step, endpoint_fluid| {
                        let write_result = (|| -> Result<(), Box<dyn std::error::Error>> {
                            let old_momentum = previous_fluid
                                .momentum_residual_n()
                                .ok_or("missing prior fluid momentum residual")?;
                            let endpoint_momentum = endpoint_fluid
                                .momentum_residual_n()
                                .ok_or("missing endpoint fluid momentum residual")?;
                            let old_points: Vec<_> = previous_fluid
                                .model()
                                .mesh()
                                .vertices_m()
                                .iter()
                                .map(|p| [p.x, p.y, p.z])
                                .collect();
                            let endpoint_points: Vec<_> = endpoint_fluid
                                .model()
                                .mesh()
                                .vertices_m()
                                .iter()
                                .map(|p| [p.x, p.y, p.z])
                                .collect();
                            let d = step.diagnostics();
                            let mut record = result.clone();
                            if strict {
                                let saved = final_guess.borrow();
                                let guess = final_guess_for_step(&saved, index, d.iterations)?;
                                record["final_coupling_guess"] = json!(guess);
                            }
                            record["completed"] = json!(true);
                            record["step_index"] = json!(index);
                            record["dt"] = json!(1e-4);
                            record["density"] = json!(1.);
                            record["young_modulus"] = json!(1e7);
                            record["poisson_ratio"] = json!(0.3);
                            record["solid_points"] = json!(solid_points);
                            record["solid_cells"] = json!(solid.cells());
                            record["fixed_dofs"] = json!(fixed_dofs);
                            record["lumped_mass"] = json!(body.lumped_mass_kg());
                            record["interface_faces"] = json!(interface_faces);
                            record["fluid_reference_points"] = json!(fluid_reference_points);
                            record["old_fluid_time"] = json!(previous_fluid.time_s());
                            record["old_fluid_velocity"] = json!(previous_fluid.velocity_m_s());
                            record["old_fluid_pressure"] = json!(previous_fluid.pressure_pa());
                            record["old_fluid_momentum_residual"] = json!(old_momentum);
                            record["old_fluid_points"] = json!(old_points);
                            record["endpoint_fluid_time"] = json!(endpoint_fluid.time_s());
                            record["endpoint_fluid_momentum_residual"] = json!(endpoint_momentum);
                            record["endpoint_fluid_points"] = json!(endpoint_points);
                            record["initial_mesh_velocity"] = json!(step.initial_mesh_velocity_m_s());
                            record["endpoint_mesh_velocity"] = json!(step.endpoint_mesh_velocity_m_s());
                            record["fluid_velocity"] = json!(step.velocity_m_s());
                            record["fluid_pressure"] = json!(step.pressure_pa());
                            record["stage_reaction"] = json!(step.stage_momentum_residual_n());
                            record["old_solid_displacement"] = json!(previous_solid.displacement_m());
                            record["old_solid_velocity"] = json!(previous_solid.velocity_m_s());
                            record["old_solid_acceleration"] = json!(previous_solid.acceleration_m_s2());
                            record["old_solid_force"] = json!(previous_solid.force_n());
                            record["solid_displacement"] = json!(step.solid().displacement_m());
                            record["solid_velocity"] = json!(step.solid().velocity_m_s());
                            record["solid_acceleration"] = json!(step.solid().acceleration_m_s2());
                            record["solid_force"] = json!(step.solid().force_n());
                            record["solid_time"] = json!(step.solid().time_s());
                            record["diagnostics"] = json!({"iterations":d.iterations, "displacement_residual":d.displacement_residual_m,
                                "pressure_iteration_change":d.pressure_iteration_change_pa,"wall_velocity_mismatch":d.endpoint_wall_velocity_mismatch_m_s,
                                "solid_energy_residual":d.solid_energy_residual_j,"interface_power_residual":d.interface_power_residual_w,
                                "energy_balance_residual":d.energy.balance_residual_j,"energy_balance_scale":d.energy.balance_scale_j,
                                "minimum_mesh_jacobian_ratio":d.minimum_mesh_jacobian_ratio,
                                "fluid_algebraic_residual":d.fluid.relative_algebraic_residual,"fluid_sparse_iterations":d.fluid.sparse_iterations});
                            if nonlinear_sequence {
                                record["diagnostics"]["nonlinear_solves"] = json!(d.fluid.solves);
                                record["diagnostics"]["nonlinear_defect"] = json!(d.fluid.nonlinear_defect_n);
                                record["diagnostics"]["nonlinear_scale"] = json!(d.fluid.nonlinear_scale_n);
                            }
                            write_json_new(&output_dir.join(format!("step-{index:03}.json")), &record)?;
                            eprintln!("sequence_step={} accepted", index);
                            Ok(())
                        })();
                        if let Err(error) = write_result {
                            output_error = Some(error);
                            return Err(hemo_core::Error::Numerical("FSI sequence output"));
                        }
                        Ok(())
                    },
                    || false,
                )
            };
        }
        let sequence_result = if nonlinear_sequence {
            run_sequence!(tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected)
        } else if reuse_filtered {
            run_sequence!(tetra_p2_fsi::trial_hyperelastic_sequence_reused_filtered_full_inspected)
        } else {
            run_sequence!(tetra_p2_fsi::trial_hyperelastic_sequence_full_inspected)
        };
        if let Some(error) = output_error {
            return Err(error);
        }
        sequence_result?;
        let mut manifest = json!({"schema":"heart-svmultiphysics-pipe-fsi-sequence-v1", "completed":true,
            "steps":(1..=5).map(|i| format!("step-{i:03}.json")).collect::<Vec<_>>(),
            "physical_units_verified":false, "external_solver_comparison":false});
        if nonlinear_sequence {
            manifest["fluid_mode"] = json!("nonlinear");
        }
        if backflow {
            manifest["backflow_coefficient"] = json!(0.2);
            manifest["backflow_boundary_tag"] = json!("start");
        }
        if strict {
            manifest["absolute_displacement_tolerance_m"] =
                json!(options.absolute_displacement_tolerance_m);
            manifest["relative_displacement_tolerance"] =
                json!(options.relative_displacement_tolerance);
        }
        if continuity {
            let limits = model
                .options()
                .weak_continuity
                .ok_or("missing continuity limits")?;
            manifest["weak_continuity_absolute"] = json!(limits.absolute_m3_s);
            manifest["weak_continuity_relative"] = json!(limits.relative);
        }
        write_json_new(&output_dir.join("manifest.json"), &manifest)?;
        return Ok(());
    }
    if args[4] != "preflight_continuity"
        && args[4] != "preflight_filtered_continuity"
        && args[4] != "preflight_reused_filtered_continuity"
        && args[4] != "preflight_strict"
        && args[4] != "preflight_nonlinear"
        && args[4] != "preflight_backflow"
        && args[4] != "preflight_backflow_continuity"
        && (args[4] == "step" || aitken || multisecant)
    {
        eprintln!("preflight passed; beginning coupled step");
        let other = vec![[0.; 3]; fluid.vertices_m().len()];
        let inputs = || Inputs {
            fluid_mode: Mode::Stokes,
            other_fluid_increment_m: &other,
            fluid_body_force_n_m3: &zero_fluid,
            port_pressure_pa: &pressures,
            old_port_pressure_pa: None,
            port_traction_offsets: None,
            old_external_solid_force_n: &zero_solid,
            new_external_solid_force_n: &zero_solid,
        };
        let mut previous_guess: Option<(Vec<[f64; 3]>, f64)> = None;
        let mut observe = |o: tetra_p2_fsi::IterationObservation<'_>| -> hemo_core::Result<()> {
            let previous_step_ratio = previous_guess.as_ref().and_then(|(guess, residual)| {
                previous_update_ratio(guess, o.guess_displacement_m, *residual)
            });
            previous_guess = Some((o.guess_displacement_m.to_vec(), o.displacement_residual_m));
            eprintln!(
                "iteration={} check={:?} displacement={:.9e} tolerance={:.9e} wall={:?} pressure_change={:?} relaxation={:.9e} fluid_sparse_iterations={} previous_step_over_residual={:?}",
                o.iteration,
                o.check,
                o.displacement_residual_m,
                o.displacement_tolerance_m,
                o.wall_velocity_mismatch_m_s,
                o.pressure_iteration_change_pa,
                o.relaxation_factor,
                o.fluid_sparse_iterations,
                previous_step_ratio
            );
            Ok(())
        };
        let mut observe_solid = |s: tetra_p2_fsi::SolidTrialObservation| -> hemo_core::Result<()> {
            let scale = (s.initial_kinetic_energy_j + s.initial_strain_energy_j)
                .abs()
                .max((s.final_kinetic_energy_j + s.final_strain_energy_j).abs())
                .max(s.external_work_j.abs());
            let limit = 1e-8_f64.max(1e-3 * scale);
            eprintln!(
                "solid_trial={} energy_residual={:.12e} energy_limit={:.12e} kinetic={:.12e} strain={:.12e} work={:.12e} free_residual={:.12e}",
                s.iteration,
                s.energy_residual_j,
                limit,
                s.final_kinetic_energy_j,
                s.final_strain_energy_j,
                s.external_work_j,
                s.free_residual_norm_n
            );
            Ok(())
        };
        let step = if extended {
            tetra_p2_fsi::trial_hyperelastic_step_warm_extended_inspected(
                &interface,
                &old_fluid,
                &old_solid,
                1e-4,
                inputs(),
                options,
                &mut observe,
                &mut observe_solid,
                || false,
            )?
        } else if warm {
            tetra_p2_fsi::trial_hyperelastic_step_warm_inspected(
                &interface,
                &old_fluid,
                &old_solid,
                1e-4,
                inputs(),
                options,
                &mut observe,
                &mut observe_solid,
                || false,
            )?
        } else {
            tetra_p2_fsi::trial_hyperelastic_step_inspected(
                &interface,
                &old_fluid,
                &old_solid,
                1e-4,
                inputs(),
                options,
                &mut observe,
                &mut observe_solid,
                || false,
            )?
        };
        let d = step.diagnostics();
        let interface_faces: Vec<_> = mappings
            .iter()
            .map(|m| {
                json!({
            "fluid_nodes":model.boundary_face_velocity_nodes(m.fluid_face).expect("admitted face"),
            "solid_vertices":solid.boundary_faces()[m.structural_face].vertices(),
            "weights":m.structural_weights_at_fluid_vertices})
            })
            .collect();
        result["completed"] = json!(true);
        result["dt"] = json!(1e-4);
        result["density"] = json!(1.);
        result["young_modulus"] = json!(1e7);
        result["poisson_ratio"] = json!(0.3);
        result["solid_points"] = json!(
            solid
                .vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        );
        result["solid_cells"] = json!(solid.cells());
        result["fixed_dofs"] = json!(fixed.iter().map(|d| [d.vertex, d.axis]).collect::<Vec<_>>());
        result["lumped_mass"] = json!(body.lumped_mass_kg());
        result["interface_faces"] = json!(interface_faces);
        result["fluid_velocity"] = json!(step.velocity_m_s());
        result["fluid_pressure"] = json!(step.pressure_pa());
        result["stage_reaction"] = json!(step.stage_momentum_residual_n());
        result["solid_displacement"] = json!(step.solid().displacement_m());
        result["solid_velocity"] = json!(step.solid().velocity_m_s());
        result["solid_acceleration"] = json!(step.solid().acceleration_m_s2());
        result["solid_force"] = json!(step.solid().force_n());
        result["solid_time"] = json!(step.solid().time_s());
        result["diagnostics"] = json!({"iterations":d.iterations, "displacement_residual":d.displacement_residual_m,
            "pressure_iteration_change":d.pressure_iteration_change_pa,"wall_velocity_mismatch":d.endpoint_wall_velocity_mismatch_m_s,
            "solid_energy_residual":d.solid_energy_residual_j,"interface_power_residual":d.interface_power_residual_w,
            "energy_balance_residual":d.energy.balance_residual_j,"energy_balance_scale":d.energy.balance_scale_j,
            "minimum_mesh_jacobian_ratio":d.minimum_mesh_jacobian_ratio,
            "fluid_algebraic_residual":d.fluid.relative_algebraic_residual,"fluid_sparse_iterations":d.fluid.sparse_iterations});
    }
    let out = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[5]))?;
    serde_json::to_writer(out, &result)?;
    Ok(())
}
