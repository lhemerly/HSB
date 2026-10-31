//! Bounded fixed-wall fluid probe on the converted upstream pipe geometry.
//! This is not the upstream coupled FSI problem or a cross-solver validation.
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use hemo_solver_3d::{
    tetra_p2::{Inputs, Mode, Model, Options, ViscousForm, WeakContinuityLimits},
    tetra_stokes::SparseOptions,
};
use serde_json::{Value, json};
use std::{collections::BTreeMap, fs, io::Read, path::Path};

fn read(path: &Path, limit: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut out = Vec::new();
    fs::File::open(path)?
        .take(limit as u64 + 1)
        .read_to_end(&mut out)?;
    if out.len() > limit {
        return Err("input exceeds probe byte limit".into());
    }
    Ok(out)
}

fn key(mut face: [u32; 3]) -> [u32; 3] {
    face.sort_unstable();
    face
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 4
        || (args[2] != "admit"
            && args[2] != "step"
            && args[2] != "admit_continuity"
            && args[2] != "step_tight"
            && args[2] != "step_continuity")
    {
        return Err(
            "usage: svmultiphysics_pipe_fluid_probe FLUID.vtu TAGS.json admit|step|admit_continuity|step_tight|step_continuity NEW_REPORT.json"
                .into(),
        );
    }
    let source = read_tetrahedral(
        &read(Path::new(&args[0]), 64_000_000)?,
        &[],
        VtuLimits::default(),
        || false,
    )?;
    // A consistent numerical unit mapping, not evidence of source physical units.
    let mesh = source.into_si(1., VolumeLimits::default(), || false)?.mesh;
    let tags: Value = serde_json::from_slice(&read(Path::new(&args[1]), 16_000_000)?)?;
    let lookup: BTreeMap<_, _> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .map(|(i, f)| (key(f.vertices()), i))
        .collect();
    let mut faces = Vec::new();
    let mut pressure = Vec::new();
    let mut inlet_face_count = 0;
    for (tag, p) in [("start", 50_000.), ("end", 0.)] {
        let tagged = tags
            .get(tag)
            .and_then(Value::as_array)
            .ok_or("missing port tag")?;
        if tagged.is_empty() {
            return Err("empty port tag".into());
        }
        for triangle in tagged {
            let vertices: [u32; 3] = serde_json::from_value(triangle.clone())?;
            let face = *lookup.get(&key(vertices)).ok_or("unknown port triangle")?;
            if faces.contains(&face) {
                return Err("duplicate port triangle".into());
            }
            faces.push(face);
            pressure.push(p);
        }
        if tag == "start" {
            inlet_face_count = faces.len();
        }
    }
    let tight =
        args[2] == "admit_continuity" || args[2] == "step_tight" || args[2] == "step_continuity";
    let enforce = args[2] == "admit_continuity" || args[2] == "step_continuity";
    let options = Options {
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.04,
        viscous_form: ViscousForm::SymmetricGradient,
        maximum_velocity_nodes: 65_536,
        maximum_relative_algebraic_residual: 1e-8,
        absolute_boundary_flux_tolerance_m3_s: 1e-7,
        relative_boundary_flux_tolerance: 1e-6,
        weak_continuity: enforce.then_some(WeakContinuityLimits {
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
    };
    let model = Model::new(&mesh, 0, options, || false)?.with_traction_faces(&faces, || false)?;
    let mut result = json!({"schema":"heart-svmultiphysics-pipe-fluid-probe-v1",
        "mode":args[2].to_string_lossy(), "fluid_vertices":mesh.vertices_m().len(),
        "fluid_tetrahedra":mesh.cells().len(), "velocity_nodes":model.nodes_m().len(),
        "port_faces":faces.len(), "port_start_pressure":50_000., "port_end_pressure":0.,
        "source_coordinate_scale_for_probe":1., "physical_units_verified":false,
        "coupled_fsi":false, "external_solver_comparison":false});
    if tight {
        result["fluid_sparse_relative_tolerance"] =
            json!(options.sparse.relative_residual_tolerance);
        result["weak_continuity_enabled"] = json!(enforce);
        result["weak_continuity_absolute"] = json!(1e-10);
        result["weak_continuity_relative"] = json!(1e-7);
    }
    if args[2] == "step" || args[2] == "step_tight" || args[2] == "step_continuity" {
        let old_velocity = vec![[0.; 3]; model.nodes_m().len()];
        let old = model.initialize(&old_velocity, 0.)?;
        let wall = vec![[0.; 3]; model.boundary_nodes().len()];
        let body = vec![[0.; 3]; model.nodes_m().len()];
        let traction: Vec<_> = faces
            .iter()
            .zip(pressure)
            .map(|(&face, p)| mesh.boundary_faces()[face].outward_normal().map(|n| -p * n))
            .collect();
        let trial = model.trial_with_traction(
            &old,
            1e-4,
            Inputs {
                boundary_velocity: &wall,
                body_force: &body,
            },
            &traction,
            Mode::Stokes,
            || false,
        )?;
        let d = trial.diagnostics();
        let state = trial.commit();
        let maximum_velocity = state
            .velocity_m_s()
            .iter()
            .flatten()
            .fold(0_f64, |a, &b| a.max(b.abs()));
        let mut flows = [0.; 2];
        for (&face, i) in faces.iter().zip(0..) {
            flows[usize::from(i >= inlet_face_count)] +=
                model.boundary_face_flux_m3_s(&state, face)?;
        }
        result["step"] = json!({"dt":1e-4,"maximum_velocity":maximum_velocity,
            "inlet_flux":flows[0],"outlet_flux":flows[1],"algebraic_residual":d.relative_algebraic_residual,
            "maximum_weak_divergence":d.maximum_weak_divergence_m3_s,"boundary_flux":d.boundary_flux_m3_s,
            "sparse_iterations":d.sparse_iterations,"sparse_work":d.sparse_work,
            "velocity":state.velocity_m_s(),"pressure":state.pressure_pa()});
    }
    let out = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[3]))?;
    serde_json::to_writer_pretty(out, &result)?;
    Ok(())
}
