//! Bounded pressure-driven fixture for the opt-in ALE backflow boundary.
use hemo_core::Error;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::{
    tetra_ale::{Kinematics, Limits},
    tetra_p2::{AleInputs, Inputs, Mode, Model, Options, ViscousForm},
    tetra_stokes::NonlinearOptions,
};
use serde_json::json;
use std::{fs::OpenOptions, path::Path};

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
                    let mut position = [x, y, z];
                    let mut vertices = [id(x, y, z); 4];
                    for (i, axis) in order.into_iter().enumerate() {
                        position[axis] += 1;
                        vertices[i + 1] = id(position[0], position[1], position[2]);
                    }
                    cells.push(vertices);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

fn moving_fixture(
    mesh: &TetrahedralMesh,
    faces: &[usize],
    inlet: &[usize],
    options: Options,
    settings: NonlinearOptions,
) -> Result<serde_json::Value, Box<dyn std::error::Error>> {
    let dt = 0.05;
    let displacement = vec![[0.001, 0., 0.]; mesh.vertices_m().len()];
    let motion = Kinematics::new(mesh, &displacement, dt, Limits::default(), || false)?;
    for &face in faces {
        assert_eq!(
            mesh.boundary_faces()[face].vertices(),
            motion.endpoint_mesh().boundary_faces()[face].vertices()
        );
    }
    let old_model = Model::new(mesh, 0, options, || false)?.with_traction_faces(faces, || false)?;
    let initial = vec![[0.02, 0., 0.]; old_model.nodes_m().len()];
    let old = old_model.initialize(&initial, 0.)?;
    let make_model = || {
        Model::new(motion.endpoint_mesh(), 0, options, || false)
            .unwrap()
            .with_traction_faces(faces, || false)
            .unwrap()
    };
    let model = make_model().with_backflow_stabilization(inlet, 0.2, || false)?;
    let mesh_velocity = motion.p2_mesh_velocity(&model, || false)?;
    let mapped = motion.map_old_p2_velocity(&old, &model, || false)?;
    let body = vec![[0.; 3]; model.nodes_m().len()];
    let boundary_velocity: Vec<_> = model
        .boundary_nodes()
        .iter()
        .map(|&i| mesh_velocity[i])
        .collect();
    let traction: Vec<_> = faces
        .iter()
        .map(|i| {
            if inlet.contains(i) {
                [0.2, 0., 0.]
            } else {
                [0.; 3]
            }
        })
        .collect();
    let inputs = || Inputs {
        boundary_velocity: &boundary_velocity,
        body_force: &body,
    };
    let baseline_velocity = {
        let baseline = make_model();
        motion
            .trial_p2(
                &baseline,
                &old,
                inputs(),
                &traction,
                Mode::Nonlinear(settings),
                || false,
            )?
            .state()
            .velocity_m_s()
            .to_vec()
    };
    let mut runs = Vec::new();
    for (name, mode) in [
        ("picard", Mode::Nonlinear(settings)),
        ("newton", Mode::Newton(settings)),
        ("newton_line_search", Mode::NewtonLineSearch(settings)),
    ] {
        let trial = motion.trial_p2(&model, &old, inputs(), &traction, mode, || false)?;
        let d = trial.diagnostics();
        let e = trial.energy_diagnostics();
        assert!(d.solves > 1);
        runs.push(json!({"mode":name,"velocity":trial.state().velocity_m_s(),"pressure":trial.state().pressure_pa(),
            "momentum_residual_n":trial.stage_momentum_residual_n(),"solves":d.solves,"nonlinear_defect":d.nonlinear_defect_n,
            "energy_residual_j":e.energy_residual_j,"traction_power_w":e.traction_power_w,
            "momentum_residual_power_w":e.momentum_residual_power_w}));
    }
    let vertices: Vec<_> = motion
        .endpoint_mesh()
        .vertices_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let old_vertices: Vec<_> = mesh.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
    let cell_nodes: Vec<_> = (0..mesh.cells().len())
        .map(|i| model.cell_velocity_nodes(i).unwrap())
        .collect();
    let boundary_faces: Vec<_> = motion
        .endpoint_mesh()
        .boundary_faces()
        .iter()
        .map(|f| json!({"vertices":f.vertices(),"area":f.area_m2(),"normal":f.outward_normal()}))
        .collect();
    Ok(
        json!({"schema":"heart-p2-backflow-fixture-v1","vertices":vertices,"old_vertices":old_vertices,"cells":mesh.cells(),
        "cell_nodes":cell_nodes,"boundary_faces":boundary_faces,"boundary_nodes":model.boundary_nodes(),
        "traction_faces":faces,"traction":traction,"backflow_faces":inlet,"backflow_coefficient":0.2,
        "initial_velocity":mapped,"mesh_velocity":mesh_velocity,"body_force":body,"rho":1.,"mu":0.1,"dt":dt,
        "viscous_form":"symmetric_gradient","baseline_velocity":baseline_velocity,"runs":runs}),
    )
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 2 {
        return Err("usage: tetra_p2_backflow NEW_OUTPUT".into());
    }
    let mesh = grid(2);
    let faces: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
        .collect();
    let inlet: Vec<_> = faces
        .iter()
        .copied()
        .filter(|&i| mesh.boundary_faces()[i].outward_normal()[0] < -0.99)
        .collect();
    let wall = (0..mesh.boundary_faces().len())
        .find(|i| !faces.contains(i))
        .unwrap();
    let options = Options {
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.1,
        viscous_form: ViscousForm::SymmetricGradient,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let model = || {
        Model::new(&mesh, 0, options, || false)
            .unwrap()
            .with_traction_faces(&faces, || false)
            .unwrap()
    };
    assert!(matches!(
        model().with_backflow_stabilization(&[inlet[0], inlet[0]], 0.2, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        model().with_backflow_stabilization(&[wall], 0.2, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        model().with_backflow_stabilization(&inlet, f64::NAN, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        model().with_backflow_stabilization(&inlet, -0.2, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        model().with_backflow_stabilization(&[], 0.2, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        model().with_backflow_stabilization(&inlet, 0.2, || true),
        Err(Error::Cancelled)
    ));
    let plain_layout = model().checkpoint_layout(|| false)?;
    let cleared_layout = model()
        .with_backflow_stabilization(&[], 0., || false)?
        .checkpoint_layout(|| false)?;
    assert_eq!(plain_layout, cleared_layout);
    assert!(matches!(
        model()
            .with_backflow_stabilization(&inlet, 0.2, || false)?
            .with_traction_faces(&faces, || false),
        Err(Error::InvalidInput(_))
    ));
    let settings = NonlinearOptions {
        maximum_solves: 20,
        absolute_defect_n: 1e-12,
        relative_defect: 1e-8,
        ..Default::default()
    };
    let baseline_velocity = {
        let baseline_model = model();
        let zero = vec![[0.; 3]; baseline_model.nodes_m().len()];
        let old = baseline_model.initialize_with_momentum_residual(
            &zero,
            &vec![0.; mesh.vertices_m().len()],
            &zero,
            0.,
        )?;
        let wall_velocity = vec![[0.; 3]; baseline_model.boundary_nodes().len()];
        let traction: Vec<_> = faces
            .iter()
            .map(|&i| {
                if inlet.contains(&i) {
                    [0.2, 0., 0.]
                } else {
                    [0.; 3]
                }
            })
            .collect();
        baseline_model
            .trial_with_traction(
                &old,
                0.05,
                Inputs {
                    boundary_velocity: &wall_velocity,
                    body_force: &zero,
                },
                &traction,
                Mode::Nonlinear(settings),
                || false,
            )?
            .state()
            .velocity_m_s()
            .to_vec()
    };
    let model = model().with_backflow_stabilization(&inlet, 0.2, || false)?;
    let backflow_layout = model.checkpoint_layout(|| false)?;
    assert_eq!(&backflow_layout[..8], b"HEMOP2L2");
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old = model.initialize_with_momentum_residual(
        &zero,
        &vec![0.; mesh.vertices_m().len()],
        &zero,
        0.,
    )?;
    let state_bytes = old.checkpoint_state(|| false)?;
    assert!(
        model
            .checkpoint_restore(&backflow_layout, &state_bytes, || false)
            .is_ok()
    );
    let altered = Model::new(&mesh, 0, options, || false)?
        .with_traction_faces(&faces, || false)?
        .with_backflow_stabilization(&inlet, 0.3, || false)?;
    assert!(matches!(
        altered.checkpoint_restore(&backflow_layout, &state_bytes, || false),
        Err(Error::InvalidInput("P2 checkpoint layout"))
    ));
    let wall_velocity = vec![[0.; 3]; model.boundary_nodes().len()];
    let traction: Vec<_> = faces
        .iter()
        .map(|&i| {
            if inlet.contains(&i) {
                [0.2, 0., 0.]
            } else {
                [0.; 3]
            }
        })
        .collect();
    let inputs = || Inputs {
        boundary_velocity: &wall_velocity,
        body_force: &zero,
    };
    assert!(matches!(
        model.trial_with_traction(&old, 0.05, inputs(), &traction, Mode::Stokes, || false),
        Err(Error::InvalidInput("P2 backflow requires nonlinear mode"))
    ));
    let mut runs = Vec::new();
    for (name, mode) in [
        ("picard", Mode::Nonlinear(settings)),
        ("newton", Mode::Newton(settings)),
        ("newton_line_search", Mode::NewtonLineSearch(settings)),
    ] {
        let trial = model.trial_with_traction(&old, 0.05, inputs(), &traction, mode, || false)?;
        let diagnostics = trial.diagnostics();
        let energy = trial.energy_diagnostics();
        assert!(diagnostics.solves > 1);
        runs.push(json!({"mode":name,"velocity":trial.state().velocity_m_s(),"pressure":trial.state().pressure_pa(),
            "momentum_residual_n":trial.stage_momentum_residual_n(),"solves":diagnostics.solves,
            "nonlinear_defect":diagnostics.nonlinear_defect_n,"energy_residual_j":energy.energy_residual_j,
            "traction_power_w":energy.traction_power_w,"momentum_residual_power_w":energy.momentum_residual_power_w}));
    }
    assert!(
        runs[0]["velocity"]
            .as_array()
            .unwrap()
            .iter()
            .zip(&baseline_velocity)
            .any(|(u, v)| u
                .as_array()
                .unwrap()
                .iter()
                .zip(v)
                .any(|(a, b)| (a.as_f64().unwrap() - b).abs() > 1e-12))
    );
    let vertices: Vec<_> = mesh.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
    let cell_nodes: Vec<_> = (0..mesh.cells().len())
        .map(|i| model.cell_velocity_nodes(i).unwrap())
        .collect();
    let boundary_faces: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|f| json!({"vertices":f.vertices(),"area":f.area_m2(),"normal":f.outward_normal()}))
        .collect();
    let midpoint_baseline = {
        let baseline =
            Model::new(&mesh, 0, options, || false)?.with_traction_faces(&faces, || false)?;
        let baseline_old = baseline.initialize_with_momentum_residual(
            &zero,
            &vec![0.; mesh.vertices_m().len()],
            &zero,
            0.,
        )?;
        baseline
            .trial_ale_midpoint(
                &baseline_old,
                0.05,
                inputs(),
                AleInputs {
                    traction: &traction,
                    mesh_velocity: &zero,
                },
                Mode::Nonlinear(settings),
                || false,
            )?
            .state()
            .velocity_m_s()
            .to_vec()
    };
    let mut midpoint_runs = Vec::new();
    for (name, mode) in [
        ("picard", Mode::Nonlinear(settings)),
        ("newton", Mode::Newton(settings)),
        ("newton_line_search", Mode::NewtonLineSearch(settings)),
    ] {
        let trial = model.trial_ale_midpoint(
            &old,
            0.05,
            inputs(),
            AleInputs {
                traction: &traction,
                mesh_velocity: &zero,
            },
            mode,
            || false,
        )?;
        let d = trial.diagnostics();
        let e = trial.energy_diagnostics();
        assert!(d.solves > 1);
        midpoint_runs.push(json!({"mode":name,"velocity":trial.state().velocity_m_s(),"pressure":trial.stage_pressure_pa(),
            "momentum_residual_n":trial.stage_momentum_residual_n(),"solves":d.solves,"nonlinear_defect":d.nonlinear_defect_n,
            "energy_residual_j":e.energy_residual_j,"traction_power_w":e.traction_power_w,
            "momentum_residual_power_w":e.momentum_residual_power_w}));
    }
    let moving = moving_fixture(&mesh, &faces, &inlet, options, settings)?;
    let midpoint = json!({"schema":"heart-p2-backflow-fixture-v1", "vertices":vertices,"cells":mesh.cells(),
        "cell_nodes":cell_nodes,"boundary_faces":boundary_faces,"boundary_nodes":model.boundary_nodes(),
        "traction_faces":faces,"traction":traction,"backflow_faces":inlet,"backflow_coefficient":0.2,
        "initial_velocity":zero,"mesh_velocity":zero,"body_force":zero,"rho":1.,"mu":0.1,"dt":0.05,
        "theta":0.5,"viscous_form":"symmetric_gradient","baseline_velocity":midpoint_baseline,"runs":midpoint_runs});
    let result = json!({"schema":"heart-p2-backflow-fixture-v1", "vertices":vertices,"cells":mesh.cells(),
        "cell_nodes":cell_nodes,"boundary_faces":boundary_faces,"boundary_nodes":model.boundary_nodes(),
        "traction_faces":faces,"traction":traction,"backflow_faces":inlet,"backflow_coefficient":0.2,
        "initial_velocity":zero,"mesh_velocity":zero,"body_force":zero,"rho":1.,"mu":0.1,"dt":0.05,
        "viscous_form":"symmetric_gradient","baseline_velocity":baseline_velocity,"runs":runs,"moving":moving,"midpoint":midpoint});
    let out = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[1]))?;
    serde_json::to_writer(out, &result)?;
    Ok(())
}
