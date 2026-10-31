//! Synthetic chamber–vessel–moving-fluid startup with an analytically balanced initial fluid load.
#![recursion_limit = "256"]
#[path = "../tests/common/mod.rs"]
mod common;
use hemo_coupling::{
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{self, Inputs, Old, Options, RunBudget},
    tetra_p2_hydrostatic, tetra_p2_steady_fsi,
    tetra_p2_wall_shear::{WallShearFrame, wall_shear_history},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions, TimeScheme, ViscousForm};
use serde_json::json;
fn grid(n: usize, z0: f64, dz: f64) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                points.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z0 + dz * z as f64 / n as f64,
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
fn bary(p: Point3<f64>, a: Point3<f64>, b: Point3<f64>, c: Point3<f64>) -> [f64; 3] {
    let det = (b.y - c.y) * (a.x - c.x) + (c.x - b.x) * (a.y - c.y);
    let x = ((b.y - c.y) * (p.x - c.x) + (c.x - b.x) * (p.y - c.y)) / det;
    let y = ((c.y - a.y) * (p.x - c.x) + (a.x - c.x) * (p.y - c.y)) / det;
    [x, y, 1. - x - y].map(|x| {
        if x.abs() < 1e-14 {
            0.
        } else if (x - 1.).abs() < 1e-14 {
            1.
        } else {
            x
        }
    })
}
fn mappings(fluid: &TetrahedralMesh, solid: &TetrahedralMesh) -> Vec<FaceMapping> {
    let solid_faces: Vec<_> = solid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| {
            f.vertices()
                .iter()
                .all(|&v| solid.vertices_m()[v as usize].z == 1.)
        })
        .collect();
    let mut result = Vec::new();
    for (fi, face) in fluid.boundary_faces().iter().enumerate() {
        if !face
            .vertices()
            .iter()
            .all(|&v| fluid.vertices_m()[v as usize].z == 1.)
        {
            continue;
        }
        let points = face.vertices().map(|v| fluid.vertices_m()[v as usize]);
        let found = solid_faces
            .iter()
            .find_map(|(si, sf)| {
                let p = sf.vertices().map(|v| solid.vertices_m()[v as usize]);
                let rows = points.map(|q| bary(q, p[0], p[1], p[2]));
                rows.iter()
                    .flatten()
                    .all(|w| *w >= -1e-12 && *w <= 1. + 1e-12)
                    .then_some((*si, rows))
            })
            .unwrap();
        result.push(FaceMapping {
            fluid_face: fi,
            structural_face: found.0,
            structural_weights_at_fluid_vertices: found.1,
        });
    }
    result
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

fn fluid_model<'a>(
    mesh: &'a TetrahedralMesh,
    faces: &[usize],
    kinetic_faces: &[usize],
    form: ViscousForm,
    wide_gmres: bool,
    dense_fallback: bool,
    tighter_linear_residual: bool,
) -> hemo_core::Result<Model<'a>> {
    Model::new(
        mesh,
        0,
        FluidOptions {
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            viscous_form: form,
            absolute_boundary_flux_tolerance_m3_s: 1e-16,
            sparse: hemo_solver_3d::tetra_stokes::SparseOptions {
                restart: if wide_gmres { 128 } else { 40 },
                maximum_dense_fallback_dimension: if dense_fallback { 512 } else { 0 },
                relative_residual_tolerance: if tighter_linear_residual {
                    1e-13
                } else {
                    1e-11
                },
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )?
    .with_traction_faces(faces, || false)?
    .with_kinetic_pressure_faces(kinetic_faces, || false)
}

fn static_pressure_residual(
    fluid: &TetrahedralMesh,
    model: &Model<'_>,
    selected: &[usize],
    pressure: &[f64],
) -> hemo_core::Result<Vec<[f64; 3]>> {
    let mut residual = vec![[0.; 3]; model.nodes_m().len()];
    for (i, face) in fluid.boundary_faces().iter().enumerate() {
        if selected.contains(&i) {
            continue;
        }
        let p = face.vertices().map(|v| pressure[v as usize]);
        let nodes = model.boundary_face_velocity_nodes(i)?;
        let weights = [
            (2. * p[0] - p[1] - p[2]) / 60.,
            (2. * p[1] - p[0] - p[2]) / 60.,
            (2. * p[2] - p[0] - p[1]) / 60.,
            (2. * p[0] + 2. * p[1] + p[2]) / 15.,
            (2. * p[0] + 2. * p[2] + p[1]) / 15.,
            (2. * p[1] + 2. * p[2] + p[0]) / 15.,
        ];
        for (node, weight) in nodes.into_iter().zip(weights) {
            for (k, n) in face.outward_normal().into_iter().enumerate() {
                residual[node][k] -= face.area_m2() * weight * n;
            }
        }
    }
    Ok(residual)
}

fn recoverable_step_error(error: &hemo_core::Error) -> bool {
    matches!(
        error,
        hemo_core::Error::Numerical(
            "P2 nonlinear iteration limit"
                | "P2 Newton line search"
                | "tetra dense fallback residual"
                | "FSI coupling did not converge"
                | "FSI circulation line search"
                | "FSI circulation pressure iteration limit"
        ) | hemo_core::Error::ResourceLimit(
            "FSI circulation evaluations" | "tetra GMRES iterations"
        )
    )
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if !(4..=25).contains(&args.len()) {
        return Err(
            "usage: tetra_p2_fsi_cardiac_startup OUTPUT STEPS DURATION_SECONDS [MODE [split] [tight-fsi] [aitken] [long] [nonlinear-32|nonlinear-64|nonlinear-64-damped] [wide-gmres] [dense-fallback] [newton|newton-search] [pressure-32] [retry] [trace-state] [kinetic-inlet] [fluid-grid-3|fluid-grid-4] [solid-grid-2|solid-grid-3|solid-grid-4]]"
                .into(),
        );
    }
    let steps: usize = args[2].parse()?;
    let duration: f64 = args[3].parse()?;
    let mode = args.get(4).map_or("parallel", String::as_str);
    let flags = &args[args.len().min(5)..];
    let split = flags.iter().any(|v| v == "split");
    let tight_fsi = flags.iter().any(|v| v == "tight-fsi");
    let aitken = flags.iter().any(|v| v == "aitken");
    let long = flags.iter().any(|v| v == "long");
    let nonlinear_32 = flags.iter().any(|v| v == "nonlinear-32");
    let nonlinear_64 = flags.iter().any(|v| v == "nonlinear-64");
    let nonlinear_damped = flags.iter().any(|v| v == "nonlinear-64-damped");
    let wide_gmres = flags.iter().any(|v| v == "wide-gmres");
    let dense_fallback = flags.iter().any(|v| v == "dense-fallback");
    let newton = flags.iter().any(|v| v == "newton");
    let newton_search = flags.iter().any(|v| v == "newton-search");
    let pressure_32 = flags.iter().any(|v| v == "pressure-32");
    let retry = flags.iter().any(|v| v == "retry");
    let trace_state = flags.iter().any(|v| v == "trace-state");
    let kinetic_inlet = flags.iter().any(|v| v == "kinetic-inlet");
    let fluid_grid_3 = flags.iter().any(|v| v == "fluid-grid-3");
    let fluid_grid_4 = flags.iter().any(|v| v == "fluid-grid-4");
    let solid_grid_2 = flags.iter().any(|v| v == "solid-grid-2");
    let solid_grid_3 = flags.iter().any(|v| v == "solid-grid-3");
    let solid_grid_4 = flags.iter().any(|v| v == "solid-grid-4");
    let (max_steps, max_duration) = if long { (1600, 0.8) } else { (256, 0.01) };
    if !(1..=max_steps).contains(&steps)
        || !duration.is_finite()
        || duration <= 0.
        || duration > max_duration
        || (long && duration / steps as f64 > 0.001 + f64::EPSILON)
    {
        return Err("invalid steps or duration for selected run mode".into());
    }
    if flags.iter().any(|v| {
        v != "split"
            && v != "tight-fsi"
            && v != "aitken"
            && v != "long"
            && v != "nonlinear-32"
            && v != "nonlinear-64"
            && v != "nonlinear-64-damped"
            && v != "wide-gmres"
            && v != "dense-fallback"
            && v != "newton"
            && v != "newton-search"
            && v != "pressure-32"
            && v != "retry"
            && v != "trace-state"
            && v != "kinetic-inlet"
            && v != "fluid-grid-3"
            && v != "fluid-grid-4"
            && v != "solid-grid-2"
            && v != "solid-grid-3"
            && v != "solid-grid-4"
    }) || flags.iter().filter(|v| *v == "split").count() > 1
        || flags.iter().filter(|v| *v == "tight-fsi").count() > 1
        || flags.iter().filter(|v| *v == "aitken").count() > 1
        || flags.iter().filter(|v| *v == "long").count() > 1
        || flags.iter().filter(|v| *v == "nonlinear-32").count() > 1
        || flags.iter().filter(|v| *v == "nonlinear-64").count() > 1
        || flags.iter().filter(|v| *v == "nonlinear-64-damped").count() > 1
        || flags.iter().filter(|v| *v == "wide-gmres").count() > 1
        || flags.iter().filter(|v| *v == "dense-fallback").count() > 1
        || flags.iter().filter(|v| *v == "newton").count() > 1
        || flags.iter().filter(|v| *v == "newton-search").count() > 1
        || flags.iter().filter(|v| *v == "pressure-32").count() > 1
        || flags.iter().filter(|v| *v == "retry").count() > 1
        || flags.iter().filter(|v| *v == "trace-state").count() > 1
        || flags.iter().filter(|v| *v == "kinetic-inlet").count() > 1
        || flags.iter().filter(|v| *v == "fluid-grid-3").count() > 1
        || flags.iter().filter(|v| *v == "fluid-grid-4").count() > 1
        || (fluid_grid_3 && fluid_grid_4)
        || flags.iter().filter(|v| *v == "solid-grid-2").count() > 1
        || flags.iter().filter(|v| *v == "solid-grid-3").count() > 1
        || flags.iter().filter(|v| *v == "solid-grid-4").count() > 1
        || (solid_grid_2 && (solid_grid_3 || solid_grid_4))
        || (solid_grid_3 && solid_grid_4)
        || (nonlinear_32 && nonlinear_damped)
        || (nonlinear_32 && nonlinear_64)
        || (nonlinear_64 && nonlinear_damped)
        || (newton && newton_search)
        || (retry && split)
        || (trace_state && !long)
        || (kinetic_inlet && (!long || mode != "replacement-cauchy-preloaded"))
        || ((nonlinear_32
            || nonlinear_64
            || nonlinear_damped
            || wide_gmres
            || dense_fallback
            || newton
            || newton_search
            || pressure_32
            || retry)
            && !long)
        || (split && steps < 2)
    {
        return Err("invalid run flags".into());
    }
    if mode != "parallel"
        && mode != "replacement"
        && mode != "replacement-rest"
        && mode != "replacement-equilibrium"
        && mode != "replacement-flow"
        && mode != "replacement-nonlinear"
        && mode != "replacement-balanced"
        && mode != "replacement-cauchy"
        && mode != "replacement-cauchy-traction"
        && mode != "replacement-cauchy-preloaded"
        && mode != "bridge"
    {
        return Err("unknown topology mode".into());
    }
    let preloaded = mode == "replacement-cauchy-preloaded";
    let traction_profile = mode == "replacement-cauchy-traction" || preloaded;
    let balance_total =
        mode == "replacement-balanced" || mode == "replacement-cauchy" || traction_profile;
    let form = if mode == "replacement-cauchy" || traction_profile {
        ViscousForm::SymmetricGradient
    } else {
        ViscousForm::VectorLaplacian
    };
    let nonlinear_flow = mode == "replacement-nonlinear" || balance_total;
    if (nonlinear_64 || nonlinear_damped || newton || newton_search) && !nonlinear_flow {
        return Err("requested nonlinear mode requires nonlinear flow".into());
    }
    let flow_start = mode == "replacement-flow" || nonlinear_flow;
    let nonlinear_work_factor = if nonlinear_64 || nonlinear_damped {
        4
    } else if nonlinear_32 {
        2
    } else {
        1
    };
    let pressure_work_factor = if pressure_32 { 2 } else { 1 };
    let nonlinear_options = hemo_solver_3d::tetra_stokes::NonlinearOptions {
        maximum_solves: 16 * nonlinear_work_factor,
        relaxation: if nonlinear_damped { 0.5 } else { 1. },
        absolute_defect_n: 1e-14,
        relative_defect: 1e-8,
    };
    let fluid_grid = if fluid_grid_4 {
        4
    } else if fluid_grid_3 {
        3
    } else {
        2
    };
    let solid_grid = if solid_grid_4 {
        4
    } else if solid_grid_3 {
        3
    } else if solid_grid_2 {
        2
    } else {
        1
    };
    if fluid_grid % solid_grid != 0 {
        return Err("solid grid must divide fluid grid for the nested interface mapping".into());
    }
    let unit_fluid = grid(fluid_grid, 0., 1.);
    let unit_solid = grid(solid_grid, 1., 0.5);
    let mapping = mappings(&unit_fluid, &unit_solid);
    let fluid = scaled(&unit_fluid, 0.001);
    let solid = scaled(&unit_solid, 0.001);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-12, 0.99, || false)?;
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 0.0015)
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
        hemo_mechanics::Options {
            absolute_tolerance_n: if mode == "replacement-equilibrium" || flow_start {
                1e-18
            } else {
                1e-16
            },
            relative_tolerance: if mode == "replacement-equilibrium" || flow_start {
                1e-12
            } else {
                1e-9
            },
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
    let base = common::heart(0.00000125, 16);
    let reference_total_volume = base.total_volume();
    let reference_circuit_volumes = base.volumes_m3().to_vec();
    let original_connections: Vec<_> = base
        .circuit()
        .connections()
        .iter()
        .map(|c| [c.from, c.to])
        .collect();
    let port_compartments = if mode == "replacement"
        || mode == "replacement-rest"
        || mode == "replacement-equilibrium"
        || flow_start
        || mode == "bridge"
    {
        [5, 6]
    } else {
        [0, 1]
    };
    let circulation = if mode == "replacement"
        || mode == "replacement-rest"
        || mode == "replacement-equilibrium"
        || flow_start
        || mode == "bridge"
    {
        use hemo_core::{
            Time, Volume,
            uom::si::{time::second, volume::cubic_meter},
        };
        use hemo_coupling::{Circulation, CirculationOptions, PortConnection};
        let matches: Vec<_> = base
            .circuit()
            .connections()
            .iter()
            .enumerate()
            .filter_map(|(i, c)| {
                ((c.from == 5 && c.to == 6) || (c.from == 6 && c.to == 5)).then_some(i)
            })
            .collect();
        if matches.len() != 1 {
            return Err("expected exactly one replaced 0D connection".into());
        }
        let (circuit, removed) = base
            .circuit()
            .without_connection_for_external_replacement(matches[0])?;
        if [removed.from, removed.to] != port_compartments {
            return Err("replacement endpoint mismatch".into());
        }
        let mut volumes: Vec<_> = base
            .volumes_m3()
            .iter()
            .map(|v| Volume::new::<cubic_meter>(*v))
            .collect();
        // Equalize the two pulmonary pressures while preserving their total
        // blood volume. The 5:25 compliance ratio fixes their excess volumes.
        if mode == "replacement-rest" || mode == "replacement-equilibrium" || flow_start {
            let excess = volumes[5].value + volumes[6].value
                - circuit.compartments()[5].unstressed_volume.value
                - circuit.compartments()[6].unstressed_volume.value;
            volumes[5] = Volume::new::<cubic_meter>(
                circuit.compartments()[5].unstressed_volume.value + excess / 6.,
            );
            volumes[6] = Volume::new::<cubic_meter>(
                circuit.compartments()[6].unstressed_volume.value + excess * 5. / 6.,
            );
            if flow_start {
                // Preserve the total volume while imposing a 1 Pa difference.
                let transferred = (5e-6 * 25e-6 / (30e-6)) / hemo_core::PA_PER_MMHG;
                volumes[5] = Volume::new::<cubic_meter>(volumes[5].value + transferred);
                volumes[6] = Volume::new::<cubic_meter>(volumes[6].value - transferred);
            }
        }
        let bindings = vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: common::resistance(100.),
                compartment_to_vessel: common::resistance(0.01),
            },
            PortConnection {
                network_node: 1,
                compartment: if mode == "bridge" { 0 } else { 1 },
                vessel_to_compartment: common::resistance(0.01),
                compartment_to_vessel: common::resistance(0.01),
            },
        ];
        let circulation_options = CirculationOptions {
            maximum_step: Time::new::<second>(0.00000125),
            ..Default::default()
        };
        if mode == "bridge" {
            Circulation::new_with_external_links(
                base.network().clone(),
                circuit,
                &volumes,
                bindings,
                circulation_options,
                vec![[5, 6]],
            )?
        } else {
            Circulation::new(
                base.network().clone(),
                circuit,
                &volumes,
                bindings,
                circulation_options,
            )?
        }
    } else {
        base
    };
    let standalone_rejected = if mode == "bridge" {
        let mut attempt = circulation.clone();
        let initial = format!("{attempt:?}");
        let rejected = matches!(
            attempt.advance(hemo_core::Time::new::<hemo_core::uom::si::time::second>(
                duration / steps as f64
            )),
            Err(hemo_core::Error::InvalidInput(
                "circulation requires declared external coupling"
            ))
        );
        if !rejected || format!("{attempt:?}") != initial {
            return Err("pending standalone advance was not rejected atomically".into());
        }
        true
    } else {
        false
    };
    let circuit_pressures: Vec<_> = circulation.pressures()?.iter().map(|p| p.value).collect();
    let pressure_at = |x: f64| {
        circuit_pressures[port_compartments[0]]
            + (circuit_pressures[port_compartments[1]] - circuit_pressures[port_compartments[0]])
                * x
                / 0.001
    };
    let gradient = if flow_start {
        if (circuit_pressures[5] - circuit_pressures[6] - 1.).abs() > 1e-9 {
            return Err("initial pulmonary pressure difference is not 1 Pa".into());
        }
        0.
    } else if mode == "replacement-rest" || mode == "replacement-equilibrium" {
        if (circuit_pressures[5] - circuit_pressures[6]).abs() > 1e-9 {
            return Err("initial pulmonary pressures are not equal".into());
        }
        0.
    } else {
        (circuit_pressures[port_compartments[1]] - circuit_pressures[port_compartments[0]]) / 0.001
    };
    let solid_zero = vec![[0.; 3]; solid.vertices_m().len()];
    let kinetic_faces = if kinetic_inlet {
        groups[0].as_slice()
    } else {
        &[]
    };
    let reference_model = fluid_model(
        &fluid,
        &selected,
        kinetic_faces,
        form,
        wide_gmres,
        dense_fallback,
        false,
    )?;
    let profile = |scale: f64| -> Vec<[[f64; 3]; 6]> {
        selected
            .iter()
            .map(|&face| {
                let normal = fluid.boundary_faces()[face].outward_normal();
                reference_model
                    .boundary_face_velocity_nodes(face)
                    .expect("validated port face")
                    .map(|node| {
                        let y = reference_model.nodes_m()[node].y / 0.001;
                        [0., scale * (1. - 2. * y) * normal[0], 0.]
                    })
            })
            .collect()
    };
    let initial_offsets = profile(if preloaded { 0.05 } else { 0. });
    let face_pressure: Vec<_> = selected
        .iter()
        .map(|&face| {
            if groups[0].contains(&face) {
                circuit_pressures[port_compartments[0]]
            } else {
                circuit_pressures[port_compartments[1]]
            }
        })
        .collect();
    let reference_force = vec![[0.; 3]; reference_model.nodes_m().len()];
    let equilibrium = if mode == "replacement-equilibrium" {
        Some(tetra_p2_hydrostatic::initialize(
            &interface,
            &reference_model,
            &body,
            circuit_pressures[5],
            &solid_zero,
            tetra_p2_hydrostatic::Options {
                relaxation: 1.,
                absolute_displacement_tolerance_m: 1e-18,
                relative_displacement_tolerance: 0.,
                absolute_force_tolerance_n: 1e-15,
                relative_force_tolerance: 0.,
                harmonic: hemo_solver_3d::tetra_harmonic::Options {
                    absolute_residual_m2: 1e-25,
                    ..Default::default()
                },
                ..Default::default()
            },
            || false,
        )?)
    } else {
        None
    };
    let flow_equilibrium = if flow_start {
        Some(tetra_p2_steady_fsi::initialize(
            &interface,
            &reference_model,
            &body,
            tetra_p2_steady_fsi::Inputs {
                face_pressures_pa: &face_pressure,
                port_traction_offsets_pa: preloaded.then_some(initial_offsets.as_slice()),
                fluid_body_force_n_m3: &reference_force,
                external_solid_force_n: &solid_zero,
            },
            tetra_p2_steady_fsi::Options {
                fluid_mode: if nonlinear_flow {
                    tetra_p2_steady_fsi::FluidMode::NavierStokes(nonlinear_options)
                } else {
                    tetra_p2_steady_fsi::FluidMode::Stokes
                },
                maximum_total_sparse_work: if nonlinear_flow {
                    500_000_000_000 * nonlinear_work_factor as u64
                } else {
                    50_000_000_000
                },
                fixed_point: tetra_p2_hydrostatic::Options {
                    relaxation: 1.,
                    absolute_displacement_tolerance_m: 1e-17,
                    relative_displacement_tolerance: 0.,
                    absolute_force_tolerance_n: 1e-15,
                    relative_force_tolerance: 0.,
                    harmonic: hemo_solver_3d::tetra_harmonic::Options {
                        absolute_residual_m2: 1e-25,
                        ..Default::default()
                    },
                    ..Default::default()
                },
            },
            || false,
        )?)
    } else {
        None
    };
    let current_fluid = if let Some(e) = &flow_equilibrium {
        e.fluid_mesh()
    } else {
        equilibrium.as_ref().map_or(&fluid, |e| e.fluid_mesh())
    };
    let external_volume_m3: f64 = current_fluid
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum();
    let volume_balance = if balance_total {
        Some(circulation.rebalance_initial_total_volume(
            reference_total_volume,
            hemo_core::Volume::new::<hemo_core::uom::si::volume::cubic_meter>(external_volume_m3),
            2,
            &port_compartments,
            hemo_core::Volume::new::<hemo_core::uom::si::volume::cubic_meter>(1e-17),
        )?)
    } else {
        None
    };
    let circulation_for_run = volume_balance
        .as_ref()
        .map_or(&circulation, |balance| &balance.circulation);
    let actual_circuit_pressures: Vec<_> = circulation_for_run
        .pressures()?
        .iter()
        .map(|p| p.value)
        .collect();
    let model = fluid_model(
        current_fluid,
        &selected,
        kinetic_faces,
        form,
        wide_gmres,
        dense_fallback,
        newton || newton_search,
    )?;
    let analytic_pressure: Vec<_> = current_fluid
        .vertices_m()
        .iter()
        .map(|p| pressure_at(p.x))
        .collect();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let body_force = vec![[gradient, 0., 0.]; model.nodes_m().len()];
    // The residual for u=0, f=grad(p), and port traction -p*n is -p*n on the
    // remaining walls. Integrate p times each quadratic face basis exactly.
    let residual = if let Some(e) = &flow_equilibrium {
        e.fluid_state(&model)?
            .momentum_residual_n()
            .unwrap()
            .to_vec()
    } else if let Some(e) = &equilibrium {
        e.fluid_momentum_residual_n().to_vec()
    } else {
        static_pressure_residual(current_fluid, &model, &selected, &analytic_pressure)?
    };
    let initial_fluid = if let Some(e) = &flow_equilibrium {
        e.fluid_state(&model)?
    } else if let Some(e) = &equilibrium {
        e.fluid_state(&model)?
    } else {
        model.initialize_with_momentum_residual(&zero, &analytic_pressure, &residual, 0.)?
    };
    let pressure = initial_fluid.pressure_pa().to_vec();
    let reaction = interface.p2_reactions(&initial_fluid, || false)?;
    let ordinary_solid = if equilibrium.is_none() && flow_equilibrium.is_none() {
        Some(body.initial_state(
            &solid_zero,
            &solid_zero,
            &reaction.structural_force_n,
            || false,
        )?)
    } else {
        None
    };
    let initial_solid = if let Some(e) = &flow_equilibrium {
        e.solid()
    } else if let Some(e) = &equilibrium {
        e.solid()
    } else {
        ordinary_solid.as_ref().unwrap()
    };
    let solid_displacement = initial_solid.displacement_m();
    let old = Old {
        interface: &interface,
        fluid: &initial_fluid,
        solid: initial_solid,
        circulation: circulation_for_run,
        face_pressure_pa: &face_pressure,
    };
    let fluid_increment = vec![[0.; 3]; fluid.vertices_m().len()];
    let input = Inputs {
        dt_s: duration / steps as f64,
        fluid_mode: if newton_search {
            Mode::NewtonLineSearch(nonlinear_options)
        } else if newton {
            Mode::Newton(nonlinear_options)
        } else if nonlinear_flow {
            Mode::Nonlinear(nonlinear_options)
        } else {
            Mode::Stokes
        },
        other_fluid_increment_m: &fluid_increment,
        fluid_body_force_n_m3: &body_force,
        port_traction_offsets: None,
        old_external_solid_force_n: &solid_zero,
        new_external_solid_force_n: &solid_zero,
    };
    // Synthetic world-frame load at persistent face nodes, not a calibrated
    // circulation boundary. The preloaded case starts from the steady load.
    let offsets: Vec<Vec<[[f64; 3]; 6]>> = (0..=steps)
        .map(|step| {
            profile(
                0.05 * if preloaded {
                    1. + 0.5 * step as f64 / steps as f64
                } else {
                    step as f64 / steps as f64
                },
            )
        })
        .collect();
    if preloaded
        && flow_equilibrium
            .as_ref()
            .and_then(|e| e.port_traction_offsets_pa())
            != Some(offsets[0].as_slice())
    {
        return Err("preloaded traction history mismatch".into());
    }
    let step_inputs: Vec<_> = (0..steps)
        .map(|i| Inputs {
            port_traction_offsets: traction_profile.then_some(tetra_p2_fsi::PortTractionOffsets {
                old_pa: &offsets[i],
                endpoint_pa: &offsets[i + 1],
            }),
            ..input
        })
        .collect();
    let options = Options {
        ports: groups
            .iter()
            .enumerate()
            .map(|(index, faces)| Port {
                faces: faces.clone(),
                compartment: port_compartments[index],
            })
            .collect(),
        coupling: Limits {
            probe_pressure_pa: 1.,
            pressure_tolerance_pa: if mode == "parallel" { 1e-3 } else { 1e-7 },
            volume_tolerance_m3: 1e-15,
            ..Default::default()
        },
        fsi: tetra_p2_fsi::Options {
            time_scheme: TimeScheme::BackwardEuler,
            maximum_iterations: 50,
            relaxation_strategy: if aitken {
                tetra_p2_fsi::RelaxationStrategy::Aitken {
                    minimum: 0.1,
                    maximum: 1.,
                }
            } else {
                tetra_p2_fsi::RelaxationStrategy::Fixed
            },
            absolute_displacement_tolerance_m: if tight_fsi { 1e-16 } else { 1e-13 },
            relative_displacement_tolerance: if tight_fsi { 0. } else { 1e-6 },
            absolute_interface_velocity_tolerance_m_s: if tight_fsi { 1e-10 } else { 1e-7 },
            maximum_sparse_work: if nonlinear_flow {
                800_000_000_000 * nonlinear_work_factor as u64
            } else {
                70_000_000_000
            },
            maximum_structural_cell_applications: 2_000_000_000,
            maximum_harmonic_cell_applications: 1_000_000_000,
            maximum_total_jacobian_subintervals: 60_000_000,
            harmonic: hemo_solver_3d::tetra_harmonic::Options {
                absolute_residual_m2: 1e-25,
                ..Default::default()
            },
            ..Default::default()
        },
        maximum_fsi_evaluations: 16 * pressure_work_factor,
        maximum_total_sparse_work: if nonlinear_flow {
            20_000_000_000_000 * nonlinear_work_factor as u64 * pressure_work_factor as u64
        } else {
            2_000_000_000_000 * pressure_work_factor as u64
        },
        maximum_total_structural_cell_applications: 40_000_000_000 * pressure_work_factor as u64,
        maximum_total_harmonic_cell_applications: 20_000_000_000 * pressure_work_factor as u64,
        maximum_total_jacobian_subintervals: 1_000_000_000 * pressure_work_factor as u64,
        ..Default::default()
    };
    // Preserve the original per-256-step work limits for longer runs. These
    // remain admission limits, not promises that a run will converge.
    let maximum_run_steps = if retry {
        steps.saturating_mul(16).min(4096)
    } else if long {
        steps
    } else {
        256
    };
    let budget_scale = if long {
        maximum_run_steps.div_ceil(256)
    } else {
        1
    };
    let run_budget = RunBudget {
        maximum_steps: maximum_run_steps,
        maximum_fsi_evaluations: 4096 * budget_scale * pressure_work_factor,
        maximum_network_evaluations: 4096 * budget_scale * pressure_work_factor,
        maximum_network_steps: 1000000 * budget_scale * pressure_work_factor,
        maximum_network_attempts: 2000000 * budget_scale * pressure_work_factor,
        maximum_sparse_work: if balance_total {
            2_000_000_000_000_000
        } else {
            400_000_000_000_000
        } * budget_scale as u64
            * nonlinear_work_factor as u64
            * pressure_work_factor as u64,
        maximum_structural_cell_applications: 9_000_000_000_000
            * budget_scale as u64
            * pressure_work_factor as u64,
        maximum_harmonic_cell_applications: 5_000_000_000_000
            * budget_scale as u64
            * pressure_work_factor as u64,
        maximum_jacobian_subintervals: 300_000_000_000
            * budget_scale as u64
            * pressure_work_factor as u64,
        maximum_cumulative_volume_error_m3: 1e-14,
    };
    let held_load_restart = if preloaded {
        let held = tetra_p2_fsi::trial_step(
            &interface,
            &initial_fluid,
            initial_solid,
            0.0001,
            tetra_p2_fsi::Inputs {
                fluid_mode: if newton_search {
                    Mode::NewtonLineSearch(nonlinear_options)
                } else if newton {
                    Mode::Newton(nonlinear_options)
                } else {
                    Mode::Nonlinear(nonlinear_options)
                },
                other_fluid_increment_m: &fluid_increment,
                fluid_body_force_n_m3: &body_force,
                port_pressure_pa: &face_pressure,
                old_port_pressure_pa: Some(&face_pressure),
                port_traction_offsets: Some(tetra_p2_fsi::PortTractionOffsets {
                    old_pa: &initial_offsets,
                    endpoint_pa: &initial_offsets,
                }),
                old_external_solid_force_n: &solid_zero,
                new_external_solid_force_n: &solid_zero,
            },
            options.fsi,
            || false,
        )?;
        Some(
            json!({"dt_s":0.0001,"vertices_m":held.endpoint_mesh().vertices_m().iter().map(|p| [p.x,p.y,p.z]).collect::<Vec<_>>(),
            "velocity_m_s":held.velocity_m_s(),"pressure_pa":held.pressure_pa(),
            "mesh_vertex_velocity_m_s":held.endpoint_mesh_velocity_m_s(),
            "momentum_residual_n":held.stage_momentum_residual_n(),
            "solid_displacement_m":held.solid().displacement_m(),
            "port_pressure_pa":held.endpoint_port_pressure_pa(),
            "port_traction_offsets_pa":held.endpoint_port_traction_offsets_pa(),
            "energy_balance_residual_j":held.diagnostics.energy.balance_residual_j}),
        )
    } else {
        None
    };
    let wall_faces: Vec<_> = interface.faces().iter().map(|f| f.fluid_face).collect();
    let initial_shear = WallShearFrame::evaluate(&initial_fluid, &wall_faces, || false)?;
    let step_budget = AdvanceBudget {
        maximum_steps: 10000 * pressure_work_factor,
        maximum_attempts: 20000 * pressure_work_factor,
    };
    let mut observed_steps = 0;
    let mut observe = |fsi: &tetra_p2_fsi::Step<'_, '_>,
                       circulation: &hemo_coupling::Circulation,
                       record: &tetra_p2_fsi_circulation::RunStep|
     -> hemo_core::Result<_> {
        let model = fsi.endpoint_model(|| false)?;
        let fluid = fsi.bind_fluid(&model)?;
        let shear = WallShearFrame::evaluate(&fluid, &wall_faces, || false)?;
        observed_steps += 1;
        if long {
            let maximum_speed = fsi
                .velocity_m_s()
                .iter()
                .map(|v| v[0].hypot(v[1]).hypot(v[2]))
                .fold(0_f64, f64::max);
            let maximum_solid_displacement = fsi
                .solid()
                .displacement_m()
                .iter()
                .map(|v| v[0].hypot(v[1]).hypot(v[2]))
                .fold(0_f64, f64::max);
            eprintln!(
                "provisional step {observed_steps} (nominal {steps}), time {:.9} s, dt {:.9} s, pressure residual {:.3e} Pa, max speed {:.6e} m/s, max solid displacement {:.6e} m, min mesh Jacobian ratio {:.6e}",
                record.time_s,
                record.dt_s,
                record.maximum_pressure_residual_pa,
                maximum_speed,
                maximum_solid_displacement,
                record.fsi.minimum_mesh_jacobian_ratio,
            );
            let energy = record.fsi.energy.fluid;
            eprintln!(
                "provisional energy {}",
                json!({
                    "step": observed_steps,
                    "time_s": record.time_s,
                    "dt_s": record.dt_s,
                    "old_kinetic_on_current_mesh_j": energy.old_kinetic_on_current_mesh_j,
                    "new_kinetic_j": energy.new_kinetic_j,
                    "backward_euler_dissipation_j": energy.backward_euler_dissipation_j,
                    "viscous_power_w": energy.viscous_power_w,
                    "convection_power_w": energy.convection_power_w,
                    "pressure_power_w": energy.pressure_power_w,
                    "body_force_power_w": energy.body_force_power_w,
                    "traction_power_w": energy.traction_power_w,
                    "momentum_residual_power_w": energy.momentum_residual_power_w,
                    "fluid_energy_residual_j": energy.energy_residual_j,
                    "port_relative_volumes_m3": record.port_relative_volumes_m3,
                    "port_pressures_pa": record.port_pressures_pa,
                })
            );
        }
        if trace_state {
            if observed_steps == 1 {
                let mesh = model.mesh();
                let cell_nodes: Vec<_> = (0..mesh.cells().len())
                    .map(|i| model.cell_velocity_nodes(i))
                    .collect::<Option<_>>()
                    .ok_or(hemo_core::Error::InvalidInput("trace cell nodes"))?;
                let faces: Vec<_> = mesh
                    .boundary_faces()
                    .iter()
                    .map(|face| {
                        json!({"vertices":face.vertices(),"area":face.area_m2(),"normal":face.outward_normal()})
                    })
                    .collect();
                eprintln!(
                    "provisional mesh {}",
                    json!({"cells":mesh.cells(),"cell_nodes":cell_nodes,
                        "boundary_faces":faces,"traction_faces":model.traction_faces(),"kinetic_pressure_faces":model.kinetic_pressure_faces(),
                        "rho":model.density_kg_m3(),"mu":model.dynamic_viscosity_pa_s(),
                        "viscous_form":if form == ViscousForm::SymmetricGradient {"symmetric_gradient"} else {"vector_laplacian"},
                        "time_scheme":"backward_euler","body_force":body_force})
                );
            }
            let trace_vertices: Vec<_> = fsi
                .endpoint_mesh()
                .vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect();
            eprintln!(
                "provisional frame {}",
                json!({"step":observed_steps,"time_s":record.time_s,"dt_s":record.dt_s,
                    "vertices_m":trace_vertices,"velocity_m_s":fsi.velocity_m_s(),
                    "mesh_vertex_velocity_m_s":fsi.endpoint_mesh_velocity_m_s(),
                    "pressure_pa":fsi.pressure_pa(),"momentum_residual_n":fsi.stage_momentum_residual_n(),
                    "port_pressure_pa":fsi.endpoint_port_pressure_pa(),
                    "port_traction_offsets_pa":fsi.endpoint_port_traction_offsets_pa()})
            );
        }
        let vertices: Vec<_> = fsi
            .endpoint_mesh()
            .vertices_m()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        Ok((
            shear,
            vertices,
            fsi.velocity_m_s().to_vec(),
            fsi.pressure_pa().to_vec(),
            fsi.endpoint_mesh_velocity_m_s().to_vec(),
            fsi.stage_momentum_residual_n().to_vec(),
            fsi.endpoint_port_pressure_pa().to_vec(),
            fsi.endpoint_port_traction_offsets_pa().map(|x| x.to_vec()),
            circulation.volumes_m3().to_vec(),
            circulation.network().segments().iter().map(|segment| {
                let vessel=segment.vessel();
                json!({"length_m":vessel.tube().length().value,"cell_areas_m2":vessel.cells().map(|c|c.area.value).collect::<Vec<_>>()})
            }).collect::<Vec<_>>(),
        ))
    };
    let mut retry_history = Vec::new();
    let (r, observed) = if retry {
        // The first prescribed step is not retryable because no owned Run
        // exists yet. Later steps use the owned, budgeted continuation API.
        let (mut current, mut observed) = tetra_p2_fsi_circulation::run_observed(
            old,
            &step_inputs[..1],
            &options,
            step_budget,
            run_budget,
            &mut observe,
            || false,
        )?;
        let mut old_offsets = offsets[1].clone();
        let mut dt = input.dt_s;
        let minimum_dt = input.dt_s / 64.;
        loop {
            let time = current.fsi().solid().time_s();
            let remaining = duration - time;
            if remaining <= 1e-14 {
                break;
            }
            let attempted_dt = dt.min(remaining);
            let endpoint_time = time + attempted_dt;
            let fraction = (endpoint_time / duration).min(1.);
            let endpoint_offsets = profile(
                0.05 * if preloaded {
                    1. + 0.5 * fraction
                } else {
                    fraction
                },
            );
            let trial = Inputs {
                dt_s: attempted_dt,
                port_traction_offsets: traction_profile.then_some(
                    tetra_p2_fsi::PortTractionOffsets {
                        old_pa: &old_offsets,
                        endpoint_pa: &endpoint_offsets,
                    },
                ),
                ..input
            };
            match tetra_p2_fsi_circulation::attempt_continue_observed(
                current,
                &interface,
                trial,
                &options,
                step_budget,
                &mut observe,
                || false,
            ) {
                tetra_p2_fsi_circulation::ContinuationAttempt::Advanced { run, observations } => {
                    current = run;
                    observed.extend(observations);
                    old_offsets = endpoint_offsets;
                }
                tetra_p2_fsi_circulation::ContinuationAttempt::Rejected {
                    run,
                    error,
                    reservation_charged,
                } => {
                    eprintln!(
                        "retry rejected at {time:.9} s, dt={attempted_dt:.9} s, charged={reservation_charged}, error={error}"
                    );
                    eprintln!(
                        "retry work: measured FSI={}, reserved FSI={}, measured network steps={}, reserved network steps={}, measured sparse={}, reserved sparse={}",
                        run.usage().fsi_evaluations,
                        run.retry_reservations().fsi_evaluations,
                        run.usage().network_steps,
                        run.retry_reservations().network_steps,
                        run.usage().admitted_sparse_work,
                        run.retry_reservations().admitted_sparse_work
                    );
                    retry_history.push(json!({"time_s":time,"attempted_dt_s":attempted_dt,"reservation_charged":reservation_charged,"error":error.to_string(),
                        "reserved_fsi_evaluations":run.retry_reservations().fsi_evaluations,"reserved_sparse_work":run.retry_reservations().admitted_sparse_work}));
                    current = run;
                    let smaller = attempted_dt * 0.5;
                    if !reservation_charged
                        || !recoverable_step_error(&error)
                        || retry_history.len() > 64
                        || smaller < minimum_dt
                    {
                        return Err(error.into());
                    }
                    dt = smaller;
                }
            }
        }
        (current, observed)
    } else if split {
        let cut = steps / 2;
        let (first, mut observed) = tetra_p2_fsi_circulation::run_observed(
            old,
            &step_inputs[..cut],
            &options,
            step_budget,
            run_budget,
            &mut observe,
            || false,
        )?;
        let (second, rest) = tetra_p2_fsi_circulation::continue_run_observed(
            &first,
            &interface,
            &step_inputs[cut..],
            &options,
            step_budget,
            &mut observe,
            || false,
        )?;
        observed.extend(rest);
        (second, observed)
    } else {
        tetra_p2_fsi_circulation::run_observed(
            old,
            &step_inputs,
            &options,
            step_budget,
            run_budget,
            &mut observe,
            || false,
        )?
    };
    let final_shear = &observed.last().expect("nonempty run").0;
    let shear_history = wall_shear_history(
        &[&initial_shear, final_shear],
        initial_shear.samples().len() * 2,
        || false,
    )?;
    let shear_samples: Vec<_> = initial_shear.samples().iter().zip(final_shear.samples())
        .zip(shear_history.iter()).map(|((initial, final_), history)| json!({
            "face":initial.face,"barycentric":initial.barycentric,
            "initial_position_m":initial.position_m,"final_position_m":final_.position_m,
            "initial_area_weight_m2":initial.area_weight_m2,"final_area_weight_m2":final_.area_weight_m2,
            "initial_gradient_per_s":initial.velocity_gradient_per_second,"final_gradient_per_s":final_.velocity_gradient_per_second,
            "initial_shear_pa":initial.fluid_on_wall_tangential_traction_pa,
            "final_shear_pa":final_.fluid_on_wall_tangential_traction_pa,
            "sampled_tawss_pa":history.metrics.time_averaged_wss_pa,
            "sampled_osi":history.metrics.oscillatory_shear_index,
            "sampled_peak_pa":history.metrics.peak_wss_pa
        })).collect();
    let frames: Vec<_> = std::iter::once(&initial_shear)
        .chain(observed.iter().map(|v| &v.0))
        .collect();
    let history = wall_shear_history(
        &frames,
        initial_shear.samples().len() * frames.len(),
        || false,
    )?;
    let history_metrics: Vec<_> = history
        .iter()
        .map(|v| {
            json!({
                "face":v.face,"barycentric":v.barycentric,"tawss_pa":v.metrics.time_averaged_wss_pa,
                "osi":v.metrics.oscillatory_shear_index,"sampled_peak_pa":v.metrics.peak_wss_pa
            })
        })
        .collect();
    let mut history_frames = vec![json!({"time_s":initial_shear.time_s(),
        "vertices_m":current_fluid.vertices_m().iter().map(|p| [p.x,p.y,p.z]).collect::<Vec<_>>(),
        "velocity_m_s":initial_fluid.velocity_m_s(),
        "shear_pa":initial_shear.samples().iter().map(|s| s.fluid_on_wall_tangential_traction_pa).collect::<Vec<_>>()})];
    history_frames.extend(observed.iter().map(|(frame, vertices, velocity, pressure, mesh_velocity, residual, port_pressure, extra, circuit_volumes, network_segments)| json!({
        "time_s":frame.time_s(),"vertices_m":vertices,"velocity_m_s":velocity,
        "pressure_pa":pressure,"mesh_vertex_velocity_m_s":mesh_velocity,"momentum_residual_n":residual,
        "port_pressure_pa":port_pressure,"port_traction_offsets_pa":extra,
        "circuit_volumes_m3":circuit_volumes,"network_segments":network_segments,
        "shear_pa":frame.samples().iter().map(|s| s.fluid_on_wall_tangential_traction_pa).collect::<Vec<_>>()
    })));
    let faces: Vec<_> = current_fluid
        .boundary_faces()
        .iter()
        .map(|f| json!({"vertices":f.vertices(),"normal":f.outward_normal(),"area":f.area_m2()}))
        .collect();
    let cells: Vec<_> = (0..fluid.cells().len())
        .map(|i| model.cell_velocity_nodes(i).unwrap())
        .collect();
    let vertices: Vec<_> = current_fluid
        .vertices_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let reference_vertices: Vec<_> = fluid.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
    let solid_vertices: Vec<_> = solid.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
    let solid_faces: Vec<_> = solid
        .boundary_faces()
        .iter()
        .map(|f| f.vertices())
        .collect();
    let interface_mapping: Vec<_> = interface
        .faces()
        .iter()
        .map(|m| {
            json!({"fluid_face":m.fluid_face,
        "structural_face":m.structural_face,"weights":m.structural_weights_at_fluid_vertices})
        })
        .collect();
    let chamber = match circulation_for_run.circuit().compartments()[0].pressure_law {
        hemo_solver_0d::circuit::PressureLaw::Chamber { elastance } => elastance,
        _ => return Err("expected chamber law".into()),
    };
    let pressure_traction: Vec<_> = selected
        .iter()
        .zip(&face_pressure)
        .map(|(&i, &p)| {
            current_fluid.boundary_faces()[i]
                .outward_normal()
                .map(|n| -p * n)
        })
        .collect();
    let traction = if preloaded {
        json!(
            pressure_traction
                .iter()
                .zip(&initial_offsets)
                .map(|(p, offsets)| offsets
                    .map(|v| std::array::from_fn::<_, 3, _>(|axis| p[axis] + v[axis])))
                .collect::<Vec<_>>()
        )
    } else {
        json!(pressure_traction)
    };
    let rows:Vec<_>=r.steps().iter().map(|s|json!({"time_s":s.time_s,"dt_s":s.dt_s,"port_pressures_pa":s.port_pressures_pa,
       "port_relative_volumes_m3":s.port_relative_volumes_m3,"source_start_m3_s":s.port_source_start_m3_s,"source_end_m3_s":s.port_source_end_m3_s,
       "maximum_pressure_residual_pa":s.maximum_pressure_residual_pa,"cumulative_volume_change_m3":s.cumulative_volume_change_m3,
       "fsi_volume_error_m3":s.fsi.port_volume_balance_error_m3,"energy_balance_residual_j":s.fsi.energy.balance_residual_j,
       "fsi_iterations":s.fsi.iterations,"fsi_displacement_residual_m":s.fsi.displacement_residual_m,
       "fsi_relaxation_updates":s.fsi.relaxation_updates,"fsi_aitken_updates":s.fsi.aitken_updates,
       "fsi_dense_fallback_solves":s.fsi.dense_fallback_solves,
       "fsi_newton_line_search_backtracks":s.fsi.newton_line_search_backtracks,
       "fsi_newton_picard_fallbacks":s.fsi.newton_picard_fallbacks,
       "pressure_nonlinear_backtracks":s.pressure_nonlinear_backtracks,
       "fsi_last_relaxation_factor":s.fsi.last_relaxation_factor,
       "fsi_endpoint_wall_velocity_mismatch_m_s":s.fsi.endpoint_wall_velocity_mismatch_m_s,
       "fluid_relative_algebraic_residual":s.fsi.fluid.relative_algebraic_residual,
       "nonlinear_solves":s.fsi.fluid.solves,"nonlinear_defect_n":s.fsi.fluid.nonlinear_defect_n,"nonlinear_scale_n":s.fsi.fluid.nonlinear_scale_n,"newton_picard_fallbacks":s.fsi.fluid.newton_picard_fallbacks,
       "network_steps":s.network_steps,"network_evaluations":s.network_evaluations,"fsi_evaluations":s.fsi_evaluations})).collect();
    let active_connections: Vec<_> = circulation_for_run
        .circuit()
        .connections()
        .iter()
        .map(|c| [c.from, c.to])
        .collect();
    let network_segments: Vec<_> = circulation_for_run
        .network()
        .segments()
        .iter()
        .map(|s| {
            json!({"id":s.id(),
        "start_node":s.start_node(),"end_node":s.end_node(),
        "open":!matches!(s.restriction(),hemo_core::boundary::FlowRestriction::Closed)})
        })
        .collect();
    let network_bindings: Vec<_> = circulation_for_run
        .port_connections()
        .map(|p| json!({"network_node":p.network_node,"compartment":p.compartment}))
        .collect();
    let steady_stokes_metadata = flow_equilibrium.as_ref().filter(|_| !nonlinear_flow).map(|e|json!({"sparse_work":e.sparse_work(),"weak_divergence_m3_s":e.fluid_diagnostics().maximum_weak_divergence_m3_s,"boundary_flux_m3_s":e.fluid_diagnostics().boundary_flux_m3_s}));
    let steady_ns_metadata = flow_equilibrium.as_ref().filter(|_| nonlinear_flow).map(|e|json!({"sparse_work":e.sparse_work(),"weak_divergence_m3_s":e.fluid_diagnostics().maximum_weak_divergence_m3_s,"boundary_flux_m3_s":e.fluid_diagnostics().boundary_flux_m3_s,"nonlinear_solves":e.fluid_diagnostics().solves,"nonlinear_maximum_solves":nonlinear_options.maximum_solves,"nonlinear_defect_n":e.fluid_diagnostics().nonlinear_defect_n,"nonlinear_scale_n":e.fluid_diagnostics().nonlinear_scale_n,"nonlinear_absolute_tolerance_n":nonlinear_options.absolute_defect_n,"nonlinear_relative_tolerance":nonlinear_options.relative_defect}));
    let initial_network_storage: Vec<_> = circulation_for_run.network().segments().iter().map(|segment| {
        let vessel=segment.vessel();
        json!({"length_m":vessel.tube().length().value,"cell_areas_m2":vessel.cells().map(|cell|cell.area.value).collect::<Vec<_>>()})
    }).collect();
    let final_network_storage: Vec<_> = r.circulation().network().segments().iter().map(|segment| {
        let vessel=segment.vessel();
        json!({"length_m":vessel.tube().length().value,"cell_areas_m2":vessel.cells().map(|cell|cell.area.value).collect::<Vec<_>>()})
    }).collect();
    let final_fluid_vertices: Vec<_> = r
        .fsi()
        .endpoint_mesh()
        .vertices_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let volume_balance_metadata = volume_balance.as_ref().map(|balance|json!({
        "target_total_m3":reference_total_volume.value,"external_volume_m3":external_volume_m3,
        "donor_compartment":2,"protected_compartments":port_compartments,
        "compartment_adjustment_m3":balance.compartment_adjustment.value,
        "combined_residual_m3":balance.combined_residual.value,"tolerance_m3":1e-17,
        "prebalance_circuit_volumes_m3":circulation.volumes_m3(),"prebalance_circuit_pressures_pa":circuit_pressures,
        "network_segments":initial_network_storage
    }));
    let mut data = json!({"schema":"tetra-p2-fsi-cardiac-startup-v1","kind":"synthetic 3D segment with 1D vessel and 0D cardiac circuit; not anatomical",
        "topology":{"mode":mode,"original_0d_connections":original_connections,"active_0d_connections":active_connections,
            "zero_dimensional_components":circulation_for_run.circuit().connected_component_count(),
            "one_dimensional_segments":network_segments,"one_dimensional_bindings":network_bindings,
            "three_dimensional_compartments":port_compartments,"declared_external_links":circulation_for_run.external_links(),
            "standalone_advance_rejected":standalone_rejected},
        "initial":{"vertices":vertices,"reference_vertices":reference_vertices,"cells":fluid.cells(),"cell_nodes":cells,"boundary_faces":faces,"traction_faces":selected,"kinetic_pressure_faces":model.kinetic_pressure_faces(),
            "traction":traction,"traction_offsets_pa":preloaded.then_some(&initial_offsets),"pressure":pressure,"velocity":initial_fluid.velocity_m_s(),"initial_velocity":initial_fluid.velocity_m_s(),"mesh_velocity":zero,"body_force":body_force,
            "momentum_residual_n":residual,"boundary_nodes":model.boundary_nodes(),"rho":1060.,"mu":0.004,"viscous_form":if form == ViscousForm::SymmetricGradient { "symmetric_gradient" } else { "vector_laplacian" },"dt":input.dt_s,
            "circuit_pressure_pa":actual_circuit_pressures,"circuit_volumes_m3":circulation_for_run.volumes_m3(),
            "reference_circuit_volumes_m3":reference_circuit_volumes,
            "initial_volume_balance":volume_balance_metadata,
            "solid_vertices":solid_vertices,"solid_boundary_faces":solid_faces,"interface_mapping":interface_mapping,
            "interface_nodes":reaction.fluid_nodes,"interface_force_n":reaction.fluid_on_structure_n,
            "solid_force_n":reaction.structural_force_n,"initial_solid_displacement_m":solid_displacement,
            "solid_cells":solid.cells(),"solid_fixed_dofs":fixed.iter().map(|x| [x.vertex,x.axis]).collect::<Vec<_>>(),
            "solid_material":{"young_modulus_pa":1e6,"poisson_ratio":0.3},
            "initial_solid_acceleration_m_s2":initial_solid.acceleration_m_s2(),
            "hydrostatic_equilibrium_iterations":equilibrium.as_ref().map(|e| e.iterations()).or_else(||flow_equilibrium.as_ref().filter(|_| !nonlinear_flow).map(|e|e.iterations())),
            "steady_fsi_initialization_iterations":flow_equilibrium.as_ref().map(|e|e.iterations()),
            "steady_stokes_initialization":steady_stokes_metadata,
            "steady_navier_stokes_initialization":steady_ns_metadata},
        "held_load_restart":held_load_restart,"batch_partition":if retry {vec![1; r.steps().len()]} else if split {vec![steps / 2, steps - steps / 2]} else {vec![steps]},
        "retry":{"enabled":retry,"minimum_dt_s":if retry {Some(input.dt_s / 64.)} else {None},"rejections":retry_history,
            "per_attempt":{"fsi_evaluations":options.maximum_fsi_evaluations,"network_evaluations":options.maximum_fsi_evaluations.min(options.coupling.maximum_network_evaluations),
                "network_steps":step_budget.maximum_steps,"network_attempts":step_budget.maximum_attempts,
                "admitted_sparse_work":options.maximum_fsi_evaluations as u64 * options.fsi.maximum_sparse_work,
                "admitted_structural_cell_applications":options.maximum_fsi_evaluations as u64 * options.fsi.maximum_structural_cell_applications,
                "admitted_harmonic_cell_applications":options.maximum_fsi_evaluations as u64 * options.fsi.maximum_harmonic_cell_applications,
                "admitted_jacobian_subintervals":options.maximum_fsi_evaluations as u64 * options.fsi.maximum_total_jacobian_subintervals},
            "reservations":{"fsi_evaluations":r.retry_reservations().fsi_evaluations,"network_evaluations":r.retry_reservations().network_evaluations,
                "network_steps":r.retry_reservations().network_steps,"network_attempts":r.retry_reservations().network_attempts,
                "admitted_sparse_work":r.retry_reservations().admitted_sparse_work,"admitted_structural_cell_applications":r.retry_reservations().admitted_structural_cell_applications,
                "admitted_harmonic_cell_applications":r.retry_reservations().admitted_harmonic_cell_applications,"admitted_jacobian_subintervals":r.retry_reservations().admitted_jacobian_subintervals}},
        "fsi_tolerances":{"profile":if tight_fsi {"tight"} else {"standard"},
            "absolute_displacement_m":options.fsi.absolute_displacement_tolerance_m,
            "relative_displacement":options.fsi.relative_displacement_tolerance,
            "wall_velocity_m_s":options.fsi.absolute_interface_velocity_tolerance_m_s},
        "fsi_relaxation":{"strategy":if aitken {"aitken"} else {"fixed"},"initial":options.fsi.relaxation,
            "minimum":if aitken {Some(0.1)} else {None},"maximum":if aitken {Some(1.)} else {None}},
        "linear_solver":{"restart":model.options().sparse.restart,"maximum_iterations":model.options().sparse.maximum_iterations,"maximum_dense_fallback_dimension":model.options().sparse.maximum_dense_fallback_dimension,
            "relative_residual_tolerance":model.options().sparse.relative_residual_tolerance},
        "pressure_boundary":{"kinetic_pressure_faces":model.kinetic_pressure_faces(),"kinetic_traction":"rho * |u_stage|^2 * n / 2","scope":"explicit selected faces; no continuum energy or clinical validation"},
        "nonlinear_solver":{"method":if newton_search {"newton-line-search"} else if newton {"newton"} else {"picard"},"maximum_solves":nonlinear_options.maximum_solves,"relaxation":nonlinear_options.relaxation,
            "absolute_defect_n":nonlinear_options.absolute_defect_n,"relative_defect":nonlinear_options.relative_defect},
        "run_ledger":{"initial_circulation_volume_m3":r.initial_volumes_m3().0,
            "initial_fluid_volume_m3":r.initial_volumes_m3().1,
            "maximum_steps":r.budget().maximum_steps,"maximum_fsi_evaluations":r.budget().maximum_fsi_evaluations,
            "maximum_network_evaluations":r.budget().maximum_network_evaluations,
            "maximum_network_steps":r.budget().maximum_network_steps,"maximum_network_attempts":r.budget().maximum_network_attempts,
            "maximum_sparse_work":r.budget().maximum_sparse_work,"maximum_structural_cell_applications":r.budget().maximum_structural_cell_applications,
            "maximum_harmonic_cell_applications":r.budget().maximum_harmonic_cell_applications,"maximum_jacobian_subintervals":r.budget().maximum_jacobian_subintervals,
            "maximum_cumulative_volume_error_m3":r.budget().maximum_cumulative_volume_error_m3},
        "wall_shear":{"scope":"selected fluid-structure interface, symmetric Cauchy stress, world-frame vectors; history samples at initial and every accepted step","samples":shear_samples,
            "history_frames":history_frames,"history_metrics":history_metrics},
        "port_traction_offsets":{"active":traction_profile,"world_frame":true,"initial_pa":if traction_profile {Some(&offsets[0])} else {None}},
        "steps":rows,"final":{"time_s":r.fsi().solid().time_s(),"fluid_vertices_m":final_fluid_vertices,"network_segments":final_network_storage,"fluid_velocity_m_s":r.fsi().velocity_m_s(),
           "fluid_pressure_pa":r.fsi().pressure_pa(),"solid_displacement_m":r.fsi().solid().displacement_m(),
           "solid_velocity_m_s":r.fsi().solid().velocity_m_s(),"circuit_volumes_m3":r.circulation().volumes_m3(),
           "circuit_pressures_pa":r.circulation().pressures()?.iter().map(|p|p.value).collect::<Vec<_>>()},
        "limits":{"pressure_tolerance_pa":options.coupling.pressure_tolerance_pa,"step_volume_tolerance_m3":options.coupling.volume_tolerance_m3,
             "cumulative_volume_tolerance_m3":run_budget.maximum_cumulative_volume_error_m3},
        "cardiac_elastance":{"minimum_pa_per_m3":chamber.minimum_pa_per_m3,"maximum_pa_per_m3":chamber.maximum_pa_per_m3,
            "period_s":chamber.period.value,"active_fraction":chamber.active_fraction,"phase":chamber.phase,
            "initial_pa_per_m3":chamber.at(0.),"final_pa_per_m3":chamber.at(r.fsi().solid().time_s())},
        "usage":{"fsi_evaluations":r.usage().fsi_evaluations,"network_evaluations":r.usage().network_evaluations,
                 "network_steps":r.usage().network_steps,"network_attempts":r.usage().network_attempts,
                 "admitted_sparse_work":r.usage().admitted_sparse_work,"maximum_admitted_sparse_work":run_budget.maximum_sparse_work,
                 "admitted_structural_cell_applications":r.usage().admitted_structural_cell_applications,"admitted_harmonic_cell_applications":r.usage().admitted_harmonic_cell_applications,
                 "admitted_jacobian_subintervals":r.usage().admitted_jacobian_subintervals,
                 "per_fsi_evaluation_sparse_work_bound":options.fsi.maximum_sparse_work},
        "limitations":["Synthetic 0D–1D heart; 3D domain is not an anatomical chamber or vessel.",
            if nonlinear_flow { "The 3D fluid starts in a steady nonlinear Navier–Stokes state with a 1 Pa pressure difference and no body force; the solid starts in static equilibrium." } else if flow_start { "The 3D fluid starts in a steady Stokes state with a 1 Pa pressure difference and no body force; the solid starts in static equilibrium. Convection is neglected." } else if mode == "replacement-equilibrium" { "The 3D fluid starts at rest with equal pulmonary pressures and no body force; the solid starts in a numerically computed hydrostatic equilibrium." } else if mode == "replacement-rest" { "The 3D fluid starts at rest with equal pulmonary pressures and no body force; the solid starts undeformed under the transferred pressure load." } else { "A fixed artificial body force balances the initial pressure gradient; solid starts undeformed under the transferred pressure load." },
            "Whole-cycle accuracy, patient calibration, spatial convergence and clinical validation are not established."]});
    if fluid_grid != 2 || solid_grid != 1 {
        data["mesh_refinement"] = json!({
            "fluid_subdivisions_per_axis": fluid_grid,
            "solid_subdivisions_per_axis": solid_grid,
            "scope": "Nested interface meshes; no spatial convergence or clinical validity is established."
        });
    }
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[1])?;
    serde_json::to_writer_pretty(file, &data)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{grid, mappings, recoverable_step_error, scaled};
    use hemo_core::Error;
    use hemo_coupling::surface_motion::SurfaceMotion;

    #[test]
    fn supported_nested_grids_map_the_complete_wall() {
        for (fluid_grid, solid_grid) in [(2, 1), (3, 1), (4, 1), (2, 2), (3, 3), (4, 2), (4, 4)] {
            let reference_solid = grid(solid_grid, 1., 0.5);
            let reference_fluid = grid(fluid_grid, 0., 1.);
            let mapping = mappings(&reference_fluid, &reference_solid);
            let fluid = scaled(&reference_fluid, 0.001);
            let solid = scaled(&reference_solid, 0.001);
            let interface =
                SurfaceMotion::new(&fluid, &solid, &mapping, 1e-12, 0.99, || false).unwrap();
            assert_eq!(interface.faces().len(), 2 * fluid_grid * fluid_grid);
        }
    }

    #[test]
    fn retry_recognizes_coupling_nonconvergence_without_masking_other_errors() {
        assert!(recoverable_step_error(&Error::Numerical(
            "FSI coupling did not converge"
        )));
        assert!(recoverable_step_error(&Error::Numerical(
            "P2 Newton line search"
        )));
        assert!(!recoverable_step_error(&Error::Cancelled));
        assert!(!recoverable_step_error(&Error::ResourceLimit(
            "FSI circulation run work"
        )));
        assert!(!recoverable_step_error(&Error::InvalidInput(
            "FSI initial boundary velocity mismatch"
        )));
        assert!(!recoverable_step_error(&Error::Numerical(
            "FSI displacement predictor"
        )));
    }
}
