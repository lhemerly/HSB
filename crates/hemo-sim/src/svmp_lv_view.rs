//! Offline presentation for the pinned passive and active LV cases.
use super::*;
use hemo_geom::volume::{BoundaryFace, VolumeLimits};
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};

fn decode(
    bytes: &[u8],
    fields: &[PointArrayRequest<'_>],
    active: bool,
) -> Result<hemo_io::vtu::TetrahedralSource> {
    Ok(read_tetrahedral(
        bytes,
        fields,
        VtuLimits {
            input_bytes: if active { 3_000_000 } else { 1_000_000 },
            decoded_bytes: 16_000_000,
            vertices: if active { 5000 } else { 1000 },
            cells: if active { 20000 } else { 5000 },
            selected_arrays: 2,
        },
        || false,
    )?)
}

pub(super) fn write(
    output: &Path,
    case: &Path,
    solver_hash: &str,
    inflation: Option<&super::lv_inflation::Parameters>,
) -> Result<Value> {
    write_profile(output, case, solver_hash, inflation, None, None, None)
}

pub(super) fn write_coupled(
    output: &Path,
    case: &Path,
    solver_hash: &str,
    circuit: &Value,
) -> Result<Value> {
    write_profile(output, case, solver_hash, None, Some(circuit), None, None)
}

pub(super) fn write_filling(
    output: &Path,
    case: &Path,
    solver_hash: &str,
    circuit: &Value,
    p: super::lv_coupling::FillingParameters,
) -> Result<Value> {
    write_profile(
        output,
        case,
        solver_hash,
        None,
        Some(circuit),
        Some(p),
        None,
    )
}

pub(super) fn write_contraction(
    output: &Path,
    case: &Path,
    solver_hash: &str,
    p: super::lv_contraction::Parameters,
) -> Result<Value> {
    write_profile(output, case, solver_hash, None, None, None, Some(p))
}

fn write_profile(
    output: &Path,
    case: &Path,
    solver_hash: &str,
    inflation: Option<&super::lv_inflation::Parameters>,
    circuit: Option<&Value>,
    filling: Option<super::lv_coupling::FillingParameters>,
    contraction: Option<super::lv_contraction::Parameters>,
) -> Result<Value> {
    let original = bounded_file(&case.join("mesh/mesh-complete.mesh.vtu"), MAX_INPUT)?;
    let admitted = decode(&original, &[], contraction.is_some())?.into_si(
        1.0,
        VolumeLimits {
            maximum_vertices: if contraction.is_some() { 5000 } else { 1000 },
            maximum_cells: if contraction.is_some() { 20000 } else { 5000 },
            maximum_face_records: if contraction.is_some() { 80000 } else { 20000 },
            ..VolumeLimits::default()
        },
        || false,
    )?;
    let mesh = &admitted.mesh;
    let native_cells = super::svmp_solid::native_cell_order(mesh);
    let cavity = if contraction.is_some() {
        Some(super::lv_cavity::Cavity::read(
            mesh,
            &bounded_file(&case.join("mesh/mesh-surfaces/endo.vtp"), 100_000)?,
        )?)
    } else {
        None
    };
    let initial_cavity_volume = cavity
        .as_ref()
        .map(|c| c.volume(mesh.vertices_m(), &vec![0.; 3 * mesh.vertices_m().len()]))
        .transpose()?;

    let mut frames = Vec::new();
    let mut artifacts = Vec::new();
    let steps = inflation
        .map(|p| p.saved_steps())
        .or_else(|| filling.map(|p| p.saved_steps()))
        .or_else(|| contraction.map(|p| p.saved_steps()))
        .unwrap_or_else(|| (1..=if circuit.is_some() { 3 } else { 5 }).collect());
    let end_step = *steps.last().ok_or("empty LV frame schedule")?;
    let dt = inflation
        .map(|p| p.time_step_s)
        .or_else(|| filling.map(|p| p.time_step_s))
        .or_else(|| contraction.map(|p| p.time_step_s))
        .unwrap_or(0.01);
    let pressure = inflation.map(|p| p.end_pressure_pa).unwrap_or(1000.0);
    let modulus = inflation.map(|p| p.young_modulus_pa).unwrap_or(10000.0);
    for step in steps {
        let relative = format!("case/1-procs/result_{step:03}.vtu");
        let raw = bounded_file(
            &output.join(&relative),
            if contraction.is_some() {
                3_000_000
            } else {
                MAX_INPUT
            },
        )?;
        let source = decode(
            &raw,
            &[PointArrayRequest {
                name: "Displacement",
                components: 3,
            }],
            contraction.is_some(),
        )?;
        if source.cells() != native_cells
            || source.positions_source_units().len() != mesh.vertices_m().len()
            || source
                .positions_source_units()
                .iter()
                .zip(mesh.vertices_m())
                .any(|(p, q)| {
                    *p != if contraction.is_some() {
                        [q.x as f32 as f64, q.y as f32 as f64, q.z as f32 as f64]
                    } else {
                        [q.x, q.y, q.z]
                    }
                })
        {
            return Err("LV output changed pinned mesh coordinates or ordering".into());
        }
        let displacement = source.point_arrays()[0].values();
        let maximum = displacement
            .chunks_exact(3)
            .map(|u| u[0].hypot(u[1]).hypot(u[2]))
            .fold(0.0_f64, f64::max);
        let mut jmin = f64::INFINITY;
        let mut jmax = f64::NEG_INFINITY;
        for (cell, geometry) in mesh.cells().iter().zip(mesh.cell_geometry()) {
            let mut f = [[0.0; 3]; 3];
            for (i, row) in f.iter_mut().enumerate() {
                row[i] = 1.0;
            }
            for (a, &v) in cell.iter().enumerate() {
                let g = geometry.basis_gradients_per_meter()[a];
                for i in 0..3 {
                    for (j, &gradient) in g.iter().enumerate() {
                        f[i][j] += displacement[3 * v as usize + i] * gradient;
                    }
                }
            }
            let determinant = f[0][0] * (f[1][1] * f[2][2] - f[1][2] * f[2][1])
                - f[0][1] * (f[1][0] * f[2][2] - f[1][2] * f[2][0])
                + f[0][2] * (f[1][0] * f[2][1] - f[1][1] * f[2][0]);
            if !determinant.is_finite() || determinant <= 0.0 {
                return Err("LV output has a nonpositive reconstructed P1 Jacobian".into());
            }
            jmin = jmin.min(determinant);
            jmax = jmax.max(determinant);
        }
        let mut frame = json!({"step":step,"scheduled_time_s":step as f64*dt,"displacement_m":displacement.chunks_exact(3).collect::<Vec<_>>(),"maximum_displacement_m":maximum,"p1_jacobian_min":jmin,"p1_jacobian_max":jmax});
        if let Some(cavity) = &cavity {
            frame["cavity_volume_m3"] = json!(cavity.volume(mesh.vertices_m(), displacement)?);
        }
        if contraction.is_some() {
            frame["scheduled_pressure_pa"] = json!(super::lv_contraction::table_value(
                case,
                "pressure.dat",
                step as f64 * dt
            )?);
            frame["active_tension_pa"] = json!(super::lv_contraction::table_value(
                case,
                "LV_stress.dat",
                step as f64 * dt
            )?);
        } else if let Some(c) = circuit {
            frame["pressure_pa"] = c["samples"][step - 1]["lv_pressure_pa"].clone();
            frame["flow_m3_s"] = c["samples"][step - 1]["lv_flow_m3_s"].clone();
        } else {
            frame["scheduled_pressure_pa"] = json!(step as f64 * dt * pressure);
        }
        frames.push(frame);
        artifacts.push(json!({"file":relative,"sha256":digest(&raw),"bytes":raw.len()}));
    }
    let scope = if contraction.is_some() {
        "One-second prescribed-pressure and active-tension experiment on the published idealized LV, with anisotropic Holzapfel-Ogden tissue and Robin support. Loading is deliberately nonphysiological. This is not electrical/circuit coupling, a patient-specific prediction or medical validation."
    } else if filling.is_some() {
        "One-second passive filling through a finite-resistance circuit on idealized LV geometry. Source pressure and resistance are chosen synthetic research parameters. Inspect independent refinement and volume-balance audits. Full cardiac cycles, active tissue, patient-specific and medical use are unvalidated."
    } else if circuit.is_some() {
        "Three native coupled steps cover 0.03 seconds on idealized LV geometry with a pressure source and resistor. Native initial-iteration linear warnings are retained. This is a startup regression; full cycles, coupling convergence and medical use are unvalidated."
    } else if inflation.is_some() {
        "One-second pressure ramp on idealized LV geometry. Modified-duration/material/load experiment; temporal convergence is currently unaccepted; inspect the separate refinement report. Cardiac cycles, anatomy and medical use are unvalidated."
    } else {
        "Five startup steps cover 0.05 seconds on idealized geometry. Full inflation, a cardiac cycle and medical use are unvalidated. Reference-field acceptance is a separate audit."
    };
    let data = json!({"schema":"heart-svmultiphysics-lv-view-v1","scenario":if filling.is_some(){"finite_pressure_filling"}else if circuit.is_some(){"native_circuit_coupling"}else if inflation.is_some(){"one_second_inflation"}else{"reference_startup"},"description":scope,"time_step_s":dt,"positions_m":mesh.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"boundary_faces":mesh.boundary_faces().iter().map(BoundaryFace::vertices).collect::<Vec<_>>(),"frames":frames,"vertices":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"solver_sha256":solver_hash,"circuit":circuit,"experiment":filling,"material":{"young_modulus_pa":modulus,"poisson_ratio":0.483333,"density_kg_m3":1000,"type":"isotropic NeoHookean with ST91 dilational penalty"},"scope":scope});
    let mut data = data;
    if let Some(p) = contraction {
        data["scenario"] = json!("published_active_lv");
        data["cavity"] = json!({"initial_volume_m3":initial_cavity_volume,"basal_ring_vertices":cavity.as_ref().unwrap().ring_vertices(),"method":"Oriented original endocardial faces, closed by a fan through the current basal-ring centroid. The cap moves with the boundary; nonplanar rings use this explicit virtual closure. No independent volume or medical acceptance."});

        let loading_note = if p.loading_profile
            == super::lv_contraction::LoadingProfile::PublishedOde
        {
            " Prescribed loading uses independently checked solutions of the published equations. Independent mechanical accuracy remains under assessment."
        } else {
            " Original upstream loading tables are retained. A confirmed early active-tension error and a failed default displacement comparison remain unresolved for this profile."
        };
        data["description"] = json!(format!("{scope}{loading_note}"));
        data["scope"] = data["description"].clone();
        data["experiment"] = serde_json::to_value(p)?;
        data["material"] = json!({"description":"Modified-anisotropy Holzapfel–Ogden / ST91 · density 1000 kg/m³ · potential viscosity 100 Pa·s · epicardial and basal Robin support","density_kg_m3":1000,"type":"HolzapfelOgden-ModifiedAnisotropy","a_pa":59,"b":8.023,"a4f_pa":18472,"b4f":16.026,"a4s_pa":2481,"b4s":11.12,"afs_pa":216,"bfs":11.436,"bulk_penalty_pa":1e6});
    }
    write_json(&output.join("deformation.json"), &data)?;
    let encoded = serde_json::to_string(&data)?.replace('<', "\\u003c");
    let circuit_html = if let Some(c) = circuit {
        let mut table = String::from(
            "<section><h2>Native 0D circuit / 3D mechanics</h2><p>svZeroDSolver returns endocardial pressure from the LV wall flow and the pressure-source/resistor circuit. This synthetic source uses a large upstream pressure to approximate prescribed flow.</p><table><thead><tr><th>Step end (s)</th><th>Raw time label (s)</th><th>LV pressure (Pa)</th><th>LV flow (m³/s)</th></tr></thead><tbody>",
        );
        for sample in c["samples"]
            .as_array()
            .ok_or("missing native circuit samples")?
        {
            if filling.is_some_and(|p| {
                sample["step"]
                    .as_u64()
                    .is_some_and(|s| !(s as usize).is_multiple_of(p.steps() / 20))
            }) {
                continue;
            }
            table.push_str(&format!(
                "<tr><td>{}</td><td>{}</td><td>{}</td><td>{}</td></tr>",
                sample["state_time_s"],
                sample["native_reported_time_s"],
                sample["lv_pressure_pa"],
                sample["lv_flow_m3_s"]
            ));
        }
        table.push_str("</tbody></table><p>The native writer labels advanced states one step early. The raw table is preserved; displayed step-end times add the declared time step, following the pinned source. All states are retained; longer experiments display twenty samples here.</p><p><a href=\"circuit.json\">Circuit states in SI</a> · <a href=\"case/1-procs/svZeroD_data\">Raw native circuit table</a> · <a href=\"case/svzerod_3Dcoupling.json\">Circuit input</a></p><p class=\"note\">Initial-iteration linear-solver warnings occurred in the observed upstream regression. Inspect the solver log. Final nonlinear residual and reference-field checks are separate from general coupling accuracy.</p></section>");
        if filling.is_some() {
            table=table.replace("This synthetic source uses a large upstream pressure to approximate prescribed flow.","A prescribed pressure source and finite resistance drive passive filling; these parameters are chosen research values.");
            table=table.replace("Initial-iteration linear-solver warnings occurred in the observed upstream regression. Inspect the solver log. Final nonlinear residual and reference-field checks are separate from general coupling accuracy.","Finite-pressure filling requires final nonlinear residuals below the unchanged tolerance and no native linear warnings. Refinement and volume-balance acceptance require independent audits.");
        }
        table
    } else {
        String::new()
    };
    let (pv_html, pv_record) = if contraction.is_some() {
        super::lv_cavity::write_curve(output, &data)?
    } else {
        (String::new(), Value::Null)
    };
    let html = include_str!("lv.html")
        .replace("__HEART_LV_DATA__", &encoded)
        .replace("__HEART_LV_PRESSURE_VOLUME__", &pv_html)
        .replace("__HEART_LV_CIRCUIT__",&circuit_html)
        .replace("__HEART_LV_TITLE__",if contraction.is_some(){"Active left-ventricle contraction"}else if filling.is_some(){"Passive LV filling"}else if circuit.is_some(){"Passive LV / circulation coupling"}else{"Passive left-ventricle inflation"})
        .replace("__HEART_LV_SUBTITLE__",if contraction.is_some(){"Native svMultiPhysics · published anisotropic LV benchmark · prescribed fiber tension and pressure · Robin support."}else if circuit.is_some(){"Native svMultiPhysics + svZeroDSolver · fixed base · endocardial follower pressure from the circuit."}else{"Native svMultiPhysics · isotropic NeoHookean material · fixed base · ramped endocardial follower pressure."})
        .replace("__HEART_LV_TIME_NOTE__",if contraction.is_some(){"Pressure and tension are samples of the supplied loading tables. Native Fourier loading and numerical acceptance are checked separately."}else if circuit.is_some(){"Frame time is the input step end; displayed pressure comes from the printed circuit state."}else{"Frame times and pressures are scheduled values from the pinned input."})
        .replace("__HEART_LV_UNITS__",if contraction.is_some(){"Coordinates and displacement are metres; native velocity is m/s and stress is Pa. Stored coordinates use native Float32 serialization, while deformation gradients use the original admitted mesh."}else{"Coordinates and displacement are metres. This case's raw native velocity is cm/s and raw stress is dyne/cm²; they must be converted explicitly before use in SI calculations."})
        .replace(
            "__HEART_LV_FINAL_RESULT__",
            &format!("case/1-procs/result_{end_step:03}.vtu"),
        );
    private_file(&output.join("index.html"))?.write_all(html.as_bytes())?;
    Ok(
        json!({"html_sha256":digest(html.as_bytes()),"deformation_json_sha256":digest(&bounded_file(&output.join("deformation.json"),if contraction.is_some(){16_000_000}else{5_000_000})?),"frames":artifacts,"pressure_volume":pv_record,"validation":"finite decoded displacement; pinned native coordinate serialization and local ordering; positive reconstructed P1 Jacobians; independent field/time reference acceptance not evaluated"}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    #[ignore = "requires verified public active-LV cache via HEART_ACTIVE_LV_CASE"]
    fn native_active_mesh_and_coordinate_serialization_match() {
        let root = PathBuf::from(env::var_os("HEART_ACTIVE_LV_CASE").expect("set active LV case"));
        let source = decode(
            &fs::read(root.join("mesh/mesh-complete.mesh.vtu")).unwrap(),
            &[],
            true,
        )
        .unwrap();
        let mesh = source
            .into_si(
                1.0,
                VolumeLimits {
                    maximum_vertices: 5000,
                    maximum_cells: 20000,
                    maximum_face_records: 80000,
                    ..VolumeLimits::default()
                },
                || false,
            )
            .unwrap()
            .mesh;
        let cavity = super::super::lv_cavity::Cavity::read(
            &mesh,
            &fs::read(root.join("mesh/mesh-surfaces/endo.vtp")).unwrap(),
        )
        .unwrap();
        let volume = cavity
            .volume(mesh.vertices_m(), &vec![0.; 3 * mesh.vertices_m().len()])
            .unwrap();
        assert!((0.00016..0.00018).contains(&volume));
        eprintln!(
            "Original cavity volume: {volume:.17e} m³, basal ring: {} vertices",
            cavity.ring_vertices()
        );
        let native = decode(&fs::read(root.join("result_001.vtu")).unwrap(), &[], true).unwrap();
        assert_eq!(
            native.cells(),
            super::super::svmp_solid::native_cell_order(&mesh)
        );
        for (p, q) in native
            .positions_source_units()
            .iter()
            .zip(mesh.vertices_m())
        {
            assert_eq!(
                *p,
                [q.x as f32 as f64, q.y as f32 as f64, q.z as f32 as f64]
            );
        }
    }
    #[test]
    #[ignore = "requires completed native run via HEART_ACTIVE_LV_RUN; optional persistent HEART_ACTIVE_LV_RENDER_OUTPUT"]
    fn render_retained_active_native_frames_with_cavity() {
        let source =
            PathBuf::from(env::var_os("HEART_ACTIVE_LV_RUN").expect("set retained active LV run"));
        let native_raw = fs::read(source.join("execution.json")).unwrap();
        let native: Value = serde_json::from_slice(&native_raw).unwrap();
        assert_eq!(native["status"], "completed_unvalidated");
        let dt = native["experiment"]["time_step_s"]
            .as_f64()
            .or_else(|| native["time_step_s"].as_f64())
            .unwrap();
        let profile = native["experiment"]["loading_profile"]
            .as_str()
            .or_else(|| native["loading_profile"].as_str())
            .unwrap_or("upstream");
        let dt_string = std::ffi::OsString::from(dt.to_string());
        let profile_string = std::ffi::OsString::from(profile);
        let formulation_string = std::ffi::OsString::from(
            native["experiment"]["formulation"]
                .as_str()
                .or_else(|| native["formulation"].as_str())
                .unwrap_or("displacement"),
        );
        let p = super::super::lv_contraction::Parameters::parse(&HashMap::from([
            ("--time-step", &dt_string),
            ("--loading-profile", &profile_string),
            ("--formulation", &formulation_string),
        ]))
        .unwrap();
        let temp = tempfile::tempdir().unwrap();
        let out = env::var_os("HEART_ACTIVE_LV_RENDER_OUTPUT")
            .map(PathBuf::from)
            .unwrap_or_else(|| temp.path().join("report"));
        private_dir(&out).unwrap();
        let case = out.join("case");
        private_dir(&case).unwrap();
        let manifest: Value = serde_json::from_slice(p.formulation.manifest()).unwrap();
        let mut files: Vec<_> = manifest["files"]
            .as_object()
            .unwrap()
            .keys()
            .cloned()
            .collect();
        files.extend(
            p.saved_steps()
                .iter()
                .map(|step| format!("1-procs/result_{step:03}.vtu")),
        );
        for relative in files {
            let target = case.join(&relative);
            fs::create_dir_all(target.parent().unwrap()).unwrap();
            fs::copy(source.join("case").join(relative), target).unwrap();
        }
        fs::copy(source.join("solver.log"), out.join("solver.log")).unwrap();
        fs::write(out.join("native-execution.json"), &native_raw).unwrap();
        let presentation =
            write_contraction(&out, &case, native["solver_sha256"].as_str().unwrap(), p).unwrap();
        write_json(&out.join("execution.json"),&json!({"schema":"heart-retained-active-lv-presentation-v1","status":"report_rebuilt_from_retained_native_results","native_execution_sha256":digest(&native_raw),"renderer_sha256":digest(&fs::read(env::current_exe().unwrap()).unwrap()),"presentation":presentation,"scope":"Report generation from twenty retained native frames; no native simulation rerun and no new physical acceptance"})).unwrap();
        let data: Value =
            serde_json::from_slice(&fs::read(out.join("deformation.json")).unwrap()).unwrap();
        assert_eq!(data["frames"].as_array().unwrap().len(), 20);
        assert!(data["cavity"]["initial_volume_m3"].as_f64().unwrap() > 0.);
        assert!(
            data["frames"]
                .as_array()
                .unwrap()
                .iter()
                .all(|f| f["cavity_volume_m3"].as_f64().unwrap() > 0.)
        );
        assert_eq!(
            fs::read_to_string(out.join("pressure-volume.csv"))
                .unwrap()
                .lines()
                .count(),
            22
        );
    }

    #[test]
    #[ignore = "requires retained native 800-step run via HEART_LV_INFLATION_RUN"]
    fn render_retained_native_fine_frames_binds_final_download() {
        let source = PathBuf::from(
            env::var_os("HEART_LV_INFLATION_RUN").expect("set actual native inflation run"),
        );
        let out = tempfile::tempdir().unwrap();
        let case = out.path().join("case");
        let p = super::super::lv_inflation::Parameters {
            time_step_s: 0.00125,
            end_pressure_pa: 1000.0,
            young_modulus_pa: 10000.0,
        };
        let mut files = vec!["mesh/mesh-complete.mesh.vtu".to_string()];
        files.extend(
            p.saved_steps()
                .iter()
                .map(|i| format!("1-procs/result_{i:03}.vtu")),
        );
        for relative in files {
            let target = case.join(&relative);
            fs::create_dir_all(target.parent().unwrap()).unwrap();
            fs::copy(source.join("case").join(relative), target).unwrap();
        }
        let report = write(out.path(), &case, "actual-retained-native-test", Some(&p)).unwrap();
        let html = fs::read_to_string(out.path().join("index.html")).unwrap();
        assert!(html.contains("href=\"case/1-procs/result_800.vtu\""));
        assert!(!html.contains("__HEART_LV_FINAL_RESULT__"));
        assert_eq!(report["html_sha256"], digest(html.as_bytes()));
        let data: Value =
            serde_json::from_slice(&fs::read(out.path().join("deformation.json")).unwrap())
                .unwrap();
        assert_eq!(data["frames"].as_array().unwrap().len(), 20);
        assert_eq!(data["frames"][19]["scheduled_time_s"], 1.0);
    }
}
