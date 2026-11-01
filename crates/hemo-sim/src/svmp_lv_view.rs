//! Offline presentation for the fixed upstream passive LV case only.
use super::*;
use hemo_geom::volume::{BoundaryFace, VolumeLimits};
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};

fn decode(
    bytes: &[u8],
    fields: &[PointArrayRequest<'_>],
) -> Result<hemo_io::vtu::TetrahedralSource> {
    Ok(read_tetrahedral(
        bytes,
        fields,
        VtuLimits {
            input_bytes: 1_000_000,
            decoded_bytes: 16_000_000,
            vertices: 1000,
            cells: 5000,
            selected_arrays: 2,
        },
        || false,
    )?)
}

pub(super) fn write(output: &Path, case: &Path, solver_hash: &str) -> Result<Value> {
    let original = bounded_file(&case.join("mesh/mesh-complete.mesh.vtu"), MAX_INPUT)?;
    let admitted = decode(&original, &[])?.into_si(
        1.0,
        VolumeLimits {
            maximum_vertices: 1000,
            maximum_cells: 5000,
            maximum_face_records: 20000,
            ..VolumeLimits::default()
        },
        || false,
    )?;
    let mesh = &admitted.mesh;
    let native_cells = super::svmp_solid::native_cell_order(mesh);
    let mut frames = Vec::new();
    let mut artifacts = Vec::new();
    for step in 1..=5 {
        let relative = format!("case/1-procs/result_{step:03}.vtu");
        let raw = bounded_file(&output.join(&relative), MAX_INPUT)?;
        let source = decode(
            &raw,
            &[PointArrayRequest {
                name: "Displacement",
                components: 3,
            }],
        )?;
        if source.cells() != native_cells
            || source.positions_source_units().len() != mesh.vertices_m().len()
            || source
                .positions_source_units()
                .iter()
                .zip(mesh.vertices_m())
                .any(|(p, q)| *p != [q.x, q.y, q.z])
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
        frames.push(json!({"step":step,"scheduled_time_s":step as f64*0.01,"scheduled_pressure_pa":step as f64*10.0,"displacement_m":displacement.chunks_exact(3).collect::<Vec<_>>(),"maximum_displacement_m":maximum,"p1_jacobian_min":jmin,"p1_jacobian_max":jmax}));
        artifacts.push(json!({"file":relative,"sha256":digest(&raw),"bytes":raw.len()}));
    }
    let data = json!({"schema":"heart-svmultiphysics-lv-view-v1","positions_m":mesh.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"boundary_faces":mesh.boundary_faces().iter().map(BoundaryFace::vertices).collect::<Vec<_>>(),"frames":frames,"vertices":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"solver_sha256":solver_hash,"material":{"young_modulus_pa":10000,"poisson_ratio":0.483333,"density_kg_m3":1000,"type":"isotropic NeoHookean with ST91 dilational penalty"},"scope":"pinned idealized LV five-step startup; scheduled times/pressures from unchanged input; independent benchmark acceptance is separate; no full inflation, cardiac cycle, anatomy or medical validation"});
    write_json(&output.join("deformation.json"), &data)?;
    let encoded = serde_json::to_string(&data)?.replace('<', "\\u003c");
    let html = include_str!("lv.html").replace("__HEART_LV_DATA__", &encoded);
    private_file(&output.join("index.html"))?.write_all(html.as_bytes())?;
    Ok(
        json!({"html_sha256":digest(html.as_bytes()),"deformation_json_sha256":digest(&bounded_file(&output.join("deformation.json"),MAX_INPUT)?),"frames":artifacts,"validation":"finite decoded displacement; unchanged coordinates and declared native local ordering; positive reconstructed P1 Jacobians; independent field/time reference acceptance not evaluated"}),
    )
}
