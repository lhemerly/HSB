//! Verified image-lattice coordinates for meshing, followed by exact source
//! restoration and the usual physical-space mesh/boundary admission.
use super::*;
use hemo_geom::{HalfEdgeMesh, Point3, Vector3};

const INDEX_TOLERANCE: f64 = 1e-9;
const WORLD_TOLERANCE_M: f64 = 1e-12;

fn key(p: Point3<f64>) -> [u64; 3] {
    [p.x, p.y, p.z].map(|x| if x == 0. { 0 } else { x.to_bits() })
}

pub(super) struct Conditioning {
    origin: Point3<f64>,
    /// Positive-determinant world mapping, in metres per half-voxel unit.
    axes: [Vector3<f64>; 3],
    points: Vec<Point3<f64>>,
    originals: HashMap<[u64; 3], Point3<f64>>,
    pub receipt: Value,
}
impl Conditioning {
    pub fn from_report(report: &Value, surface: &HalfEdgeMesh) -> Result<Option<Self>> {
        let input = &report["input"];
        let axes = input.get("axes_lps_m").or_else(|| input.get("axes_m"));
        let mask = &report["mask"];
        let origin = mask.get("origin_lps_m");
        let dimensions = mask.get("dimensions");
        if axes.is_none() && origin.is_none() && dimensions.is_none() {
            return Ok(None);
        }
        let axes: [[f64; 3]; 3] = serde_json::from_value(
            axes.ok_or("incomplete image-grid conditioning metadata")?
                .clone(),
        )?;
        let origin: [f64; 3] = serde_json::from_value(
            origin
                .ok_or("incomplete image-grid conditioning metadata")?
                .clone(),
        )?;
        let dimensions: [u64; 3] = serde_json::from_value(
            dimensions
                .ok_or("incomplete image-grid conditioning metadata")?
                .clone(),
        )?;
        let origin = Point3::from(origin);
        let axes = axes.map(Vector3::from);
        let determinant = axes[0].dot(&axes[1].cross(&axes[2]));
        if !determinant.is_finite()
            || determinant == 0.
            || axes.iter().any(|a| a.iter().any(|v| !v.is_finite()))
            || origin.iter().any(|v| !v.is_finite())
            || dimensions.iter().any(|&n| n == 0 || n > (1u64 << 52))
        {
            return Err("invalid finite invertible image-grid conditioning affine".into());
        }
        let inverse_rows = [
            axes[1].cross(&axes[2]) / determinant,
            axes[2].cross(&axes[0]) / determinant,
            axes[0].cross(&axes[1]) / determinant,
        ];
        // Reflect one lattice axis for a left-handed source grid. This keeps
        // native and restored cell orientations positive without editing cells.
        let reflection = if determinant < 0. { -1. } else { 1. };
        let world_axes = [axes[0] / 2., axes[1] / 2., axes[2] * (reflection / 2.)];
        let mut points = Vec::with_capacity(surface.mesh().vertices().len());
        let mut originals = HashMap::with_capacity(points.capacity());
        let mut maximum_index_error: f64 = 0.;
        let mut maximum_world_error: f64 = 0.;
        for &p in surface.mesh().vertices() {
            let q = p - origin;
            let index = inverse_rows.map(|row| row.dot(&q));
            let lattice = index.map(|v| (2. * v).round());
            if index.iter().zip(dimensions).any(|(&v, n)| {
                !v.is_finite() || v < -0.5 - INDEX_TOLERANCE || v > n as f64 - 0.5 + INDEX_TOLERANCE
            }) {
                return Err("surface leaves its declared image-grid bounds".into());
            }
            for axis in 0..3 {
                maximum_index_error =
                    maximum_index_error.max((lattice[axis] / 2. - index[axis]).abs());
            }
            let normalized = Point3::new(lattice[0], lattice[1], lattice[2] * reflection);
            let reconstructed = origin
                + world_axes[0] * normalized.x
                + world_axes[1] * normalized.y
                + world_axes[2] * normalized.z;
            if reconstructed.iter().any(|v| !v.is_finite()) {
                return Err("nonfinite image-grid reconstruction".into());
            }
            maximum_world_error = maximum_world_error.max((reconstructed - p).abs().max());
            if maximum_index_error > INDEX_TOLERANCE || maximum_world_error > WORLD_TOLERANCE_M {
                return Err(
                    "source is not a verified half-voxel lattice; no snapping permitted".into(),
                );
            }
            if originals.insert(key(normalized), p).is_some() {
                return Err("duplicate normalized image-grid coordinates".into());
            }
            points.push(normalized);
        }
        Ok(Some(Self {
            origin,
            axes: world_axes,
            points,
            originals,
            receipt: json!({
                "schema":"heart-image-grid-conditioning-v2", "method":"verified_half_voxel_lattice",
                "source_grid_dimensions":dimensions, "world_origin_m":[origin.x,origin.y,origin.z],
                "world_axes_m_per_lattice_unit":world_axes.map(|v|[v.x,v.y,v.z]),
                "lattice_axis_2_reflected":determinant<0.,
                "maximum_index_error_voxels":maximum_index_error,
                "maximum_source_reconstruction_component_error_m":maximum_world_error,
                "index_tolerance_voxels":INDEX_TOLERANCE,"world_tolerance_m":WORLD_TOLERANCE_M,
                "source_vertices":surface.mesh().vertices().len(),
                "metric":"image-grid metric changes Delaunay refinement; physical mesh admission follows restoration",
                "scope":"coordinate conditioning only; no surface repair, smoothing or anatomical inference"
            }),
        }))
    }

    pub fn write_smesh(&self, surface: &HalfEdgeMesh, mut out: impl Write) -> Result<()> {
        writeln!(out, "{} 3 0 0", self.points.len())?;
        for (id, p) in self.points.iter().enumerate() {
            writeln!(out, "{id} {:.0} {:.0} {:.0}", p.x, p.y, p.z)?;
        }
        writeln!(out, "{} 0", surface.mesh().triangles().len())?;
        for face in surface.mesh().triangles() {
            writeln!(out, "3 {} {} {}", face[0], face[1], face[2])?;
        }
        writeln!(out, "0\n0")?;
        out.flush()?;
        Ok(())
    }

    pub fn restore_nodes(&self, native: &[u8]) -> Result<Vec<u8>> {
        let text = std::str::from_utf8(native)?;
        let mut rows = text.lines().filter_map(|line| {
            let row: Vec<_> = line
                .split('#')
                .next()
                .unwrap_or("")
                .split_whitespace()
                .take(6)
                .collect();
            (!row.is_empty()).then_some(row)
        });
        let header = rows.next().ok_or("missing conditioned node header")?;
        if header.len() != 4 || header[1] != "3" || header[2] != "0" {
            return Err("invalid conditioned node header".into());
        }
        let count: usize = header[0].parse()?;
        let markers: usize = header[3].parse()?;
        if count < self.points.len()
            || count > native.len() / 8
            || count > u32::MAX as usize
            || markers > 1
        {
            return Err("invalid conditioned node count or markers".into());
        }
        let mut output = Vec::new();
        writeln!(output, "{count} 3 0 {markers}")?;
        let mut ids = HashSet::new();
        let mut found = HashSet::new();
        for _ in 0..count {
            let row = rows.next().ok_or("truncated conditioned node table")?;
            if row.len() != 4 + markers || !ids.insert(row[0].parse::<u64>()?) {
                return Err("invalid or duplicate conditioned node".into());
            }
            let p = Point3::new(row[1].parse()?, row[2].parse()?, row[3].parse()?);
            let normalized = key(p);
            let world = if let Some(&source) = self.originals.get(&normalized) {
                if !found.insert(normalized) {
                    return Err("duplicate original conditioned node".into());
                }
                source
            } else {
                self.origin + self.axes[0] * p.x + self.axes[1] * p.y + self.axes[2] * p.z
            };
            if p.iter().chain(world.iter()).any(|v| !v.is_finite()) {
                return Err("nonfinite restored node coordinates".into());
            }
            write!(
                output,
                "{} {:.17e} {:.17e} {:.17e}",
                row[0], world.x, world.y, world.z
            )?;
            if markers == 1 {
                let marker: i64 = row[4].parse()?;
                write!(output, " {marker}")?;
            }
            writeln!(output)?;
        }
        if rows.next().is_some() || found.len() != self.originals.len() {
            return Err("conditioned output changed or omitted original source nodes".into());
        }
        Ok(output)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_geom::volume::{TetrahedralMesh, VolumeLimits};

    fn fixture(axes: [[f64; 3]; 3]) -> (Value, HalfEdgeMesh) {
        let origin = Point3::new(-0.2, 0.3, -0.1);
        let vectors = axes.map(Vector3::from);
        let points = vec![
            origin,
            origin + vectors[0],
            origin + vectors[1],
            origin + vectors[2],
        ];
        let mesh = TetrahedralMesh::new(
            points,
            vec![[0, 1, 2, 3]],
            VolumeLimits::unbounded(),
            || false,
        )
        .unwrap();
        let surface = HalfEdgeMesh::new(mesh.boundary_surface().unwrap().mesh).unwrap();
        let report = json!({"input":{"axes_lps_m":axes},"mask":{"origin_lps_m":[origin.x,origin.y,origin.z],"dimensions":[2,2,2]}});
        (report, surface)
    }

    #[test]
    fn oblique_anisotropic_and_reflected_grid_round_trips_preserve_source_bits() {
        for axes in [
            [[0.002, 0., 0.], [0., 0.003, 0.], [0., 0., 0.004]],
            [[0.0012, 0.0016, 0.], [-0.0024, 0.0018, 0.], [0., 0., 0.004]],
            [
                [0.0012, 0.0016, 0.],
                [-0.0024, 0.0018, 0.],
                [0., 0., -0.004],
            ],
            [
                [0.002, 0., 0.],
                [0.0003, 0.003, 0.],
                [0.0001, 0.0002, 0.004],
            ],
        ] {
            let (report, surface) = fixture(axes);
            let grid = Conditioning::from_report(&report, &surface)
                .unwrap()
                .unwrap();
            assert!(grid.axes[0].dot(&grid.axes[1].cross(&grid.axes[2])) > 0.);
            let interior = grid.points[0]
                + ((grid.points[1] - grid.points[0])
                    + (grid.points[2] - grid.points[0])
                    + (grid.points[3] - grid.points[0]))
                    / 4.;
            let mut native = b"5 3 0 1\n".to_vec();
            // Arbitrary row order and unrelated node identifiers are supported.
            for i in [3, 0, 2, 1] {
                let p = grid.points[i];
                writeln!(native, "{} {} {} {} 1", 100 + i, p.x, p.y, p.z).unwrap();
            }
            writeln!(native, "999 {} {} {} 0", interior.x, interior.y, interior.z).unwrap();
            let restored = grid.restore_nodes(&native).unwrap();
            let text = std::str::from_utf8(&restored).unwrap();
            for row in text.lines().skip(1) {
                let fields: Vec<_> = row.split_whitespace().collect();
                let id: usize = fields[0].parse().unwrap();
                let p = Point3::new(
                    fields[1].parse().unwrap(),
                    fields[2].parse().unwrap(),
                    fields[3].parse().unwrap(),
                );
                if id != 999 {
                    assert_eq!(key(p), key(surface.mesh().vertices()[id - 100]));
                } else {
                    let expected = surface.mesh().vertices()[0]
                        + (Vector3::from(axes[0])
                            + Vector3::from(axes[1])
                            + Vector3::from(axes[2]))
                            / 4.;
                    assert!((p - expected).norm() < 1e-15);
                }
            }
            let mut smesh = Vec::new();
            grid.write_smesh(&surface, &mut smesh).unwrap();
            assert!(
                std::str::from_utf8(&smesh)
                    .unwrap()
                    .starts_with("4 3 0 0\n")
            );
        }
    }

    #[test]
    fn nonlattice_incomplete_and_singular_metadata_do_not_silently_snap() {
        let axes = [[0.002, 0., 0.], [0., 0.003, 0.], [0., 0., 0.004]];
        let (report, surface) = fixture(axes);
        let mut bad = report.clone();
        bad["mask"]["origin_lps_m"][0] = json!(-0.20000001);
        assert!(Conditioning::from_report(&bad, &surface).is_err());
        let mut bad = report.clone();
        bad["input"]["axes_lps_m"][0] = json!([0, 0, 0]);
        assert!(Conditioning::from_report(&bad, &surface).is_err());
        let mut bad = report.clone();
        bad["mask"]["dimensions"] = json!([1, 1, 1]);
        assert!(Conditioning::from_report(&bad, &surface).is_err());
        let mut bad = report;
        bad["mask"].as_object_mut().unwrap().remove("origin_lps_m");
        assert!(Conditioning::from_report(&bad, &surface).is_err());
        assert!(
            Conditioning::from_report(&json!({}), &surface)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn omitted_moved_duplicate_and_nonfinite_output_nodes_are_rejected() {
        let (report, surface) = fixture([[0.002, 0., 0.], [0., 0.003, 0.], [0., 0., 0.004]]);
        let grid = Conditioning::from_report(&report, &surface)
            .unwrap()
            .unwrap();
        let native = b"4 3 0 0\n0 0 0 0\n1 2 0 0\n2 0 2 0\n3 0 0 2\n";
        assert!(grid.restore_nodes(native).is_ok());
        for bad in [
            String::from_utf8(native.to_vec())
                .unwrap()
                .replace("3 0 0 2", "3 0 0 2.001"),
            String::from_utf8(native.to_vec())
                .unwrap()
                .replace("3 0 0 2", "3 0 0 0"),
            String::from_utf8(native.to_vec())
                .unwrap()
                .replace("3 0 0 2", "3 0 NaN 2"),
            String::from_utf8(native.to_vec())
                .unwrap()
                .replace("3 0 0 2", "2 0 0 2"),
            "4294967296 3 0 0\n".into(),
        ] {
            assert!(grid.restore_nodes(bad.as_bytes()).is_err());
        }
    }
}
