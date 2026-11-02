//! Geometric cavity volume with an explicit moving basal-centroid fan closure.
use super::*;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_io::{BufferMeshParser, GeometryUnits, MeshFormat, MeshParser, ParseOptions};
use std::collections::{BTreeMap, BTreeSet};

pub(super) struct Cavity {
    faces: Vec<[u32; 3]>,
    ring: Vec<u32>,
}

fn key(p: &Point3<f64>) -> [u64; 3] {
    [p.x, p.y, p.z].map(|x| if x == 0.0 { 0 } else { x.to_bits() })
}

impl Cavity {
    pub(super) fn read(mesh: &TetrahedralMesh, bytes: &[u8]) -> Result<Self> {
        let surface = BufferMeshParser.parse(
            MeshFormat::Vtp,
            bytes,
            ParseOptions {
                units: GeometryUnits::Metres,
                limits: hemo_io::Limits {
                    input_bytes: 100_000,
                    decoded_bytes: 2_000_000,
                    vertices: 5000,
                    triangles: 10000,
                    ..Default::default()
                },
            },
        )?;
        let ids: BTreeMap<_, _> = mesh
            .vertices_m()
            .iter()
            .enumerate()
            .map(|(i, p)| (key(p), i as u32))
            .collect();
        let local = surface
            .vertices()
            .iter()
            .map(|p| {
                ids.get(&key(p))
                    .copied()
                    .ok_or("endocardial point is not an exact original volume point")
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let boundary: BTreeMap<_, _> = mesh
            .boundary_faces()
            .iter()
            .map(|f| {
                let original = f.vertices();
                let mut sorted = original;
                sorted.sort_unstable();
                (sorted, original)
            })
            .collect();
        let mut faces = Vec::new();
        let mut seen = BTreeSet::new();
        for face in surface.triangles() {
            let mut sorted = face.map(|i| local[i as usize]);
            sorted.sort_unstable();
            if !seen.insert(sorted) {
                return Err("duplicate endocardial face".into());
            }
            let original = boundary
                .get(&sorted)
                .ok_or("endocardium is not a volume boundary")?;
            // The cavity's outward normal points into the surrounding myocardium.
            faces.push([original[0], original[2], original[1]]);
        }
        Self::from_faces(faces)
    }

    fn from_faces(faces: Vec<[u32; 3]>) -> Result<Self> {
        let mut edges: BTreeMap<[u32; 2], Vec<(u32, u32)>> = BTreeMap::new();
        for f in &faces {
            for i in 0..3 {
                let edge = (f[i], f[(i + 1) % 3]);
                let mut sorted = [edge.0, edge.1];
                sorted.sort_unstable();
                edges.entry(sorted).or_default().push(edge);
            }
        }
        let mut next = BTreeMap::new();
        let mut incoming = BTreeSet::new();
        for values in edges.values() {
            match *values.as_slice() {
                [(a, b)] => {
                    if next.insert(a, b).is_some() || !incoming.insert(b) {
                        return Err("branched basal opening".into());
                    }
                }
                [(a, b), (c, d)] if a == d && b == c => {}
                _ => return Err("inconsistent endocardial edge orientation or manifold".into()),
            }
        }
        if !(3..=200).contains(&next.len())
            || next.keys().copied().collect::<BTreeSet<_>>() != incoming
        {
            return Err("expected one bounded basal opening".into());
        }
        let start = *next.keys().next().unwrap();
        let mut current = start;
        let mut ring = Vec::new();
        loop {
            if ring.contains(&current) {
                return Err("multiple basal rings".into());
            }
            ring.push(current);
            current = next[&current];
            if current == start {
                break;
            }
        }
        if ring.len() != next.len() {
            return Err("multiple basal openings".into());
        }
        Ok(Self { faces, ring })
    }

    pub(super) fn volume(&self, positions: &[Point3<f64>], displacement: &[f64]) -> Result<f64> {
        if displacement.len() != 3 * positions.len() || displacement.iter().any(|v| !v.is_finite())
        {
            return Err("invalid cavity displacement".into());
        }
        let deformed = |i: u32| {
            positions[i as usize]
                + hemo_geom::Vector3::new(
                    displacement[3 * i as usize],
                    displacement[3 * i as usize + 1],
                    displacement[3 * i as usize + 2],
                )
        };
        let centre = self
            .ring
            .iter()
            .map(|&i| deformed(i).coords)
            .sum::<hemo_geom::Vector3<f64>>()
            / self.ring.len() as f64;
        // Closing triangles share this moving centroid. Their scalar triple
        // products vanish about it, including for a nonplanar deformed ring.
        let volume = self
            .faces
            .iter()
            .map(|f| {
                let p = f.map(|i| deformed(i).coords - centre);
                p[0].dot(&p[1].cross(&p[2])) / 6.0
            })
            .sum::<f64>();
        if !volume.is_finite() || volume <= 0.0 {
            return Err("nonpositive reconstructed cavity volume".into());
        }
        Ok(volume)
    }

    pub(super) fn ring_vertices(&self) -> usize {
        self.ring.len()
    }
}

pub(super) fn write_curve(output: &Path, data: &Value) -> Result<(String, Value)> {
    let initial = data["cavity"]["initial_volume_m3"]
        .as_f64()
        .ok_or("missing initial cavity volume")?;
    let mut samples = vec![[0., initial, 0.]];
    for f in data["frames"].as_array().ok_or("missing cavity frames")? {
        samples.push([
            f["scheduled_time_s"].as_f64().ok_or("missing time")?,
            f["cavity_volume_m3"]
                .as_f64()
                .ok_or("missing cavity volume")?,
            f["scheduled_pressure_pa"]
                .as_f64()
                .ok_or("missing pressure")?,
        ]);
    }
    let curve = json!({"schema":"heart-active-lv-pressure-volume-v1","samples":samples.iter().map(|s|json!({"time_s":s[0],"cavity_volume_m3":s[1],"prescribed_pressure_pa":s[2]})).collect::<Vec<_>>(),"geometry":data["cavity"],"loading_profile":data["experiment"]["loading_profile"],"scope":"Initial state and twenty displayed frames; pressure-table samples with explicit moving-centroid fan closure. This nonphysiological prescribed-loading path is not a circulation-driven loop, stroke-volume assessment or independent volume/medical validation."});
    write_json(&output.join("pressure-volume.json"), &curve)?;
    let mut csv = String::from("time_s,cavity_volume_m3,prescribed_pressure_pa\n");
    for s in &samples {
        csv.push_str(&format!("{:.17e},{:.17e},{:.17e}\n", s[0], s[1], s[2]));
    }
    private_file(&output.join("pressure-volume.csv"))?.write_all(csv.as_bytes())?;
    let low = samples
        .iter()
        .map(|s| s[1] * 1e6)
        .fold(f64::INFINITY, f64::min);
    let high = samples
        .iter()
        .map(|s| s[1] * 1e6)
        .fold(f64::NEG_INFINITY, f64::max);
    let pad = ((high - low) * 0.05).max(1e-6);
    let left = low - pad;
    let right = high + pad;
    let top = (samples.iter().map(|s| s[2] / 1000.).fold(0., f64::max) * 1.05).max(1e-6);
    let points = samples
        .iter()
        .map(|s| {
            format!(
                "{:.8},{:.8}",
                60. + 480. * (s[1] * 1e6 - left) / (right - left),
                250. - 210. * s[2] / 1000. / top
            )
        })
        .collect::<Vec<_>>()
        .join(" ");
    let html = format!(
        "<section><h2>Prescribed pressure / cavity volume</h2><svg viewBox=\"0 0 600 310\" role=\"img\" aria-label=\"Time-ordered prescribed pressure versus reconstructed cavity volume\" style=\"width:100%;max-height:380px\"><path d=\"M60 40V250H540\" fill=\"none\" stroke=\"#a6bccd\"/><polyline id=\"pv-trace\" points=\"{points}\" fill=\"none\" stroke=\"#47ccca\" stroke-width=\"2\"/><g fill=\"#e4edf5\" font-size=\"13\"><text x=\"250\" y=\"300\">Cavity volume (mL)</text><text x=\"8\" y=\"22\">Prescribed pressure (kPa)</text><text x=\"52\" y=\"273\">{left:.2}</text><text x=\"510\" y=\"273\">{right:.2}</text><text x=\"15\" y=\"45\">{top:.2}</text><text x=\"35\" y=\"254\">0</text></g></svg><p>Sampled volume range: {low:.3}–{high:.3} mL. The path follows time and does not force the endpoints to close. Pressure is sampled from the prescribed table.</p><p>Volume uses the deformed endocardium and a moving fan cap through the basal-ring centroid. This explicit virtual closure also defines the volume for a nonplanar opening. Loading is nonphysiological; independent volume accuracy and medical use remain unvalidated.</p><p><a href=\"pressure-volume.json\">Pressure–volume data</a> · <a href=\"pressure-volume.csv\">Download CSV</a></p></section>"
    );
    Ok((
        html,
        json!({"json_sha256":digest(&bounded_file(&output.join("pressure-volume.json"),100_000)?),"csv_sha256":digest(csv.as_bytes()),"samples":samples.len(),"minimum_sampled_volume_m3":low/1e6,"maximum_sampled_volume_m3":high/1e6}),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn open_cube_volume_is_translation_and_affine_consistent_with_a_moving_cap() {
        let points: Vec<_> = [
            [0., 0., 0.],
            [1., 0., 0.],
            [1., 1., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [1., 0., 1.],
            [1., 1., 1.],
            [0., 1., 1.],
        ]
        .map(|p| Point3::new(p[0], p[1], p[2]))
        .to_vec();
        let faces = vec![
            [0, 2, 1],
            [0, 3, 2],
            [0, 1, 5],
            [0, 5, 4],
            [1, 2, 6],
            [1, 6, 5],
            [2, 3, 7],
            [2, 7, 6],
            [3, 0, 4],
            [3, 4, 7],
        ];
        let cavity = Cavity::from_faces(faces.clone()).unwrap();
        let zero = vec![0.; 24];
        assert!((cavity.volume(&points, &zero).unwrap() - 1.).abs() < 1e-14);
        let affine: Vec<_> = points
            .iter()
            .flat_map(|p| [p.x + 11., 2. * p.y - 9., 3. * p.z + 5.])
            .collect();
        assert!((cavity.volume(&points, &affine).unwrap() - 24.).abs() < 1e-12);
        let mut bent = zero;
        bent[3 * 6 + 2] = 0.2;
        assert!((cavity.volume(&points, &bent).unwrap() - 1.05).abs() < 1e-14);
        let mut broken = faces.clone();
        broken[0].swap(1, 2);
        assert!(Cavity::from_faces(broken).is_err());
        let mut duplicate = faces.clone();
        duplicate.push(faces[0]);
        assert!(Cavity::from_faces(duplicate).is_err());
    }
}
