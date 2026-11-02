//! Verify an unchanged anatomy boundary, allowing conforming facet subdivisions.
//! Source vertices stay exact. Added vertices must form oriented planar partitions
//! of source facets; nearest-triangle lookup only proposes a parent to verify.
use super::*;
use hemo_geom::{HalfEdgeMesh, Point3, SurfaceIndex, Vector3, volume::TetrahedralMesh};

const RELATIVE_TOLERANCE: f64 = 1e-9;

pub(super) struct AnatomyLink {
    pub receipt: Value,
    /// Original surface-facet order, with all admitted descendant boundary faces.
    pub ordered_surface_faces: Vec<Vec<[u32; 3]>>,
}

fn face_key(mut face: [u32; 3]) -> [u32; 3] {
    face.sort_unstable();
    face
}
fn point_key(p: Point3<f64>) -> [u64; 3] {
    [p.x, p.y, p.z].map(|v| if v == 0. { 0 } else { v.to_bits() })
}

struct Facet {
    origin: Point3<f64>,
    ab: Vector3<f64>,
    ac: Vector3<f64>,
    normal: Vector3<f64>,
    normal_squared: f64,
    scale: f64,
    plane_tolerance: f64,
}
impl Facet {
    fn new([a, b, c]: [Point3<f64>; 3]) -> Self {
        let (ab, ac) = (b - a, c - a);
        let normal = ab.cross(&ac);
        let scale = ab.norm().max(ac.norm()).max((c - b).norm());
        let coordinate_scale = [a, b, c]
            .iter()
            .flat_map(|p| p.coords.iter())
            .map(|v| v.abs())
            .fold(scale, f64::max);
        Self {
            origin: a,
            ab,
            ac,
            normal,
            normal_squared: normal.norm_squared(),
            scale,
            plane_tolerance: RELATIVE_TOLERANCE * scale + 128. * f64::EPSILON * coordinate_scale,
        }
    }
    fn barycentric(&self, p: Point3<f64>) -> Result<([f64; 3], f64)> {
        let q = p - self.origin;
        let plane_distance = q.dot(&self.normal).abs() / self.normal_squared.sqrt();
        let u = q.cross(&self.ac).dot(&self.normal) / self.normal_squared;
        let v = self.ab.cross(&q).dot(&self.normal) / self.normal_squared;
        let barycentric = [1. - u - v, u, v];
        if !plane_distance.is_finite()
            || plane_distance > self.plane_tolerance
            || barycentric
                .iter()
                .any(|v| !v.is_finite() || *v < -RELATIVE_TOLERANCE || *v > 1. + RELATIVE_TOLERANCE)
        {
            return Err("volume boundary triangle leaves its source anatomy facet".into());
        }
        Ok((barycentric, plane_distance))
    }
}

/// Positive orientation plus paired interior edges and singly covered parent
/// edges establishes a planar partition. An area total alone cannot exclude an
/// overlapping pair of triangles and a compensating gap.
fn partition(
    parent: [Point3<f64>; 3],
    children: &[[u32; 3]],
    points: &[Point3<f64>],
) -> Result<(f64, f64)> {
    if children.is_empty() {
        return Err("anatomy facet is missing from the volume boundary".into());
    }
    let facet = Facet::new(parent);
    let mut coordinates = HashMap::new();
    let mut edges: HashMap<[u32; 2], (usize, i64, [u32; 2])> = HashMap::new();
    let mut area = 0.;
    let mut compensation = 0.;
    let mut maximum_plane_distance: f64 = 0.;
    for &face in children {
        let [a, b, c] = face.map(|i| points[i as usize]);
        let ratio = (b - a).cross(&(c - a)).dot(&facet.normal) / facet.normal_squared;
        if !ratio.is_finite() || ratio <= 0. {
            return Err(
                "volume boundary subdivision has reversed or degenerate orientation".into(),
            );
        }
        let y = ratio - compensation;
        let sum = area + y;
        compensation = (sum - area) - y;
        area = sum;
        for &id in &face {
            if let std::collections::hash_map::Entry::Vacant(entry) = coordinates.entry(id) {
                let (barycentric, distance) = facet.barycentric(points[id as usize])?;
                maximum_plane_distance = maximum_plane_distance.max(distance);
                entry.insert(barycentric);
            }
        }
        for edge in [[face[0], face[1]], [face[1], face[2]], [face[2], face[0]]] {
            let key = if edge[0] < edge[1] {
                edge
            } else {
                [edge[1], edge[0]]
            };
            let value = edges.entry(key).or_insert((0, 0, edge));
            value.0 += 1;
            value.1 += if edge == key { 1 } else { -1 };
            if value.0 > 2 {
                return Err("volume boundary subdivision has nonmanifold facet edges".into());
            }
        }
    }
    let mut intervals: [Vec<[f64; 2]>; 3] = std::array::from_fn(|_| Vec::new());
    for (_, (count, direction, [from, to])) in edges {
        if count == 2 {
            if direction != 0 {
                return Err(
                    "volume boundary subdivision overlaps or has inconsistent edge orientation"
                        .into(),
                );
            }
            continue;
        }
        let (a, b) = (coordinates[&from], coordinates[&to]);
        // Oriented parent edges 0->1, 1->2, 2->0. The opposite barycentric
        // coordinate is zero and the endpoint parameter increases from 0 to 1.
        let edge = [(2, 1), (0, 2), (1, 0)]
            .iter()
            .position(|&(opposite, _)| {
                a[opposite].abs() <= RELATIVE_TOLERANCE && b[opposite].abs() <= RELATIVE_TOLERANCE
            })
            .ok_or("unpaired subdivision edge lies inside an anatomy facet")?;
        let parameter = [1, 2, 0][edge];
        if b[parameter] <= a[parameter] {
            return Err("anatomy facet outline has reversed subdivision edges".into());
        }
        intervals[edge].push([a[parameter], b[parameter]]);
    }
    for mut ranges in intervals {
        ranges.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut end = 0.;
        for range in ranges {
            if (range[0] - end).abs() > RELATIVE_TOLERANCE {
                return Err("anatomy facet outline has a gap or overlapping intervals".into());
            }
            end = range[1];
        }
        if (end - 1.).abs() > RELATIVE_TOLERANCE {
            return Err("anatomy facet outline is not completely covered".into());
        }
    }
    let area_error = (area - 1.).abs();
    if area_error > RELATIVE_TOLERANCE {
        return Err("subdivision area does not cover its anatomy facet".into());
    }
    Ok((maximum_plane_distance / facet.scale, area_error))
}

pub(super) fn link(surface: &HalfEdgeMesh, mesh: &TetrahedralMesh) -> Result<AnatomyLink> {
    if !surface.is_closed() {
        return Err("anatomy surface must be closed".into());
    }
    let mut positions = HashMap::new();
    for (id, &p) in mesh.vertices_m().iter().enumerate() {
        let id = u32::try_from(id)?;
        if positions.insert(point_key(p), id).is_some() {
            return Err("volume mesh has duplicate physical coordinates".into());
        }
    }
    let mut used = HashSet::new();
    let mapping = surface
        .mesh()
        .vertices()
        .iter()
        .map(|&p| {
            let id = *positions
                .get(&point_key(p))
                .ok_or("volume boundary does not preserve exact anatomy coordinates")?;
            if !used.insert(id) {
                return Err("anatomy surface has duplicate physical coordinates".into());
            }
            Ok(id)
        })
        .collect::<Result<Vec<_>>>()?;
    let mut original_faces = HashMap::new();
    for (index, face) in surface.mesh().triangles().iter().enumerate() {
        if original_faces
            .insert(face_key(face.map(|v| mapping[v as usize])), index)
            .is_some()
        {
            return Err("duplicate anatomy surface facet".into());
        }
    }
    let mut ordered_surface_faces = vec![Vec::new(); original_faces.len()];
    let mut index = None;
    let mut boundary_vertices = HashSet::new();
    let mut exact = 0;
    for face in mesh.boundary_faces() {
        let vertices = face.vertices();
        boundary_vertices.extend(vertices);
        let parent = if let Some(&parent) = original_faces.get(&face_key(vertices)) {
            exact += 1;
            parent
        } else {
            let [a, b, c] = vertices.map(|i| mesh.vertices_m()[i as usize]);
            let centre = a + ((b - a) + (c - a)) / 3.;
            index
                .get_or_insert_with(|| SurfaceIndex::new(surface.mesh()))
                .closest_point(centre)?
                .face
        };
        ordered_surface_faces[parent].push(vertices);
    }
    if used.iter().any(|v| !boundary_vertices.contains(v)) {
        return Err("anatomy vertex is missing from the volume boundary".into());
    }
    let mut maximum_plane_distance_relative: f64 = 0.;
    let mut maximum_area_error: f64 = 0.;
    let mut refined = 0;
    for (source, children) in surface
        .mesh()
        .triangles()
        .iter()
        .zip(&ordered_surface_faces)
    {
        let original = face_key(source.map(|i| mapping[i as usize]));
        if children.len() == 1 && face_key(children[0]) == original {
            // The strict path still verifies winding, without rebuilding a
            // three-edge partition for every unchanged source triangle.
            let [a, b, c] = source.map(|i| surface.mesh().vertices()[i as usize]);
            let [p, q, r] = children[0].map(|i| mesh.vertices_m()[i as usize]);
            if (b - a).cross(&(c - a)).dot(&(q - p).cross(&(r - p))) <= 0. {
                return Err("volume boundary orientation differs from anatomy".into());
            }
            continue;
        }
        let (plane, area) = partition(
            source.map(|i| surface.mesh().vertices()[i as usize]),
            children,
            mesh.vertices_m(),
        )?;
        maximum_plane_distance_relative = maximum_plane_distance_relative.max(plane);
        maximum_area_error = maximum_area_error.max(area);
        refined += 1;
    }
    let surface_volume = surface.signed_volume_m3()?;
    let mut volume = 0.;
    let mut correction = 0.;
    for cell in mesh.cell_geometry() {
        let y = cell.volume_m3() - correction;
        let sum = volume + y;
        correction = (sum - volume) - y;
        volume = sum;
    }
    let relative = (volume - surface_volume).abs() / volume;
    if !surface_volume.is_finite()
        || surface_volume <= 0.
        || !relative.is_finite()
        || relative > 1e-8
    {
        return Err("surface and tetrahedral volume disagree".into());
    }
    Ok(AnatomyLink {
        receipt: json!({"exact_boundary_vertices":mapping.len(),"exact_boundary_facets":exact,"source_surface_facets":ordered_surface_faces.len(),"volume_boundary_facets":mesh.boundary_faces().len(),"refined_surface_facets":refined,"additional_boundary_vertices":boundary_vertices.difference(&used).count(),"coordinate_maximum_difference_m":0,"coordinate_check":"all original source vertices remain bit-identical; zero signs normalized","boundary_subdivision_verified":refined>0,"subdivision_relative_tolerance":RELATIVE_TOLERANCE,"subdivision_maximum_plane_distance_relative":maximum_plane_distance_relative,"subdivision_maximum_relative_area_error":maximum_area_error,"tetrahedral_volume_m3":volume,"surface_volume_m3":surface_volume,"relative_volume_difference":relative,"relative_volume_limit":1e-8,"scope":"original source vertices and oriented per-facet boundary partitions; not nonadjacent-intersection, anatomical or physical certification"}),
        ordered_surface_faces,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_geom::volume::VolumeLimits;

    fn points() -> Vec<Point3<f64>> {
        [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
            .map(|p| Point3::from(p) * 0.01)
            .to_vec()
    }
    fn mesh(points: Vec<Point3<f64>>, cells: Vec<[u32; 4]>) -> TetrahedralMesh {
        TetrahedralMesh::new(points, cells, VolumeLimits::unbounded(), || false).unwrap()
    }
    fn source() -> HalfEdgeMesh {
        HalfEdgeMesh::new(
            mesh(points(), vec![[0, 1, 2, 3]])
                .boundary_surface()
                .unwrap()
                .mesh,
        )
        .unwrap()
    }

    #[test]
    fn edge_subdivision_preserves_source_facets_and_volume() {
        let mut p = points();
        p.push(Point3::new(0.005, 0., 0.));
        let refined = mesh(p, vec![[0, 4, 2, 3], [4, 1, 2, 3]]);
        let linked = link(&source(), &refined).unwrap();
        assert_eq!(linked.receipt["additional_boundary_vertices"], 1);
        assert_eq!(linked.receipt["refined_surface_facets"], 2);
        assert_eq!(linked.receipt["exact_boundary_facets"], 2);
        assert_eq!(linked.receipt["volume_boundary_facets"], 6);
        assert_eq!(linked.receipt["coordinate_maximum_difference_m"], 0);
        assert!(
            linked.receipt["relative_volume_difference"]
                .as_f64()
                .unwrap()
                < 1e-14
        );
    }

    #[test]
    fn face_interior_and_all_new_vertex_triangles_have_verified_parents() {
        let mut p = points();
        p.push(Point3::new(0.01 / 3., 0.01 / 3., 0.));
        let refined = mesh(p, vec![[0, 1, 4, 3], [1, 2, 4, 3], [2, 0, 4, 3]]);
        let linked = link(&source(), &refined).unwrap();
        assert_eq!(linked.receipt["refined_surface_facets"], 1);
        assert_eq!(linked.receipt["volume_boundary_facets"], 6);

        let mut p = points();
        p.extend([
            Point3::new(0.005, 0., 0.),
            Point3::new(0.005, 0.005, 0.),
            Point3::new(0., 0.005, 0.),
        ]);
        let refined = mesh(
            p,
            vec![[0, 4, 6, 3], [4, 1, 5, 3], [6, 5, 2, 3], [4, 5, 6, 3]],
        );
        let linked = link(&source(), &refined).unwrap();
        assert_eq!(linked.receipt["refined_surface_facets"], 4);
        assert_eq!(linked.receipt["additional_boundary_vertices"], 3);
        assert_eq!(linked.receipt["volume_boundary_facets"], 10);
    }

    #[test]
    fn displaced_original_or_added_boundary_vertices_are_rejected() {
        let mut p = points();
        p[1].x += 1e-5;
        assert!(link(&source(), &mesh(p, vec![[0, 1, 2, 3]])).is_err());
        let mut p = points();
        p.push(Point3::new(0.005, 1e-6, 1e-6));
        let refined = mesh(p, vec![[0, 4, 2, 3], [4, 1, 2, 3]]);
        assert!(link(&source(), &refined).is_err());
    }

    #[test]
    fn area_alone_cannot_admit_overlap_gaps_or_reversed_faces() {
        let mut p = points();
        p.push(Point3::new(0.005, 0., 0.));
        let parent = [p[0], p[1], p[2]];
        assert!(partition(parent, &[[0, 4, 2], [4, 1, 2]], &p).is_ok());
        // Duplicated half has the correct total area but the wrong coverage.
        assert!(partition(parent, &[[0, 4, 2], [0, 4, 2]], &p).is_err());
        assert!(partition(parent, &[[0, 4, 2]], &p).is_err());
        assert!(partition(parent, &[[0, 2, 4], [4, 1, 2]], &p).is_err());
        p[4].x = 0.02;
        assert!(partition(parent, &[[0, 4, 2], [4, 1, 2]], &p).is_err());
    }
}
