use hemo_fields::{
    flow_conditions::ProfileNode,
    ports::{BoundaryPartition, BoundaryRole},
};
use hemo_geom::volume::TetrahedralMesh;
use std::collections::BTreeSet;

pub fn roles(mesh: &TetrahedralMesh) -> Vec<BoundaryRole> {
    mesh.boundary_faces()
        .iter()
        .map(|f| {
            let n = f.outward_normal();
            if n[0] < -0.99 {
                BoundaryRole::Port(90)
            } else if n[0] > 0.99 {
                BoundaryRole::Port(7)
            } else if n[1].abs() > 0.99 {
                BoundaryRole::Wall
            } else {
                BoundaryRole::Symmetry
            }
        })
        .collect()
}
pub fn nodes(partition: &BoundaryPartition<'_>, port: u32) -> Vec<ProfileNode> {
    let ids: BTreeSet<_> = partition
        .ports()
        .iter()
        .find(|p| p.id() == port)
        .unwrap()
        .boundary_faces()
        .iter()
        .flat_map(|&f| partition.mesh().boundary_faces()[f as usize].vertices())
        .collect();
    ids.into_iter()
        .map(|vertex| {
            let y = partition.mesh().vertices_m()[vertex as usize].y;
            ProfileNode {
                vertex,
                shape: [1. - (y / 0.002).powi(2), 0., 0.],
            }
        })
        .collect()
}
