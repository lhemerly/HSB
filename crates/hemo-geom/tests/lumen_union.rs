#[path = "common/solids.rs"]
mod solids;
use hemo_core::{Error, Result};
use hemo_geom::{csg::*, lumen::*, lumen_union::*, surface_ops::*, *};
fn host() -> LumenSurface {
    let cube = solids::cube(
        Point3::new(-0.001, -0.001, 0.0),
        Point3::new(0.001, 0.001, 0.04),
    );
    let wall = HalfEdgeMesh::new(
        TriangleMesh::new(
            cube.mesh().vertices().to_vec(),
            cube.mesh().triangles()[4..].to_vec(),
        )
        .unwrap(),
    )
    .unwrap();
    LumenSurface::from_surface(&wall, Default::default())
        .unwrap()
        .clip(
            ClipPlane::new(Point3::new(0.0, 0.0, 0.031), Vector3::z()).unwrap(),
            4,
            Default::default(),
        )
        .unwrap()
        .clip(
            ClipPlane::new(Point3::new(0.0, 0.0, 0.0315), Vector3::new(1.0, 0.0, 1.0)).unwrap(),
            5,
            Default::default(),
        )
        .unwrap()
}
#[test]
fn union_wall_preserves_nonplanar_caps_and_allocates_distinct_new_wall_ancestry() {
    let input = host();
    let before = input.solid().mesh().vertices().to_vec();
    let wall = solids::cube(
        Point3::new(0.0005, -0.0005, 0.01),
        Point3::new(0.002, 0.0005, 0.02),
    );
    let output = union_wall(&input, &wall, &Boolmesh, Default::default()).unwrap();
    assert_eq!(output.boundaries.patch_mapping.len(), 2);
    assert!(output.boundaries.maximum_uncovered_area_m2 < 1e-18);
    let maximum = input
        .face_roles()
        .iter()
        .filter_map(|r| {
            if let LumenFace::Wall { source_face } = r {
                Some(source_face)
            } else {
                None
            }
        })
        .max()
        .unwrap();
    let mut new = 0;
    for (r, s) in output.lumen.face_roles().iter().zip(&output.sources) {
        if s.operand == Operand::Right {
            assert!(matches!(r,LumenFace::Wall {source_face} if source_face>maximum));
            new += 1;
        }
    }
    assert!(new > 0);
    assert_eq!(input.solid().mesh().vertices(), before);
    assert!(
        output.lumen.solid().signed_volume_m3().unwrap()
            > input.solid().signed_volume_m3().unwrap()
    );
}

struct PartialCap;
impl MeshBoolean for PartialCap {
    fn compute(
        &self,
        left: &HalfEdgeMesh,
        _: &HalfEdgeMesh,
        _: BooleanOperation,
        _: BooleanOptions,
    ) -> Result<BooleanResult> {
        let tagged = host();
        let cap = tagged
            .face_roles()
            .iter()
            .position(|r| matches!(r, LumenFace::OriginalPort { .. }))
            .unwrap();
        // Preserve a connected half-cap and its geometry, but mislabel one
        // triangle as wall. Patch count alone cannot detect this corruption.
        let wall = tagged
            .face_roles()
            .iter()
            .position(|r| matches!(r, LumenFace::Wall { .. }))
            .unwrap();
        let sources = (0..left.mesh().triangles().len())
            .map(|i| SourceFace {
                operand: Operand::Left,
                triangle: if i == cap { wall } else { i },
            })
            .collect();
        Ok(BooleanResult {
            surface: Some(left.clone()),
            sources,
            diagnostics: BooleanDiagnostics {
                backend: "injected-partial-cap",
                input_triangles: [0, 0],
                output_triangles: left.mesh().triangles().len(),
                input_face_product: 0,
                validation_work: 0,
                repair: None,
                normalization_scale_m: 1.0,
            },
        })
    }
}
#[test]
fn coverage_rejects_partial_cap_labels_removed_caps_and_exhausted_work() {
    let input = host();
    let before = input.solid().mesh().vertices().to_vec();
    let wall = solids::cube(
        Point3::new(0.0005, -0.0005, 0.01),
        Point3::new(0.002, 0.0005, 0.02),
    );
    assert!(matches!(
        union_wall(&input, &wall, &PartialCap, Default::default()),
        Err(Error::InvalidInput(
            "lumen union moved an artificial boundary"
        ))
    ));
    assert!(matches!(
        union_wall(
            &input,
            &wall,
            &Boolmesh,
            LumenUnionOptions {
                maximum_boundary_work: 1,
                ..Default::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
    let consume = solids::cube(
        Point3::new(-0.003, -0.003, 0.025),
        Point3::new(0.003, 0.003, 0.05),
    );
    assert!(union_wall(&input, &consume, &Boolmesh, Default::default()).is_err());
    assert!(
        union_wall(
            &input,
            &wall,
            &Boolmesh,
            LumenUnionOptions {
                boolean: BooleanOptions {
                    tolerance_m: f64::NAN,
                    ..Default::default()
                },
                ..Default::default()
            }
        )
        .is_err()
    );
    assert_eq!(input.solid().mesh().vertices(), before);
}
