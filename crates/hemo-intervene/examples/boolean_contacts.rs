//! Reproduce synthetic Boolean contacts with and without planar recovery.
//! The diagnostic raw backend call is separate from the validated CSG API.
#[path = "../tests/common/lumen_bypass.rs"]
mod parallel;
#[path = "../tests/common/mod.rs"]
mod stenosed;
use hemo_core::{
    uom::si::{length::meter, pressure::pascal},
    wall::ElasticWall,
    *,
};
use hemo_geom::{
    centerline::CenterlineNode, centerline_refit::refit_lumen, csg::*, extraction::*,
    lumen::LumenSurface, surface_ops::ClipPlane, *,
};
use hemo_intervene::{
    CpuDeformer, graft::*, graft_topology::attach_graft, lumen_binding::bind_lumen, revision::*,
};
use hemo_io::{BufferMeshParser, GeometryUnits, MeshFormat, MeshParser, ParseOptions};
use parallel::graft_fixture as tube;
use serde_json::{Value, json};
use std::sync::Mutex;

#[derive(Default)]
struct Capture(Mutex<Option<Value>>);
impl MeshBoolean for Capture {
    fn compute(
        &self,
        left: &HalfEdgeMesh,
        right: &HalfEdgeMesh,
        operation: BooleanOperation,
        options: BooleanOptions,
    ) -> Result<BooleanResult> {
        if !matches!(operation, BooleanOperation::Union) {
            return Err(Error::InvalidInput("diagnostic supports union only"));
        }
        let raw = raw_union(left, right)?;
        let raw_error =
            validate_solid(&raw, options.tolerance_m, options.maximum_validation_work).err();
        let baseline = Boolmesh.compute(
            left,
            right,
            operation,
            BooleanOptions {
                maximum_repair_work: 0,
                ..options
            },
        );
        let result = Boolmesh.compute(left, right, operation, options);
        *self.0.lock().unwrap() = Some(json!({
            "left":left.mesh(),"right":right.mesh(),"raw":raw.mesh(),
            "raw_embedding_error":raw_error.map(|e|e.to_string()),
            "without_recovery_error":baseline.as_ref().err().map(|e|e.to_string()),
            "without_recovery_surface":baseline.as_ref().ok().and_then(|v|v.surface.as_ref()).map(|s|s.mesh()),
            "recovery_error":result.as_ref().err().map(|e|e.to_string()),
            "repaired":result.as_ref().ok().and_then(|v|v.surface.as_ref()).map(|s|s.mesh()),
            "sources":result.as_ref().ok().map(|v|&v.sources),
            "diagnostics":result.as_ref().ok().map(|v|&v.diagnostics)
        }));
        result
    }
}
fn raw_union(left: &HalfEdgeMesh, right: &HalfEdgeMesh) -> Result<HalfEdgeMesh> {
    use boolmesh::prelude::{Manifold, OpType, compute_boolean};
    let mut lo = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut hi = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in left.mesh().vertices().iter().chain(right.mesh().vertices()) {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let origin = lo + (hi - lo) * 0.5;
    let scale = (hi - lo).max();
    let convert = |s: &HalfEdgeMesh| {
        let p = s
            .mesh()
            .vertices()
            .iter()
            .flat_map(|p| {
                let q = (p - origin) / scale;
                [q.x, q.y, q.z]
            })
            .collect::<Vec<_>>();
        let t = s
            .mesh()
            .triangles()
            .iter()
            .flat_map(|t| t.map(|v| v as usize))
            .collect::<Vec<_>>();
        Manifold::new(&p, &t).map_err(|_| Error::Numerical("diagnostic input conversion"))
    };
    let raw = compute_boolean(&convert(left)?, &convert(right)?, OpType::Add)
        .map_err(|_| Error::Numerical("diagnostic raw union"))?;
    let points = raw
        .ps
        .iter()
        .map(|p| origin + Vector3::new(p.x, p.y, p.z) * scale)
        .collect();
    let faces = raw
        .hs
        .as_chunks::<3>()
        .0
        .iter()
        .map(|h| [h[0].tail as u32, h[1].tail as u32, h[2].tail as u32])
        .collect();
    HalfEdgeMesh::new(TriangleMesh::new(points, faces)?)
}
fn wall() -> ElasticWall {
    ElasticWall::new(
        Pressure::new::<pascal>(300000.0),
        Length::new::<meter>(0.0002),
        0.5,
    )
    .unwrap()
}
fn lumen(l: &LumenSurface) -> Value {
    json!({"solid":l.solid().mesh(),"face_roles":l.face_roles(),"patches":l.boundary_patches()})
}
fn snapshot(a: &AnatomyRevision) -> Value {
    json!({"lumen":lumen(a.lumen().unwrap()),"graph":a.centerlines(),"terminals":a.terminals().collect::<Vec<_>>()})
}
fn cut(z: f64, sign: f64) -> Intervention {
    Intervention::Resection {
        planes: vec![ClipPlane::new(Point3::new(0.0, 0.0, z), Vector3::z() * sign).unwrap()],
    }
}
fn source(kind: &str) -> Result<(AnatomyRevision, u32, u32)> {
    let surface = match kind {
        "round" => tube::fixture().0,
        "native" => stenosed::fixture(25, 16, 1, Vector3::zeros()).0,
        "api" => HalfEdgeMesh::new(BufferMeshParser.parse(
            MeshFormat::Stl,
            include_bytes!("../../hemo-mcp/tests/fixtures/stenosed-tube.stl"),
            ParseOptions {
                units: GeometryUnits::Metres,
                limits: Default::default(),
            },
        )?)?,
        _ => return Err(Error::InvalidInput("diagnostic fixture kind")),
    };
    let request = CenterlineRequest::from_inlet_boundary(&surface, 0)?;
    let opts = CenterlineOptions {
        sample_spacing_m: if kind == "native" { 0.002 } else { 0.0005 },
        ..Default::default()
    };
    let root = AnatomyRevision::extract(surface, request, wall(), opts)?;
    let engine = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default())?;
    let a = root.centerlines().sample(0, 0.25)?.position_m;
    let b = root.centerlines().sample(0, 0.75)?.position_m;
    let first = engine.apply_batch(
        &root,
        &[Intervention::BypassGraft {
            plan: BypassPlan {
                proximal: LandingSite {
                    branch_id: 0,
                    normalized_s: 0.25,
                },
                distal: LandingSite {
                    branch_id: 0,
                    normalized_s: 0.75,
                },
                control_points_m: if kind == "api" {
                    [Point3::new(0.012, 0.0, 0.01), Point3::new(0.012, 0.0, 0.03)]
                } else {
                    [
                        a + Vector3::new(0.012, 0.0, 0.0),
                        b + Vector3::new(0.012, 0.0, 0.0),
                    ]
                },
                lumen_radius: Length::new::<meter>(if kind == "round" { 0.0006 } else { 0.0005 }),
            },
            effective_wall: wall(),
        }],
    )?;
    let graft_id = first.history()[0].bypass.as_ref().unwrap().graft_branch_id;
    let source = if kind == "api" {
        engine.apply_batch(&first, &[cut(0.02513, 1.0), cut(0.02317, 1.0)])?
    } else if kind == "round" {
        engine.apply_batch(&first, &[cut(0.02513, 1.0), cut(0.01487, -1.0)])?
    } else {
        engine.apply_batch(
            &first,
            &[Intervention::Resection {
                planes: vec![
                    ClipPlane::new(Point3::new(0.0, 0.0, 0.02513), Vector3::z())?,
                    ClipPlane::new(Point3::new(0.0, 0.0, 0.01487), -Vector3::z())?,
                ],
            }],
        )?
    };
    let host_id = source
        .centerlines()
        .branches()
        .iter()
        .filter(|b| b.id != graft_id)
        .max_by(|a, b| {
            source
                .centerlines()
                .branch_length_m(a.id)
                .unwrap()
                .total_cmp(&source.centerlines().branch_length_m(b.id).unwrap())
        })
        .unwrap()
        .id;
    Ok((source, host_id, graft_id))
}
fn revision_case(name: &str, source: &AnatomyRevision, plan: BypassPlan) -> Value {
    let before = snapshot(source);
    let capture = Capture::default();
    let engine = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default())
        .unwrap()
        .with_boolean_backend(&capture);
    let result = engine.apply_batch(
        source,
        &[Intervention::BypassGraft {
            plan,
            effective_wall: wall(),
        }],
    );
    assert_eq!(snapshot(source), before);
    let case = match &result {
        Ok(after) => {
            let d = after.history().last().unwrap().bypass.as_ref().unwrap();
            let tagged = d.tagged.as_ref().unwrap();
            json!({"name":name,"plan":plan,"before":snapshot(source),"after":snapshot(after),
                "joins_components":tagged.joins_components,"boundaries":tagged.boundaries,
                "correspondence":d.branch_correspondence,"smoothing":d.smoothing,"geometry_seconds":d.elapsed_seconds})
        }
        Err(error) => {
            json!({"name":name,"plan":plan,"before":snapshot(source),"error":error.to_string()})
        }
    };
    json!({"case":case,"backend":capture.0.into_inner().unwrap()})
}
fn probe(path: &str) -> std::result::Result<(), Box<dyn std::error::Error>> {
    use hemo_geom::planar_remesh::{PlanarRemeshOptions, improve_thin_triangles};
    let input: Value = serde_json::from_slice(&std::fs::read(path)?)?;
    let mut rows = Vec::new();
    for row in input["cases"].as_array().ok_or("missing cases")? {
        let raw = HalfEdgeMesh::new(serde_json::from_value::<TriangleMesh>(
            row["backend"]["raw"].clone(),
        )?)?;
        let magnitude = raw
            .mesh()
            .vertices()
            .iter()
            .flat_map(|p| p.iter())
            .fold(0.0_f64, |a, b| a.max(b.abs()));
        for quality in [0.0, 0.0001, 0.001, 0.01, 0.05, 0.125] {
            let result = improve_thin_triangles(
                &raw,
                PlanarRemeshOptions {
                    minimum_altitude_m: 1e-9,
                    minimum_quality: quality,
                    plane_tolerance_m: (64.0 * f64::EPSILON * magnitude + 1e-15).min(1e-11),
                    maximum_surface_deviation_m: 1e-10,
                    maximum_work: 2_000_000,
                },
            );
            match result {
                Ok(out)=>rows.push(json!({"name":row["case"]["name"],"minimum_quality":quality,"diagnostics":out.diagnostics,
                    "validation_error":validate_solid(&out.surface,1e-9,20_000_000).err().map(|e|e.to_string())})),
                Err(e)=>rows.push(json!({"name":row["case"]["name"],"minimum_quality":quality,"error":e.to_string()})),
            }
        }
    }
    println!("{}", serde_json::to_string(&rows)?);
    Ok(())
}
fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    if std::env::args().nth(1).as_deref() == Some("--probe") {
        return probe(&std::env::args().nth(2).ok_or("missing probe input")?);
    }
    let mut cases = Vec::new();
    let host = parallel::fixture(3);
    let mut plan = parallel::plan(&host.topology.graph, true);
    plan.proximal.normalized_s = 0.5;
    plan.distal.normalized_s = 0.5;
    let a = host.topology.graph.sample(7, 0.5)?.position_m;
    let b = host.topology.graph.sample(8, 0.5)?.position_m;
    plan.control_points_m = [
        a + Vector3::new(0.004, 0.004, 0.0),
        b + Vector3::new(-0.004, 0.004, 0.0),
    ];
    let capture = Capture::default();
    let output = construct_lumen_bypass(
        &host.lumen,
        &host.topology.graph,
        plan,
        &capture,
        Default::default(),
    )?;
    let path = output
        .graft_samples
        .iter()
        .map(|s| CenterlineNode {
            position_m: s.position_m,
            radius_m: plan.lumen_radius.value,
        })
        .collect::<Vec<_>>();
    let topology = attach_graft(
        &host.topology.graph,
        [plan.proximal, plan.distal],
        &path,
        Default::default(),
    )?;
    let fitted = refit_lumen(&output.lumen, &topology.graph, Default::default())?;
    bind_lumen(&output.lumen, &fitted.graph, Default::default())?;
    cases.push(json!({"case":{"name":"aligned_three_remnants","plan":plan,
        "before":{"lumen":lumen(&host.lumen),"graph":host.topology.graph},
        "after":{"lumen":lumen(&output.lumen),"graph":fitted.graph},
        "joins_components":true,"boundaries":output.boundaries,"correspondence":topology.correspondence,
        "smoothing":output.smoothing,"geometry_seconds":0.0},"backend":capture.0.into_inner().unwrap()}));
    let (round, host_id, graft_id) = source("round")?;
    for (name, offsets) in [
        (
            "round_contact",
            [
                Vector3::new(0.003, 0.004, 0.0),
                Vector3::new(-0.003, 0.004, 0.0),
            ],
        ),
        (
            "round_offset_contact",
            [
                Vector3::new(0.0031, 0.0043, 0.0007),
                Vector3::new(-0.0027, 0.0038, -0.0009),
            ],
        ),
    ] {
        let a = round.centerlines().sample(host_id, 0.413)?.position_m;
        let b = round.centerlines().sample(graft_id, 0.587)?.position_m;
        cases.push(revision_case(
            name,
            &round,
            BypassPlan {
                proximal: LandingSite {
                    branch_id: host_id,
                    normalized_s: 0.413,
                },
                distal: LandingSite {
                    branch_id: graft_id,
                    normalized_s: 0.587,
                },
                control_points_m: [a + offsets[0], b + offsets[1]],
                lumen_radius: Length::new::<meter>(0.00025),
            },
        ));
    }
    let (native, host_id, graft_id) = source("native")?;
    for (i, (s, t, y)) in [
        (0.32, 0.66, -0.003),
        (0.413, 0.587, -0.004),
        (0.32, 0.66, 0.003),
        (0.27, 0.73, -0.004),
        (0.37, 0.79, 0.004),
        (0.47, 0.29, -0.002),
        (0.25, 0.75, 0.0),
    ]
    .into_iter()
    .enumerate()
    {
        let a = native.centerlines().sample(host_id, s)?.position_m;
        let b = native.centerlines().sample(graft_id, t)?.position_m;
        cases.push(revision_case(
            &format!("native_plan_{i}"),
            &native,
            BypassPlan {
                proximal: LandingSite {
                    branch_id: host_id,
                    normalized_s: s,
                },
                distal: LandingSite {
                    branch_id: graft_id,
                    normalized_s: t,
                },
                control_points_m: [
                    a + Vector3::new(0.003, y, 0.0),
                    b + Vector3::new(-0.003, y, 0.0),
                ],
                lumen_radius: Length::new::<meter>(0.00025),
            },
        ));
    }
    let (api, host_id, _) = source("api")?;
    for (i, (x, y)) in [(-0.01, 0.0), (-0.012, -0.003)].into_iter().enumerate() {
        cases.push(revision_case(
            &format!("api_distal_contact_{i}"),
            &api,
            BypassPlan {
                proximal: LandingSite {
                    branch_id: host_id,
                    normalized_s: 0.25,
                },
                distal: LandingSite {
                    branch_id: host_id,
                    normalized_s: 0.75,
                },
                control_points_m: [Point3::new(x, y, 0.0132925), Point3::new(x, y, 0.019_877_5)],
                lumen_radius: Length::new::<meter>(0.00025),
            },
        ));
    }
    println!(
        "{}",
        json!({"schema":"hemo-boolean-contacts-v1","data_kind":"synthetic","external_publication":false,"cases":cases})
    );
    Ok(())
}
