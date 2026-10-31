//! Synthetic VTU import through a disk-selected cut with explicit SI scales.
use std::fmt::Write;

use hemo_core::{
    Pressure, Velocity,
    uom::si::{pressure::pascal, velocity::meter_per_second},
};
use hemo_fields::{cut_transfer, disk_conforming_section, ports::BoundaryPartition};
use hemo_geom::{
    tetra_conforming_cut::SelectedCutPlane,
    tetra_cut_labels::{self, CapPorts},
    voxel_links::FaceLabel,
};
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};

fn vtu() -> String {
    let mut coordinates = String::new();
    let mut velocities = String::new();
    let mut pressures = String::new();
    for x in 0..=1 {
        for y in 0..=1 {
            for z in 0..=1 {
                write!(coordinates, "{x} {y} {z} ").unwrap();
                velocities.push_str("2 0 0 ");
                write!(pressures, "{} ", 100 + 3 * x + 5 * y - 2 * z).unwrap();
            }
        }
    }
    let id = |p: [u32; 3]| p[0] * 4 + p[1] * 2 + p[2];
    let mut connectivity = String::new();
    for axes in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut point = [0; 3];
        write!(connectivity, "{} ", id(point)).unwrap();
        for axis in axes {
            point[axis] += 1;
            write!(connectivity, "{} ", id(point)).unwrap();
        }
    }
    format!(
        r#"<VTKFile type="UnstructuredGrid"><UnstructuredGrid><Piece NumberOfPoints="8" NumberOfCells="6">
      <Points><DataArray type="Float64" NumberOfComponents="3">{coordinates}</DataArray></Points>
      <Cells><DataArray type="Int32" Name="connectivity">{connectivity}</DataArray><DataArray type="Int32" Name="offsets">4 8 12 16 20 24</DataArray><DataArray type="UInt8" Name="types">10 10 10 10 10 10</DataArray></Cells>
      <PointData><DataArray type="Float64" Name="velocity" NumberOfComponents="3">{velocities}</DataArray><DataArray type="Float64" Name="pressure">{pressures}</DataArray></PointData>
      </Piece></UnstructuredGrid></VTKFile>"#
    )
}

#[test]
fn imported_source_fields_match_both_cut_caps_after_explicit_unit_conversion() {
    let input = vtu();
    let request = [
        PointArrayRequest {
            name: "velocity",
            components: 3,
        },
        PointArrayRequest {
            name: "pressure",
            components: 1,
        },
    ];
    let source =
        read_tetrahedral(input.as_bytes(), &request, VtuLimits::default(), || false).unwrap();
    let volume = source.into_si(0.001, Default::default(), || false).unwrap();
    let mesh = &volume.mesh;
    let v: Vec<_> = volume.point_arrays()[0]
        .values()
        .chunks_exact(3)
        .map(|x| [x[0], x[1], x[2]].map(|n| Velocity::new::<meter_per_second>(n * 0.01)))
        .collect();
    let p: Vec<_> = volume.point_arrays()[1]
        .values()
        .iter()
        .map(|x| Pressure::new::<pascal>(x * 100.))
        .collect();
    let section = disk_conforming_section::build(
        mesh,
        SelectedCutPlane {
            origin_m: [0.0003, 0.0005, 0.0005],
            normal: [1., 0., 0.],
            disk_radius_m: 0.0008,
        },
        Default::default(),
        Default::default(),
        || false,
    )
    .unwrap();
    let source = section.section().observe(&v, &p, || false).unwrap();
    assert!((source.area_m2 - 1e-6).abs() < 1e-18);
    assert!((source.signed_flow_m3_s - 2e-8).abs() < 1e-20);
    assert!((source.mean_pressure_pa - 10240.).abs() < 1e-9);
    assert!((source.signed_pressure_power_w - 0.0002048).abs() < 1e-16);
    let labels = tetra_cut_labels::transfer(
        mesh,
        section.cut(),
        &vec![FaceLabel::Wall; mesh.boundary_faces().len()],
        &[],
        CapPorts {
            positive: 1,
            negative: 2,
        },
        Default::default(),
        || false,
    )
    .unwrap();
    let mut ports = 0;
    for (i, domain) in section.cut().domains().iter().enumerate() {
        let fields =
            cut_transfer::transfer(domain, &v, Some(&p), Default::default(), || false).unwrap();
        let partition =
            BoundaryPartition::from_cut_labels(&labels, i, Default::default(), || false).unwrap();
        let observation = partition
            .observe(fields.velocity(), fields.pressure().unwrap(), || false)
            .unwrap();
        for cap in observation.ports() {
            let sign = match cap.id {
                1 => -1.,
                2 => 1.,
                _ => panic!("unexpected cap"),
            };
            assert!((cap.area_m2 - source.area_m2).abs() < 1e-18);
            assert!((cap.outward_flow_m3_s - sign * source.signed_flow_m3_s).abs() < 1e-20);
            assert!((cap.area_mean_pressure_pa - source.mean_pressure_pa).abs() < 1e-9);
            assert!(
                (cap.outward_pressure_power_w - sign * source.signed_pressure_power_w).abs()
                    < 1e-16
            );
            ports += 1;
        }
    }
    assert_eq!(ports, 2);
}
