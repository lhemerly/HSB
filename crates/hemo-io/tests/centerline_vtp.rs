use hemo_io::{Limits, centerline::parse_vtp_lines};
use std::io::Write;

fn fixture(connectivity: &str, offsets: &str) -> String {
    format!(
        r#"<VTKFile type="PolyData" byte_order="LittleEndian"><PolyData>
    <Piece NumberOfPoints="4" NumberOfLines="2" NumberOfVerts="0" NumberOfPolys="0" NumberOfStrips="0">
    <Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">0 0 0 0 0 1 0 0 2 1 0 1</DataArray></Points>
    <Lines><DataArray type="Int64" Name="connectivity" format="ascii">{connectivity}</DataArray>
    <DataArray type="Int64" Name="offsets" format="ascii">{offsets}</DataArray></Lines>
    </Piece></PolyData></VTKFile>"#
    )
}

#[test]
fn reads_ordered_paths_and_rejects_invalid_connectivity_and_offsets() {
    let file = fixture("0 1 2 1 3", "3 5");
    let data = parse_vtp_lines(file.as_bytes(), Limits::default()).unwrap();
    assert_eq!(
        data.points,
        vec![[0., 0., 0.], [0., 0., 1.], [0., 0., 2.], [1., 0., 1.]]
    );
    assert_eq!(data.lines, vec![vec![0, 1, 2], vec![1, 3]]);
    for bad in [
        fixture("0 1 4 1 3", "3 5"),
        fixture("0 1 2 1 3", "3 3"),
        fixture("0 1 2 1 3", "3 4"),
        fixture("0 1 2 -1 3", "3 5"),
    ] {
        assert!(parse_vtp_lines(bad.as_bytes(), Limits::default()).is_err());
    }
    let limits = Limits {
        vertices: 3,
        ..Limits::default()
    };
    assert!(parse_vtp_lines(file.as_bytes(), limits).is_err());
}

#[test]
fn rejects_external_references_mixed_cells_and_multiple_pieces() {
    let file = fixture("0 1 2 1 3", "3 5");
    for bad in [
        file.replace("NumberOfPolys=\"0\"", "NumberOfPolys=\"1\""),
        file.replace(
            "<Piece NumberOfPoints",
            "<Piece Source=\"/tmp/other.vtp\" NumberOfPoints",
        ),
        file.replace("</Piece>", "</Piece><Piece/>"),
        format!("<!DOCTYPE VTKFile [<!ENTITY ext SYSTEM 'file:///etc/passwd'>]>{file}"),
    ] {
        assert!(parse_vtp_lines(bad.as_bytes(), Limits::default()).is_err());
    }
}

#[test]
fn reads_separately_padded_zlib_appended_lines() {
    use base64::{Engine, engine::general_purpose::STANDARD};
    let raw_points = [0f32, 0., 0., 0., 0., 10., 0., 0., 20.]
        .into_iter()
        .flat_map(f32::to_le_bytes)
        .collect::<Vec<_>>();
    let raw_indices = [0i64, 1, 2]
        .into_iter()
        .flat_map(i64::to_le_bytes)
        .collect::<Vec<_>>();
    let raw_offsets = 3i64.to_le_bytes().to_vec();
    let mut appended = String::new();
    let mut positions = Vec::new();
    for raw in [raw_points, raw_indices, raw_offsets] {
        positions.push(appended.len());
        let mut z = flate2::write::ZlibEncoder::new(Vec::new(), flate2::Compression::default());
        z.write_all(&raw).unwrap();
        let packed = z.finish().unwrap();
        let header = [
            1u32,
            raw.len() as u32,
            raw.len() as u32,
            packed.len() as u32,
        ]
        .into_iter()
        .flat_map(u32::to_le_bytes)
        .collect::<Vec<_>>();
        appended.push_str(&STANDARD.encode(header));
        appended.push_str(&STANDARD.encode(packed));
    }
    let file = format!(
        r#"<VTKFile type="PolyData" byte_order="LittleEndian" header_type="UInt32" compressor="vtkZLibDataCompressor"><PolyData><Piece NumberOfPoints="3" NumberOfLines="1"><Points><DataArray type="Float32" NumberOfComponents="3" format="appended" offset="{}"/></Points><Lines><DataArray type="Int64" Name="connectivity" format="appended" offset="{}"/><DataArray type="Int64" Name="offsets" format="appended" offset="{}"/></Lines></Piece></PolyData><AppendedData encoding="base64">_{appended}</AppendedData></VTKFile>"#,
        positions[0], positions[1], positions[2]
    );
    let lines = parse_vtp_lines(file.as_bytes(), Limits::default()).unwrap();
    assert_eq!(
        lines.points,
        vec![[0., 0., 0.], [0., 0., 10.], [0., 0., 20.]]
    );
    assert_eq!(lines.lines, vec![vec![0, 1, 2]]);
}
