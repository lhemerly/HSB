//! Compare imported line points and topology with an independent reader.
//! File contents and coordinates stay local; this is not anatomical validation.
use hemo_io::{Limits, centerline::parse_vtp_lines};
use std::{error::Error, io::Cursor};
use vtkio::model::{DataSet, IOBuffer, Piece, VertexNumbers};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if !(1..=2).contains(&args.len()) {
        return Err("usage: verify_vtp_lines input.vtp [independent-reference.json]".into());
    }
    let limits = Limits::default();
    if std::fs::metadata(&args[0])?.len() > limits.input_bytes as u64 {
        return Err("input limit".into());
    }
    let bytes = std::fs::read(&args[0])?;
    let native = parse_vtp_lines(&bytes, limits)?;
    if args.len() == 2 {
        #[derive(serde::Deserialize)]
        struct Reference {
            points: Vec<[f64; 3]>,
            lines: Vec<Vec<usize>>,
        }
        if std::fs::metadata(&args[1])?.len() > limits.decoded_bytes as u64 {
            return Err("reference input limit".into());
        }
        let expected: Reference = serde_json::from_slice(&std::fs::read(&args[1])?)?;
        if native.points != expected.points || native.lines != expected.lines {
            return Err("independent reference disagreement".into());
        }
        println!(
            "Independent reference agrees on {} points, {} lines and {} line indices",
            native.points.len(),
            native.lines.len(),
            native.lines.iter().map(Vec::len).sum::<usize>()
        );
        return Ok(());
    }
    let vtk = vtkio::Vtk::parse_xml(Cursor::new(&bytes))?;
    let DataSet::PolyData { pieces, .. } = vtk.data else {
        return Err("not PolyData".into());
    };
    let [Piece::Inline(piece)] = pieces.as_slice() else {
        return Err("expected one inline piece".into());
    };
    let coordinates: Vec<f64> = match &piece.points {
        IOBuffer::F32(v) => v.iter().map(|&x| f64::from(x)).collect(),
        IOBuffer::F64(v) => v.clone(),
        _ => return Err("unexpected vtkio point type".into()),
    };
    if coordinates.len() != native.points.len() * 3
        || !coordinates
            .chunks_exact(3)
            .zip(&native.points)
            .all(|(a, b)| a == b)
    {
        return Err("coordinate disagreement".into());
    }
    let Some(VertexNumbers::XML {
        connectivity,
        offsets,
    }) = &piece.lines
    else {
        return Err("expected XML lines".into());
    };
    if offsets.len() != native.lines.len() {
        return Err("line count disagreement".into());
    }
    let mut start = 0;
    for (line, &end) in native.lines.iter().zip(offsets) {
        let end = usize::try_from(end)?;
        if end > connectivity.len()
            || end < start
            || connectivity[start..end]
                .iter()
                .map(|&i| usize::try_from(i))
                .collect::<std::result::Result<Vec<_>, _>>()?
                != *line
        {
            return Err("line connectivity disagreement".into());
        }
        start = end;
    }
    if start != connectivity.len() {
        return Err("extra connectivity".into());
    }
    println!(
        "vtkio agrees on {} points, {} lines and {} line indices",
        native.points.len(),
        native.lines.len(),
        connectivity.len()
    );
    Ok(())
}
