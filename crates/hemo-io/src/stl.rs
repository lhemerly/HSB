use crate::{
    mesh::MeshBuilder,
    util::{Endian, malformed, number, product},
};
use hemo_core::{Error, Result};
use hemo_geom::Point3;

pub(crate) fn parse(bytes: &[u8], output: &mut MeshBuilder) -> Result<()> {
    if bytes.len() >= 84 {
        let count = Endian::Little.u32(&bytes[80..])? as usize;
        if count.checked_mul(50).and_then(|n| n.checked_add(84)) == Some(bytes.len()) {
            if count > output.options.limits.triangles {
                return Err(Error::ResourceLimit("STL triangle count"));
            }
            output.check_vertices(product(count, 3, output.options.limits.vertices)?)?;
            for triangle in bytes[84..].as_chunks::<50>().0.iter() {
                let mut indices = [0; 3];
                for (i, index) in indices.iter_mut().enumerate() {
                    let at = 12 + 12 * i;
                    let xyz = [0, 4, 8].map(|offset| {
                        Endian::Little
                            .u32(&triangle[at + offset..])
                            .map(|v| f32::from_bits(v) as f64)
                    });
                    *index = output.vertex(Point3::new(
                        xyz[0].clone()?,
                        xyz[1].clone()?,
                        xyz[2].clone()?,
                    ))?;
                }
                output.triangle(indices)?;
            }
            return Ok(());
        }
    }
    let text = std::str::from_utf8(bytes).map_err(|_| malformed())?;
    let mut lines = text.lines().map(str::trim).filter(|line| !line.is_empty());
    let first = lines.next().ok_or_else(malformed)?;
    if first.split_whitespace().next() != Some("solid") {
        return Err(malformed());
    }
    loop {
        let line = lines.next().ok_or_else(malformed)?;
        if line.split_whitespace().next() == Some("endsolid") {
            if let Some(next) = lines.next() {
                if next.split_whitespace().next() != Some("solid") {
                    return Err(malformed());
                }
                continue;
            }
            break;
        }
        let normal: Vec<_> = line.split_whitespace().take(6).collect();
        if normal.len() != 5 || normal[..2] != ["facet", "normal"] {
            return Err(malformed());
        }
        for component in &normal[2..] {
            number(component)?;
        }
        if !lines
            .next()
            .is_some_and(|line| line.split_whitespace().take(3).eq(["outer", "loop"]))
        {
            return Err(malformed());
        }
        let mut indices = [0; 3];
        for index in &mut indices {
            let parts: Vec<_> = lines
                .next()
                .ok_or_else(malformed)?
                .split_whitespace()
                .take(5)
                .collect();
            if parts.len() != 4 || parts[0] != "vertex" {
                return Err(malformed());
            }
            *index = output.vertex(Point3::new(
                number(parts[1])?,
                number(parts[2])?,
                number(parts[3])?,
            ))?;
        }
        if lines.next() != Some("endloop") || lines.next() != Some("endfacet") {
            return Err(malformed());
        }
        output.triangle(indices)?;
    }
    Ok(())
}
