//! Convert the IAU Gazetteer of Planetary Nomenclature point file for the Moon
//! (MOON_nomenclature_center_pts.dbf from planetarynames.wr.usgs.gov/GIS_Downloads) into the
//! globe viewer's label tables: nomenclature.json (named features) and
//! nomenclature-satellite.json (lettered satellite craters, loaded only on request).
//!
//! Each feature row is [gazetteer id, name, type code, longitude east (-180..180), latitude,
//! diameter km, longitude extent deg, latitude extent deg].
//!
//! usage: nomenclature MOON_nomenclature_center_pts.dbf OUT_DIR
use std::{fs, path::Path};

struct Field {
    name: String,
    kind: u8,
    len: usize,
}

/// Records of a dBase III table as (field name, trimmed text) pairs.
fn read_dbf(bytes: &[u8]) -> Result<(Vec<Field>, Vec<Vec<String>>), String> {
    if bytes.len() < 32 {
        return Err("DBF too short".into());
    }
    let n = u32::from_le_bytes(bytes[4..8].try_into().unwrap()) as usize;
    let header = u16::from_le_bytes(bytes[8..10].try_into().unwrap()) as usize;
    let rec = u16::from_le_bytes(bytes[10..12].try_into().unwrap()) as usize;
    let mut fields = vec![];
    let mut o = 32;
    while o < header && bytes[o] != 0x0d {
        let name = String::from_utf8_lossy(&bytes[o..o + 11]).trim_end_matches('\0').to_string();
        fields.push(Field { name, kind: bytes[o + 11], len: bytes[o + 16] as usize });
        o += 32;
    }
    let width: usize = 1 + fields.iter().map(|f| f.len).sum::<usize>();
    if width != rec || header + n * rec > bytes.len() {
        return Err(format!("DBF layout mismatch: record {rec} B, fields {width} B"));
    }
    let rows = (0..n)
        .map(|i| {
            let r = &bytes[header + i * rec..header + (i + 1) * rec];
            let mut p = 1;
            fields
                .iter()
                .map(|f| {
                    let s = String::from_utf8_lossy(&r[p..p + f.len]).trim().to_string();
                    p += f.len;
                    s
                })
                .collect()
        })
        .filter(|row: &Vec<String>| !row.is_empty())
        .collect();
    Ok((fields, rows))
}

fn json_str(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: nomenclature MOON_nomenclature_center_pts.dbf OUT_DIR".into());
    }
    let bytes = fs::read(&args[1]).map_err(|e| format!("{}: {e}", args[1]))?;
    let (fields, rows) = read_dbf(&bytes)?;
    let col = |name: &str| fields.iter().position(|f| f.name == name).ok_or(format!("DBF has no field {name}"));
    let (c_name, c_code, c_lon, c_lat, c_diam, c_link) = (col("name")?, col("code")?, col("center_lon")?, col("center_lat")?, col("diameter")?, col("link")?);
    let (c_lon0, c_lon1, c_lat0, c_lat1, c_appr) = (col("min_lon")?, col("max_lon")?, col("min_lat")?, col("max_lat")?, col("approval")?);
    debug_assert!(fields[c_lon].kind == b'N');
    let num = |r: &Vec<String>, c: usize| r[c].parse::<f64>().map_err(|_| format!("{}: bad number {:?}", fields[c].name, r[c]));
    let (mut main, mut sat) = (vec![], vec![]);
    for r in &rows {
        if r[c_appr] != "Adopted by IAU" {
            continue;
        }
        let id: u32 = r[c_link].rsplit('/').next().and_then(|s| s.parse().ok()).ok_or(format!("bad link {:?}", r[c_link]))?;
        let mut lon = num(r, c_lon)?;
        if lon > 180. {
            lon -= 360.;
        }
        let row = format!(
            "[{id},{},{},{:.4},{:.4},{:.3},{:.3},{:.3}]",
            json_str(&r[c_name]),
            json_str(&r[c_code]),
            lon,
            num(r, c_lat)?,
            num(r, c_diam)?,
            (num(r, c_lon1)? - num(r, c_lon0)?).abs(),
            (num(r, c_lat1)? - num(r, c_lat0)?).abs(),
        );
        if r[c_code] == "SF" { sat.push(row) } else { main.push(row) }
    }
    let head = "\"source\":\"IAU Gazetteer of Planetary Nomenclature, USGS Astrogeology (planetarynames.wr.usgs.gov), Moon centre points\",\"columns\":[\"id\",\"name\",\"code\",\"lon\",\"lat\",\"diameter_km\",\"lon_extent_deg\",\"lat_extent_deg\"]";
    let out = Path::new(&args[2]);
    fs::create_dir_all(out).map_err(|e| e.to_string())?;
    for (file, list) in [("nomenclature.json", &main), ("nomenclature-satellite.json", &sat)] {
        let text = format!("{{{head},\"features\":[\n{}\n]}}\n", list.join(",\n"));
        fs::write(out.join(file), text).map_err(|e| e.to_string())?;
        println!("{file}: {} features", list.len());
    }
    Ok(())
}
