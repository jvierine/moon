// Build with rustc -O and libtiff. PGDA LPSR_80[N/S]_20MPP_ADJ.TIF stores
// 0/1 float32 tiles, 30400 square, polar stereographic, upper left (-304000,304000) m.
// Sum 8x8 native samples into a 160 m shadow area fraction, keeping north at the top of the file.
use std::{
    env,
    ffi::{c_char, c_void, CString},
    fs::File,
    io::{BufWriter, Write},
};
#[link(name = "tiff")]
extern "C" {
    fn TIFFOpen(name: *const c_char, mode: *const c_char) -> *mut c_void;
    fn TIFFClose(t: *mut c_void);
    fn TIFFGetField(t: *mut c_void, tag: u32, ...) -> i32;
    fn TIFFReadEncodedTile(t: *mut c_void, tile: u32, buf: *mut c_void, size: isize) -> isize;
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let path = CString::new(a[1].as_str())?;
    let t = unsafe { TIFFOpen(path.as_ptr(), b"r\0".as_ptr().cast()) };
    assert!(!t.is_null());
    let u32_tag = |key| {
        let mut v = 0u32;
        assert_eq!(unsafe { TIFFGetField(t, key, &mut v) }, 1);
        v
    };
    assert_eq!(
        (u32_tag(256), u32_tag(257), u32_tag(322), u32_tag(323)),
        (30400, 30400, 512, 512)
    );
    let mut bits = 0u16;
    let mut format = 0u16;
    unsafe {
        TIFFGetField(t, 258, &mut bits);
        TIFFGetField(t, 339, &mut format);
    }
    assert_eq!((bits, format), (32, 3));
    let mut grid = vec![0u8; 3800 * 3800];
    let mut tile = vec![0f32; 512 * 512];
    let mut count = 0u64;
    for j in 0..60 {
        for i in 0..60 {
            let bytes = unsafe {
                TIFFReadEncodedTile(t, (j * 60 + i) as u32, tile.as_mut_ptr().cast(), 1048576)
            };
            assert_eq!(bytes, 1048576);
            for y in 0..512.min(30400 - j * 512) {
                for x in 0..512.min(30400 - i * 512) {
                    let v = tile[y * 512 + x];
                    if v == 1. {
                        grid[(j * 512 + y) / 8 * 3800 + (i * 512 + x) / 8] += 1;
                        count += 1;
                    } else {
                        assert!(v == 0. || v.is_nan());
                    }
                }
            }
        }
    }
    unsafe {
        TIFFClose(t);
    }
    assert!(count > 0 && count < 30400u64.pow(2) / 2);
    let mut file = BufWriter::new(File::create(&a[2])?);
    let mut i = 0;
    while i < grid.len() {
        let mut end = i + 1;
        while end < grid.len() && grid[end] == grid[i] && end - i < 65535 {
            end += 1;
        }
        file.write_all(&((end - i) as u16).to_le_bytes())?;
        file.write_all(&[((u16::from(grid[i]) * 255 + 32) / 64) as u8])?;
        i = end;
    }
    file.flush()?;
    println!(
        "{} shadow samples, {:.2} square km in the stereographic plane",
        count,
        count as f64 * 0.0004
    );
    Ok(())
}
