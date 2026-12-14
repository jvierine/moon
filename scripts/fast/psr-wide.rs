//! Encode the 65-degree PDS LOLA PSR mask into 480 m display fractions.
use std::{
    env, fs,
    io::{BufWriter, Write},
};
fn main() -> std::io::Result<()> {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 3);
    let a = fs::read(&args[1])?;
    const W: usize = 6420;
    assert_eq!(a.len(), 2 * W * W);
    let mut count = 0u64;
    let mut run = 0u16;
    let mut last = 0u8;
    let mut out = BufWriter::new(fs::File::create(&args[2])?);
    for j in (0..W).step_by(2) {
        for i in (0..W).step_by(2) {
            let mut sum = 0u16;
            for y in j..j + 2 {
                for x in i..i + 2 {
                    let k = 2 * (y * W + x);
                    match i16::from_le_bytes([a[k], a[k + 1]]) {
                        20000 => sum += 1,
                        -20000 | 0 => (),
                        v => panic!("unexpected PDS shadow code {}", v),
                    }
                }
            }
            count += u64::from(sum);
            let value = ((sum * 255 + 2) / 4) as u8;
            if run > 0 && (last != value || run == u16::MAX) {
                out.write_all(&run.to_le_bytes())?;
                out.write_all(&[last])?;
                run = 0;
            }
            last = value;
            run += 1;
        }
    }
    out.write_all(&run.to_le_bytes())?;
    out.write_all(&[last])?;
    out.flush()?;
    assert!(count > 0);
    println!("{count} shadow cells at 240 m sampling");
    Ok(())
}
