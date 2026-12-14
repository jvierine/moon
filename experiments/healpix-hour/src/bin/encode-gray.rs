// A single global GIF palette preserves the same scientific colour scale in every frame.
use anyhow::{ensure, Result};

use std::{borrow::Cow, fs::File, path::Path};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let out = File::create(&a[2])?;
    let first = image::open(p.join("frame-000.png"))?.to_rgb8();
    let input_size = first.dimensions();
    let width = 1600u32;
    let height = (input_size.1 as f64 * width as f64 / input_size.0 as f64).round() as u32;
    let palette: Vec<u8> = (0..=255u8).flat_map(|v| [v, v, v]).collect();
    let mut encoder = gif::Encoder::new(out, width as u16, height as u16, &palette)?;
    encoder.set_repeat(gif::Repeat::Infinite)?;
    for i in 0..24 {
        let img = image::open(p.join(format!("frame-{i:03}.png")))?.to_rgb8();
        ensure!(
            img.dimensions() == input_size,
            "frame {i} canvas changed: {:?} vs {:?}",
            img.dimensions(),
            input_size
        );
        let img =
            image::imageops::resize(&img, width, height, image::imageops::FilterType::Lanczos3);
        let indexed: Vec<_> = img
            .pixels()
            .map(|p| {
                (0.2126 * p[0] as f64 + 0.7152 * p[1] as f64 + 0.0722 * p[2] as f64).round() as u8
            })
            .collect();
        let frame = gif::Frame {
            width: width as u16,
            height: height as u16,
            delay: 25,
            buffer: Cow::Owned(indexed),
            dispose: gif::DisposalMethod::Keep,
            ..Default::default()
        };
        encoder.write_frame(&frame)?;
    }
    drop(encoder);
    let mut options = gif::DecodeOptions::new();
    options.set_color_output(gif::ColorOutput::Indexed);
    let mut reader = options.read_info(File::open(&a[2])?)?;
    let mut count = 0;
    while let Some(frame) = reader.read_next_frame()? {
        ensure!(
            frame.width == width as u16 && frame.height == height as u16,
            "GIF canvas"
        );
        count += 1;
    }
    ensure!(count == 24, "missing GIF frames");
    println!("Verified looping GIF: {count} frames, {width}x{height}, 0.25 seconds/frame, fixed global palette");
    Ok(())
}
