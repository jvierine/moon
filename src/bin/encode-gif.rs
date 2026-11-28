// A single global GIF palette preserves the same scientific colour scale in every frame.
use anyhow::{ensure, Result};
use rustplotlib::*;
use std::{borrow::Cow, fs::File, path::Path};
fn main() -> Result<()> {
    let a: Vec<_> = std::env::args().collect();
    let p = Path::new(&a[1]);
    let out = File::create(&a[2])?;
    let first = image::open(p.join("frame-000.png"))?.to_rgb8();
    let input_size = first.dimensions();
    let width = 1100u32;
    let height = (input_size.1 as f64 * width as f64 / input_size.0 as f64).round() as u32;
    let mut palette = vec![];
    for i in 0..32 {
        let v = (255. * i as f64 / 31.).round() as u8;
        palette.extend([v, v, v]);
    }
    let sc = Scale::new(
        [-3., 45.],
        Normalization::Linear,
        lunar_sar::power_colormap(),
    )?;
    for i in 0..224 {
        let c = sc
            .map(-3. + 48. * i as f64 / 223.)
            .expect("finite palette coordinate");
        palette.extend_from_slice(&c[..3]);
    }
    let mut lut = vec![0u8; 32768];
    for r in 0..32 {
        for g in 0..32 {
            for b in 0..32 {
                let rgb = [
                    r as f64 * 255. / 31.,
                    g as f64 * 255. / 31.,
                    b as f64 * 255. / 31.,
                ];
                let index = (0..256)
                    .min_by_key(|i| {
                        (0..3)
                            .map(|k| (rgb[k] - palette[3 * i + k] as f64).powi(2))
                            .sum::<f64>() as u64
                    })
                    .unwrap();
                lut[(r << 10) | (g << 5) | b] = index as u8;
            }
        }
    }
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
                let q = |v: u8| ((v as usize * 31 + 127) / 255).min(31);
                lut[(q(p[0]) << 10) | (q(p[1]) << 5) | q(p[2])]
            })
            .collect();
        let frame = gif::Frame {
            width: width as u16,
            height: height as u16,
            delay: 65,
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
    println!("Verified looping GIF: {count} frames, {width}x{height}, 0.65 seconds/frame, fixed global palette");
    Ok(())
}
