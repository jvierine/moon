//! Build with rustc --crate-type cdylib --target wasm32-unknown-unknown -O sphere.rs.
const SLICES: usize = 192;
const STACKS: usize = 96;
const FLOATS: usize = SLICES * STACKS * 30;
static mut MESH: [f32; FLOATS] = [0.; FLOATS];

#[no_mangle]
pub extern "C" fn mesh_len() -> usize {
    FLOATS
}

#[no_mangle]
pub extern "C" fn build_mesh() -> *const f32 {
    let mesh = (&raw mut MESH).cast::<f32>();
    let mut offset = 0;
    for row in 0..STACKS {
        for col in 0..SLICES {
            for (dx, dy) in [(0, 0), (1, 0), (1, 1), (0, 0), (1, 1), (0, 1)] {
                let u = (col + dx) as f32 / SLICES as f32;
                let v = (row + dy) as f32 / STACKS as f32;
                let lon = (u - 0.5) * std::f32::consts::TAU;
                let lat = (v - 0.5) * std::f32::consts::PI;
                let vertex = [
                    lat.cos() * lon.sin(),
                    lat.sin(),
                    lat.cos() * lon.cos(),
                    u,
                    v,
                ];
                unsafe {
                    mesh.add(offset)
                        .copy_from_nonoverlapping(vertex.as_ptr(), 5)
                };
                offset += 5;
            }
        }
    }
    mesh
}
