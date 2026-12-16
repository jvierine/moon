//! WebGL2 globe for the 440 MHz lunar radar map.
//!
//! The fragment shader ray-casts a unit sphere, converts each pixel to longitude and latitude
//! and samples a virtual texture: an indirection texture over the finest tile grid names, for
//! every cell, the finest loaded tile covering it (its layer in a texture array and its level).
//! Tiles (see map-tiles) are fetched on demand for the view's level of detail, with all their
//! ancestors as fallbacks, and evicted least-recently-used when the array is full.
//! Several layers (tile sets with the same layout, e.g. the radar map and an optical mosaic)
//! share the texture array; switching layers keeps the view and the other layer's tiles, so
//! toggling back and forth is immediate once both are loaded.
//! Optional label overlays (feature names, landing sites) are drawn on a 2-D canvas on top; see
//! the overlay module.
mod overlay;
mod shadow_sites;

use overlay::{Group, Overlay, View};
use rustplotlib::ColorMap;
use std::{
    cell::RefCell,
    collections::{HashMap, HashSet},
    f64::consts::PI,
    rc::Rc,
};
use wasm_bindgen::{prelude::*, JsCast};
use wasm_bindgen_futures::{spawn_local, JsFuture};
use web_sys::{
    CanvasRenderingContext2d, HtmlCanvasElement, PointerEvent, Response,
    WebGl2RenderingContext as GL, WebGlProgram, WebGlTexture, WheelEvent,
};

const T: usize = 180;
const LAYERS: i32 = 1024;
const MAX_PENDING: usize = 24;

type Key = (u32, u32, u32);
/// Layer index and tile key.
type LKey = (usize, Key);

struct Layer {
    base: String,
    enc: (f64, f64),
    unit: String,
    disp: (f64, f64),
    /// Tiles listed in index.json; when present, only these are requested.
    exists: Option<HashSet<Key>>,
    packed_offsets: Option<HashMap<Key, usize>>,
    /// Finest tile level of this layer (layers may differ; zoomed in further, its finest tiles
    /// are magnified).
    zmax: u32,
}

struct Tile {
    slot: i32,
    used: u64,
    data: Vec<u8>,
}

struct Globe {
    gl: GL,
    prog: WebGlProgram,
    atlas: WebGlTexture,
    ind: WebGlTexture,
    canvas: HtmlCanvasElement,
    zmax: u32,
    layers: Vec<Layer>,
    active: usize,
    tiles: HashMap<LKey, Tile>,
    pending: HashSet<LKey>,
    missing: HashSet<LKey>,
    free: Vec<i32>,
    frame: u64,
    ind_dirty: bool,
    lon0: f64,
    lat0: f64,
    scale: f64,
    invert_ratio: bool,
    flatten_core: bool,
    grid: bool,
    shadows_on: bool,
    shadow_masks: [WebGlTexture; 4],
    field: WebGlTexture,
    polar_crop: WebGlTexture,
    native: HashMap<usize, Vec<u8>>,
    native_channel: i32,
    lut: WebGlTexture,
    palette: String,
    /// Active pointers (id -> device-pixel position) for drag and pinch.
    pointers: HashMap<i32, (f64, f64)>,
    overlay: Overlay,
}

/// Colormaps offered in the viewer, by name, from rustplotlib's palettes. Gray (black low,
/// white high) is the default for power.
fn palette(name: &str) -> ColorMap {
    match name {
        "inferno" => ColorMap::inferno(),
        "plasma" => ColorMap::plasma(),
        "turbo" => ColorMap::turbo(),
        "storm" => ColorMap::storm(),
        "ember" => ColorMap::ember(),
        "estuary" => ColorMap::estuary(),
        "nipy_spectral" => ColorMap::nipy_spectral(),
        _ => ColorMap::new(vec![[0., 0., 0.], [1., 1., 1.]]).expect("valid gray endpoints"),
    }
}

fn window() -> web_sys::Window {
    web_sys::window().expect("window")
}

fn compile(gl: &GL, kind: u32, src: &str) -> Result<web_sys::WebGlShader, JsValue> {
    let s = gl.create_shader(kind).ok_or("shader")?;
    gl.shader_source(&s, src);
    gl.compile_shader(&s);
    if !gl
        .get_shader_parameter(&s, GL::COMPILE_STATUS)
        .as_bool()
        .unwrap_or(false)
    {
        return Err(gl.get_shader_info_log(&s).unwrap_or_default().into());
    }
    Ok(s)
}

const VERTEX: &str = "#version 300 es
void main() {
  vec2 p = vec2(float((gl_VertexID << 1) & 2), float(gl_VertexID & 2));
  gl_Position = vec4(p * 2.0 - 1.0, 0.0, 1.0);
}";

const FRAGMENT: &str = "#version 300 es
precision highp float;
precision highp int;
precision highp usampler2D;
precision highp sampler2DArray;
uniform vec2 res;
uniform float scale;
uniform mat3 rot;
uniform usampler2D ind;
uniform sampler2DArray atlas;
uniform ivec2 cells;
uniform vec2 enc;
uniform vec2 disp;
uniform int coreChannel;
uniform int colorRatio;
uniform float grid;
uniform float shadows;
uniform float pixelRatio;
uniform sampler2D wideNorth;
uniform sampler2D wideSouth;
uniform sampler2D northShadow;
uniform sampler2D southShadow;
uniform sampler2D polarCrop;
uniform sampler2D fields;
uniform vec4 fieldTrig[19];
uniform int fieldMask;
uniform int polarChannel;
uniform sampler2D lut;
out vec4 color;
const float PI = 3.141592653589793;
const float T = 180.0;
// Avoid aliasing single-look speckle at scales where the globe pyramid
// already integrates many native samples per screen pixel.
void detail(inout float primary, inout float ratio, vec2 sampleCode,
            vec2 pos, float side, float pitch){
  if(sampleCode.r < 0.5) return;
  if(colorRatio==0){primary=sampleCode.r;return;}
  if(sampleCode.g < 0.5) return;
  vec2 inside=min(pos,side-pos);
  float border=smoothstep(0.,min(192.,0.14*side),min(inside.x,inside.y));
  float resolved=smoothstep(0.55,1.15,scale*pitch/1737.4);
  float w=(primary<0.5 || ratio<0.5) ? 1. : border*resolved;
  primary=mix(primary,sampleCode.r,w);
  ratio=mix(ratio,sampleCode.g,w);
}
// Sample both sides of the contour in screen space. Keep stroke widths
// in CSS pixels and use the original mask gradients for mip selection.
float shadowAt(vec2 xy, vec2 dx, vec2 dy, bool north) {
  if(max(abs(xy.x),abs(xy.y))<304.0){
    vec2 uv=0.5+xy/608.0;
    return north ? textureGrad(northShadow,uv,dx/608.0,dy/608.0).r
                 : textureGrad(southShadow,uv,dx/608.0,dy/608.0).r;
  }
  if(max(abs(xy.x),abs(xy.y))>=770.4) return 0.0;
  vec2 uv=0.5+xy/1540.8;
  return north ? textureGrad(wideNorth,uv,dx/1540.8,dy/1540.8).r
               : textureGrad(wideSouth,uv,dx/1540.8,dy/1540.8).r;
}
void main() {
  vec2 p = (gl_FragCoord.xy - 0.5 * res) / scale;
  float r2 = dot(p, p);
  if (r2 > 1.0) { color = vec4(0.0, 0.0, 0.0, 1.0); return; }
  vec3 c = vec3(p, sqrt(1.0 - r2));
  vec3 b = rot * c;
  float lon = atan(b.y, b.x);
  float lat = asin(clamp(b.z, -1.0, 1.0));
  float u = (lon + PI) / (2.0 * PI);
  float v = (0.5 * PI - lat) / PI;
  ivec2 cell = clamp(ivec2(vec2(u, v) * vec2(cells)), ivec2(0), cells - 1);
  uvec4 e = texelFetch(ind, cell, 0);
  float code = 0.0;
  float ratioCode = 0.0;
  if (e.a > 0u) {
    float n = exp2(float(e.b));
    vec2 f = fract(vec2(u * 2.0 * n, v * n));
    f = (f * (T - 1.0) + 0.5) / T;
    vec2 pairCode = texture(atlas, vec3(f, float(e.r + 256u * e.g))).rg * 255.0;
    code=pairCode.r;
    ratioCode=pairCode.g;
  }
  for(int i=0;i<18;i++){
    if((fieldMask & (1<<i))==0)continue;
    vec4 t=fieldTrig[i];
    float a=b.x*t.y+b.y*t.x;
    float d=t.w*a+t.z*b.z;
    if(d<0.93)continue;
    vec2 xy=1737.4*sqrt(2.0/(1.0+d))*vec2(-b.x*t.x+b.y*t.y,t.w*b.z-t.z*a);
    float side=i<6?1800.0:(i==17?2560.0:400.0);
    vec2 pos=xy*(i<6?2.0:4.0)+side*0.5;
    if(all(greaterThanEqual(pos,vec2(0.))) && all(lessThan(pos,vec2(side)))){
      vec2 v=texelFetch(fields,ivec2(pos)+(i<6?1800*ivec2(i%3,i/3):i==17?ivec2(0,4000):ivec2((i-6)*400,3600)),0).rg*255.;
      detail(code,ratioCode,v,pos,side,i<6?0.5:0.25);
    }
  }
  if (polarChannel >= 0 && lat < -0.45) {
    vec4 t=fieldTrig[18];
    float a=b.x*t.y+b.y*t.x;
    float k=1737.4*sqrt(2.0/(1.0+t.w*a+t.z*b.z));
    vec2 xy=k*vec2(-b.x*t.x+b.y*t.y,t.w*b.z-t.z*a);
    vec2 st=(xy+vec2(820.0))/1640.0;
    if (all(greaterThanEqual(st,vec2(0.0))) && all(lessThan(st,vec2(1.0)))) {
      vec2 value=texelFetch(polarCrop,ivec2(st*6560.0),0).rg*255.0;
      detail(code,ratioCode,value,st*6560.,6560.,0.25);
    }
  }
  vec3 col;
  float dbColor=0.;
  if (code < 0.5) {
    col = vec3(0.10, 0.10, 0.11) * (0.5 + 0.5 * c.z);
  } else {
    float db = enc.x + (code - 1.0) / 254.0 * (enc.y - enc.x);
    // Oct 18 mean bistatic direction in MOON_ME. Smooth approximation to
    // 1-degree annular medians outside the unresolved specular bin.
    if(coreChannel>0){
      float angle=degrees(acos(clamp(dot(b,vec3(0.99328396,-0.01454444,-0.11478427)),-1.0,1.0)));
      vec2 law=coreChannel==1 ? vec2(11.8,15.0) : vec2(5.8,10.5);
      float x=angle/law.y;
      db-=law.x*exp(-x*x)*(1.0-smoothstep(22.0,32.0,angle));
    }
    dbColor=db;
    float t = clamp((db - disp.x) / (disp.y - disp.x), 0.0, 1.0);
    col = texture(lut, vec2(t * (255.0 / 256.0) + 0.5 / 256.0, 0.5)).rgb;
  }
  if(colorRatio!=0 && code>=0.5){
    float light=clamp((dbColor-disp.x)/(disp.y-disp.x),0.,1.);
    col=vec3(light);
    if(ratioCode>=1.){
      float ratioDb=-16.+38.*(ratioCode-1.)/254.;
      float u=8.*clamp(pow(10.,float(colorRatio)*ratioDb/10.),0.,1.);
      vec3 stops[9]=vec3[9](vec3(139,116,214),vec3(110,130,215),vec3(67,140,220),vec3(28,161,144),vec3(159,131,38),vec3(215,115,44),vec3(217,104,103),vec3(218,100,136),vec3(213,96,173));
      int i=min(int(u),7);
      vec3 tint=mix(stops[i],stops[i+1],u-float(i))/255.;
      float sat=clamp((light-0.15)/0.18,0.,1.);
      col+=sat*1.8*min(light,1.-light)*(tint-dot(tint,vec3(.299,.587,.114)));
    }
  }
  if (shadows > 0.5 && abs(b.z) > 0.81) {
    vec2 xy=2.0*1737.4*vec2(b.y,sign(b.z)*b.x)/(1.0+abs(b.z));
    vec2 dx=dFdx(xy), dy=dFdy(xy);
    bool north=b.z>0.0;
    float m=shadowAt(xy,dx,dy,north);
    vec2 low=vec2(m), high=vec2(m);
    for(int i=0;i<8;i++){
      float theta=float(i)*PI/4.0;
      vec2 d=pixelRatio*(dx*cos(theta)+dy*sin(theta));
      vec2 samplePair=vec2(shadowAt(xy+0.87*d,dx,dy,north),
                           shadowAt(xy+1.85*d,dx,dy,north));
      low=min(low,samplePair);
      high=max(high,samplePair);
    }
    vec2 edge=smoothstep(vec2(0.20),vec2(0.67),high)*
              (1.0-smoothstep(vec2(0.33),vec2(0.80),low));
    col=mix(col,vec3(0.035,0.021,0.0),0.94*max(edge.x,edge.y));
    col=mix(col,vec3(1.0,0.81,0.05),edge.x);
  }
  if (grid > 0.5) {
    vec2 d = vec2(lon, lat) * (18.0 / PI);
    vec2 w = max(fwidth(d), vec2(1e-6));
    vec2 g = abs(fract(d + 0.5) - 0.5) / w;
    float line = 1.0 - smoothstep(0.0, 1.0, min(g.x, g.y));
    col = mix(col, vec3(0.95, 0.65, 0.2), 0.6 * line);
  }
  color = vec4(col, 1.0);
}";

impl Globe {
    fn size(&self) -> (f64, f64) {
        (self.canvas.width() as f64, self.canvas.height() as f64)
    }

    /// Body-fixed east, north and up unit vectors at the view centre.
    fn basis(&self) -> [[f64; 3]; 3] {
        let (lo, la) = (self.lon0, self.lat0);
        [
            [-lo.sin(), lo.cos(), 0.],
            [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()],
            [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()],
        ]
    }

    /// Longitude and latitude (degrees) under a device pixel (origin top-left), if on the Moon.
    fn lonlat(&self, px: f64, py: f64) -> Option<(f64, f64)> {
        let (w, h) = self.size();
        let (x, y) = ((px - 0.5 * w) / self.scale, (0.5 * h - py) / self.scale);
        let r2 = x * x + y * y;
        if r2 > 1. {
            return None;
        }
        let z = (1. - r2).sqrt();
        let [e, n, u] = self.basis();
        let b: Vec<f64> = (0..3).map(|k| x * e[k] + y * n[k] + z * u[k]).collect();
        Some((
            b[1].atan2(b[0]).to_degrees(),
            b[2].clamp(-1., 1.).asin().to_degrees(),
        ))
    }

    fn view(&self) -> View {
        let (w, h) = self.size();
        let [e, n, u] = self.basis();
        View {
            e,
            n,
            u,
            scale: self.scale,
            w,
            h,
            dpr: window().device_pixel_ratio(),
        }
    }

    fn tile_of(&self, z: u32, lon: f64, lat: f64) -> Key {
        let nx = 2u32 << z;
        let ny = 1u32 << z;
        let x = (((lon + 180.) / 360. * nx as f64).floor() as i64).clamp(0, nx as i64 - 1) as u32;
        let y = (((90. - lat) / 180. * ny as f64).floor() as i64).clamp(0, ny as i64 - 1) as u32;
        (z, x, y)
    }

    fn level(&self) -> u32 {
        let z = (self.scale * PI / T as f64).log2().ceil();
        z.clamp(0., self.layer().zmax.min(self.zmax) as f64) as u32
    }

    fn polar_channel(&self) -> i32 {
        // Keep the same regional framing on short screens as on high-DPI screens.
        let (w, h) = self.size();
        if self.scale < 1700f64.min(1.4 * w.min(h)) {
            return -1;
        }
        let name = &self.layer().base;
        if name=="fast-color" {3} else if name.starts_with("fast-oc-sc-") {
            2
        } else if name.starts_with("fast-oc-") {
            0
        } else if name.starts_with("fast-sc-") {
            1
        } else {
            -1
        }
    }
    const FIELDS: [[f64; 2]; 18] = [
        [356.77, 49.84],
        [32.1519, 20.3954],
        [37.2592, -28.6088],
        [3.66312, -62.9241],
        [323.501, -31.2402],
        [325.315, 17.9808],
        [354.47, -70.64],
        [350.7, 51.62],
        [44.0136, -28.4414],
        [347.613, 49.4771],
        [356.772, 55.7759],
        [3.0391, 54.6312],
        [32.1519, 26.3315],
        [16.5305, -62.3292],
        [3.66312, -68.8601],
        [2.17, -72.584],
        [14.7861, -73.1828],
        [185.5181, -86.],
    ];
    fn field_address(lon: f64, lat: f64, id: usize) -> Option<usize> {
        let [lo, la] = Self::FIELDS[id];
        if (lat - la).abs() > 23. {
            return None;
        }
        let (s, c) = lat.to_radians().sin_cos();
        let (u, v) = (lon - lo).to_radians().sin_cos();
        let (a, b) = la.to_radians().sin_cos();
        let k = 1737.4 * (2. / (1. + a * s + b * c * v)).sqrt();
        let (half, res, width) = if id < 6 {
            (450., 2., 1800)
        } else if id == 17 {
            (320., 4., 2560)
        } else {
            (50., 4., 400)
        };
        let (x, y) = (k * c * u + half, k * (b * s - a * c * v) + half);
        if !(0.0..2. * half).contains(&x) || !(0.0..2. * half).contains(&y) {
            return None;
        }
        Some((y * res) as usize * width + (x * res) as usize)
    }
    fn native_address(lon: f64, lat: f64) -> Option<(usize, usize)> {
        if lat > -26. {
            return None;
        }
        let (s, c) = lat.to_radians().sin_cos();
        let (u, v) = (lon - 5.5181).to_radians().sin_cos();
        let (a, b) = (-66.9198_f64).to_radians().sin_cos();
        let k = 1737.4 * (2. / (1. + a * s + b * c * v)).sqrt();
        let x = k * c * u + 820.;
        let y = k * (b * s - a * c * v) + 820.;
        if !(0.0..1640.).contains(&x) || !(0.0..1640.).contains(&y) {
            return None;
        }
        let (i, j) = ((x * 4.) as usize, (y * 4.) as usize);
        Some((j / 820 * 8 + i / 820, j % 820 * 820 + i % 820))
    }

    /// Tiles for the current view (and all their ancestors), coarse first.
    fn needed(&self) -> Vec<Key> {
        let z = self.level();
        let (w, h) = self.size();
        let n = 32;
        let mut set = HashSet::new();
        for j in 0..=n {
            for i in 0..=n {
                if let Some((lon, lat)) =
                    self.lonlat(w * i as f64 / n as f64, h * j as f64 / n as f64)
                {
                    let depth = z;
                    for l in 0..=depth {
                        set.insert(self.tile_of(l, lon, lat));
                    }
                }
            }
        }
        if let Some((lon, lat)) = self.lonlat(0.5 * w, 0.5 * h) {
            for l in 0..=z {
                set.insert(self.tile_of(l, lon, lat));
            }
        }
        let (clon, clat) = (self.lon0.to_degrees(), self.lat0.to_degrees());
        let mut v: Vec<Key> = set.into_iter().collect();
        v.sort_by(|a, b| {
            let d = |k: &Key| {
                let n = (2u32 << k.0) as f64;
                let lon = -180. + (k.1 as f64 + 0.5) * 360. / n;
                let lat = 90. - (k.2 as f64 + 0.5) * 360. / n;
                (lon - clon).abs() + (lat - clat).abs()
            };
            a.0.cmp(&b.0).then(d(a).total_cmp(&d(b)))
        });
        // Bound the working set at very high latitudes where all meridians converge.
        v.truncate(LAYERS as usize);
        v
    }

    fn layer(&self) -> &Layer {
        &self.layers[self.active]
    }

    fn insert(&mut self, key: LKey, data: Vec<u8>, ratio:Option<&[u8]>) {
        let slot = match self.free.pop() {
            Some(s) => s,
            None => {
                let active = self.active;
                let victim = self
                    .tiles
                    .iter()
                    .filter(|(k, t)| (k.0 != active || k.1 .0 > 1) && t.used < self.frame)
                    .min_by_key(|(k, t)| (k.0 == active, t.used))
                    .map(|(k, _)| *k);
                match victim {
                    Some(k) => self.tiles.remove(&k).unwrap().slot,
                    None => return,
                }
            }
        };
        let gl = &self.gl;
        gl.bind_texture(GL::TEXTURE_2D_ARRAY, Some(&self.atlas));
        gl.pixel_storei(GL::UNPACK_ALIGNMENT, 1);
        let packed:Vec<u8>=data.iter().enumerate().flat_map(|(i,&v)|[v,ratio.and_then(|r|r.get(i)).copied().unwrap_or(0)]).collect();
        let _ = gl.tex_sub_image_3d_with_opt_u8_array(
            GL::TEXTURE_2D_ARRAY,
            0,
            0,
            0,
            slot,
            T as i32,
            T as i32,
            1,
            GL::RG,
            GL::UNSIGNED_BYTE,
            Some(&packed),
        );
        self.tiles.insert(
            key,
            Tile {
                slot,
                used: self.frame,
                data,
            },
        );
        if key.0 == self.active {
            self.ind_dirty = true;
        }
    }

    /// Finest loaded tile covering a finest-level cell.
    fn best(&self, cx: u32, cy: u32) -> Option<(Key, &Tile)> {
        (0..=self.zmax).rev().find_map(|z| {
            let k = (z, cx >> (self.zmax - z), cy >> (self.zmax - z));
            self.tiles.get(&(self.active, k)).map(|t| (k, t))
        })
    }

    fn rebuild_indirection(&mut self) {
        let (gw, gh) = (2u32 << self.zmax, 1u32 << self.zmax);
        let mut buf = vec![0u8; (gw * gh * 4) as usize];
        for cy in 0..gh {
            for cx in 0..gw {
                if let Some(((z, _, _), t)) = self.best(cx, cy) {
                    let o = ((cy * gw + cx) * 4) as usize;
                    buf[o] = (t.slot & 255) as u8;
                    buf[o + 1] = (t.slot >> 8) as u8;
                    buf[o + 2] = z as u8;
                    buf[o + 3] = 1;
                }
            }
        }
        let gl = &self.gl;
        gl.bind_texture(GL::TEXTURE_2D, Some(&self.ind));
        gl.pixel_storei(GL::UNPACK_ALIGNMENT, 1);
        let _ = gl.tex_image_2d_with_i32_and_i32_and_i32_and_format_and_type_and_opt_u8_array(
            GL::TEXTURE_2D,
            0,
            GL::RGBA8UI as i32,
            gw as i32,
            gh as i32,
            0,
            GL::RGBA_INTEGER,
            GL::UNSIGNED_BYTE,
            Some(&buf),
        );
        self.ind_dirty = false;
    }

    /// Mapped value of the active layer (radar: dB relative to the map median) at a surface
    /// point, from loaded tiles.
    fn value(&self, lon: f64, lat: f64) -> Option<(f64, u32)> {
        if self.native_channel >= 0 && self.native_channel == self.polar_channel() {
            let resolved = |pitch:f64| self.native_channel != 3 || self.scale * pitch > 0.55 * 1737.4;
            if let Some((tile, i)) = Self::native_address(lon, lat).filter(|_|resolved(0.25)) {
                if let Some(&code) = self
                    .native
                    .get(&tile)
                    .map(|data| &data[i])
                    .filter(|&&c| c > 0)
                {
                    let enc = self.layer().enc;
                    return Some((
                        enc.0 + (code as f64 - 1.) / 254. * (enc.1 - enc.0),
                        u32::MAX,
                    ));
                }
            }
            for t in (0..18).rev() {
                if !resolved(if t<6 {0.5}else{0.25}) {continue;}
                if let Some(i) = Self::field_address(lon, lat, t) {
                    if let Some(&code) = self
                        .native
                        .get(&(64 + t))
                        .map(|data| &data[i])
                        .filter(|&&c| c > 0)
                    {
                        let enc = self.layer().enc;
                        return Some((
                            enc.0 + (code as f64 - 1.) / 254. * (enc.1 - enc.0),
                            u32::MAX
                                - if t == 17 {
                                    0
                                } else if t >= 6 {
                                    2
                                } else {
                                    1
                                },
                        ));
                    }
                }
            }
        }
        let (gw, gh) = (2u32 << self.zmax, 1u32 << self.zmax);
        let (u, v) = ((lon + 180.) / 360., (90. - lat) / 180.);
        let cx = ((u * gw as f64) as u32).min(gw - 1);
        let cy = ((v * gh as f64) as u32).min(gh - 1);
        let ((z, tx, ty), t) = self.best(cx, cy)?;
        let n = (1u64 << z) as f64;
        let i = (((u * 2. * n - tx as f64) * T as f64) as usize).min(T - 1);
        let j = (((v * n - ty as f64) * T as f64) as usize).min(T - 1);
        let code = t.data[j * T + i];
        let enc = self.layer().enc;
        (code > 0).then(|| (enc.0 + (code as f64 - 1.) / 254. * (enc.1 - enc.0), z))
    }

    /// Zoom by `factor` keeping the surface point at device offset (ox, oy) from the canvas
    /// centre fixed on screen.
    fn zoom_at(&mut self, ox: f64, oy: f64, factor: f64) {
        let (w, h) = self.size();
        let s0 = self.scale;
        let s1 = (s0 * factor).clamp(0.2 * w.min(h), 2.0e5);
        let k = 1. / s0 - 1. / s1;
        // Anchoring the cursor in longitude needs a longitude step of 1 / cos(latitude), which
        // spins the north-up view near the poles; fade it out above about 70 degrees, so zooming
        // there is about the centre in longitude.
        let c = self.lat0.cos();
        let fade = ((c - 0.2) / 0.3).clamp(0., 1.);
        self.lon0 += fade * ox * k / c.max(0.05);
        self.lat0 = (self.lat0 - oy * k).clamp(-89.99f64.to_radians(), 89.99f64.to_radians());
        self.scale = s1;
    }

    fn upload_lut(&self) {
        let map = palette(&self.palette);
        let rgba: Vec<u8> = (0..256)
            .flat_map(|i| {
                let c = map.sample(i as f64 / 255.);
                [c[0], c[1], c[2], 255]
            })
            .collect();
        let gl = &self.gl;
        gl.bind_texture(GL::TEXTURE_2D, Some(&self.lut));
        gl.pixel_storei(GL::UNPACK_ALIGNMENT, 1);
        let _ = gl.tex_image_2d_with_i32_and_i32_and_i32_and_format_and_type_and_opt_u8_array(
            GL::TEXTURE_2D,
            0,
            GL::RGBA8 as i32,
            256,
            1,
            0,
            GL::RGBA,
            GL::UNSIGNED_BYTE,
            Some(&rgba),
        );
        self.draw_colorbar();
    }

    /// Horizontal colorbar for the current palette and display range on the canvas
    /// with id "colorbar": gradient, ticks every 1, 2 or 5 dB, and labels.
    fn draw_colorbar(&self) {
        let Some(c) = window()
            .document()
            .and_then(|d| d.get_element_by_id("colorbar"))
        else {
            return;
        };
        let Ok(c) = c.dyn_into::<HtmlCanvasElement>() else {
            return;
        };
        let dpr = window().device_pixel_ratio();
        let (w, h) = (
            c.client_width() as f64 * dpr,
            c.client_height() as f64 * dpr,
        );
        if w < 2. || h < 2. {
            return;
        }
        c.set_width(w as u32);
        c.set_height(h as u32);
        let Ok(Some(ctx)) = c.get_context("2d") else {
            return;
        };
        let Ok(ctx) = ctx.dyn_into::<CanvasRenderingContext2d>() else {
            return;
        };
        let map = palette(&self.palette);
        let (pad, bar) = (6. * dpr, 10. * dpr);
        ctx.clear_rect(0., 0., w, h);
        let span = w - 2. * pad;
        for i in 0..span as usize {
            let rgb = map.sample(i as f64 / (span - 1.).max(1.));
            ctx.set_fill_style_str(&format!("rgb({},{},{})", rgb[0], rgb[1], rgb[2]));
            ctx.fill_rect(pad + i as f64, 0., 1.5, bar);
        }
        let (lo, hi) = self.layer().disp;
        let step = [1., 2., 5., 10., 20., 50., 100.]
            .into_iter()
            .find(|s| (hi - lo) / s <= 6.)
            .unwrap_or(200.);
        ctx.set_fill_style_str("#ddd");
        ctx.set_stroke_style_str("#ddd");
        ctx.set_font(&format!("{}px system-ui, sans-serif", (11. * dpr).round()));
        ctx.set_text_align("center");
        ctx.set_text_baseline("top");
        let mut v = (lo / step).ceil() * step;
        while v <= hi + 1e-9 {
            let x = pad + span * (v - lo) / (hi - lo);
            ctx.begin_path();
            ctx.move_to(x, bar);
            ctx.line_to(x, bar + 3. * dpr);
            ctx.stroke();
            let _ = ctx.fill_text(&format!("{}", v.round() as i64), x, bar + 4. * dpr);
            v += step;
        }
    }

    fn rotate_by(&mut self, dx: f64, dy: f64) {
        self.lon0 -= dx / self.scale / self.lat0.cos().max(0.05);
        self.lat0 =
            (self.lat0 + dy / self.scale).clamp(-89.99f64.to_radians(), 89.99f64.to_radians());
    }

    fn draw(&mut self) {
        let dpr = window().device_pixel_ratio();
        let (cw, ch) = (
            (self.canvas.client_width() as f64 * dpr) as u32,
            (self.canvas.client_height() as f64 * dpr) as u32,
        );
        if cw != self.canvas.width() || ch != self.canvas.height() {
            self.canvas.set_width(cw);
            self.canvas.set_height(ch);
        }
        if self.ind_dirty {
            self.rebuild_indirection();
        }
        let gl = &self.gl;
        gl.viewport(0, 0, cw as i32, ch as i32);
        gl.use_program(Some(&self.prog));
        let loc = |n: &str| gl.get_uniform_location(&self.prog, n);
        gl.uniform1f(loc("pixelRatio").as_ref(), dpr as f32);
        gl.uniform2f(loc("res").as_ref(), cw as f32, ch as f32);
        gl.uniform1f(loc("scale").as_ref(), self.scale as f32);
        let [e, n, u] = self.basis();
        let m: Vec<f32> = e.iter().chain(&n).chain(&u).map(|v| *v as f32).collect();
        gl.uniform_matrix3fv_with_f32_array(loc("rot").as_ref(), false, &m);
        gl.uniform2i(
            loc("cells").as_ref(),
            (2u32 << self.zmax) as i32,
            (1u32 << self.zmax) as i32,
        );
        let (enc, disp) = (self.layer().enc, self.layer().disp);
        gl.uniform2f(loc("enc").as_ref(), enc.0 as f32, enc.1 as f32);
        gl.uniform2f(loc("disp").as_ref(), disp.0 as f32, disp.1 as f32);
        let name = &self.layer().base;
        gl.uniform1i(loc("colorRatio").as_ref(), match name.as_str() {
            "fast-color" => if self.invert_ratio {1} else {-1},
            "jro-color" => -1,
            _ => 0,
        });
        let channel = if !self.flatten_core {
            0
        } else if name.starts_with("fast-oc-v") || name=="fast-color" {
            1
        } else if name.starts_with("fast-sc-v") {
            2
        } else {
            0
        };
        gl.uniform1i(loc("coreChannel").as_ref(), channel);
        gl.uniform1f(loc("grid").as_ref(), if self.grid { 1. } else { 0. });
        gl.active_texture(GL::TEXTURE5);
        gl.bind_texture(GL::TEXTURE_2D, Some(&self.polar_crop));
        gl.active_texture(GL::TEXTURE8);
        gl.bind_texture(GL::TEXTURE_2D, Some(&self.field));
        gl.uniform1i(loc("fields").as_ref(), 8);
        let mut mask = 0;
        if self.native_channel >= 0 && self.native_channel == self.polar_channel() {
            for i in 0..18 {
                if self.native.contains_key(&(64 + i)) {
                    mask |= 1 << i;
                }
            }
        }
        gl.uniform1i(loc("fieldMask").as_ref(), mask);
        gl.uniform1i(loc("polarCrop").as_ref(), 5);
        gl.uniform1i(
            loc("polarChannel").as_ref(),
            if self.native_channel == self.polar_channel() {
                self.native_channel
            } else {
                -1
            },
        );
        gl.uniform1f(
            loc("shadows").as_ref(),
            if self.shadows_on { 1. } else { 0. },
        );
        for (i, name) in ["northShadow", "southShadow", "wideNorth", "wideSouth"]
            .iter()
            .enumerate()
        {
            let unit = [3, 4, 6, 7][i];
            gl.active_texture(GL::TEXTURE0 + unit);
            gl.bind_texture(GL::TEXTURE_2D, Some(&self.shadow_masks[i]));
            gl.uniform1i(loc(name).as_ref(), unit as i32);
        }
        gl.active_texture(GL::TEXTURE0);
        gl.bind_texture(GL::TEXTURE_2D_ARRAY, Some(&self.atlas));
        gl.uniform1i(loc("atlas").as_ref(), 0);
        gl.active_texture(GL::TEXTURE1);
        gl.bind_texture(GL::TEXTURE_2D, Some(&self.ind));
        gl.uniform1i(loc("ind").as_ref(), 1);
        gl.active_texture(GL::TEXTURE2);
        gl.bind_texture(GL::TEXTURE_2D, Some(&self.lut));
        gl.uniform1i(loc("lut").as_ref(), 2);
        gl.draw_arrays(GL::TRIANGLES, 0, 3);
        let view = self.view();
        self.overlay.draw(&view);
    }
}

async fn fetch_bytes(url: &str) -> Option<Vec<u8>> {
    let resp: Response = JsFuture::from(window().fetch_with_str(url))
        .await
        .ok()?
        .dyn_into()
        .ok()?;
    if !resp.ok() {
        return None;
    }
    let buf = JsFuture::from(resp.array_buffer().ok()?).await.ok()?;
    Some(js_sys::Uint8Array::new(&buf).to_vec())
}

async fn fetch_tile(url: &str, offset: Option<usize>) -> Option<Vec<u8>> {
    let Some(start) = offset else {
        return fetch_bytes(url).await;
    };
    let headers = web_sys::Headers::new().ok()?;
    headers
        .set("Range", &format!("bytes={start}-{}", start + T * T - 1))
        .ok()?;
    let options = web_sys::RequestInit::new();
    options.set_headers_headers(&headers);
    let resp: Response = JsFuture::from(window().fetch_with_str_and_init(url, &options))
        .await
        .ok()?
        .dyn_into()
        .ok()?;
    if resp.status() != 206 {
        return None;
    }
    let buf = JsFuture::from(resp.array_buffer().ok()?).await.ok()?;
    Some(js_sys::Uint8Array::new(&buf).to_vec())
}

fn schedule(rc: &Rc<RefCell<Globe>>) {
    let requests: Vec<(LKey, String, Option<usize>)> = {
        let mut g = rc.borrow_mut();
        g.frame += 1;
        let frame = g.frame;
        let a = g.active;
        let need: Vec<LKey> = g.needed().into_iter().map(|k| (a, k)).collect();
        for k in &need {
            if let Some(t) = g.tiles.get_mut(k) {
                t.used = frame;
            }
        }
        let room = MAX_PENDING.saturating_sub(g.pending.len());
        let new: Vec<LKey> = need
            .into_iter()
            .filter(|k| {
                !g.tiles.contains_key(k) && !g.pending.contains(k) && !g.missing.contains(k)
            })
            .filter(|k| {
                g.layers[k.0]
                    .exists
                    .as_ref()
                    .map_or(true, |e| e.contains(&k.1))
            })
            .take(room)
            .collect();
        for k in &new {
            g.pending.insert(*k);
        }
        new.into_iter()
            .map(|(l, k)| {
                let layer = &g.layers[l];
                if let Some(offset) = layer.packed_offsets.as_ref().and_then(|m| m.get(&k)) {
                    (
                        (l, k),
                        format!("{}/level-{}.pack", layer.base, k.0),
                        Some(*offset),
                    )
                } else {
                    (
                        (l, k),
                        format!("{}/{}/{}_{}.bin", layer.base, k.0, k.1, k.2),
                        None,
                    )
                }
            })
            .collect()
    };
    for (key, mut url, offset) in requests {
        let jro=url.starts_with("jro-color/");
        let color=jro || url.starts_with("fast-color/");
        let ratio=if color {
            let (alias,primary,auxiliary)=if jro {
                ("jro-color/", "jro-pol-v21/", "jro-ratio-v9")
            } else { ("fast-color/", "fast-oc-v11/", "fast-oc-sc-") };
            url=url.replacen(alias,primary,1);
            rc.borrow().layers.iter().find(|l|l.base.starts_with(auxiliary)).and_then(|l|Some((format!("{}/level-{}.pack",l.base,key.1.0),*l.packed_offsets.as_ref()?.get(&key.1)?)))
        }else{None};
        let rc = rc.clone();
        spawn_local(async move {
            let data = fetch_tile(&url, offset).await;
            let aux=if let Some((path,off))=ratio {fetch_tile(&path,Some(off)).await}else{None};
            let mut g = rc.borrow_mut();
            g.pending.remove(&key);
            match data {
                Some(d) if d.len() == T * T => g.insert(key, d,aux.as_deref()),
                _ => {
                    g.missing.insert(key);
                }
            }
        });
    }
}

fn set_readout(text: &str) {
    if let Some(el) = window()
        .document()
        .and_then(|d| d.get_element_by_id("readout"))
    {
        el.set_inner_html(text);
    }
}

#[wasm_bindgen]
pub struct Handle(Rc<RefCell<Globe>>);

#[wasm_bindgen]
impl Handle {
    /// Display range of the active layer, in its unit (radar: dB relative to the map median).
    pub fn set_display(&self, lo: f64, hi: f64) {
        let mut g = self.0.borrow_mut();
        let a = g.active;
        g.layers[a].disp = (lo, hi.max(lo + 0.1));
        g.draw_colorbar();
    }
    /// Number of layers that loaded.
    pub fn layer_count(&self) -> usize {
        self.0.borrow().layers.len()
    }
    /// Show layer i (in the order given to start), keeping the view.
    pub fn set_layer(&self, i: usize) {
        let mut g = self.0.borrow_mut();
        if i < g.layers.len() && i != g.active {
            g.active = i;
            g.ind_dirty = true;
            g.draw_colorbar();
        }
    }
    pub fn layer(&self) -> usize {
        self.0.borrow().active
    }
    /// Base URL of the active layer.
    pub fn layer_base(&self) -> String {
        self.0.borrow().layer().base.clone()
    }
    /// Unit of the active layer's values ("dB" or "DN").
    pub fn unit(&self) -> String {
        self.0.borrow().layer().unit.clone()
    }
    /// Encoded value range [lo, hi] of the active layer.
    pub fn encoding(&self) -> Vec<f64> {
        let e = self.0.borrow().layer().enc;
        vec![e.0, e.1]
    }
    /// Display range [lo, hi] of the active layer.
    pub fn display(&self) -> Vec<f64> {
        let d = self.0.borrow().layer().disp;
        vec![d.0, d.1]
    }
    /// Colormap by name: gray, inferno, plasma, turbo, storm, ember, estuary, nipy_spectral.
    pub fn set_palette(&self, name: &str) {
        let mut g = self.0.borrow_mut();
        g.palette = name.to_string();
        g.upload_lut();
    }
    pub fn radius_px(&self) -> f64 {
        self.0.borrow().scale
    }
    /// Redraw the colorbar (after its canvas becomes visible or changes size).
    pub fn redraw_colorbar(&self) {
        self.0.borrow().draw_colorbar();
    }
    pub fn plato_detail(&self) -> bool {
        let g = self.0.borrow();
        g.polar_channel() >= 0
            && Globe::field_address(g.lon0.to_degrees(), g.lat0.to_degrees(), 0).is_some()
    }
    pub fn south_detail(&self) -> bool {
        let g = self.0.borrow();
        g.polar_channel() >= 0 && g.lat0.to_degrees() < -79.
    }
    pub fn visible_native(&self) -> Result<Vec<usize>, JsValue> {
        let mut g = self.0.borrow_mut();
        let ch = g.polar_channel();
        let mut ids = Vec::new();
        if ch < 0 {
            return Ok(ids);
        }
        let (w, h) = g.size();
        for j in 0..=24 {
            for i in 0..=24 {
                if let Some((lon, lat)) = g.lonlat(w * i as f64 / 24., h * j as f64 / 24.) {
                    for t in 0..18 {
                        let id = ch as usize * 128 + 64 + t;
                        if !ids.contains(&id)
                            && (ch != g.native_channel || !g.native.contains_key(&(64 + t)))
                            && Globe::field_address(lon, lat, t).is_some()
                        {
                            ids.push(id);
                        }
                    }
                }
                if let Some((tile, _)) = g
                    .lonlat(w * i as f64 / 24., h * j as f64 / 24.)
                    .and_then(|(lon, lat)| Globe::native_address(lon, lat))
                {
                    let id = ch as usize * 128 + tile;
                    if !ids.contains(&id)
                        && (ch != g.native_channel || !g.native.contains_key(&tile))
                    {
                        ids.push(id);
                    }
                }
            }
        }
        if !ids.is_empty() && ch != g.native_channel {
            let gl = &g.gl;
            if gl
                .get_parameter(GL::MAX_TEXTURE_SIZE)?
                .as_f64()
                .unwrap_or(0.)
                < 6560.
            {
                return Ok(vec![]);
            }
            gl.active_texture(GL::TEXTURE5);
            gl.bind_texture(GL::TEXTURE_2D, Some(&g.polar_crop));
            gl.tex_image_2d_with_i32_and_i32_and_i32_and_format_and_type_and_opt_u8_array(
                GL::TEXTURE_2D,
                0,
                if ch==3 {GL::RG8}else{GL::R8} as i32,
                6560,
                6560,
                0,
                if ch==3 {GL::RG}else{GL::RED},
                GL::UNSIGNED_BYTE,
                None,
            )?;
            gl.active_texture(GL::TEXTURE8);
            gl.bind_texture(GL::TEXTURE_2D, Some(&g.field));
            gl.tex_image_2d_with_i32_and_i32_and_i32_and_format_and_type_and_opt_u8_array(
                GL::TEXTURE_2D,
                0,
                if ch==3 {GL::RG8}else{GL::R8} as i32,
                5400,
                6560,
                0,
                if ch==3 {GL::RG}else{GL::RED},
                GL::UNSIGNED_BYTE,
                None,
            )?;
            g.native.clear();
            g.native_channel = ch;
        }
        Ok(ids)
    }
    pub fn load_native(&self, id: usize, data: &[u8]) -> Result<(), JsValue> {
        let tile = id % 128;
        let (unit, side, cols, t) = if tile == 81 {
            (GL::TEXTURE8, 2560, 1, 0)
        } else if tile >= 70 {
            (GL::TEXTURE8, 400, 13, tile - 70)
        } else if tile >= 64 {
            (GL::TEXTURE8, 1800, 3, tile - 64)
        } else {
            (GL::TEXTURE5, 820, 8, tile)
        };
        if data.len() != side * side * (if id>=384 {2}else{1}) || id >= 512 || tile >= 82 {
            return Err("invalid native tile".into());
        }
        let mut g = self.0.borrow_mut();
        if g.native_channel != (id / 128) as i32 {
            return Ok(());
        }
        let gl = &g.gl;
        gl.active_texture(unit);
        gl.bind_texture(
            GL::TEXTURE_2D,
            Some(if tile >= 64 { &g.field } else { &g.polar_crop }),
        );
        gl.pixel_storei(GL::UNPACK_ALIGNMENT, 1);
        gl.tex_sub_image_2d_with_i32_and_i32_and_u32_and_type_and_opt_u8_array(
            GL::TEXTURE_2D,
            0,
            (t % cols * side) as i32,
            if tile == 81 {
                4000
            } else if tile >= 70 {
                3600
            } else {
                (t / cols * side) as i32
            },
            side as i32,
            side as i32,
            if id>=384 {GL::RG}else{GL::RED},
            GL::UNSIGNED_BYTE,
            Some(data),
        )?;
        g.native.insert(tile, if id>=384 {data.chunks_exact(2).map(|v| if v[1]>0 {v[0]}else{0}).collect()}else{data.to_vec()});
        Ok(())
    }

    pub fn set_shadows(&self, on: bool) {
        let mut g = self.0.borrow_mut();
        g.shadows_on = on;
    }
    pub fn set_catalogue(&self, on: bool) {
        let mut g = self.0.borrow_mut();
        g.overlay.shadow_sites = on;
        g.overlay.changed();
    }

    pub fn load_shadow_mask(&self, north: bool, broad: bool, data: &[u8]) -> Result<(), JsValue> {
        let size: usize = if broad { 3210 } else { 3800 };
        let mut mask = Vec::with_capacity(size * size);
        if data.len() % 3 != 0 {
            return Err("invalid shadow mask".into());
        }
        for run in data.chunks_exact(3) {
            let n = u16::from_le_bytes([run[0], run[1]]) as usize;
            if n == 0 || mask.len() + n > size * size {
                return Err("invalid shadow run".into());
            }
            mask.resize(mask.len() + n, run[2]);
        }
        if mask.len() != size * size {
            return Err("incomplete shadow mask".into());
        }
        let g = self.0.borrow();
        let gl = &g.gl;
        let max = gl
            .get_parameter(GL::MAX_TEXTURE_SIZE)?
            .as_f64()
            .unwrap_or(2048.) as usize;
        let side = if max < size {
            for j in 0..size / 2 {
                for i in 0..size / 2 {
                    let k = 2 * j * size + 2 * i;
                    mask[j * (size / 2) + i] = ((u16::from(mask[k])
                        + u16::from(mask[k + 1])
                        + u16::from(mask[k + size])
                        + u16::from(mask[k + size + 1])
                        + 2)
                        / 4) as u8;
                }
            }
            mask.truncate(size * size / 4);
            size / 2
        } else {
            size
        };
        let i = usize::from(!north) + 2 * usize::from(broad);
        gl.active_texture(GL::TEXTURE0 + [3, 4, 6, 7][i]);
        gl.bind_texture(GL::TEXTURE_2D, Some(&g.shadow_masks[i]));
        gl.pixel_storei(GL::UNPACK_ALIGNMENT, 1);
        gl.tex_image_2d_with_i32_and_i32_and_i32_and_format_and_type_and_opt_u8_array(
            GL::TEXTURE_2D,
            0,
            GL::R8 as i32,
            side as i32,
            side as i32,
            0,
            GL::RED,
            GL::UNSIGNED_BYTE,
            Some(&mask),
        )?;
        gl.generate_mipmap(GL::TEXTURE_2D);
        gl.tex_parameteri(
            GL::TEXTURE_2D,
            GL::TEXTURE_MIN_FILTER,
            GL::LINEAR_MIPMAP_LINEAR as i32,
        );
        Ok(())
    }

    pub fn set_invert_ratio(&self, on: bool) {
        self.0.borrow_mut().invert_ratio=on;
    }
    pub fn set_flatten_core(&self, on: bool) {
        self.0.borrow_mut().flatten_core = on;
    }
    pub fn set_grid(&self, on: bool) {
        self.0.borrow_mut().grid = on;
    }
    /// Centre on a site and show about +-half_km across the shorter canvas side.
    pub fn go_to(&self, lon_deg: f64, lat_deg: f64, half_km: f64) {
        let mut g = self.0.borrow_mut();
        let (w, h) = g.size();
        g.lon0 = lon_deg.to_radians();
        g.lat0 = lat_deg.clamp(-89.99, 89.99).to_radians();
        g.scale = 0.5 * w.min(h) * 1737.4 / half_km.max(1.);
    }

    /// Load a feature-name table (nomenclature.json or nomenclature-satellite.json); returns the
    /// number of features.
    pub fn set_features(&self, json: &str) -> Result<usize, JsValue> {
        Ok(self.0.borrow_mut().overlay.set_features(json)?)
    }
    /// Load landing sites (landing-sites.json).
    pub fn set_sites(&self, json: &str) -> Result<usize, JsValue> {
        Ok(self.0.borrow_mut().overlay.set_sites(json)?)
    }
    /// Load label edits (label-edits.json).
    pub fn set_edits(&self, json: &str) -> Result<usize, JsValue> {
        Ok(self.0.borrow_mut().overlay.set_edits(json)?)
    }
    /// All label edits as JSON, for saving.
    pub fn edits_json(&self) -> String {
        self.0.borrow().overlay.edits_json()
    }
    /// Show or hide a label group: maria, craters, satellite, montes, valles, dorsa, other,
    /// crewed, robotic.
    pub fn set_overlay(&self, group: &str, on: bool) {
        let mut g = self.0.borrow_mut();
        if let Some(k) = Group::by_name(group) {
            if on {
                g.overlay.on.insert(k);
            } else {
                g.overlay.on.remove(&k);
            }
            g.overlay.changed();
        }
    }
    /// Number of labels drawn in the last frame.
    pub fn labels_shown(&self) -> usize {
        self.0.borrow().overlay.shown
    }
    /// Redraw labels (e.g. after web fonts load).
    pub fn overlay_changed(&self) {
        self.0.borrow_mut().overlay.changed();
    }
    /// Label edit mode: pressing a label selects and drags it instead of rotating the globe.
    pub fn set_edit_mode(&self, on: bool) {
        let mut g = self.0.borrow_mut();
        g.overlay.edit_mode = on;
        if !on {
            g.overlay.selected = None;
        }
        g.overlay.changed();
    }
    /// Key of the selected label, or an empty string.
    pub fn selected_label(&self) -> String {
        self.0.borrow().overlay.selected.clone().unwrap_or_default()
    }
    pub fn select_label(&self, key: &str) {
        let mut g = self.0.borrow_mut();
        g.overlay.selected = (!key.is_empty()).then(|| key.to_string());
        g.overlay.changed();
    }
    /// Effective settings of a label as JSON (null if unknown).
    pub fn label_info(&self, key: &str) -> String {
        self.0.borrow().overlay.label_info(key)
    }
    /// Merge typography from JSON ({size, bold, italic, color, halo, spacing, text, hidden};
    /// null restores a default) into a label's edit, or into `group:<name>`.
    pub fn set_label_style(&self, key: &str, json: &str) -> Result<(), JsValue> {
        Ok(self.0.borrow_mut().overlay.set_style(key, json)?)
    }
    /// Make a label follow a curved path (or straighten it).
    pub fn set_label_curved(&self, key: &str, on: bool) {
        self.0.borrow_mut().overlay.set_curved(key, on);
    }
    pub fn add_path_point(&self, key: &str) {
        self.0.borrow_mut().overlay.add_point(key);
    }
    pub fn remove_path_point(&self, key: &str) {
        self.0.borrow_mut().overlay.remove_point(key);
    }
    /// Remove all edits of a label.
    pub fn reset_label(&self, key: &str) {
        self.0.borrow_mut().overlay.reset(key);
    }
}

/// Load one layer's meta.json and optional index.json.
async fn load_layer(base: &str) -> Result<(Layer, u32), JsValue> {
    let meta = JsFuture::from(window().fetch_with_str(&format!("{base}/meta.json"))).await?;
    let meta: Response = meta.dyn_into()?;
    if !meta.ok() {
        return Err(format!("{base}/meta.json: HTTP {}", meta.status()).into());
    }
    let meta = JsFuture::from(meta.json()?).await?;
    let get = |k: &str| {
        js_sys::Reflect::get(&meta, &k.into())
            .ok()
            .and_then(|v| v.as_f64())
    };
    let zmax = get("max_level").ok_or("meta.json: max_level")? as u32;
    let enc = (get("db_lo").unwrap_or(-8.), get("db_hi").unwrap_or(12.));
    let unit = js_sys::Reflect::get(&meta, &"unit".into())
        .ok()
        .and_then(|v| v.as_string())
        .unwrap_or_else(|| "dB".into());
    let disp = match (get("display_lo"), get("display_hi")) {
        (Some(lo), Some(hi)) => (lo, hi),
        _ if unit == "dB" => (-3., 7.),
        _ => enc,
    };
    ensure_tile(get("tile"))?;
    // Optional list of existing tiles, to avoid requests for empty ones.
    let mut exists: Option<HashSet<Key>> = None;
    let mut packed_offsets = (get("packed_level_files") == Some(1.)).then(HashMap::new);
    if let Some(bytes) = fetch_bytes(&format!("{base}/index.json")).await {
        if let Ok(idx) = js_sys::JSON::parse(&String::from_utf8_lossy(&bytes)) {
            let mut set = HashSet::new();
            for z in 0..=zmax {
                if let Ok(arr) = js_sys::Reflect::get(&idx, &z.to_string().into()) {
                    for (i, v) in js_sys::Array::from(&arr).iter().enumerate() {
                        if let Some((x, y)) =
                            v.as_string().as_deref().and_then(|s| s.split_once('_'))
                        {
                            if let (Ok(x), Ok(y)) = (x.parse(), y.parse()) {
                                set.insert((z, x, y));
                                if let Some(offsets) = &mut packed_offsets {
                                    offsets.insert((z, x, y), i * T * T);
                                }
                            }
                        }
                    }
                }
            }
            exists = Some(set);
        }
    }
    if packed_offsets.is_some() && exists.as_ref().is_none_or(|s| s.is_empty()) {
        return Err("packed layer needs a populated index".into());
    }
    Ok((
        Layer {
            base: base.to_string(),
            enc,
            unit,
            disp,
            exists,
            packed_offsets,
            zmax,
        },
        zmax,
    ))
}

/// Start the globe on a canvas. `bases` is a comma-separated list of tile directories; the first
/// is required and shown first, the others are optional layers (skipped if they fail to load).
#[wasm_bindgen]
pub async fn start(canvas_id: String, bases: String) -> Result<Handle, JsValue> {
    let doc = window().document().ok_or("document")?;
    let canvas: HtmlCanvasElement = doc
        .get_element_by_id(&canvas_id)
        .ok_or("canvas")?
        .dyn_into()?;
    let gl: GL = canvas
        .get_context("webgl2")?
        .ok_or("WebGL2 is not available")?
        .dyn_into()?;
    let mut layers = vec![];
    let mut zmax = 0;
    for (i, base) in bases
        .split(',')
        .map(str::trim)
        .filter(|b| !b.is_empty())
        .enumerate()
    {
        match load_layer(match base {"fast-color"=>"fast-oc-v11","jro-color"=>"jro-pol-v21",_=>base}).await {
            Ok((mut l, z)) => {
                l.base=base.to_owned();
                // The indirection grid follows the deepest layer.
                zmax = zmax.max(z);
                layers.push(l);
            }
            Err(e) if i == 0 => return Err(e),
            Err(_) => {}
        }
    }

    let prog = gl.create_program().ok_or("program")?;
    gl.attach_shader(&prog, &compile(&gl, GL::VERTEX_SHADER, VERTEX)?);
    gl.attach_shader(&prog, &compile(&gl, GL::FRAGMENT_SHADER, FRAGMENT)?);
    gl.link_program(&prog);
    if !gl
        .get_program_parameter(&prog, GL::LINK_STATUS)
        .as_bool()
        .unwrap_or(false)
    {
        return Err(gl.get_program_info_log(&prog).unwrap_or_default().into());
    }
    let vao = gl.create_vertex_array().ok_or("vao")?;
    gl.bind_vertex_array(Some(&vao));

    let atlas = gl.create_texture().ok_or("texture")?;
    gl.bind_texture(GL::TEXTURE_2D_ARRAY, Some(&atlas));
    gl.tex_storage_3d(GL::TEXTURE_2D_ARRAY, 1, GL::RG8, T as i32, T as i32, LAYERS);
    for (p, v) in [
        (GL::TEXTURE_MIN_FILTER, GL::LINEAR),
        (GL::TEXTURE_MAG_FILTER, GL::LINEAR),
        (GL::TEXTURE_WRAP_S, GL::CLAMP_TO_EDGE),
        (GL::TEXTURE_WRAP_T, GL::CLAMP_TO_EDGE),
    ] {
        gl.tex_parameteri(GL::TEXTURE_2D_ARRAY, p, v as i32);
    }
    let ind = gl.create_texture().ok_or("texture")?;
    gl.bind_texture(GL::TEXTURE_2D, Some(&ind));
    for (p, v) in [
        (GL::TEXTURE_MIN_FILTER, GL::NEAREST),
        (GL::TEXTURE_MAG_FILTER, GL::NEAREST),
        (GL::TEXTURE_WRAP_S, GL::CLAMP_TO_EDGE),
        (GL::TEXTURE_WRAP_T, GL::CLAMP_TO_EDGE),
    ] {
        gl.tex_parameteri(GL::TEXTURE_2D, p, v as i32);
    }

    let gl_lut = gl.create_texture().ok_or("texture")?;
    gl.bind_texture(GL::TEXTURE_2D, Some(&gl_lut));
    for (p, v) in [
        (GL::TEXTURE_MIN_FILTER, GL::LINEAR),
        (GL::TEXTURE_MAG_FILTER, GL::LINEAR),
        (GL::TEXTURE_WRAP_S, GL::CLAMP_TO_EDGE),
        (GL::TEXTURE_WRAP_T, GL::CLAMP_TO_EDGE),
    ] {
        gl.tex_parameteri(GL::TEXTURE_2D, p, v as i32);
    }
    let mut shadow_masks = Vec::new();
    for unit in [3, 4, 6, 7] {
        let t = gl.create_texture().ok_or("shadow texture")?;
        gl.active_texture(GL::TEXTURE0 + unit);
        gl.bind_texture(GL::TEXTURE_2D, Some(&t));
        for (p, v) in [
            (GL::TEXTURE_MIN_FILTER, GL::LINEAR),
            (GL::TEXTURE_MAG_FILTER, GL::LINEAR),
            (GL::TEXTURE_WRAP_S, GL::CLAMP_TO_EDGE),
            (GL::TEXTURE_WRAP_T, GL::CLAMP_TO_EDGE),
        ] {
            gl.tex_parameteri(GL::TEXTURE_2D, p, v as i32);
        }
        gl.tex_image_2d_with_i32_and_i32_and_i32_and_format_and_type_and_opt_u8_array(
            GL::TEXTURE_2D,
            0,
            GL::R8 as i32,
            1,
            1,
            0,
            GL::RED,
            GL::UNSIGNED_BYTE,
            Some(&[0]),
        )?;
        shadow_masks.push(t);
    }
    let field = gl.create_texture().ok_or("field texture")?;
    gl.use_program(Some(&prog));
    // Compute the rotation once in f64. Shader sin/cos approximations can
    // move a 250 m pixel across a cell boundary even on highp hardware.
    for (i, [lon, lat]) in Globe::FIELDS
        .into_iter()
        .chain([[5.5181, -66.9198]])
        .enumerate()
    {
        let (u, v) = lon.to_radians().sin_cos();
        let (a, b) = lat.to_radians().sin_cos();
        gl.uniform4f(
            gl.get_uniform_location(&prog, &format!("fieldTrig[{i}]"))
                .as_ref(),
            u as f32,
            v as f32,
            a as f32,
            b as f32,
        );
    }
    gl.active_texture(GL::TEXTURE8);
    gl.bind_texture(GL::TEXTURE_2D, Some(&field));
    gl.tex_parameteri(GL::TEXTURE_2D, GL::TEXTURE_MIN_FILTER, GL::NEAREST as i32);
    gl.tex_parameteri(GL::TEXTURE_2D, GL::TEXTURE_MAG_FILTER, GL::NEAREST as i32);
    gl.tex_image_2d_with_i32_and_i32_and_i32_and_format_and_type_and_opt_u8_array(
        GL::TEXTURE_2D,
        0,
        GL::R8 as i32,
        1,
        1,
        0,
        GL::RED,
        GL::UNSIGNED_BYTE,
        None,
    )?;
    let polar_crop = gl.create_texture().ok_or("polar texture")?;
    gl.active_texture(GL::TEXTURE5);
    gl.bind_texture(GL::TEXTURE_2D, Some(&polar_crop));
    for (p, v) in [
        (GL::TEXTURE_MIN_FILTER, GL::LINEAR),
        (GL::TEXTURE_MAG_FILTER, GL::LINEAR),
        (GL::TEXTURE_WRAP_S, GL::CLAMP_TO_EDGE),
        (GL::TEXTURE_WRAP_T, GL::CLAMP_TO_EDGE),
    ] {
        gl.tex_parameteri(GL::TEXTURE_2D, p, v as i32);
    }
    gl.tex_image_2d_with_i32_and_i32_and_i32_and_format_and_type_and_opt_u8_array(
        GL::TEXTURE_2D,
        0,
        GL::RGB8 as i32,
        1,
        1,
        0,
        GL::RGB,
        GL::UNSIGNED_BYTE,
        Some(&[0, 0, 0]),
    )?;
    let g = Globe {
        gl,
        prog,
        atlas,
        ind,
        canvas: canvas.clone(),
        zmax,
        layers,
        active: 0,
        tiles: HashMap::new(),
        pending: HashSet::new(),
        missing: HashSet::new(),
        free: (0..LAYERS).rev().collect(),
        frame: 0,
        ind_dirty: true,
        lon0: 3.7f64.to_radians(),
        lat0: (-3.8f64).to_radians(),
        scale: 400.,
        invert_ratio: false,
        flatten_core: true,
        grid: false,
        field,
        native: HashMap::new(),
        native_channel: -1,
        polar_crop,
        shadows_on: false,
        shadow_masks: shadow_masks.try_into().unwrap(),
        lut: gl_lut,
        palette: "gray".into(),
        pointers: HashMap::new(),
        overlay: Overlay::new(
            doc.get_element_by_id("labels")
                .and_then(|c| c.dyn_into().ok()),
        ),
    };
    let rc = Rc::new(RefCell::new(g));
    {
        let mut g = rc.borrow_mut();
        let dpr = window().device_pixel_ratio();
        let (w, h) = (
            canvas.client_width() as f64 * dpr,
            canvas.client_height() as f64 * dpr,
        );
        canvas.set_width(w as u32);
        canvas.set_height(h as u32);
        g.scale = 0.45 * w.min(h);
        g.upload_lut();
    }

    // Pointers (mouse, pen, touch): one pointer drags to rotate, two pinch to zoom about their
    // midpoint; the readout follows the mouse, or the last single touch.
    let dpr = move || window().device_pixel_ratio();
    {
        let rc = rc.clone();
        let c2 = canvas.clone();
        let cb = Closure::<dyn FnMut(PointerEvent)>::new(move |e: PointerEvent| {
            e.prevent_default();
            let _ = c2.set_pointer_capture(e.pointer_id());
            let (x, y) = (e.offset_x() as f64 * dpr(), e.offset_y() as f64 * dpr());
            let mut g = rc.borrow_mut();
            // In label edit mode a press on a label drags the label instead of the globe.
            let view = g.view();
            if g.pointers.is_empty() && g.overlay.press(&view, x, y) {
                return;
            }
            g.pointers.insert(e.pointer_id(), (x, y));
        });
        canvas.add_event_listener_with_callback("pointerdown", cb.as_ref().unchecked_ref())?;
        cb.forget();
    }
    for ev in ["pointerup", "pointercancel", "pointerleave"] {
        let rc = rc.clone();
        let cb = Closure::<dyn FnMut(PointerEvent)>::new(move |e: PointerEvent| {
            let mut g = rc.borrow_mut();
            g.pointers.remove(&e.pointer_id());
            g.overlay.release();
        });
        canvas.add_event_listener_with_callback(ev, cb.as_ref().unchecked_ref())?;
        cb.forget();
    }
    {
        let rc = rc.clone();
        let cb = Closure::<dyn FnMut(PointerEvent)>::new(move |e: PointerEvent| {
            let (x, y) = (e.offset_x() as f64 * dpr(), e.offset_y() as f64 * dpr());
            let mut g = rc.borrow_mut();
            let view = g.view();
            if g.overlay.drag_to(&view, x, y) {
                return;
            }
            let id = e.pointer_id();
            if let Some(&(x0, y0)) = g.pointers.get(&id) {
                if g.pointers.len() == 1 {
                    g.rotate_by(x - x0, y - y0);
                } else if g.pointers.len() == 2 {
                    let other = g
                        .pointers
                        .iter()
                        .find(|(k, _)| **k != id)
                        .map(|(_, v)| *v)
                        .unwrap();
                    let d0 = (x0 - other.0).hypot(y0 - other.1);
                    let d1 = (x - other.0).hypot(y - other.1);
                    let (w, h) = g.size();
                    let (mx0, my0) = (0.5 * (x0 + other.0), 0.5 * (y0 + other.1));
                    let (mx1, my1) = (0.5 * (x + other.0), 0.5 * (y + other.1));
                    if d0 > 1. && d1 > 1. {
                        g.zoom_at(mx1 - 0.5 * w, my1 - 0.5 * h, d1 / d0);
                    }
                    g.rotate_by(mx1 - mx0, my1 - my0);
                }
                g.pointers.insert(id, (x, y));
            }
            if g.pointers.len() > 1 {
                return;
            }
            let text = match g.lonlat(x, y) {
                Some((lon, lat)) => {
                    let place = format!(
                        "{:.3}° {}, {:.3}° {}",
                        lat.abs(),
                        if lat < 0. { "S" } else { "N" },
                        lon.abs(),
                        if lon < 0. { "W" } else { "E" }
                    );
                    let site = g
                        .overlay
                        .site_at(x, y, dpr())
                        .map(|s| format!("<br>{s}"))
                        .unwrap_or_default();
                    match g.value(lon, lat) {
                        Some((v,z)) if z==u32::MAX-2 => format!("{place} &nbsp; {v:+.1} dB (250 m grid){site}"),
                        Some((v,z)) if z==u32::MAX-1 => format!("{place} &nbsp; {v:+.1} dB (500 m grid){site}"),
                        Some((v, u32::MAX)) => format!("{place} &nbsp; {v:+.1} dB (250 m grid, 6,400 s){site}"),
                        Some((v,z)) if g.layer().base.starts_with("fast-") => format!("{place} &nbsp; {v:+.1} dB (globe tiles, level {z}){site}"),
                        Some((v, z)) if g.layer().unit == "dB" => format!("{place} &nbsp; {v:+.1} dB <span class=\"dim\">(level {z})</span>{site}"),
                        Some((v, z)) => format!("{place} &nbsp; {} {v:.0} <span class=\"dim\">(level {z})</span>{site}", g.layer().unit),
                        None => format!("{place} &nbsp; no data{site}"),
                    }
                }
                None => "&nbsp;".into(),
            };
            drop(g);
            set_readout(&text);
        });
        canvas.add_event_listener_with_callback("pointermove", cb.as_ref().unchecked_ref())?;
        cb.forget();
    }
    {
        let rc = rc.clone();
        let cb = Closure::<dyn FnMut(WheelEvent)>::new(move |e: WheelEvent| {
            e.prevent_default();
            let mut g = rc.borrow_mut();
            let (w, h) = g.size();
            let (ox, oy) = (
                e.offset_x() as f64 * dpr() - 0.5 * w,
                e.offset_y() as f64 * dpr() - 0.5 * h,
            );
            g.zoom_at(ox, oy, (-e.delta_y() * 0.0015).exp());
        });
        let opts = web_sys::AddEventListenerOptions::new();
        opts.set_passive(false);
        canvas.add_event_listener_with_callback_and_add_event_listener_options(
            "wheel",
            cb.as_ref().unchecked_ref(),
            &opts,
        )?;
        cb.forget();
    }

    // Render loop.
    let f: Rc<RefCell<Option<Closure<dyn FnMut()>>>> = Rc::new(RefCell::new(None));
    let f2 = f.clone();
    let rc2 = rc.clone();
    *f2.borrow_mut() = Some(Closure::new(move || {
        schedule(&rc2);
        rc2.borrow_mut().draw();
        let _ =
            window().request_animation_frame(f.borrow().as_ref().unwrap().as_ref().unchecked_ref());
    }));
    window().request_animation_frame(f2.borrow().as_ref().unwrap().as_ref().unchecked_ref())?;
    Ok(Handle(rc))
}

fn ensure_tile(t: Option<f64>) -> Result<(), JsValue> {
    match t {
        Some(v) if v as usize == T => Ok(()),
        _ => Err(format!("tiles must be {T} x {T}").into()),
    }
}
