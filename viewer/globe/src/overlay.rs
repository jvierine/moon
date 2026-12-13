//! Label overlays drawn on a 2-D canvas over the globe: IAU feature names and landing sites.
//!
//! Labels are kept as unit vectors in the body-fixed frame and projected with the globe's view
//! each time the view changes. Which labels show depends on zoom and feature size: a feature is
//! a candidate when its diameter spans at least its group's `min_px` on screen; candidates are
//! placed hand-placed labels first, then landing sites, then features largest first, and dropped
//! when they would overlap a placed label. Hand edits (position, typography, curved paths) are kept by label key and
//! saved as JSON; `group:<name>` keys set the style of a whole group.
//!
//! Text along a curve is set glyph by glyph. Glyph advances come from the widths of successive
//! prefixes of the label, so the font's kerning pairs are kept, and each glyph is turned to the
//! chord of the path across its own advance.
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, HashMap, HashSet};
use wasm_bindgen::JsCast;
use web_sys::{CanvasRenderingContext2d as Ctx, HtmlCanvasElement};

/// Mean lunar radius, km.
pub const R_MOON: f64 = 1737.4;
const FONT: &str = "RustplotlibPagella, Palatino, 'Palatino Linotype', 'Book Antiqua', serif";

pub type V3 = [f64; 3];

pub fn unit(lon: f64, lat: f64) -> V3 {
    let (lo, la) = (lon.to_radians(), lat.to_radians());
    [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()]
}
pub fn lonlat(v: V3) -> (f64, f64) {
    let n = norm(v);
    (v[1].atan2(v[0]).to_degrees(), (v[2] / n).clamp(-1., 1.).asin().to_degrees())
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
fn norm(a: V3) -> f64 {
    dot(a, a).sqrt()
}
fn axpy(a: f64, x: V3, y: V3) -> V3 {
    [a * x[0] + y[0], a * x[1] + y[1], a * x[2] + y[2]]
}
fn mul(a: f64, x: V3) -> V3 {
    [a * x[0], a * x[1], a * x[2]]
}
fn normalize(a: V3) -> V3 {
    mul(1. / norm(a).max(1e-300), a)
}
/// Rotate v by the rotation that takes unit vector a to unit vector b about their common normal.
fn rotate_ab(a: V3, b: V3, v: V3) -> V3 {
    let k = cross(a, b);
    let s = norm(k);
    if s < 1e-12 {
        return v;
    }
    let k = mul(1. / s, k);
    let c = dot(a, b);
    axpy(c, v, axpy(s, cross(k, v), mul(dot(k, v) * (1. - c), k)))
}
/// Degrees rounded to 1e-4 (about 3 m on the Moon), for stable edit files.
fn round4(v: f64) -> f64 {
    (v * 1e4).round() / 1e4
}
fn smoothstep(e0: f64, e1: f64, x: f64) -> f64 {
    let t = ((x - e0) / (e1 - e0)).clamp(0., 1.);
    t * t * (3. - 2. * t)
}

/// Orthographic view of the unit sphere in device pixels (origin top-left): east, north and
/// towards-viewer basis vectors at the view centre, and pixels per lunar radius.
pub struct View {
    pub e: V3,
    pub n: V3,
    pub u: V3,
    pub scale: f64,
    pub w: f64,
    pub h: f64,
    pub dpr: f64,
}
impl View {
    /// Screen position and depth (cosine of the angle from the sub-viewer point).
    pub fn project(&self, v: V3) -> (f64, f64, f64) {
        (0.5 * self.w + self.scale * dot(v, self.e), 0.5 * self.h - self.scale * dot(v, self.n), dot(v, self.u))
    }
    pub fn unproject(&self, px: f64, py: f64) -> Option<V3> {
        let (x, y) = ((px - 0.5 * self.w) / self.scale, (0.5 * self.h - py) / self.scale);
        let r2 = x * x + y * y;
        (r2 <= 1.).then(|| axpy(x, self.e, axpy(y, self.n, mul((1. - r2).sqrt(), self.u))))
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub enum Group {
    Maria,
    Craters,
    Satellite,
    Montes,
    Valles,
    Dorsa,
    Other,
    Crewed,
    Robotic,
}
pub const GROUPS: [(&str, Group); 9] = [
    ("maria", Group::Maria),
    ("craters", Group::Craters),
    ("satellite", Group::Satellite),
    ("montes", Group::Montes),
    ("valles", Group::Valles),
    ("dorsa", Group::Dorsa),
    ("other", Group::Other),
    ("crewed", Group::Crewed),
    ("robotic", Group::Robotic),
];
impl Group {
    /// Viewer group of an IAU feature type code.
    fn from_code(c: &str) -> Group {
        match c {
            "ME" | "OC" | "LC" | "SI" | "PA" | "PL" => Group::Maria,
            "AA" => Group::Craters,
            "SF" => Group::Satellite,
            "MO" | "PR" => Group::Montes,
            "VA" | "RI" | "CA" => Group::Valles,
            "DO" | "RU" => Group::Dorsa,
            _ => Group::Other,
        }
    }
    pub fn name(self) -> &'static str {
        GROUPS.iter().find(|g| g.1 == self).unwrap().0
    }
    pub fn by_name(s: &str) -> Option<Group> {
        GROUPS.iter().find(|g| g.0 == s).map(|g| g.1)
    }
    fn site(self) -> bool {
        matches!(self, Group::Crewed | Group::Robotic)
    }
    /// Default typography; `min_px` is the on-screen diameter at which a feature is labelled.
    fn style(self) -> Style {
        let s = |size, italic, bold, color: &str, spacing, min_px| Style { size, italic, bold, color: color.into(), halo: true, spacing, min_px };
        match self {
            Group::Maria => s(15., true, false, "#d4e4ff", 0.10, 40.),
            Group::Craters => s(12., false, false, "#ffffff", 0., 26.),
            Group::Satellite => s(10., false, false, "#d0d0d0", 0., 22.),
            Group::Montes => s(12., false, false, "#ffd9a0", 0.06, 36.),
            Group::Valles => s(11., true, false, "#c4f0c4", 0.03, 30.),
            Group::Dorsa => s(11., false, false, "#e2d4ff", 0.03, 30.),
            Group::Other => s(11., false, false, "#e0e0e0", 0., 24.),
            Group::Crewed => s(12., false, true, "#ffd24a", 0., 0.),
            Group::Robotic => s(11., false, false, "#8fdcff", 0., 0.),
        }
    }
}

#[derive(Clone, Debug)]
struct Style {
    /// Font size in CSS pixels at the reference zoom.
    size: f64,
    italic: bool,
    bold: bool,
    color: String,
    halo: bool,
    /// Extra letter spacing, in em.
    spacing: f64,
    min_px: f64,
}

/// A hand edit of one label (or, under `group:<name>`, of a group's typography). Unset fields
/// keep their defaults. `lon`/`lat` place the label's centre; `path` makes it follow a curve
/// through the given [lon, lat] points (degrees).
#[derive(Serialize, Deserialize, Clone, Default, Debug, PartialEq)]
pub struct Edit {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub text: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lon: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lat: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub size: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bold: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub italic: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub color: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub halo: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spacing: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub path: Option<Vec<[f64; 2]>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hidden: Option<bool>,
}
impl Edit {
    fn apply(&self, s: &mut Style) {
        if let Some(v) = self.size {
            s.size = v;
        }
        if let Some(v) = self.bold {
            s.bold = v;
        }
        if let Some(v) = self.italic {
            s.italic = v;
        }
        if let Some(v) = &self.color {
            s.color = v.clone();
        }
        if let Some(v) = self.halo {
            s.halo = v;
        }
        if let Some(v) = self.spacing {
            s.spacing = v;
        }
    }
    fn is_empty(&self) -> bool {
        Edit { name: None, ..self.clone() } == Edit::default()
    }
}

#[derive(Serialize, Deserialize, Default)]
struct EditsFile {
    #[serde(default)]
    description: String,
    #[serde(default)]
    labels: BTreeMap<String, Edit>,
}

pub struct Label {
    pub key: String,
    pub text: String,
    pub group: Group,
    pub pos: V3,
    pub diam_km: f64,
    /// East-west and north-south extent, km.
    pub ext_km: (f64, f64),
    pub info: String,
}

pub enum DragKind {
    Body,
    Handle(usize),
}
pub struct Drag {
    key: String,
    kind: DragKind,
    last: V3,
}

struct Rendered {
    key: String,
    boxes: Vec<[f64; 4]>,
    /// Centre of the drawn label, device pixels.
    center: (f64, f64),
    marker: Option<(f64, f64)>,
}

struct Glyph {
    text: String,
    x: f64,
    y: f64,
    angle: f64,
}

pub struct Overlay {
    pub shadow_sites: bool,
    pub labels: Vec<Label>,
    index: HashMap<String, usize>,
    pub on: HashSet<Group>,
    pub edits: BTreeMap<String, Edit>,
    description: String,
    pub edit_mode: bool,
    pub selected: Option<String>,
    pub drag: Option<Drag>,
    rendered: Vec<Rendered>,
    widths: HashMap<String, f64>,
    pub version: u64,
    last: Option<[f64; 7]>,
    canvas: Option<HtmlCanvasElement>,
    /// Labels placed in the last frame.
    pub shown: usize,
}

impl Overlay {
    pub fn new(canvas: Option<HtmlCanvasElement>) -> Self {
        Overlay {
            shadow_sites: false,
            labels: vec![],
            index: HashMap::new(),
            on: HashSet::new(),
            edits: BTreeMap::new(),
            description: "Hand edits of the globe viewer's labels, keyed by label: f<IAU gazetteer id> for named features, s:<mission> for landing sites, group:<name> for a whole group. Positions are degrees (longitude east). size is in CSS pixels, spacing in em.".into(),
            edit_mode: false,
            selected: None,
            drag: None,
            rendered: vec![],
            widths: HashMap::new(),
            version: 1,
            last: None,
            canvas,
            shown: 0,
        }
    }

    pub fn changed(&mut self) {
        self.version += 1;
    }

    fn reindex(&mut self) {
        self.index = self.labels.iter().enumerate().map(|(i, l)| (l.key.clone(), i)).collect();
        self.changed();
    }

    /// Load a nomenclature table (see the nomenclature converter), replacing earlier features
    /// of the same kind (named features, or satellite craters).
    pub fn set_features(&mut self, json: &str) -> Result<usize, String> {
        let v: Value = serde_json::from_str(json).map_err(|e| e.to_string())?;
        let rows = v["features"].as_array().ok_or("no features")?;
        let mut new = vec![];
        for r in rows {
            let r = r.as_array().ok_or("feature row is not an array")?;
            let f = |i: usize| r.get(i).and_then(Value::as_f64).unwrap_or(0.);
            let code = r.get(2).and_then(Value::as_str).unwrap_or("");
            let (lon, lat) = (f(3), f(4));
            let km_per_deg = R_MOON.to_radians();
            new.push(Label {
                key: format!("f{}", f(0) as u64),
                text: r.get(1).and_then(Value::as_str).unwrap_or("").to_string(),
                group: Group::from_code(code),
                pos: unit(lon, lat),
                diam_km: f(5),
                ext_km: (f(6) * km_per_deg * lat.to_radians().cos(), f(7) * km_per_deg),
                info: String::new(),
            });
        }
        let satellite = new.first().is_some_and(|l| l.group == Group::Satellite);
        self.labels.retain(|l| !(l.key.starts_with('f') && (l.group == Group::Satellite) == satellite));
        let n = new.len();
        self.labels.extend(new);
        self.reindex();
        Ok(n)
    }

    /// Load landing sites: {"sites": [{name, type: crewed|robotic, lon, lat, date, source}]}.
    pub fn set_sites(&mut self, json: &str) -> Result<usize, String> {
        let v: Value = serde_json::from_str(json).map_err(|e| e.to_string())?;
        let sites = v["sites"].as_array().ok_or("no sites")?;
        self.labels.retain(|l| !l.group.site());
        for s in sites {
            let name = s["name"].as_str().ok_or("site without name")?;
            let crewed = s["type"].as_str() == Some("crewed");
            let (lon, lat) = (s["lon"].as_f64().ok_or("site lon")?, s["lat"].as_f64().ok_or("site lat")?);
            self.labels.push(Label {
                key: format!("s:{name}"),
                text: name.to_string(),
                group: if crewed { Group::Crewed } else { Group::Robotic },
                pos: unit(lon, lat),
                diam_km: 0.,
                ext_km: (0., 0.),
                info: format!("{name}, {} landing, {}", if crewed { "crewed" } else { "robotic" }, s["date"].as_str().unwrap_or("")),
            });
        }
        self.reindex();
        Ok(sites.len())
    }

    pub fn set_edits(&mut self, json: &str) -> Result<usize, String> {
        let f: EditsFile = serde_json::from_str(json).map_err(|e| e.to_string())?;
        self.edits = f.labels;
        if !f.description.is_empty() {
            self.description = f.description;
        }
        self.changed();
        Ok(self.edits.len())
    }

    pub fn edits_json(&self) -> String {
        // One label per line, so that edits review well as diffs.
        let lines: Vec<String> = self
            .edits
            .iter()
            .map(|(k, e)| format!("    {}: {}", Value::from(k.as_str()), serde_json::to_string(e).unwrap_or_default()))
            .collect();
        let body = if lines.is_empty() { String::new() } else { format!("\n{}\n  ", lines.join(",\n")) };
        format!("{{\n  \"description\": {},\n  \"labels\": {{{body}}}\n}}\n", Value::from(self.description.as_str()))
    }

    fn label(&self, key: &str) -> Option<&Label> {
        self.index.get(key).map(|&i| &self.labels[i])
    }

    fn style(&self, l: &Label) -> Style {
        let mut s = l.group.style();
        if let Some(e) = self.edits.get(&format!("group:{}", l.group.name())) {
            e.apply(&mut s);
        }
        if let Some(e) = self.edits.get(&l.key) {
            e.apply(&mut s);
        }
        s
    }

    /// Effective label settings as JSON, for the editor panel.
    pub fn label_info(&self, key: &str) -> String {
        let Some(l) = self.label(key) else { return "null".into() };
        let s = self.style(l);
        let e = self.edits.get(key).cloned().unwrap_or_default();
        serde_json::json!({
            "key": key, "name": l.text, "group": l.group.name(), "info": l.info,
            "text": e.text.clone().unwrap_or_else(|| l.text.clone()),
            "size": s.size, "bold": s.bold, "italic": s.italic, "color": s.color, "halo": s.halo,
            "spacing": s.spacing, "curved": e.path.is_some(), "points": e.path.as_ref().map_or(0, |p| p.len()),
            "hidden": e.hidden.unwrap_or(false), "edited": self.edits.contains_key(key),
            "lon": lonlat(l.pos).0, "lat": lonlat(l.pos).1, "diameter_km": l.diam_km,
        })
        .to_string()
    }

    fn edit(&mut self, key: &str) -> &mut Edit {
        let name = self.label(key).map(|l| l.text.clone());
        let e = self.edits.entry(key.to_string()).or_default();
        if e.name.is_none() {
            e.name = name;
        }
        e
    }

    fn tidy(&mut self, key: &str) {
        if self.edits.get(key).is_some_and(Edit::is_empty) {
            self.edits.remove(key);
        }
        self.changed();
    }

    /// Merge typography fields from JSON into a label's edit (or a `group:<name>` edit); a null
    /// value restores the default.
    pub fn set_style(&mut self, key: &str, json: &str) -> Result<(), String> {
        let v: Value = serde_json::from_str(json).map_err(|e| e.to_string())?;
        let v = v.as_object().ok_or("style must be an object")?;
        if !key.starts_with("group:") && self.label(key).is_none() {
            return Err(format!("no label {key}"));
        }
        let label_text = self.label(key).map(|l| l.text.clone());
        let e = self.edit(key);
        for (k, x) in v {
            match k.as_str() {
                "size" => e.size = x.as_f64(),
                "bold" => e.bold = x.as_bool(),
                "italic" => e.italic = x.as_bool(),
                "color" => e.color = x.as_str().map(str::to_string),
                "halo" => e.halo = x.as_bool(),
                "spacing" => e.spacing = x.as_f64(),
                "hidden" => e.hidden = x.as_bool().filter(|h| *h),
                "text" => e.text = x.as_str().map(str::to_string).filter(|t| Some(t) != label_text.as_ref() && !t.is_empty()),
                _ => return Err(format!("unknown style field {k}")),
            }
        }
        self.tidy(key);
        Ok(())
    }

    pub fn reset(&mut self, key: &str) {
        self.edits.remove(key);
        self.changed();
    }

    /// Give a label a curved path along its feature's longer extent, arched towards the pole
    /// (or north-up for north-south features); `false` returns it to a straight label.
    pub fn set_curved(&mut self, key: &str, on: bool) {
        let Some(l) = self.label(key) else { return };
        let (pos, diam, ext) = (l.pos, l.diam_km, l.ext_km);
        let e = self.edit(key);
        if !on {
            e.path = None;
            return self.tidy(key);
        }
        if e.path.is_some() {
            return;
        }
        let c = match (e.lon, e.lat) {
            (Some(lo), Some(la)) => unit(lo, la),
            _ => pos,
        };
        let (lon, _) = lonlat(c);
        let east = [-lon.to_radians().sin(), lon.to_radians().cos(), 0.];
        let north = cross(c, east);
        let along_ns = ext.1 > 1.3 * ext.0;
        let dir = if along_ns { north } else { east };
        let bow = if along_ns { east } else { north };
        let len_km = (0.7 * ext.0.max(ext.1)).max(0.5 * diam).max(40.);
        let a = 0.5 * len_km / R_MOON;
        let p = |t: f64, b: f64| lonlat(normalize(axpy((t * a).sin(), dir, axpy(b * a, bow, mul((t * a).cos(), c)))));
        let pts: Vec<(f64, f64)> = vec![p(-1., 0.), p(0., 0.18), p(1., 0.)];
        e.path = Some(pts.into_iter().map(|(x, y)| [round4(x), round4(y)]).collect());
        e.lon = None;
        e.lat = None;
        self.changed();
    }

    /// Insert a control point in the longest segment of a curved label's path.
    pub fn add_point(&mut self, key: &str) {
        if let Some(p) = self.edits.get_mut(key).and_then(|e| e.path.as_mut()) {
            let v: Vec<V3> = p.iter().map(|q| unit(q[0], q[1])).collect();
            if let Some(i) = (0..v.len() - 1).max_by(|&a, &b| dot(v[a], v[a + 1]).total_cmp(&dot(v[b], v[b + 1])).reverse()) {
                let (lo, la) = lonlat(normalize(axpy(1., v[i], v[i + 1])));
                p.insert(i + 1, [round4(lo), round4(la)]);
            }
            self.changed();
        }
    }

    /// Remove an interior control point (the one nearest the middle), keeping at least two.
    pub fn remove_point(&mut self, key: &str) {
        if let Some(p) = self.edits.get_mut(key).and_then(|e| e.path.as_mut()) {
            if p.len() > 2 {
                p.remove(p.len() / 2);
            }
            self.changed();
        }
    }

    /// Smooth curve through a path's control points: Catmull-Rom on the unit vectors,
    /// renormalised to the sphere.
    fn curve(path: &[[f64; 2]]) -> Vec<V3> {
        let p: Vec<V3> = path.iter().map(|q| unit(q[0], q[1])).collect();
        let n = p.len();
        let mut out = vec![];
        for i in 0..n - 1 {
            let p0 = if i > 0 { p[i - 1] } else { axpy(-1., p[i + 1], mul(2., p[i])) };
            let (p1, p2) = (p[i], p[i + 1]);
            let p3 = if i + 2 < n { p[i + 2] } else { axpy(-1., p[i], mul(2., p[i + 1])) };
            let steps = 24;
            for s in 0..steps {
                let t = s as f64 / steps as f64;
                let (t2, t3) = (t * t, t * t * t);
                let mut v = [0.; 3];
                for k in 0..3 {
                    v[k] = 0.5 * (2. * p1[k] + (-p0[k] + p2[k]) * t + (2. * p0[k] - 5. * p1[k] + 4. * p2[k] - p3[k]) * t2 + (-p0[k] + 3. * p1[k] - 3. * p2[k] + p3[k]) * t3);
                }
                out.push(normalize(v));
            }
        }
        out.push(p[n - 1]);
        out
    }

    fn width(&mut self, ctx: &Ctx, font: &str, text: &str) -> f64 {
        let k = format!("{font}\u{1}{text}");
        if let Some(w) = self.widths.get(&k) {
            return *w;
        }
        ctx.set_font(font);
        let w = ctx.measure_text(text).map(|m| m.width()).unwrap_or(0.);
        if self.widths.len() > 50_000 {
            self.widths.clear();
        }
        self.widths.insert(k, w);
        w
    }

    /// Kerned glyph centres along the text: (glyph, centre offset, advance), and the total width
    /// with `track` pixels added between glyphs.
    fn advances(&mut self, ctx: &Ctx, font: &str, text: &str, track: f64) -> (Vec<(String, f64, f64)>, f64) {
        let chars: Vec<(usize, char)> = text.char_indices().collect();
        let mut out = vec![];
        let mut prev = 0.;
        for (j, (i, ch)) in chars.iter().enumerate() {
            let end = i + ch.len_utf8();
            let w = self.width(ctx, font, &text[..end]);
            let adv = w - prev;
            out.push((ch.to_string(), prev + j as f64 * track + 0.5 * adv, adv));
            prev = w;
        }
        let total = prev + chars.len().saturating_sub(1) as f64 * track;
        (out, total)
    }

    /// Redraw when the view or the overlay changed.
    pub fn draw(&mut self, view: &View) {
        let Some(canvas) = self.canvas.clone() else { return };
        let state = [view.u[0], view.u[1], view.u[2], view.scale, view.w, view.h, self.version as f64];
        if self.last == Some(state) {
            return;
        }
        self.last = Some(state);
        if canvas.width() != view.w as u32 || canvas.height() != view.h as u32 {
            canvas.set_width(view.w as u32);
            canvas.set_height(view.h as u32);
        }
        let Ok(Some(ctx)) = canvas.get_context("2d") else { return };
        let Ok(ctx) = ctx.dyn_into::<Ctx>() else { return };
        ctx.clear_rect(0., 0., view.w, view.h);
        self.rendered.clear();
        self.shown = 0;
        if self.shadow_sites {
            ctx.set_stroke_style_str("#ffc322");
            ctx.set_line_width(1.5*view.dpr);
            let radius=3.0*view.dpr;
            for (lon,lat) in super::shadow_sites::SITES {
                let (x,y,z)=view.project(unit(lon,lat));
                if z<=0. || x<0. || y<0. || x>view.w || y>view.h {continue}
                ctx.begin_path();
                ctx.move_to(x-radius,y);ctx.line_to(x,y-radius);
                ctx.line_to(x+radius,y);ctx.line_to(x,y+radius);
                ctx.close_path();ctx.stroke();
            }
        }
        if self.on.is_empty() {
            return;
        }
        let dpr = view.dpr;
        // Candidates, highest priority first.
        let mut cands: Vec<(f64, usize)> = vec![];
        for (i, l) in self.labels.iter().enumerate() {
            if !self.on.contains(&l.group) {
                continue;
            }
            let e = self.edits.get(&l.key);
            let selected = self.selected.as_deref() == Some(l.key.as_str());
            if e.is_some_and(|e| e.hidden == Some(true)) && !self.edit_mode {
                continue;
            }
            // Labels at their feature must be near the screen; hand-placed ones are checked
            // after layout. Without this, zoomed in, larger features all over the visible
            // hemisphere would use up the label budget off-screen.
            if e.is_none_or(|e| e.path.is_none() && e.lon.is_none()) {
                let (x, y, z) = view.project(l.pos);
                let m = 250. * dpr;
                if z <= 0. || x < -m || y < -m || x > view.w + m || y > view.h + m {
                    continue;
                }
            }
            let d_px = l.diam_km / R_MOON * view.scale / dpr;
            // Hand-placed labels first, then landing sites, then features by size on screen.
            let placed_by_hand = e.is_some_and(|e| e.path.is_some() || e.lon.is_some());
            let prio = if selected {
                f64::INFINITY
            } else if l.group.site() {
                1e12 + if placed_by_hand { 1e13 } else { 0. }
            } else {
                let min = self.style(l).min_px;
                if d_px < min {
                    continue;
                }
                d_px + if placed_by_hand { 1e13 } else { 0. }
            };
            cands.push((prio, i));
        }
        cands.sort_by(|a, b| b.0.total_cmp(&a.0));
        cands.truncate(2000);
        let mut placed: Vec<[f64; 4]> = vec![];
        let collide = |b: &[f64; 4], placed: &[[f64; 4]]| placed.iter().any(|p| b[0] < p[2] && b[2] > p[0] && b[1] < p[3] && b[3] > p[1]);
        ctx.set_line_join("round");
        ctx.set_text_align("center");
        ctx.set_text_baseline("middle");
        for (_, i) in cands {
            if self.shown >= 400 {
                break;
            }
            let l = &self.labels[i];
            let key = l.key.clone();
            let group = l.group;
            let pos = l.pos;
            let d_px = l.diam_km / R_MOON * view.scale / dpr;
            let e = self.edits.get(&key).cloned().unwrap_or_default();
            let text = e.text.clone().unwrap_or_else(|| l.text.clone());
            let st = self.style(l);
            let selected = self.selected.as_deref() == Some(key.as_str());
            let zoom = if group.site() { 1. } else { (1. + 0.15 * (d_px / 200.).log2()).clamp(0.85, 1.35) };
            let px = (st.size * zoom * dpr).max(4.);
            let font = format!("{}{}{:.1}px {FONT}", if st.italic { "italic " } else { "" }, if st.bold { "bold " } else { "" }, px);
            let track = st.spacing * px;
            let (adv, total) = self.advances(&ctx, &font, &text, track);
            // Marker for landing sites, at the true site.
            let marker = if group.site() {
                let (x, y, z) = view.project(pos);
                if z <= 0. {
                    continue;
                }
                Some((x, y, z))
            } else {
                None
            };
            let mut glyphs: Vec<Glyph> = vec![];
            let depth;
            if let Some(path) = e.path.as_ref().filter(|p| p.len() >= 2) {
                let curve = Self::curve(path);
                let mut pts: Vec<(f64, f64)> = vec![];
                let mut zmin = f64::INFINITY;
                for v in &curve {
                    let (x, y, z) = view.project(*v);
                    zmin = zmin.min(z);
                    pts.push((x, y));
                }
                if zmin <= 0.02 {
                    continue;
                }
                depth = zmin;
                // Read left to right.
                if pts.last().unwrap().0 < pts[0].0 {
                    pts.reverse();
                }
                let mut cum = vec![0.];
                for k in 1..pts.len() {
                    cum.push(cum[k - 1] + (pts[k].0 - pts[k - 1].0).hypot(pts[k].1 - pts[k - 1].1));
                }
                let len = *cum.last().unwrap();
                let at = |s: f64| -> (f64, f64) {
                    let k = cum.partition_point(|c| *c < s).clamp(1, pts.len() - 1);
                    let seg = (cum[k] - cum[k - 1]).max(1e-9);
                    let t = (s - cum[k - 1]) / seg;
                    (pts[k - 1].0 + t * (pts[k].0 - pts[k - 1].0), pts[k - 1].1 + t * (pts[k].1 - pts[k - 1].1))
                };
                let s0 = 0.5 * (len - total);
                for (g, c, a) in adv {
                    let s = s0 + c;
                    let (x, y) = at(s);
                    let (p, q) = (at(s - 0.5 * a.max(0.3 * px)), at(s + 0.5 * a.max(0.3 * px)));
                    glyphs.push(Glyph { text: g, x, y, angle: (q.1 - p.1).atan2(q.0 - p.0) });
                }
            } else {
                let (cx, cy, z) = match (e.lon, e.lat, marker) {
                    (Some(lo), Some(la), _) => view.project(unit(lo, la)),
                    (_, _, Some((x, y, z))) => (x + 7. * dpr + 0.5 * total, y, z),
                    _ => view.project(pos),
                };
                if z <= 0. {
                    continue;
                }
                depth = z;
                if track.abs() < 1e-9 {
                    glyphs.push(Glyph { text: text.clone(), x: cx, y: cy, angle: 0. });
                } else {
                    for (g, c, _) in adv {
                        glyphs.push(Glyph { text: g, x: cx - 0.5 * total + c, y: cy, angle: 0. });
                    }
                }
            }
            // Collision boxes: one per glyph (or the whole straight label), padded slightly.
            let pad = 0.12 * px;
            let mut boxes = vec![];
            if glyphs.len() == 1 && glyphs[0].angle == 0. {
                let g = &glyphs[0];
                boxes.push([g.x - 0.5 * total - pad, g.y - 0.6 * px, g.x + 0.5 * total + pad, g.y + 0.6 * px]);
            } else {
                for g in &glyphs {
                    let r = 0.55 * px;
                    boxes.push([g.x - r, g.y - r, g.x + r, g.y + r]);
                }
            }
            if let Some((x, y, _)) = marker {
                boxes.push([x - 5. * dpr, y - 5. * dpr, x + 5. * dpr, y + 5. * dpr]);
            }
            if boxes.iter().all(|b| b[2] < 0. || b[0] > view.w || b[3] < 0. || b[1] > view.h) {
                continue;
            }
            if !selected && boxes.iter().any(|b| collide(b, &placed)) {
                // A landing site keeps its marker when its name does not fit.
                if let Some((mx, my, z)) = marker {
                    ctx.set_global_alpha(smoothstep(0., 0.2, z));
                    draw_marker(&ctx, group, mx, my, dpr);
                    let b = [mx - 5. * dpr, my - 5. * dpr, mx + 5. * dpr, my + 5. * dpr];
                    placed.push(b);
                    self.rendered.push(Rendered { key, boxes: vec![b], center: (mx, my), marker: Some((mx, my)) });
                }
                continue;
            }
            placed.extend(boxes.iter().copied());
            let hidden = e.hidden == Some(true);
            let alpha = smoothstep(0., 0.2, depth) * if hidden { 0.35 } else { 1. };
            ctx.set_global_alpha(alpha);
            if let Some((mx, my, _)) = marker {
                draw_marker(&ctx, group, mx, my, dpr);
                if e.lon.is_some() || e.path.is_some() {
                    let (gx, gy) = (glyphs.iter().map(|g| g.x).sum::<f64>() / glyphs.len() as f64, glyphs.iter().map(|g| g.y).sum::<f64>() / glyphs.len() as f64);
                    ctx.set_stroke_style_str(&st.color);
                    ctx.set_line_width(dpr);
                    ctx.begin_path();
                    ctx.move_to(mx, my);
                    ctx.line_to(gx, gy);
                    ctx.stroke();
                }
            }
            ctx.set_font(&font);
            for pass in 0..2 {
                if pass == 0 && !st.halo {
                    continue;
                }
                if pass == 0 {
                    ctx.set_stroke_style_str("rgba(0,0,0,0.85)");
                    ctx.set_line_width((0.22 * px).max(2. * dpr));
                } else {
                    ctx.set_fill_style_str(&st.color);
                }
                for g in &glyphs {
                    ctx.save();
                    let _ = ctx.translate(g.x, g.y);
                    let _ = ctx.rotate(g.angle);
                    let _ = if pass == 0 { ctx.stroke_text(&g.text, 0., 0.) } else { ctx.fill_text(&g.text, 0., 0.) };
                    ctx.restore();
                }
            }
            let center = (glyphs.iter().map(|g| g.x).sum::<f64>() / glyphs.len() as f64, glyphs.iter().map(|g| g.y).sum::<f64>() / glyphs.len() as f64);
            if selected && self.edit_mode {
                ctx.set_global_alpha(1.);
                let u = boxes.iter().fold([f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY], |a, b| [a[0].min(b[0]), a[1].min(b[1]), a[2].max(b[2]), a[3].max(b[3])]);
                ctx.set_stroke_style_str("#4fb3ff");
                ctx.set_line_width(dpr);
                let dash = js_sys::Array::of2(&(4. * dpr).into(), &(3. * dpr).into());
                let _ = ctx.set_line_dash(&dash);
                ctx.stroke_rect(u[0], u[1], u[2] - u[0], u[3] - u[1]);
                if let Some(path) = e.path.as_ref() {
                    ctx.begin_path();
                    for (k, v) in Self::curve(path).iter().enumerate() {
                        let (x, y, _) = view.project(*v);
                        if k == 0 { ctx.move_to(x, y) } else { ctx.line_to(x, y) }
                    }
                    ctx.stroke();
                    let _ = ctx.set_line_dash(&js_sys::Array::new());
                    for q in path {
                        let (x, y, _) = view.project(unit(q[0], q[1]));
                        ctx.begin_path();
                        let _ = ctx.arc(x, y, 6. * dpr, 0., std::f64::consts::TAU);
                        ctx.set_fill_style_str("#4fb3ff");
                        ctx.fill();
                        ctx.set_stroke_style_str("#000");
                        ctx.stroke();
                    }
                }
                let _ = ctx.set_line_dash(&js_sys::Array::new());
            }
            self.rendered.push(Rendered { key, boxes, center, marker: marker.map(|m| (m.0, m.1)) });
            self.shown += 1;
        }
        ctx.set_global_alpha(1.);
    }

    /// Label (and path handle) under a device pixel, from the last frame.
    fn hit(&self, view: &View, x: f64, y: f64) -> Option<(String, DragKind)> {
        let r = 8. * view.dpr;
        if let Some(key) = &self.selected {
            if let Some(path) = self.edits.get(key).and_then(|e| e.path.as_ref()) {
                for (i, q) in path.iter().enumerate() {
                    let (px, py, z) = view.project(unit(q[0], q[1]));
                    if z > 0. && (px - x).hypot(py - y) < r {
                        return Some((key.clone(), DragKind::Handle(i)));
                    }
                }
            }
        }
        let s = 2. * view.dpr;
        self.rendered
            .iter()
            .find(|l| l.boxes.iter().any(|b| x >= b[0] - s && x <= b[2] + s && y >= b[1] - s && y <= b[3] + s))
            .map(|l| (l.key.clone(), DragKind::Body))
    }

    /// Start dragging the label under the pointer (edit mode). Returns whether one was hit; a
    /// miss clears the selection.
    pub fn press(&mut self, view: &View, x: f64, y: f64) -> bool {
        if !self.edit_mode {
            return false;
        }
        let Some((key, kind)) = self.hit(view, x, y) else {
            if self.selected.take().is_some() {
                self.changed();
            }
            return false;
        };
        let Some(at) = view.unproject(x, y) else { return false };
        // A straight label without a set position starts from where it is drawn.
        if matches!(kind, DragKind::Body) {
            let center = self.rendered.iter().find(|r| r.key == key).map(|r| r.center);
            let e = self.edit(&key);
            if e.path.is_none() && e.lon.is_none() {
                if let Some((lo, la)) = center.and_then(|(cx, cy)| view.unproject(cx, cy)).map(lonlat) {
                    e.lon = Some(lo);
                    e.lat = Some(la);
                }
            }
        }
        self.selected = Some(key.clone());
        self.drag = Some(Drag { key, kind, last: at });
        self.changed();
        true
    }

    /// Continue a drag; returns whether one is in progress.
    pub fn drag_to(&mut self, view: &View, x: f64, y: f64) -> bool {
        let Some(d) = self.drag.as_mut() else { return false };
        let Some(at) = view.unproject(x, y) else { return true };
        let (key, last) = (d.key.clone(), d.last);
        d.last = at;
        let handle = match d.kind {
            DragKind::Handle(i) => Some(i),
            DragKind::Body => None,
        };
        let e = self.edit(&key);
        let round = round4;
        match (handle, e.path.as_mut()) {
            (Some(i), Some(p)) if i < p.len() => {
                let (lo, la) = lonlat(at);
                p[i] = [round(lo), round(la)];
            }
            (None, Some(p)) => {
                for q in p.iter_mut() {
                    let (lo, la) = lonlat(rotate_ab(last, at, unit(q[0], q[1])));
                    *q = [round(lo), round(la)];
                }
            }
            _ => {
                if let (Some(lo), Some(la)) = (e.lon, e.lat) {
                    let (lo, la) = lonlat(rotate_ab(last, at, unit(lo, la)));
                    e.lon = Some(round(lo));
                    e.lat = Some(round(la));
                }
            }
        }
        self.changed();
        true
    }

    pub fn release(&mut self) -> bool {
        self.drag.take().is_some()
    }

    /// Landing site whose marker is under a device pixel, for the readout.
    pub fn site_at(&self, x: f64, y: f64, dpr: f64) -> Option<String> {
        self.rendered
            .iter()
            .filter_map(|r| r.marker.map(|m| (r, m)))
            .find(|(_, m)| (m.0 - x).hypot(m.1 - y) < 7. * dpr)
            .and_then(|(r, _)| self.label(&r.key))
            .map(|l| l.info.clone())
    }
}

fn draw_marker(ctx: &Ctx, group: Group, x: f64, y: f64, dpr: f64) {
    ctx.begin_path();
    if group == Group::Crewed {
        let _ = ctx.arc(x, y, 4.5 * dpr, 0., std::f64::consts::TAU);
        ctx.set_fill_style_str("#ffd24a");
    } else {
        let r = 4.5 * dpr;
        ctx.move_to(x, y - r);
        ctx.line_to(x + r, y);
        ctx.line_to(x, y + r);
        ctx.line_to(x - r, y);
        ctx.close_path();
        ctx.set_fill_style_str("#8fdcff");
    }
    ctx.fill();
    ctx.set_stroke_style_str("#000");
    ctx.set_line_width(1.5 * dpr);
    ctx.stroke();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotation_takes_a_to_b() {
        let (a, b) = (unit(10., 20.), unit(-30., 5.));
        let r = rotate_ab(a, b, a);
        assert!((0..3).all(|k| (r[k] - b[k]).abs() < 1e-12));
        let v = unit(50., -40.);
        assert!((norm(rotate_ab(a, b, v)) - 1.).abs() < 1e-12);
        assert!((dot(rotate_ab(a, b, v), b) - dot(v, a)).abs() < 1e-12);
    }

    #[test]
    fn curve_passes_through_control_points() {
        let path = [[0., 0.], [10., 5.], [20., 0.]];
        let c = Overlay::curve(&path);
        assert_eq!(c.len(), 2 * 24 + 1);
        for (i, q) in path.iter().enumerate() {
            let p = unit(q[0], q[1]);
            assert!(dot(c[i * 24], p) > 1. - 1e-12);
        }
    }

    #[test]
    fn projection_round_trip() {
        let (lo, la) = (0.4f64, -0.3f64);
        let view = View {
            e: [-lo.sin(), lo.cos(), 0.],
            n: [-la.sin() * lo.cos(), -la.sin() * lo.sin(), la.cos()],
            u: [la.cos() * lo.cos(), la.cos() * lo.sin(), la.sin()],
            scale: 500.,
            w: 1200.,
            h: 800.,
            dpr: 1.,
        };
        let v = unit(30., -10.);
        let (x, y, z) = view.project(v);
        assert!(z > 0.);
        let w = view.unproject(x, y).unwrap();
        assert!(dot(v, w) > 1. - 1e-12);
    }

    #[test]
    fn edits_round_trip_and_tidy() {
        let mut o = Overlay::new(None);
        o.set_features(r#"{"features":[[4004,"Montes Apenninus","MO",0.0253,19.8714,599.675,17.542,13.837]]}"#).unwrap();
        o.set_style("f4004", r##"{"size":14,"bold":true,"color":"#ffffff"}"##).unwrap();
        o.set_curved("f4004", true);
        let path = o.edits["f4004"].path.clone().unwrap();
        assert_eq!(path.len(), 3);
        let json = o.edits_json();
        let mut p = Overlay::new(None);
        p.set_edits(&json).unwrap();
        assert_eq!(p.edits["f4004"], o.edits["f4004"]);
        assert_eq!(p.edits["f4004"].name.as_deref(), Some("Montes Apenninus"));
        o.set_style("f4004", r#"{"size":null,"bold":null,"color":null}"#).unwrap();
        o.set_curved("f4004", false);
        assert!(!o.edits.contains_key("f4004"));
    }
}
