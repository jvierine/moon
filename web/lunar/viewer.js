const canvas = document.querySelector('canvas');
const status = document.querySelector('#status');

async function start() {
  const gl = canvas.getContext('webgl2');
  if (!gl) throw Error('This browser does not provide WebGL2.');
  const [module, data] = await Promise.all([
    fetch('sphere.wasm').then(r => r.arrayBuffer()).then(b => WebAssembly.instantiate(b)),
    fetch('power-db.bin').then(r => { if (!r.ok) throw Error('Radar coverage is unavailable.'); return r.arrayBuffer(); })
  ]);
  const wasm = module.instance.exports;
  const vertex = wasm.build_mesh();
  const count = wasm.mesh_len();
  const program = gl.createProgram();
  for (const [type, source] of [
    [gl.VERTEX_SHADER, `#version 300 es
      layout(location=0) in vec3 position;
      layout(location=1) in vec2 coord;
      uniform vec4 camera; uniform vec4 rotation;
      out vec2 uv;
      out float depth;
      void main(){
vec3 p=position+2.*cross(rotation.xyz,cross(rotation.xyz,position)+rotation.w*position);
gl_Position=vec4(p.xy*camera.xy+camera.zw,-p.z,1.);
        depth=p.z;uv=coord;
      }`],
    [gl.FRAGMENT_SHADER, `#version 300 es
      precision highp float;
      uniform sampler2D coverage;
      uniform vec2 limits; uniform vec3 stops[5];
      in vec2 uv;
      in float depth;
      out vec4 color;
      void main(){
float value=texture(coverage,uv).r;
vec3 base=vec3(.14,.17,.20)*(.55+.45*max(0.,depth));
if(isnan(value)){color=vec4(base,1.);return;}
float t=clamp((value-limits.x)/(limits.y-limits.x),0.,1.)*4.;
int i=min(int(t),3);
color=vec4(mix(stops[i],stops[i+1],t-float(i)),1.);
      }`]
  ]) {
    const shader = gl.createShader(type);
    gl.shaderSource(shader, source);
    gl.compileShader(shader);
    if (!gl.getShaderParameter(shader, gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(shader));
    gl.attachShader(program, shader);
  }
  gl.linkProgram(program);
  if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
  gl.useProgram(program);
  gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer());
  gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(wasm.memory.buffer, vertex, count), gl.STATIC_DRAW);
  for (const [attribute, size, offset] of [[0,3,0],[1,2,12]]) {
    gl.enableVertexAttribArray(attribute);
    gl.vertexAttribPointer(attribute,size,gl.FLOAT,false,20,offset);
  }
  if (data.byteLength !== 1440*720*4) throw Error('Unexpected radar texture size.');
  gl.bindTexture(gl.TEXTURE_2D,gl.createTexture());
  gl.texImage2D(gl.TEXTURE_2D,0,gl.R32F,1440,720,0,gl.RED,gl.FLOAT,new Float32Array(data));
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);
  gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
  gl.enable(gl.DEPTH_TEST);
  const camera = gl.getUniformLocation(program,'camera');
const rotationUniform = gl.getUniformLocation(program, 'rotation');
const limitsUniform = gl.getUniformLocation(program, 'limits');
const stopsUniform = gl.getUniformLocation(program, 'stops[0]');
const byId = id => document.getElementById(id);
const palettes = [
  ['000000','404040','808080','bfbfbf','ffffff'],
  ['440154','3b528b','21918c','5ec962','fde725'],
  ['000004','51127c','b73779','fc8961','fcfdbf'],
  ['041522','18496c','3d92bb','94d7e8','f2ffff']
];
let rotation = [0,0,0,1], zoom = .88, pan = [0,0], drag = null;
let limits = [23.25,42.30], palette = 0;
  function draw() {
    const ratio=devicePixelRatio || 1;
    const w=Math.max(1,Math.round(canvas.clientWidth*ratio)),h=Math.max(1,Math.round(canvas.clientHeight*ratio));
    if(canvas.width!==w || canvas.height!==h){canvas.width=w;canvas.height=h;}
    gl.viewport(0,0,w,h);
    gl.clearColor(.031,.039,.047,1);
    gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
gl.uniform4f(camera,zoom*Math.min(1,h/w),zoom*Math.min(1,w/h),...pan);
gl.uniform4fv(rotationUniform,rotation);
gl.uniform2fv(limitsUniform,limits);
const colors = palettes[palette];
gl.uniform3fv(stopsUniform,colors.flatMap(hex => [0,2,4].map(i => parseInt(hex.slice(i,i+2),16)/255)));
byId('scale').style.background = 'linear-gradient(to right,' + colors.map(hex=>'#'+hex).join(',') + ')';
byId('scale-min').textContent = limits[0] + ' dB';
byId('scale-max').textContent = limits[1] + ' dB';
    gl.drawArrays(gl.TRIANGLES,0,count/5);
  }
function pointer(e) {
  const r=canvas.getBoundingClientRect();
  return [2*(e.clientX-r.left)/r.width-1, 1-2*(e.clientY-r.top)/r.height];
}
function trackball([x,y]) {
  const w=canvas.clientWidth,h=canvas.clientHeight;
  x=(x-pan[0])*w/Math.min(w,h)/zoom;
  y=(y-pan[1])*h/Math.min(w,h)/zoom;
  const radius=Math.hypot(x,y);
  const z=radius<Math.SQRT1_2?Math.sqrt(1-radius*radius):.5/radius;
  const norm=Math.hypot(x,y,z);
  return [x/norm,y/norm,z/norm];
}
function rotate(a,b) {
  const [x,y,z]=[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const w=1+a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const [i,j,k,l]=rotation;
  const next=[w*i+x*l+y*k-z*j,w*j-x*k+y*l+z*i,w*k+x*j-y*i+z*l,w*l-x*i-y*j-z*k];
  const norm=Math.hypot(...next);
  if(norm>1e-10) rotation=next.map(v=>v/norm);
}
function changeZoom(factor, at=pan) {
  const next=Math.max(.25,Math.min(12,zoom*factor));
  pan=pan.map((value,i)=>at[i]+(value-at[i])*next/zoom);
  zoom=next;
  draw();
}
canvas.oncontextmenu=e=>e.preventDefault();
canvas.onpointerdown=e=>{
  if(drag || ![0,1,2].includes(e.button))return;
  drag={id:e.pointerId,point:pointer(e),pan:e.shiftKey||e.button!==0};
  canvas.setPointerCapture(e.pointerId);
};
canvas.onlostpointercapture=e=>{if(drag?.id===e.pointerId) drag=null;};
canvas.onpointermove=e=>{
  if(drag?.id!==e.pointerId)return;
  const next=pointer(e);
  if(drag.pan) pan=pan.map((component,i)=>component+next[i]-drag.point[i]);
  else rotate(trackball(drag.point),trackball(next));
  drag.point=next;
  draw();
};
canvas.addEventListener('wheel',e=>{
  e.preventDefault();
  const pixels=e.deltaY*(e.deltaMode===1?16:e.deltaMode===2?canvas.clientHeight:1);
  changeZoom(Math.exp(-Math.max(-250,Math.min(250,pixels))*.002),pointer(e));
},{passive:false});
byId('zoom-in').onclick=()=>changeZoom(1.3);
byId('zoom-out').onclick=()=>changeZoom(1/1.3);
byId('reset').onclick=()=>{rotation=[0,0,0,1];zoom=.88;pan=[0,0];draw();};
function setColors(){
  const min=byId('min').valueAsNumber,max=byId('max').valueAsNumber;
  byId('limits-error').textContent=min<max?'':'Min must be below max.';
  if(Number.isFinite(min)&&Number.isFinite(max)&&min<max)limits=[min,max];
  palette=byId('palette').selectedIndex;
  draw();
}
for(const id of ['min','max','palette']) byId(id).oninput=setColors;
byId('reset-colors').onclick=()=>{
  byId('min').value=23.25;byId('max').value=42.30;byId('palette').selectedIndex=0;setColors();
};
  new ResizeObserver(draw).observe(canvas);
  draw();
  status.textContent='Drag to rotate · Shift-drag or right-drag to pan · Scroll to zoom at the pointer. Dark gray is outside fitted coverage.';
}
start().catch(error => { status.textContent=error.message; console.error(error); });
