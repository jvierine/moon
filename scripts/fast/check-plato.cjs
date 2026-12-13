// Check a square Chrome screenshot (device pixel ratio 1, controls hidden,
// grid and labels off) from ?layer=fast-oc&site=Plato+region against released
// samples. Uses ImageMagick to read the PNG. Ignore the controls button.
const fs = require('node:fs');
const {execFileSync} = require('node:child_process');
const [dir, file] = process.argv.slice(2);
const image = execFileSync('magick', [file, '-depth','8','gray:-'], {maxBuffer: 32<<20});
const width = Math.sqrt(image.length);
if (!Number.isInteger(width)) throw Error('Expected a square screenshot');
const rad = Math.PI/180, R = 1737.4, lat = 49.84*rad;
const field = id => fs.readFileSync(dir+'/0-'+id+'.bin');
const region = field(64);
const sites = [[71,-9.3,51.62],[73,-12.387,49.4771],[74,-3.228,55.7759],[75,3.0391,54.6312]]
  .map(([id,lon,la])=>[field(id), (lon+3.23)*rad, la*rad]);
const counts = [[0,0],[0,0]];
for (let j=0;j<width;j++) for (let i=0;i<width;i++) {
  if (i<110 && j<60) continue;
  const east = ((i+.5)/width-.5)*900/R, north = (.5-(j+.5)/width)*900/R;
  const up = Math.sqrt(1-east*east-north*north);
  const f = R*Math.sqrt(2/(1+up));
  const x = Math.floor(900+2*f*east), y = Math.floor(900+2*f*north);
  if (x<0 || y<0 || x>=1800 || y>=1800) continue;
  let code = region[x+1800*y], fine = 0;
  const a = up*Math.cos(lat)-north*Math.sin(lat), z = up*Math.sin(lat)+north*Math.cos(lat);
  for (const [data,lo,la] of sites) {
    const b = a*Math.cos(lo)+east*Math.sin(lo);
    const k = 4*R*Math.sqrt(2/(1+b*Math.cos(la)+z*Math.sin(la)));
    const u = Math.floor(200+k*(east*Math.cos(lo)-a*Math.sin(lo)));
    const v = Math.floor(200+k*(z*Math.cos(la)-b*Math.sin(la)));
    if (u>=0 && v>=0 && u<400 && v<400 && data[u+400*v]) {
      code = data[u+400*v]; fine = 1;
    }
  }
  if (!code) continue;
  const expected = Math.round(255*Math.max(0,Math.min(1,(-58+60*(code-1)/254+37)/20)));
  counts[fine][0]++;
  if (Math.abs(expected-image[i+width*j])<=1) counts[fine][1]++;
}
for (const [index,[n,m]] of counts.entries()) {
  console.log(500/(index+1),'m',m,'of',n,'within one gray level');
  if (!n || m/n<.99) process.exitCode=1;
}
