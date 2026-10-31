// Pure preview math: no browser or WebGL calls.
const HeartRegion = (() => {
  // DICOM BIPED coordinates: +X left, +Y posterior, +Z superior.
  function direction(vector) {
    if (!Array.isArray(vector) || vector.length !== 3 || vector.some(n => !Number.isFinite(n))) return '?';
    const norm = Math.hypot(...vector);
    if (!(norm > 0)) return '?';
    const positive = ['L','P','S'], negative = ['R','A','I'];
    return vector.map((value,i) => ({value,i})).filter(v => Math.abs(v.value)/norm >= 0.2)
      .sort((a,b) => Math.abs(b.value)-Math.abs(a.value) || a.i-b.i)
      .map(v => v.value > 0 ? positive[v.i] : negative[v.i]).join('') || '?';
  }
  function validate(dimensions, bounds) {
    if (dimensions.length !== 3 || bounds.length !== 3 || dimensions.some(n => !Number.isInteger(n) || n < 1)) throw new Error('Invalid volume dimensions');
    for (let i = 0; i < 3; i++) {
      const pair = bounds[i];
      if (!pair || pair.length !== 2 || !pair.every(Number.isInteger) || pair[0] < 0 || pair[1] >= dimensions[i] || pair[0] > pair[1]) throw new Error('Enter valid 3D region bounds for each axis.');
    }
    return bounds;
  }
  function surface(values, dimensions, axes, bounds, threshold) {
    validate(dimensions, bounds);
    if (!Number.isFinite(threshold) || values.length !== dimensions[0]*dimensions[1]*dimensions[2]) throw new Error('Invalid preview input');
    const size = bounds.map(([a,b]) => b-a+1);
    const step = Math.max(1,Math.ceil(Math.cbrt(size[0]*size[1]*size[2] / 1000000)));
    const maxPoints = size.reduce((n, width) => n*Math.ceil(width/step), 1);
    const positions = new Float32Array(maxPoints*3);
    const lengths = size.map((n,i) => Math.max(1,n-1)*Math.hypot(...axes[i]));
    const scale = 1.5 / Math.max(...lengths), center = bounds.map(([a,b]) => (a+b)/2);
    const at = (x,y,z) => values[x + dimensions[0]*(y + dimensions[1]*z)];
    const [[x0,x1],[y0,y1],[z0,z1]] = bounds;
    let used = 0;
    for (let z=z0; z<=z1; z+=step) for (let y=y0; y<=y1; y+=step) for (let x=x0; x<=x1; x+=step) {
      if (at(x,y,z) < threshold) continue;
      const boundary = x-step<x0 || y-step<y0 || z-step<z0 || x+step>x1 || y+step>y1 || z+step>z1 ||
        at(x-step,y,z)<threshold || at(x+step,y,z)<threshold || at(x,y-step,z)<threshold || at(x,y+step,z)<threshold || at(x,y,z-step)<threshold || at(x,y,z+step)<threshold;
      if (!boundary) continue;
      for (let k=0;k<3;k++) positions[used++] = scale*((x-center[0])*axes[0][k] + (y-center[1])*axes[1][k] + (z-center[2])*axes[2][k]);
    }
    return {positions: positions.subarray(0,used), step};
  }
  return {direction, validate, surface};
})();
if (typeof module !== 'undefined' && module.exports) module.exports = HeartRegion;
