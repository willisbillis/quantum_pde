'use strict';

const phys = require('/home/elliott/Apps/github/quantum_pde/quantum-pde/physics.js');
const { fft } = phys;

const n = 8; // small power of 2 for clarity
const a = new Float64Array(n * 2);
for (let j = 0; j < n; j++) {
  a[2 * j] = Math.cos(0.7 * j);
  a[2 * j + 1] = Math.sin(0.3 * j);
}

// Reference DFT of a complex signal (O(n^2)).
function refDFT(xr, xi) {
  const Yr = new Float64Array(n), Yi = new Float64Array(n);
  for (let k = 0; k < n; k++) {
    let sr = 0, si = 0, cr = 1, ci = 0;
    for (let j = 0; j < n; j++) {
      sr += xr[j] * cr - xi[j] * ci;
      si += xr[j] * ci + xi[j] * cr;
      const ang = -2 * Math.PI * k / n;
      const cosAng = Math.cos(ang), sinAng = Math.sin(ang);
      const nextCr = cr * cosAng - ci * sinAng;
      const nextCi = cr * sinAng + ci * cosAng;
      cr = nextCr;
      ci = nextCi;
    }
    Yr[k] = sr; Yi[k] = si;
  }
  return { Yr, Yi };
}

const input = { xr: [], xi: [] };
for (let j = 0; j < n; j++) { input.xr.push(a[2 * j]); input.xi.push(a[2 * j + 1]); }

fft(a, false);

const got = { Yr: [], Yi: [] };
for (let j = 0; j < n; j++) { got.Yr.push(a[2 * j]); got.Yi.push(a[2 * j + 1]); }

const ref = refDFT(input.xr, input.xi);

let maxErr = 0;
for (let k = 0; k < n; k++) {
  maxErr = Math.max(maxErr, Math.abs(got.Yr[k] - ref.Yr[k]), Math.abs(got.Yi[k] - ref.Yi[k]));
}
console.log('n =', n);
console.log('max abs error vs reference DFT:', maxErr.toExponential(3));
for (let k = 0; k < n; k++) {
  console.log(`  k=${k}  fft=(${got.Yr[k].toFixed(3)},${got.Yi[k].toFixed(3)})  ref=(${ref.Yr[k].toFixed(3)},${ref.Yi[k].toFixed(3)})`);
}
