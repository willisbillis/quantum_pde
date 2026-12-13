const phys = require('./physics.js');
const { fft } = phys;
const n = 8;
const a = new Float64Array(n * 2);
for (let j = 0; j < n; j++) { a[2 * j] = Math.cos(0.7 * j); a[2 * j + 1] = Math.sin(0.3 * j); }
const saved = a.slice();

// Reference DFT (unnormalized forward, W = e^{-2πi/N})
const N = n;
const ref = new Float64Array(N * 2);
for (let k = 0; k < N; k++) {
  let re = 0, im = 0;
  for (let j = 0; j < N; j++) {
    const ang = -2 * Math.PI * k * j / N;
    re += a[2*j]*Math.cos(ang) - a[2*j+1]*Math.sin(ang);
    im += a[2*j]*Math.sin(ang) + a[2*j+1]*Math.cos(ang);
  }
  ref[2*k] = re; ref[2*k+1] = im;
}

// Run custom FFT
fft(a, false);

console.log('k  custom_re  ref_re  custom_im  ref_im  |scale_re|  |scale_im|');
for (let k = 0; k < N; k++) {
  const c = a[2*k] + i(a[2*k+1]);
  const r = ref[2*k] + i(ref[2*k+1]);
  console.log(k.toString().padStart(2), c.toFixed(3), r.toFixed(3), a[2*k+1].toFixed(3), ref[2*k+1].toFixed(3), (a[2*k]/ref[2*k]).toFixed(3), (a[2*k+1]/ref[2*k+1]).toFixed(3));
}

function i(x){return x;}
