function manualFFT(a, invert) {
  const n = a.length >> 1;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; bit && (j & bit); bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      let t = a[2 * i]; a[2 * i] = a[2 * j]; a[2 * j] = t;
      t = a[2 * i + 1]; a[2 * i + 1] = a[2 * j + 1]; a[2 * j + 1] = t;
    }
  }
  for (let len = 2; len <= n; len <<= 1) {
    const ang = -(invert ? -(2 * Math.PI) / len : (2 * Math.PI) / len);
    const wlenR = Math.cos(ang), wlenI = Math.sin(ang);
    for (let i = 0; i < n; i += len) {
      let wR = 1, wI = 0;
      for (let k = 0; k < len / 2; k++) {
        const u0 = i + k, u1 = i + k + len / 2;
        const ur = a[2 * u0], ui = a[2 * u0 + 1];
        const wr = a[2 * u1], wi = a[2 * u1 + 1];
        const tr = wR * wr - wI * wi;
        const ti = wR * wi + wI * wr;
        a[2 * u0] = ur + tr; a[2 * u0 + 1] = ui + ti;
        a[2 * u1] = ur - tr; a[2 * u1 + 1] = ui - ti;
        let nR = wR * wlenR - wI * wlenI;
        let nI = wR * wlenI + wI * wlenR;
        wR = nR; wI = nI;
      }
    }
  }
  if (invert) { const inv = 1 / n; for (let i = 0; i < a.length; i++) a[i] *= inv; }
  return a;
}

// n=4 constant 1.0
let a = [1,0,1,0,1,0,1,0];
console.log('After bit reversal:', JSON.stringify(a));
manualFFT(a, false);
console.log('Forward FFT result:', JSON.stringify(a));
console.log('Expected: DC=4.0, rest=0');

// Non-constant test
let b = [1,0, 0.5,0, 0.25,0, 0.1,0];
let bref = b.slice();
manualFFT(bref, false);
console.log('\nNon-constant forward:', JSON.stringify(bref));
const N = 4;
const ref = [];
for (let k = 0; k < N; k++) {
  let re=0, im=0;
  for (let j=0;j<N;j++){
    const ang = -2*Math.PI*k*j/N;
    re += b[2*j]*Math.cos(ang) - b[2*j+1]*Math.sin(ang);
    im += b[2*j]*Math.sin(ang) + b[2*j+1]*Math.cos(ang);
  }
  ref.push([re, im]);
}
console.log('Reference DFT:', JSON.stringify(ref));
let err = 0;
for (let k=0;k<N;k++) err = Math.max(err, Math.abs(bref[2*k]-ref[k][0]), Math.abs(bref[2*k+1]-ref[k][1]));
console.log('Forward error:', err.toFixed(4));

// Round trip
let c = b.slice();
manualFFT(c, false);
manualFFT(c, true);
let rerr = 0;
for (let i=0;i<c.length;i++) rerr = Math.max(rerr, Math.abs(c[i]-b[i]));
console.log('Round-trip error:', rerr.toFixed(4));
