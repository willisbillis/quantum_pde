'use strict';

// Verify that the implemented butterfly sign and inverse normalization agree.
function fft(a, invert) {
  const n = a.length >> 1;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; bit && (j & bit); bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      const tr = a[2 * i], ti = a[2 * i + 1];
      a[2 * i] = a[2 * j]; a[2 * i + 1] = a[2 * j + 1];
      a[2 * j] = tr; a[2 * j + 1] = ti;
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
        const nextR = wR * wlenR - wI * wlenI;
        const nextI = wR * wlenI + wI * wlenR;
        wR = nextR; wI = nextI;
      }
    }
  }
  if (invert) {
    for (let i = 0; i < a.length; i++) a[i] /= n;
  }
}

const b = [1, 0, 0.5, 0, 0.25, 0, 0.1, 0];
const N = 4;
const ref = [];
for (let k = 0; k < N; k++) {
  let re = 0, im = 0;
  for (let j = 0; j < N; j++) {
    const ang = -2 * Math.PI * k * j / N;
    re += b[2 * j] * Math.cos(ang) - b[2 * j + 1] * Math.sin(ang);
    im += b[2 * j] * Math.sin(ang) + b[2 * j + 1] * Math.cos(ang);
  }
  ref.push([re, im]);
}
const got = b.slice();
fft(got, false);
let forwardError = 0;
for (let k = 0; k < N; k++) {
  forwardError = Math.max(forwardError,
    Math.abs(got[2 * k] - ref[k][0]),
    Math.abs(got[2 * k + 1] - ref[k][1]));
}
fft(got, true);
let roundTripError = 0;
for (let i = 0; i < b.length; i++) roundTripError = Math.max(roundTripError, Math.abs(got[i] - b[i]));
console.log('forward error =', forwardError.toExponential(3));
console.log('round-trip error =', roundTripError.toExponential(3));
