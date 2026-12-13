'use strict';

// Compact butterfly trace for a four-point constant signal.
const a = [1, 0, 1, 0, 1, 0, 1, 0];
const n = 4;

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
  const ang = -2 * Math.PI / len;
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

console.log('DC for n=4 constant:', a[0]);
