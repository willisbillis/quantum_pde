function tracedFFT(a, invert) {
  const n = a.length >> 1;
  console.log('Initial:', JSON.stringify(a));
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; bit && (j & bit); bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      let t = a[2 * i]; a[2 * i] = a[2 * j]; a[2 * j] = t;
      t = a[2 * i + 1]; a[2 * i + 1] = a[2 * j + 1]; a[2 * j + 1] = t;
    }
  }
  console.log('After bit reversal:', JSON.stringify(a));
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
        const nR = wR * wlenR - wI * wlenI;
        const nI = wR * wlenI + wI * wlenR;
        wR = nR; wI = nI;
      }
    }
    console.log(`After len=${len}:`, JSON.stringify(a));
  }
  if (invert) { const inv = 1 / n; for (let i = 0; i < a.length; i++) a[i] *= inv; }
  return a;
}

const b = [1,0, 0.5,0, 0.25,0, 0.1,0];
tracedFFT(b.slice(), false);
