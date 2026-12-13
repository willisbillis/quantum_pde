const phys = require('./physics.js');
const { fft } = phys;
const n = 8;
const a = new Float64Array(n * 2);
for (let j = 0; j < n; j++) { a[2 * j] = Math.cos(0.7 * j); a[2 * j + 1] = Math.sin(0.3 * j); }
const saved = a.slice();
fft(a, false);
console.log('forward FFT:', a.slice(0,4).map(x => x.toFixed(2)).join(' '));
fft(a, true);
const err = Math.max(...a.slice().map((x, i) => Math.abs(x - saved[i])));
console.log('round-trip input:', saved.slice(0,4).map(x => x.toFixed(4)).join(' '));
console.log('round-trip back:', a.slice(0,4).map(x => x.toFixed(4)).join(' '));
console.log('round-trip max error:', err.toFixed(4));
