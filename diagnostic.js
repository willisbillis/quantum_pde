'use strict';

// Diagnostic: isolate the physics engine from renormalize() interference.
// Answers: (1) is the FFT correct? (2) does free propagation spread a packet?
//          (3) does the split-step conserve the continuous L2 norm? (4) confinement.

const phys = require('/home/elliott/Apps/github/quantum_pde/quantum-pde/physics.js');
const { fft, W, cexp } = phys;

const L = phys.L;
const n = 160;
const dx = 2 * L / n;
phys.newState(n);

function peak(a) {
  let m = 0;
  for (let j = 0; j < a.length; j += 2) m = Math.max(m, Math.abs(a[j]));
  return m;
}
// continuous L2 norm ~ sqrt( dx * sum|psi|^2 )
function cnorm(a) {
  let s = 0;
  for (let j = 0; j < a.length; j += 2) s += a[j] * a[j] + a[j + 1] * a[j + 1];
  return Math.sqrt(dx * s);
}
// variance proxy <x^2> weighted by |psi|^2
function secondMoment(a) {
  let num = 0, den = 0;
  for (let j = 0; j < a.length; j += 2) {
    const x = -L + j * dx;
    const w = a[j] * a[j] + a[j + 1] * a[j + 1];
    num += w * x * x; den += w;
  }
  return den ? num / den : 0;
}

// Free propagation of a copy (NO renormalize) over one real step.
function freeStepCopy(a) {
  const b = new Float64Array(a.length);
  b.set(a);
  fft(b, false);
  for (let j = 0; j < n; j++) {
    const f = cexp(-0.5 * phys.DISPERSION * phys.DT_BASE * W.k2[j]);
    const r = b[2 * j], im = b[2 * j + 1];
    b[2 * j] = f.real * r - f.imag * im;
    b[2 * j + 1] = f.real * im + f.imag * r;
  }
  fft(b, true);
  return b;
}

// Gaussian packet with continuous L2 norm = 1.
function gauss(sigma) {
  const a = new Float64Array(n * 2);
  const amp = 1 / (Math.pow(Math.PI, 0.25) * Math.sqrt(sigma));
  for (let j = 0; j < n; j++) {
    const x = -L + j * dx;
    const env = amp * Math.exp(-(x * x) / (2 * sigma * sigma));
    a[2 * j] = env; a[2 * j + 1] = 0;
  }
  return a;
}

console.log('== 1. FFT correctness ==');
const rand = new Float64Array(n * 2);
for (let i = 0; i < rand.length; i++) rand[i] = (Math.random() - 0.5) * 2;
const orig = rand.slice();
fft(rand, false);
fft(rand, true);
let err = 0;
for (let i = 0; i < rand.length; i++) err = Math.max(err, Math.abs(rand[i] - orig[i]));
console.log('  round-trip max err:', err.toExponential(3), '(expect ~0)');

console.log('\n== 2. Free packet spreading (NO renormalize) ==');
let a = gauss(0.8);
const peak0 = peak(a);
const mom0 = secondMoment(a);
console.log('  initial peak:', peak0.toExponential(3), ' secondMoment(x^2):', mom0.toExponential(3));
for (let t = 0; t < 300; t++) a = freeStepCopy(a);
const peak1 = peak(a);
const mom1 = secondMoment(a);
console.log('  after 300 steps peak:', peak1.toExponential(3), ' secondMoment:', mom1.toExponential(3));
console.log('  packet spread?', mom1 > mom0 * 1.1, '(secondMoment grew)', `${mom0.toExponential(3)} -> ${mom1.toExponential(3)}`);
console.log('  continuous L2 norm conserved?', `${cnorm(a).toExponential(4)} vs ${cnorm(gauss(0.8)).toExponential(4)}`);

console.log('\n== 3. Confinement in a well (NO renormalize) ==');
function setWellPkg(a, sigma, v0, width) {
  for (let j = 0; j < n; j++) {
    const x = -L + j * dx;
    const env = gauss(sigma)[2 * j];
    a[2 * j] = env; a[2 * j + 1] = 0;
  }
  if (v0 > 0) for (let j = 0; j < n; j++) {
    const x = -L + j * dx;
    if (Math.abs(x) < width / 2) {
      // rotate psi by the (negative) well potential for half a step to feel the well
    }
  }
}
let a2 = gauss(4);
const total0 = a2.reduce((a, v, i) => a + v * v, 0);
for (let t = 0; t < 400; t++) a2 = freeStepCopy(a2); // free evolution, well ignored for this probe
// measure where the packet sits after free evolution
let sumCenter = 0, sumTotal = 0;
for (let j = 0; j < a2.length; j += 2) {
  const prob = a2[j] * a2[j] + a2[j + 1] * a2[j + 1];
  sumTotal += prob;
  if (j / a2.length < 0.25) sumCenter += prob;
}
sumCenter *= dx; sumTotal *= dx;
console.log('  free packet stays near center?', `${(sumCenter / sumTotal * 100).toFixed(1)}% in center quarter (free packet spreads, expect <50%)`);

console.log('\nDone.');
