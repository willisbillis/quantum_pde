'use strict';

// Temporary validation harness for the quantum PDE physics engine.
// Run: node --experimental-vm-modules test_physics.js

const phys = require('./physics.js');

function norm(psi) {
  let s = 0;
  for (let j = 0; j < psi.length; j += 2) s += psi[j] * psi[j] + psi[j + 1] * psi[j + 1];
  return Math.sqrt(s);
}

let pass = 0, fail = 0;
function check(name, cond, detail) {
  if (cond) { pass++; console.log(`  PASS: ${name}`); }
  else { fail++; console.log(`  FAIL: ${name}${detail ? ` -> ${detail}` : ''}`); }
}

function approx(a, b, tol) { return Math.abs(a - b) <= tol; }

console.log('== Test 1: Linear norm conservation (free packet) ==');
{
  const cfg = { n: 160, v0: 0, width: 3, center: 0, sigma: 0.8, k0: 0, x0: 0 };
  phys.newGaussianModel(cfg);
  const psi = phys.getPsi();
  const initial = norm(psi);
  console.log(`  initial norm = ${initial.toFixed(6)}`);
  check('initial norm ≈ 1', approx(initial, 1, 1e-10));
  const N0 = norm(psi);
  for (let t = 0; t < 200; t++) phys.step(psi, phys.DT_BASE, 0, 0, true);
  const N1 = norm(psi);
  console.log(`  final norm = ${N1.toFixed(8)} (delta=${Math.abs(N1-N0).toExponential(3)})`);
  check('norm conserved after 200 steps', Math.abs(N1 - N0) < 1e-8, `${N0.toFixed(8)} -> ${N1.toFixed(8)}`);
}

console.log('== Test 2: Free packet spreading ==');
{
  const cfg = { n: 160, v0: 0, width: 3, center: 0, sigma: 0.8, k0: 0, x0: 0 };
  phys.newGaussianModel(cfg);
  let max = 0;
  for (let j = 0; j < phys.getPsi().length; j += 2) max = Math.max(max, Math.abs(phys.getPsi()[j]));
  const width0 = max;
  for (let t = 0; t < 300; t++) phys.step(phys.getPsi(), phys.DT_BASE, 0, 0, true);
  max = 0;
  for (let j = 0; j < phys.getPsi().length; j += 2) max = Math.max(max, Math.abs(phys.getPsi()[j]));
  console.log(`  peak density: ${width0.toExponential(2)} -> ${max.toExponential(2)} (packet should spread, peak drop)`);
  check('packet spread (peak decreased)', max < width0 * 0.9, `${width0.toExponential(2)} -> ${max.toExponential(2)}`);
}

console.log('== Test 3: Well confinement ==');
{
  const cfg = { n: 160, v0: 20, width: 3, center: 0, sigma: 0.8, k0: 0, x0: 0 };
  phys.newGaussianModel(cfg);
  for (let t = 0; t < 400; t++) phys.step(phys.getPsi(), phys.DT_BASE, 0, 0, true);
  let sumCenter = 0, sumTotal = 0;
  const n = phys.getPsi().length >> 1;
  const dx = 2 * phys.L / n;
  for (let j = 0; j < n; j++) {
    const psi = phys.getPsi();
    const prob = psi[2 * j] * psi[2 * j] + psi[2 * j + 1] * psi[2 * j + 1];
    sumTotal += prob;
    const x = -phys.L + j * dx;
    if (Math.abs(x) < cfg.width / 2) sumCenter += prob;
  }
  sumCenter *= dx; sumTotal *= dx;
  console.log(`  probability inside the square well: ${(sumCenter/sumTotal*100).toFixed(1)}%`);
  check('wavefunction stays confined near well center', (sumCenter/sumTotal) > 0.6, `${(sumCenter/sumTotal*100).toFixed(1)}%`);
}

console.log('== Test 4: Linear potential is unitary (kicks preserve norm) ==');
{
  const cfg = { n: 64, v0: 5, width: 2, center: 0, sigma: 2, k0: 0, x0: 0 };
  phys.newGaussianModel(cfg);
  const psi = phys.getPsi();
  const N0 = norm(psi);
  // Large dt with a strong potential should NOT blow up the norm for a unitary kick.
  for (let t = 0; t < 10; t++) phys.step(psi, 0.2, 0, 0, true);
  const N1 = norm(psi);
  console.log(`  norm with dt=0.2, V0=5: ${N0.toFixed(8)} -> ${N1.toFixed(8)}`);
  check('linear step preserves norm even with large dt', Math.abs(N1 - N0) < 1e-10, `${N0.toFixed(8)} -> ${N1.toFixed(8)}`);
}

console.log('== Test 5: Nonlinear norm conservation (Gross–Pitaevskii) ==');
{
  const cfg = { n: 160, v0: 0, width: 3, center: 0, sigma: 0.8, k0: 0, x0: 0 };
  phys.newGaussianModel(cfg);
  const psi = phys.getPsi();
  const N0 = norm(psi);
  for (let t = 0; t < 200; t++) phys.step(psi, phys.DT_BASE, 1.0, 0, false);
  const N1 = norm(psi);
  console.log(`  norm with g=1: ${N0.toFixed(8)} -> ${N1.toFixed(8)}`);
  check('nonlinear step conserves norm', Math.abs(N1 - N0) < 1e-8, `${N0.toFixed(8)} -> ${N1.toFixed(8)}`);
}

console.log('== Test 6: Repulsive BEC stays positive-definite (no blow-up) ==');
{
  const cfg = { n: 160, v0: 0, width: 3, center: 0, sigma: 1.0, k0: 0, x0: 0 };
  phys.newGaussianModel(cfg);
  const psi = phys.getPsi();
  for (let t = 0; t < 300; t++) phys.step(psi, phys.DT_BASE, 2.0, 0, false);
  const N = norm(psi);
  console.log(`  repulsive g=2 norm after 300 steps: ${N.toFixed(8)}`);
  check('repulsive BEC norm conserved (no blow-up)', Math.abs(N - 1) < 1e-6, N.toFixed(8));
}

console.log('== Test 7: Arbitrary grid FFT round-trip ==');
{
  const n = 160;
  const a = new Float64Array(n * 2);
  for (let j = 0; j < n; j++) {
    a[2 * j] = Math.cos(0.7 * j);
    a[2 * j + 1] = Math.sin(0.3 * j);
  }
  const saved = a.slice();
  phys.fft(a, false);
  phys.fft(a, true);
  let maxError = 0;
  for (let j = 0; j < a.length; j++) maxError = Math.max(maxError, Math.abs(a[j] - saved[j]));
  console.log(`  max arbitrary-grid round-trip error: ${maxError.toExponential(3)}`);
  check('N=160 FFT round-trips', maxError < 1e-10, maxError.toExponential(3));
}

console.log('== Test 8: Damping reduces norm rather than renormalizing it ==');
{
  const cfg = { n: 64, v0: 0, width: 3, center: 0, sigma: 1.0, k0: 0, x0: 0 };
  phys.newGaussianModel(cfg);
  const psi = phys.getPsi();
  for (let t = 0; t < 100; t++) phys.step(psi, phys.DT_BASE, 0, 0.05, true);
  const N = norm(psi);
  const expected = Math.exp(-0.05 * phys.DT_BASE * 100);
  console.log(`  damped norm: ${N.toFixed(8)} (expected ${expected.toFixed(8)})`);
  check('linear damping is not canceled by renormalization', approx(N, expected, 1e-5), N.toFixed(8));
}

console.log(`\n== RESULTS: ${pass} passed, ${fail} failed ==`);
process.exit(fail ? 1 : 0);
