'use strict';
const phys = require('/home/elliott/Apps/github/quantum_pde/quantum-pde/physics.js');
const { fft } = phys;

// Test A: unit impulse at index 0 -> FFT of all ones (real).
console.log('== Test A: impulse at 0 ==');
{
  const n = 8;
  const a = new Float64Array(n * 2);
  a[0] = 1; // impulse, real
  fft(a, false);
  let ok = true;
  for (let j = 0; j < n; j++) {
    const err = Math.abs(a[2 * j] - 1) + Math.abs(a[2 * j + 1]);
    if (err > 1e-9) ok = false;
    process.stdout.write(`  bin ${j}: (${a[2 * j].toFixed(4)},${a[2 * j + 1].toFixed(4)})${j === n - 1 ? '\n' : '  '}`);
  }
  console.log('  all bins == 1 (real)?', ok);
}

// Test B: real constant array [1,1,...,1] -> impulse at DC (real part = n at k=0, else 0).
console.log('== Test B: constant 1 ==');
{
  const n = 8;
  const a = new Float64Array(n * 2);
  for (let j = 0; j < n; j++) a[2 * j] = 1;
  fft(a, false);
  let ok = true;
  for (let j = 0; j < n; j++) {
    const expect = j === 0 ? n : 0;
    const err = Math.abs(a[2 * j] - expect) + Math.abs(a[2 * j + 1]);
    if (err > 1e-9) ok = false;
  }
  console.log('  correct impulse at DC?', ok);
  console.log('  k=0 bin:', a[0].toFixed(3), '(expect', n, ')');
}

// Test C: signal with known DFT: a[2j]=cos(2*pi*j/n) should give impulse at k=1.
console.log('== Test C: cos(2*pi*j/n) -> DC k=1 ==');
{
  const n = 8;
  const a = new Float64Array(n * 2);
  for (let j = 0; j < n; j++) a[2 * j] = Math.cos(2 * Math.PI * j / n);
  fft(a, false);
  console.log('  k=0:', a[2*0].toFixed(3), ' k=1:', a[2*1].toFixed(3), ' k=2:', a[2*2].toFixed(3));
  console.log('  expect impulse at k=1 (real=4)');
}
