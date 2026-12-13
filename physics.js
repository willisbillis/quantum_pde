'use strict';

/*
 * Quantum PDE Simulator — physics engine
 * -------------------------------------
 * Solves the time-dependent Schrödinger equation
 *
 *     i ∂ψ/∂t = -(D/2) ∂²ψ/∂x² + V(x) ψ
 *
 * and the nonlinear Gross–Pitaevskii equation (for the Bose–Einstein
 * condensate / double-well model)
 *
 *     i ∂ψ/∂t = -(D/2) ∂²ψ/∂x² + V(x) ψ + g |ψ|² ψ
 *
 * using dimensionless units (ħ = 1, m = 1) on a periodic domain
 * x ∈ [-L, L]. Time integration uses the split-step Fourier method:
 *   1. half potential kick in real space,
 *   2. free propagation in Fourier space,
 *   3. half potential kick again.
 * The nonlinear GP term is handled with a symmetric split-step:
 *   1. half potential/nonlinear kick in real space,
 *   2. free propagation in Fourier space,
 *   3. half potential/nonlinear kick in real space.
 */

// ---- Domain & units -------------------------------------------------------
const L = 8;              // half-domain length (x ∈ [-L, L])
const DT_BASE = 0.015;    // base integration step (seconds of real time)
const DISPERSION = 0.5;   // kinetic coefficient: i dψ/dt = -(D/2) ψ''

// ---- Precomputed wavenumbers ----------------------------------------------
let W = { k: null, k2: null };

function rebuildWavenumbers(n) {
  const k = new Float64Array(n);
  for (let j = 0; j < n; j++) {
    const m = j > n / 2 ? j - n : j; // fftshift-style index
    k[j] = Math.PI * m / L;
  }
  const k2 = new Float64Array(n);
  for (let j = 0; j < n; j++) k2[j] = k[j] * k[j];
  W.k = k;
  W.k2 = k2;
}

// ---- Potential -------------------------------------------------------------
// V is a real array of length n (interleaved complex, imaginary = 0).
let V = null;

function clearPotential(n) {
  V = new Float64Array(n * 2);
}

function setSquareWell(n, v0, width, center) {
  const half = width / 2;
  for (let j = 0; j < n; j++) {
    const x = -L + j * (2 * L / n) - center;
    V[2 * j] = -(v0 > 0 ? v0 : 0) * (Math.abs(x) < half ? 1 : 0);
  }
}

// Build a double-well potential: two square wells centred at ±d.
function setDoubleWell(n, v0, width, d) {
  for (let j = 0; j < n; j++) {
    const x = -L + j * (2 * L / n);
    const inRight = Math.abs(x - d) < width / 2;
    const inLeft = Math.abs(x + d) < width / 2;
    V[2 * j] = -(v0 > 0 ? v0 : 0) * (inRight || inLeft ? 1 : 0);
  }
}

// ---- Initial condition -----------------------------------------------------
// Gaussian wavepacket: A exp(-(x-x0)^2 / (2σ^2)) exp(i k0 x)
function gaussianInitial(n, sigma, k0, x0) {
  // Normalize the discrete grid sum, not an analytic continuum integral.
  // This matches the codebase's norm convention: sum(|psi|^2) = 1.
  const dx = 2 * L / n;
  let envelopeSum = 0;
  for (let j = 0; j < n; j++) {
    const x = -L + j * dx - x0;
    envelopeSum += Math.exp(-(x * x) / (sigma * sigma));
  }
  const amp = 1 / Math.sqrt(envelopeSum);
  for (let j = 0; j < n; j++) {
    const x = -L + j * dx - x0;
    const phase = k0 * x;
    const envelope = amp * Math.exp(-(x * x) / (2 * sigma * sigma));
    psi[2 * j] = envelope * Math.cos(phase);
    psi[2 * j + 1] = envelope * Math.sin(phase);
  }
}

// ---- State -----------------------------------------------------------------
// State is stored as an interleaved complex array: [re0, im0, re1, im1, ...].
let psi = null;
let norm = 1;

function newState(n) {
  rebuildWavenumbers(n);
  clearPotential(n);
  psi = new Float64Array(n * 2);
}

function newGaussianModel(cfg) {
  const n = cfg.n;
  newState(n);
  clearPotential(n);
  setSquareWell(n, cfg.v0, cfg.width, cfg.center);
  gaussianInitial(n, cfg.sigma, cfg.k0, cfg.x0);
  norm = 1;
}

function renormalize() {
  let s = 0;
  for (let j = 0; j < psi.length; j += 2) s += psi[j] * psi[j] + psi[j + 1] * psi[j + 1];
  s = Math.sqrt(s);
  if (s > 1e-12) {
    const inv = 1 / s;
    for (let j = 0; j < psi.length; j += 2) { psi[j] *= inv; psi[j + 1] *= inv; }
  }
  norm = s;
}

function updateNorm() {
  let s = 0;
  for (let j = 0; j < psi.length; j += 2) s += psi[j] * psi[j] + psi[j + 1] * psi[j + 1];
  norm = Math.sqrt(s);
  return norm;
}

function getNorm() {
  return norm;
}

// ---- FFT -------------------------------------------------------------------
function radix2FFT(a, invert) {
  const n = a.length >> 1;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; bit && (j & bit); bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      // Interleaved complex array: swap whole complex pairs (real + imag),
      // not individual real slots.
      const tr = a[2 * i], ti = a[2 * i + 1];
      a[2 * i] = a[2 * j]; a[2 * i + 1] = a[2 * j + 1];
      a[2 * j] = tr; a[2 * j + 1] = ti;
    }
  }
  for (let len = 2; len <= n; len <<= 1) {
    // Forward transform uses -2π/len (twiddle e^{-2πi/len}); the inverse uses
    // the opposite sign +2π/len (e^{+2πi/len}) so the two are mutual inverses.
    const ang = -(invert ? -(2 * Math.PI) / len : (2 * Math.PI) / len);
    const wlenR = Math.cos(ang), wlenI = Math.sin(ang);
    for (let i = 0; i < n; i += len) {
      let wR = 1, wI = 0;
      for (let k = 0; k < len / 2; k++) {
        const u0 = i + k, u1 = i + k + len / 2;
        const ur = a[2 * u0], ui = a[2 * u0 + 1];
        const wr = a[2 * u1], wi = a[2 * u1 + 1];
        // Butterfly: t = w * a(u1). The twiddle (wR,wI) multiplies the
        // second element's components (wr,wi), not the first.
        const tr = wR * wr - wI * wi;
        const ti = wR * wi + wI * wr;
        a[2 * u0] = ur + tr; a[2 * u0 + 1] = ui + ti;
        a[2 * u1] = ur - tr; a[2 * u1 + 1] = ui - ti;
        const nR = wR * wlenR - wI * wlenI;
        const nI = wR * wlenI + wI * wlenR;
        wR = nR; wI = nI;
      }
    }
  }
  if (invert) { const inv = 1 / n; for (let i = 0; i < a.length; i++) a[i] *= inv; }
}

// Complex FFT on an interleaved array. Power-of-two lengths use a fast radix-2
// transform; other lengths use a direct DFT with reciprocal twiddle factors.
function fft(a, invert) {
  const n = a.length >> 1;
  if (n < 1) throw new RangeError('FFT requires at least one sample');
  if ((n & (n - 1)) === 0) {
    radix2FFT(a, invert);
    return;
  }

  const input = a.slice();
  for (let k = 0; k < n; k++) {
    const angle = (invert ? 2 * Math.PI : -2 * Math.PI) * k / n;
    const stepR = Math.cos(angle), stepI = Math.sin(angle);
    let twR = 1, twI = 0;
    let sumR = 0, sumI = 0;
    for (let j = 0; j < n; j++) {
      const xr = input[2 * j], xi = input[2 * j + 1];
      sumR += xr * twR - xi * twI;
      sumI += xr * twI + xi * twR;
      const nextR = twR * stepR - twI * stepI;
      const nextI = twR * stepI + twI * stepR;
      twR = nextR; twI = nextI;
    }
    if (invert) {
      sumR /= n;
      sumI /= n;
    }
    a[2 * k] = sumR;
    a[2 * k + 1] = sumI;
  }
}

// ---- Linear Schrödinger step (unitary) ------------------------------------
function stepLinear(psi, dt, damping) {
  const n = psi.length >> 1;
  // Half potential kick (real space) as a unitary rotation.
  for (let j = 0; j < n; j++) {
    const p = 2 * j;
    const v = 0.5 * dt * V[p];
    const c = Math.cos(v), s = Math.sin(v);
    const r = psi[p], i = psi[p + 1];
    psi[p] = r * c - i * s;
    psi[p + 1] = r * s + i * c;
  }
  // Free propagation in Fourier space (full step, Strang splitting).
  fft(psi, false);
  for (let j = 0; j < n; j++) {
    const k2 = W.k2[j];
    const phase = -0.5 * DISPERSION * dt * k2;
    const c = Math.cos(phase), s = Math.sin(phase);
    const r = psi[2 * j], i = psi[2 * j + 1];
    psi[2 * j] = r * c - i * s;
    psi[2 * j + 1] = r * s + i * c;
  }
  fft(psi, true);
  // Second half potential kick (unitary rotation).
  for (let j = 0; j < n; j++) {
    const p = 2 * j;
    const v = 0.5 * dt * V[p];
    const c = Math.cos(v), s = Math.sin(v);
    const r = psi[p], i = psi[p + 1];
    psi[p] = r * c - i * s;
    psi[p + 1] = r * s + i * c;
  }
  // Optional dissipation.
  if (damping > 0) {
    const d = Math.exp(-damping * dt);
    for (let j = 0; j < psi.length; j += 2) { psi[j] *= d; psi[j + 1] *= d; }
  }
  updateNorm();
}

// Complex exponential helper returning {real, imag}.
function cexp(x) {
  const c = Math.cos(x), s = Math.sin(x);
  return { real: c, imag: s };
}

// Attach the API to the global scope for app.js (guarded for Node testing).
if (typeof window !== 'undefined') {
  window.__quantumPhysics = {
    step, newGaussianModel, newState, renormalize, updateNorm, getNorm, getPsi, getPotential, psi, W,
    setDoubleWell, setSquareWell, gaussianInitial, clearPotential,
    L, DT_BASE, DISPERSION, cexp, fft,
  };
}

// ---- Nonlinear Gross–Pitaevskii step --------------------------------------
// Symmetric split-step solve for the nonlinear Gross–Pitaevskii term.
function stepNonlinear(psi, dt, g, damping) {
  const n = psi.length >> 1;
  const halfDt = 0.5 * dt;
  // First real-space kick includes the external potential and nonlinear term.
  for (let j = 0; j < n; j++) {
    const p = 2 * j;
    const m2 = psi[p] * psi[p] + psi[p + 1] * psi[p + 1];
    const phase = -halfDt * (V[p] + g * m2);
    const c = Math.cos(phase), s = Math.sin(phase);
    const r = psi[p], i = psi[p + 1];
    psi[p] = r * c - i * s;
    psi[p + 1] = r * s + i * c;
  }

  // Kinetic half/free propagation in Fourier space.
  fft(psi, false);
  for (let j = 0; j < n; j++) {
    const phase = -0.5 * DISPERSION * dt * W.k2[j];
    const c = Math.cos(phase), s = Math.sin(phase);
    const r = psi[2 * j], i = psi[2 * j + 1];
    psi[2 * j] = r * c - i * s;
    psi[2 * j + 1] = r * s + i * c;
  }
  fft(psi, true);

  // Second real-space kick uses the post-kinetic density.
  for (let j = 0; j < n; j++) {
    const p = 2 * j;
    const m2 = psi[p] * psi[p] + psi[p + 1] * psi[p + 1];
    const phase = -halfDt * (V[p] + g * m2);
    const c = Math.cos(phase), s = Math.sin(phase);
    const r = psi[p], i = psi[p + 1];
    psi[p] = r * c - i * s;
    psi[p + 1] = r * s + i * c;
  }

  if (damping > 0) {
    const d = Math.exp(-damping * dt);
    for (let j = 0; j < psi.length; j += 2) { psi[j] *= d; psi[j + 1] *= d; }
  }
  updateNorm();
}

// Public stepping dispatch.
function step(psi, dt, g, damping, linear) {
  if (linear) stepLinear(psi, dt, damping);
  else stepNonlinear(psi, dt, g, damping);
}

// Return the current wavefunction array (for app.js to rebind its reference).
function getPsi() {
  return psi;
}

function getPotential() {
  return V;
}

// Attach the API to the global scope for app.js (guarded for Node testing).
if (typeof window !== 'undefined') {
  window.__quantumPhysics = {
    step, newGaussianModel, newState, renormalize, updateNorm, getNorm, getPsi, getPotential, psi, W,
    setDoubleWell, setSquareWell, gaussianInitial, clearPotential,
    L, DT_BASE, DISPERSION, cexp, fft,
  };
}

// Expose for unit testing / validation.
if (typeof module !== 'undefined' && module.exports) {
  module.exports = {
    step, newGaussianModel, newState, renormalize, updateNorm, getNorm, getPsi, getPotential, psi, W,
    setDoubleWell, setSquareWell, gaussianInitial, clearPotential,
    L, DT_BASE, DISPERSION, cexp, fft,
  };
}
