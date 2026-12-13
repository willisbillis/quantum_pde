'use strict';

/*
 * Quantum PDE Simulator — UI / rendering / animation.
 * Handles the canvas rendering of |ψ|², Re ψ, and phase, plus
 * interactive controls and the main animation loop.
 */

(function () {
  const physics = window.__quantumPhysics;

  const canvas = document.getElementById('simCanvas');
  const ctx = canvas.getContext('2d');

  const cell = 4; // canvas pixels per simulation cell
  const buffer = 2048; // scratch buffer for FFT scratch
  let n = 160; // number of grid cells
  let psi = null; // live wavefunction array, rebound in setupModel()

  // Model config.
  const cfg = {
    n: 160,
    v0: 3,
    width: 2.4,
    center: 0,
    sigma: 1.2,
    k0: 1.5,
    x0: 0,
    g: -0.05,
  };

  // App state.
  const state = {
    running: false,
    time: 0,
    view: 'density',
    speed: 1.5,
    damping: 0,
    g: -0.05,
    linear: true,
    fps: 0,
    last: 0,
    lastFps: 0,
    fpsFrames: 0,
    rafId: null,
  };

  // ---- Canvas sizing -------------------------------------------------------
  function fitCanvas() {
    const w = canvas.clientWidth;
    canvas.width = Math.max(400, w);
    canvas.height = Math.round(canvas.width * 0.6);
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.scale(canvas.width / 1000, canvas.height / 600);
  }

  // ---- Data access ---------------------------------------------------------
  function getSlice() {
    const re = new Float64Array(n);
    for (let j = 0; j < n; j++) re[j] = psi[2 * j];
    return re;
  }
  function getMagnitude() {
    const mag = new Float64Array(n);
    for (let j = 0; j < n; j++) {
      const a = psi[2 * j], b = psi[2 * j + 1];
      mag[j] = Math.sqrt(a * a + b * b);
    }
    return mag;
  }
  function getDensity() {
    const density = new Float64Array(n);
    for (let j = 0; j < n; j++) {
      const a = psi[2 * j], b = psi[2 * j + 1];
      density[j] = a * a + b * b;
    }
    return density;
  }

  // ---- Rendering -----------------------------------------------------------
  function render() {
    fitCanvas();
    ctx.fillStyle = '#0f1624';
    ctx.fillRect(0, 0, 1000, 600);

    let data;
    if (state.view === 'density') {
      data = getDensity();
      let max = 0;
      for (let j = 0; j < n; j++) if (data[j] > max) max = data[j];
      max = Math.max(max, 1e-6);
      const ratio = 600 / max;
      for (let j = 0; j < n; j++) {
        const h = Math.min(580, data[j] * ratio);
        const x = j * (1000 / n);
        ctx.fillStyle = densityColor(h / 600);
        ctx.fillRect(x, 600 - h, 1000 / n + 0.5, h);
      }
    } else if (state.view === 'real') {
      const re = getSlice();
      let max = 0;
      for (let j = 0; j < n; j++) if (Math.abs(re[j]) > max) max = Math.abs(re[j]);
      max = Math.max(max, 1e-6);
      const ratio = 600 / max;
      for (let j = 0; j < n; j++) {
        const h = Math.abs(re[j]) * ratio;
        const x = j * (1000 / n);
        const y = re[j] >= 0 ? 300 - h : 300;
        ctx.fillStyle = re[j] >= 0 ? '#22d3ee' : '#7c5cff';
        ctx.fillRect(x, y, 1000 / n + 0.5, h);
      }
    } else {
      // Phase: hue encodes phase, brightness encodes |ψ|.
      const mag = getMagnitude();
      let max = 0;
      for (let j = 0; j < n; j++) if (mag[j] > max) max = mag[j];
      max = Math.max(max, 1e-6);
      const ratio = 600 / max;
      for (let j = 0; j < n; j++) {
        const x = j * (1000 / n);
        const h = mag[j] * ratio;
        const phase = Math.atan2(psi[2 * j + 1], psi[2 * j]);
        const hue = (phase + Math.PI) / (2 * Math.PI) * 300; // 0..300
        ctx.fillStyle = `hsl(${hue}, 80%, ${10 + 40 * (h / 600)}%)`;
        ctx.fillRect(x, 0, 1000 / n + 0.5, h);
      }
    }
    drawOverlay();
  }

  function drawOverlay() {
    // Center tick marks and axis.
    ctx.strokeStyle = 'rgba(139,151,173,0.15)';
    ctx.lineWidth = 1;
    ctx.beginPath();
    ctx.moveTo(0, 600);
    ctx.lineTo(1000, 600);
    ctx.stroke();
  }

  // Smooth interpolation of the density color palette (blue → yellow → red).
  function densityColor(t) {
    t = Math.max(0, Math.min(1, t));
    let r, g, b;
    if (t < 0.5) {
      const s = t / 0.5;
      r = Math.round(40 + s * (255 - 40));
      g = Math.round(80 + s * (179 - 80));
      b = Math.round(255 - s * (255 - 40));
    } else {
      const s = (t - 0.5) / 0.5;
      r = Math.round(255);
      g = Math.round(179 + s * (221 - 179));
      b = Math.round(40 + s * (211 - 40));
    }
    return `rgb(${r},${g},${b})`;
  }

  // ---- Physics setup -------------------------------------------------------
  function setupModel() {
    cfg.n = n;
    const model = document.getElementById('modelSelect').value;
    if (model === 'bwell') {
      state.linear = false;
      cfg.g = state.g;
      physics.newGaussianModel(cfg);
      physics.setDoubleWell(n, cfg.v0, cfg.width, cfg.center);
      psi = physics.getPsi();
    } else {
      state.linear = true;
      physics.newGaussianModel(cfg);
      if (model === 'free') {
        physics.clearPotential(n);
      } else {
        physics.setSquareWell(n, cfg.v0, cfg.width, cfg.center);
      }
      psi = physics.getPsi();
    }
    state.time = 0;
    state.last = performance.now();
    render();
  }

  // ---- Animation loop ------------------------------------------------------
  function loop(now) {
    if (!state.running) return;
    if (!state.last) state.last = now;
    const elapsed = Math.min(Math.max((now - state.last) / 1000, 0), 0.05);
    state.last = now;
    const scaledElapsed = elapsed * state.speed;
    const substeps = Math.max(1, Math.ceil(scaledElapsed / physics.DT_BASE));
    const dt = scaledElapsed / substeps;
    if (dt > 0) {
      for (let i = 0; i < substeps; i++) {
        physics.step(psi, dt, state.g, state.damping, state.linear);
      }
      state.time += scaledElapsed;
    }

    state.fpsFrames++;
    if (!state.lastFps) state.lastFps = now;
    if (now - state.lastFps >= 500) {
      state.fps = Math.round(1000 * state.fpsFrames / (now - state.lastFps));
      state.fpsFrames = 0;
      state.lastFps = now;
    }
    render();
    updateStats();
    state.rafId = requestAnimationFrame(loop);
  }

  function togglePlay() {
    state.running = !state.running;
    const btn = document.getElementById('playBtn');
    const pill = document.getElementById('statusPill');
    if (state.running) {
      btn.textContent = '⏸ Pause';
      pill.classList.add('running');
      document.getElementById('statusLabel').textContent = 'Running';
      state.last = performance.now();
      state.lastFps = state.last;
      state.fpsFrames = 0;
      state.rafId = requestAnimationFrame(loop);
    } else {
      btn.textContent = '▶ Play';
      pill.classList.remove('running');
      document.getElementById('statusLabel').textContent = 'Paused';
      if (state.rafId) cancelAnimationFrame(state.rafId);
    }
  }

  // ---- Canvas interaction --------------------------------------------------
  let pointerLocked = false;
  canvas.addEventListener('mousedown', () => { pointerLocked = true; });
  window.addEventListener('mouseup', () => { pointerLocked = false; });
  canvas.addEventListener('mousemove', (e) => {
    if (!pointerLocked) return;
    const rect = canvas.getBoundingClientRect();
    const x = e.clientX - rect.left;
    const j = Math.floor((x / rect.width) * n);
    if (j >= 0 && j < n) {
      const amp = 0.4;
      for (let i = -3; i <= 3; i++) {
        const idx = 2 * (j + i);
        psi[idx] += amp;
        psi[idx + 1] += amp;
      }
    }
  });
  canvas.addEventListener('wheel', (e) => {
    e.preventDefault();
    const dir = e.deltaY > 0 ? -1 : 1;
    state.speed = Math.max(0.1, Math.min(5, state.speed + dir * 0.3));
    updateSpeedDisplay();
  }, { passive: false });

  // ---- UI wiring -----------------------------------------------------------
  function bindSlider(id, valId, fn) {
    const el = document.getElementById(id);
    const valEl = document.getElementById(valId);
    const update = () => { const v = parseFloat(el.value); fn(v, el, valEl); };
    el.addEventListener('input', update);
    update();
  }

  function wireControls() {
    bindSlider('initialWidth', 'initialWidthVal', (v) => { cfg.sigma = v; setVal('initialWidthVal', v, 2); });
    bindSlider('initialK', 'initialKVal', (v) => { cfg.k0 = v; setVal('initialKVal', v, 2); });
    bindSlider('kHeight', 'kHeightVal', (v) => {
      cfg.x0 = v;
      document.getElementById('kHeightRow').style.opacity = Math.abs(v) < 0.05 ? '0.4' : '1';
    });
    bindSlider('interaction', 'interactionVal', (v) => {
      state.g = v; cfg.g = v;
      setVal('interactionVal', v, 3);
      document.getElementById('interactionRow').style.opacity = Math.abs(v) < 0.005 ? '0.4' : '1';
    });
    bindSlider('potential', 'potentialVal', (v) => {
      cfg.v0 = v;
      setVal('potentialVal', v, 1);
      const model = document.getElementById('modelSelect').value;
      if (model === 'bwell') physics.setDoubleWell(n, cfg.v0, cfg.width, cfg.center);
      else if (model === 'well') physics.setSquareWell(n, cfg.v0, cfg.width, cfg.center);
      else physics.clearPotential(n);
    });
    bindSlider('resolution', 'resolutionVal', (v) => {
      n = v;
      document.getElementById('resolutionVal').textContent = v;
      setupModel();
      setVal('resolutionVal', v, 0);
    });
    bindSlider('speed', 'speedVal', (v) => { state.speed = v; updateSpeedDisplay(); });
    bindSlider('damping', 'dampingVal', (v) => { state.damping = v; setVal('dampingVal', v, 3); });

    document.getElementById('modelSelect').addEventListener('change', setupModel);

    document.getElementById('playBtn').addEventListener('click', togglePlay);
    document.getElementById('stepBtn').addEventListener('click', () => {
      physics.step(psi, physics.DT_BASE, state.g, state.damping, state.linear);
      state.time += physics.DT_BASE;
      render();
      updateStats();
    });
    document.getElementById('resetBtn').addEventListener('click', () => {
      setupModel();
    });

    // Display view toggle.
    document.querySelectorAll('.seg-btn').forEach((btn) => {
      btn.addEventListener('click', () => {
        document.querySelectorAll('.seg-btn').forEach((b) => b.classList.remove('active'));
        btn.classList.add('active');
        state.view = btn.dataset.view;
        render();
      });
    });
  }

  function setVal(id, v, decimals) {
    const el = document.getElementById(id);
    el.textContent = v.toFixed(decimals);
  }

  function updateSpeedDisplay() {
    const el = document.getElementById('speedVal');
    el.textContent = state.speed.toFixed(1) + '×';
  }

  function updateStats() {
    document.getElementById('simTime').textContent = state.time.toFixed(3);
    document.getElementById('normVal').textContent = physics.getNorm().toFixed(3);
    document.getElementById('fpsVal').textContent = state.fps;
  }

  // ---- Boot ----------------------------------------------------------------
  fitCanvas();
  wireControls();
  setupModel();
  render();
  requestAnimationFrame(loop);
  requestAnimationFrame((t) => {
    state.last = t;
    updateStats(0);
  });
})();
