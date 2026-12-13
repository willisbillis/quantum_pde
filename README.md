# Quantum PDE Simulator

An interactive browser-based simulator for quantum partial differential equations, built with vanilla JavaScript and HTML Canvas.

## Models

- **Free-particle Schrödinger equation**
- **Finite square-well Schrödinger equation**
- **Double-well Gross–Pitaevskii equation**

The linear Schrödinger solver uses a Strang split-step Fourier method. The Gross–Pitaevskii model uses a symmetric split-step with real-space nonlinear kicks and Fourier-space kinetic propagation.

## Running locally

No dependencies or build step are required.

```bash
python3 -m http.server 4173
```

Open `http://localhost:4173` in a browser.

## Controls

- Select the governing model and adjust initial conditions or potential parameters.
- Use **Play** to run the animation or **Step** to advance one time step.
- Use **Reset** to rebuild the current model.
- Switch among probability density, real-part, and phase displays.
- Drag across the canvas to add a localized perturbation.
- Scroll over the canvas to adjust time speed.

## Validation

Run the physics and FFT validation suite:

```bash
node test_physics.js
```
