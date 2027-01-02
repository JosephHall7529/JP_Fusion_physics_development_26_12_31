# Mechanism controls and coupled experiments

Every experiment should expose applicable physical mechanisms, with synchronized toroidal and unwrapped views of the same trajectory or field.

## Three distinct experiment modes

- Full dynamics: integrate the governing equations with selected physical field components and boundary conditions. Derived drifts emerge; do not add them as independent velocities.
- Reduced dynamics: selectively enable terms in a documented guiding-centre or other reduced equation. Such ablations are diagnostic models, not necessarily realizable physical systems.
- Independent superposition: sum separately computed perturbations only where meaningful, using identical initial conditions and a common reference solution. Label this as an approximation.

For two mechanisms A and B, use a common baseline X0 and matched simulations XA, XB, XAB. The interaction residual is XAB-XA-XB+X0 for an observable X in a consistent coordinate system. For trajectories compare at matched times, with continuous angular coordinates or Cartesian positions. Residuals are observable-dependent, not a universal measure of nonlinear coupling.

## Initial particle controls

Full orbit: electric field, magnetic field geometry (uniform or toroidal), later time-dependent perturbations. Gyromotion, grad-B drift and curvature drift are derived consequences of the Lorentz force and cannot be independently disabled while retaining the same full equations.

Reduced guiding centre: parallel streaming, E×B drift, grad-B drift, curvature drift, mirror acceleration; later collisions. Record approximation ordering and flag inconsistent ablations. Do not independently disable mirror acceleration while claiming conservation of total guiding-centre energy in a varying field.

Display full trajectory, guiding centre, selected drift diagnostics, baseline and interaction residual independently. Distinguish display toggles from physics toggles. Use common initial conditions, time interval, solver tolerances and units. Report energy error where conservation is expected.

Status: implemented for restricted toroidal guiding-centre motion in the orbit mechanism laboratory. The full Lorentz mode compares actual physical fields with a matched reference. An independent sum of selected single-term displacement coordinates (all other terms off) gives the additive prediction; the visual individual drift overlays retain reference streaming. The matched-time leave-one-out table and optional trajectory overlay answer a different question: what changes when a selected term is removed? See [guiding-centre methodology](guiding_centre_methodology.md) and [full-orbit methodology](full_orbit_methodology.md).
