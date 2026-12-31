# Physical slider conventions

Every physical slider should display its current value, units, meaningful reference values, and relevant derived quantities. Use logarithmic controls for multi-decade ranges, signed linear controls for signed quantities, and angle conventions explicitly. References outside the valid simulation range are contextual only; do not imply that they are selectable or validated.

Initial approximate reference values (verify against published device documentation before treating as experimental data):
- B: Earth surface 25–65 microtesla; MRI 1.5 and 3 T; AUG representative 2.5 T; ITER design 5.3 T; SPARC design 12.2 T.
- Major radius/minor radius (m): MAST-U 0.85/0.65; AUG 1.65/0.5; JET 2.96/0.96; ITER 6.2/2.0. Circular approximations, not equilibria.
- Deuteron speed: 1 keV about 310 km/s, 10 keV about 980 km/s.
- Electric field: 1 kV/m at 1 T gives 1 km/s perpendicular E cross B drift.
- Angles: state reference direction; view azimuth 0, 90, 180 degrees correspond to reference, quarter-turn and opposite views.
- Normalisation: for full orbit browser model q/m=1, B*=1, R*=3. For chosen deuteron reference B0 and R0, Lref=R0/3, tref=m/(q B0), vref=Lref/tref, Eref=vref B0. Changing these scales alone reinterprets the same dimensionless solution. Warn if v/c exceeds 0.1; physical parameter controls should eventually integrate in SI or consistently renormalise initial conditions and timestep.

Future controls: temperature/energy, density, safety factor, beta, collisionality, gradients, mode numbers, wavelengths, timestep relative to gyroperiod, duration relative to transit/bounce periods. Display validity limits and distinguish physical reference values from numerical controls.

Status: initial full-orbit context panel implemented; per-slider reference ticks, clickable presets and migration of other experiments pending. References above are approximate and not independently source-verified.
