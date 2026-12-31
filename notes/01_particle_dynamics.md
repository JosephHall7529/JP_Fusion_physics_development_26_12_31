# Uniform-field gyromotion

For B=Bz e_z and E=0, dv_x/dt=Ω v_y and dv_y/dt=-Ω v_x, with Ω=qBz/m. The perpendicular velocity rotates while the parallel velocity remains constant. The magnetic force does no work, so kinetic energy is invariant.

The Boris update uses a Cayley rotation, preserving speed for E=0. Its numerical rotation angle is 2 atan(Ω Δt/2), rather than Ω Δt. Consequently exact energy conservation does not imply exact phase evolution. The trapezoidal position update is second order in this uniform-field problem.

Next: crossed fields and E×B drift, then nonuniform fields and guiding-centre ordering. The present model is nonrelativistic and does not include collisions or self-consistent fields.

Reading: Chen, Introduction to Plasma Physics and Controlled Fusion, chapter on single-particle motions; Boris (1970), Relativistic plasma simulation—optimization of a hybrid code. Exact edition/page references pending.
