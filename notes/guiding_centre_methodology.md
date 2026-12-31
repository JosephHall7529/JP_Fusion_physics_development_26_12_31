# Guiding-centre motion in a vacuum toroidal field

The model uses B=B0 R0/R e_phi, constant vertical E, constant parallel velocity and magnetic moment. It retains leading-order parallel streaming, E×B, grad-B and curvature drifts. It neglects higher-order guiding-centre terms, polarization drift, collisions and mirror acceleration (parallel gradient of B vanishes here). The constant parallel velocity approximation neglects higher-order coupling; it is not a general energy-conserving guiding-centre model.

For positive B0, radial E×B velocity is -Ez/B; vertical grad-B velocity is mu/(q R); vertical curvature velocity is m v_parallel²/(q B R). All terms are evaluated at the evolving position. Electric drift changes R and therefore grad-B drift, whereas curvature drift is constant in this particular field for fixed parallel velocity. This is a genuine position-dependent interaction, not an invented cross term.

The integrator is classical RK4: k1=f(r), k2=f(r+h k1/2), k3=f(r+h k2/2), k4=f(r+h k3), r_next=r+h(k1+2k2+2k3+k4)/6. Global error O(h^4) for smooth trajectories. Four velocity evaluations per step; O(N) work and storage. Unlike full orbit, no cyclotron phase must be resolved. Choose h to resolve transit and drift times; halve h for convergence. Wall detection is sampled.

Analytical benchmark: R(t)=R_initial exp(-Ez t/(B0 R0)) when electric drift is enabled. With Ez=0, vertical drift is constant and phi(t)=phi0+v_parallel t/R. Switches are diagnostic ablations. Compare interaction residuals at matched times, before wall loss. Validity requires rho/R << 1, slow field variation and small drift relative to characteristic particle speed. No runtime verification yet.
