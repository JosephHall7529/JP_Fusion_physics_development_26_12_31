module LinearWaves

export WaveModel, WaveMode, wavenumber, frequency, group_speed, initial_modes,
       exact_state, solve_modes, energy, field_values, write_wave_csv

"""
Uniform periodic linear wave model. x=s/Lref, t=t_physical*vref/Lref.
c is the pressure-wave or Alfvén speed divided by vref; omega_p is the
electron plasma frequency multiplied by Lref/vref. L is the dimensionless
period (2π for a ring with R0=Lref). For Alfvén waves q=-δB_perp/B0;
for compressional waves q=δn/n0. u=δv/vref.
"""
struct WaveModel
    kind::Symbol
    c::Float64
    omega_p::Float64
    L::Float64
    function WaveModel(kind::Symbol; c::Real=1., omega_p::Real=0., L::Real=2π)
        kind in (:acoustic,:langmuir,:alfven) || throw(ArgumentError("unknown wave model"))
        all(isfinite,(c,omega_p,L)) && L>0 && c>=0 && omega_p>=0 ||
            throw(ArgumentError("require finite nonnegative speed/frequency and positive period"))
        if kind === :langmuir
            omega_p>0 || throw(ArgumentError("Langmuir requires omega_p>0"))
        else
            c>0 && iszero(omega_p) || throw(ArgumentError("acoustic/Alfvén requires c>0, omega_p=0"))
        end
        new(kind,c,omega_p,L)
    end
end

"""Positive harmonic, complex peak coefficients: real(q*exp(ikx)), not FFT half-amplitudes."""
struct WaveMode
    harmonic::Int
    q0::ComplexF64
    u0::ComplexF64
    function WaveMode(m::Integer,q0::Number,u0::Number)
        m>0 && isfinite(q0) && isfinite(u0) || throw(ArgumentError("positive harmonic and finite amplitudes required"))
        new(m,q0,u0)
    end
end

function wavenumber(model::WaveModel,m::Integer)
    m>0 || throw(ArgumentError("zero/negative harmonic excluded; mean perturbation is zero"))
    2π*m/model.L
end
frequency(model::WaveModel,m::Integer) = hypot(model.c*wavenumber(model,m), model.omega_p)
group_speed(model::WaveModel,m::Integer) = model.c^2*wavenumber(model,m)/frequency(model,m)

"""
Prepare a travelling (+x or -x) or standing wave. Packet adds m and m+1,
each with half the specified peak amplitude so initial maximum |q|≤amplitude.
No nonlinear mode transfer is introduced.
"""
function initial_modes(model::WaveModel,m::Integer; amplitude::Real=.04,
                       launch::Symbol=:right, neighbor::Bool=false)
    launch in (:right,:left,:standing) || throw(ArgumentError("invalid launch"))
    isfinite(amplitude) && 0<=amplitude || throw(ArgumentError("nonnegative finite amplitude required"))
    hs = neighbor ? (m,m+1) : (m,)
    a = amplitude/length(hs)
    sign = launch === :right ? 1 : launch === :left ? -1 : 0
    [WaveMode(h,a,sign*frequency(model,h)/wavenumber(model,h)*a) for h in hs]
end

function validate_modes(modes)
    !isempty(modes) || throw(ArgumentError("at least one mode required"))
    length(unique([m.harmonic for m in modes]))==length(modes) || throw(ArgumentError("duplicate harmonics"))
end

"""Exact propagator of qdot=-ik*u, udot=-i*omega²/k*q; positive harmonics only."""
function exact_state(model::WaveModel,modes::AbstractVector{WaveMode},t::Real)
    isfinite(t) || throw(ArgumentError("finite time required"))
    validate_modes(modes)
    y = Matrix{ComplexF64}(undef,2,length(modes))
    for (j,m) in enumerate(modes)
        k=wavenumber(model,m.harmonic); w=frequency(model,m.harmonic)
        co=cos(w*t); si=sin(w*t)
        y[1,j]=co*m.q0-im*k/w*si*m.u0
        y[2,j]=co*m.u0-im*w/k*si*m.q0
    end
    y
end

# Explicit independent numerical step, not the exact propagator.
@inline function step_rk4(q,u,k,w,h)
    a=-im*k; b=-im*w^2/k
    k1q=a*u; k1u=b*q
    k2q=a*(u+h*k1u/2); k2u=b*(q+h*k1q/2)
    k3q=a*(u+h*k2u/2); k3u=b*(q+h*k2q/2)
    k4q=a*(u+h*k3u); k4u=b*(q+h*k3q)
    (q+h*(k1q+2k2q+2k3q+k4q)/6,u+h*(k1u+2k2u+2k3u+k4u)/6)
end

"""
Time-integrate Fourier-Galerkin equations with classical RK4, fixed nsteps.
Spatial derivatives are spectral on the retained harmonics. Reject steps
outside the imaginary-axis RK4 stability interval; accuracy requires
much smaller h*omega_max. Returned states are (component, mode, time).
"""
function solve_modes(model::WaveModel,modes::AbstractVector{WaveMode};
                     tmax::Real,nsteps::Integer)
    validate_modes(modes)
    isfinite(tmax) && tmax>0 && nsteps>0 || throw(ArgumentError("positive finite duration and step count required"))
    ks=[wavenumber(model,m.harmonic) for m in modes]
    ws=[frequency(model,m.harmonic) for m in modes]
    h=tmax/nsteps
    h*maximum(ws)<2*sqrt(2) || throw(ArgumentError("RK4 unstable for requested h*omega_max; increase nsteps"))
    t=collect(range(0.,Float64(tmax);length=nsteps+1))
    y=Array{ComplexF64}(undef,2,length(modes),nsteps+1)
    y[:,:,1]=exact_state(model,modes,0.)
    for j in eachindex(modes), i in 1:nsteps
        q,u=step_rk4(y[1,j,i],y[2,j,i],ks[j],ws[j],h)
        y[1,j,i+1]=q; y[2,j,i+1]=u
    end
    (model=model,modes=collect(modes),t=t,y=y,dt=h,omega_dt=h*maximum(ws))
end

"""Domain-mean conserved quadratic wave energy in normalized units."""
function energy(model::WaveModel,modes::AbstractVector{WaveMode},y::AbstractMatrix)
    size(y)==(2,length(modes)) || throw(DimensionMismatch("state dimensions"))
    sum((abs2(y[2,j])+(frequency(model,m.harmonic)/wavenumber(model,m.harmonic))^2*abs2(y[1,j]))/4
        for (j,m) in enumerate(modes))
end

"""Evaluate perturbations in physical plotted conventions and displacement.
Langmuir F is normalized electron electric acceleration, ∂x F=omega_p² q.
For Alfvén δB/B0=-q and displacement is transverse. Otherwise it is longitudinal.
The displacement is the linear zero-mean parcel displacement, not a full orbit."""
function field_values(model::WaveModel,modes::AbstractVector{WaveMode},y::AbstractMatrix,x::Real)
    size(y)==(2,length(modes)) || throw(DimensionMismatch("state dimensions"))
    q=0.; u=0.; xi=0.; force=0.
    for (j,m) in enumerate(modes)
        k=wavenumber(model,m.harmonic); phase=cis(k*x)
        q+=real(y[1,j]*phase); u+=real(y[2,j]*phase)
        xi+=real(im/k*y[1,j]*phase)
        force+=real(-im*model.omega_p^2/k*y[1,j]*phase)
    end
    (perturbation=model.kind===:alfven ? -q : q, velocity=u, displacement=xi, electric_acceleration=force)
end

"""Write modal states for the offline viewer; one row per (sample, harmonic)."""
function write_wave_csv(path::AbstractString,sol; stride::Integer=1)
    stride>0 || throw(ArgumentError("positive stride required"))
    mkpath(dirname(path))
    indices=unique([collect(1:stride:length(sol.t));length(sol.t)])
    open(path,"w") do io
        println(io,"model,c,omega_p,L,t,harmonic,q_re,q_im,u_re,u_im")
        for i in indices, (j,m) in enumerate(sol.modes)
            q=sol.y[1,j,i]; u=sol.y[2,j,i]
            println(io,join((sol.model.kind,sol.model.c,sol.model.omega_p,sol.model.L,
                sol.t[i],m.harmonic,real(q),imag(q),real(u),imag(u)),','))
        end
    end
    path
end
end
