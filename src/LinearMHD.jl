module LinearMHD
using LinearAlgebra

export MHDModel, MHDMode, matrix, speeds, eigenmode, initial_state, wavenumber,
       exact_state, solve_modes, energy, field_values, write_mhd_csv

"""
Local uniform, compressible, isentropic ideal MHD. x=s/Lref, τ=t*vref/Lref.
cs=c_sound/vref, va=v_Alfven/vref; theta in degrees is the angle k makes
with B0 in the local x-y plane. Period L is dimensionless.
Energy-scaled state U=(p,u_x,u_y,u_z,g_y,g_z):
p=cs*δρ/ρ0, u=δv/vref, g=va*δB/B0; g_x=0 by ∇·δB=0.
"""
struct MHDModel
    cs::Float64
    va::Float64
    theta::Float64
    L::Float64
    function MHDModel(; cs::Real=.7,va::Real=1.5,theta::Real=45.,L::Real=2π)
        all(isfinite,(cs,va,theta,L)) && cs>0 && va>0 && L>0 && 0<=theta<=90 ||
            throw(ArgumentError("positive finite speeds/period; angle 0–90 degrees"))
        new(cs,va,theta,L)
    end
end
sincosd_exact(model)=model.theta==90 ? (1.,0.) : model.theta==0 ? (0.,1.) : sincosd(model.theta)

"""Symmetric flux matrix: ∂τ U = - A ∂x U."""
function matrix(model::MHDModel)
    sn,co=sincosd_exact(model); c=model.cs; a=model.va
    [0. c 0. 0. 0. 0.;
     c 0. 0. 0. a*sn 0.;
     0. 0. 0. 0. -a*co 0.;
     0. 0. 0. 0. 0. -a*co;
     0. a*sn -a*co 0. 0. 0.;
     0. 0. 0. -a*co 0. 0.]
end

"""Positive phase speeds, stable slow root even near perpendicular."""
function speeds(model::MHDModel)
    sn,co=sincosd_exact(model); c=model.cs; a=model.va
    # In-plane velocity matrix: C*C', C=[c a*sinθ; 0 -a*cosθ].
    d=hypot(c^2-a^2*cosd(2*model.theta),2*a^2*sn*co)
    f=sqrt((c^2+a^2+d)/2)
    (fast=f,slow=c*a*co/f,alfven=a*co)
end

function wavenumber(model::MHDModel,m::Integer)
    m>0 || throw(ArgumentError("positive harmonic required"))
    2π*m/model.L
end

"""
Energy-normalized eigenvector, including continuous choices of the zero-speed
and parallel degeneracies. Direction is +1 or -1, with field sign held fixed.
Fast/slow fields are orthogonal partners of the in-plane velocity eigenvectors.
"""
function eigenmode(model::MHDModel,branch::Symbol,direction::Integer=1)
    direction in (-1,1) || throw(ArgumentError("direction must be ±1"))
    branch in (:fast,:slow,:alfven) || throw(ArgumentError("unknown branch"))
    sn,co=sincosd_exact(model); c=model.cs; a=model.va; sp=speeds(model)
    if branch===:alfven
        return (lambda=direction*sp.alfven,
                vector=[0.,0.,0.,direction/sqrt(2),0.,-1/sqrt(2)])
    end
    # At exact parallel and equal speeds the in-plane basis is not unique;
    # choose fast longitudinal and slow transverse. Snap endpoint trigonometry.
    d1=c^2+a^2*(sn^2-co^2); d2=-2*a^2*sn*co
    phi=(iszero(d1)&&iszero(d2)) ? 0. : atan(d2,d1)/2
    vx=cos(phi); vy=sin(phi)
    if model.theta==0
        vx,vy=c>=a ? (1.,0.) : (0.,-1.)
    end
    pf=c*vx/sp.fast; gf=a*(sn*vx-co*vy)/sp.fast
    if branch===:fast
        p,g,x,y=pf,gf,vx,vy
    else
        # det(C)≤0: right singular basis is reflected relative to velocity basis.
        # This avoids dividing by the tiny slow speed near the perpendicular limit.
        p,g,x,y=gf,-pf,-vy,vx
    end
    (lambda=direction*getproperty(sp,branch),
     vector=[p,direction*x,direction*y,0.,g,0.]/sqrt(2))
end

"""Superpose chosen branch amplitudes (energy-coordinate peak norm).
For standing waves add + and - eigenvectors with equal energy weights.
At a zero-frequency degeneracy the corresponding perturbation is stationary."""
function initial_state(model::MHDModel; fast::Real=.04,slow::Real=0.,
                       alfven::Real=0.,launch::Symbol=:right)
    launch in (:right,:left,:standing) || throw(ArgumentError("invalid launch"))
    all(x->isfinite(x)&&x>=0,(fast,slow,alfven)) || throw(ArgumentError("nonnegative finite amplitudes"))
    u=zeros(ComplexF64,6)
    for (branch,amplitude) in zip((:fast,:slow,:alfven),(fast,slow,alfven))
        e=eigenmode(model,branch,1).vector
        if launch===:left
            e=eigenmode(model,branch,-1).vector
        elseif launch===:standing
            e=(e+eigenmode(model,branch,-1).vector)/sqrt(2)
        end
        u .+= amplitude.*e
    end
    u
end

"""One positive harmonic and its complex peak-amplitude state (not half-FFT coefficients)."""
struct MHDMode
    harmonic::Int
    u0::Vector{ComplexF64}
    function MHDMode(m::Integer,u0::AbstractVector)
        m>0 && length(u0)==6 && all(isfinite,u0) || throw(ArgumentError("positive harmonic and six finite components required"))
        new(m,ComplexF64.(u0))
    end
end

function validate_modes(modes)
    !isempty(modes) && length(unique([m.harmonic for m in modes]))==length(modes) ||
        throw(ArgumentError("nonempty distinct harmonics required"))
end

"""Independent matrix-eigenbasis exact propagator (symmetric A)."""
function exact_state(model::MHDModel,modes::AbstractVector{MHDMode},t::Real)
    isfinite(t) || throw(ArgumentError("finite time required"))
    validate_modes(modes)
    E=eigen(Symmetric(matrix(model)))
    Y=Matrix{ComplexF64}(undef,6,length(modes))
    for (j,m) in enumerate(modes)
        Y[:,j]=E.vectors*(cis.(-wavenumber(model,m.harmonic)*t.*E.values).*(E.vectors'*m.u0))
    end
    Y
end

"""Numerical Fourier-Galerkin RK4; arbitrary six-component states, not branch-specific evolution."""
function solve_modes(model::MHDModel,modes::AbstractVector{MHDMode};tmax::Real,nsteps::Integer)
    validate_modes(modes)
    isfinite(tmax) && tmax>0 && nsteps>0 || throw(ArgumentError("positive duration and steps required"))
    A=matrix(model); h=tmax/nsteps; maxomega=maximum(wavenumber(model,m.harmonic) for m in modes)*speeds(model).fast
    maxomega*h<2*sqrt(2) || throw(ArgumentError("outside RK4 imaginary-axis stability interval"))
    t=collect(range(0.,Float64(tmax);length=nsteps+1))
    Y=Array{ComplexF64}(undef,6,length(modes),nsteps+1)
    for (j,m) in enumerate(modes)
        op=(-im*wavenumber(model,m.harmonic))*A
        Y[:,j,1]=m.u0
        for n in 1:nsteps
            u=Y[:,j,n]; k1=op*u; k2=op*(u+h*k1/2); k3=op*(u+h*k2/2); k4=op*(u+h*k3)
            Y[:,j,n+1]=u+h*(k1+2k2+2k3+k4)/6
        end
    end
    (model=model,modes=collect(modes),t=t,y=Y,dt=h,omega_dt=h*maxomega)
end

"""Dimensionless mean quadratic perturbation energy E=Σ |U_m|²/4."""
energy(Y::AbstractMatrix)=sum(abs2,Y)/4

function field_values(model::MHDModel,modes::AbstractVector{MHDMode},Y::AbstractMatrix,x::Real)
    size(Y)==(6,length(modes)) || throw(DimensionMismatch("state dimensions"))
    u=zeros(6)
    for (j,m) in enumerate(modes)
        u .+= real.(Y[:,j]*cis(wavenumber(model,m.harmonic)*x))
    end
    (density=u[1]/model.cs,velocity=u[2:4],magnetic=[0.,u[5]/model.va,u[6]/model.va])
end

function write_mhd_csv(path::AbstractString,sol;stride::Integer=1)
    stride>0 || throw(ArgumentError("positive stride required"))
    mkpath(dirname(path)); indices=unique([collect(1:stride:length(sol.t));length(sol.t)])
    open(path,"w") do io
        println(io,"cs,va,theta,L,t,harmonic,p_re,p_im,ux_re,ux_im,uy_re,uy_im,uz_re,uz_im,gy_re,gy_im,gz_re,gz_im")
        for i in indices, (j,m) in enumerate(sol.modes)
            v=sol.y[:,j,i]; parts=Iterators.flatten((real(z),imag(z)) for z in v)
            println(io,join((sol.model.cs,sol.model.va,sol.model.theta,sol.model.L,sol.t[i],m.harmonic,parts...),','))
        end
    end
    path
end
end
