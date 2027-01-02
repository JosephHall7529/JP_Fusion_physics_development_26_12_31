module ReducedInstabilities

export hm_frequency, hw_matrix, hw_modes, rutherford_rate, island_history

using LinearAlgebra

"""Normalized Hasegawa–Mima frequency; exp(i(k⋅x-ωt))."""
hm_frequency(kx, ky, κ) = κ*ky/(1+kx^2+ky^2)

"""Linear HW evolution of [potential, density], with exp(λt+i k⋅x).
α is the parallel electron coupling; D and ν are normalized diffusivities.
"""
function hw_matrix(kx, ky, κ, α; D=0.0, ν=0.0)
    k2 = kx^2+ky^2
    k2 > 0 || throw(ArgumentError("nonzero wavevector required"))
    min(α,D,ν) >= 0 || throw(ArgumentError("nonnegative coupling and diffusion required"))
    ComplexF64[-α/k2-ν*k2 α/k2; α-im*κ*ky -α-D*k2]
end
hw_modes(args...; kwargs...) = eigvals(hw_matrix(args...; kwargs...))

"""Illustrative normalized modified Rutherford equation.
Classical drive Δ, bootstrap drive B, small-island cutoff wc.
Not a calibrated NTM model; time and width are dimensionless.
"""
function rutherford_rate(w; Δ=-1.0, B=1.0, wc=0.2)
    w >= 0 && wc > 0 || throw(ArgumentError("invalid width"))
    Δ+B*w/(w^2+wc^2)
end

"""RK4 integration until the island disappears (absorbing zero boundary)."""
function island_history(w0; dt=0.001, steps=5000, kwargs...)
    w0 >= 0 && dt > 0 && steps >= 0 || throw(ArgumentError("invalid integration parameters"))
    w = zeros(steps+1)
    w[1] = w0
    f(x) = rutherford_rate(max(0,x); kwargs...)
    for i in 1:steps
        x = w[i]
        x == 0 && break
        a = f(x)
        b = f(x+dt*a/2)
        c = f(x+dt*b/2)
        d = f(x+dt*c)
        w[i+1] = max(0,x+dt*(a+2b+2c+d)/6)
    end
    (t=collect(0:steps).*dt, w=w)
end

end
