module ToroidalGeometry
export toroidal_position, unwrapped_position, unwrap_angles

"""Map minor radius r, poloidal angle θ and toroidal angle φ to Cartesian coordinates."""
function toroidal_position(R0,r,θ,φ)
    R=R0+r*cos(θ)
    return (R*cos(φ),R*sin(φ),r*sin(θ))
end

"""Straightened coordinates (reference toroidal arc length, radial offset, vertical offset).
This is a coordinate representation, not an isometry."""
unwrapped_position(R0,r,θ,φ)=(R0*φ,r*cos(θ),r*sin(θ))

"""Recover continuous angles from samples separated by less than π."""
function unwrap_angles(φ)
    isempty(φ) && return Float64[]
    out=Float64[φ[1]]
    for i in 2:length(φ)
        push!(out,out[end]+mod(φ[i]-φ[i-1]+π,2π)-π)
    end
    return out
end
end
