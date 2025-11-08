"""
    bearing_seal_element.jl

Bearing and seal elements with frequency-dependent stiffness and damping coefficients.
"""

"""
    BearingElement

Bearing element with frequency-dependent stiffness and damping coefficients.

Parameters can be constant or frequency-dependent (interpolated).

# Fields
- `n::Int`: Node where bearing is located
- `kxx, kyy, kxy, kyx`: Stiffness coefficients [N/m]
- `cxx, cyy, cxy, cyx`: Damping coefficients [N⋅s/m]
- `frequency::Union{Vector{Float64},Nothing}`: Frequency array for interpolation [rad/s]

# Example
```julia
# Constant coefficients
bearing = BearingElement(n=0, kxx=1e6, kyy=8e5, cxx=200.0, cyy=150.0)

# Frequency-dependent coefficients
ω = 0.0:10.0:200.0
kxx_array = 1e6 .+ 1e3 .* ω
bearing = BearingElement(n=0, kxx=kxx_array, kyy=8e5, cxx=200.0, cyy=150.0, frequency=ω)
```
"""
struct BearingElement <: Element
    n::Int
    kxx::Vector{Float64}
    kyy::Vector{Float64}
    kxy::Vector{Float64}
    kyx::Vector{Float64}
    cxx::Vector{Float64}
    cyy::Vector{Float64}
    cxy::Vector{Float64}
    cyx::Vector{Float64}
    frequency::Union{Vector{Float64},Nothing}

    # Interpolation functions
    kxx_interp::Any
    kyy_interp::Any
    kxy_interp::Any
    kyx_interp::Any
    cxx_interp::Any
    cyy_interp::Any
    cxy_interp::Any
    cyx_interp::Any

    function BearingElement(; n::Int,
                           kxx::Union{Float64,Vector{Float64}},
                           cxx::Union{Float64,Vector{Float64}},
                           kyy::Union{Float64,Vector{Float64},Nothing}=nothing,
                           kxy::Union{Float64,Vector{Float64}}=0.0,
                           kyx::Union{Float64,Vector{Float64}}=0.0,
                           cyy::Union{Float64,Vector{Float64},Nothing}=nothing,
                           cxy::Union{Float64,Vector{Float64}}=0.0,
                           cyx::Union{Float64,Vector{Float64}}=0.0,
                           frequency::Union{Vector{Float64},Nothing}=nothing)

        # Convert scalars to vectors
        kxx_vec = kxx isa Float64 ? [kxx] : kxx
        cxx_vec = cxx isa Float64 ? [cxx] : cxx
        kyy_vec = isnothing(kyy) ? kxx_vec : (kyy isa Float64 ? [kyy] : kyy)
        cyy_vec = isnothing(cyy) ? cxx_vec : (cyy isa Float64 ? [cyy] : cyy)
        kxy_vec = kxy isa Float64 ? [kxy] : kxy
        kyx_vec = kyx isa Float64 ? [kyx] : kyx
        cxy_vec = cxy isa Float64 ? [cxy] : cxy
        cyx_vec = cyx isa Float64 ? [cyx] : cyx

        # Create interpolation functions
        if !isnothing(frequency) && length(kxx_vec) > 1
            # Use linear interpolation for frequency-dependent coefficients
            kxx_interp = LinearInterpolation(frequency, kxx_vec, extrapolation_bc=Line())
            kyy_interp = LinearInterpolation(frequency, kyy_vec, extrapolation_bc=Line())
            kxy_interp = LinearInterpolation(frequency, kxy_vec, extrapolation_bc=Line())
            kyx_interp = LinearInterpolation(frequency, kyx_vec, extrapolation_bc=Line())
            cxx_interp = LinearInterpolation(frequency, cxx_vec, extrapolation_bc=Line())
            cyy_interp = LinearInterpolation(frequency, cyy_vec, extrapolation_bc=Line())
            cxy_interp = LinearInterpolation(frequency, cxy_vec, extrapolation_bc=Line())
            cyx_interp = LinearInterpolation(frequency, cyx_vec, extrapolation_bc=Line())
        else
            # Constant coefficients
            kxx_interp = ω -> kxx_vec[1]
            kyy_interp = ω -> kyy_vec[1]
            kxy_interp = ω -> kxy_vec[1]
            kyx_interp = ω -> kyx_vec[1]
            cxx_interp = ω -> cxx_vec[1]
            cyy_interp = ω -> cyy_vec[1]
            cxy_interp = ω -> cxy_vec[1]
            cyx_interp = ω -> cyx_vec[1]
        end

        new(n, kxx_vec, kyy_vec, kxy_vec, kyx_vec,
            cxx_vec, cyy_vec, cxy_vec, cyx_vec, frequency,
            kxx_interp, kyy_interp, kxy_interp, kyx_interp,
            cxx_interp, cyy_interp, cxy_interp, cyx_interp)
    end
end

"""
    SealElement

Seal element (alias for BearingElement with different default behavior).

Seals typically have cross-coupled stiffness and damping terms.
"""
const SealElement = BearingElement

"""
    mass_matrix(bearing::BearingElement)

Return zero mass matrix for bearing (massless element).
"""
function mass_matrix(bearing::BearingElement)
    return zeros(2, 2)
end

"""
    stiffness_matrix(bearing::BearingElement, ω::Float64=0.0)

Return 2x2 stiffness matrix at frequency ω.

K = [kxx  kxy]
    [kyx  kyy]
"""
function stiffness_matrix(bearing::BearingElement, ω::Float64=0.0)
    kxx = bearing.kxx_interp(ω)
    kyy = bearing.kyy_interp(ω)
    kxy = bearing.kxy_interp(ω)
    kyx = bearing.kyx_interp(ω)

    K = [
        kxx  kxy;
        kyx  kyy
    ]

    return K
end

"""
    damping_matrix(bearing::BearingElement, ω::Float64=0.0)

Return 2x2 damping matrix at frequency ω.

C = [cxx  cxy]
    [cyx  cyy]
"""
function damping_matrix(bearing::BearingElement, ω::Float64=0.0)
    cxx = bearing.cxx_interp(ω)
    cyy = bearing.cyy_interp(ω)
    cxy = bearing.cxy_interp(ω)
    cyx = bearing.cyx_interp(ω)

    C = [
        cxx  cxy;
        cyx  cyy
    ]

    return C
end

"""
    gyroscopic_matrix(bearing::BearingElement)

Return zero gyroscopic matrix for bearing.
"""
function gyroscopic_matrix(bearing::BearingElement)
    return zeros(2, 2)
end

"""
    dof_mapping(bearing::BearingElement)

Return DOF indices for bearing element (2 DOF: x, y translations only).
"""
function dof_mapping(bearing::BearingElement)
    n = bearing.n
    # Bearings only connect to translational DOF (x, y) at node n
    # Node n has DOF indices: 4n (x), 4n+1 (y), 4n+2 (α), 4n+3 (β)
    # Bearing connects to x and y only
    return [4*n, 4*n+1]
end

"""
    node_positions(bearing::BearingElement)

Return node index for bearing element.
"""
function node_positions(bearing::BearingElement)
    return [bearing.n]
end

# Display method
function Base.show(io::IO, b::BearingElement)
    if length(b.kxx) == 1
        print(io, "BearingElement(n=$(b.n), kxx=$(b.kxx[1]) N/m, cxx=$(b.cxx[1]) N⋅s/m)")
    else
        print(io, "BearingElement(n=$(b.n), frequency-dependent, $(length(b.kxx)) points)")
    end
end
