"""
    point_mass.jl

Point mass element for additional masses or support inertia.
"""

"""
    PointMass

Point mass element that can be added to a node.

The mass can be different in x and y directions (e.g., different support inertia).

# Fields
- `n::Int`: Node index
- `mx::Float64`: Mass in x direction [kg]
- `my::Float64`: Mass in y direction [kg]

# Example
```julia
# Isotropic mass
pm1 = PointMass(n=0, m=2.0)

# Anisotropic mass
pm2 = PointMass(n=1, mx=2.0, my=3.0)
```
"""
struct PointMass <: Element
    n::Int
    mx::Float64
    my::Float64

    function PointMass(; n::Int, m::Union{Float64,Nothing}=nothing,
                       mx::Union{Float64,Nothing}=nothing,
                       my::Union{Float64,Nothing}=nothing)
        if isnothing(mx) && isnothing(my) && !isnothing(m)
            # Isotropic mass
            mx_val = m
            my_val = m
        elseif !isnothing(mx) && !isnothing(my)
            # Anisotropic mass
            mx_val = mx
            my_val = my
        else
            error("Must provide either 'm' for isotropic mass or both 'mx' and 'my' for anisotropic mass")
        end

        new(n, mx_val, my_val)
    end
end

"""
    mass_matrix(pm::PointMass)

Return the 2x2 mass matrix for the point mass element.
"""
function mass_matrix(pm::PointMass)
    M = [
        pm.mx  0.0;
        0.0    pm.my
    ]
    return M
end

"""
    stiffness_matrix(pm::PointMass, ω::Float64=0.0)

Return zero stiffness matrix for point mass.
"""
function stiffness_matrix(pm::PointMass, ω::Float64=0.0)
    return zeros(2, 2)
end

"""
    damping_matrix(pm::PointMass, ω::Float64=0.0)

Return zero damping matrix for point mass.
"""
function damping_matrix(pm::PointMass, ω::Float64=0.0)
    return zeros(2, 2)
end

"""
    gyroscopic_matrix(pm::PointMass)

Return zero gyroscopic matrix for point mass.
"""
function gyroscopic_matrix(pm::PointMass)
    return zeros(2, 2)
end

"""
    dof_mapping(pm::PointMass)

Return DOF indices for point mass (2 DOF: x, y translations).
"""
function dof_mapping(pm::PointMass)
    n = pm.n
    # Point mass only connects to translational DOF (x, y)
    return [4*n, 4*n+1]
end

"""
    node_positions(pm::PointMass)

Return node index for point mass element.
"""
function node_positions(pm::PointMass)
    return [pm.n]
end

# Display method
function Base.show(io::IO, pm::PointMass)
    if pm.mx == pm.my
        print(io, "PointMass(n=$(pm.n), m=$(pm.mx) kg)")
    else
        print(io, "PointMass(n=$(pm.n), mx=$(pm.mx) kg, my=$(pm.my) kg)")
    end
end
