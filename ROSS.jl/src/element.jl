"""
    element.jl

Abstract base class and interface for rotor elements.
"""

"""
    Element

Abstract base type for all rotor elements (shaft, disk, bearing, etc.).

All concrete element types must implement:
- `mass_matrix(elem)`: Returns mass matrix M
- `stiffness_matrix(elem, ω)`: Returns stiffness matrix K at frequency ω
- `damping_matrix(elem, ω)`: Returns damping matrix C at frequency ω
- `gyroscopic_matrix(elem)`: Returns gyroscopic matrix G
- `dof_mapping(elem)`: Returns DOF indices for the element
"""
abstract type Element end

"""
    mass_matrix(elem::Element)

Return the mass matrix for the element.

# Arguments
- `elem::Element`: Element instance

# Returns
- `Matrix{Float64}`: Mass matrix M
"""
function mass_matrix(elem::Element)
    error("mass_matrix not implemented for $(typeof(elem))")
end

"""
    stiffness_matrix(elem::Element, ω::Float64=0.0)

Return the stiffness matrix for the element at frequency ω.

# Arguments
- `elem::Element`: Element instance
- `ω::Float64`: Frequency [rad/s] (default: 0.0)

# Returns
- `Matrix{Float64}`: Stiffness matrix K
"""
function stiffness_matrix(elem::Element, ω::Float64=0.0)
    error("stiffness_matrix not implemented for $(typeof(elem))")
end

"""
    damping_matrix(elem::Element, ω::Float64=0.0)

Return the damping matrix for the element at frequency ω.

# Arguments
- `elem::Element`: Element instance
- `ω::Float64`: Frequency [rad/s] (default: 0.0)

# Returns
- `Matrix{Float64}`: Damping matrix C
"""
function damping_matrix(elem::Element, ω::Float64=0.0)
    error("damping_matrix not implemented for $(typeof(elem))")
end

"""
    gyroscopic_matrix(elem::Element)

Return the gyroscopic matrix for the element.

# Arguments
- `elem::Element`: Element instance

# Returns
- `Matrix{Float64}`: Gyroscopic matrix G
"""
function gyroscopic_matrix(elem::Element)
    error("gyroscopic_matrix not implemented for $(typeof(elem))")
end

"""
    dof_mapping(elem::Element)

Return the degree-of-freedom mapping for the element.

# Arguments
- `elem::Element`: Element instance

# Returns
- `Vector{Int}`: DOF indices
"""
function dof_mapping(elem::Element)
    error("dof_mapping not implemented for $(typeof(elem))")
end

"""
    node_positions(elem::Element)

Return the node positions (indices) for the element.

# Arguments
- `elem::Element`: Element instance

# Returns
- `Vector{Int}`: Node indices
"""
function node_positions(elem::Element)
    error("node_positions not implemented for $(typeof(elem))")
end
