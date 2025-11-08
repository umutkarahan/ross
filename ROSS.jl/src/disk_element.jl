"""
    disk_element.jl

Disk element for representing rigid disks, impellers, turbine wheels, etc.
"""

"""
    DiskElement

Rigid disk element (4 DOF per node: x, y, α, β).

A disk element represents equipment attached to the rotor shaft,
adding mass and inertia to the system (no strain energy).

# Fields
- `n::Int`: Node index where disk is attached
- `m::Float64`: Disk mass [kg]
- `Id::Float64`: Diametral moment of inertia [kg⋅m²]
- `Ip::Float64`: Polar moment of inertia [kg⋅m²]

# Example
```julia
disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)
```
"""
struct DiskElement <: Element
    n::Int
    m::Float64
    Id::Float64
    Ip::Float64

    function DiskElement(; n::Int, m::Float64, Id::Float64, Ip::Float64)
        new(n, m, Id, Ip)
    end
end

"""
    from_geometry(; n::Int, m::Float64, od::Float64, id::Float64=0.0, thickness::Float64, ρ::Float64)

Create a DiskElement from geometric parameters.

# Arguments
- `n::Int`: Node index
- `m::Float64`: Mass [kg] (optional if od, thickness, ρ provided)
- `od::Float64`: Outer diameter [m]
- `id::Float64`: Inner diameter [m] (default: 0.0)
- `thickness::Float64`: Disk thickness [m]
- `ρ::Float64`: Material density [kg/m³]

# Returns
- `DiskElement`: Disk element

# Example
```julia
disk = from_geometry(n=1, od=0.5, id=0.1, thickness=0.05, ρ=7850.0)
```
"""
function from_geometry(; n::Int, od::Float64, id::Float64=0.0,
                       thickness::Float64, ρ::Float64, m::Union{Float64,Nothing}=nothing)
    # Calculate mass if not provided
    if isnothing(m)
        volume = π * thickness * (od^2 - id^2) / 4
        m = ρ * volume
    end

    # Calculate moments of inertia
    # Diametral moment of inertia (about diameter)
    Id = m * (od^2 + id^2) / 16

    # Polar moment of inertia (about axis of rotation)
    Ip = m * (od^2 + id^2) / 8

    return DiskElement(n=n, m=m, Id=Id, Ip=Ip)
end

"""
    mass_matrix(disk::DiskElement)

Return the 4x4 mass matrix for the disk element.

The mass matrix is diagonal with translational mass and diametral inertia.
"""
function mass_matrix(disk::DiskElement)
    m = disk.m
    Id = disk.Id

    M = [
        m   0   0   0;
        0   m   0   0;
        0   0   Id  0;
        0   0   0   Id
    ]

    return M
end

"""
    stiffness_matrix(disk::DiskElement, ω::Float64=0.0)

Return the 4x4 stiffness matrix for the disk element (zero - rigid body).
"""
function stiffness_matrix(disk::DiskElement, ω::Float64=0.0)
    return zeros(4, 4)
end

"""
    damping_matrix(disk::DiskElement, ω::Float64=0.0)

Return the 4x4 damping matrix for the disk element (zero).
"""
function damping_matrix(disk::DiskElement, ω::Float64=0.0)
    return zeros(4, 4)
end

"""
    gyroscopic_matrix(disk::DiskElement)

Return the 4x4 gyroscopic matrix for the disk element.

The gyroscopic effect arises from the polar moment of inertia Ip.
"""
function gyroscopic_matrix(disk::DiskElement)
    Ip = disk.Ip

    G = [
        0   0   0    0;
        0   0   0    0;
        0   0   0    Ip;
        0   0   -Ip  0
    ]

    return G
end

"""
    dof_mapping(disk::DiskElement)

Return DOF indices for the disk element (4 DOF at node n).
"""
function dof_mapping(disk::DiskElement)
    n = disk.n
    return collect((4*n):(4*n+3))
end

"""
    node_positions(disk::DiskElement)

Return node index for the disk element.
"""
function node_positions(disk::DiskElement)
    return [disk.n]
end

# Display method
function Base.show(io::IO, d::DiskElement)
    print(io, "DiskElement(n=$(d.n), m=$(d.m) kg, Id=$(d.Id) kg⋅m², Ip=$(d.Ip) kg⋅m²)")
end
