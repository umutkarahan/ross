"""
    rotor_assembly.jl

Rotor assembly from elements and analysis functions.
"""

"""
    Rotor

Main rotor assembly combining shaft, disk, bearing, and point mass elements.

# Fields
- `shaft_elements::Vector{ShaftElement}`: Shaft elements
- `disk_elements::Vector{DiskElement}`: Disk elements
- `bearing_elements::Vector{BearingElement}`: Bearing elements
- `point_masses::Vector{PointMass}`: Point mass elements
- `ndof::Int`: Total number of degrees of freedom

# Example
```julia
steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)

shaft = ShaftElement(L=0.5, idl=0.05, odl=0.1, material=steel, n=0)
disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)
bearing0 = BearingElement(n=0, kxx=1e6, cxx=200.0)
bearing1 = BearingElement(n=2, kxx=1e6, cxx=200.0)

rotor = Rotor(shaft_elements=[shaft],
              disk_elements=[disk],
              bearing_elements=[bearing0, bearing1])
```
"""
struct Rotor
    shaft_elements::Vector{ShaftElement}
    disk_elements::Vector{DiskElement}
    bearing_elements::Vector{BearingElement}
    point_masses::Vector{PointMass}
    ndof::Int
    nnodes::Int

    function Rotor(; shaft_elements::Vector{ShaftElement}=ShaftElement[],
                   disk_elements::Vector{DiskElement}=DiskElement[],
                   bearing_elements::Vector{BearingElement}=BearingElement[],
                   point_masses::Vector{PointMass}=PointMass[])

        # Determine number of nodes from shaft elements
        if isempty(shaft_elements)
            error("Rotor must have at least one shaft element")
        end

        # Find maximum node index
        max_node = 0
        for shaft in shaft_elements
            max_node = max(max_node, shaft.n + 1)
        end
        for disk in disk_elements
            max_node = max(max_node, disk.n)
        end
        for bearing in bearing_elements
            max_node = max(max_node, bearing.n)
        end
        for pm in point_masses
            max_node = max(max_node, pm.n)
        end

        nnodes = max_node + 1
        ndof = 4 * nnodes  # 4 DOF per node (x, y, α, β)

        new(shaft_elements, disk_elements, bearing_elements, point_masses, ndof, nnodes)
    end
end

"""
    assemble_M(rotor::Rotor)

Assemble global mass matrix from all elements.
"""
function assemble_M(rotor::Rotor)
    M = zeros(rotor.ndof, rotor.ndof)

    # Add shaft elements (8 DOF each)
    for shaft in rotor.shaft_elements
        Me = mass_matrix(shaft)
        dofs = dof_mapping(shaft)
        for i in 1:length(dofs), j in 1:length(dofs)
            M[dofs[i]+1, dofs[j]+1] += Me[i, j]
        end
    end

    # Add disk elements (4 DOF each)
    for disk in rotor.disk_elements
        Me = mass_matrix(disk)
        dofs = dof_mapping(disk)
        for i in 1:length(dofs), j in 1:length(dofs)
            M[dofs[i]+1, dofs[j]+1] += Me[i, j]
        end
    end

    # Add point masses (2 DOF each - only x, y)
    for pm in rotor.point_masses
        Me = mass_matrix(pm)
        dofs = dof_mapping(pm)
        for i in 1:length(dofs), j in 1:length(dofs)
            M[dofs[i]+1, dofs[j]+1] += Me[i, j]
        end
    end

    # Note: Bearings have zero mass

    return M
end

"""
    assemble_K(rotor::Rotor, ω::Float64=0.0)

Assemble global stiffness matrix from all elements at frequency ω.
"""
function assemble_K(rotor::Rotor, ω::Float64=0.0)
    K = zeros(rotor.ndof, rotor.ndof)

    # Add shaft elements
    for shaft in rotor.shaft_elements
        Ke = stiffness_matrix(shaft, ω)
        dofs = dof_mapping(shaft)
        for i in 1:length(dofs), j in 1:length(dofs)
            K[dofs[i]+1, dofs[j]+1] += Ke[i, j]
        end
    end

    # Add bearing elements (2 DOF each)
    for bearing in rotor.bearing_elements
        Ke = stiffness_matrix(bearing, ω)
        dofs = dof_mapping(bearing)
        for i in 1:length(dofs), j in 1:length(dofs)
            K[dofs[i]+1, dofs[j]+1] += Ke[i, j]
        end
    end

    # Note: Disks and point masses have zero stiffness

    return K
end

"""
    assemble_C(rotor::Rotor, ω::Float64=0.0)

Assemble global damping matrix from all elements at frequency ω.
"""
function assemble_C(rotor::Rotor, ω::Float64=0.0)
    C = zeros(rotor.ndof, rotor.ndof)

    # Add shaft elements (typically zero damping)
    for shaft in rotor.shaft_elements
        Ce = damping_matrix(shaft, ω)
        dofs = dof_mapping(shaft)
        for i in 1:length(dofs), j in 1:length(dofs)
            C[dofs[i]+1, dofs[j]+1] += Ce[i, j]
        end
    end

    # Add bearing elements
    for bearing in rotor.bearing_elements
        Ce = damping_matrix(bearing, ω)
        dofs = dof_mapping(bearing)
        for i in 1:length(dofs), j in 1:length(dofs)
            C[dofs[i]+1, dofs[j]+1] += Ce[i, j]
        end
    end

    return C
end

"""
    assemble_G(rotor::Rotor)

Assemble global gyroscopic matrix from all elements.
"""
function assemble_G(rotor::Rotor)
    G = zeros(rotor.ndof, rotor.ndof)

    # Add shaft elements
    for shaft in rotor.shaft_elements
        Ge = gyroscopic_matrix(shaft)
        dofs = dof_mapping(shaft)
        for i in 1:length(dofs), j in 1:length(dofs)
            G[dofs[i]+1, dofs[j]+1] += Ge[i, j]
        end
    end

    # Add disk elements
    for disk in rotor.disk_elements
        Ge = gyroscopic_matrix(disk)
        dofs = dof_mapping(disk)
        for i in 1:length(dofs), j in 1:length(dofs)
            G[dofs[i]+1, dofs[j]+1] += Ge[i, j]
        end
    end

    return G
end

"""
    run_modal(rotor::Rotor; speed::Float64=0.0, num_modes::Int=12)

Perform modal analysis at a given rotational speed.

Solves the eigenvalue problem:
    (K - ω²M + iω(C - Ω*G))φ = 0

# Arguments
- `rotor::Rotor`: Rotor model
- `speed::Float64`: Rotational speed [rad/s] (default: 0.0)
- `num_modes::Int`: Number of modes to compute (default: 12)

# Returns
- `ModalResults`: Modal analysis results
"""
function run_modal(rotor::Rotor; speed::Float64=0.0, num_modes::Int=12)
    M = assemble_M(rotor)
    K = assemble_K(rotor, 0.0)
    C = assemble_C(rotor, 0.0)
    G = assemble_G(rotor)

    # Form system matrices for eigenvalue problem
    # For undamped case: (K - ω²M - ω*Ω*G) = 0
    # We solve as a quadratic eigenvalue problem by converting to state space

    # State space form: A*z_dot = B*z
    # where z = [q; q_dot]

    n = rotor.ndof
    Z = zeros(n, n)
    I = Matrix{Float64}(LinearAlgebra.I, n, n)

    # State matrix: A = [C,  M ]
    #                   [M,  Z ]
    A = [C  M;
         M  Z]

    # System matrix: B = [-K+Ω*G,  Z]
    #                    [  Z,     M]
    B = [-(K - speed*G)  Z;
          Z             M]

    # Solve generalized eigenvalue problem: A*v = λ*B*v
    eig_result = eigen(A, B)

    # Extract eigenvalues and eigenvectors
    eigenvalues = eig_result.values
    eigenvectors = eig_result.vectors

    # Natural frequencies are imaginary parts of eigenvalues
    nat_freqs = abs.(imag.(eigenvalues))
    damping_ratios = -real.(eigenvalues) ./ abs.(eigenvalues)

    # Sort by natural frequency
    idx = sortperm(nat_freqs)
    nat_freqs = nat_freqs[idx]
    damping_ratios = damping_ratios[idx]
    eigenvalues = eigenvalues[idx]
    eigenvectors = eigenvectors[:, idx]

    # Return first num_modes
    num_modes = min(num_modes, length(nat_freqs))

    return ModalResults(
        speed = speed,
        eigenvalues = eigenvalues[1:num_modes],
        eigenvectors = eigenvectors[:, 1:num_modes],
        natural_frequencies = nat_freqs[1:num_modes],
        damping_ratios = damping_ratios[1:num_modes]
    )
end

"""
    run_campbell(rotor::Rotor; speed_range::AbstractVector{Float64}, num_modes::Int=12)

Generate Campbell diagram (natural frequency vs. speed).

# Arguments
- `rotor::Rotor`: Rotor model
- `speed_range::AbstractVector{Float64}`: Range of speeds [rad/s]
- `num_modes::Int`: Number of modes per speed (default: 12)

# Returns
- `CampbellResults`: Campbell diagram data
"""
function run_campbell(rotor::Rotor; speed_range::AbstractVector{Float64}, num_modes::Int=12)
    speeds = collect(speed_range)
    n_speeds = length(speeds)

    # Preallocate arrays
    all_freqs = zeros(n_speeds, num_modes)
    all_damping = zeros(n_speeds, num_modes)

    # Compute modal analysis at each speed
    for (i, speed) in enumerate(speeds)
        modal = run_modal(rotor, speed=speed, num_modes=num_modes)
        n_computed = length(modal.natural_frequencies)
        all_freqs[i, 1:n_computed] = modal.natural_frequencies
        all_damping[i, 1:n_computed] = modal.damping_ratios
    end

    return CampbellResults(
        speeds = speeds,
        frequencies = all_freqs,
        damping_ratios = all_damping
    )
end

"""
    run_critical_speed(rotor::Rotor; speed_range::AbstractVector{Float64}, num_modes::Int=12)

Identify critical speeds where natural frequency equals excitation frequency.

# Arguments
- `rotor::Rotor`: Rotor model
- `speed_range::AbstractVector{Float64}`: Range of speeds to search [rad/s]
- `num_modes::Int`: Number of modes to track (default: 12)

# Returns
- `CriticalSpeedResults`: Critical speed data
"""
function run_critical_speed(rotor::Rotor; speed_range::AbstractVector{Float64}, num_modes::Int=12)
    campbell = run_campbell(rotor, speed_range=speed_range, num_modes=num_modes)

    critical_speeds = Float64[]

    # Find intersections with 1X line (ω = Ω)
    for mode in 1:num_modes
        for i in 1:(length(campbell.speeds)-1)
            ω1 = campbell.frequencies[i, mode]
            ω2 = campbell.frequencies[i+1, mode]
            Ω1 = campbell.speeds[i]
            Ω2 = campbell.speeds[i+1]

            # Check if 1X line crosses this mode
            if (ω1 - Ω1) * (ω2 - Ω2) < 0
                # Linear interpolation to find crossing point
                α = (Ω1 - ω1) / ((ω2 - ω1) - (Ω2 - Ω1))
                critical_speed = Ω1 + α * (Ω2 - Ω1)
                push!(critical_speeds, critical_speed)
            end
        end
    end

    sort!(critical_speeds)

    return CriticalSpeedResults(critical_speeds = critical_speeds)
end

"""
    run_static(rotor::Rotor)

Compute static deflection under gravity.

# Arguments
- `rotor::Rotor`: Rotor model

# Returns
- `StaticResults`: Static analysis results
"""
function run_static(rotor::Rotor)
    M = assemble_M(rotor)
    K = assemble_K(rotor, 0.0)

    # Gravity force vector (assume vertical is y-direction)
    g = 9.81  # m/s²
    F = zeros(rotor.ndof)

    # Add gravity forces from shaft masses
    for shaft in rotor.shaft_elements
        # Apply mass at each node
        F[4*shaft.n + 2] += shaft.m * g / 2  # y-direction at left node
        F[4*(shaft.n+1) + 2] += shaft.m * g / 2  # y-direction at right node
    end

    # Add gravity forces from disks
    for disk in rotor.disk_elements
        F[4*disk.n + 2] += disk.m * g  # y-direction
    end

    # Add gravity forces from point masses
    for pm in rotor.point_masses
        F[4*pm.n + 2] += pm.my * g  # y-direction
    end

    # Solve K*u = F
    u = K \ F

    return StaticResults(displacements = u, forces = F)
end

# Display method
function Base.show(io::IO, r::Rotor)
    print(io, "Rotor($(length(r.shaft_elements)) shafts, $(length(r.disk_elements)) disks, ",
          "$(length(r.bearing_elements)) bearings, $(r.nnodes) nodes, $(r.ndof) DOF)")
end
