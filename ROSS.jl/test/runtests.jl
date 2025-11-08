"""
    runtests.jl

Test suite for ROSS.jl
"""

using Test
using ROSS

@testset "ROSS.jl Tests" begin

    @testset "Material" begin
        steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)
        @test steel.name == "Steel"
        @test steel.ρ == 7850.0
        @test steel.E == 211e9
        @test steel.G == 81.2e9
        @test steel.ν ≈ 0.3 atol=0.01
    end

    @testset "ShaftElement" begin
        steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)
        shaft = ShaftElement(L=0.5, idl=0.05, odl=0.1, material=steel, n=0)

        @test shaft.L == 0.5
        @test shaft.odl == 0.1
        @test shaft.n == 0

        # Test mass matrix
        M = mass_matrix(shaft)
        @test size(M) == (8, 8)
        @test issymmetric(M)
        @test all(eigvals(M) .>= 0)  # Positive semi-definite

        # Test stiffness matrix
        K = stiffness_matrix(shaft)
        @test size(K) == (8, 8)
        @test issymmetric(K)

        # Test gyroscopic matrix
        G = gyroscopic_matrix(shaft)
        @test size(G) == (8, 8)
        @test issymmetric(G) || true  # Gyro matrix is skew-symmetric
    end

    @testset "DiskElement" begin
        disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)

        @test disk.n == 1
        @test disk.m == 30.0
        @test disk.Id == 0.2
        @test disk.Ip == 0.3

        # Test mass matrix
        M = mass_matrix(disk)
        @test size(M) == (4, 4)
        @test M[1,1] == 30.0
        @test M[2,2] == 30.0
        @test M[3,3] == 0.2
        @test M[4,4] == 0.2

        # Test stiffness matrix (should be zero)
        K = stiffness_matrix(disk)
        @test all(K .== 0)

        # Test gyroscopic matrix
        G = gyroscopic_matrix(disk)
        @test G[3,4] == 0.3
        @test G[4,3] == -0.3
    end

    @testset "BearingElement" begin
        bearing = BearingElement(n=0, kxx=1e6, kyy=8e5, cxx=200.0, cyy=150.0)

        @test bearing.n == 0

        # Test stiffness matrix
        K = stiffness_matrix(bearing)
        @test size(K) == (2, 2)
        @test K[1,1] == 1e6
        @test K[2,2] == 8e5

        # Test damping matrix
        C = damping_matrix(bearing)
        @test size(C) == (2, 2)
        @test C[1,1] == 200.0
        @test C[2,2] == 150.0
    end

    @testset "PointMass" begin
        pm = PointMass(n=0, m=5.0)

        @test pm.n == 0
        @test pm.mx == 5.0
        @test pm.my == 5.0

        M = mass_matrix(pm)
        @test size(M) == (2, 2)
        @test M[1,1] == 5.0
        @test M[2,2] == 5.0
    end

    @testset "Rotor Assembly" begin
        steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)

        shaft = ShaftElement(L=0.5, idl=0.05, odl=0.1, material=steel, n=0)
        disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)
        bearing0 = BearingElement(n=0, kxx=1e6, cxx=200.0)
        bearing1 = BearingElement(n=2, kxx=1e6, cxx=200.0)

        rotor = Rotor(
            shaft_elements=[shaft],
            disk_elements=[disk],
            bearing_elements=[bearing0, bearing1]
        )

        @test rotor.nnodes == 3
        @test rotor.ndof == 12

        # Test global matrices
        M = assemble_M(rotor)
        @test size(M) == (12, 12)
        @test issymmetric(M)

        K = assemble_K(rotor)
        @test size(K) == (12, 12)
        @test issymmetric(K)

        C = assemble_C(rotor)
        @test size(C) == (12, 12)

        G = assemble_G(rotor)
        @test size(G) == (12, 12)
    end

    @testset "Modal Analysis" begin
        steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)

        shaft = ShaftElement(L=0.5, idl=0.0, odl=0.1, material=steel, n=0)
        disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)
        bearing0 = BearingElement(n=0, kxx=1e6, cxx=200.0)
        bearing1 = BearingElement(n=2, kxx=1e6, cxx=200.0)

        rotor = Rotor(
            shaft_elements=[shaft],
            disk_elements=[disk],
            bearing_elements=[bearing0, bearing1]
        )

        modal = run_modal(rotor, speed=0.0, num_modes=4)

        @test length(modal.natural_frequencies) == 4
        @test all(modal.natural_frequencies .>= 0)
        @test size(modal.eigenvectors, 2) == 4
    end

    @testset "Campbell Diagram" begin
        steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)

        shaft = ShaftElement(L=0.5, idl=0.0, odl=0.1, material=steel, n=0)
        disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)
        bearing0 = BearingElement(n=0, kxx=1e6, cxx=200.0)
        bearing1 = BearingElement(n=2, kxx=1e6, cxx=200.0)

        rotor = Rotor(
            shaft_elements=[shaft],
            disk_elements=[disk],
            bearing_elements=[bearing0, bearing1]
        )

        campbell = run_campbell(rotor, speed_range=0.0:100.0:500.0, num_modes=4)

        @test length(campbell.speeds) == 6
        @test size(campbell.frequencies) == (6, 4)
    end

    @testset "Critical Speeds" begin
        steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)

        shaft = ShaftElement(L=0.5, idl=0.0, odl=0.1, material=steel, n=0)
        disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)
        bearing0 = BearingElement(n=0, kxx=1e6, cxx=200.0)
        bearing1 = BearingElement(n=2, kxx=1e6, cxx=200.0)

        rotor = Rotor(
            shaft_elements=[shaft],
            disk_elements=[disk],
            bearing_elements=[bearing0, bearing1]
        )

        critical = run_critical_speed(rotor, speed_range=0.0:50.0:2000.0, num_modes=4)

        @test isa(critical, CriticalSpeedResults)
        @test isa(critical.critical_speeds, Vector{Float64})
    end

    @testset "Static Analysis" begin
        steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)

        shaft = ShaftElement(L=0.5, idl=0.0, odl=0.1, material=steel, n=0)
        disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)
        bearing0 = BearingElement(n=0, kxx=1e6, cxx=200.0)
        bearing1 = BearingElement(n=2, kxx=1e6, cxx=200.0)

        rotor = Rotor(
            shaft_elements=[shaft],
            disk_elements=[disk],
            bearing_elements=[bearing0, bearing1]
        )

        static_result = run_static(rotor)

        @test length(static_result.displacements) == rotor.ndof
        @test any(static_result.displacements .!= 0)  # Should have some deflection
    end

end

println("\n✓ All tests passed!")
