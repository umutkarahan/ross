"""
    shaft_element.jl

Shaft element based on Timoshenko beam theory with shear and rotary inertia effects.
"""

"""
    ShaftElement

Shaft element using Timoshenko beam theory (8 DOF per element).

Local coordinate vector: [x_0, y_0, α_0, β_0, x_1, y_1, α_1, β_1]
where α is bending on yz plane and β is bending on xz plane.

# Fields
- `L::Float64`: Element length [m]
- `idl::Float64`: Inner diameter at left end [m]
- `odl::Float64`: Outer diameter at left end [m]
- `idr::Float64`: Inner diameter at right end [m]
- `odr::Float64`: Outer diameter at right end [m]
- `material::Material`: Shaft material
- `n::Int`: Element number (left node index)
- `shear_effects::Bool`: Include shear effects (default: true)
- `rotary_inertia::Bool`: Include rotary inertia effects (default: true)
- `gyroscopic::Bool`: Include gyroscopic effects (default: true)
- `shear_method::Symbol`: Shear coefficient calculation method (:cowper or :hutchinson)

# Example
```julia
steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)
shaft = ShaftElement(L=0.5, idl=0.05, odl=0.1, material=steel, n=0)
```
"""
mutable struct ShaftElement <: Element
    L::Float64
    idl::Float64
    odl::Float64
    idr::Float64
    odr::Float64
    material::Material
    n::Int
    shear_effects::Bool
    rotary_inertia::Bool
    gyroscopic::Bool
    shear_method::Symbol

    # Derived properties
    m::Float64           # Element mass
    Ie::Float64          # Second moment of area at center
    Ie_l::Float64        # Second moment of area at left
    A::Float64           # Cross-section area at center
    A_l::Float64         # Cross-section area at left
    A_r::Float64         # Cross-section area at right
    phi::Float64         # Timoshenko shear coefficient
    kappa::Float64       # Shear shape factor
    Im::Float64          # Moment of inertia
    volume::Float64      # Element volume

    # Geometric coefficients for tapered elements
    a1::Float64
    a2::Float64
    b1::Float64
    b2::Float64
    gama::Float64
    delta::Float64

    function ShaftElement(; L::Float64, idl::Float64, odl::Float64,
                          idr::Float64=idl, odr::Float64=odl,
                          material::Material, n::Int=0,
                          shear_effects::Bool=true,
                          rotary_inertia::Bool=true,
                          gyroscopic::Bool=true,
                          shear_method::Symbol=:cowper)

        # Cross-sectional areas
        A_l = π * (odl^2 - idl^2) / 4
        A_r = π * (odr^2 - idr^2) / 4

        # Second moment of area at left end
        Ie_l = π * (odl^4 - idl^4) / 64

        # Volume calculation for tapered element
        outer = odl^2 + odl*odr + odr^2
        inner = idl^2 + idl*idr + idr^2
        volume = π * (L / 12) * (outer - inner)
        mass = material.ρ * volume

        # Radii
        roj = odl / 2
        rij = idl / 2
        rok = odr / 2
        rik = idr / 2

        # Geometric coefficients for tapered elements
        delta_ro = rok - roj
        delta_ri = rik - rij
        a1 = 2π * (roj*delta_ro - rij*delta_ri) / A_l
        a2 = π * (roj^3*delta_ro - rij^3*delta_ri) / Ie_l
        b1 = π * (delta_ro^2 - delta_ri^2) / A_l
        b2 = 3π * (roj^2*delta_ro^2 - rij^2*delta_ri^2) / (2*Ie_l)
        gama = π * (roj*delta_ro^3 - rij*delta_ri^3) / Ie_l
        delta = π * (delta_ro^4 - delta_ri^4) / (4*Ie_l)

        # Area at center
        A = A_l * (1 + a1*0.5 + b1*0.5^2)

        # Second moment of area at center
        Ie = Ie_l * (1 + a2*0.5 + b2*0.5^2 + gama*0.5^3 + delta*0.5^4)

        # Moment of inertia
        Im = (π * L * (mass / volume) / 10) *
             ((roj^4 + roj^3*rok + roj^2*rok^2 + roj*rok^3 + rok^4) -
              (rij^4 + rij^3*rik + rij^2*rik^2 + rij*rik^3 + rik^4))

        # Calculate shear coefficient phi
        phi = 0.0
        kappa = 0.0

        if shear_effects
            r = ((idl + idr) / 2) / ((odl + odr) / 2)
            r2 = r^2
            r12 = (1 + r2)^2

            if shear_method == :hutchinson
                kappa = 6 * r12 * ((1 + material.ν) /
                        (r12 * (7 + 12*material.ν + 4*material.ν^2) +
                        4*r2 * (5 + 6*material.ν + 2*material.ν^2)))
            elseif shear_method == :cowper
                kappa = 6 * r12 * ((1 + material.ν) /
                        (r12 * (7 + 6*material.ν) + r2 * (20 + 12*material.ν)))
            else
                error("Unknown shear method: $shear_method. Use :cowper or :hutchinson")
            end

            phi = 12 * material.E * Ie / (material.G * kappa * A * L^2)
        end

        new(L, idl, odl, idr, odr, material, n,
            shear_effects, rotary_inertia, gyroscopic, shear_method,
            mass, Ie, Ie_l, A, A_l, A_r, phi, kappa, Im, volume,
            a1, a2, b1, b2, gama, delta)
    end
end

"""
    mass_matrix(shaft::ShaftElement)

Return the 8x8 mass matrix for the shaft element using Timoshenko beam theory.
"""
function mass_matrix(shaft::ShaftElement)
    phi = shaft.phi
    L = shaft.L
    a1 = shaft.a1
    a2 = shaft.a2
    b1 = shaft.b1
    b2 = shaft.b2
    delta = shaft.delta
    gama = shaft.gama
    Ie_l = shaft.Ie_l
    A_l = shaft.A_l

    # Translational mass coefficients
    m1 = (468 + 882*phi + 420*phi^2) + a1*(108 + 210*phi + 105*phi^2) +
         b1*(38 + 78*phi + 42*phi^2)
    m2 = (66 + 115.5*phi + 52.5*phi^2) + a1*(21 + 40.5*phi + 21*phi^2) +
         b1*(8.5 + 18*phi + 10.5*phi^2)
    m3 = (162 + 378*phi + 210*phi^2) + a1*(81 + 189*phi + 105*phi^2) +
         b1*(46 + 111*phi + 63*phi^2)
    m4 = (39 + 94.5*phi + 52.5*phi^2) + a1*(18 + 40.5*phi + 21*phi^2) +
         b1*(9.5 + 21*phi + 10.5*phi^2)
    m5 = (12 + 21*phi + 10.5*phi^2) + a1*(4.5 + 9*phi + 5.25*phi^2) +
         b1*(2 + 4.5*phi + 3*phi^2)
    m6 = (39 + 94.5*phi + 52.5*phi^2) + a1*(21 + 54*phi + 31.5*phi^2) +
         b1*(12.5 + 34.5*phi + 21*phi^2)
    m7 = (9 + 21*phi + 10.5*phi^2) + a1*(4.5 + 10.5*phi + 5.25*phi^2) +
         b1*(2.5 + 6*phi + 3*phi^2)
    m8 = (468 + 882*phi + 420*phi^2) + a1*(360 + 672*phi + 315*phi^2) +
         b1*(290 + 540*phi + 252*phi^2)
    m9 = (66 + 115.5*phi + 52.5*phi^2) + a1*(45 + 75*phi + 31.5*phi^2) +
         b1*(32.5 + 52.5*phi + 21*phi^2)
    m10 = (12 + 21*phi + 10.5*phi^2) + a1*(7.5 + 12*phi + 5.25*phi^2) +
          b1*(5 + 7.5*phi + 3*phi^2)

    Mt = [
        m1      0       0       L*m2    m3      0       0       -L*m4;
        0       m1      -L*m2   0       0       m3      L*m4    0;
        0       -L*m2   L^2*m5  0       0       -L*m6   -L^2*m7 0;
        L*m2    0       0       L^2*m5  L*m6    0       0       -L^2*m7;
        m3      0       0       L*m6    m8      0       0       -L*m9;
        0       m3      -L*m6   0       0       m8      L*m9    0;
        0       L*m4    -L^2*m7 0       0       L*m9    L^2*m10 0;
        -L*m4   0       0       -L^2*m7 -L*m9   0       0       L^2*m10
    ]

    M = shaft.material.ρ * A_l * L * Mt / (1260 * (1 + phi)^2)

    # Add rotary inertia contribution
    if shaft.rotary_inertia
        m11 = 252 + 126*a2 + 72*b2 + 45*gama + 30*delta
        m12 = 21 - 105*phi + a2*(21 - 42*phi) + b2*(15 - 21*phi) +
              gama*(10.5 - 12*phi) + delta*(7.5 - 7.5*phi)
        m13 = 21 - 105*phi - 63*a2*phi - b2*(6 + 42*phi) -
              gama*(7.5 + 30*phi) - delta*(7.5 + 22.5*phi)
        m14 = 28 + 35*phi + 70*phi^2 + a2*(7 - 7*phi + 17.5*phi^2) +
              b2*(4 - 7*phi + 7*phi^2) + gama*(2.75 - 5*phi + 3.5*phi^2) +
              delta*(2 - 3.5*phi + 2*phi^2)
        m15 = 7 + 35*phi - 35*phi^2 + a2*(3.5 + 17.5*phi - 17.5*phi^2) +
              b2*(3 + 10.5*phi - 10.5*phi^2) + gama*(2.75 + 7*phi - 7*phi^2) +
              delta*(2.5 + 5*phi - 5*phi^2)
        m16 = 28 + 35*phi + 70*phi^2 + a2*(21 + 42*phi + 52.5*phi^2) +
              b2*(18 + 42*phi + 42*phi^2) + gama*(16.25 + 40*phi + 35*phi^2) +
              delta*(15 + 37.5*phi + 30*phi^2)

        Mr = [
            m11     0       0       L*m12   -m11    0       0       L*m13;
            0       m11     -L*m12  0       0       -m11    -L*m13  0;
            0       -L*m12  L^2*m14 0       0       L*m12   -L^2*m15 0;
            L*m12   0       0       L^2*m14 -L*m12  0       0       -L^2*m15;
            -m11    0       0       -L*m12  m11     0       0       -L*m13;
            0       -m11    L*m12   0       0       m11     L*m13   0;
            0       -L*m13  -L^2*m15 0      0       L*m13   L^2*m16 0;
            L*m13   0       0       -L^2*m15 -L*m13 0       0       L^2*m16
        ]

        Mr = shaft.material.ρ * Ie_l * Mr / (210 * L * (1 + phi)^2)
        M = M + Mr
    end

    return M
end

"""
    stiffness_matrix(shaft::ShaftElement, ω::Float64=0.0)

Return the 8x8 stiffness matrix for the shaft element.
"""
function stiffness_matrix(shaft::ShaftElement, ω::Float64=0.0)
    L = shaft.L
    phi = shaft.phi
    a1 = shaft.a1
    a2 = shaft.a2
    b1 = shaft.b1
    b2 = shaft.b2
    delta = shaft.delta
    gama = shaft.gama
    Ie_l = shaft.Ie_l

    k1 = 1260 + 630*a2 + 504*b2 + 441*gama + 396*delta
    k2 = 630 + 210*a2 + 147*b2 + 126*gama + 114*delta -
         phi*(105*a2 + 105*b2 + 94.5*gama + 84*delta)
    k3 = 630 + 420*a2 + 357*b2 + 315*gama + 282*delta +
         phi*(105*a2 + 105*b2 + 94.5*gama + 84*delta)
    k4 = 420 + 210*phi + 105*phi^2 + a2*(105 + 52.5*phi^2) +
         b2*(56 - 35*phi + 35*phi^2) + gama*(42 - 42*phi + 26.25*phi^2) +
         delta*(36 - 42*phi + 21*phi^2)
    k5 = 210 - 210*phi - 105*phi^2 + a2*(105 - 105*phi - 52.5*phi^2) +
         b2*(91 - 70*phi - 35*phi^2) + gama*(84 - 52.5*phi - 26.25*phi^2) +
         delta*(78 - 42*phi - 21*phi^2)
    k6 = 420 + 210*phi + 105*phi^2 + a2*(315 + 210*phi + 52.5*phi^2) +
         b2*(266 + 175*phi + 35*phi^2) + gama*(231 + 147*phi + 26.25*phi^2) +
         delta*(204 + 126*phi + 21*phi^2)
    k7 = 12 + 6*a1 + 4*b1
    k8 = 6 + 3*a1 + 2*b1
    k9 = 3 + 1.5*a1 + b1

    K1 = [
        k1      0       0       L*k2    -k1     0       0       L*k3;
        0       k1      -L*k2   0       0       -k1     -L*k3   0;
        0       -L*k2   L^2*k4  0       0       L*k2    L^2*k5  0;
        L*k2    0       0       L^2*k4  -L*k2   0       0       L^2*k5;
        -k1     0       0       -L*k2   k1      0       0       -L*k3;
        0       -k1     L*k2    0       0       k1      L*k3    0;
        0       -L*k3   L^2*k5  0       0       L*k3    L^2*k6  0;
        L*k3    0       0       L^2*k5  -L*k3   0       0       L^2*k6
    ]

    K2 = [
        k7      0       0       L*k8    -k7     0       0       L*k8;
        0       k7      -L*k8   0       0       -k7     -L*k8   0;
        0       -L*k8   L^2*k9  0       0       L*k8    L^2*k9  0;
        L*k8    0       0       L^2*k9  -L*k8   0       0       L^2*k9;
        -k7     0       0       -L*k8   k7      0       0       -L*k8;
        0       -k7     L*k8    0       0       k7      L*k8    0;
        0       -L*k8   L^2*k9  0       0       L*k8    L^2*k9  0;
        L*k8    0       0       L^2*k9  -L*k8   0       0       L^2*k9
    ]

    K = shaft.material.E * Ie_l / (105 * L^3 * (1 + phi)^2) * (K1 + 105*phi*K2)

    return K
end

"""
    damping_matrix(shaft::ShaftElement, ω::Float64=0.0)

Return the 8x8 damping matrix for the shaft element (zero for elastic shaft).
"""
function damping_matrix(shaft::ShaftElement, ω::Float64=0.0)
    return zeros(8, 8)
end

"""
    gyroscopic_matrix(shaft::ShaftElement)

Return the 8x8 gyroscopic matrix for the shaft element.
"""
function gyroscopic_matrix(shaft::ShaftElement)
    if !shaft.gyroscopic
        return zeros(8, 8)
    end

    phi = shaft.phi
    L = shaft.L
    a2 = shaft.a2
    b2 = shaft.b2
    delta = shaft.delta
    gama = shaft.gama
    Ie_l = shaft.Ie_l

    g1 = 252 + 126*a2 + 72*b2 + 45*gama + 30*delta
    g2 = 21 - 105*phi + a2*(21 - 42*phi) + b2*(15 - 21*phi) +
         gama*(10.5 - 12*phi) + delta*(7.5 - 7.5*phi)
    g3 = 21 - 105*phi - 63*a2*phi - b2*(6 + 42*phi) -
         gama*(7.5 + 30*phi) - delta*(7.5 + 22.5*phi)
    g4 = 28 + 35*phi + 70*phi^2 + a2*(7 - 7*phi + 17.5*phi^2) +
         b2*(4 - 7*phi + 7*phi^2) + gama*(2.75 - 5*phi + 3.5*phi^2) +
         delta*(2 - 3.5*phi + 2*phi^2)
    g5 = 7 + 35*phi - 35*phi^2 + a2*(3.5 + 17.5*phi - 17.5*phi^2) +
         b2*(3 + 10.5*phi - 10.5*phi^2) + gama*(2.75 + 7*phi - 7*phi^2) +
         delta*(2.5 + 5*phi - 5*phi^2)
    g6 = 28 + 35*phi + 70*phi^2 + a2*(21 + 42*phi + 52.5*phi^2) +
         b2*(18 + 42*phi + 42*phi^2) + gama*(16.25 + 40*phi + 35*phi^2) +
         delta*(15 + 37.5*phi + 30*phi^2)

    G = [
        0       g1      -L*g2   0       0       -g1     -L*g3   0;
        -g1     0       0       -L*g2   g1      0       0       -L*g3;
        L*g2    0       0       L^2*g4  -L*g2   0       0       -L^2*g5;
        0       L*g2    -L^2*g4 0       0       -L*g2   L^2*g5  0;
        0       -g1     L*g2    0       0       g1      L*g3    0;
        g1      0       0       L*g2    -g1     0       0       L*g3;
        L*g3    0       0       -L^2*g5 -L*g3   0       0       L^2*g6;
        0       L*g3    L^2*g5  0       0       -L*g3   -L^2*g6 0
    ]

    G = shaft.material.ρ * Ie_l * 2 * G / (210 * L * (1 + phi)^2)

    return G
end

"""
    dof_mapping(shaft::ShaftElement)

Return DOF indices for the shaft element. Each node has 4 DOF: [x, y, α, β]
"""
function dof_mapping(shaft::ShaftElement)
    n = shaft.n
    # Node n and n+1, each with 4 DOF
    return collect((4*n):(4*n+7))
end

"""
    node_positions(shaft::ShaftElement)

Return node indices [n_left, n_right] for the shaft element.
"""
function node_positions(shaft::ShaftElement)
    return [shaft.n, shaft.n + 1]
end

# Display method
function Base.show(io::IO, s::ShaftElement)
    print(io, "ShaftElement(n=$(s.n), L=$(s.L) m, odl=$(s.odl) m, odr=$(s.odr) m, material=$(s.material.name))")
end
