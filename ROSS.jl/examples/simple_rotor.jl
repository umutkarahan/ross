"""
    simple_rotor.jl

Simple rotor example demonstrating basic ROSS.jl functionality.
"""

using ROSS

# Create material
steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)

# Create shaft elements (connecting nodes 0-1 and 1-2)
shaft1 = ShaftElement(L=0.5, idl=0.0, odl=0.1, material=steel, n=0)
shaft2 = ShaftElement(L=0.5, idl=0.0, odl=0.1, material=steel, n=1)

# Create disk at middle node
disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)

# Create bearings at ends
bearing0 = BearingElement(n=0, kxx=1e6, kyy=8e5, cxx=200.0, cyy=150.0)
bearing2 = BearingElement(n=2, kxx=1e6, kyy=8e5, cxx=200.0, cyy=150.0)

# Assemble rotor
rotor = Rotor(
    shaft_elements=[shaft1, shaft2],
    disk_elements=[disk],
    bearing_elements=[bearing0, bearing2]
)

println("Rotor created: ", rotor)
println()

# Modal analysis at zero speed
println("=== Modal Analysis at 0 rad/s ===")
modal_0 = run_modal(rotor, speed=0.0, num_modes=8)
summary(stdout, modal_0)
println()

# Modal analysis at 500 rad/s
println("=== Modal Analysis at 500 rad/s ===")
modal_500 = run_modal(rotor, speed=500.0, num_modes=8)
summary(stdout, modal_500)
println()

# Campbell diagram
println("=== Campbell Diagram ===")
speed_range = 0.0:50.0:1000.0
campbell = run_campbell(rotor, speed_range=speed_range, num_modes=8)
summary(stdout, campbell)
println()

# Critical speeds
println("=== Critical Speeds ===")
critical = run_critical_speed(rotor, speed_range=speed_range, num_modes=8)
summary(stdout, critical)
println()

# Static analysis
println("=== Static Deflection ===")
static_result = run_static(rotor)
println("Maximum deflection: ", maximum(abs.(static_result.displacements)), " m")
println()

# Plot Campbell diagram (requires Plots.jl)
try
    using Plots
    p = plot_campbell(campbell)
    savefig(p, "campbell_diagram.png")
    println("Campbell diagram saved to campbell_diagram.png")
catch e
    println("Plotting requires Plots.jl package. Install with: using Pkg; Pkg.add(\"Plots\")")
end

println("\n=== Example completed successfully! ===")
