# ROSS.jl - Rotordynamic Open Source Software

A Julia implementation of the ROSS (Rotordynamic Open Source Software) library for rotordynamic analysis of rotating machinery.

## Overview

ROSS.jl is a comprehensive rotordynamics library that enables modeling and analysis of rotating machinery such as turbines, compressors, and other industrial rotating equipment. This is a Julia rewrite of the original Python ROSS library, designed to leverage Julia's high performance and expressive syntax.

## Features

- **Finite Element Method (FEM)** modeling using Timoshenko beam theory
- **Shaft elements** with shear effects, rotary inertia, and gyroscopic effects
- **Disk elements** for rigid bodies (impellers, turbine wheels, etc.)
- **Bearing elements** with frequency-dependent stiffness and damping coefficients
- **Point mass elements** for additional masses
- **Modal analysis** - eigenvalues, eigenvectors, natural frequencies
- **Campbell diagrams** - frequency vs. rotational speed
- **Critical speed** calculation
- **Static deflection** analysis under gravity

## Installation

```julia
# Clone the repository
# Navigate to the ROSS.jl directory
# Activate the package
using Pkg
Pkg.activate(".")
Pkg.instantiate()

# Load the package
using ROSS
```

## Quick Start

```julia
using ROSS

# Create material
steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)

# Create shaft elements
shaft = ShaftElement(L=0.5, idl=0.05, odl=0.1, material=steel, n=0)

# Create disk
disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)

# Create bearings
bearing0 = BearingElement(n=0, kxx=1e6, cxx=200.0)
bearing1 = BearingElement(n=2, kxx=1e6, cxx=200.0)

# Assemble rotor
rotor = Rotor(
    shaft_elements=[shaft],
    disk_elements=[disk],
    bearing_elements=[bearing0, bearing1]
)

# Run modal analysis
modal = run_modal(rotor, speed=0.0)
summary(stdout, modal)

# Generate Campbell diagram
campbell = run_campbell(rotor, speed_range=0.0:50.0:1000.0)

# Find critical speeds
critical = run_critical_speed(rotor, speed_range=0.0:50.0:1000.0)
summary(stdout, critical)
```

## Core Components

### Materials
Define material properties for shaft and disk elements:
```julia
steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9, ν=0.3)
```

### Shaft Elements
Model shaft segments using Timoshenko beam theory:
```julia
shaft = ShaftElement(
    L=0.5,              # Length [m]
    idl=0.05,           # Inner diameter left [m]
    odl=0.1,            # Outer diameter left [m]
    material=steel,
    n=0,                # Node index
    shear_effects=true,
    rotary_inertia=true,
    gyroscopic=true
)
```

### Disk Elements
Represent rigid disks:
```julia
disk = DiskElement(
    n=1,                # Node index
    m=30.0,             # Mass [kg]
    Id=0.2,             # Diametral inertia [kg⋅m²]
    Ip=0.3              # Polar inertia [kg⋅m²]
)
```

### Bearing Elements
Define bearings with optional frequency-dependent coefficients:
```julia
# Constant coefficients
bearing = BearingElement(n=0, kxx=1e6, cxx=200.0)

# Frequency-dependent coefficients
ω = 0.0:10.0:200.0
kxx_array = 1e6 .+ 1e3 .* ω
bearing = BearingElement(
    n=0,
    kxx=kxx_array,
    cxx=200.0,
    frequency=ω
)
```

## Analysis Types

### Modal Analysis
Compute natural frequencies and mode shapes:
```julia
modal = run_modal(rotor, speed=500.0, num_modes=12)
```

### Campbell Diagram
Analyze frequency vs. speed:
```julia
campbell = run_campbell(rotor, speed_range=0.0:50.0:1000.0, num_modes=12)
plot_campbell(campbell)  # Requires Plots.jl
```

### Critical Speeds
Identify resonant speeds:
```julia
critical = run_critical_speed(rotor, speed_range=0.0:50.0:2000.0)
```

### Static Analysis
Compute static deflection under gravity:
```julia
static_result = run_static(rotor)
```

## Theory

ROSS.jl implements classical rotordynamics theory:

### Equation of Motion
The rotor system is governed by:
```
M·ü + (C - Ω·G)·u̇ + K·u = F(t)
```

Where:
- `M` = Mass matrix
- `C` = Damping matrix
- `G` = Gyroscopic matrix
- `K` = Stiffness matrix
- `Ω` = Rotational speed
- `u` = Displacement vector
- `F(t)` = External forces

### Timoshenko Beam Theory
Shaft elements use Timoshenko beam theory which includes:
- Shear deformation effects
- Rotary inertia effects
- Gyroscopic moments

### State Space Formulation
For eigenvalue analysis, the system is converted to state space:
```
[C   M] [u̇]     [-(K-Ω·G)  0] [u]
[M   0] [ü]  =  [   0      M] [u̇]
```

## Examples

See the `examples/` directory for:
- `simple_rotor.jl` - Basic rotor analysis
- More examples coming soon!

## Comparison with Python ROSS

This Julia implementation provides:
- ✅ Core rotordynamics functionality
- ✅ Timoshenko beam elements
- ✅ Frequency-dependent bearing coefficients
- ✅ Modal and Campbell diagram analysis
- ✅ Critical speed identification
- 🚧 Advanced features (fluid flow, stochastic analysis) - future work

## Dependencies

- LinearAlgebra (stdlib)
- SparseArrays (stdlib)
- Statistics (stdlib)
- Plots.jl (optional, for visualization)
- Interpolations.jl (for frequency-dependent coefficients)
- DataFrames.jl (for results tables)
- TOML (stdlib, for material/element I/O)

## Performance

Julia's JIT compilation provides excellent performance, especially for:
- Large rotor models (many elements)
- Parametric studies (many analysis runs)
- Campbell diagrams (sweep over many speeds)

## Contributing

Contributions are welcome! Areas for improvement:
- Additional element types
- Fluid-film bearing models
- Time integration for transient analysis
- Unbalance response analysis
- API standard analysis reports
- Advanced visualization

## License

This package is inspired by the Python ROSS library. Please refer to the original ROSS project for licensing information.

## References

- Original Python ROSS: https://github.com/ross-rotordynamics/ross
- Friswell, M. I., et al. "Dynamics of Rotating Machines." Cambridge University Press, 2010.
- Genta, G. "Dynamics of Rotating Systems." Springer, 2005.

## Contact

For questions and issues, please open an issue on the repository.
