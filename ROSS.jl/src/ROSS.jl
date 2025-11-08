"""
    ROSS.jl - Rotordynamic Open Source Software

A Julia package for rotordynamic analysis of rotating machinery.
Rewritten from the Python ROSS library.

Main features:
- Finite Element Method (FEM) modeling using Timoshenko beam theory
- Modal analysis, Campbell diagrams, critical speeds
- Unbalance response and forced vibration analysis
- Frequency-dependent bearing coefficients
- Interactive visualization

# Example
```julia
using ROSS

# Create material
steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)

# Create shaft element
shaft = ShaftElement(L=0.5, idl=0.05, odl=0.1, material=steel, n=0)

# Create disk
disk = DiskElement(n=1, m=30.0, Id=0.2, Ip=0.3)

# Create bearings
bearing0 = BearingElement(n=0, kxx=1e6, cxx=200.0)
bearing1 = BearingElement(n=2, kxx=1e6, cxx=200.0)

# Assemble rotor
rotor = Rotor(shaft_elements=[shaft], disk_elements=[disk],
              bearing_elements=[bearing0, bearing1])

# Run modal analysis
modal = run_modal(rotor, speed=0.0)
```
"""
module ROSS

using LinearAlgebra
using SparseArrays
using Statistics
using Interpolations
using TOML
using DataFrames

# Export types
export Material, steel
export Element
export ShaftElement
export DiskElement
export BearingElement, SealElement
export PointMass
export Rotor

# Export analysis functions
export run_modal, run_campbell, run_critical_speed
export run_unbalance_response, run_freq_response
export run_static

# Export results types
export ModalResults, CampbellResults, CriticalSpeedResults
export UnbalanceResponseResults, FrequencyResponseResults
export StaticResults

# Include source files
include("materials.jl")
include("element.jl")
include("shaft_element.jl")
include("disk_element.jl")
include("bearing_seal_element.jl")
include("point_mass.jl")
include("rotor_assembly.jl")
include("results.jl")
include("utils.jl")

end # module
