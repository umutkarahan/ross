"""
    materials.jl

Material properties for rotor elements.
"""

"""
    Material

Material properties for shaft and disk elements.

# Fields
- `name::String`: Material name
- `ρ::Float64`: Density [kg/m³]
- `E::Float64`: Young's modulus [Pa]
- `G::Float64`: Shear modulus [Pa]
- `ν::Float64`: Poisson's ratio (optional, calculated from E and G if not provided)

# Example
```julia
steel = Material(name="Steel", ρ=7850.0, E=211e9, G=81.2e9)
aluminum = Material(name="Aluminum", ρ=2700.0, E=69e9, G=26e9)
```
"""
struct Material
    name::String
    ρ::Float64  # Density [kg/m³]
    E::Float64  # Young's modulus [Pa]
    G::Float64  # Shear modulus [Pa]
    ν::Float64  # Poisson's ratio

    function Material(; name::String, ρ::Float64, E::Float64, G::Float64, ν::Union{Float64,Nothing}=nothing)
        # Calculate Poisson's ratio if not provided: ν = E/(2G) - 1
        if isnothing(ν)
            ν_calc = E / (2 * G) - 1
        else
            ν_calc = ν
        end
        new(name, ρ, E, G, ν_calc)
    end
end

# Built-in material: Steel
"""
    steel

Standard steel material with typical properties:
- Density: 7850 kg/m³
- Young's modulus: 211 GPa
- Shear modulus: 81.2 GPa
- Poisson's ratio: 0.3
"""
const steel = Material(
    name = "Steel",
    ρ = 7850.0,
    E = 211e9,
    G = 81.2e9,
    ν = 0.3
)

"""
    save_material(material::Material, filepath::String)

Save material properties to a TOML file.

# Arguments
- `material::Material`: Material to save
- `filepath::String`: Path to output TOML file

# Example
```julia
save_material(steel, "steel.toml")
```
"""
function save_material(material::Material, filepath::String)
    dict = Dict(
        "name" => material.name,
        "density" => material.ρ,
        "youngs_modulus" => material.E,
        "shear_modulus" => material.G,
        "poisson_ratio" => material.ν
    )
    open(filepath, "w") do io
        TOML.print(io, Dict("material" => dict))
    end
end

"""
    load_material(filepath::String)

Load material properties from a TOML file.

# Arguments
- `filepath::String`: Path to TOML file

# Returns
- `Material`: Loaded material

# Example
```julia
mat = load_material("steel.toml")
```
"""
function load_material(filepath::String)
    data = TOML.parsefile(filepath)
    mat_data = data["material"]
    return Material(
        name = mat_data["name"],
        ρ = mat_data["density"],
        E = mat_data["youngs_modulus"],
        G = mat_data["shear_modulus"],
        ν = mat_data["poisson_ratio"]
    )
end

# Display method
function Base.show(io::IO, m::Material)
    print(io, "Material(name=\"$(m.name)\", ρ=$(m.ρ) kg/m³, E=$(m.E/1e9) GPa, G=$(m.G/1e9) GPa, ν=$(m.ν))")
end
