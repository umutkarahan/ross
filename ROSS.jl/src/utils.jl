"""
    utils.jl

Utility functions for ROSS.jl
"""

"""
    rad2rpm(ω::Float64)

Convert angular velocity from rad/s to RPM.

# Arguments
- `ω::Float64`: Angular velocity [rad/s]

# Returns
- `Float64`: Angular velocity [RPM]
"""
function rad2rpm(ω::Float64)
    return ω * 60 / (2π)
end

"""
    rpm2rad(rpm::Float64)

Convert angular velocity from RPM to rad/s.

# Arguments
- `rpm::Float64`: Angular velocity [RPM]

# Returns
- `Float64`: Angular velocity [rad/s]
"""
function rpm2rad(rpm::Float64)
    return rpm * 2π / 60
end

"""
    hz2rad(f::Float64)

Convert frequency from Hz to rad/s.

# Arguments
- `f::Float64`: Frequency [Hz]

# Returns
- `Float64`: Angular frequency [rad/s]
"""
function hz2rad(f::Float64)
    return f * 2π
end

"""
    rad2hz(ω::Float64)

Convert angular frequency from rad/s to Hz.

# Arguments
- `ω::Float64`: Angular frequency [rad/s]

# Returns
- `Float64`: Frequency [Hz]
"""
function rad2hz(ω::Float64)
    return ω / (2π)
end
