"""
    results.jl

Result structures for various analyses.
"""

using Printf

"""
    ModalResults

Results from modal analysis.

# Fields
- `speed::Float64`: Rotational speed [rad/s]
- `eigenvalues::Vector{ComplexF64}`: Complex eigenvalues
- `eigenvectors::Matrix{ComplexF64}`: Mode shapes
- `natural_frequencies::Vector{Float64}`: Natural frequencies [rad/s]
- `damping_ratios::Vector{Float64}`: Modal damping ratios
"""
struct ModalResults
    speed::Float64
    eigenvalues::Vector{ComplexF64}
    eigenvectors::Matrix{ComplexF64}
    natural_frequencies::Vector{Float64}
    damping_ratios::Vector{Float64}
end

"""
    CampbellResults

Results from Campbell diagram analysis.

# Fields
- `speeds::Vector{Float64}`: Rotational speeds [rad/s]
- `frequencies::Matrix{Float64}`: Natural frequencies at each speed (speeds × modes)
- `damping_ratios::Matrix{Float64}`: Damping ratios at each speed
"""
struct CampbellResults
    speeds::Vector{Float64}
    frequencies::Matrix{Float64}
    damping_ratios::Matrix{Float64}
end

"""
    CriticalSpeedResults

Results from critical speed analysis.

# Fields
- `critical_speeds::Vector{Float64}`: Critical speeds [rad/s]
"""
struct CriticalSpeedResults
    critical_speeds::Vector{Float64}
end

"""
    StaticResults

Results from static analysis.

# Fields
- `displacements::Vector{Float64}`: Static displacements
- `forces::Vector{Float64}`: Applied forces
"""
struct StaticResults
    displacements::Vector{Float64}
    forces::Vector{Float64}
end

"""
    UnbalanceResponseResults

Results from unbalance response analysis.

# Fields
- `speed::Float64`: Rotational speed [rad/s]
- `frequency::Float64`: Excitation frequency [rad/s]
- `displacements::Vector{ComplexF64}`: Complex displacements
- `forces::Vector{ComplexF64}`: Unbalance forces
"""
struct UnbalanceResponseResults
    speed::Float64
    frequency::Float64
    displacements::Vector{ComplexF64}
    forces::Vector{ComplexF64}
end

"""
    FrequencyResponseResults

Results from frequency response analysis.

# Fields
- `frequencies::Vector{Float64}`: Excitation frequencies [rad/s]
- `responses::Vector{Vector{ComplexF64}}`: Response at each frequency
- `speed::Float64`: Rotational speed [rad/s]
"""
struct FrequencyResponseResults
    frequencies::Vector{Float64}
    responses::Vector{Vector{ComplexF64}}
    speed::Float64
end

# Display methods
function Base.show(io::IO, r::ModalResults)
    print(io, "ModalResults(speed=$(r.speed) rad/s, $(length(r.natural_frequencies)) modes)")
end

function Base.show(io::IO, r::CampbellResults)
    print(io, "CampbellResults($(length(r.speeds)) speeds, $(size(r.frequencies, 2)) modes)")
end

function Base.show(io::IO, r::CriticalSpeedResults)
    print(io, "CriticalSpeedResults($(length(r.critical_speeds)) critical speeds)")
end

function Base.show(io::IO, r::StaticResults)
    max_disp = maximum(abs.(r.displacements))
    print(io, "StaticResults(max displacement=$(max_disp) m)")
end

"""
    plot_campbell(results::CampbellResults; kwargs...)

Plot Campbell diagram showing natural frequencies vs. rotational speed.

# Arguments
- `results::CampbellResults`: Campbell diagram results
- `kwargs...`: Additional plotting options for Plots.jl

# Returns
- Plot object
"""
function plot_campbell(results::CampbellResults; kwargs...)
    using Plots

    p = plot(xlabel="Speed (rad/s)", ylabel="Frequency (rad/s)",
             title="Campbell Diagram", legend=false; kwargs...)

    # Plot each mode
    for mode in 1:size(results.frequencies, 2)
        plot!(p, results.speeds, results.frequencies[:, mode],
              linewidth=2, label="Mode $mode")
    end

    # Plot 1X line (synchronous)
    plot!(p, results.speeds, results.speeds,
          linestyle=:dash, linewidth=2, color=:black, label="1X")

    return p
end

"""
    plot_mode_shape(results::ModalResults, mode::Int; kwargs...)

Plot mode shape for a specific mode.

# Arguments
- `results::ModalResults`: Modal analysis results
- `mode::Int`: Mode number to plot
- `kwargs...`: Additional plotting options

# Returns
- Plot object
"""
function plot_mode_shape(results::ModalResults, mode::Int; kwargs...)
    using Plots

    # Extract mode shape (first half of state vector is displacements)
    n = div(length(results.eigenvectors[:, mode]), 2)
    mode_shape = results.eigenvectors[1:n, mode]

    # Extract x and y displacements
    x_disp = real.(mode_shape[1:4:end])
    y_disp = real.(mode_shape[2:4:end])

    nodes = 0:(length(x_disp)-1)

    p = plot(xlabel="Node", ylabel="Displacement",
             title="Mode $(mode): $(round(results.natural_frequencies[mode], digits=2)) rad/s";
             kwargs...)

    plot!(p, nodes, x_disp, marker=:circle, label="X displacement", linewidth=2)
    plot!(p, nodes, y_disp, marker=:square, label="Y displacement", linewidth=2)

    return p
end

"""
    summary(results::ModalResults)

Print summary of modal analysis results.
"""
function Base.summary(io::IO, results::ModalResults)
    println(io, "Modal Analysis Results")
    println(io, "=====================")
    println(io, "Rotational Speed: $(results.speed) rad/s")
    println(io, "\nMode  Frequency (rad/s)  Frequency (Hz)  Damping Ratio")
    println(io, "----  -----------------  --------------  -------------")

    for i in 1:length(results.natural_frequencies)
        freq_rad = results.natural_frequencies[i]
        freq_hz = freq_rad / (2π)
        damp = results.damping_ratios[i]
        @printf(io, "%3d   %12.4f       %12.4f     %10.6f\n", i, freq_rad, freq_hz, damp)
    end
end

function Base.summary(io::IO, results::CampbellResults)
    println(io, "Campbell Diagram Results")
    println(io, "=======================")
    println(io, "Speed Range: $(minimum(results.speeds)) - $(maximum(results.speeds)) rad/s")
    println(io, "Number of Speeds: $(length(results.speeds))")
    println(io, "Number of Modes: $(size(results.frequencies, 2))")
end

function Base.summary(io::IO, results::CriticalSpeedResults)
    println(io, "Critical Speed Results")
    println(io, "=====================")

    if isempty(results.critical_speeds)
        println(io, "No critical speeds found in the specified range.")
    else
        println(io, "\n  Critical Speed (rad/s)  Critical Speed (RPM)")
        println(io, "  ---------------------  --------------------")
        for cs in results.critical_speeds
            rpm = cs * 60 / (2π)
            @printf(io, "        %12.4f          %12.2f\n", cs, rpm)
        end
    end
end
