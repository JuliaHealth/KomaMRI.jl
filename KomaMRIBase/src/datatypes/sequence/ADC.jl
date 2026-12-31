"""
    adc = ADC(N, T)
    adc = ADC(N, T, delay)
    adc = ADC(N, T, delay, Δf, ϕ)

The ADC struct represents the Analog to Digital Converter (ADC) of a sequence event.

# Arguments
- `N`: (`::Int64`) number of acquired samples
- `T`: (`::Float64`, [`s`]) duration to acquire the samples
- `delay`: (`::Float64`, [`s`]) delay time to start the acquisition
- `Δf`: (`::Float64`, [`Hz`]) delta frequency. It is meant to compensate RF pulse phases
- `ϕ`: (`::Float64`, `[rad]`) phase. It is meant to compensate RF pulse phases

# Returns
- `adc`: (`::ADC`) ADC struct

# Examples
```julia-repl
julia> adc = ADC(16, 1, 0.1)

julia> seq = Sequence(); @addblock seq += adc; plot_seq(seq)
```
"""
mutable struct ADC
    N::Int64
    T::Float64
    delay::Float64
    Δf::Float64
    ϕ::Float64
    function ADC(N, T, delay, Δf, ϕ)
        T < 0 || delay < 0 ? error("ADC timings must be positive.") : new(N, T, delay, Δf, ϕ)
    end
    function ADC(N, T, delay)
		T < 0 || delay < 0 ? error("ADC timings must be positive.") : new(N, T, delay, 0, 0)
    end
    function ADC(N, T)
		T < 0 ? error("ADC timings must be positive.") : new(N, T, 0, 0, 0)
    end
end

function adc_from_pulseq(num, dwell, delay, freq, phase)
    span = num == 1 ? dwell : (num - 1) * dwell
    return ADC(num, span, delay + dwell / 2, freq, -phase)
end

# ADC comparison
field_isapprox(adc1::ADC, adc2::ADC; kwargs...) = isapprox(adc1, adc2; kwargs...)
Base.isapprox(adc1::ADC, adc2::ADC; kwargs...) =
    field_isapprox(adc1.N, adc2.N; kwargs...) &&
    field_isapprox(adc1.T, adc2.T; kwargs...) &&
    field_isapprox(adc1.delay, adc2.delay; kwargs...) &&
    field_isapprox(adc1.Δf, adc2.Δf; kwargs...) &&
    phase_isapprox(adc1.ϕ, adc2.ϕ; kwargs...)
Base.copy(adc::ADC) = ADC(_deepcopy_fields(adc)...)
*(α::Number, adc::ADC) = is_on(adc) ? ADC(adc.N, adc.T, adc.delay, adc.Δf, mod(adc.ϕ + angle(α), 2π)) : copy(adc)
*(adc::ADC, α::Number) = α * adc

"""
    y = getproperty(x::Vector{ADC}, f::Symbol)

Overloads Base.getproperty(). It is meant to access properties of the ADC vector `x`
directly without the need to iterate elementwise.

# Arguments
- `x`: (`::Vector{ADC}`) vector of ADC structs
- `f`: (`::Symbol`, opts: [`:N`, `:T`, `:delay`, `:Δf`, `:ϕ`, `:dur`]) input symbol that
    represents a property of the ADC structs

# Returns
- `y`: (`::Vector{Any}`) vector with the property defined by the `f` for all elements of
    the ADC vector `x`
"""
getproperty(x::AbstractVector{<:ADC}, f::Symbol) = begin
    if f == :dur
        dur.(x)
    elseif f in fieldnames(ADC)
        getfield.(x, f)
    else
        getfield(x, f)
    end
end

"""
    times = get_adc_sampling_times(seq)

Returns an array of times when the samples of the sequence `seq` are acquired.

# Arguments
- `seq`: (`::Sequence`) sequence struct

# Returns
- `times`: (`::Vector{Float64}`, `[s]`) time array when samples are acquired
"""
function get_adc_sampling_times(seq)
    T0 = get_block_start_times(seq)
    t = zeros(Float64, sum(seq.ADC.N))
    idx = 1
    for i = 1:length(seq)
        adc = seq.ADC[i]
        if is_ADC_on(adc)
            N = adc.N
            t[idx:idx+N-1] .= times(adc) .+ T0[i]
            idx += N
        end
    end
    return t
end

"""
    comp = get_adc_phase_compensation(seq)

Return the complex factors applied to the acquired signal after simulation.
For sample ``n=0,\\ldots,N-1`` within each ADC window, multiply by
``\\exp[i(2\\pi \\Delta f (n+1/2)\\,\\mathrm{dwell} - \\varphi)]``.
Positive frequency compensates negative spin precession in `Mx + iMy`.

# Arguments
- `seq`: (`::Sequence`) sequence struct

# Returns
- `comp`: (`::Vector{ComplexF32}`) one unit phasor per sample
"""
function get_adc_phase_compensation(seq)
    phase = Vector{ComplexF32}(undef, sum(adc -> adc.N, seq.ADC; init=0))
    start = 1
    for adc in seq.ADC
        is_ADC_on(adc) || continue
        samples = view(phase, start:(start + adc.N - 1))
        if iszero(adc.Δf)
            fill!(samples, cis(-adc.ϕ))
        else
            step = 2π * adc.Δf * dwell(adc)
            for n in eachindex(samples)
                samples[n] = cis((n - 0.5) * step - adc.ϕ)
            end
        end
        start += adc.N
    end
    return phase
end

dur(adc::ADC) = adc.delay + adc.T
