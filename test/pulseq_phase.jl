@testitem "Pulseq RF and receiver phase" tags=[:koma, :pulseq] begin
    adc_samples = 4
    dwell = 20e-6
    rf_step = 1e-6
    gradient = 300_000.0 # Hz/m
    offset = 300.0 # Hz
    position = offset / gradient

    # Independent Pulseq 1.5 input. Each block specifies duration (10 μs ticks), RF, Gz and ADC IDs.
    excitation = (120, 1, 0, 0)
    slice_selection = (120, 1, 1, 0)
    acquisition = (780, 0, 0, 1)
    function shot(;
        blocks=[excitation, acquisition], carrier=0, ramp=0, rf_phase=0,
        center_us=500, magnitude=ones(1000), adc_freq=0, adc_phase=0,
    )
        # Default to a 1 ms, 90° rectangle. Pulseq shape phases are in cycles at sample centers.
        t = ((1:length(magnitude)) .- 0.5) .* rf_step
        rows = ["$i $duration $rf 0 0 $gz $adc 0" for (i, (duration, rf, gz, adc)) in enumerate(blocks)]
        file = IOBuffer("""
            [VERSION]
            major 1
            minor 5
            revision 0

            [DEFINITIONS]
            AdcRasterTime 1e-7
            BlockDurationRaster 1e-5
            GradientRasterTime 1e-5
            RadiofrequencyRasterTime $rf_step

            [BLOCKS]
            $(join(rows, '\n'))

            [RF]
            1 250 1 2 0 $center_us 100 0 0 $carrier $rf_phase e

            [TRAP]
            1 $gradient 100 1000 100 0
            2 $(-gradient) 100 450 100 0

            [ADC]
            1 $adc_samples $(round(Int, dwell * 1e9)) 300 0 0 $adc_freq $adc_phase 0

            [SHAPES]
            shape_id 1
            num_samples $(length(t))
            $(join(magnitude, '\n'))

            shape_id 2
            num_samples $(length(t))
            $(join(mod.(ramp .* t, 1), '\n'))

            """)
        return Sequence(read_seq_data(file; verbose=false))
    end

    params() = Dict{String,Any}(
        "gpu"=>false, "Nthreads"=>1, "precision"=>"f64", "Δt_rf"=>rf_step, "return_type"=>"mat",
    )
    function signal(seq; z=0.0, frequency=0.0, T1=Inf, T2=Inf)
        spin = Phantom(x=[0.0], z=[z], T1=[T1], T2=[T2], Δw=[2π * frequency])
        return vec(simulate(spin, seq, Scanner(); sim_params=params(), verbose=false))
    end

    @testset "Carrier and envelope modulation (#557)" begin
        @testset "RF $f Hz" for f in (-offset, offset)
            carrier = shot(; carrier=f, rf_phase=deg2rad(20))
            envelope = shot(; ramp=f, rf_phase=deg2rad(20))
            @testset "spin $frequency Hz" for frequency in (-offset, offset)
                # The carrier and exp(+i2πft) give the same complex signal. A one-step
                # difference in sampling the rotating axis costs at most flip × phase step.
                difference = signal(carrier; frequency) - signal(envelope; frequency)
                @test maximum(abs, difference) <= (π/2) * 2π * abs(f) * rf_step
            end
        end
    end

    @testset "Slice position under equivalent Pulseq RF encodings" begin
        z = range(-2position, 2position; length=17)
        @testset "$encoding" for encoding in ((; carrier=offset), (; ramp=offset))
            seq = shot(; blocks=[slice_selection], encoding...)
            @testset "freq_in_phase=$fold" for fold in (false, true)
                sim_params = params()
                sim_params["freq_in_phase"] = fold
                profile = simulate_slice_profile(seq; z, sim_params, verbose=false)
                # Both encodings must excite the signed location f / (γGz).
                @test z[argmax(abs.(profile.xy))] ≈ position
            end
        end
    end

    @testset "RF phase at an asymmetric pulse's center (#993)" begin
        center_us = 370
        center = center_us * 1e-6
        magnitude = range(0.2, 1.0; length=1000)
        seq = shot(; carrier=offset, rf_phase=-2π * offset * center, center_us, magnitude)
        # The carrier reaches the positive real axis at the specified center after the RF delay.
        @test seq.RF[1].delay + seq.RF[1].center ≈ 100e-6 + center
        @test cis(seq.RF[1].ϕ) ≈ 1

        # Native samples span the first through last raster midpoints.
        native = Sequence()
        duration = (length(magnitude) - 1) * rf_step
        rf = RF(250 / γ .* magnitude, duration, offset, 100e-6 + rf_step/2; center=center - rf_step/2)
        @addblock native += (rf, Duration(1.2e-3))
        event = mktempdir() do dir
            path = joinpath(dir, "phase.seq")
            write_seq(native, path; verbose=false)
            only(values(read_seq_data(path; verbose=false).libraries.rf_library))
        end
        # Check the serialized carrier at the same physical center before Koma RF decoding.
        @test event.center ≈ center && event.freq ≈ offset
        @test cis(event.phase + 2π * event.freq * event.center) ≈ 1
    end

    @testset "Balanced slice translation (#657)" begin
        # Each flanking trapezoid cancels half the slice gradient area, including ramps.
        rephaser = (65, 0, 2, 0)
        blocks = repeat([rephaser, slice_selection, rephaser, (650, 0, 0, 1)], 16)
        function train(z, carrier)
            return signal(shot(; blocks, carrier); z, T1=1.0, T2=0.05)
        end
        reference = train(0.0, 0.0)
        shifted = train(position, offset)
        # One global phase can rotate the train. A residual phase per TR changes the response.
        @test shifted .* cis(angle(reference[1] / shifted[1])) ≈ reference
    end

    @testset "Common and independent RF and receiver phases (#311)" begin
        phase = deg2rad(37)
        reference = signal(shot())
        tx = signal(shot(; rf_phase=phase)) ./ reference
        rx = signal(shot(; adc_phase=phase)) ./ reference
        # Independent rotations are equal and opposite in either common phase convention.
        @test abs.(tx) ≈ ones(adc_samples)
        @test real.(tx) ≈ fill(cos(phase), adc_samples)
        # Each receiver compensation factor rounds once to ComplexF32.
        @test tx ≈ conj.(rx) rtol=eps(Float32)
        @test signal(shot(; rf_phase=phase, adc_phase=phase)) ≈ reference rtol=eps(Float32)
    end

    @testset "Receiver frequency on a readout plateau (#571, #815)" begin
        blocks = [excitation, (120, 0, 1, 1)]
        function increments(adc_freq)
            s = signal(shot(; blocks, adc_freq); z=position)
            return s[2:end] ./ s[1:end-1]
        end
        # Ratios isolate the slope from the ADC time origin. Two ComplexF32 weights enter each ratio.
        @test increments(0) ≈ fill(cis(-2π * offset * dwell), adc_samples - 1)
        @test increments(offset) ≈ ones(adc_samples - 1) rtol=2eps(Float32)
    end
end
