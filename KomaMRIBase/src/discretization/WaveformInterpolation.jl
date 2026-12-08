# ===========================================================================
# 2. Waveform Evaluation
# ===========================================================================
#
# Evaluate sampled RF, gradient, frequency, or ADC gate waveforms on a chosen
# sampling grid.

function linear_interpolate_samples(samples, t; default=zero(eltype(samples.A)), interpolate=true)
    out = similar(samples.A, typeof(default), length(t))
    (isempty(samples.t) || isempty(samples.A)) && return fill!(out, default)
    last_sample = min(lastindex(samples.t), lastindex(samples.A))
    sample = firstindex(samples.t)
    i = firstindex(t)
    while i <= lastindex(t)
        ti = t[i]
        j = i
        while j < lastindex(t) && t[j + 1] == ti
            j += 1
        end
        while sample <= last_sample && samples.t[sample] < ti
            sample += 1
        end
        if sample <= last_sample && samples.t[sample] == ti
            sample_end = sample
            while sample_end < last_sample && samples.t[sample_end + 1] == ti
                sample_end += 1
            end
            for k in i:j
                l = interpolate ? min(sample + k - i, sample_end) : sample_end - (j - k)
                out[k] = l >= sample ? samples.A[l] : default
            end
            sample = sample_end + 1
        else
            value = default
            if interpolate && ti >= first(samples.t) && sample <= last_sample
                lo_time, hi_time = samples.t[sample - 1], samples.t[sample]
                w = (ti - lo_time) / (hi_time - lo_time)
                lo = samples.A[sample - 1]
                value = lo + (samples.A[sample] - lo) * w
            end
            for k in i:j
                out[k] = value
            end
        end
        i = j + 1
    end
    return out
end
