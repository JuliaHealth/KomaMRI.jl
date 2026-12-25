"""
    FirstLastFillMethod

Supertype of the rules that [`fix_first_last_grads!`](@ref) uses to fill in the first and
last samples of a gradient.
"""
abstract type FirstLastFillMethod end

"""
    PulseqFirstLastFill()

[`FirstLastFillMethod`](@ref) that follows the Pulseq convention: an arbitrary gradient
starts where the previous gradient on the same axis ended, and its last sample is recovered
from the stored waveform. An empty axis, a delayed gradient, and a trapezoidal gradient
restart it at zero.
"""
struct PulseqFirstLastFill <: FirstLastFillMethod end

"""
    fix_first_last_grads!(seq::Sequence, fill_method::FirstLastFillMethod = PulseqFirstLastFill())

Fills in the first and last samples of the gradients in `seq`, which Pulseq stores outside
the waveform of arbitrary gradients.

# Arguments
- `seq`: (`::Sequence`) sequence whose gradients are updated in place
- `fill_method`: (`::FirstLastFillMethod`, `=PulseqFirstLastFill()`) rule used to infer the missing samples

# Returns
- `seq`: (`::Sequence`) the same sequence, with the gradients updated

# Notes:
- This function "replicates" the following MATLAB code:
https://github.com/pulseq/pulseq/blob/v1.5.1/matlab/%2Bmr/%40Sequence/read.m#L325-L413
- A gradient only carries its last sample to the next block when it runs until the end of
  its own block. An empty axis, a delayed gradient, and a trapezoidal gradient all break
  that continuity.
- The first and last samples already stored in the gradients are recomputed, not preserved,
  so this is meant for sequences that were built in Julia and not read from a v1.5 file.
"""
function fix_first_last_grads!(seq::Sequence, fill_method::FirstLastFillMethod = PulseqFirstLastFill())
    grad_prev_last = zeros(3)
    for iB in axes(seq.GR, 2)
        block_duration = seq.DUR[iB]
        for iG in eachindex(grad_prev_last)
            grad = seq.GR[iG, iB]
            if !is_on(grad)
                # A block without a gradient on this axis breaks the continuity
                grad_prev_last[iG] = 0.0
                continue
            end
            grad_prev_last[iG] = fix_grad_first_last!(grad, grad_prev_last[iG], block_duration, fill_method)
        end
    end
    return seq
end

fix_grad_first_last!(::TrapezoidalGrad, grad_prev_last, block_duration, ::PulseqFirstLastFill) = 0.0

function fix_grad_first_last!(grad::UniformlySampledGrad, grad_prev_last, block_duration, ::PulseqFirstLastFill)
    grad.first = grad.delay > 0 ? 0.0 : grad_prev_last
    grad.last = pulseq_last_sample(grad.A, grad.first)
    return pulseq_next_grad_prev_last(grad, block_duration)
end

function fix_grad_first_last!(grad::TimeShapedGrad, grad_prev_last, block_duration, ::PulseqFirstLastFill)
    grad.first = grad.delay > 0 ? 0.0 : grad_prev_last
    grad.last = last(grad.A)
    return pulseq_next_grad_prev_last(grad, block_duration)
end

# Value that the next block continues from.
pulseq_next_grad_prev_last(grad, block_duration) =
    dur(grad) + eps(Float64) < block_duration ? 0.0 : grad.last

"""
    last = pulseq_last_sample(waveform, first)

Recovers the last sample of an arbitrary gradient from its `waveform`, which starts at
`first`.
"""
function pulseq_last_sample(waveform, first)
    last = first
    for sample in waveform
        last = 2 * sample - last
    end
    return last
end
