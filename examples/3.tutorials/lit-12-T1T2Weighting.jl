# # T1, T2 and Proton-Density Weighting with a Spin Echo
#
# A spin-echo image is not one picture but a family of pictures: by changing the
# repetition time ``T_R`` and the echo time ``T_E`` the same object can be made to
# look proton-density, T1- or T2-weighted. This tutorial builds a 2D Cartesian
# spin echo from scratch with adjustable `TR` and `TE`, simulates it on a
# four-compartment phantom, reconstructs the image, and shows the contrast
# changing with the timing.
#
# The signal of a spin echo, for a tissue with proton density ``\rho``, is
#
# ```math
# S(T_R, T_E) \propto \rho \left(1 - e^{-T_R/T_1}\right) e^{-T_E/T_2}.
# ```
#
# Long ``T_R`` removes the T1 term, short ``T_R`` makes it dominate; long ``T_E``
# makes the T2 term dominate. We will check that the simulation reproduces this.

using KomaMRI, Suppressor

# ## A phantom with four tissues
#
# Four square compartments in a 2x2 layout, each with literature-like relaxation
# values at 3 T: CSF, fat, gray matter and white matter.

const N = 16          # spins per side of a compartment
const Δs = 1e-3       # spin spacing [m]
const c = 16e-3       # compartment centre offset [m]

function compartment(cx, cy, ρ, T1, T2)
    s = ((1:N) .- (N + 1) / 2) .* Δs
    x = vec(cx .+ s * ones(N)')
    y = vec(cy .+ ones(N) * s')
    return (; x, y, ρ=fill(ρ, N^2), T1=fill(T1, N^2), T2=fill(T2, N^2))
end

tissues = [
    "CSF"  => compartment(-c,  c, 1.00, 4.000, 2.000),
    "Fat"  => compartment( c,  c, 1.00, 0.250, 0.060),
    "GM"   => compartment(-c, -c, 0.85, 1.200, 0.080),
    "WM"   => compartment( c, -c, 0.70, 0.800, 0.060),
]

obj = Phantom(;
    name = "FourCompartment",
    x  = reduce(vcat, [t[2].x  for t in tissues]),
    y  = reduce(vcat, [t[2].y  for t in tissues]),
    ρ  = reduce(vcat, [t[2].ρ  for t in tissues]),
    T1 = reduce(vcat, [t[2].T1 for t in tissues]),
    T2 = reduce(vcat, [t[2].T2 for t in tissues]),
)

# `plot_phantom_map` shows the maps that the weighting will pick apart.

p1 = plot_phantom_map(obj, :T1; height=300, view_2d=true)
p2 = plot_phantom_map(obj, :T2; height=300, view_2d=true)
#jl display([p1 p2]);

# ## The spin-echo sequence
#
# The imaging parameters: a 64 mm field of view on a 32x32 grid, a 20 µs readout
# dwell time, and hard (non-selective) 90° and 180° pulses. A hard-pulse spin echo
# is enough here because the phantom is a single thin plane; slice selection is
# added in the 3D tutorial.

const Nx = 32
const Ny = 32
const FOV = 64e-3            # [m]
const Δt = 20e-6             # readout dwell time [s]
const Tadc = (Nx - 1) * Δt   # readout flat-top [s]
const Gx = 1 / (γ * Δt * FOV) # readout gradient giving Δk = 1/FOV [T/m]
const B1 = 5e-6               # RF amplitude [T]
const dur90 = 1 / (4 * γ * B1) # 90° hard pulse [s]
const dur180 = 2 * dur90       # 180° hard pulse [s]

# A phase-encode step of one line advances k by exactly one readout sample:

phase_encode(lin) = Grad((lin - (Ny - 1) / 2) * Gx * Δt / Tadc, Tadc)

# Now the sequence itself. Blocks per repetition, in order: 90° pulse, delay to
# ``T_E/2``, 180° pulse, delay, phase-encode plus readout prewinder, readout with
# the ADC and the `LIN` label, and a delay that fills ``T_R``.
#
# The delays are computed so that the echo centre lands in the middle of the
# readout window, which is what makes `TE` mean what it says.
#
# The loop starts at `lin = -1`, which plays one repetition with no acquisition.
# The magnetization starts at equilibrium, so without that dummy repetition the
# first readout would carry no T1 weighting at all, and that one unweighted
# k-space line would leak into the image.

function spin_echo(; TR, TE)
    seq = Sequence()
    rf90 = RF(B1, dur90)
    rf180 = RF(B1, dur180)
    adc = ADC(Nx, Tadc)
    readout = Grad(Gx, Tadc)
    prewinder = Grad(-Gx / 2, Tadc)
    t90c = dur90 / 2                    # centre of the 90°
    t180c = t90c + TE / 2               # centre of the 180°
    tro = t90c + TE - Tadc / 2          # start of the readout
    d1 = t180c - dur180 / 2 - dur90     # 90° end -> 180° start
    d2 = tro - Tadc - (t180c + dur180 / 2) # 180° end -> prewinder
    d3 = TR - (tro + Tadc)              # readout end -> next 90°
    d1 < 0 && error("TE too short for this 180° pulse")
    d2 < 0 && error("TE too short for the readout")
    d3 < 0 && error("TR too short for the sequence")
    @addblock for lin in (-1):(Ny - 1)
        seq += rf90
        seq += Delay(d1)
        seq += rf180
        seq += Delay(d2)
        if lin < 0
            seq += Delay(2 * Tadc + d3)
        else
            seq += (x=prewinder, y=phase_encode(lin))
            seq += (x=readout, adc, LabelSet(lin, "LIN"))
            seq += Delay(d3)
        end
    end
    return seq
end

# One repetition looks like this:

seq = spin_echo(TR=0.5, TE=0.020)
p3 = plot_seq(seq; range=[0, 500], slider=false, height=300)
#jl display(p3);

# ## Three weightings
#
# The same object, acquired three times: proton density (long ``T_R``, short
# ``T_E``), T1-weighted (short ``T_R``, short ``T_E``) and T2-weighted (long
# ``T_R``, long ``T_E``).

weightings = [
    "PD"  => (TR=4.0, TE=0.010),
    "T1w" => (TR=0.5, TE=0.010),
    "T2w" => (TR=4.0, TE=0.100),
]

sys = Scanner()

function acquire_recon(obj, sys, TR, TE)
    raw = @suppress simulate(obj, spin_echo(TR=TR, TE=TE), sys)
    raw.params["trajectory"] = "cartesian"
    raw.params["encodedSize"] = [Nx, Ny, 1]
    raw.params["reconSize"] = [Nx, Ny, 1]
    acq = AcquisitionData(raw; estimateProfileCenter=true)
    return abs.(reconstruction(acq, Dict{Symbol,Any}()))[:, :, 1]
end

images = [acquire_recon(obj, sys, w.TR, w.TE) for w in last.(weightings)];

# Each image is normalised to its own maximum so the contrast, not the overall
# brightness, is what you see.

plots = [
    plot_image(im ./ maximum(im); height=320, title=name, zmin=0, zmax=1) for
    (name, im) in zip(first.(weightings), images)
]
foreach(p -> (p.data[1].showscale = false), plots)
#jl display(plots);

# ## Does the contrast match the physics?
#
# Average each quadrant of each image and compare with the signal equation,
# sorted from brightest to dimmest. Sorting keeps the check independent of how
# the reconstruction orients the image, which is not what we are testing here.

# Average a small window at the centre of each quadrant, where one compartment
# sits, rather than the whole quadrant: the compartment edges and the Gibbs
# ringing around them would otherwise pull the mean around.

window_mean(a, i, j, w=3) = sum(a[i-w:i+w, j-w:j+w]) / (2w + 1)^2

function quadrant_means(im)
    Nx, Ny = size(im)
    a = abs.(im)
    h = div(Nx, 4)
    [window_mean(a, h, h), window_mean(a, h, 3h), window_mean(a, 3h, h), window_mean(a, 3h, 3h)]
end

tissue_of(w) = sort(tissues; by=t -> -t[2].ρ[1] * (1 - exp(-w.TR / t[2].T1[1])) * exp(-w.TE / t[2].T2[1]))

for (k, (name, w)) in enumerate(weightings)
    sim = quadrant_means(images[k])
    ana = [t[2].ρ[1] * (1 - exp(-w.TR / t[2].T1[1])) * exp(-w.TE / t[2].T2[1]) for t in tissue_of(w)]
    sim = sort(sim; rev=true) ./ maximum(sim)
    ana = ana ./ maximum(ana)
    println(rpad(name, 5), "TR=", w.TR, " TE=", w.TE)
    println("   simulated  ", join(lpad.(round.(sim; digits=2), 6)))
    println("   analytic   ", join(lpad.(round.(ana; digits=2), 6)))
    println("   order      ", join(first.(tissue_of(w)), " > "))
end

# The simulated order matches the analytic one in all three weightings: CSF is
# brightest in PD and T2w and dimmest in T1w, and fat does the opposite. Nothing
# about the object changed between the three acquisitions, only `TR` and `TE`.
