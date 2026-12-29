module SVMakieExt
    using StructuralVibration, Makie, DSP, Peaks

    import StructuralVibration: sv_plot, bode_plot, nyquist_plot,
        peaks_plot, stabilization_plot, waterfall_plot, theme_choice, stability_level

    include("viz/common_plots.jl")
end