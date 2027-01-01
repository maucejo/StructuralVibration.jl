"""
    measurement_app(fs = 256)

Launch an interactive application to visualize the influence of the measurement chain and of the signal processing on an estimated FRF

The accelerance of a system with 1 or 2 degrees of freedom is measured with a force sensor and an accelerometer connected to an acquisition system, then estimated with `tfestimate`. It is compared with the exact accelerance. The measurement is simulated each time the button "Measure" is clicked, with a new random excitation.

Predefined scenarios illustrate the usual errors: leakage, aliasing, overload, quantization and noise on the input.

**Input**
- `fs::Int`: Sampling rate of the acquisition system (default: 256 Hz). The natural frequencies that can be chosen are proportional to it.

**Output**
- `screen`: Window of the app. In a script, use `wait(screen)` to keep it open.
"""
function measurement_app(fs::Int = 256)
    scenarios = measurement_scenarios(fs)
    ref = scenarios[1][2]

    # Values of the sliders that are not evenly spaced
    forces = [1., 2., 5., 10., 20., 50., 100.]
    sensitivities = [1., 2., 5., 10., 20., 50., 100.]       # mV/(m/s²)
    noises = [0., 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.]
    fractions(values, marks) = [(findfirst(==(m), values) - 1)/(length(values) - 1) for m in marks]
    format(v) = isinteger(v) ? string(Int(v)) : string(v)

    function measure(ndof, f1, f2, ξ, excitation, force, sensitivity, acc_noise, force_noise, filter, range, nbits, bs, window, estimator, overlap, navg, steady)
        setup = MeasurementSetup(; fs, fn = ndof == 1 ? [f1] : [f1, f2], ξ, excitation, force, sensitivity = sensitivity/1000, acc_noise, force_noise,
                                 filter, range, nbits, bs, window, estimator, overlap, navg, steady)

        return simulate_measurement(setup)
    end

    ## Application
    return launch_app("Measurement chain and signal processing", size = (1600, 1000)) do fig
        # Graphs
        graphs = GridLayout(fig[2, 1])
        ax_f = Axis(graphs[1, 1]; title = "Measured force (last block)", xlabel = "Time (s)", ylabel = "Force (N)", yticklabelspace = 45., AXIS_STYLE...)
        ax_a = Axis(graphs[1, 2]; title = "Measured acceleration (last block)", xlabel = "Time (s)", ylabel = "Acc. (m/s²)", yticklabelspace = 45., AXIS_STYLE...)
        ax_H = Axis(graphs[3, 1:2]; ylabel = "Accelerance (dB, ref. 1 m/s²/N)", yticklabelspace = 45., AXIS_STYLE...)
        ax_coh = Axis(graphs[4, 1:2]; xlabel = "Frequency (Hz)", ylabel = "Coherence", yticklabelspace = 45., AXIS_STYLE...)
        linkxaxes!(ax_H, ax_coh)

        # Control panel
        side = GridLayout(fig[2, 2])
        panel = control_panel(side[1, 1], padding = (18., 18., 32., 14.))

        # Structure
        m_ndof = create_menu!(panel[1, 1], panel[2, 1], "Structure", [("1 DOF", 1), ("2 DOF", 2)], default = "2 DOF")
        m_excitation = create_menu!(panel[1, 2], panel[2, 2], "Excitation",
            [("Random", ColoredNoise), ("Burst random", BurstRandom), ("Periodic random", PeriodicRandom), ("Pseudorandom", PseudoRandom)], default = "Periodic random")

        scale = fs/256
        frequency_marks(values) = ([0., 0.5, 1.], [format(round(v, digits = 1)) for v in (values[begin], (values[begin] + values[end])/2, values[end])])
        fn1, fn2 = (5.:1.:95.).*scale, (5.:1.:405.).*scale
        s_f1 = add_slider!(panel, 2, 1, fn1, ref.fn[1], v -> "Natural frequency 1 : $(format(round(v, digits = 2))) Hz", frequency_marks(fn1)...)
        s_f2 = add_slider!(panel, 2, 2, fn2, ref.fn[2], v -> "Natural frequency 2 : $(format(round(v, digits = 2))) Hz", frequency_marks(fn2)...)
        s_ξ = add_slider!(panel, 3, 1, 0.005:0.005:0.1, ref.ξ, v -> "Damping ratio : $v", [0., 9/19, 1.], ["0.005", "0.05", "0.1"])
        s_force = add_slider!(panel, 3, 2, forces, ref.force, v -> "RMS force : $(format(v)) N", fractions(forces, (1., 10., 100.)), ["1", "10", "100"])

        # Sensors
        s_acc = add_slider!(panel, 4, 1, sensitivities, 1e3ref.sensitivity, v -> "Accelerometer : $(format(v)) mV/(m/s²)", fractions(sensitivities, (1., 10., 100.)), ["1", "10", "100"])
        s_acc_noise = add_slider!(panel, 4, 2, noises, ref.acc_noise, v -> "Accelerometer noise : $(format(v)) m/s²/√Hz", fractions(noises, (0., 0.01, 0.1, 1.)), ["0", "0.01", "0.1", "1"])
        s_force_noise = add_slider!(panel, 5, 2, noises, ref.force_noise, v -> "Force sensor noise : $(format(v)) N/√Hz", fractions(noises, (0., 0.01, 0.1, 1.)), ["0", "0.01", "0.1", "1"])

        # Acquisition system
        m_filter = create_menu!(panel[9, 1], panel[10, 1], "Anti-aliasing filter",
            [("None", NoFilter()), ("Linear phase", LinearPhaseFilter()), ("Butterworth, fs/4", ButterworthFilter(fs/4))], default = "Linear phase")
        m_range = create_menu!(panel[11, 1], panel[12, 1], "Full scale", [("± 0.1 V", 0.1), ("± 1 V", 1.), ("± 10 V", 10.)], default = "± 10 V")
        m_nbits = create_menu!(panel[11, 2], panel[12, 2], "Converter", [("$n bits", n) for n in (8, 12, 16, 24)], default = "24 bits")

        # Signal processing
        m_bs = create_menu!(panel[13, 1], panel[14, 1], "Block size", [("$n samples - Δf = $(round(fs/n, sigdigits = 3)) Hz", n) for n in (256, 512, 1024, 2048, 4096)], default = "1024 samples - Δf = $(round(fs/1024, sigdigits = 3)) Hz")
        m_window = create_menu!(panel[13, 2], panel[14, 2], "Window", [("Rectangular", rect), ("Hann", hanning), ("Hamming", hamming), ("Flat top", flattop)])
        m_estimator = create_menu!(panel[15, 1], panel[16, 1], "Estimator", [("H1", H1Est()), ("H2", H2Est()), ("H3", H3Est()), ("Hv", HvEst()), ("Hs", HsEst())])
        m_overlap = create_menu!(panel[15, 2], panel[16, 2], "Overlap", [("$p %", p/100) for p in (0, 25, 50, 75)])
        s_navg = add_slider!(panel, 9, 1, 2:50, ref.navg, v -> "Number of blocks : $v", [0., 18/48, 1.], ["2", "20", "50"])
        steady = add_checkbox!(panel[18, 2], "Remove transient blocks", checked = true)

        for i in 1:17
            # More space for the graduations of the sliders
            rowgap!(panel, i, isodd(i) ? 4. : (i in (4, 6, 8, 10) ? 28. : 10.))
        end
        colgap!(panel, 1, 26.)

        # Measurement
        commands = GridLayout(side[3, 1], halign = :left)
        result, _, run! = add_run_button!(measure, commands[1, 1], "Measure",
            m_ndof.selection, s_f1.value, s_f2.value, s_ξ.value, m_excitation.selection, s_force.value, s_acc.value, s_acc_noise.value, s_force_noise.value,
            m_filter.selection, m_range.selection, m_nbits.selection, m_bs.selection, m_window.selection, m_estimator.selection, m_overlap.selection, s_navg.value, steady)
        overload = lift(r -> any(r.overload) ? "Overload: " * join(["force", "acceleration"][collect(r.overload)], ", ") : "", result)
        Label(commands[1, 2], overload, fontsize = 16., font = :bold, color = colorant"#d62728")
        colgap!(commands, 24.)

        # Scenarios
        comment = Observable(scenarios[1][3])
        presets = GridLayout(side[2, 1])
        for (i, (name, scenario, text)) in enumerate(scenarios)
            add_button!(presets[1, i], name) do
                select_option!(m_ndof, length(scenario.fn))
                foreach(set_close_to!, (s_f1, s_f2), scenario.fn)
                set_close_to!(s_ξ, scenario.ξ)
                set_close_to!(s_force, scenario.force)
                set_close_to!(s_acc, 1e3scenario.sensitivity)
                set_close_to!(s_acc_noise, scenario.acc_noise)
                set_close_to!(s_force_noise, scenario.force_noise)
                set_close_to!(s_navg, scenario.navg)
                select_option!(m_excitation, scenario.excitation)
                select_option!(m_filter, scenario.filter)
                select_option!(m_range, scenario.range)
                select_option!(m_nbits, scenario.nbits)
                select_option!(m_bs, scenario.bs)
                select_option!(m_window, scenario.window)
                select_option!(m_estimator, scenario.estimator)
                select_option!(m_overlap, scenario.overlap)
                steady[] = scenario.steady
                comment[] = text
                run!()
            end
        end
        colgap!(presets, 8.)
        Label(side[4, 1], comment, halign = :left, justification = :left, valign = :top, tellwidth = false, height = 60., fontsize = 15., color = :gray20)
        rowgap!(side, 14.)

        # Signals and limits of the converter
        for (ax, name, c) in ((ax_f, :force, 1), (ax_a, :acc, 2))
            signal = lift(r -> Point2f.(r.t, getfield(r, name)), result)
            lines!(ax, signal, color = Cycled(1), linewidth = 1.)
            hlines!(ax, lift(r -> [-r.limits[c], r.limits[c]], result), color = colorant"#d62728", linewidth = 1.5, linestyle = :dash)
            on(result, update = true) do r
                xlims!(ax, 0., r.t[end])
                ylims!(ax, padded_limits(getfield(r, name))...)
            end
        end

        # FRF and its interval. The points are updated together, since their number depends on the block size
        level(x) = x > 0 && isfinite(x) ? 20log10(x) : NaN
        interval = lift(result) do r
            # Infinite upper bounds are not plotted
            valid = @. isfinite(r.upper) && r.lower > 0
            return (Point2f.(r.freq[valid], level.(r.lower[valid])), Point2f.(r.freq[valid], level.(r.upper[valid])))
        end
        band!(ax_H, lift(first, interval), lift(last, interval), color = (colorant"#ffa500", 0.35), label = "95 % interval")
        lines!(ax_H, lift(r -> Point2f.(r.freq, level.(abs.(r.H))), result), color = Cycled(1), linestyle = :solid, linewidth = 1.5, label = "Estimated")
        lines!(ax_H, lift(r -> Point2f.(r.freq, level.(abs.(r.H_exact))), result), color = :black, linewidth = 1.5, linestyle = :dash, label = "Exact")
        lines!(ax_coh, lift(r -> Point2f.(r.freq, r.coh), result), color = Cycled(1), linewidth = 1.5)

        Legend(graphs[2, 1:2], ax_H, orientation = :horizontal, halign = :left, framevisible = false, tellwidth = false, labelsize = 16.)
        ylims!(ax_coh, 0., 1.05)
        on(result, update = true) do r
            xlims!(ax_coh, 0., r.freq[end])
            lower, upper = dB_limits(level.(abs.(r.H_exact)), range = 70.)
            ylims!(ax_H, lower, upper + 10.)
        end

        rowsize!(graphs, 1, Relative(0.26))
        rowsize!(graphs, 4, Relative(0.2))
        rowgap!(graphs, 2, 0.)
        colsize!(fig.layout, 1, Relative(0.6))
    end
end
