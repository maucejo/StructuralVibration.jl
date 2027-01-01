module SVAppsExt
    using StructuralVibration, GLMakie

    import StructuralVibration: free_response_1dof, forced_response_1dof, free_response_2dof, forced_response_2dof, newmark_2dof, measurement_app, ema_app, oma_app

    # Computations of the apps (see src/utils/apps_utils.jl)
    import StructuralVibration: coupled_frequencies, dB_limits, decades, force_vector, forced_displacement_1dof, forced_displacement_2dof,
        free_displacement_1dof, free_displacement_2dof, negative_phase, newmark_comparison, newmark_critical_step, newmark_stability,
        padded_limits, relative_difference, transfer_1dof, transfer_2dof, MeasurementSetup, measurement_scenarios, simulate_measurement

    # Computations of `ema_app` and `oma_app` (see src/utils/modal_app_utils.jl)
    import StructuralVibration: DiagramPoles, MdofEMA, PeakDiagram, PEAK_LEVEL, SdofEMA, SelectedPole, background_curve, diagram_limits, fixed_digits, identify_modes, indicators_table, modal_indicators, modes_table, natural_frequency, nearest_pole, pole_position, preselect_poles, quantity_factor, scaled_psif, toggle_pole, update_selection,
        oma_methods, pair_modes, preselect_peaks, singular_values, ssi_memory, toggle_peak,
        ChannelGeometry, LineGeometry, SpaceGeometry, deformed_nodes, display_scale, element_edges, paired_shapes, shape_geometry

    include("apps/apps_utils.jl")
    include("apps/apps_1dof.jl")
    include("apps/apps_2dof.jl")
    include("apps/measurement_app.jl")
    include("apps/modal_apps_utils.jl")
    include("apps/ema_app.jl")
    include("apps/oma_app.jl")
end
