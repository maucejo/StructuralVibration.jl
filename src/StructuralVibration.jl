module StructuralVibration
       # using DispatchDoctor
       # @stable begin

       using DataInterpolations, FastGaussQuadrature, FFTW, LinearAlgebra,
             Optim, Peaks, Polynomials, ProgressMeter, Random, SparseArrays, SpecialFunctions, Statistics, SkipNan, ToeplitzMatrices

       using DSP: conv, filt, filtfilt, remez, rms, hilbert, unwrap!

       # Structs - Models
       export Bar, Beam, ContinuousStateSpace, DiscreteStateSpace, Mdof,
              Membrane, Plate, Rod, Sdof, Strings

       # Structs - FE and discrete models
       export MdofMesh, OneDMesh

       # Structs - Excitations
       export BurstRandom, ColoredNoise, GaussianPulse, HalfSine, Hammer, HaverSine,
              PeriodicRandom, PseudoRandom, Rectangle, SineWave, SmoothRect, SweptSine, Triangle

       # Structs - Problems
       export DirectFRFProblem, DirectFreqProblem, DirectTimeProblem,
              ForcedModalTimeProblem, FreeModalTimeProblem, HarmonicModalTimeProblem,ModalFRFProblem, ModalFreqProblem, SdofForcedTimeProblem, SdofFreeTimeProblem, SdofFrequencyProblem, SdofFRFProblem, SdofHarmonicTimeProblem, StateSpaceFreqProblem, StateSpaceFRFProblem, StateSpaceModalFRFProblem, StateSpaceModalFreqProblem, StateSpaceTimeProblem

       # Structs - Time solvers
       export CentralDiff, FoxGoodwin, GeneralizedAlpha, HHT,
              LinearAcceleration, MidPoint, Newmark, RK4, WBZ

       # Structs - State-space discretization
       export BLH, FOH, ZOH

       # Structs - Sdof excitation types
       export BaseMotion, ExternalForce

       # Structs - Mode shape types
       export ComplexModes, OMAModes, RealModes

       # Structs - Mode shape averaging
       export LinearAvg, SVWeightedAvg

       # Structs - Bayesian priors
       export InvGammaPrior, UniformPrior

       # Structs - Response quantities
       export Acceleration, Displacement, Velocity

       # Structs - Duhamel's integral
       export ConvDuhamel, FiltDuhamel, InterpDuhamel

       # Structs - Shock response spectrum
       export BasicSRS, RecursiveFiltSRS, RecursiveIntSRS, SmallwoodSRS

       # Structs - Transfer function estimators
       export H1Est, H2Est, H3Est, HsEst, HvEst, MIMO, SISO

       # Structs - Noise estimation
       export BayesianEst, DerricoEst, GCVEst, LCurveEst

       # Structs - Noise denoising
       export BayesDenoising, GCVDenoising, KalmanDenoising, LCurveDenoising

       # Structs - Modal extraction
       export EMAProblem, EMASolution, MLMM, MLMMSolution, ModalIndicators, ModeMatching, OMAProblem, OMASolution, PolesSelection, StabilizationAnalysis,
              FDFit, PolyFit, Lowess, CSFit

       export CircleFit, CovSSI, DataSSI, FSDD, LSCE, LSCF, LSFit, PeakPicking,
              pLSCF

       # Structs - Signal processing
       export FFTParameters, FractionalOctave, Octave, OctaveBands, ThirdOctave

       # Functions
       export excitation, impulse_response, solve, srs

       export apply_bc, assembly, eigenmode, modefreq, modeshape,
              modal_damping_matrix, modal_effective_mass, modal_matrices, rayleigh_damping_matrix, selection_matrix, wave_parameters

       export acn, agwn, anti_alias, denoising, estimated_SNR, mgwn,
              mixed_noise, varest

       export c2d, modal_parameters, ss_model, ss_modal_model

       # Modal extraction
       export cmif, comac, compute_residuals, convert_csd, csd_from_tf, ecomac,
              frac, frf_reconstruction, half_csd, half_csd_reconstruction, impulse_response, mac, mcf, modal2poles, modal_density, mode_matching, mode_residues, mode2residues, modes_extraction, modeshape_extraction, modeshapes_variance, mof, mpc, mpd, msf, mov, ods, poles_extraction, poles_selection, poles_variance, poles2modal, psif, real_normalization, residues_variance, stabilization, xcorr

       # Signal processing
       export bartlett, bartlett_hann, blackman, blackman_harris,
              blackman_nuttall, cosine, csd, dpss, effective_averages, exponential, flattop, flattri, force, frf_covariance, frf_interval, frf_samples, frf_variance, gaussian, hamming, hanning, kaiser, lanczos, nuttall, octave_average, octave_bands, octave_spectrum, parzen, planck, rect, spectrum, steady_blocks, tfestimate, triang, tukey, welch

       export detrend, gradient, peak2peak, peak_value, ref_dB, rms_value,
              to_dB, unwrap_phase

       # Measurement chain
       export AcquiredSignals, AcquisitionSystem, ButterworthFilter,
              LinearPhaseFilter, NoFilter, Sensor, acquire

       # UFF files
       export MeasuredFRF, MeasuredSignals, frf_from_uff, frf_to_uff,
              signals_from_uff

       # Functions for plotting
       export bode_plot, nyquist_plot, peaks_plot, stabilization_plot, sv_plot,
              theme_choice, waterfall_plot

       # Functions for mesh animation
       export animate_mesh, build_mesh, deformed_grid, detrend_mesh,
              detrend_plane, fast_cmap, renumber_element_connectivity, viz_mesh

       # Functions for apps
       export free_response_1dof, forced_response_1dof, free_response_2dof,
              forced_response_2dof, newmark_2dof, measurement_app, ema_app, oma_app

       # Include files - Utils
       include("utils/macro_utils.jl")
       include("utils/response_quantity.jl")
       include("utils/matrix_utils.jl")

       # Include files - Excitation models
       include("models/excitation.jl")

       # Include files - Noise models
       include("models/noise.jl")

       # Include files - Estimation
       include("signal_processing/gradient.jl")
       include("signal_processing/detrend.jl")
       include("signal_processing/noise_estimation.jl")
       include("signal_processing/denoising.jl")
       include("signal_processing/windows.jl")
       include("signal_processing/signal.jl")
       include("signal_processing/frf_interval.jl")
       include("signal_processing/decibel.jl")
       include("signal_processing/octave.jl")
       include("signal_processing/acquisition.jl")
       include("signal_processing/amplitude.jl")
       include("signal_processing/phase.jl")

       # Include files - Modal extraction
       include("modal_extraction/modal_analysis_types.jl")
       include("modal_extraction/ema_sdof.jl")
       include("modal_extraction/ema_indicators.jl")
       include("modal_extraction/mode_matching.jl")
       include("modal_extraction/ema_mdof.jl")
       include("modal_extraction/poles_selection.jl")
       include("modal_extraction/ema_uncertainty.jl")
       include("modal_extraction/ema_residues_uncertainty.jl")
       include("modal_extraction/ema_mlmm.jl")
       include("modal_extraction/ema_frf.jl")
       include("modal_extraction/ema_utils.jl")
       include("modal_extraction/oma_utils.jl")
       include("modal_extraction/oma_sdof.jl")
       include("modal_extraction/oma_mdof.jl")
       include("modal_extraction/oma_halfspec.jl")
       include("modal_extraction/ods.jl")
       include("modal_extraction/modal_density.jl")

       # Include files - Sdof
       include("models/sdof_mdof.jl")
       include("solvers/sdof_solvers.jl")

       # Include files - Continuous structures
       include("models/oned_structure.jl")
       include("models/twod_structure.jl")

       # Include files - Discrete structures
       include("models/FEmodel.jl")
       include("models/modal_model.jl")
       include("solvers/direct_time_solvers.jl")
       include("solvers/frequency_solvers.jl")
       include("solvers/modal_time_solvers.jl")

       # Include files - State space
       include("models/state_space.jl")
       include("solvers/state_space_solvers.jl")

       # Include files - Visualization
       include("utils/visualization.jl")

       # Include files - Meshes
       include("utils/mesh_utils.jl")
       include("utils/animation_utils.jl")

       # Include files - Apps
       include("utils/apps_utils.jl")
       include("utils/measurement_utils.jl")
       include("utils/modal_app_utils.jl")

       # UFF files
       include("utils/uff_utils.jl")
end

# end