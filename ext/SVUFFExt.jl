module SVUFFExt
    using StructuralVibration, UFFFiles

    import StructuralVibration: ResponseQuantity, frf_from_uff, frf_to_uff, signals_from_uff

    include("uff/uff_io.jl")
end
