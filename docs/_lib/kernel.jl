# Entry point of the Julia kernel used by the documentation (see build.py)
include(joinpath(@__DIR__, "SVDocs.jl"))
using .SVDocs
SVDocs.set_figure_theme!()

# One kernel runs per page: without this limit, they all compete for the same cores
import LinearAlgebra
LinearAlgebra.BLAS.set_num_threads(2)

import IJulia

# Send the printed text once, at the end of each chunk. By default, IJulia sends it every
# 0.1 s, which may split a line into two output blocks.
IJulia.flush_loop(::String, ::IO, ::IJulia.Kernel, ::Float64) = nothing

IJulia.run_kernel()
