"""
    to_dense(A)

Convert a sparse array into a dense one. Other arrays are returned as is.

Note: This function is not intended to be used directly
"""
to_dense(A::AbstractArray) = issparse(A) ? Array(A) : A

"""
    to_matrix(A::AbstractMatrix)

Convert a matrix of any type (sparse, diagonal, symmetric...) into a `Matrix`. A `Matrix` is returned as is.

Note: This function is not intended to be used directly
"""
to_matrix(A::Matrix) = A
to_matrix(A::AbstractMatrix) = Matrix(A)
