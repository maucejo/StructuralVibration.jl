"""
    mode_matching(ms_exp, ms_ref; min_mac = 0.8)
    mode_matching(ms_exp, ms_ref, fn_exp, fn_ref; min_mac = 0.8, tol_fn = 0.2)

Match the modes of two sets, e.g. identified from two tests, or identified from a test and computed from a model

**Inputs**
* `ms_exp`: Experimental mode shapes (nmes x nmodes_exp array)
* `ms_ref`: Reference mode shapes at the same points (nmes x nmodes_ref array)
* `fn_exp`: Experimental natural frequencies
* `fn_ref`: Reference natural frequencies
* `min_mac`: Minimum value of the MAC between two matched modes (default: 0.8)
* `tol_fn`: Maximum relative difference between the natural frequencies of two matched modes (default: 0.2)

**Output**
* `match::ModeMatching`: Pairs of matched modes, sorted by increasing index of the reference modes, and unmatched modes

**Notes**
* The two sets may contain different numbers of modes. Each mode is matched at most once.
* The pairs are formed by increasing distance |fn-exp - fn-ref|/fn-ref + 1 - MAC. If the natural frequencies are not given, only the MAC is considered.
* With few measurement points, different modes may have similar mode shapes at these points. The natural frequencies should then be given, with a small value of `tol_fn`.
"""
function mode_matching(ms_exp, ms_ref; min_mac = 0.8)
    MAC = mac(ms_exp, ms_ref)

    return match_modes(MAC, fill(NaN, size(MAC)), min_mac, Inf)
end

function mode_matching(ms_exp, ms_ref, fn_exp, fn_ref; min_mac = 0.8, tol_fn = 0.2)
    if !(tol_fn > 0)
        throw(ArgumentError("tol_fn must be positive"))
    end

    MAC = mac(ms_exp, ms_ref)
    if size(MAC) != (length(fn_ref), length(fn_exp))
        throw(DimensionMismatch("The number of natural frequencies must be equal to the number of mode shapes"))
    end

    return match_modes(MAC, [(fe - fr)/fr for fr in fn_ref, fe in fn_exp], min_mac, tol_fn)
end

"""
    match_modes(MAC, dfn, min_mac, tol_fn)

Match the modes from the MAC and the relative differences between the natural frequencies `dfn` (matrices nmodes_ref x nmodes_exp). `dfn` is equal to `NaN` if the natural frequencies are not known.

Note: This function is not intended to be used directly
"""
function match_modes(MAC, dfn, min_mac, tol_fn)
    if !(0 ≤ min_mac ≤ 1)
        throw(ArgumentError("min_mac must be between 0 and 1"))
    end

    # Possible pairs. The comparisons are false for a mode that is equal to NaN.
    pairs = [idx for idx in CartesianIndices(MAC) if MAC[idx] ≥ min_mac && !(abs(dfn[idx]) > tol_fn)]
    sort!(pairs, by = idx -> 1 - MAC[idx] + (isnan(dfn[idx]) ? 0. : abs(dfn[idx])))

    # The closest modes are matched first
    nr, ne = size(MAC)
    matched_ref, matched_exp = falses(nr), falses(ne)
    selected = empty(pairs)
    for idx in pairs
        (matched_ref[idx[1]] || matched_exp[idx[2]]) && continue
        matched_ref[idx[1]] = matched_exp[idx[2]] = true
        push!(selected, idx)
    end
    sort!(selected, by = idx -> idx[1])

    return ModeMatching([idx[2] for idx in selected], [idx[1] for idx in selected], MAC[selected], dfn[selected], findall(.!matched_exp), findall(.!matched_ref))
end
