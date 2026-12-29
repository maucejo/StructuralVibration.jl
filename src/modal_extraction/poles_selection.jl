"""
    poles_selection(stab::StabilizationAnalysis; tol_fn = 0.01, min_mac = 0.95, min_ratio = 0.3)

Select automatically the physical poles from a stabilization diagram

**Inputs**
* `stab::StabilizationAnalysis`: Results of the stabilization analysis (see `stabilization`)
* `tol_fn`: Maximum relative difference between the natural frequencies of two poles of the same mode (default: 0.01)
* `min_mac`: Minimum value of the MAC between the mode shapes of two poles of the same mode (default: 0.95)
* `min_ratio`: Minimum number of occurrences of a mode, divided by the maximum model order (default: 0.3)

**Output**
* `sel::PolesSelection`: Selected poles, with their number of occurrences and their scatter over the model orders

**Notes**
* Only the poles that are stable in frequency, damping ratio and mode shape are considered. They are gathered by agglomerative clustering (single linkage) with the distance |Δf|/f + 1 - MAC, as proposed in Ref. [1]. In addition, two poles of the same model order cannot belong to the same cluster, which separates the close modes.
* The clusters with a sufficient number of poles are assumed to be physical. The natural frequency and the damping ratio of the selected poles are the medians over the cluster.
* The maximum order of the stabilization analysis must be significantly larger than the number of modes. If a mode is missing, decrease `min_ratio` or increase the maximum order. If spurious poles are selected, increase `min_ratio`.
* The standard deviations over the model orders indicate the quality of the stabilization. They are not the uncertainties due to the noise, given by `poles_variance`.

**Reference**

[1] F. Magalhães, A. Cunha and E. Caetano. "Online automatic identification of the modal parameters of a long span arch bridge". Mechanical Systems and Signal Processing, 23(2), pp. 316-329, 2009.
"""
function poles_selection(stab::StabilizationAnalysis; tol_fn = 0.01, min_mac = 0.95, min_ratio = 0.3)
    if tol_fn ≤ 0
        throw(ArgumentError("tol_fn must be positive"))
    elseif !(0 ≤ min_mac ≤ 1)
        throw(ArgumentError("min_mac must be between 0 and 1"))
    elseif !(0 < min_ratio ≤ 1)
        throw(ArgumentError("min_ratio must be between 0 (excluded) and 1"))
    end

    (; poles, modefn, modeshapes) = stab
    max_order = length(poles)

    # Stable poles, sorted by increasing natural frequency
    stable = findall(==(3), stability_level(stab))
    sort!(stable, by = idx -> modefn[idx])
    orders = [idx[2] for idx in stable]
    p = eltype(first(poles))[poles[idx[2]][idx[1]] for idx in stable]
    fn, ξn = poles2modal(p)

    # Clusters having at least `min_ratio*max_order` poles
    clusters = filter!(c -> length(c) ≥ min_ratio*max_order, cluster_poles(fn, orders, [modeshapes[idx[2]][:, idx[1]] for idx in stable], max_order, tol_fn, min_mac))
    sort!(clusters, by = c -> median(fn[c]))

    scatter(x) = length(x) > 1 ? std(x) : zero(eltype(x))
    return PolesSelection(
        modal2poles(eltype(fn)[median(fn[c]) for c in clusters], eltype(ξn)[median(ξn[c]) for c in clusters]),
        length.(clusters),
        eltype(fn)[scatter(fn[c]) for c in clusters],
        eltype(ξn)[scatter(ξn[c]) for c in clusters]
    )
end

"""
    cluster_poles(fn, orders, ms, max_order, tol_fn, min_mac)

Single-linkage clustering of poles sorted by increasing natural frequency, such that a cluster has at most one pole per model order

**Inputs**
* `fn`: Natural frequencies
* `orders`: Model orders
* `ms`: Vector of mode shapes
* `max_order`: Maximum model order
* `tol_fn`, `min_mac`: See `poles_selection`

**Output**
* `clusters`: Vector of vectors of indices

Note: This function is not intended to be used directly
"""
function cluster_poles(fn, orders, ms, max_order, tol_fn, min_mac)
    n = length(fn)

    # Pairs of poles that may represent the same mode
    links = Tuple{eltype(fn), Int, Int}[]
    for i in 1:n
        for j in i+1:n
            df = (fn[j] - fn[i])/fn[j]
            df > tol_fn && break
            orders[i] == orders[j] && continue

            m = only(mac(ms[i], ms[j]))
            m ≥ min_mac && push!(links, (df + 1 - m, i, j))
        end
    end

    # The closest poles are merged first
    clusters = [[i] for i in 1:n]
    used = [falses(max_order) for _ in 1:n]
    for i in 1:n
        used[i][orders[i]] = true
    end

    label = collect(1:n)
    for (_, i, j) in sort!(links)
        a, b = label[i], label[j]
        (a == b || any(used[a] .& used[b])) && continue

        append!(clusters[a], clusters[b])
        used[a] .|= used[b]
        label[clusters[b]] .= a
        empty!(clusters[b])
    end

    return filter!(!isempty, clusters)
end
