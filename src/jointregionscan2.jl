using SparseArrays

# Treat nonzero adjacency entries as undirected mesh edges.
function _mesh_neighbors(A::AbstractMatrix)
    size(A, 1) == size(A, 2) ||
        throw(DimensionMismatch("Adjacency matrix must be square"))

    I, J, _ = findnz(sparse(A))
    neighbors = [Int[] for _ in 1:size(A, 1)]

    for (i, j) in zip(I, J)
        if i != j
            push!(neighbors[i], j)
            push!(neighbors[j], i)
        end
    end

    for nbrs in neighbors
        sort!(unique!(nbrs))
    end

    return neighbors
end

function _fit_no_conjunction(
    S_in::AbstractMatrix{<:Real},
    T_in::AbstractMatrix{<:Real};
    tol::Real = 1e-8,
    maxiter::Int = 20_000,
)
    size(S_in) == size(T_in) ||
        throw(DimensionMismatch("S and T must have the same dimensions"))

    S = sparse(Float64.(S_in))
    T = sparse(Float64.(T_in))

    any(x -> x < 0, nonzeros(S)) &&
        throw(ArgumentError("Spike counts must be nonnegative"))
    any(x -> x < 0, nonzeros(T)) &&
        throw(ArgumentError("Occupancy times must be nonnegative"))

    nr, nc = size(S)

    # A spike cannot occur in a joint bin with zero exposure.
    Is, Js, sv = findnz(S)
    for k in eachindex(sv)
        if sv[k] > 0 && T[Is[k], Js[k]] <= 0
            throw(ArgumentError("Positive spike count in a zero-occupancy bin"))
        end
    end

    rowS = vec(sum(S; dims = 2))
    colS = vec(sum(S; dims = 1))

    It, Jt, tv = findnz(T)
    totalS = sum(S)

    if totalS == 0
        return (S = S, T = T, μ = spzeros(Float64, nr, nc), iterations = 0)
    end
    isempty(tv) && throw(ArgumentError("T has no positive occupancy"))

    # Fit μᵢⱼ = Tᵢⱼ * uᵢ * vⱼ by iterative proportional fitting.
    u = ones(Float64, nr)
    v = ones(Float64, nc)

    function fitted_margins()
        rows = zeros(Float64, nr)
        cols = zeros(Float64, nc)

        for k in eachindex(tv)
            μk = tv[k] * u[It[k]] * v[Jt[k]]
            rows[It[k]] += μk
            cols[Jt[k]] += μk
        end

        return rows, cols
    end

    converged = false
    iterations = 0

    for iter in 1:maxiter
        iterations = iter

        rows, _ = fitted_margins()
        for i in 1:nr
            if rowS[i] == 0
                u[i] = 0.0
            elseif rows[i] > 0
                u[i] *= rowS[i] / rows[i]
            else
                throw(ArgumentError(
                    "The occupancy support cannot represent the observed location spike margin",
                ))
            end
        end

        _, cols = fitted_margins()
        for j in 1:nc
            if colS[j] == 0
                v[j] = 0.0
            elseif cols[j] > 0
                v[j] *= colS[j] / cols[j]
            else
                throw(ArgumentError(
                    "The occupancy support cannot represent the observed gaze spike margin",
                ))
            end
        end

        rows, cols = fitted_margins()
        rowerr = maximum(abs.(rows .- rowS) ./ (1 .+ rowS))
        colerr = maximum(abs.(cols .- colS) ./ (1 .+ colS))

        if max(rowerr, colerr) < tol
            converged = true
            break
        end
    end

    converged || error(
        "No-conjunction fit did not converge; check sparse occupancy support or increase maxiter",
    )

    μvals = [
        tv[k] * u[It[k]] * v[Jt[k]]
        for k in eachindex(tv)
    ]
    μ = sparse(It, Jt, μvals, nr, nc)

    return (S = S, T = T, μ = μ, iterations = iterations)
end

function _frontier(region, in_region, neighbors)
    candidates = BitSet()
    for v in region
        for w in neighbors[v]
            in_region[w] || push!(candidates, w)
        end
    end
    return collect(candidates)
end

# One-sided Poisson scan score with the fitted null means held fixed.
function _joint_scan_score(S, μ, loc_region, gaze_region)
    loc_vertices = collect(loc_region)
    gaze_vertices = collect(gaze_region)

    observed = Float64(sum(S[loc_vertices, gaze_vertices]))
    expected = Float64(sum(μ[loc_vertices, gaze_vertices]))

    if observed <= expected
        return 0.0, observed, expected
    elseif expected == 0
        return Inf, observed, expected
    else
        score = observed * log(observed / expected) - (observed - expected)
        return score, observed, expected
    end
end

"""
    joint_spike_region_scan(S, T, A_loc, A_gaze, seeds; kwargs...)

Fit the no-conjunction model once, then greedily grow connected location and
gaze regions from each `(location_vertex, gaze_vertex)` seed.

Returns `(null_model, candidates)`. Candidates are ranked by a one-sided
Poisson scan score against the fitted null means.
"""
function joint_spike_region_scan(
    S::AbstractMatrix{<:Real},
    T::AbstractMatrix{<:Real},
    A_loc::AbstractMatrix,
    A_gaze::AbstractMatrix,
    seeds;
    max_loc_size = nothing,
    max_gaze_size = nothing,
    tol::Real = 1e-12,
    fit_tol::Real = 1e-8,
    fit_maxiter::Int = 20_000,
    null=nothing,
    loc_neighbors=nothing,
    gaze_neighbors=nothing
)
    size(S) == size(T) ||
        throw(DimensionMismatch("S and T must have the same dimensions"))

    nloc, ngaze = size(S)
    size(A_loc) == (nloc, nloc) ||
        throw(DimensionMismatch("A_loc must match the location dimension of S"))
    size(A_gaze) == (ngaze, ngaze) ||
        throw(DimensionMismatch("A_gaze must match the gaze dimension of S"))

    max_loc = max_loc_size === nothing ?
        nloc : min(Int(max_loc_size), nloc)
    max_gaze = max_gaze_size === nothing ?
        ngaze : min(Int(max_gaze_size), ngaze)

    max_loc >= 1 || throw(ArgumentError("max_loc_size must be at least 1"))
    max_gaze >= 1 || throw(ArgumentError("max_gaze_size must be at least 1"))

    if null === nothing
        null = _fit_no_conjunction(S, T; tol = fit_tol, maxiter = fit_maxiter)
    end
    if loc_neighbors === nothing
        loc_neighbors = _mesh_neighbors(A_loc)
    end
    if gaze_neighbors === nothing
        gaze_neighbors = _mesh_neighbors(A_gaze)
    end

    candidates = NamedTuple[]
    seen = Set{Any}()

    for (seed_loc, seed_gaze) in seeds
        1 <= seed_loc <= nloc || throw(BoundsError(A_loc, seed_loc))
        1 <= seed_gaze <= ngaze || throw(BoundsError(A_gaze, seed_gaze))

        loc_region = BitSet([seed_loc])
        gaze_region = BitSet([seed_gaze])
        in_loc = falses(nloc)
        in_gaze = falses(ngaze)
        in_loc[seed_loc] = true
        in_gaze[seed_gaze] = true

        score, observed, expected =
            _joint_scan_score(null.S, null.μ, loc_region, gaze_region)

        for _ in 1:(nloc + ngaze)
            best_score = score
            best_side = 0
            best_vertex = 0
            best_observed = observed
            best_expected = expected

            if length(loc_region) < max_loc
                for v in _frontier(loc_region, in_loc, loc_neighbors)
                    push!(loc_region, v)
                    in_loc[v] = true
                    s, o, e = _joint_scan_score(
                        null.S, null.μ, loc_region, gaze_region,
                    )
                    delete!(loc_region, v)
                    in_loc[v] = false

                    if s > best_score + tol
                        best_score = s
                        best_side = 1
                        best_vertex = v
                        best_observed = o
                        best_expected = e
                    end
                end
            end

            if length(gaze_region) < max_gaze
                for v in _frontier(gaze_region, in_gaze, gaze_neighbors)
                    push!(gaze_region, v)
                    in_gaze[v] = true
                    s, o, e = _joint_scan_score(
                        null.S, null.μ, loc_region, gaze_region,
                    )
                    delete!(gaze_region, v)
                    in_gaze[v] = false

                    if s > best_score + tol
                        best_score = s
                        best_side = 2
                        best_vertex = v
                        best_observed = o
                        best_expected = e
                    end
                end
            end

            best_side == 0 && break

            if best_side == 1
                push!(loc_region, best_vertex)
                in_loc[best_vertex] = true
            else
                push!(gaze_region, best_vertex)
                in_gaze[best_vertex] = true
            end

            score = best_score
            observed = best_observed
            expected = best_expected
        end

        loc_vertices = collect(loc_region)
        gaze_vertices = collect(gaze_region)
        key = (Tuple(loc_vertices), Tuple(gaze_vertices))

        if !(key in seen)
            push!(seen, key)
            push!(candidates, (
                seed = (seed_loc, seed_gaze),
                loc_vertices = loc_vertices,
                gaze_vertices = gaze_vertices,
                score = score,
                observed_spikes = observed,
                expected_spikes = expected,
                rate_ratio = expected > 0 ? observed / expected : missing,
            ))
        end
    end

    sort!(candidates; by = x -> x.score, rev = true)
    return (null_model = null, candidates = candidates)
end