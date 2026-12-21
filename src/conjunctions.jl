# functions to compute conjunctions

struct FieldConjunctions{T1<:AbstractResponseFields, T2<:AbstractResponseFields}
    fields1::T1
    fields2::T2
    λ::Matrix{Float64}
    λ_infield::Matrix{Vector{Float64}}
    λ_outfield::Vector{Vector{Float64}}
end

function issignificant(fj::FieldConjunctions;pv_threshold=0.05)
    res = fill(false, size(fj.λ_infield))
    for pidx in 1:length(fj.λ_outfield)
        for vidx in 1:size(fj.λ_infield,1)
            h = MannWhitneyUTest(fj.λ_outfield[pidx], fj.λ_infield[vidx,pidx])
            res[vidx,pidx] = pvalue(h;tail=:left) < pv_threshold
        end
    end
    res
end

function get_random_neighborhood(Am, i, k)
    aa = [i]
    while length(aa) < k
        idx = Am[:,i].nzind
        m = setdiff(idx,aa)
        if isempty(m)
            break
        end
        i = rand(m)
        push!(aa, i)
    end
    aa
end
#get_mesh(jf::FieldConjunctions{SpatialResponseFields}) = get_maze_mesh(;nrefinements=jf.fields.args[:nrefinements].g) 
#get_mesh(jf::FieldConjunctions{GazeResponseFields}) = Shadow("xy")(floor_topology3(;nrefinements=jf.fields.args[:nrefinements].p))

"""
Condition on either view or place fields and compare firing rates to the unconditioned

Compare the firing rates for e.g. view when the animal was in a particular place field vs 
    when it was elsewhere; if there is indeed a conjunction, the conditioned firing rate should be higher.
"""
function conjunctions(jm::JointMap, fields::SpatialResponseFields, viewidx::Vector{<:Integer})
    m_floor = get_mesh(SpatialResponseFields, fields.args[:nrefinements])
    mm = get_maze_mesh(;nrefinements=fields.args[:nrefinements].g)
    # should we loop over fields?
    # treat each field separately?
    clusters = Hippocampus.merge_fields(m_floor, fields.binidx)
    #covered = Set{Int64}()
    #for field in fields
    #    bidx = findall(Meshes.intersects.(m_floor, field))
    #    for b in bidx
    #        push!(covered, b)
    #    end
    #end
    all_not_covered = setdiff(1:nelements(m_floor), fields.binidx)
    res = Dict()
    for (ii,covered) in enumerate(clusters)
        not_covered = setdiff(1:nelements(m_floor), covered)
        not_covered_sub = [shuffle(all_not_covered)[1:length(covered)] for _ in 1:1000]
        # compare firing rates within vis outside the field
        x_covered = zeros(nelements(mm))
        w_covered = zeros(nelements(mm))
        x_not_covered = zeros(nelements(mm))
        w_not_covered = zeros(nelements(mm))

        x_not_covered_sub = zeros(nelements(mm),length(not_covered_sub))
        w_not_covered_sub = zeros(nelements(mm), length(not_covered_sub))
        n_covered = 0
        for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
            pidx = getindex(qidx,2)
            vidx = getindex(qidx,1)
            if pidx in covered
                #push!(Z_covered, λ)
                n_covered += 1
                x_covered[vidx] += w
                w_covered[vidx] += occ
            elseif pidx in not_covered
                #push!(Z_not_covered, λ)
                x_not_covered[vidx] += w
                w_not_covered[vidx] += occ
                for (jj,nc) in enumerate(not_covered_sub)
                    if pidx in nc
                        x_not_covered_sub[vidx,jj] += w
                        w_not_covered_sub[vidx,jj] += occ
                    end

                end
            end
        end
        x_covered = laplace_smoothing(x_covered, mm, 0.01;niter=100)
        w_covered = laplace_smoothing(w_covered, mm, 0.01;niter=100)
        λ_covered  = x_covered./w_covered
        sic_covered = compute_skaggs_sic(λ_covered[:], w_covered[:])

        x_not_covered = laplace_smoothing(x_not_covered, mm, 0.01;niter=100)
        w_not_covered = laplace_smoothing(w_not_covered, mm, 0.01;niter=100)
        λ_not_covered = x_not_covered./w_not_covered
        sic_not_covered = compute_skaggs_sic(λ_not_covered[:], w_not_covered[:])
        sic_sub = zeros(size(x_not_covered_sub,2))
        for ii in 1:size(x_not_covered_sub,2)
            sic_sub[ii] = compute_skaggs_sic(x_not_covered_sub[:,ii]./w_not_covered_sub[:,ii], w_not_covered_sub[:,ii])
        end
        # create a null distribution for the difference in SIC between in-field and out of field.
        res[ii] = Dict("λ_infield" =>λ_covered, "λ_outfield" =>λ_not_covered, "sic_infield"=>sic_covered,
                       "sic_outfield"=>sic_not_covered, "sic_sub"=>sic_sub)
    end
    res
end

abstract type AbstractFieldConjunctions end

struct PlaceViewConjunction{T1<:Union{SpatialResponseFields, SpatialResponseFieldsSimple}, T2<:Union{GazeResponseFields, GazeResponseFieldsSimple}} <: AbstractFieldConjunctions
    spatial_fields::T1
    view_fields::T2
    λ_covered::Matrix{Float64}
    λ_sub::Array{Float64,3}
    λ_infield::Matrix{Float64}
    λ_outfield::Vector{Float64}
    non_covered_idx::Matrix{Vector{Int64}}
end

struct ViewPlaceConjunction{T1<:Union{GazeResponseFields, GazeResponseFieldsSimple},T2<:Union{SpatialResponseFields, SpatialResponseFieldsSimple}} <: AbstractFieldConjunctions
    view_fields::T1
    spatial_fields::T2
    λ_covered::Matrix{Float64}
    λ_sub::Array{Float64,3}
    λ_infield::Matrix{Float64}
    λ_outfield::Vector{Float64}
    non_covered_idx::Matrix{Vector{Int64}}
end

function Base.show(io::IO, pvc::PlaceViewConjunction)
    nplace, nview = size(pvc.λ_covered)
    write(io, "Place conditioned on view\n\t$nplace place fields and $nview view fields.")
end

function Base.show(io::IO, pvc::ViewPlaceConjunction)
    nplace, nview = size(pvc.λ_covered)
    write(io, "View conditioned on place\n\t$nplace place fields and $nview view fields.")
end


function issignificant(pvc::AbstractFieldConjunctions;pv_threshold=0.05, min_non_covered_ratio=1.0)
    pv = fill(false, size(pvc.λ_covered)[1:2]...)
    for ii in CartesianIndices(pv) 
        # check that we have enough non-covered indices to faciliate a meaningful comparison
        pidx = getindex(ii,1)
        vidx = getindex(ii,2)
        if isa(pvc, PlaceViewConjunction)
            covered_idx = pvc.spatial_fields.clusters[pidx]
        else
            covered_idx = pvc.view_fields.clusters[vidx]
        end
        if length(pvc.non_covered_idx[ii])  < min_non_covered_ratio*length(covered_idx)
            # non-significant
            continue
        end
        vv = filter(isfinite, pvc.λ_sub[ii,:])
        if !isempty(vv)
            qt = percentile(vv, 100*(1-pv_threshold))
            pv[ii] = pvc.λ_covered[ii] > qt
        end
    end
    pv
end

function get_rate_map(spf::SpatialResponseFields,jm::JointMap)
    nrefinements = spf.args[:nrefinements]
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
    mm = SpatialMapNew(jm, m_floor)
    if spf.args[:smooth]
        # TODO: Make this more general
        sml = SmoothedMap(mm;method=spf.args[:smoothing_method],α=spf.args[:α], niter=spf.args[:niter])
        return get_rate_map(sml)
    end
    get_rate_map(mm)
end

function get_rate_map(spf::GazeResponseFields,jm::JointMap)
    nrefinements = spf.args[:nrefinements]
    mh = get_maze_mesh(;nrefinements=nrefinements.g)
    mm = ViewMapNew(jm, mh)
    if spf.args[:smooth]
        # TODO: Make this more general
        sml = SmoothedMap(mm;method=spf.args[:smoothing_method],α=spf.args[:α], niter=spf.args[:niter])
        return get_rate_map(sml)
    end
    get_rate_map(mm)
end

Base.getindex(qidx::CartesianIndex{4}, ::Type{SpatialResponseFields}) = getindex(qidx,2)
Base.getindex(qidx::CartesianIndex{4}, ::Type{GazeResponseFields}) = getindex(qidx,1)

function get_conditional_activity(jm::JointMap, fields1::T1, fields2::T2)  where T1 <: AbstractResponseFields where T2 <: AbstractResponseFields
    mm1 = get_mesh(T1, fields1.args[:nrefinements])
    mm2 = get_mesh(T2, fields2.args[:nrefinements])
    clusters1 = Hippocampus.merge_fields(fields1)
    nclusters1 = get_num_fields(fields1)
    clusters1 = clusters1[dropdims(mean(nclusters1,dims=2),dims=2) .< 0.001]
    clusters2 = Hippocampus.merge_fields(fields2)
    nclusters2 = get_num_fields(fields2)
    clusters2 = clusters2[dropdims(mean(nclusters2,dims=2),dims=2) .< 0.001]

    all_not_covered = setdiff(1:nelements(mm1), fields1.binidx)
    x_not_covered = zeros(nelements(mm2))
    w_not_covered = zeros(nelements(mm2))
    for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
       pidx = getindex(qidx,T1)
       vidx = getindex(qidx,T2) 
       if pidx in all_not_covered
            x_not_covered[vidx] += w
            w_not_covered[vidx] += occ
       end
    end
    x_covered = zeros(nelements(mm2), length(clusters1))
    w_covered = zeros(nelements(mm2), length(clusters1))
    for (ii,covered) in enumerate(clusters1)
        # compare firing rates within vis outside the field
        n_covered = 0
        for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
            pidx = getindex(qidx,T1)
            vidx = getindex(qidx,T2)
            if pidx in covered
                #push!(Z_covered, λ)
                n_covered += 1
                x_covered[vidx,ii] += w
                w_covered[vidx,ii] += occ
            end
        end
    end
    (covered = (x=x_covered, w=w_covered), not_covered=(x=x_not_covered, w=w_not_covered))
end

"""
Return all valid indices om `idx` where the first index is not in `cluster1` but the second index is in `cluster2`
"""
function get_conditional_indices(idx::Vector{CartesianIndex{4}}, cluster1::Vector{<:Integer}, cluster2::Vector{<:Integer})
    valid_idx = Int64[]
    for (jj,ii) in enumerate(idx)
        k1 = getindex(ii,1)
        k2 = getindex(ii,2)
        if (k1 in cluster1) && (k2 in cluster2)
            push!(valid_idx,jj)
        end
    end
    valid_idx
end


function get_equivalent_cluster(idx::Vector{CartesianIndex{4}}, cluster1::Vector{<:Integer}, cluster2::Vector{<:Integer},n::Integer, D::AbstractMatrix{<:Real};dims=1)
    valid_idx = get_conditional_indices(idx, cluster1, cluster2)
    get_equivalent_cluster(idx,valid_idx, cluster1,cluster2,n,D;dims=dims)
end
"""
Create a cluster with `n` mmembers from from `cluster1` so that the second index is also in `cluster2`
"""
function get_equivalent_cluster(idx::Vector{CartesianIndex{4}}, valid_idx::Vector{<:Integer}, cluster1::Vector{<:Integer}, cluster2::Vector{<:Integer},n::Integer, D::AbstractMatrix{<:Real};dims=1,rng=Random.default_rng())
    clusters = [cluster1,cluster2]
    @assert length(clusters[dims]) == size(D,1)
    # grab a random index to use as a starting point
    fidx = rand(rng, valid_idx)
    # create a neighborhood
    if dims == 1
        midx = findfirst(cluster1.==getindex(idx[fidx],1))
        pidx = sortperm(D[:,midx])[1:n]
        new_cluster = cluster1[pidx]
    else
        midx = findfirst(cluster2.==getindex(idx[fidx],2))
        pidx = sortperm(D[:,midx])[1:n]
        new_cluster = cluster2[pidx]
    end
    new_cluster
end

function get_conditional_activity(jm::JointMap, cluster1::Vector{<:Integer}, cluster2::Vector{<:Integer},N::Union{Nothing, Int64}=nothing;dims=2)
    # get a set of valid indices, i.e. where elements of both cluster 1 and cluster 2 are present
    if dims==2
        dim_v = 1
        dim_p = 2
    else
        dim_v = 2
        dim_p = 1
    end
    if isnothing(N)
        N = maximum(getindex.(jm.index, dims))
    end
    X = zeros(N)
    W = zeros(N)
    f1 = in(cluster1)
    f2 = in(cluster2)
    for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
        idx1 = getindex(qidx, 1)
        idx2 = getindex(qidx, 2)
        if f1(idx1)  && f2(idx2)
            if dims==2
                vidx = idx1
                pidx = idx2
            else
                vidx = idx2
                pidx = idx1
            end
            X[pidx] += w
            W[pidx] += occ
        end
    end
    X,W
end


# TODO: Create a more barebones version that is easier to test
function conjunctions_new(jm::JointMap, fields1::T1, fields2::T2;nshuffles=1000) where T1 <: AbstractResponseFields where T2 <: AbstractResponseFields
     mm1 = get_mesh(T1, fields1.args[:nrefinements])
    mm2 = get_mesh(T2, fields2.args[:nrefinements])
   
    D = distancematrix(mm1;between_centroids=false)
    # TODO: Get signifiance
    clusters1 = Hippocampus.merge_fields(fields1)
    nclusters1 = get_num_fields(fields1)
    clusters1 = clusters1[dropdims(mean(nclusters1,dims=2),dims=2) .< 0.001]
    clusters2 = Hippocampus.merge_fields(fields2)
    nclusters2 = get_num_fields(fields2)
    clusters2 = clusters2[dropdims(mean(nclusters2,dims=2),dims=2) .< 0.001]

    # distance matrix between points that are not in fields of fields1
    all_not_covered = setdiff(1:nelements(mm1), fields1.binidx)
    Da = D[all_not_covered, :]
    # compute outfield first
    x_not_covered = zeros(nelements(mm2))
    w_not_covered = zeros(nelements(mm2))
    for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
       pidx = getindex(qidx,T1)
       vidx = getindex(qidx,T2) 
       if pidx in all_not_covered
            x_not_covered[vidx] += w
            w_not_covered[vidx] += occ
       end
    end
    λ_outfield = x_not_covered./w_not_covered

    λ_infield = zeros(nelements(mm2), length(clusters1))
    λ_covered = zeros(length(clusters2), length(clusters1))

    for (ii,covered_idx) in enumerate(clusters1)
        x_covered = zeros(nelements(mm2))
        w_covered = zeros(nelements(mm2))
        covered = fields1.binidx[covered_idx]
        for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
            pidx = getindex(qidx,T1)
            vidx = getindex(qidx,T2)
            if pidx in covered
                x_covered[vidx] += w
                w_covered[vidx] += occ
            end
        end
        λ_infield[:,ii] = x_covered./w_covered
        for (j,c) in enumerate(clusters2)
            qidx = fields2.binidx[c]
            _x = mean(x_covered[qidx])
            _w = mean(w_covered[qidx])
            λ_covered[j,ii] = _x./_w
        end
    end

    # now for the sub-sampling
    # grab indices for which element1 is the part of mm1 not covered by cluster 1
    # and element 2 in cluster 2
    
    λ_sub = fill(NaN, 1000, length(clusters2), length(clusters1))
    xx = fill(0.0, nelements(mm2))
    ww = fill(0.0, nelements(mm2))
    for (jj, _cidx2) in enumerate(clusters2)
        qidx = fields2.binidx[_cidx2]
        if T1 <: GazeResponseFields
            cidx1 = all_not_covered
            cidx2 = qidx 
            dims=1
        else
            cidx1 = qidx 
            cidx2 = all_not_covered
            dims=2
        end
        valid_idx = get_conditional_indices(jm.index, cidx1, cidx2)
        vidx1 = getindex.(jm.index[valid_idx],dims)
        # repeatedly grab an an index from 
        for (ii,_cidx1) in enumerate(clusters1)
            for kk in 1:nshuffles
                _vidx = rand(vidx1)
                # build a neighbourhood
                nnidx = all_not_covered[sortperm(Da[:,_vidx])[1:length(_cidx1)]]
                fill!(xx, 0.0)
                fill!(ww, 0.0)
                for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
                    pidx = getindex(qidx,T1)
                    vidx = getindex(qidx,T2)
                    if pidx in nnidx 
                        xx[vidx] += w
                        ww[vidx] += occ
                    end
                end
                λ_sub[kk,jj,ii] = mean(xx[qidx])/mean(ww[qidx])
            end
        end
    end
    λ_covered,λ_sub, λ_infield, λ_outfield
end

"""
    conjunctions2(jm::JointMap, viewidx::AbstractVector{<:Integer}, placeidx::AbstractVector{<:Integer})

Compute the mean firing rate when location was within `placeidx` and the view was in `viewidx`.

Compare to surrogates where the view was not in `view idx` by seelcting random views elicited by the same place idx, but from
outside the view field.
"""
function conjunctions2(jm::JointMap, viewidx::AbstractVector{<:Integer}, placeidx::AbstractVector{<:Integer}, condition_on::Integer=1)
# TODO: Test this!
    # get all view indices experienecd with placeidx
    matchindex(k1,k2) = condition_on == 1 ? (getindex(k1,2)==getindex(k2,2)) : (getindex(k1,1)==getindex(k2,1))
    ffp = in(placeidx)
    ffv = in(viewidx)
    ffc(idx) = ((condition_on==1 && ffv(getindex(idx,1))) || (condition_on==2 && ffp(getindex(idx,2))))
    ffk(idx) = ((condition_on==1 && ffp(getindex(idx,2))) || (condition_on==2 && ffv(getindex(idx,1))))
    in_view_idx = Int64[]
    out_view_idx = Int64[]
    time_in_field = 0.0
    spikes_in_field = 0.0
    time_out_field = 0.0
    spikes_out_field =0.0
    x_covered = 0.0
    w_covered = 0.0
    in_field_matched = Tuple{Int64, Int64, Float64, Float64}[]
    out_field_matched = Tuple{Int64, Int64, Float64, Float64}[]
    for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
        vidx = getindex(qidx,1)
        pidx = getindex(qidx,2)
        if ffk(qidx) # are we in the place/view field?
        #if ffp(pidx)
            if ffc(qidx)
                push!(in_view_idx,vidx)
                # since we need to be both in the place and view field, this is essentially
                # λ|(p=p1, v=p2)
                time_in_field += occ
                spikes_in_field += w
                push!(in_field_matched, (vidx, pidx, w, occ))
            else
                # TODO: If there is a strong imbalance in gaze direction between
                # infield and outfield, we might get induced biases here
                push!(out_view_idx,vidx)
                time_out_field += occ
                spikes_out_field += w
                push!(out_field_matched, (vidx, pidx, w,occ))
            end
        end
    end
    λ_sub = fill(0.0, 1000)
    # TODO: Do we also need to worry about directional bias here?
    # keep an record of which indices where used
    matched_idx = fill(0, length(in_field_matched), 1000)
    for r in 1:1000
        xx = 0.0
        ww = 0.0
        # draw one matched (v,p) from the outfield for each infield
        for (j,vp) in enumerate(in_field_matched)
            # find all outfield combos where the place idx was p
            midx = findall(k->matchindex(k,vp), out_field_matched)
            # grab a random index
            # what if we have no matches?
            if !isempty(midx)
                ridx = rand(midx)
                matched_idx[j,r] = out_field_matched[ridx][condition_on]
                xx += out_field_matched[ridx][3]
                ww += out_field_matched[ridx][4]
            end
        end
        λ_sub[r] = xx/ww
    end
    λ_covered = spikes_in_field/time_in_field
    λ_covered, λ_sub, matched_idx
end

function get_spatial_rate_map(jm::JointMap, view_idx::AbstractVector{<:Integer},N::Integer,trial_idx::AbstractVector{<:Integer}=Int64[])
    xx = zeros(N)
    yy = zeros(N)
    valid_trial = isempty(trial_idx) ? tidx->true : in(trial_idx)
    for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
        vidx = getindex(qidx,1)
        pidx = getindex(qidx, 2)
        tidx = getindex(qidx, 4)
        if (vidx in view_idx) && valid_trial(tidx)
            xx[pidx] += w
            yy[pidx] += occ
        end
    end
    SpatialRateMap(xx,yy)
end

function get_view_rate_map(jm::JointMap, spatial_idx::AbstractVector{<:Integer},N::Integer, trial_idx::AbstractVector{<:Integer}=Int64[])
    xx = zeros(N)
    yy = zeros(N)
    valid_trial = isempty(trial_idx) ? tidx->true : in(trial_idx)
    for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
        vidx = getindex(qidx,1)
        pidx = getindex(qidx, 2)
        tidx = getindex(qidx,4)
        if (pidx in spatial_idx) && valid_trial(tidx)
            xx[vidx] += w
            yy[vidx] += occ
        end
    end
    ViewRateMap(xx,yy)
end

function conjunctions2(jm::JointMap, rf_gaze::Union{GazeResponseFields,GazeResponseFieldsSimple}, rf_spatial::Union{SpatialResponseFields, SpatialResponseFieldsSimple}, condition_on::Integer)
    if rf_gaze.clusters === nothing
        view_clusters = getfields(rf_gaze;cluster_threshold=0.001)
    else
        view_clusters = rf_gaze.clusters
    end
    if rf_spatial.clusters === nothing
        spatial_clusters = getfields(rf_spatial;cluster_threshold=0.001)
    else
        spatial_clusters = rf_spatial.clusters
    end
    if isempty(view_clusters) || isempty(spatial_clusters)
        if condition_on == 1
            λ_infield = SpatialRateMap{Float64}[]
            λ_outfield = zeros(SpatialRateMap{Float64},0)
        else
            λ_infield = ViewRateMap{Float64}[]
            λ_outfield = zeros(ViewRateMap{Float64},0)
        end
        return zeros(0,0), zeros(0,0, 1000), λ_infield, λ_outfield, Matrix{Vector{Int64}}(undef, 0, 0)
    end
    # compute infield/outfield
    if condition_on == 1
        # compute spatial fields conditioned on each of the view clusters
        N = length(rf_spatial.λ)
        all_outfield = setdiff(1:N, reduce(vcat, spatial_clusters))
        λ_outfield = get_spatial_rate_map(jm, all_outfield,N)
        λ_infield = Vector{SpatialRateMap{Float64}}(undef, length(view_clusters))
        for (ii,vc) in enumerate(view_clusters)
            λ_infield[ii] = get_spatial_rate_map(jm, vc,N)
        end
    else   
        N = length(rf_gaze.λ)
        all_outfield = setdiff(1:N, reduce(vcat, view_clusters))
        λ_outfield = get_view_rate_map(jm, all_outfield,N)
        λ_infield = Vector{ViewRateMap{Float64}}(undef, length(spatial_clusters))
        for (ii,sc) in enumerate(spatial_clusters)
            λ_infield[ii] = get_view_rate_map(jm, sc,N)
        end
    end
    λ_covered = zeros(length(spatial_clusters), length(view_clusters))
    λ_sub = zeros(size(λ_covered)..., 1000)
    matched_idx = Matrix{Vector{Int64}}(undef, size(λ_covered)...)
    for (j,vc) in enumerate(view_clusters)
        for (i,sc) in enumerate(spatial_clusters)
            λ_covered[i,j],λ_sub[i,j,:],midx =Hippocampus.conjunctions2(jm, vc, sc,condition_on);
            matched_idx[i,j] = unique(midx[:])
        end
    end
    λ_covered, λ_sub, λ_infield, λ_outfield, matched_idx
end

"""
Condition responses on `field1`
"""
function conjunctions(jm::JointMap, fields1::T1, fields2::T2;nshuffles=1000) where T1 <: AbstractResponseFields where T2 <: AbstractResponseFields
    # T1 <: SpatialResponseFields, T2 <: GazeResponseFields
    mm1 = get_mesh(T1, fields1.args[:nrefinements])
    mm2 = get_mesh(T2, fields2.args[:nrefinements])

    # TODO: Get signifiance
    clusters1 = Hippocampus.merge_fields(fields1)
    nclusters1 = get_num_fields(fields1)
    clusters1 = clusters1[dropdims(mean(nclusters1,dims=2),dims=2) .< 0.001]
    clusters2 = Hippocampus.merge_fields(fields2)
    nclusters2 = get_num_fields(fields2)
    clusters2 = clusters2[dropdims(mean(nclusters2,dims=2),dims=2) .< 0.001]

    all_not_covered = setdiff(1:nelements(mm1), fields1.binidx)
    res = Dict()
    λ_covered = zeros(length(clusters2), length(clusters1))
    λ_sub = zeros(1000, length(clusters2), length(clusters1))
    λ_infield = zeros(nelements(mm2), length(clusters1))
    x_not_covered = zeros(nelements(mm2))
    w_not_covered = zeros(nelements(mm2))
    for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
       pidx = getindex(qidx,T1)
       vidx = getindex(qidx,T2) 
       if pidx in all_not_covered
            x_not_covered[vidx] += w
            w_not_covered[vidx] += occ
       end
    end
    λ_outfield = x_not_covered./w_not_covered
    for (ii,covered_idx) in enumerate(clusters1)
        covered = fields1.binidx[covered_idx]
        not_covered = setdiff(1:nelements(mm1), covered)
        not_covered_sub = [shuffle(all_not_covered)[1:length(covered)] for _ in 1:1000]
        # compare firing rates within vis outside the field
        x_covered = zeros(nelements(mm2))
        w_covered = zeros(nelements(mm2))
        x_not_covered = zeros(nelements(mm2))
        w_not_covered = zeros(nelements(mm2))

        x_not_covered_sub = zeros(nelements(mm2),length(not_covered_sub))
        w_not_covered_sub = zeros(nelements(mm2), length(not_covered_sub))
        n_covered = 0
        for (w,occ,qidx) in zip(jm.weight, jm.occupancy, jm.index)
            pidx = getindex(qidx,T1)
            vidx = getindex(qidx,T2)
            if pidx in covered
                #push!(Z_covered, λ)
                n_covered += 1
                x_covered[vidx] += w
                w_covered[vidx] += occ
            elseif pidx in all_not_covered
                #push!(Z_not_covered, λ)
                for (jj,nc) in enumerate(not_covered_sub)
                    if pidx in nc
                        x_not_covered_sub[vidx,jj] += w
                        w_not_covered_sub[vidx,jj] += occ
                    end

                end
            end
        end
        λ_infield[:,ii] = x_covered./w_covered
        # now we have firing rates for each of view bins conditioned on a particular place field
        # aggregate within each of the view fields
        for (j,c) in enumerate(clusters2)
            qidx = fields2.binidx[c]
            _x = mean(x_covered[qidx])
            _w = mean(w_covered[qidx])
            λ_covered[j,ii] = _x./_w
        end
        for (jj,cluster) in enumerate(clusters2)
            qidx = fields2.binidx[cluster]
            for kk in 1:1000
                _x = mean(x_not_covered_sub[qidx,kk])
                _w = mean(w_not_covered_sub[qidx,kk])
                ll = _x/_w
                λ_sub[kk,jj,ii] = ll
            end
        end
    end
    λ_covered,λ_sub, λ_infield, λ_outfield
end

function process_kwargs(::Type{<:AbstractFieldConjunctions},h::UInt32=zero(UInt32);kwargs...)
    h = process_kwargs(JointMap,h;kwargs...)
    h = process_kwargs(SpatialResponseFields,h;niter=get(kwargs, :niter_place,50), kwargs...)
    h = process_kwargs(GazeResponseFields,h;niter=get(kwargs, :niter_view, 25), kwargs...)
    h
end

function process_kwargs(::Type{PlaceViewConjunction{T1,T2}},h::UInt32=zero(UInt32);kwargs...) where T1 <: Union{SpatialResponseFields, SpatialResponseFieldsSimple} where T2 <: Union{GazeResponseFields, GazeResponseFieldsSimple}
    h = process_kwargs(JointMap,h;kwargs...)
    h = process_kwargs(T1,h;niter=get(kwargs, :niter_place,50), kwargs...)
    h = process_kwargs(T2,h;niter=get(kwargs, :niter_view, 25), kwargs...)
    h
end

function process_kwargs(::Type{ViewPlaceConjunction{T1,T2}},h::UInt32=zero(UInt32);kwargs...) where T2 <: Union{SpatialResponseFields, SpatialResponseFieldsSimple} where T1 <: Union{GazeResponseFields, GazeResponseFieldsSimple}
    h = process_kwargs(JointMap,h;kwargs...)
    h = process_kwargs(T1,h;niter=get(kwargs, :niter_view, 25), kwargs...)
    h = process_kwargs(T2,h;niter=get(kwargs, :niter_place,50), kwargs...)
    h
end

function PlaceViewConjunction(;kwargs...)
    PlaceViewConjunction(SpatialResponseFields, GazeResponseFields;kwargs...)
end

function PlaceViewConjunction(jm::JointMap, rf_spatial::T1, rf_gaze::T2) where T1 <: SpatialResponseFieldsAll where T2 <: GazeResponseFieldsAll
    λ_covered, λ_sub,λ_infield, λ_outfield,matched_idx = conjunctions2(jm, rf_gaze, rf_spatial, 1)
    PlaceViewConjunction{T1,T2}(rf_spatial, rf_gaze, λ_covered, λ_sub,get_rate(λ_infield), get_rate(λ_outfield), matched_idx)
end

function PlaceViewConjunction(::Type{T1}, ::Type{T2};redo=fname->false, do_save=true, load_only=false, kwargs...) where T1 <: Union{SpatialResponseFields, SpatialResponseFieldsSimple} where T2 <: Union{GazeResponseFields, GazeResponseFieldsSimple}
    fname = "place_view_conjunction_new.jld2"
    h = process_kwargs(PlaceViewConjunction{T1,T2};kwargs...)
    if h > 0
        hs = string(h,base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    do_compute = true 
    if !redo(fname) && isfile(fname)
        X = load_jld2(PlaceViewConjunction{T1,T2},fname)
       if isa(X, JLD2.ReconstructedMutable)
            do_compute = true
        else
            do_compute = false
        end
    end
    if do_compute && load_only
        # we just want to skip here
        return nothing
    end
    nshuffles = get(kwargs, :nshuffles, 10_000)
    if do_compute
        jm = JointMap(;kwargs...)
        niter_place = get(kwargs, :niter_place, 50)
        rf_spatial = get_response_fields(T1,nshuffles;niter=niter_place, kwargs...)
        if isa(rf_spatial, JLD2.ReconstructedMutable)
            rf_spatial = get_response_fields(T1,nshuffles;redo=fname->true, niter=niter_place, kwargs...)
        end
        niter_view = get(kwargs, :niter_view, 25)
        rf_gaze = get_response_fields(T2,nshuffles;niter=niter_view, kwargs...)
        if isa(rf_gaze, JLD2.ReconstructedMutable)
            rf_gaze = get_response_fields(T2,nshuffles;redo=fname->true, niter=niter_view, kwargs...)
        end
        λ_covered, λ_sub,λ_infield, λ_outfield,matched_idx = conjunctions2(jm, rf_gaze, rf_spatial, 1)
        X = PlaceViewConjunction{T1,T2}(rf_spatial, rf_gaze, λ_covered, λ_sub,get_rate(λ_infield), get_rate(λ_outfield), matched_idx)
        if do_save
            save_jld2(X,fname)
        end
    end
    X
end

function ViewPlaceConjunction(;kwargs...)
    ViewPlaceConjunction(GazeResponseFields, SpatialResponseFields;kwargs...)
end

function ViewPlaceConjunction(jm::JointMap, rf_gaze::T1, rf_spatial::T2) where T2 <: SpatialResponseFieldsAll where T1 <: GazeResponseFieldsAll
    λ_covered, λ_sub,λ_infield, λ_outfield, matched_idx = conjunctions2(jm, rf_gaze, rf_spatial,2)
    ViewPlaceConjunction{T1,T2}(rf_gaze, rf_spatial, λ_covered, λ_sub,get_rate(λ_infield), get_rate(λ_outfield), matched_idx)
end

function ViewPlaceConjunction(::Type{T1}, ::Type{T2};redo=fname->false, do_save=true, load_only=false, kwargs...) where T1 <: Union{GazeResponseFields, GazeResponseFieldsSimple} where T2 <: Union{SpatialResponseFields, SpatialResponseFieldsSimple}
    fname = "view_place_conjunction.jld2"
    h = process_kwargs(ViewPlaceConjunction{T1,T2};kwargs...)
    if h > 0
        hs = string(h,base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    do_compute = true 
    if !redo(fname) && isfile(fname)
        X = load_jld2(ViewPlaceConjunction{T1,T2},fname)
       if isa(X, JLD2.ReconstructedMutable)
            do_compute = true
        else
            do_compute = false
        end
    end
    if do_compute && load_only
        # we just want to skip here
        return nothing
    end
    if do_compute
        jm = JointMap(;kwargs...)
        niter_place = get(kwargs, :niter_place, 50)
        rf_spatial = get_response_fields(T2,1_000;niter=niter_place, kwargs...)
        if isa(rf_spatial, JLD2.ReconstructedMutable)
            rf_spatial = get_response_fields(T2,1_000;redo=fname->true, niter=niter_place,kwargs...)
        end
        niter_view = get(kwargs, :niter_view, 25)
        rf_gaze = get_response_fields(T1,1_000;niter=niter_view, kwargs...)
        if isa(rf_gaze, JLD2.ReconstructedMutable)
            rf_gaze = get_response_fields(T1,1_000;redo=fname->true, niter=niter_view, kwargs...)
        end
        λ_covered, λ_sub,λ_infield, λ_outfield, matched_idx = conjunctions2(jm, rf_gaze, rf_spatial,2)
        X = ViewPlaceConjunction{T1,T2}(rf_gaze, rf_spatial, λ_covered, λ_sub,get_rate(λ_infield), get_rate(λ_outfield), matched_idx)
        if do_save
            save_jld2(X,fname)
        end
    end
    X
end

function conjunctions(::Type{SpatialResponseFields}, celldir::String;kwargs...)
    jm,rf = cd(celldir) do
        jm = JointMap(;kwargs...)
        rf = get_response_fields(SpatialResponseFields, 10_000;kwargs...)
        jm, rf
    end
    res = conjunctions(jm, rf)
    FieldConjunctions{SpatialResponseFields}(rf, [res[k]["λ_infield"][:] for k in 1:length(res)],
                        [res[k]["λ_outfield"][:] for k in 1:length(res)],
                        [res[k]["sic_infield"] for k in 1:length(res)],
                        [res[k]["sic_outfield"] for k in 1:length(res)],
                        [res[k]["sic_sub"] for k in 1:length(res)])
end

function analyse(jm::JointMap, pvc::PlaceViewConjunction)
    FieldConjunctions(jm, pvc.spatial_fields, pvc.view_fields)
end

function marginalize(::Type{SpatialResponseFields}, X::Matrix{<:Real}, idx)
    dropdims(sum(X[:,idx],dims=2),dims=2)
end

function marginalize(::Type{GazeResponseFields}, X::Matrix{<:Real}, idx)
    dropdims(sum(X[idx,:],dims=1),dims=1)
end

function FieldConjunctions(jm::JointMap, fields1::T1, fields2::T2;smooth=true, smoothing_method=:laplace, α=0.1, niter=100,kwargs...) where T1 <: AbstractResponseFields where T2 <: AbstractResponseFields
    # TODO: Make sure we use the same bin filtering as for fields1 and fields2 here
    mm1 = get_mesh(T1, fields1.args[:nrefinements])
    mm2 = get_mesh(T2, fields2.args[:nrefinements])
    view_clusters = merge_fields(fields2)
    nclusters2 = get_num_fields(fields2)
    view_clusters = view_clusters[dropdims(mean(nclusters2,dims=2),dims=2) .< 0.001]
    spatial_clusters = merge_fields(fields1)
    nclusters1 = get_num_fields(fields1)
    spatial_clusters = spatial_clusters[dropdims(mean(nclusters1,dims=2),dims=2) .< 0.001]
    weight,occupancy = get_maps(jm)
    occupancy_v = dropdims(sum(occupancy,dims=2),dims=2)
    ps = dropdims(sum(occupancy,dims=1),dims=1)
    px = dropdims(sum(weight,dims=1),dims=1)
    # compute the (smoothed) firing rate in the original view field when conditoning on the place
    nvidx = setdiff(findall(occupancy_v.>0), fields2.binidx)
    λ_infield = Matrix{Vector{Float64}}(undef, length(view_clusters), length(spatial_clusters))
    λ_outfield = Vector{Vector{Float64}}(undef, length(spatial_clusters))
    λ = zeros(nelements(mm2), length(spatial_clusters))
    Ls = get_normalize_laplacian(mm2) 
    for (ii,sc) in enumerate(spatial_clusters)
        pidx = fields1.binidx[sc]
        # weighted average, since not all slices are weighted equally
        #xx = weight[:,pidx]*px[pidx]./sum(px[pidx])
        #xx = dropdims(sum(weight[:,pidx],dims=2),dims=2)
        xx = marginalize(T1, weight, pidx)
        ww = marginalize(T1, occupancy, pidx)
        #ww = dropdims(sum(occupancy[:,pidx],dims=2),dims=2)
        #ww = occupancy[:,pidx]*ps[pidx]./sum(ps[pidx])
        # smooth
        xs = laplace_smoothing(xx,Ls, α;niter=niter)
        ws = laplace_smoothing(ww,Ls, α;niter=niter)
        λ[:,ii] = xs./ws
        # Filter out unvisited bins< i.e. where the view occupancy is zero
        λ[occupancy_v.==0] .= NaN
        λ_outfield[ii] = xs[nvidx]./ws[nvidx]
        for (jj,vc) in enumerate(view_clusters)
            vidx = fields2.binidx[vc]
            λ_infield[jj,ii] = xs[vidx]./ws[vidx]
        end
    end
    FieldConjunctions{T1,T2}(fields1, fields2, λ, λ_infield, λ_outfield)
end

function FieldConjunctions(::Type{T1},::Type{T2};do_save=true, redo=fname->false,kwargs...) where T1 <: AbstractResponseFields where T2 <: AbstractResponseFields
    jm = JointMap(;redo=fname->false, do_save=true, kwargs...)
    rf1 = get_response_fields(T1 ,get(kwargs, :nshuffles, 10_000);kwargs...)
    rf2 = get_response_fields(T2 ,get(kwargs, :nshuffles, 10_000);kwargs...)
    FieldConjunctions(jm, rf1, rf2;kwargs...)
end

# Type for doing conditional information; we need this so that we can easily managed the shuffling
struct PlaceAccountingView{T<:Real}
    weight::Matrix{T}
    occupancy::Matrix{T}
    ee::T
    ees::Vector{T}
    args::Dict{Symbol,Any}
end

function process_kwargs(::Type{PlaceAccountingView}, h::UInt32=zero(UInt32);nshuffles=1000, kwargs...)
    h = process_kwargs(JointMap,h;kwargs...)
    h = crc32c(string(:nshuffles=>nshuffles),h)
    h
end

function PlaceAccountingView(vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy, jocc_filtered::JointFilteredOccupancy;nshuffles=1000, kwargs...)
    args = Dict{Symbol,Any}()
    for (k,v) in kwargs
        args[k] = v
    end
    args[:snuffles] = nshuffles
    jm = JointMap(vpvrp, jocc, jocc_filtered)
    method = get(kwargs, :smoothing_method, :laplace)
    α = get(kwargs, :α, 0.1)
    niter = get(kwargs, :niter, 50)
    jml = JointSmoothedMap(jm;method=method, α=α,niter=niter);
    # compute information about place given view
    ee = get_conditional_information(jml.weight, jml.occupancy)
    ees = zeros(nshuffles)
    prog = Progress(nshuffles)
    for i in 1:nshuffles
        jms = JointMap(vpvrp, jocc, jocc_filtered;shuffle_view=true);
        jmsl = JointSmoothedMap(jms;method=method, α=α, niter=niter);
        ees[i] = get_conditional_information(jmsl.weight, jmsl.occupancy)
        ProgressMeter.next!(prog)
    end
    PlaceAccountingView(jml.weight, jml.occupancy, ee, ees, args) 
end

function PlaceAccountingView(;redo=fname=>false, do_save=true, kwargs...)
    fname = "place_accounting_view.jld2"
    h = process_kwargs(PlaceAccountingView;kwargs...)
    if h > 0
        hs = string(h,base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    if !redo(fname) && isfile(fname)
        obj = load_jld2(PlaceAccountingView, fname)
    else
        sessiondir = DPHT.get_level_path("session")
        qdata, jocc = cd(sessiondir) do
            qdata = UnityRaytraceData(;kwargs...)
            jocc = JointOccupancy(;kwargs...)
            qdata, jocc
        end
        jocc_filtered = JointFilteredOccupancy(jocc,qdata;kwargs...)
        vpvrp = ViewAndPlaceRepresentationNew(;kwargs...)
        obj = get_conditional_information(PlaceAccountingView, vpvrp, jocc, jocc_filtered;kwargs...)
        if do_save
            save_jld2(obj, fname)
        end
    end
    obj
end

struct ViewAccountingSpace
end

function isconjunctive(::Type{T1}, ::Type{T2};kwargs...) where T1 <: SpatialResponseFieldsAll where T2 <: GazeResponseFieldsAll
    pvc = PlaceViewConjunction(T1,T2;kwargs...)
    vpc = ViewPlaceConjunction(T2,T1;kwargs...)
    if isempty(pvc.spatial_fields.binidx) || isempty(pvc.view_fields.binidx)
        return false
    end
    pv_threshold = get(kwargs, :pv_threshold, 0.01)
    min_non_covered_ratio = get(kwargs, :min_non_covered_ratio, 1.0)
    A1 = issignificant(pvc;pv_threshold=pv_threshold, min_non_covered_ratio=min_non_covered_ratio)
    A2 = issignificant(vpc;pv_threshold=pv_threshold,min_non_covered_ratio=min_non_covered_ratio)

    return any(A1) || any(A2)
end

## tests
function test_conjunction()
    # we want to create a distribution of cluster that do not include points from view_cluster
     rng = StableRNG(1234)
    testdata_dir = joinpath(@__DIR__, "data","ModelSubject","20260422")
    test_sessiondir = joinpath(testdata_dir, "session01")
    testcell = joinpath(test_sessiondir, "array01/channel001/cell20")
    jm = cd(testcell) do
       Hippocampus.JointMap(;redo=fname->Hippocampus.isolderthan(fname, now(UTC)-Day(6)), do_save=true, nrefinements=(p=3,g=2),min_speed=1.0, min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02, trial_start=2)
    end;
    valid_idx = Hippocampus.get_conditional_indices(jm.index,  rf_gaze.binidx[view_clusters[2]], p_idx)

    #create a view neighborhood
    mm = Hippocampus.get_maze_mesh(;nrefinements=2)
    D = Hippocampus.distancematrix(mm;between_centroids=false)
    # create a view field
    vidx = 34
    view_cluster = sortperm(D[:,vidx] )[1:20]

    # create a spatial field in view 
    m_floor = Hippocampus.floor_topology3(;nrefinements=3)
    spatial_idx = Int64[]
    for l in 1:nelements(m_floor)
        does_intersect = false
        for v in view_cluster
            ss = Segment(centroid(mm[v]), centroid(m_floor[l]))
            # make sure we do not intersect the maze 
            for l2 in 1:nelements(mm)
                # this will always intersect, so skip it
                if l2 == v 
                    continue
                end
                ii = intersects(ss, mm[l2])
                if ii
                    does_intersect = true
                    break
                end
            end
        end
        if does_intersect == false
            push!(spatial_idc, l)
        end
    end
end

function compute_field_distance(pvc::AbstractFieldConjunctions, vpc::AbstractFieldConjunctions;pv_threshold=0.001, min_non_covered_ratio=0.0)
    # get the signficant combinations
    qq1 = issignificant(pvc;pv_threshold=pv_threshold, min_non_covered_ratio=min_non_covered_ratio)
    qq2 = issignificant(vpc;pv_threshold=pv_threshold, min_non_covered_ratio=min_non_covered_ratio)
    qq = qq1.|qq2
    nrefinements = pvc.view_fields.args[:nrefinements]
    mm = get_maze_mesh(;nrefinements=nrefinements.g)
    m_floor = floor_topology3(;nrefinements=nrefinements.p)
    dd = zeros(sum(qq))
    for (jj,ii) in enumerate(findall(qq))
        pidx = pvc.spatial_fields.clusters[getindex(ii,1)]
        μ_place = mean(Point3f.(Tuple.(centroid.(m_floor[pidx]))))
        vidx = pvc.view_fields.clusters[getindex(ii,2)]
        μ_view = mean(Point3f.(Tuple.(centroid.(mm[vidx]))))
        dd[jj] = norm(μ_place - μ_view)
    end
    dd
end

function test_conjunctions(celldirs::Vector{String};redo=fname->false, nruns=1,kwargs...)
    fname = joinpath(@__DIR__, "..","data","surrogate_conjunctions.jld2")
    h = process_kwargs(ViewPlaceConjunction;kwargs...)
    for celldir in celldirs
        h = CRC32c.crc32c(celldir, h)
    end
    if nruns > 1
        h = CRC32c.crc32c(string(:nruns=>nruns),h)
    end
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=> "_$(hs).jld2")
    end
    if !redo(fname) && isfile(fname)
        res = JLD2.load(fname, "results")
    else
        allsessiondirs = DPHT.get_level_path.("session", celldirs)
        sessiondirs = unique(allsessiondirs)
        nrefinements = get(kwargs, :nrefinements, (p=3,g=2))
        m_floor = Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
        mm = get_maze_mesh(;nrefinements=nrefinements.g) 
        dt = get(kwargs, :dt, 0.001)
        niter_spatial = get(kwargs, :niter_spatial, 50)
        niter_gaze = get(kwargs, :niter_gaze, 25)
        res = falses(length(celldirs), nruns)
        prog = Progress(length(celldirs),desc="Computing surrogate conjunctions...")
        for sessiondir in sessiondirs
            cidx = findall(allsessiondirs.==sessiondir)
            qdata, jocc, rpdata = cd(sessiondir) do
                qdata = UnityRaytraceData(raytrace_fname="unityfile_eyelink_new.csv";redo=fname->false)
                jocc = JointOccupancy(;kwargs...)
                rpdata = RippleData()
                qdata, jocc, rpdata
            end
            jocc_filtered = JointFilteredOccupancy(jocc,qdata;kwargs...)
            for (jj, celldir) in enumerate(celldirs[cidx])
                jm,rf_gaze, rf_spatial = cd(celldir) do
                    jm = JointMap(;kwargs...)
                    rf_gaze = get_response_fields(GazeResponseFields, 1_000;niter=niter_gaze, kwargs...)
                    rf_spatial = get_response_fields(SpatialResponseFields, 1_000;niter=niter_spatial, kwargs...)
                    jm, rf_gaze, rf_spatial
                end
                spm = SpatialMapNew(jm, m_floor) 
                spml = SmoothedMap(spm;method=:laplace, α=0.1,niter=50)
                vm = ViewMapNew(jm, mm)
                vml = SmoothedMap(vm;method=:laplace, α=0.1,niter=25)
                # sample
                @showprogress offset=1 desc="Running surrogates..." for rr in 1:nruns
                    jms = simulate_joint_map(qdata, rpdata, jocc, spml, vml;jocc_filtered=jocc_filtered,dt=dt,prog_offset=2)
                    # create conjunction objects
                    vpc = ViewPlaceConjunction(jms, rf_gaze, rf_spatial)
                    pvc = PlaceViewConjunction(jms, rf_spatial, rf_gaze)
                    res[cidx[jj],rr] = any((issignificant(vpc)).|(issignificant(pvc)))
                end
                next!(prog)
            end
        end
        JLD2.save(fname, Dict("celldirs"=>celldirs, "results"=>res, "args"=>kwargs))
    end
    res
end

"""
    get_joint_vs_independent_information(;kwargs...)

Get the difference between the joint spatial information criterion and the sum of the 
individual information criterion for place and view separately. This approximates the
degree of redundancy between the spatial and view responses.

If the difference is positive, then the joint response provides more information about place and view
than observing either on their own would. On the other hand, if the difference is negative, there is a degree
of redundacy in the responses, i.e. they contain the same spatial information.

"""
function get_joint_vs_independent_information(;kwargs...)
    nshuffles = get(kwargs, :nshuffles, 10_000)
    sic_joint = compute_skaggs_sic(JointInformationContent,nshuffles;kwargs...)
    sic_spatial = compute_skaggs_sic(SpatialInformationContent, nshuffles;kwargs...)
    sic_gaze = compute_skaggs_sic(GazeInformationContent, nshuffles;kwargs...)
    x = sic_joint.sic0 - (sic_spatial.sic0 + sic_gaze.sic0)
    xs = sic_joint.sic - (sic_spatial.sic + sic_gaze.sic)
    x,xs
end

function get_joint_vs_independent_information_default()
    kwargs = (smooth=false, nrefinements=(p=0,g=0), min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02, trial_start=2, pv_threshold=0.001, min_speed=1.0)
    get_joint_vs_independent_information(;kwargs...)
end


function find_jointly_connected_regions(jm::JointMap;do_smooth=false, α=0.1, niter_view=25, niter_place=50, debug=true, second_phase=true)
    m_floor = Meshes.Shadow("xy")(floor_topology3(;nrefinements=jm.dims[2]))
    mm = get_maze_mesh(;nrefinements=jm.dims[1])
    # get adjacency matrices
    A_loc = adjacencymatrix(m_floor) 
    A_gaze = adjacencymatrix(mm)
    if do_smooth
        jms = JointSmoothedMap(jm;method=:laplace, α=α, niter_place=niter_place, niter_view=niter_view,trial_filter=i->i%2==0)
        weight = jms.weight
        occupancy = jms.occupancy
        occupancy[jms.unvisited] .= 0.0
        weight[occupancy.==0] .= 0.0
    else
        weight,occupancy = get_maps(jm;trial_filter=i->i%2==0)
    end
    weight,occupancy = permutedims.((weight, occupancy))
    # fit a null model, i.e. with no interactin
    null = _fit_no_conjunction(weight, occupancy)
    fidx = findall(occupancy .> 0)
    score = map(fidx) do f
        first(_joint_scan_score(null.S, null.μ, f.I[1], f.I[2]))
    end
    qidx = collect(1:length(fidx))
    seeds = Tuple{Int64, Int64}[]
    loc_vertices = Vector{Int64}[]
    gaze_vertices = Vector{Int64}[]

    while true
        sidx = argmax(score[qidx])
        if score[qidx[sidx]] <= 0
            break
        end
        pp = fidx[qidx[sidx]]
        push!(seeds, Tuple(pp))
        # grab the highets score pair to use as a seed
        results = joint_spike_region_scan(weight, occupancy, A_loc, A_gaze, [Tuple(pp)];null=null)
        qidx = filter(qidx) do ii
            jj = fidx[ii]
            !(jj.I[1] in results.candidates[1].loc_vertices) && !(jj.I[2] in results.candidates[1].gaze_vertices)
        end
        if isempty(qidx)
            break
        end
        push!(loc_vertices, results.candidates[1].loc_vertices)
        push!(gaze_vertices, results.candidates[1].gaze_vertices)
        if debug
            println("Remaining: $(length(qidx))")
        end
    end
    if second_phase
        # run again, with the seeds from above
        results = joint_spike_region_scan(weight, occupancy, A_loc, A_gaze, seeds;null=null)
        loc_vertices = [candidate.loc_vertices for candidate in results.candidates]
        gaze_vertices = [candidate.gaze_vertices for candidate in results.candidates]
    end

    # apply to held out data
    # we need to fit a new null here
    if do_smooth
        jms = JointSmoothedMap(jm;method=:laplace, α=α, niter_place=niter_place, niter_view=niter_view,trial_filter=i->i%2==1)
        weight = jms.weight
        occupancy = jms.occupancy
        occupancy[jms.unvisited] .= 0.0
        weight[occupancy.==0] .= 0.0
    else
        weight,occupancy = get_maps(jm;trial_filter=i->i%2==1)
    end
    weight,occupancy = permutedims.((weight, occupancy))
    null = _fit_no_conjunction(weight, occupancy)
    held_out_score = zeros(length(loc_vertices))
    for (ii,(_loc_vertices, _gaze_vertices)) in enumerate(zip(loc_vertices, gaze_vertices))
        held_out_score[ii] = first(_joint_scan_score(null.S, null.μ, _loc_vertices, _gaze_vertices)) 
    end
    loc_vertices, gaze_vertices, held_out_score
end

function find_jointly_connected_regions(;do_smooth=true, α=0.1, niter_view=25, niter_place=50, debug=false, second_phase=true, nruns=500, kwargs...)
    fname = "joint_connected_regions.jld2"
    h = process_kwargs(JointMap;kwargs...)
    h = CRC32c.crc32c(string(:do_smooth=>do_smooth),h)
    h = CRC32c.crc32c(string(:niter_view=>niter_view),h)
    h = CRC32c.crc32c(string(:niter_place=>niter_place),h)
    h = CRC32c.crc32c(string(:second_phase=>second_phase),h)
    h = CRC32c.crc32c(string(:nruns=>nruns),h)

    if h > 0
        hs = string(h,base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    if isfile(fname)
        mdata = JLD2.load(fname)
        loc_vertices = mdata["loc_vertices"]
        gaze_vertices = get(mdata, "gaze_vertices", get(mdata, "gaze_veritces", Int64[]))
        held_out_score = mdata["held_out_score"]
        max_score = mdata["max_score"]
        max_size_loc = mdata["max_size_loc"]
        max_size_gaze = mdata["max_size_gaze"]
    else
        qdata, rpdata, jocc, jocc_filtered = cd(DPHT.process_level("session")) do
            qdata = UnityRaytraceData(raytrace_fname="unityfile_eyelink_new.csv")
            rpdata = RippleData()
            jocc = JointOccupancy(;kwargs...)
            jocc_filtered = JointFilteredOccupancy(jocc, qdata;kwargs...)
            qdata, rpdata, jocc, jocc_filtered
        end
        nrefinements = get(kwargs, :nrefinements, (p=3,g=2))
        m_floor = Meshes.Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
        mm = get_maze_mesh(;nrefinements=nrefinements.g)
        jm = JointMap(;kwargs...)
        spm = SpatialMapNew(jm, m_floor)
        vm = ViewMapNew(jm,mm)
        vms = SmoothedMap(vm;method=:laplace, α=0.1, niter=niter_view)
        spms = SmoothedMap(spm;method=:laplace, α=0.1, niter=niter_place)
        loc_vertices, gaze_vertices, held_out_score =  Hippocampus.find_jointly_connected_regions(jm;do_smooth=do_smooth, niter_view=niter_view, niter_place=niter_place,second_phase=second_phase, debug=debug)  
        max_size_loc, max_size_gaze, max_score = Hippocampus.run_joint_surrogates(qdata, rpdata, jocc, spms, vms,jocc_filtered;nruns=nruns, second_phase=second_phase)
        mdata = Dict("loc_vertices"=>loc_vertices,
                      "gaze_vertices"=>gaze_vertices,
                      "held_out_score"=>held_out_score,
                      "max_size_loc"=>max_size_loc,
                      "max_size_gaze"=>max_size_gaze,
                      "max_score"=>max_score)
        tag!(mdata)
        JLD2.save(fname, mdata)
    end
    (loc_vertices=loc_vertices, gaze_vertices=gaze_vertices, held_out_score=held_out_score,
    max_size_loc=max_size_loc, max_size_gaze=max_size_gaze, max_score=max_score)
end

function run_joint_surrogates(qdata, rpdata, jocc, spms, vms, jocc_filtered;nruns=100,second_phase=true, do_smooth=true)
    max_size_gaze = fill(0, nruns)
    max_size_loc = fill(0, nruns)
    max_score = fill(0.0, nruns)
    i = 1
    prog = Progress(nruns)
    while i <= nruns
        try
            jm_surrogate = simulate_joint_map(qdata, rpdata, jocc, spms, vms;jocc_filtered=jocc_filtered,prog_offset=1)
            loc_vertices, gaze_vertices, held_out_score =  find_jointly_connected_regions(jm_surrogate;do_smooth=do_smooth,debug=false,second_phase=second_phase) 
            for (score,_loc_vertices, _gaze_vertices) in zip(held_out_score,loc_vertices, gaze_vertices)
                max_size_gaze[i] = max(max_size_gaze[i], length(_gaze_vertices))
                max_size_loc[i] = max(max_size_loc[i], length(_loc_vertices))
                max_score[i] = max(max_score[i], score)
            end
            #end
        catch ee
        else
            next!(prog)
            i += 1
        end
    end
    max_size_loc, max_size_gaze, max_score
end

function test_case(place_seed::Integer, view_seed::Integer;λ0=5.0, interaction_type=:non_linear)
    m_floor = Meshes.Shadow("xy")(floor_topology3(;nrefinements=3))
    Lf = get_normalize_laplacian(m_floor)
    mm = get_maze_mesh(;nrefinements=2)
    Lm = get_normalize_laplacian(mm)

    place_field = grow_region(place_seed, adjacencymatrix(m_floor), 7)
    λ_place = fill(0.0, nelements(m_floor))
    λ_place[place_seed] = λ0 
    λ_place_s = laplace_smoothing(λ_place, Lf, 0.1;niter=50)

    view_field = grow_region(view_seed, adjacencymatrix(mm), 9)
    λ_view = fill(0.0, nelements(mm))
    λ_view[view_seed]  = λ0 
    λ_view_s = laplace_smoothing(λ_view, Lm, 0.1;niter=25)

    # create a joint rate map
    if interaction_type == :non_linear
        λ = permutedims(exp.(λ_view_s.*λ_place_s'))
    else
        λ = permutedims(λ_view_s.*λ_place_s')
    end
    # scale
    λ = 0.1 .+ 9.9*(λ .- minimum(λ))./(maximum(λ)-minimum(λ))
end

"""
Create a conjunction test case for the current sesiosn directory by findin
combinations of place and view occupancy that are far apart
"""
function test_case(;kwargs...)
    qdata = UnityRaytraceData(raytrace_fname="unityfile_eyelink_new.csv") 
    rpdata = RippleData()
    jocc = JointOccupancy(;kwargs...)
    test_case(qdata, rpdata, jocc;kwargs...)
end

function test_case(qdata, rpdata, jocc;min_occupancy=1.0, λ0=5.0, interaction_type=:non_linear, min_dist=11.0,nruns=100, niter_view=25, niter_place=50, do_smooth=true, kwargs...)
    jocc_filtered = JointFilteredOccupancy(jocc, qdata;kwargs...)

    nrefinements=get(kwargs, :nrefinements, (p=3,g=2))
    occupancy = get_occupancy_map(jocc;nrefinements=nrefinements)
    idx = findall(occupancy .> min_occupancy)
    # find non-trivial occupancies
    mm = get_maze_mesh(;nrefinements=nrefinements.g)
    m_floor = floor_topology3(;nrefinements=nrefinements.p)
    D = [norm(centroid(mm[i]) - centroid(m_floor[j])) for i in 1:nelements(mm), j in 1:nelements(m_floor)]
    midx = argmax(D[idx])
    if Meshes.ustrip(D[idx[midx]]) < min_dist
        error("Minimum distance not fulfilled")
    end
    place_seed = getindex(idx[midx],2)
    view_seed = getindex(idx[midx],1)

    λ = test_case(place_seed, view_seed;λ0=λ0,interaction_type=interaction_type)
    # wrap
    Λ = DirectPlaceViewRateMap(λ)

    # generate a joint surrogate map
    jm_surrogate = simulate_joint_map(qdata, rpdata, jocc, Λ ;jocc_filtered=jocc_filtered, prog_offset=prog_offset)

    # run joint region finding algorithm
    loc_vertices, gaze_vertices, held_out_score = find_jointly_connected_regions(jm_surrogate;do_smooth=do_smooth, second_phase=false, debug=false)

    # create surrogates from the marginals
    vm = ViewMapNew(jm_surrogate,mm)
    vms = SmoothedMap(vm;method=:laplace, α=0.1, niter=niter_view)
    spm = SpatialMapNew(jm_surrogate, Shadow("xy")(m_floor))
    spms = SmoothedMap(spm;method=:laplace, α=0.1, niter=niter_place)
    max_size_loc, max_size_gaze, max_score = run_joint_surrogates(qdata, rpdata, jocc, spms, vms,jocc_filtered;do_smooth=do_smooth,nruns=nruns, second_phase=false,prog_offset=prog_offset)

    (jm=jm_surrogate, Λ=Λ, loc_vertices=loc_vertices, gaze_vertices=gaze_vertices, held_out_score=held_out_score,
     max_size_loc=max_size_loc, max_size_gaze=max_size_gaze, max_score=max_score, true_conjunction=(view_seed, place_seed))
end

function aggregate_test_case(qdata, rpdata, jocc;nfolds=50,kwargs...)
    nsig = zeros(nfolds)
    noverlap = zeros(nfolds)
    prog = Progress(nfolds)
    for ii in 1:nfolds
        results = test_case(qdata, rpdata,jocc;prog_offset=1, kwargs...)
        midx = findall(results.held_out_score .> percentile(results.max_score, 95))
        #how many contain the original seeds
        view_seed, place_seed = results.true_conjunction
        noverlap[ii] = sum([(view_seed in results.gaze_vertices[k])&&(place_seed in results.loc_vertices[k]) for k in midx]) 
        nsig = length(midx)
        next!(prog)
    end
    nsig, noverlap
end


## plots
function plot_conjunction_old(pvc::PlaceViewConjunction,idx=1;smooth=true,smoothing_method=:laplace, α=0.1, niter=100)

    # find the significant clusters
    view_clusters = merge_fields(pvc.view_fields)
    nclusters1 = get_num_fields(pvc.view_fields)
    view_clusters = view_clusters[dropdims(mean(nclusters1,dims=2),dims=2) .< 0.001]
    spatial_clusters = merge_fields(pvc.spatial_fields)
    nclusters2 = get_num_fields(pvc.spatial_fields)
    spatial_clusters = spatial_clusters[dropdims(mean(nclusters2,dims=2),dims=2) .< 0.001]
    mm = get_mesh(GazeResponseFields, pvc.view_fields.args[:nrefinements])
    mm2 = floor_topology3(;nrefinements=pvc.spatial_fields.args[:nrefinements].p)
    # translate down
    mm2 = Translate(0.0, 0.0, -20.0)(mm2)
    bbc = find_boundary(mm2, pvc.spatial_fields.binidx[spatial_clusters[idx]])
    if smooth
        # this is a bit clunky; we need to recompute weight and occupancy separately
        jm = cd(pvc.spatial_fields.args[:dir]) do
            # TODO: Make sure we use the correct parameters here
            JointMap()
        end
        jml = JointSmoothedMap(jm;method=:laplace, α=0.1, niter=100)
        ps = dropdims(sum(jml.occupancy,dims=1),dims=1)
        px = dropdims(sum(jml.weight,dims=1),dims=1)
        ccidx = pvc.spatial_fields.binidx[spatial_clusters[idx]] 
        X = jml.weight[:,ccidx]*px[ccidx]
        Y = jml.occupancy[:,ccidx]*ps[ccidx]
         λ_infield = X./Y
        _,occupancy = get_maps(jm)
        occ =  occupancy[:,ccidx]*ps[ccidx]
        λ_infield[occ.==0] .= NaN

        uccidx = setdiff(1:nelements(mm2), pvc.spatial_fields.binidx)
        X = jml.weight[:,uccidx]*px[uccidx]
        Y = jml.occupancy[:,uccidx]*ps[uccidx]
         λ_outfield = X./Y
        _,occupancy = get_maps(jm)
        occ =  occupancy[:,uccidx]*ps[uccidx]
        λ_outfield[occ.==0] .= NaN

    else
        λ_infield = pvc.λ_infield[:,idx]
        λ_outfield = pvc.λ_outfield
    end
     A = issignificant(pvc, pv_threshold=0.01)[:,idx]
    pidx = findall(A)
    scolor = fill(:black, length(A))
    scolor[pidx] .= :red
    cr = extrema([filter(isfinite, λ_infield);filter(isfinite, λ_outfield)])
    with_theme(plot_theme) do
        fig = Figure()
        Label(fig[1,1], "In field", tellwidth=false)
        Label(fig[1,2], "Out of field", tellwidth=false)
        lscene1 = LScene(fig[2,1], show_axis=false)
        plotmesh!(lscene1, mm;color=λ_infield,colorrange=cr,showsegments=true)
        lscene2 = LScene(fig[2,2], show_axis=false)
        plotmesh!(lscene2, mm;color=λ_outfield,colorrange=cr)
        # indicate the original view fields
        for lscene in [lscene1, lscene2]
            for (kk,vc) in enumerate(view_clusters)
                bb = find_boundary(mm, pvc.view_fields.binidx[vc])
                viz!(lscene, bb;color=scolor[kk])
            end
            viz!(lscene, mm2;color=:lightgray)
            viz!(lscene, bbc;color=:black)
        end
        # indicate the place field
        link_cameras_lscene(fig)
        # separate axis to show distribution of firing rate within each field
        ax3 = Axis(fig[2,3])
        yy = Float64[]
        xx = Float64[]
        for ii in 1:size(pvc.λ_sub,2)
            _yy = filter(isfinite, pvc.λ_sub[:,ii,idx])
            append!(yy, _yy)
            append!(xx, fill(ii, length(_yy)))
        end
        boxplot!(ax3, xx,yy;show_outliers=false)
        scatter!(ax3, 1:size(pvc.λ_covered,1), pvc.λ_covered[:,idx], color=scolor)
        ax3.yaxisposition = :right
        ax3.leftspinevisible = false
        ax3.rightspinevisible = true
        ax3.ylabel = "Firing rate [Hz]"
        colsize!(fig.layout, 3, Relative(0.25))
        fig
    end
    #plot_conjunction(mm, pvc.spatial_fields.binidx[spatial_clusters[1]], pvc.view_fields.binidx[view_clusters[1]])
end

"""
Plot view conditioned on place
"""
function plot_conjunction(pvc::PlaceViewConjunction,vidx=1, pidx::Union{Nothing, AbstractVector{<:Integer}}=nothing;smooth=true,smoothing_method=:laplace, α=0.1, niter=100,floor_offset=-20,colormap=:rain,_plot_theme=plot_theme, mazecolor=:lightgray,non_covered_idx::Union{Vector{Vector{Int64}}, Nothing}=nothing, figsize=(992,500), boxplot_width=75, boxplot_extra=25, show_non_sig=true, kwargs...)
    if isnothing(pidx)
        pidx = 1:size(pvc.λ_covered,1)
    end
    nrefinements = get(pvc.view_fields.args,:nrefinements,(p=3,g=2))
    # find the significant clusters
    view_clusters = getfields(pvc.view_fields)
    spatial_clusters = getfields(pvc.spatial_fields)
    mm2 = get_mesh(GazeResponseFields, nrefinements)
    bbc = find_boundary(mm2, view_clusters[vidx])
    ppc = view_clusters[vidx]
    # get all points not part of a view field
    if non_covered_idx === nothing
        _nppc = reduce(vcat, [view_clusters[c] for c in 1:length(view_clusters)])
        _nppc = setdiff(1:nelements(mm2), _nppc)
        nppc = Vector{Vector{Int64}}(undef, size(pvc.λ_covered,1))
        for i in 1:length(nppc)
            nppc[i] = _nppc
        end
    else
        nppc = non_covered_idx
    end
    nppc = pvc.non_covered_idx[:,vidx]
    mm = floor_topology3(;nrefinements=nrefinements.p)
    # translate down
    mm = Translate(0.0, 0.0, 3*floor_offset)(mm)
    if smooth
        # this is a bit clunky; we need to recompute weight and occupancy separately
        jm = cd(pvc.spatial_fields.args[:dir]) do
            # TODO: Make sure we use the correct parameters here
            JointMap()
        end
        # joint smooth
        # this might be OK just for visualizing 
        jml = JointSmoothedMap(jm;method=:laplace, α=0.1, niter=100)
        ps = dropdims(sum(jml.occupancy,dims=2),dims=2)
        px = dropdims(sum(jml.weight,dims=2),dims=2)
        ccidx = view_clusters[vidx]
        #X = dropdims(mean(jml.weight[ccidx,:],dims=1),dims=1)
        X = jml.weight[ccidx,:]'*px[ccidx]
        Y = jml.occupancy[ccidx,:]'*ps[ccidx]
        #Y = dropdims(mean(jml.occupancy[ccidx,:],dims=1),dims=1)
        #res = get_conditional_activity(jm, pvc.view_fields, pvc.spatial_fields)
        λ_infield = X./Y
        _,occupancy = get_maps(jm)
        occ =  occupancy[ccidx,:]'*ps[ccidx]
        λ_infield[occ.==0] .= NaN
        #Xuc = vec(laplace_smoothing(res.not_covered.x, Ls, α;niter=niter))
        #Yuc = vec(laplace_smoothing(res.not_covered.w, Ls, α;niter=niter))
        uccidx = setdiff(1:nelements(mm2), reduce(vcat, view_clusters))
        #X = dropdims(mean(jml.weight[uccidx,:],dims=1),dims=1)
        #Y = dropdims(mean(jml.occupancy[uccidx,:],dims=1),dims=1)
        X = jml.weight[uccidx,:]'*px[uccidx]
        Y = jml.occupancy[uccidx,:]'*ps[uccidx]
        occ =  occupancy[uccidx,:]'*ps[uccidx]
        λ_outfield = X./Y
        λ_outfield[occ.==0] .= NaN
    else
        λ_infield = pvc.λ_infield[:,vidx]
        λ_outfield = pvc.λ_outfield
    end
    A = issignificant(pvc, pv_threshold=get(kwargs, :pv_threshold, 0.01))[:,vidx]
    sidx = findall(A)
    scolor = fill(:black, length(A))
    qcolor = [:salmon, :firebrick, :goldenrod2, :orange]
    scolor[sidx] .= qcolor[1:length(sidx)]
    scolorp = parse.(Colorant, scolor)
    cr = extrema([filter(isfinite, λ_infield);filter(isfinite, λ_outfield)])
    with_theme(_plot_theme) do
        (w,h) = figsize
        fig = Figure(size=(w,h))
        Label(fig[1,1], "In field", tellwidth=false)
        Label(fig[1,2], "Out of field", tellwidth=false)
        lscene1 = LScene(fig[2,1], show_axis=false)
        viz!(lscene1, mm;color=mazecolor)
        viz!(lscene1, mm;color=λ_infield,colorrange=cr,colormap=colormap)
        plot_pillars!(lscene1;floor_offset=3*floor_offset)
        lscene2 = LScene(fig[2,2], show_axis=false)
        viz!(lscene2, mm;color=mazecolor)
        viz!(lscene2, mm;color=λ_outfield,colorrange=cr, colormap=colormap)
        plot_pillars!(lscene2;floor_offset=3*floor_offset)

        # indicate the original view fields
        Z_infield = fill(NaN, nelements(mm2))
        Z_infield[ppc] .= 1.0
        Z_outfield = fill(NaN, nelements(mm2))
        C_outfield = Vector{eltype(scolorp)}(undef, nelements(mm2))
        alpha_outfield = fill(1.0, nelements(mm2))
        # TODO: Mix colors for those elements that overlap?
        nn_outfield = fill(0, nelements(mm2), length(nppc))
        if show_non_sig
            for (jj,vv) in enumerate(nppc[pidx])
                zvv = Z_outfield[vv]
                fidx = isfinite.(zvv)
                Z_outfield[vv][fidx] .+= jj
                Z_outfield[vv][(~).(fidx)] .= jj 
                nn_outfield[vv,jj] .+= 1
            end
        else
            # since we are just sh
            # we could still have more than one signifcant field
            # just show the non-view field bins associated with one particular place field
        end
        # decide colors
        overlap = Vector{Vector{Int64}}(undef, nelements(mm2))
        for jj in axes(nn_outfield,1)
            _idx = findall(nn_outfield[jj,:] .> 0)
            overlap[jj] = _idx
            if length(_idx)==1
                # might want to use a different color here; we are conditioning on "not the view field"
                # so maybe just gray?
                C_outfield[jj] = scolorp[first(_idx)]
                C_outfield[jj] = parse(Colorant, :gray45)
            elseif length(_idx) > 1
                C_outfield[jj] = sum(nn_outfield[jj,_idx].*scolorp[_idx])/sum(nn_outfield[jj,_idx])
            else
                C_outfield[jj] = parse(Colorant, mazecolor)
                alpha_outfield[jj] = 0.0
            end
        end
        for lscene in [lscene1, lscene2]
            for (kk,bc) in enumerate(spatial_clusters[pidx])
                if show_non_sig || A[pidx[kk]]
                    bb = find_boundary(mm, bc)
                    viz!(lscene, bb;color=scolor[kk], segmentsize=3.0)
                end
            end
        end
        hide_ceiling = get(kwargs, :hide_ceiling, false)
        indicate_north = get(kwargs, :indicate_north, false)
        showsegments = get(kwargs, :showsegments, true)
        segmentcolor = get(kwargs, :segmentcolor, mazecolor)
        for lscene in [lscene1, lscene2]
            # indicate the view vields
            if showsegments
                plotmesh!(lscene, mm2;alpha=0, showsegments=true, segmentcolor=segmentcolor,floor_offset=-10, ceiling_offset=10,hide_ceiling=hide_ceiling, indicate_north=indicate_north)
            else
                plotmesh!(lscene, mm2;color=mazecolor, showsegments=false, floor_offset=-10, ceiling_offset=10,hide_ceiling=hide_ceiling, indicate_north=indicate_north)
            end
            #viz!(lscene, bbc;color=:black)
        end
        plotmesh!(lscene1, mm2;color=Z_infield,showsegments=false, floor_offset=floor_offset, ceiling_offset=10, colormap=[:goldenrod1], hide_ceiling=hide_ceiling, indicate_north=indicate_north)
        plotmesh!(lscene2, mm2;color=C_outfield,alpha=alpha_outfield, showsegments=false, floor_offset=floor_offset, ceiling_offset=10, hide_ceiling=hide_ceiling, indicate_north=indicate_north)
        # indicate the place field
        link_cameras_lscene(fig)
        # separate axis to show distribution of firing rate within each field
        lg3 = GridLayout(fig[2,3])
        if show_non_sig
            #aaidx = [1:length(A);]
            aaidx = pidx
        else
            aaidx = sidx
        end
        axes3 = [Axis(lg3[1,ii],xgridvisible=false, ygridvisible=false) for ii in 1:length(aaidx)]
        boxplot_width = boxplot_width*length(aaidx) + boxplot_extra 
        for (ii,_ax) in zip(aaidx,axes3)
            _yy = filter(isfinite, pvc.λ_sub[ii,vidx,:])
            _xx = fill(1.0, length(_yy))
            boxplot!(_ax, _xx, _yy, color=:gray45,show_outliers=false)
            if A[ii]
                marker = :star5
            else
                marker = :circle
            end
            scatter!(_ax, [1.0], [pvc.λ_covered[ii,vidx]], color=:goldenrod1, marker=marker)
            #append!(yy, _yy)
            #append!(xx, fill(ii, length(_yy)))
            _ax.yaxisposition = :right
            if ii < length(A)
                _ax.yticklabelsvisible = true 
                _ax.yticksvisible = true 
            end
            _ax.ylabel = "Firing rate within place field [Hz]"
            _ax.rightspinevisible = true 
            _ax.leftspinevisible = false
            _ax.xticksvisible = false
            _ax.xticklabelsvisible = false
            _ax.bottomspinevisible = false
        end
        # TODO I think we just have separate axes here since we are not really interested in comparing across
        #boxplot!(ax3, xx,yy;show_outliers=false,colormap=scolorp,color=xx)
        #ax3.xticklabelsvisible = false
        #ax3.xticksvisible = false
        #jax3.bottomspinevisible = false
        #marker = fill(:circle, length(scolor))
        #marker[pidx] .= :star5
        #scatter!(ax3, 1:size(pvc.λ_covered,1), pvc.λ_covered[:,idx], color=scolor, marker=marker)
        #ax3.yaxisposition = :right
        #ax3.leftspinevisible = false
        #ax3.rightspinevisible = true
        #ax3.ylabel = "Firing rate within place field [Hz]"

        # legend
        bbox = lift(fig.scene.viewport) do vp 
            _w,_h = vp.widths
            BBox((_w-boxplot_width)/2-100, (_w-boxplot_width)/2+100, 10, 150)
        end
        # TODO: Identify the mixture
        # the pure colors all come from scolorp 
        used_colors = C_outfield[alpha_outfield.>0]
        unique_used_colors = unique(used_colors)
        unique_idx = [findfirst(used_colors.==c) for c in unique_used_colors]
        used_overlap = overlap[alpha_outfield.>0]
        unique_used_overlap = used_overlap[unique_idx]

        allcolors = [parse(Colorant, :goldenrod1)]
        alllabels = ["View field"]

        for (cc,ov) in zip(unique_used_colors, unique_used_overlap)
            if length(ov) == 1
                push!(alllabels, "Out field $(first(ov))")
            else
                sq = join(string.(ov), " & ")
                push!(alllabels, "Out field $(sq)") 
            end
            push!(allcolors, cc)
        end
        Legend(fig, bbox=bbox, [MarkerElement(color=c, marker=:rect) for c in allcolors], alllabels, halign=:center)
        colsize!(fig.layout, 3, boxplot_width)
        fig
    end
end

function plot_conjunction(mm::SimpleMesh, place_field_idx, gaze_field_idx,res)
    m_floor = Translate(0.0, 0.0, -30.0)(floor_topology3())
    z_floor = zeros(nelements(m_floor))

    z_gaze = zeros(nelements(mm))
    z_gaze[gaze_field_idx] .= 1.0
    with_theme(plot_theme) do
        fig = Figure()
        ax1 = LScene(fig[2,1], show_axis=false)
        ax2 = LScene(fig[2,3], show_axis=false)
        ax3 = LScene(fig[2,5], show_axis=false)
        plotmesh!(ax1, mm;color=res["λ_outfield"], floor_offset=-15, ceiling_offset=10,colormap=:binary,showsegments=true,segmentcolor=:lightgray)
        fill!(z_floor, 1.0)
        z_floor[place_field_idx] .= 0.0
        viz!(ax1, m_floor;color=z_floor, colormap=:binary,showsegments=true, segmentcolor=:lightgray)
        Colorbar(fig[2,2], colorrange=extrema(filter(isfinite, res["λ_outfield"])), colormap=:binary,label="Firing rate [Hz]")
        plotmesh!(ax2, mm;color=res["λ_infield"], floor_offset=-15, ceiling_offset=10,colormap=:binary,showsegments=true,segmentcolor=:lightgray)
        fill!(z_floor, 0.0)
        z_floor[place_field_idx] .= 1.0
        viz!(ax2, m_floor;color=z_floor, colormap=:binary,showsegments=true, segmentcolor=:lightgray)
        Colorbar(fig[2,4], colorrange=extrema(filter(isfinite, res["λ_infield"])), colormap=:binary,label="Firing rate [Hz]")
        Label(fig[1,1], "Out of field", tellwidth=false)
        Label(fig[1,3], "In field", tellwidth=false)

        plotmesh!(ax3, mm;color=z_gaze, floor_offset=-15, ceiling_offset=10,colormap=:binary,showsegments=true,segmentcolor=:lightgray)


        link_cameras_lscene(fig)
        fig
    end
end

function plot_conjunction(fj::FieldConjunctions{SpatialResponseFields}, fields::GazeResponseFields, idx=1)
    nrefinements = fj.fields.args[:nrefinements]
    mm = get_maze_mesh(;nrefinements=nrefinements.g)
    m_floor = Translate(0.0, 0.0, -30.0)(floor_topology3(;nrefinements=nrefinements.p))
    z_floor = zeros(nelements(m_floor))
    clusters = merge_fields(fj.fields)
    place_field_idx = fj.fields.binidx[clusters[idx]]
    gaze_field_idx = fields.binidx
    z_gaze = zeros(nelements(mm))
    z_gaze[gaze_field_idx] .= 1.0
    with_theme(plot_theme) do
        fig = Figure()
        ax1 = LScene(fig[2,1], show_axis=false)
        ax2 = LScene(fig[2,3], show_axis=false)
        ax3 = LScene(fig[2,5], show_axis=false)
        plotmesh!(ax1, mm;color=fj.λ_outfield[idx], floor_offset=-15, ceiling_offset=10,colormap=:binary,showsegments=true,segmentcolor=:lightgray)
        fill!(z_floor, 1.0)
        z_floor[place_field_idx] .= 0.0
        viz!(ax1, m_floor;color=z_floor, colormap=:binary,showsegments=true, segmentcolor=:lightgray)
        Colorbar(fig[2,2], colorrange=extrema(filter(isfinite, fj.λ_outfield[idx])), colormap=:binary,label="Firing rate [Hz]")
        plotmesh!(ax2, mm;color=fj.λ_infield[idx], floor_offset=-15, ceiling_offset=10,colormap=:binary,showsegments=true,segmentcolor=:lightgray)
        fill!(z_floor, 0.0)
        z_floor[place_field_idx] .= 1.0
        viz!(ax2, m_floor;color=z_floor, colormap=:binary,showsegments=true, segmentcolor=:lightgray)
        Colorbar(fig[2,4], colorrange=extrema(filter(isfinite, fj.λ_infield[idx])), colormap=:binary,label="Firing rate [Hz]")
        Label(fig[1,1], "Out of field", tellwidth=false)
        Label(fig[1,3], "In field", tellwidth=false)
        Label(fig[1,5], "View and place fields", tellwidth=false)

        plotmesh!(ax3, mm;color=z_gaze, floor_offset=-15, ceiling_offset=10,colormap=:binary,showsegments=true,segmentcolor=:lightgray)
        viz!(ax3, m_floor;color=z_floor, colormap=:binary,showsegments=true, segmentcolor=:lightgray)
        link_cameras_lscene(fig)
        fig
    end
end

function plot_conjunctions(pvc::PlaceViewConjunction)
    vm = get_rate_map(pvc.view_fields)
    spm = get_rate_map(pvc.spatial_fields)
end

function plot_conjunctions(fj::FieldConjunctions)
    (nrows,ncols) = size(fj.λ_infield)
    with_theme(plot_theme) do
        fig = Figure(size=(1267, 742))
        for c in 1:ncols
            for r in 1:nrows
                if nrows > ncols
                    lg = GridLayout(fig[c,r])
                else
                    lg = GridLayout(fig[r,c])
                end
                plot_conjunctions!(lg, fj, c,r)
            end
        end
        fig
    end

end

function plot_conjunctions(fj::FieldConjunctions,args...)
    with_theme(plot_theme) do
        fig = Figure()
        lg = GridLayout(fig[1,1])
        plot_conjunctions!(lg, fj,args...)
        fig
    end
end

function plot_conjunctions!(lg, fj::FieldConjunctions{SpatialResponseFields,GazeResponseFields},pidx=1,vidx=1;indicate_view_field=true)
    lscene = LScene(lg[1,1], show_axis=false)
    mm = get_mesh(GazeResponseFields,fj.fields2.args[:nrefinements])
    plotmesh!(lscene, mm;color=:lightblue, ceiling_offset=10, floor_offset=-10, colormap=:binary)
    plotmesh!(lscene, mm;color=fj.λ[:,pidx], ceiling_offset=10, floor_offset=-10, colormap=:binary)
    if indicate_view_field
        plot_response_fields!(lscene, fj.fields2, vidx;ceiling_offset=10, floor_offset=-10)
    end
    # indicate the place field we are using
    m_floor = Translate(0.0, 0.0, -25)(Hippocampus.floor_topology3(;nrefinements=fj.fields1.args[:nrefinements].p))
    clusters = merge_fields(fj.fields1)
    Z = fill(NaN, nelements(m_floor))
    Z[fj.fields1.binidx[clusters[pidx]]] .= 1.0
    viz!(m_floor;color=:lightblue)
    viz!(m_floor;color=Z,colormap=:binary)
    # show distribution of rates within and outside of the view fields
    ax = Axis(lg[1,2])
    ax.yaxisposition = :right
    ax.bottomspinevisible = false
    ax.xticksvisible = false
    ax.yticksvisible = true
    ax.xticks = ([1,2], ["Outfield", "Infield"])
    ax.xticklabelrotation = -π/5
    ax.leftspinevisible = false
    ax.rightspinevisible = true
    ax.ylabel = "Firing rate [Hz]"
    xx = fill(1.0, length(fj.λ_outfield[pidx]))
    append!(xx, fill(2.0, length(fj.λ_infield[vidx,pidx])))
    yy = fj.λ_outfield[pidx]
    append!(yy, fj.λ_infield[vidx,pidx])
    bbx = boxplot!(ax, xx, yy, color=:darkgray,show_outliers=false, show_notch=true)
    colsize!(lg, 2, 100)
    # TODO: Indicate significance
    h = MannWhitneyUTest(fj.λ_outfield[pidx], fj.λ_infield[vidx,pidx])
    pv = pvalue(h;tail=:left)
    if pv < 0.001
        tt = "**"
    elseif pv < 0.01
        tt = "*"
    else
        tt = "ns"
    end
    ymax = maximum(bbx.q5s[])
    ymin = minimum(bbx.q1s[])
    Δy = ymax-ymin
    ylims!(ax, ymin-0.1*Δy, ymax+0.2*Δy)
    bracket!(ax, 1, ymax, 2, ymax, offset=5, text=tt,style=:square)
end

function plot_conjunctions!(lg, fj::FieldConjunctions{GazeResponseFields,SpatialResponseFields},pidx=1,vidx=1;indicate_view_field=true)
    lscene = LScene(lg[1,1], show_axis=false)
    mm = get_mesh(GazeResponseFields,fj.fields1.args[:nrefinements])
    plotmesh!(lscene, mm;color=:lightblue, ceiling_offset=10, floor_offset=-10, colormap=:binary)
    
    # indicate the place field we are using
    m_floor = Translate(0.0, 0.0, -25)(Hippocampus.floor_topology3(;nrefinements=fj.fields2.args[:nrefinements].p))
    clusters = merge_fields(fj.fields1)
    Z = fill(NaN, nelements(mm))
    Z[fj.fields1.binidx[clusters[pidx]]] .= 1.0
    plotmesh!(lscene, mm;color=Z, ceiling_offset=10, floor_offset=-10, colormap=:binary)

    viz!(m_floor;color=:lightblue)
    viz!(m_floor;color=fj.λ[:,pidx],colormap=:binary)
    if indicate_view_field
        plot_response_fields!(lscene, fj.fields2, vidx;offset=-25)
    end
    # show distribution of rates within and outside of the view fields
    ax = Axis(lg[1,2])
    ax.yaxisposition = :right
    ax.bottomspinevisible = false
    ax.xticksvisible = false
    ax.yticksvisible = true
    ax.xticks = ([1,2], ["Outfield", "Infield"])
    ax.xticklabelrotation = -π/5
    ax.leftspinevisible = false
    ax.rightspinevisible = true
    ax.ylabel = "Firing rate [Hz]"
    xx = fill(1.0, length(fj.λ_outfield[pidx]))
    append!(xx, fill(2.0, length(fj.λ_infield[vidx,pidx])))
    yy = fj.λ_outfield[pidx]
    append!(yy, fj.λ_infield[vidx,pidx])
    bbx = boxplot!(ax, xx, yy, color=:darkgray,show_outliers=false, show_notch=true)
    colsize!(lg, 2, 100)
    # TODO: Indicate significance
    h = MannWhitneyUTest(fj.λ_outfield[pidx], fj.λ_infield[vidx,pidx])
    pv = pvalue(h;tail=:left)
    if pv < 0.001
        tt = "**"
    elseif pv < 0.01
        tt = "*"
    else
        tt = "ns"
    end
    ymax = maximum(bbx.q5s[])
    ymin = minimum(bbx.q1s[])
    Δy = ymax-ymin
    ylims!(ax, ymin-0.1*Δy, ymax+0.2*Δy)
    bracket!(ax, 1, ymax, 2, ymax, offset=5, text=tt,style=:square)
end

function plot_response_fields!(lg::GridLayout, pvc::AbstractFieldConjunctions;pv_threshold=0.001, min_non_covered_ratio=2.0, kwargs...)
    sidx = issignificant(pvc;pv_threshold=pv_threshold, min_non_covered_ratio=min_non_covered_ratio)
    isidx = findall(sidx)
    plot_response_fields!(lg, pvc,isidx;kwargs...)
end

function plot_response_fields!(lg::GridLayout, pvc::AbstractFieldConjunctions,clusteridx::Vector{CartesianIndex{2}};kwargs...)
    plot_response_fields!(lg, pvc.spatial_fields, pvc.view_fields;clusteridx=clusteridx, kwargs...)
end


function plot_joint_maps!(ax::Axis, lscene::LScene, vidx::AbstractVector{<:Integer}, pidx::AbstractVector{<:Integer};nrefinements=(p=3,g=2),_plot_theme=plot_theme, kwargs...)
    m_floor = Meshes.Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
    mm = get_maze_mesh(;nrefinements=nrefinements.g)
    color = get(kwargs, :color, :red)
    plotpoints!(ax, pidx, m_floor;color=color)
    plotpoints!(lscene, vidx,mm;color=color)
end

function plot_joint_maps(vidx::AbstractVector{<:Integer}, pidx::AbstractVector{<:Integer};kwargs...)
    plot_joint_maps([vidx],[pidx];kwargs...)
end

function plot_joint_maps(vidx::AbstractVector{<:AbstractVector{<:Integer}}, pidx::AbstractVector{<:AbstractVector{<:Integer}};_plot_theme=plot_theme, kwargs...)
    nrefinements = get(kwargs, :nrefinements, (p=3,g=2))
    m_floor = Meshes.Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
    mm = get_maze_mesh(;nrefinements=nrefinements.g)
    with_theme(_plot_theme) do
        fig = Figure()
        ax = Axis(fig[1,1], aspect=1)
        hidedecorations!(ax)
        hidespines!(ax)
        viz!(ax, m_floor;color=:lightgray)
        plot_pillars!(ax)
        lscene = LScene(fig[1,2], show_axis=false)
        plotmesh!(lscene, mm; showsegments=true, segmentcolor=:lightgray, hide_ceiling=true, indicate_north=false, color=fill(NaN, nelements(mm)))
        plot_pillars!(lscene)
        colors = to_colormap(:tab20)
        for (ii,(_vidx, _pidx)) in enumerate(zip(vidx, pidx))
            plot_joint_maps!(ax, lscene, _vidx, _pidx;color=colors[mod1(ii, 20)], kwargs...)
        end
        colsize!(fig.layout, 1, Aspect(1,1))
        fig
    end
end