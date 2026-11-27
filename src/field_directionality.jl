using LinearAlgebra

struct DirectionFiltered
    anglebins::AbstractVector{<:Real}
    weight::Vector{Dict{CartesianIndex{4}, Float64}}
    occupancy::Vector{Dict{CartesianIndex{4}, Float64}}
    index::Vector{Vector{CartesianIndex{5}}}
end

struct CardinalPlaceFieldDirectionality{T<:Real}
    directions::Vector{Symbol}
    weight::Array{T,3}
    occupancy::Array{T,3}
    ee::Vector{T}
    ees::Matrix{T}
    args::Dict{Symbol,Any}
end

function issignificant(card::CardinalPlaceFieldDirectionality{T};pv_threshold=0.05, tail=:right) where T <: Real
    res = fill(false, length(card.ee))
    for i in 1:length(res)
        vidx = isfinite.(card.ees[i,:])
        l,u = percentile(card.ees[i,vidx], [100*pv_threshold, 100*(1-pv_threshold)])
        if tail == :both
            res[i] = card.ee[i] < l || card.ee[i] > u
        elseif tail == :right
            res[i] = card.ee[i] > u
        elseif tail == :left
            res[i] = card.ee[i] < l
        else
            error("`tail` should `:left`, `:right`, or `:both`, noth $(tail)")
        end
    end
    res
end

function CardinalPlaceFieldDirectionality(gidx::DirectionFiltered;nshuffles=1000, kwargs...)
     m_floor = Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=3));
    Ls = get_normalize_laplacian(m_floor)
    X,Y = get_joint_cardinal_prob(gidx)
    Xs = laplace_smoothing(X, Ls, 0.1;niter=50); 
    Ys = laplace_smoothing(Y, Ls, 0.1;niter=50); 

    ees = zeros(size(X,3),nshuffles)
    ee = zeros(size(X,3))
    for j in 1:size(X,3)
        ee[j]= get_conditional_information(Xs[:,:,j],Ys[:,:,j])
    end
    for i in 1:nshuffles
        X,Y = get_joint_cardinal_prob(gidx;do_shuffle=true)
        Xs = laplace_smoothing(X, Ls, 0.1;niter=50); 
        Ys = laplace_smoothing(Y, Ls, 0.1;niter=50); 
        for j in 1:size(X,3)
            ees[j,i] = get_conditional_information(Xs[:,:,j],Ys[:,:,j])
        end
    end
    CardinalPlaceFieldDirectionality{Float64}([:North, :South, :East, :West], X,Y, ee, ees, Dict{Symbol,Any}())
end

function CardinalPlaceFieldDirectionality(;redo=fname->false, do_save=true, nshuffles=1000, kwargs...)
    fname = "cardinal_place_field_directionality.jld2"
    h = process_kwargs(CardinalPlaceFieldDirectionality;nshuffles=nshuffles, kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    if isfile(fname) && !redo(fname)
        card = load_jld2(CardinalPlaceFieldDirectionality, fname)
    else
        gidx = DirectionFiltered(;kwargs...)
        card = CardinalPlaceFieldDirectionality(gidx;nshuffles=nshuffles)
        if do_save
            save_jld2(card, fname)
        end
    end
    card
end

function issignificant_old(gidx::DirectionFiltered;smooth=true, α=0.1, niter=1,pv_threshold=0.01)
    λ = get_direction_tuning(gidx;smooth=smooth, niter=niter, α=α) 
    z = λ.*exp.(gidx.anglebins*im)
    pv = zeros(size(z,2))
    for i in axes(z,2)
        pv[i] = pvalue(RayleighTest(filter(x->abs(x)>0, z[:,i])))
    end
    pv .< pv_threshold
end

function get_pvalue(gidx::DirectionFiltered;smooth=true, α=0.1, niter=1,nruns=1000, kwargs...)
    μr0,ϕ0 = get_directional_tuning_strength(gidx;smooth=smooth, α=α,niter=niter,kwargs...)
    μr = zeros(length(μr0),nruns)
    for i in 1:nruns
        μr[:,i],_ = get_directional_tuning_strength(gidx;do_shuffle=true, smooth=smooth, α=α, niter=niter, kwargs...)
    end
    pv = zeros(length(μr0))
    for i in 1:length(pv)
        if sum(isfinite.(μr[i,:])) > 20
            k = Makie.KernelDensity.kde(μr[i,:],boundary=(0,1))
            xx = sort(μr[i,:])
            cc = sum(pdf(k,xx[xx.<=μr0[i]]))/sum(pdf(k,xx))
            pv[i] = 1-cc
        end
    end
    pv
end

function issignificant(gidx::DirectionFiltered;smooth=true, α=0.1, niter=1,nruns=10000,kwargs...)
    μr0,ϕ0 = get_directional_tuning_strength(gidx;smooth=smooth, α=α,niter=niter,kwargs...)
    μr = zeros(length(μr0),nruns)
    for i in 1:nruns
        μr[:,i],_ = get_directional_tuning_strength(gidx;do_shuffle=true, smooth=smooth, α=α, niter=niter, kwargs...)
    end
    res = fill(false, length(μr0))
    # TODO: Maybe do some kind of interpolation here so that we can evaluate
    #       this with arbitrary p-values
    for i in 1:length(res)
        pp = percentile(μr[i,:], 100*(1-α))
        res[i] = μr0[i] > pp
    end
    res
end

function issignificant_param(gidx::DirectionFiltered;pv_threshold=0.01,kwargs...)
    pv = get_pvalue(gidx;kwargs...)
    pv .< pv_threshold
end

function get_directional_tuning_strength(gidx;idx=1:length(gidx.anglebins), kwargs...)
    λ = get_direction_tuning(gidx;idx=idx, kwargs...)
    get_directional_tuning_strength(λ, gidx.anglebins)
end

function get_directional_tuning_strength(λ::Matrix{<:Real}, anglebins::AbstractVector{<:Real})
    z = λ.*exp.(anglebins*im)
    μr = zeros(size(λ,2))
    ϕ = zeros(size(λ,2))
    for i in axes(λ,2)
        _z = filter(x->abs(x)>0, z[:,i])
        zm = sum(_z)/sum(abs.(_z))
        ϕ[i] = angle(zm)
        μr[i] = abs(zm)
    end
    μr,ϕ
end

abstract type AbstractDirection end
struct East <: AbstractDirection end
Base.string(::Type{East}) = "East"
struct West <: AbstractDirection end
Base.string(::Type{West}) = "West"
struct North <: AbstractDirection end
Base.string(::Type{North}) = "North"
struct South <: AbstractDirection end
Base.string(::Type{South}) = "South"

function get_direction(gidx::DirectionFiltered, ::Type{East};Δθ=π/3)
    union(findall(gidx.anglebins .> π - Δθ/2), findall(gidx.anglebins .< -π+Δθ/2))
end

function get_arrow(mm::SimpleMesh, ::Type{East})
    (-2.5, 0.0,0.0), (5.0, 0.0, 0.0)
end

function get_direction(gidx, ::Type{West};Δθ=π/3)
    union(findall(0 .<= gidx.anglebins .< Δθ/2), findall(-Δθ/2 .<= gidx.anglebins .< 0))
end

function get_arrow(mm::SimpleMesh, ::Type{West})
    (2.5, 0.0,0.0), (-5.0, 0.0, 0.0)
end

function get_direction(gidx, ::Type{North};Δθ=π/3)
    findall( π/2 - Δθ/2 .<= gidx.anglebins .< π/2 + Δθ/2)
end

function get_arrow(mm::SimpleMesh, ::Type{North})
    (0.0, -2.5, 0.0), (0.0, 5.0, 0.0)
end

function get_direction(gidx, ::Type{South};Δθ=π/3)
    findall( -π/2 - Δθ/2 .< gidx.anglebins .<= -π/2 + Δθ/2)
end

function get_arrow(mm::SimpleMesh, ::Type{South})
    (0.0, 2.5, 0.0), (0.0, -5.0, 0.0)
end



function get_view_rate_map(dd::DirectionFiltered, nbins)
    X = zeros(nbins)
    Y = zeros(nbins)
    for k in keys(dd.occupancy)
        k1 = getindex(k,1)
        Y[k1] += dd.occupancy[k] 
        X[k1] += get(dd.weight, k, 0.0)
    end
    X, Y
end

function get_view_rate_map(dd::DirectionFiltered, ii::Integer, nbins, directions::Vector{Vector{Int64}})
    nq = length(directions)
    X = zeros(nbins, nq)
    Y = zeros(nbins, nq)
    for k in keys(dd.occupancy[ii])
        k1 = getindex(k,1)
        k4 = getindex(k,4)
        for (jj,kr) in enumerate(directions)
            if k4 in kr
                Y[k1,jj] += dd.occupancy[ii][k] 
                X[k1,jj] += get(dd.weight[ii],k,0.0)
                break
            end
        end
    end
    X, Y
end

function get_view_rate_map(occupancy::Dict{CartesianIndex{4},Float64}, weight::Dict{CartesianIndex{4},Float64}, view_place_dir_idx::Vector{NTuple{3,Int64}};smooth=false, smoothing_method=:laplace, α=0.1, niter=100)
   # TODO: Make this more general 
    mm = Hippocampus.get_maze_mesh(;nrefinements=2);
    X = zeros(nelements(mm))
    Y = zeros(nelements(mm))
    for (k,v) in occupancy
        (vidx,pidx,hidx,lidx) = Tuple(k)
        if (vidx,pidx,lidx) in view_place_dir_idx
            Y[vidx] += v
            X[vidx] += get(weight, k, 0.0)
        end
    end
    if smooth
        Ls = get_normalize_laplacian(mm)
        X = laplace_smoothing(X, Ls,α;niter=niter)
        Ys = laplace_smoothing(Y, Ls,α;niter=niter)
    else
        Ys = Y
    end
    λ = X./Ys
    λ[Y.==0] .= NaN
    λ[:]
end

"""
    get_direction(pos::Matrix{<:Real}, mm::SimpleMesh, binidx::Vector{<:Integer})

Csompute the directional vector through the field characteried by `binidx`
"""
function get_direction(pos::Matrix{<:Real}, mm::SimpleMesh, binidx::AbstractVector{<:Integer})
    kn = KNearestSearch(mm,1)
    entered = 0 
    exited = 0
    for (ii,_pos) in enumerate(eachcol(pos))
        _idx,dd = searchdists(Meshes.Point(_pos...), kn)
        idx = first(_idx)
        if entered == 0
            if idx in binidx
                entered = ii 
            end
        end
        if entered > 0 && exited == 0
            if (!in(binidx))(idx)
                exited = ii-1 # we want the last point inside the field
                break # we found the exist; stop processing
            end
        end
    end
    if entered > 0
        # if the field was not exited at all, just use the last point
        if exited == 0
            exited = size(pos,2)-1
        end
    end
    return entered,exited 
end

function get_direction(pos::Vector{<:Matrix{<:Real}}, args...)
    n = length(pos)
    idx0 = fill(0,n) 
    idx1 = fill(0,n) 
    for (ii,_pos) in enumerate(pos)
        idx0[ii], idx1[ii] = get_direction(_pos[1:2,:], args...)
    end
    idx0,idx1
end

function get_direction(udata::UnityData, args...)
    nt = numtrials(udata) 
    p0 = zeros(2,nt)
    p1 = zeros(2,nt)
    for i in 1:nt
        tu,posx,posy,_ = get_trial(udata, i;trial_start=2)
        p0[:,i], p1[:,i] = get_direction(permutedims([posx posy]), args...)
    end
    p0,p1
end

function DirectionFiltered(qdata::UnityRaytraceData, vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy, mm::SimpleMesh, rf::SpatialResponseFields;trial_start=1,only_full_traversal=false, kwargs...)
    nt = numtrials(qdata)
    θbins = range(-π, stop=π, length=24)
    clusters = merge_fields(mm, rf.binidx)
    if isempty(rf.clusters)
        clusters = getfields(rf;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
    else
        clusters = rf.clusters
    end
    nclusters = length(clusters)
    gidx = Vector{Vector{CartesianIndex{5}}}(undef, nclusters)
    deltaT = Vector{Vector{Float64}}(undef, nclusters)
    nspikes = Vector{Vector{Float64}}(undef, nclusters)
    weight = Vector{Dict{CartesianIndex{4}, Float64}}(undef, nclusters)
    occupancy = Vector{Dict{CartesianIndex{4},Float64}}(undef, nclusters)
    for i in 1:length(clusters)
        gidx[i] = CartesianIndex{5}[]
        weight[i] = Dict{CartesianIndex{4}, Float64}()
        occupancy[i] = Dict{CartesianIndex{4}, Float64}()
        deltaT[i] = Float64[]
        nspikes[i] = Float64[]
    end
    for i in 1:nt
        for (ll,idx) in enumerate(clusters)
            # find the first point at which the field is entered and when it is exited
            tg,gaze,pos, fixmask,fo = get_trial(qdata,i;trial_start=trial_start);
            idx0,idx1 = get_direction(pos[1:2,:], mm,idx)
            if only_full_traversal && idx1==length(tg)-1
                # skip this trial if we did not see a full traversal, i.e. if idx1 is at the penultimate step
                continue
            end
            # debug: check the number of times the field is visited
            qmidx = jocc.index[i][vpvrp.placeviewidx[i]]
            # TODO: Also get the gaze for these positions
        
            if idx1 >= idx0 > 0
                v = qdata.position[i][1:2,idx1] - qdata.position[i][1:2,idx0]
                # get direction of travel
                θ = atan(v[2],v[1])
                l = searchsortedfirst(θbins, θ)
                # get the mesh bin indices
                # we actually do not want this; we want all the bins, not just the ones with spikes
                #this is the subset with spikes

                # occupancy
                # @show length(jocc.index[i]), idx0, idx1
                qpidx = jocc.index[i][idx0:idx1]
                tt = qdata.timestamps[i]
                for (jj,qp) in zip(idx0:idx1, qpidx)
                    if qp == CartesianIndex(0,0,0)
                        # skip invalid bins
                        continue
                    end
                    
                    Δt = tt[jj+1]-tt[jj]
                    # since we have filtered out invalid bins above, we do not need to worry about gaps here
                    kk = CartesianIndex(qp[1], qp[2], qp[3], l)
                    occupancy[ll][kk] = get(occupancy[ll], kk, 0.0) + Δt
                    #if time point jj had a spike
                    vv = findfirst(vpvrp.placeviewidx[i].==jj)
                    if vv !== nothing
                        weight[ll][kk] = get(weight[ll], kk, 0.0) + 1.0
                        push!(nspikes[ll], 1.0)
                    else
                        push!(nspikes[ll],0.0)
                    end
                    push!(gidx[ll], CartesianIndex(qp[1], qp[2], qp[3], l, i))
                    push!(deltaT[ll], Δt)
                end
            end
        end
    end
    obj = DirectionFiltered(θbins, weight, occupancy, gidx )
    return obj
end

function process_kwargs(::Type{DirectionFiltered},h::UInt32=zero(UInt32);only_full_traversal=false, kwargs...)
    h = process_kwargs(UnityRaytraceData,h;kwargs...)
    h = process_kwargs(ViewAndPlaceRepresentationNew,h;kwargs...)
    h = process_kwargs(JointOccupancy,h;kwargs...)
    h = process_kwargs(SpatialResponseFields,h;kwargs...)
    if only_full_traversal
        h = crc32c(string(:only_full_traversal=>true),h)
    end
    h
end

function process_kwargs(::Type{CardinalPlaceFieldDirectionality},h::UInt32=zero(UInt32);nshuffles=10000, kwargs...)
    h = process_kwargs(DirectionFiltered,h;kwargs...)
    h = crc32c(string(:nshuffles=>nshuffles),h)
    h
end

function DirectionFiltered(;redo=fname->false, do_save=true,kwargs...)
    h = process_kwargs(DirectionFiltered;kwargs...)
    fname = "direction_filtered_placefields.jld2"
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    if !redo(fname) && isfile(fname)
        obj = load_jld2(DirectionFiltered,fname)
        #hack: I have no idea why  this is needed
        if !isa(obj, DirectionFiltered)
            obj = first(obj)
        end
    else
        nrefinements = get(kwargs, :nrefinements, (p=3,g=2))
        m_floor = Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
        sessiondir = DPHT.get_level_path("session")
        qdata, jocc = cd(sessiondir) do
            qdata = UnityRaytraceData(;kwargs...)
            jocc = JointOccupancy(;kwargs...)
            # TODO: Also deal with other filtering here
            qdata, jocc
        end
        vpvrp = ViewAndPlaceRepresentationNew(;kwargs...)
        rf_spatial = get_response_fields(SpatialResponseFields, 10_000;kwargs...)
        obj = DirectionFiltered(qdata, vpvrp, jocc, m_floor, rf_spatial;kwargs...)
        if do_save
            save_jld2(obj, fname)
        end
    end
    obj
end

function get_directionality(qdata::UnityRaytraceData, vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy, rf::T) where T <: AbstractResponseFields
    mm = get_mesh(T, rf.args[:nrefinements])
    clusters = merge_fields(rf)
    nt = numtrials(qdata)
    λ = fill(NaN, nt, length(clusters))
    θ = fill(NaN, nt, length(clusters))
    gaze = Matrix{Matrix{Float64}}(undef, nt, length(clusters))
    for (ii,cluster) in enumerate(clusters)
        λ[:,ii], θ[:,ii],gg = get_directionality(qdata, vpvrp, mm, rf.binidx[cluster]) 
        for j in 1:nt
            if isassigned(gg, j, ii)
                gaze[j,ii] = gg[j,ii]
            end
        end
    end
    λ, θ, gaze
end

function get_direction_tuning(gidx::DirectionFiltered;idx=1:length(gidx.anglebins), do_shuffle=false, smooth=false, α=0.1, niter=1, spikes_only=false, occupancy_only=false,kwargs...)
    nc = length(gidx.index)
    X = zeros(length(gidx.anglebins),nc)
    Y = zeros(length(gidx.anglebins),nc)
    # TODO: Can we sub-sample here?
    for j in 1:nc
        for (k,v) in gidx.occupancy[j]
            if do_shuffle
                l = rand(1:length(gidx.anglebins))
            else
                l = getindex(k,4)
            end
            Y[l,j] += v
            if k in keys(gidx.weight[j])
                X[l,j] += gidx.weight[j][k]
            end
        end
    end
    if smooth
        Ls = get_normalize_laplacian(size(X,1))
        X = permutedims(laplace_smoothing(permutedims(X[idx,:]), Ls, α;niter=niter))
        Y = permutedims(laplace_smoothing(permutedims(Y[idx,:]), Ls, α;niter=niter))
    else
        X = X[idx,:]
        Y = Y[idx,:]
    end
    if spikes_only
        return X
    elseif occupancy_only
        return Y
    end
    X ./ Y
end

function get_cardinal_direction_tuning(gidx::DirectionFiltered;do_shuffle=false)
    direction_label = Symbol.([North, South, East, West])
    directions = [get_direction(gidx, d) for d in [North, South, East, West]]
    # group spike counts by cardinal directions
    # TODO: Do not use cardinal directions here (necessarily); rather use the main axis of the field
    # But for now just do this
    spike_count = Dict{Symbol,Vector{Float64}}()
    occupancy = Dict{Symbol,Vector{Float64}}()
    λ = Dict{Symbol,Vector{Float64}}()
    i = 1
    for (k,v) in gidx.occupancy[i]
        qidx = getindex(k,4)
        lidx = findfirst([in(d)(qidx) for d in directions])
        if lidx === nothing
            continue
        end
        dl = direction_label[lidx]
        if !(dl in keys(occupancy))
            spike_count[dl] = Float64[]
            occupancy[dl] = Float64[]
            λ[dl] = Float64[]
        end 
        push!(occupancy[dl], v)
        if k in keys(gidx.weight[i])
            push!(spike_count[dl],gidx.weight[i][k])
            push!(λ[dl], gidx.weight[i][k]/v)
        end
    end
    spike_count, occupancy, λ
end

function get_major_axis_direction_tuning_alt(gidx::DirectionFiltered,rf::SpatialResponseFields;do_shuffle=false)
    v = get_major_axis(rf)
    spike_count = Vector{Dict{Symbol,Vector{Float64}}}(undef, size(v,2))
    occupancy = Vector{Dict{Symbol,Vector{Float64}}}(undef, size(v,2))
    λ = Vector{Dict{Symbol,Vector{Float64}}}(undef, size(v,2))
    for i in 1:length(gidx.occupancy)
        spike_count[i] = Dict{Symbol,Vector{Float64}}()
        occupancy[i] = Dict{Symbol,Vector{Float64}}()
        λ[i] = Dict{Symbol,Vector{Float64}}()
        θ = atan(v[2],v[1])
        # grab a 60 degree cone around θ
        bidx1 = findall(cos.(gidx.anglebins .- θ) .> cos(π/6))
        f1 = in(bidx1)
        # grab a 60 degree cone around the opposite direction
        bidx2 = findall(cos.(gidx.anglebins .- (θ-π)) .> cos(π/6))
        f2 = in(bidx2)
        for (k,v) in gidx.occupancy[i]
            qidx = getindex(k,4)
            if f1(qidx)
                dl = :forward
            elseif f2(qidx)
                dl = :backward
            else
                continue
            end
            if !(dl in keys(occupancy[i]))
                spike_count[i][dl] = Float64[]
                occupancy[i][dl] = Float64[]
                λ[i][dl] = Float64[]
            end 
            push!(occupancy[i][dl], v)
            if k in keys(gidx.weight[i])
                push!(spike_count[i][dl],gidx.weight[i][k])
                push!(λ[i][dl], gidx.weight[i][k]/v)
            else
                push!(λ[i][dl], 0.0)
            end
        end
    end
    spike_count, occupancy, λ
end

struct MajorAxisDirectionTuning{T<:Real}
    v::Matrix{T} # direciton for each place field
    μ::Matrix{T} # location of each place field
    ms::Vector{T} # size of each field
    spike_count_forward::Vector{Vector{T}}
    spike_count_reverse::Vector{Vector{T}}
    occupancy_forward::Vector{Vector{T}}
    occupancy_reverse::Vector{Vector{T}}
    trialidx_forward::Vector{Vector{Int64}}
    trialidx_reverse::Vector{Vector{Int64}}
    spatial_clusters::Union{Nothing, Vector{Vector{Int64}}}
    args::Dict{Symbol,Any}
end

function MajorAxisDirectionTuning(v,μ,ms, spf, spr, of, or, tf, tr)
    MajorAxisDirectionTuning(v,μ,ms,spf,spr,of,or,tf,tr,nothing, Dict{Symbol,Any}())
end

function process_kwargs(::Type{MajorAxisDirectionTuning},h::UInt32=zero(UInt32);kwargs...)
    h = process_kwargs(SpatialResponseFields,h;kwargs...)
    h = process_kwargs(DirectionFiltered, h;kwargs...)
    h
end

function get_major_axis_direction_tuning(gidx::DirectionFiltered,rf::SpatialResponseFields,jocc::JointOccupancy, vpvrp::ViewAndPlaceRepresentationNew,qdata::UnityRaytraceData;do_shuffle=false,trial_start=2)
    v,μ,ms, spatial_clusters = get_major_axis(rf)
    spike_count = Float64[]
    spike_count_1 = Vector{Vector{Float64}}(undef, size(v,2))
    spike_count_2 = Vector{Vector{Float64}}(undef, size(v,2))
    occupancy_1 = Vector{Vector{Float64}}(undef, size(v,2))
    occupancy_2 = Vector{Vector{Float64}}(undef, size(v,2))
    trialidx_forward = Vector{Vector{Int64}}(undef, size(v,2))
    trialidx_reverse = Vector{Vector{Int64}}(undef, size(v,2))
    occupancy = Float64[]
    sindex = CartesianIndex{5}[]
    for i in 1:length(spike_count_1)
        spike_count_1[i] = Float64[]
        spike_count_2[i] = Float64[]
        occupancy_1[i] = Float64[]
        occupancy_2[i] = Float64[]
        trialidx_forward[i] = Int64[]
        trialidx_reverse[i] = Int64[]
        θ = atan(v[2,i],v[1,i])
        bidx1 = findall(cos.(gidx.anglebins .- θ) .> cos(π/6))
        f1 = in(bidx1)
        # grab a 60 degree cone around the opposite direction
        bidx2 = findall(cos.(gidx.anglebins .- (θ-π)) .> cos(π/6))
        f2 = in(bidx2)
        # get all the trials
        gindex = gidx.index[i]
        trialidx= sort(unique(getindex.(gindex, 5)))
        for tidx in trialidx

            timestamps,gaze,pos, fixmask,fo = get_trial(qdata,tidx;trial_start=trial_start);
            placeviewidx = vpvrp.placeviewidx[tidx]
            # find the corresponding indices in jocc
            idx1 = [CartesianIndex(k[1],k[2],k[3]) for k in filter(q->(q[5]==tidx)&(f1(q[4])), gindex)]
            vidx1 = findall(in(idx1), jocc.index[tidx])

            idx2 = [CartesianIndex(k[1],k[2],k[3]) for k in filter(q->(q[5]==tidx)&(f2(q[4])), gindex)]
            vidx2 = findall(in(idx2), jocc.index[tidx])
            # vidx1/2 now contains all points for this trial where the subject was within the spatial field and moving either along
            # the major axis (1) or opposite to the major axis (2)
            # for each of them, grap the occupancy and the spike count
            # TODO: Do we want a trial by trial measure here instead? 
            #       That is, the activity for each trial that the subject pass through
            #       the field either in the forward or reverse direction
            if !isempty(vidx1)
                push!(occupancy_1[i], sum(timestamps[vidx1.+1] - timestamps[vidx1]))
                push!(spike_count_1[i], sum(in(placeviewidx).(vidx1)))
                push!(trialidx_forward[i], tidx)
            end
            if !isempty(vidx2)
                push!(spike_count_2[i], sum(in(placeviewidx).(vidx2)))
                push!(occupancy_2[i], sum(timestamps[vidx2.+1] - timestamps[vidx2]))
                push!(trialidx_reverse[i], tidx)
            end

            for (kq, vidx) in enumerate([vidx1, vidx2])
                w = timestamps[vidx.+1] - timestamps[vidx]
                sp = in(placeviewidx).(vidx)
                append!(spike_count, Float64.(sp))
                append!(occupancy, w)
                for qq in jocc.index[tidx][vidx]
                    push!(sindex, CartesianIndex(qq[1], qq[2], qq[3], kq, tidx))
                end
            end
        end
    end
    # TODO: Aggregate over windows
    #spike_count, occupancy, sindex, 
    (spike_count_1, occupancy_1), (spike_count_2, occupancy_2), (trialidx_forward, trialidx_reverse), (v,μ,ms,spatial_clusters)
end

function MajorAxisDirectionTuning(;redo=fname->false, do_save=true, kwargs...)
    fname = "major_axis_direction_tuning.jld2"
    h = process_kwargs(MajorAxisDirectionTuning;kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    do_compute = true 
    if !redo(fname) && isfile(fname)
        obj = load_jld2(MajorAxisDirectionTuning, fname)
        if isa(obj, JLD2.ReconstructedMutable)
            do_compute = true
        else
            do_compute= false
        end
    end 
    if do_compute
        sessiondir = DPHT.get_level_path("session")
        qdata, jocc = cd(sessiondir) do
            qdata = UnityRaytraceData(raytrace_fname="unityfile_eyelink_new.csv";redo=redo)
            jocc = Hippocampus.JointOccupancy(;redo=redo, do_save=false, kwargs...)
            qdata, jocc
        end
        rf_spatial =  get_response_fields(SpatialResponseFields, get(kwargs, :nshuffles, 10_000);redo=redo,kwargs...)
        gidx = DirectionFiltered(;redo=redo,kwargs...)
        vpvrp = ViewAndPlaceRepresentationNew(;redo=redo,kwargs...)
        (spike_count_1, occupancy_1), (spike_count_2, occupancy_2),(trialidx_forward, trialidx_reverse),(v,μ,ms,spatial_clusters) = get_major_axis_direction_tuning(gidx, rf_spatial, jocc, vpvrp,qdata;trial_start=get(kwargs, :trial_start,2))
        obj = MajorAxisDirectionTuning(v, μ, ms, spike_count_1, spike_count_2,occupancy_1, occupancy_2, trialidx_forward, trialidx_reverse, spatial_clusters, Dict(kwargs))
        if do_save
            save_jld2(obj, fname)
        end
    end
    return obj
end

function issignificant_old(madt::MajorAxisDirectionTuning;pv_threshold=0.05)
    res = fill(false, length(madt.spike_count_forward))
    for i in 1:length(res)
        λ1 = madt.spike_count_forward[i]./madt.occupancy_forward[i]
        λ2 = madt.spike_count_reverse[i]./madt.occupancy_reverse[i]
        μ = mean(λ1) - mean(λ2)
        if all(length.((λ1, λ2)).>=5)
            q1,q2 = permutation_test(mean, λ1,λ2) 
            res[i] = μ > percentile(q1-q2, 100*(1-pv_threshold)) || μ < percentile(q1-q2, 100*pv_threshold)
        end
    end
    res
end

function get_pvalue(::Type{MajorAxisDirectionTuning}, celldir::String;kwargs...)
    mdt = cd(celldir) do
        MajorAxisDirectionTuning(;kwargs...)
    end
    get_pvalue(mdt)
end

function get_pvalue(madt::MajorAxisDirectionTuning)
    res = fill(NaN, length(madt.spike_count_forward))
    for i in 1:length(res)
        λ1 = madt.spike_count_forward[i]./madt.occupancy_forward[i]
        λ2 = madt.spike_count_reverse[i]./madt.occupancy_reverse[i]
        μ = mean(λ1) - mean(λ2)
        if all(length.((λ1, λ2)).>=5)
            q1,q2 = permutation_test(mean, λ1,λ2) 
            rr = searchsortedfirst(sort(q1-q2), μ)
            if rr == 1 
                rr = 0
            end
            res[i] = rr/length(q1)

            #res[i] = μ > percentile(q1-q2, 100*(1-pv_threshold)) || μ < percentile(q1-q2, 100*pv_threshold)
        end
    end
    res
end


function issignificant(madt::MajorAxisDirectionTuning;pv_threshold=0.05)
    pv = get_pvalue(madt)
    (pv .> (1-pv_threshold)) .| (pv .< pv_threshold)
end


function aggregate(spike_count::Vector{T}, occupancy::Vector{T}, sindex::Vector{CartesianIndex{5}};window=0.05) where T <: Real
    tidx,vidx = (getindex(sindex[1],5), getindex(sindex[1], 4))
    midx = findall(q->(q[4]==vidx)&(q[5]==tidx), sindex)
    wsum = sum(occupancy[midx])
    mm = round(Int64,floor(wsum/window))
    _window = wsum/mm

    spike_count_new = T[]
    occupancy_new = T[]
    sindex_new = CartesianIndex{5}[]
    w = zero(T)
    ss = zero(T)
    # TODO Balance w so that it covers all points within a trial roughyl equally
    for (sp,occ,sidx) in zip(spike_count, occupancy, sindex)
        if (sidx[5] == tidx) && (sidx[4]==vidx) && (w <= _window)
            w += occ
            ss += sp
        else
            push!(spike_count_new, ss)
            push!(occupancy_new, w)
            push!(sindex_new, sidx)
            w = zero(T)
            ss = zero(T)
            tidx = sidx[5]
            vidx = sidx[4]
             midx = findall(q->(q[4]==vidx)&(q[5]==tidx), sindex)
            wsum = sum(occupancy[midx])
            mm = round(Int64,floor(wsum/window))
            _window = wsum/mm
        end
    end
    spike_count_new, occupancy_new, sindex_new
end

function get_cardinal_direction_tuning(gidx::DirectionFiltered,card::CardinalPlaceFieldDirectionality;do_shuffle=false)
    direction_label = Symbol.([North, South, East, West])
    directions = [get_direction(gidx, d) for d in [North, South, East, West]]
    # group spike counts by cardinal directions
    # TODO: Do not use cardinal directions here (necessarily); rather use the main axis of the field
    # But for now just do this
    spike_count = Dict{Symbol,Vector{Float64}}()
    occupancy = Dict{Symbol,Vector{Float64}}()
    λ = Dict{Symbol,Vector{Float64}}()
    i = 1
    for (k,v) in gidx.occupancy[i]
        pidx = getindex(k,2)
        qidx = getindex(k,4)
        lidx = findfirst([in(d)(qidx) for d in directions])
        if lidx === nothing
            continue
        end
        dl = direction_label[lidx]
        if !(dl in keys(occupancy))
            spike_count[dl] = Float64[]
            occupancy[dl] = Float64[]
            λ[dl] = Float64[]
        end 
        push!(occupancy[dl], card.occupancy[pidx,lidx,i])
        push!(spike_count[dl],card.weight[pidx,lidx,i])
        push!(λ[dl], card.weight[pidx,lidx,i]/card.occupancy[pidx,lidx,i])
    end
    spike_count, occupancy, λ
end

function get_cardinal_direction_tuning_old(gidx::DirectionFiltered, deltaT, nspikes;nt::Union{Int64,Nothing}=nothing,do_shuffle=false)
    qidx = gidx.index
    # we need to get nt from somehwere
    # get nt from the index for now
    nc = length(qidx)
    if nt === nothing
        nt = 0
        for i in 1:nc
            nt = max(nt, maximum(getindex.(qidx[i],5)))
        end
    end
    directions = [get_direction(gidx, d) for d in [North, South, East, West]]
    X = zeros(4,nt,nc)
    Y = zeros(4,nt,nc)
    for j in 1:nc
        if do_shuffle
            _nspikes = shuffle(nspikes[j])
        else
            _nspikes = nspikes[j]
        end
        for (k,w,x) in zip(qidx[j], deltaT[j], _nspikes)
            l = getindex(k,4)
            tidx = getindex(k,5)
            idx = findfirst(dd->in(dd)(l), directions)
            if idx !== nothing
                Y[idx,tidx,j] += w
                X[idx,tidx,j] += x
            end
        end
    end
    X,Y
end

function get_cardinal_direction_tuning_strength_old(gidx::DirectionFiltered, deltaT, nspikes;nt::Union{Int64,Nothing}=nothing,do_shuffle=false)
    X,Y = get_cardinal_direction_tuning(gidx, deltaT, nspikes;nt=nt)
    λ = X./(Y .+ sqrt(eps(T)))
    Hx = compute_skaggs_sic(λ[:], Y[:])
    Ys = dropdims(sum(Y,dims=2),dims=(2,3))
    Ps = Ys./sum(Ys)
    Pxs = λ.*deltaT
end

function get_cardinal_direction_tuning_strength(gidx;nshuffles=1000)
    m_floor = Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=3));
    Ls = get_normalize_laplacian(m_floor)
    X,Y = get_joint_cardinal_prob(gidx)
    Xs = laplace_smoothing(X, Ls, 0.1;niter=50); 
    Ys = laplace_smoothing(Y, Ls, 0.1;niter=50); 

    ees = zeros(size(X,3),nshuffles)
    ee = zeros(size(X,3))
    for j in 1:size(X,3)
        ee[j]= get_conditional_information(Xs[:,:,j],Ys[:,:,j])
    end
    for i in 1:nshuffles
        X,Y = get_joint_cardinal_prob(gidx;do_shuffle=true)
        Xs = laplace_smoothing(X, Ls, 0.1;niter=50); 
        Ys = laplace_smoothing(Y, Ls, 0.1;niter=50); 
        for j in 1:size(X,3)
            ees[j,i] = get_conditional_information(Xs[:,:,j],Ys[:,:,j])
        end
    end
    ee, ees, X,Y
end

function get_joint_cardinal_prob(gidx;do_shuffle=false)
    directions = [get_direction(gidx, d) for d in [North, South, East, West]]
    nc = length(gidx.index)
    X = zeros(1344,4,nc)
    Y = zeros(1344,4,nc)
    for (j,(occupancy, weight)) in enumerate(zip(gidx.occupancy, gidx.weight))
        for (k,v) in occupancy
            if do_shuffle
                lidx = rand(1:length(gidx.anglebins))
            else
                lidx = getindex(k,4)
            end
            pidx = getindex(k,2)
            idx = findfirst(dd->in(dd)(lidx), directions)
            if idx !== nothing
                Y[pidx,idx,j] += v
                if k in keys(weight)
                    X[pidx,idx,j] += weight[k] 
                end
            end
        end
    end
    X,Y
end

"""
Compute the conditional information between the firing rate X and bins represented by the second
dimennsion of X, conditioned on the bins represented by the first dimension of X.
"""
function get_conditional_information(X::Matrix{T},Y::Matrix{T}) where T <: Real
    λ = X./(Y .+ eps(Float64)) # to avoid zeros
    Pdy = Y./sum(Y)
    Psdy = λ.*Pdy  
    Py = sum(Pdy,dims=2)  
    Psy = sum(Psdy,dims=2)
    λm = sum(filter(isfinite, Psdy))
    sum(filter(isfinite, Psdy.*log2.((Psdy.*Py)./(Psy.*Pdy))))/λm
end

"""
Return the bins in `mm` that wall within a 60 degree wedge centered on `pos`
"""
function get_view_bins(mm::SimpleMesh, pos, ϕ;Δϕ=π/3)
    midx = Int64[]
    # elevation in 120 degree wedge centered on π/2
    for ξ in range(π/2-π/3, stop=π/2+π/3, length=15)
        ϕ0 = ϕ-Δϕ/2
        ϕ1 = ϕ+Δϕ/2
        while ϕ0 < ϕ1 
            r0 = Ray(Tuple(pos), (sin(ξ)*cos(ϕ0),sin(ξ)*sin(ϕ0), cos(ξ)))
            # find all points where the ray intersects the maze
            iq0 = [Meshes.intersect(r0, m) for m in mm] 
            qidx0 = findall(iq0.!==nothing)
            idx0 = qidx0[argmin(norm.(centroid.(mm[qidx0]) .- pos))] 
            if !(idx0 in midx)
                push!(midx, idx0)
            end
            ϕ0 += Δϕ/15 # 10 steps
        end
    end
    midx
end

function get_ray_intersect(pos, ϕ, mm)
    r = Ray(Tuple(pos), (cos(ϕ), sin(ϕ), 0.0))
    intersect_set = NTuple{3,Float64}[]
    for i in 1:nelements(mm)
        m = mm[i]
        iq = Meshes.intersect(r, m)
        if iq !== nothing
            push!(intersect_set, Tuple(first(iq)))
        end
    end
    intersect_set
end

function get_view_bins(anglebins::AbstractVector{<:Real}, mm::SimpleMesh, m_floor::SimpleMesh, place_dir_idx::Vector{Tuple{Int64, Int64}};z=0.5, kwargs...)
    left_gaze_place_dir_idx = NTuple{3, Int64}[]
    right_gaze_place_dir_idx = NTuple{3, Int64}[]
    for (pidx, lidx) in place_dir_idx
        # player position
        pos = centroid.(m_floor[pidx]) + Meshes.Vec(0.0, 0.0, z)
        # direction of traversal
        ϕ = anglebins[lidx]

        midx_left = get_view_bins(mm, pos, ϕ+π/3)
        for m in unique(midx_left)
            cc = (m,pidx,lidx)
            if !(cc in left_gaze_place_dir_idx)
                push!(left_gaze_place_dir_idx, (m, pidx, lidx))
            end
        end
        midx_right = get_view_bins(mm, pos, ϕ-π/3)
        for m in unique(midx_right)
            cc = (m,pidx,lidx)
            if !(cc in right_gaze_place_dir_idx)
                push!(right_gaze_place_dir_idx, (m, pidx, lidx))
            end
        end
    end 
    left_gaze_place_dir_idx, right_gaze_place_dir_idx
end

struct EgoCentricViewTuning
    λleft::Vector{Vector{Float64}}
    λright::Vector{Vector{Float64}}
    place_view_dir_points::Vector{Vector{Tuple{Int64, Int64}}}
    args::Dict{Symbol,Any}
end

function process_kwargs(::Type{EgoCentricViewTuning},h::UInt32=zero(UInt32);kwargs...)
    h = process_kwargs(DirectionFiltered,h;kwargs...)
end

function get_egocentric_view_tuning(gidx, mm::SimpleMesh, m_floor::SimpleMesh;smooth=true, α=0.1, niter=100, kwargs...)
    λright = Vector{Vector{Float64}}(undef, length(gidx.occupancy))
    λleft = Vector{Vector{Float64}}(undef, length(gidx.occupancy))
    place_view_dir_points = Vector{Vector{Tuple{Int64,Int64}}}(undef, length(gidx.occupancy))
    for i in 1:length(gidx.occupancy)
        # get the place bins and traversal directions for this field
        vq = [(k[2], k[4]) for k in keys(gidx.occupancy[i])]
        place_view_dir_points[i] = unique(vq)
        left_gaze_place_dir_idx, right_gaze_place_dir_idx = get_view_bins(gidx.anglebins, mm, m_floor, unique(vq))
        # seperate the occupancy and weight into left and right
        Xleft = zeros(nelements(mm))
        Xright = zeros(nelements(mm))
        Yleft = zeros(nelements(mm))
        Yright = zeros(nelements(mm))
        # create a view map first, by conditioning on place and direction
        # then sum up bins according to left_.. and right_.. above
        for (kk,vv) in gidx.occupancy[i]
            #TODO: Is this correct? If so, we should never have zeros here. Actually, yes we could because we are using
            #      a 60 degree cone centered on left-right, and so if the animal never looks there, it would not be captured
            #      So it this perhaps too strict? For one, the animal is not likely to look behind.
            if (kk[1], kk[2], kk[4]) in left_gaze_place_dir_idx
                # TODO: Allow smoothing here
                #       This is the view map, 
                Xleft[kk[1]] += get(gidx.weight[i], kk, 0.0)
                Yleft[kk[1]] += vv
            end
            if (kk[1], kk[2], kk[4]) in right_gaze_place_dir_idx
                Xright[kk[1]] += get(gidx.weight[i], kk, 0.0)
                Yright[kk[1]] += vv
            end
        end
        # optionally smooth
        if smooth
            Ls = get_normalize_laplacian(mm)
            Xright = laplace_smoothing(Xright, Ls, α;niter=niter) 
            Yright = laplace_smoothing(Yright, Ls, α;niter=niter) 
            Xleft = laplace_smoothing(Xleft, Ls, α;niter=niter) 
            Yleft = laplace_smoothing(Yleft, Ls, α;niter=niter) 
        end
        λright[i] = (Xright./Yright)[unique(first.(right_gaze_place_dir_idx))]
        λleft[i] = (Xleft./Yleft)[unique(first.(left_gaze_place_dir_idx))]
    end
    λleft, λright, place_view_dir_points
end

function EgoCentricViewTuning(;redo=fname->false, do_save=true, kwargs...)
    fname = "egocentric_view_tuning.jld2"
    h = process_kwargs(EgoCentricViewTuning;kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    if isfile(fname) && !redo(fname)
        obj = load_jld2(EgoCentricViewTuning,fname)
    else
        gidx = DirectionFiltered(;kwargs...)
        nrefinements = get(kwargs, :nrefinements, (p=3, g=2))
        m_floor = floor_topology3(;nrefinements=nrefinements.p)
        mm = get_maze_mesh(;nrefinements=nrefinements.g)
        λleft, λright,pv_idx = get_egocentric_view_tuning(gidx, mm, m_floor;kwargs...) 
        obj = EgoCentricViewTuning(λleft, λright,pv_idx,Dict(kwargs))
        if do_save
            save_jld2(obj, fname)
        end
    end
    return obj
end

"""
Estimate the preference for left vs right gaze relative to the direction of traverersal through the field
"""
function get_egocentric_gaze(gidx;pv_threshold=0.01,z=0.5)
    m_floor = (Hippocampus.floor_topology3(;nrefinements=3))
    mm = Hippocampus.get_maze_mesh(;nrefinements=2)
    # this only makes sense for a direction field, so test that first
    # actually, we can still get egocentric coding even without directionality
    # the cell could be coding left/right gaze for any direction of traversal
    μr,ϕ = get_directional_tuning_strength(gidx;do_shuffle=false, smooth=true,niter=1)
    midx = Vector{Vector{CartesianIndex{6}}}(undef, length(μr))
    for i in 1:length(μr)
        midx[i] = CartesianIndex{6}[]
        for (j,(θ ,direction)) in enumerate(zip([π, π/2, 0.0, -π/2], [West, North, East, South]))
                # traversal direction
            aidx = get_direction(gidx, direction)
            for k in gidx.index[i]
                if k[4] in aidx
                    # the player is located z distance from the floor
                    pos = centroid(m_floor[k[2]]) + Meshes.Vec(0.0, 0.0, z)
                    # in the correct direction
                    for (kk,Δϕ) in enumerate([π/2, -π/2])
                        # TODO: Do we need to use multiple rays here; 
                        ϕ0 = θ+Δϕ-π/6
                        ϕ1 = θ+Δϕ+π/6
                        # TODO Also go vertical
                        for ξ in range(-π/6, stop=π/6, length=10)
                            while ϕ0 < ϕ1 
                                r0 = Ray(Tuple(pos), (sin(ξ)*cos(ϕ0),sin(ξ)*sin(ϕ0), cos(ξ)))
                                # find all points where the ray intersects the maze
                                iq0 = [Meshes.intersect(r0, m) for m in mm] 
                                qidx0 = findall(iq0.!==nothing)
                                idx0 = qidx0[argmin(norm.(centroid.(mm[qidx0]) .- pos))] 
                                cc = CartesianIndex(idx0, k[2], k[3], k[4], kk, k[5] )
                                if !(cc in mix[i])
                                    push!(midx[i], cc)
                                end
                                ϕ0 += π/30 # 10 steps
                            end
                        end
                    end

                end
                
            end
        end
    end
    midx
end

# TODO: Type for View conditioned on spatial location and traversal
struct SpatialTraversalView
    issignificant::Matrix{Bool}
    view_clusters::Vector{Vector{Int64}}
    λ::Vector{Vector{Float64}} # firing rate
    args::Dict{Symbol,Any}
end

issignificant(obj::SpatialTraversalView) = any(obj.res)

function analyse_directionality(gidx, rf_gaze::GazeResponseFields;pv_threshold=0.001,α=0.1, niter=100)
    # get the significant view field clusters
    view_clusters = merge_fields(rf_gaze)
    nclusters = get_num_fields(rf_gaze)
    cidx = findall(dropdims(mean(nclusters,dims=2),dims=2).< 0.001)
    view_clusters = view_clusters[cidx]
    # get the tuning strength and direction of the field
    # TODO: Establish whether there is tuning
    pv = get_pvalue(gidx)
    μr0,ϕ0 = Hippocampus.get_directional_tuning_strength(gidx;do_shuffle=false, smooth=false,niter=1)
    res = fill(false, length(view_clusters), length(pv))
    λ = Vector{Vector{Float64}}(undef, size(res,2))
    for i in 1:length(pv)
        if pv[i] < pv_threshold 
            # find the indices of a 60 degree cone around the dominant direction
            bidx = findall(cos.(gidx.anglebins .- ϕ0[i]) .>= cos(π/6))
            # find the spatial and directional bins within this cone
            vq = unique([(k[2], k[4]) for k in keys(filter(k->in(bidx)(k[1][4]), gidx.occupancy[i]))])
            # get the associated view bin indices as well (can probably just be combined with the above)
            vidx = [(k[1], k[2], k[4]) for k in filter(k->(k[2], k[4]) in vq, keys(gidx.occupancy[i]))] 
            # get the view map conditioned on place and directionality
            λ_all = Hippocampus.get_view_rate_map(gidx.occupancy[i], gidx.weight[i], vidx)
            λ[i] =  Hippocampus.get_view_rate_map(gidx.occupancy[i], gidx.weight[i], vidx;smooth=true,α=α,niter=niter) 
            idx = findall(isfinite, λ_all)
            # run a permutation test to see whether the firing rate in (one of) the view fields is siginificant
            for (j,vc) in enumerate(view_clusters)
                qidx = findall(in(rf_gaze.binidx[vc]), idx)
                if isempty(qidx)
                    continue
                end
                μ0 = mean(λ_all[idx[qidx]])
                μs = [mean(shuffle(λ_all[idx])[qidx]) for _ in 1:10_000]
                μs_u = percentile(μs, 100*(1-pv_threshold))
                if μ0 > μs_u
                    res[j,i] = true
                end
            end
        end
    end
    res, view_clusters, λ
end

function SpatialTraversalView(;redo=fname->false, do_save=true, kwargs...)
    h = process_kwargs(GazeResponseFields;kwargs...)
    h = process_kwargs(DirectionFiltered,h;kwargs...)
    fname = "spatial_traversal_view.jld2"
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    if !redo(fname) && isfile(fname)
        obj = load_jld2(SpatialTraversalView, fname)
    else
        rf_gaze = get_response_fields(GazeResponseFields, 10_000;kwargs...)
        gidx = DirectionFiltered(;kwargs...)
        res, view_clusters, λ = analyse_directionality(gidx, rf_gaze;kwargs...) 
        obj = SpatialTraversalView(res, view_clusters, λ,Dict(kwargs))
        if do_save
            save_jld(obj, fname)
        end
    end
    obj
end

function get_directionality(celldirs::Vector{String}, args...;kwargs...)
    h = process_kwargs(DirectionFiltered;kwargs...)
    fname = joinpath(@__DIR__,"..", "data","spatial_directionality.jld2")
    if h > 0
        hs = string(h,base=16)
        fname = replace(fname, ".jld2"=>"_(hs).jld2")
    end
    if isfile(fname)
        qq = JLD2.load(fname, "qq")
    else
        m_floor = floor_topology3(;nrefinements=3)
        qq = map(celldirs) do celldir
            gidx = cd(celldir) do
                Hippocampus.DirectionFiltered(;only_full_traversal=true,kwargs...) 
            end
            dr = Hippocampus.issignificant(gidx)
            if any(dr)
                μr, ϕ0 = Hippocampus.get_directional_tuning_strength(gidx;do_shuffle=false, smooth=false,niter=1)
                # also find the center of each field
                m = [mean(Point3f.(Tuple.(centroid.(m_floor[unique(getindex.(keys(gidx.occupancy[ii]),2))])))) for ii in findall(dr)]
            else
                ϕ0 = fill(NaN, length(dr))
                m = Point3f[]
            end
            return any(dr), ϕ0[dr],m
        end
    end
    return qq
end

"""
Get cells with directional view fields where the view fields cannot be explained simply from these directional view fields.
"""
function get_non_directional_view(celldirs)
     map(celldirs) do celldir
       gidx,rf_gaze = cd(celldir) do
       gidx = DirectionFiltered(;only_full_traversal=true, min_speed=1.0, trial_start=1, smooth=true, smoothing_method=:laplace, α=0.1, niter=100, min_place_obs=-1, min_view_obs=-1, min_place_duration=-1.0, min_view_duration=-1.0, pv_threshold=0.01,redo=fname->false)
       rf_gaze = Hippocampus.get_response_fields(Hippocampus.GazeResponseFields, 10_000;nrefinements=(p=3,g=2),smooth=true, smoothing_method=:laplace, α=0.1, niter=50, redo=fname->false, min_speed=1.0, min_place_obs=-1, min_view_obs=-1, min_place_duration=-1.0, min_view_duration=-1.0,trial_start=1, pv_threshold=0.001)
       gidx, rf_gaze
       end
       if any(Hippocampus.issignificant(gidx))

          res,vc,λ = Hippocampus.analyse_directionality(gidx, rf_gaze;pv_threshold=0.01)
          return any(res)
       end
       return false
       end
end

function get_distance_from_posters(rf::SpatialResponseFields;_poster_pos::Dict{Symbol, Tuple{Float64, Float64}}=poster_pos, kwargs...)
    spatial_fields = getfields(rf;cluster_threshold=0.001)
    nrefinements = rf.args[:nrefinements]
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
    dd = zeros(6, length(spatial_fields))
    for (ii,sf) in enumerate(spatial_fields)
        μ = mean(Point2f.(Tuple.(centroid.(m_floor[sf]))))
        for (jj,k) in enumerate(poster_names)
            ppos = _poster_pos[k]
            dd[jj,ii] = norm(μ .- ppos) 
        end
    end
    dd
end

get_minimum_poster_distance(rf::SpatialResponseFields;kwargs...) = dropdims(minimum(get_distance_from_posters(rf;kwargs...),dims=1),dims=1)


function get_minimum_poster_distance(celldirs::Vector{String}; compute_directionality::Bool=false, kwargs...)
    h = process_kwargs(SpatialResponseFields;kwargs...)
    for celldir in celldirs
        h = CRC32c.crc32c(celldir,h)
    end
    if compute_directionality
        h = CRC32c.crc32c(string(:compute_directionality=>compute_directionality), h)
    end

    hs = string(h,base=16)
    fname = joinpath(@__DIR__, "..","data","minimum_distance_to_poster._$(hs).jld2")
    if isfile(fname)
        qdata = JLD2.load(fname)
        dd = qdata["minimum_distance_per_field"]
        if "pvalue" in keys(qdata)
            pv = qdata["pvalue"]
        else
            pv = Vector{Vector{Float64}}(undef, length(dd))
            for ii in 1:length(dd)
                pv[ii] = fill(NaN, length(dd[ii]))
            end
        end
    else
        dd = Vector{Vector{Float64}}(undef, length(celldirs))
        pv = Vector{Vector{Float64}}(undef, length(celldirs))
        @showprogress for (ii,celldir) in enumerate(celldirs)
            rf = cd(celldir) do
                get_response_fields(SpatialResponseFields, 1000;prog_offset=1,kwargs...)
            end
            dd[ii] = get_minimum_poster_distance(rf)
            if compute_directionality
                mdt = cd(celldir) do
                    Hippocampus.MajorAxisDirectionTuning(;kwargs...)
                end
                pv[ii] = get_pvalue(mdt)
            else
                pv[ii] = fill(NaN, length(dd[ii]))
            end
        end
        JLD2.save(fname, Dict("minimum_distance_per_field"=>dd, "celldirs"=>celldirs, "pvalue"=>pv, "args"=>kwargs))
    end
    dd, pv
end

"""
Find the view fields in `rf_gaze` that are compatible with the directional spatial responses represented by `rf_spatial` and `mdt`
"""
function compute_place_direction_view(mdt::MajorAxisDirectionTuning, rf_spatial::T1, rf_gaze::T2;half_beam_width=π/3, kwargs...) where T1 <: SpatialResponseFieldsAll where T2 <: GazeResponseFieldsAll
    nrefinements = rf_gaze.args[:nrefinements]
    m_floor = repair_mesh(Hippocampus.floor_topology3(;nrefinements=nrefinements.p))
    mm = Hippocampus.get_maze_mesh(;nrefinements=nrefinements.g)
    if mdt.spatial_clusters === nothing
        spatial_clusters = getfields(rf_spatial;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
    else
        spatial_clusters = mdt.spatial_clusters
    end
    # get the distribution of head direction for the relevant trials
    if isempty(rf_gaze.clusters)
        view_clusters = getfields(rf_gaze;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
    else
        view_clusters = rf_gaze.clusters
    end

    # for each combinatino of spatial_cluster[i] and view_cluster[j], check whether
    # the view field occurs within a 60 degree cone around the preferred direction of a place
    # field
    res = issignificant(mdt)
    length(res) == length(spatial_clusters) || error("We have $(length(spatial_clusters)) spatial clusters and $(length(res)) significance results.")
    can_be_seen = trues(length(view_clusters), length(spatial_clusters))
    occlusions = zeros(length(view_clusters), length(spatial_clusters))
    direction_preference = Vector{Union{Nothing, Symbol}}(undef, length(res))
    for (jj,sp) in enumerate(spatial_clusters)
        if !res[jj]
            # since this field does not show any directionalty, just mark it as occluded
            occlusions[:,jj] .= 1
            continue
        end
        λ_forward = filter(isfinite, mdt.spike_count_forward[jj]./mdt.occupancy_forward[jj])
        λ_reverse = filter(isfinite, mdt.spike_count_reverse[jj]./mdt.occupancy_reverse[jj])
        λf = isempty(λ_forward) ? 0.0 : median(λ_forward)
        λr = isempty(λ_reverse) ? 0.0 : median(λ_reverse)
        if λf > λr 
            v = mdt.v[:,jj]
            direction_preference[jj] = :forward
        else
            v = -mdt.v[:,jj]
            direction_preference[jj] = :reverse
        end
        θv = atan(v[2],v[1])
        # find the preferred by just computing the maximum rate (since we know this field has siginificant
        # selectivity)
        for (ii,vc) in enumerate(view_clusters)
            # does a ray originating from any of the point in the place field, along the direction
            # v intersect with the view field?
            for v in vc
                for p in sp
                    l = Meshes.Line(centroid(m_floor[p]) + Meshes.Vec(0,0,1.5), centroid(mm[v]))
                    vl = l.b - l.a
                    θ = atan(last(vl),first(vl))
                    # is θ with 60 degrees, i.e. π/3 of v
                    # if we are not within the cone, add one occl
                    if cos(θ-θv) < cos(half_beam_width)
                        occlusions[ii,jj] += 1
                        break
                    end
                    for _mm in mm
                        qq = intersection(l, _mm)
                        if qq.type !== NotIntersecting
                            @debug begin
                                if jj == 1
                                    @show qq.geom l qq.type
                                end
                            end
                            # if we intersect something, make sure it's within the beam
                            # this should actually have been taking care of in the 
                            if (l.a < qq.geom < l.b) || (l.b < qq.geom < l.a)
                                # we intersected something else
                                # is just one violation enough?
                                can_be_seen[ii,jj] = false
                                occlusions[ii,jj] += 1
                                break
                            end
                        end
                    end
                    if occlusions[ii,jj] > 0
                        #we want to compute fraction of view field covered
                        break 
                    end
                    if !can_be_seen[ii,jj]
                        #break
                    end

                end
                if !can_be_seen[ii,jj]
                    #break
                end
            end
            #normalize to total number of points in this view field
            occlusions[ii,jj] /= length(vc)
        end
    end
    occlusions, direction_preference
end

function compute_place_direction_view(celldir::String;niter_spatial=50, niter_gaze=niter_spatial, kwargs...)
     mdt, rf_spatial, rf_gaze = cd(celldir) do
        mdt = MajorAxisDirectionTuning(;niter=niter_spatial, only_full_traversal=get(kwargs, :only_full_traversal, true), kwargs...)
        rf_spatial = get_response_fields(SpatialResponseFields, get(kwargs, :nshuffles, 10_000);niter=niter_spatial, kwargs...) 
        rf_gaze = get_response_fields(GazeResponseFields, get(kwargs, :nshuffles, 10_000);niter=niter_gaze, kwargs...) 
        mdt, rf_spatial, rf_gaze
    end
    compute_place_direction_view(mdt, rf_spatial, rf_gaze)
end

"""
    summarize_occlusion_data(occlusion_data)

Count the number of cells with less then 50% occlusion between each place and view field 
"""
function summarize_occlusion_data(occlusion_data::Vector{<:Any})
    nn = length(occlusion_data)    
    vv = zeros(nn)    
    for (ii,_data) in enumerate(occlusion_data)
        if !isempty(_data[1])
            vv[ii] = sum(dropdims(minimum(_data[1], dims=2),dims=2) .<= 0.5)/size(_data[1],1)
        end
    end
    vv
end

function summarize_occlusion_data(occlusion_data, poster_selectivity_data::Vector{Matrix{Bool}})
    nn = length(occlusion_data)    
    vv = zeros(nn)    
    overlaps_poster = fill(0, (2,nn)) 
    for (ii,(_data, qq)) in enumerate(zip(occlusion_data, poster_selectivity_data))
        if !isempty(_data[1])
            # get all combinations with less than 50% occlusion
            vidx = dropdims(minimum(_data[1], dims=2),dims=2) .<= 0.5 
            if length(vidx) != size(qq,2)
                @show ii
                continue
            end
            vv[ii] = sum(vidx)/size(_data[1],1)
            overlaps_poster[:,ii] = [sum(qq[:,vidx]),sum(vidx)]
        end
    end
    vv, overlaps_poster
end



## plots

function plot_directional_summary(qq) 
    with_theme(plot_theme) do
        m_floor = Shadow("xy")(floor_topology3(;nrefinements=3))
        fig,ax = viz(m_floor, color=:lightgray, showsegments=false)
        hidedecorations!(ax)
        ax.xticklabelsvisible = false
        ax.yticklabelsvisible = false
        ax.bottomspinevisible = false
        ax.leftspinevisible = false
        nn = 0
        for q in qq
            if q[1]
                arrows3d!(ax, Point2f.(q[3]), Point2f.(cos.(q[2]), sin.(q[2])),color=:red)
                nn += 1
            end
        end    
        @show nn
        fig
    end
end

function plot_field_directionality!(lg::GridLayout, λ::AbstractVector{<:Real}, θ::AbstractVector{<:Real};kwargs...)
    # compute circular mean
    qidx = isfinite.(λ)
    x = abs(sum(λ[qidx].*exp.(-im*θ[qidx]))/sum(λ[qidx]))
    θbins = range(-π, stop=π, length=24)
    h = fit(Histogram, θ, Weights(λ),θbins)
    ax = PolarAxis(lg[1,1],)
    hidedecorations!(ax)
    lines!(ax, θbins, [h.weights;h.weights[1]];linewidth=2.0, kwargs...)
    ax.thetaticklabelsvisible = false
    ax.rticksvisible = true
    ax.thetagridvisible=true
    ax.rgridvisible=true
    Label(lg[1,2], L"\mu_r=%$(round(x, sigdigits=2))", tellheight=false,rotation=-π/2)
end

function plot_field_directionality(args...;kwargs...)
    with_theme(plot_theme) do
        fig = Figure(size=(700,400))
        lg = GridLayout(fig[1,1])
        plot_field_directionality!(lg,args...;kwargs...)
        fig
    end
end

function plot_field_directionality!(lg, celldir::String;kwargs...)
    gidx,rf = cd(celldir) do
        gidx = DirectionFiltered(;kwargs...)
        rf = get_response_fields(SpatialResponseFields, 10_000;kwargs...)
        gidx,rf
    end
    plot_field_directionality!(lg, gidx, rf)
end

#function plot_field_directionality!(lg, gidx::DirectionFiltered, rf::T) where T <: AbstractResponseFields
#    λ = get_direction_tuning(gidx)
#    plot_field_directionality!(lg, λ, gidx.anglebins, rf)
#end

function plot_field_directionality!(lg, λ::Matrix{<:Real}, θ::AbstractVector{<:Real}, rf::T) where T <: AbstractResponseFields
    lg1 = GridLayout(lg[1,1])
    Label(lg1[1,1,TopLeft()], "A")
    plot_response_fields!(lg1, rf)
    lg2 = GridLayout(lg[1,2])
    Label(lg2[1,1,TopLeft()], "B")
    lgi = [GridLayout(lg2[i,1]) for i in 1:size(θ,2)]
    colors = Makie.wong_colors()
    for (ii,_lg) in enumerate(lgi)
        plot_field_directionality!(_lg, λ[:,ii], θ;color=colors[ii])
    end
    colsize!(lg, 1, Relative(0.7))
end

function plot_field_directionality!(lg, gidx::DirectionFiltered, rf::SpatialResponseFields;kwargs...)
    lg1 = GridLayout(lg[1,1])
    Label(lg1[1,1,TopLeft()], "A")
    plot_response_fields!(lg1, rf;kwargs...)
    lg2 = GridLayout(lg[1,2])
    plot_directional_tuning!(lg2, gidx;kwargs...)
    Label(lg2[0,1,TopLeft()], "B")
    Label(lg2[0,1, Top()], "Firing rate", tellwidth=false, fontsize=14)
    rowsize!(lg2, 0, 5)

    lg3 = GridLayout(lg[1,3])
    plot_directional_tuning!(lg3, gidx;occupancy_only=true, kwargs...)
    Label(lg3[0,1,TopLeft()], "C")
    Label(lg3[0,1, Top()], "Occupancy", tellwidth=false, fontsize=14)
    rowsize!(lg3, 0, 5)
    colsize!(lg, 1, Relative(0.6))
end

function plot_directional_view_field(dd::DirectionFiltered, args...;kwargs...)
    with_theme(plot_theme) do
        fig = Figure()
        lg = GridLayout(fig[1,1])
        plot_directional_view_field!(lg, dd, args...;kwargs...)
        link_cameras_lscene(fig)
        fig
    end
end

function plot_directional_view_field!(lg, dd::DirectionFiltered, place_field_idx::AbstractVector{<:Integer},idx::Integer;floor_offset=-30, directions=[North, South])
    # south to north vs north to south
    # TODO: Should be tailored to each place field
    mm = Hippocampus.get_maze_mesh(;nrefinements=2)
    binranges = [get_direction(dd, d) for d in directions]
    X,Y = get_view_rate_map(dd, idx, 1312,binranges)
    Ls = get_normalize_laplacian(mm)
    Xs = laplace_smoothing(permutedims(X), Ls, 0.1;niter=100);
    Ys = laplace_smoothing(permutedims(Y), Ls, 0.1;niter=100);
    λ = Xs./Ys
    cr = extrema(filter(isfinite, λ))
    m_floor = Translate(0.0, 0.0, floor_offset)(Hippocampus.floor_topology3(;nrefinements=3))
    cm = Meshes.Point(mean(to.(centroid.(m_floor[place_field_idx])))...)
    cmp = Point3f(ustrip(cm.coords.x), ustrip(cm.coords.y), ustrip(cm.coords.z))
    Z = zeros(nelements(m_floor))
    Z[place_field_idx] .= 1.0
   # Label(lg[1,1], "$(directions[1]) → $(directions[2])", tellwidth=false)
    lscene1 = LScene(lg[2,1], show_axis=false)
    plotmesh!(lscene1, mm;alpha=0.0, showsegments=true, segmentcolor=:darkgray, ceiling_offset=10, floor_offset=-15)
    plotmesh!(lscene1, mm;color=Xs[1,:]./Ys[1,:], ceiling_offset=10, floor_offset=-15, colorrange=cr)
    viz!(lscene1, m_floor;color=Z)
    # indicate directionality
    a,b = get_arrow(mm, directions[2])
    arrows3d!(lscene1, cmp-Point3f(a), Point3f(b))

   # Label(lg[1,2], "$(directions[2]) → $(directions[1])",tellwidth=false)
    lscene2 = LScene(lg[2,2], show_axis=false)
    plotmesh!(lscene2, mm;alpha=0.0, showsegments=true, segmentcolor=:darkgray, ceiling_offset=10, floor_offset=-15)
    plotmesh!(lscene2, mm;color=Xs[2,:]./Ys[2,:], ceiling_offset=10, floor_offset=-15, colorrange=cr)
    viz!(lscene2, m_floor;color=Z)
    a,b = get_arrow(mm, directions[1])
    arrows3d!(lscene2, cmp-Point3f(a), Point3f(b))

    # combined
    Xsc = laplace_smoothing(dropdims(sum(X,dims=2),dims=2), Ls, 0.1;niter=100);
    Ysc = laplace_smoothing(dropdims(sum(Y,dims=2),dims=2), Ls, 0.1;niter=100);
    λc = Xsc./Ysc
    Label(lg[1,3], "Combined", tellwidth=false)
    lscene3 = LScene(lg[2,3], show_axis=false)
    plotmesh!(lscene3, mm;alpha=0.0, showsegments=true, segmentcolor=:darkgray, ceiling_offset=10, floor_offset=-15)
    plotmesh!(lscene3, mm;color=λc, ceiling_offset=10, floor_offset=-15, colorrange=cr)
    viz!(lscene3, m_floor;color=Z)

    # occupancy only 
    Label(lg[1,4], "Occupancy", tellwidth=false)
    lscene4 = LScene(lg[2,4], show_axis=false)
    plotmesh!(lscene4, mm;alpha=0.0, showsegments=true, segmentcolor=:darkgray, ceiling_offset=10, floor_offset=-15)
    plotmesh!(lscene4, mm;color=Ysc, ceiling_offset=10, floor_offset=-15)
    viz!(lscene4, m_floor;color=Z)
end

function plot_directional_tuning!(lg, gidx::DirectionFiltered;kwargs...)
    # mild smoothing
    λ = get_direction_tuning(gidx;kwargs...)
    μr,ϕ = get_directional_tuning_strength(gidx;kwargs...)
    @show μr, ϕ
    pv = get_pvalue(gidx;kwargs...)
    # compute p-value using a Chisq distribution
    colormap = get(kwargs, :colormap, :binary)
    if colormap == :rain
        colors = [:red, :orange, :yellow, :salmon, :goldenrod1, :firebrick]
    else
        colors = Makie.wong_colors()
    end
    for i in axes(λ,2)
        ax = PolarAxis(lg[i,1])
        hidedecorations!(ax)
        ax.thetagridvisible = true
        ax.rgridvisible = true
        ax.spinevisible = false
        ax.rticklabelsize = 10
        ax.thetaticklabelsize=10
        ax.rticksize = 0
        ax.thetaticksize = 0
        ax.thetaticklabelpad = 0
        scatter!(ax, gidx.anglebins, λ[:,i], color=colors[i], markersize=7.5px)
        ym = maximum(filter(isfinite, λ[:,i]))
        yq = ym*μr[i]
        #linesegments!(ax,[ϕ[i],ϕ[i]], [0.0, ym], color=:red, linewidth=1)
        lines!(ax, [ϕ[i],ϕ[i]], [0.0, yq], color=:darkgray, linewidth=2)
        # indicate siginifance
        if pv[i] < 0.001
            lq = "**"
        elseif pv[i] < 0.01
            lq = "*"
        else
            lq = "ns"
        end
        ax.title = lq
        ax.titlesize = 12
        ax.titlegap = 0
        rlims!(ax, 0.0, 1.075*ym)
        if i > 1
            rowgap!(lg, i-1, 0)
        end
        
        #Label(lg[i,2], lq, rotation=-π/2, tellheight=false,fontsize=14)
        #Label(lg[i,2], L"$μ_r = %$(round(μr[i], sigdigits=2))$ \\ $p = %$(round(pv[i], sigdigits=2))$", rotation=-π/2, tellheight=false, 
         #               fontsize=14)
    end
end

function plot_directional_tuning(gidx::DirectionFiltered;kwargs...)
    with_theme(plot_theme) do
        fig = Figure(size=(350,600))
        lg = GridLayout(fig[1,1])
        plot_directional_tuning!(lg, gidx;kwargs...)
        fig
    end
end

function plot_egocentric_gaze_tuning!(lg, λleft::Vector{<:Vector{<:Real}}, λright::Vector{<:Vector{<:Real}})
    for i in 1:length(λleft)
        ax = Axis(lg[i,1])
        fidx_left = findall(isfinite, λleft[i])
        fidx_right = findall(isfinite, λright[i])
        xx = [fill(1.0, length(fidx_left));fill(2.0, length(fidx_right))]
        yy = [λleft[i][fidx_left];λright[i][fidx_right]]
        boxplot!(ax, xx, yy, color=Cycled(i),show_outliers=false)
        ax.xticks = (1:2, ["Left","Right"])
        xlims!(ax, 0.5, 2.5)
        ax.ylabel = "Firing rate [Hz]"
    end
end

function plot_egocentric_gaze_tuning(λleft::Vector{<:Vector{<:Real}}, λright::Vector{<:Vector{<:Real}})
    with_theme(plot_theme) do
        fig = Figure()
        lg = GridLayout(fig[1,1])
        plot_egocentric_gaze_tuning!(lg, λleft, λright)
        fig
    end
end

function plot_field_directionality(rf_spatial, gidx, λleft, λright)
    with_theme(plot_theme) do
        fig = Figure(size=(1024, 600))
        lg1 = GridLayout(fig[1,1])  
        plot_field_directionality!(lg1, gidx, rf_spatial)
        lg2 = GridLayout(fig[1,2])
        plot_egocentric_gaze_tuning!(lg2, λleft, λright)
        Label(lg2[1,1,TopLeft()], "D")
        colsize!(fig.layout, 2, Relative(0.2))
        fig
    end
end

function plot_left_vs_right_rate(args...)
    with_theme(plot_theme) do
        fig = Figure()
        lg = GridLayout(fig[1,1])
        plot_left_vs_right_rate!(lg, args...)
        link_cameras_lscene(fig)
        fig
    end
end

function plot_left_vs_right_rate!(lg, gidx::DirectionFiltered, left_gaze_place_dir_idx::Vector{NTuple{3,Int64}}, right_gaze_place_dir_idx::Vector{NTuple{3,Int64}}, mm::SimpleMesh, m_floor::SimpleMesh)
    occupancy = gidx.occupancy[1]
    weight = gidx.weight[1]
    lscene_left = LScene(lg[1,1], show_axis=false)
    lscene_right = LScene(lg[1,2], show_axis=false)

     λ_left = Hippocampus.get_view_rate_map(occupancy, weight, left_gaze_place_dir_idx)
     λ_right = Hippocampus.get_view_rate_map(occupancy, weight, right_gaze_place_dir_idx)

    cr = extrema(filter(isfinite, [λ_left;λ_right]))

    plotmesh!(lscene_left, mm, color=:lightgray, showsegments=true, hide_ceiling=true, hide_floor=true)
    plotmesh!(lscene_left, mm, color=λ_left , colorrange=cr, showsegments=false, hide_ceiling=true, hide_floor=false)

    plotmesh!(lscene_right, mm, color=:lightgray, showsegments=true, hide_ceiling=true, hide_floor=true)
    plotmesh!(lscene_right, mm, color=λ_right , colorrange=cr, showsegments=false, hide_ceiling=true, hide_floor=false)
    Colorbar(lg[1,3], colorrange=cr, label="Firing rate [Hz]")
    Label(lg[1,1,Top()], "Left gaze", tellwidth=false)
    Label(lg[1,2,Top()], "right gaze", tellwidth=false)
    # TODO: Indicate place field and direction
    place_idx = unique(getindex.([left_gaze_place_dir_idx;right_gaze_place_dir_idx],2))
    angle_idx = mode(getindex.([left_gaze_place_dir_idx;right_gaze_place_dir_idx],3))
    ϕ = gidx.anglebins[angle_idx]
    #bb = find_boundary(m_floor[place_idx])
    m_floor2 = Translate(0.0, 0.0, -0.1)(m_floor)
    bb = m_floor2[place_idx]
    cm = mean(Point3f.(Tuple.(centroid.(bb))))
    viz!(lscene_left, m_floor2, color=:darkgray, showsegments=true)
    viz!(lscene_left, bb, color=:blue)
    arrows3d!(lscene_left, cm,2.0*Point3f(cos(ϕ), sin(ϕ), 0.0), color=:orange)
    viz!(lscene_right, m_floor2, color=:darkgray, showsegments=true)
    viz!(lscene_right, bb, color=:blue)
    arrows3d!(lscene_right, cm,2.0*Point3f(cos(ϕ), sin(ϕ), 0.0), color=:orange)
end

function plot_field_traversals!(lg, gidx::DirectionFiltered, udata::UnityData;floorcolor=:lightgray, kwargs...)
    # get the trajectories 
    trialidx = unique(getindex.(gidx.index[1], 5))
    trajectories = Point2f[]
    trajectory_color = Float64[]
    for tidx in trialidx
        tu,posx, posy,_ = get_trial(udata,tidx;trial_start=2);
        color_idx = range(0.0, stop=1.0, length=length(posx))
        for p in zip(posx, posy) 
            push!(trajectories, Point2f(p...))
        end
        push!(trajectories, Point2f(NaN))
        append!(trajectory_color, collect(color_idx))
        push!(trajectory_color, NaN)
    end
    ax = Axis(lg[1,1], aspect=1)
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=3))
    viz!(ax, m_floor;color=floorcolor)
    hidedecorations!(ax)
    ax.bottomspinevisible = false
    ax.leftspinevisible = false
    colormap = get(kwargs, :colormap, :viridis)
    ll = lines!(ax, trajectories, color=trajectory_color, colormap=colormap)
    # color bar
    Colorbar(lg[2,1],ll, vertical=false, flipaxis=false,ticks=([0.05,0.95],["start","end"]),label="Subject position")
    ax
end

function plot_field_traversals(gidx, qdata;_plot_theme=plot_theme, kwargs...)
    with_theme(_plot_theme) do
        fig = Figure(size=(600,600))
        lg = GridLayout(fig[1,1])
        plot_field_traversals!(lg, gidx, qdata;kwargs...)
        fig
    end
end


function plot_field_direction_tuning!(lg, ::Type{MajorAxisDirectionTuning}, celldir::String,idx::Union{Int64, Nothing};_plot_theme=plot_theme, kwargs...)
    mdt,rf,jm = cd(celldir) do
        mdt = MajorAxisDirectionTuning(;kwargs...)
        rf = get_response_fields(SpatialResponseFields, get(kwargs, :nshuffles, 1000);kwargs...)
        jm = JointMap(;kwargs...)
        mdt, rf, jm
    end
    plot_field_direction_tuning!(lg, mdt, rf, jm,idx;_plot_theme=_plot_theme,kwargs...)
end

function plot_field_direction_tuning!(lg, mdt::MajorAxisDirectionTuning, rf_spatial::SpatialResponseFields, jm::JointMap,::Nothing;start_label='A', kwargs...)
    # plot all
    lgs = [GridLayout(lg[i,1]) for i in 1:length(mdt.ms)]
    for (i,_lg) in enumerate(lgs)

        label_range = range(start_label, step=1, length=3)
        label = string.(label_range[1:2])
        start_label = last(label_range)
        if i > 1
            show_titles = false
        else
            show_titles = true
        end
        plot_field_direction_tuning!(_lg, mdt, rf_spatial,jm,i;label=label, show_titles=show_titles, show_distr_ylabel=false, kwargs...)
    end
    Label(lg[1:length(lgs), 2], "Forward - reverse", rotation=π/2, tellheight=false)
end

function plot_field_direction_tuning!(lg, mdt::MajorAxisDirectionTuning, rf_spatial::SpatialResponseFields, jm::JointMap,idx::Integer;_plot_theme=plot_theme, show_titles=true, label=["A","B"], use_boxplot=true, show_distr_ylabel=true, kwargs...)
    nrefinements = rf_spatial.args[:nrefinements] 
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p));
    v = mdt.v
    # FIXME: This doesnt work
    spatial_clusters = rf_spatial.clusters
    @assert size(v,2) == length(spatial_clusters)

    cm = mean(Point2f.(Tuple.(centroid.(m_floor[spatial_clusters[idx]]))))

    λf = mdt.spike_count_forward[idx]./mdt.occupancy_forward[idx]
    λr = mdt.spike_count_reverse[idx]./mdt.occupancy_reverse[idx]
    q1,q2 = Hippocampus.permutation_test(mean, λf,λr)
    spm_forward = SpatialMapNew(jm, m_floor;trialidx=mdt.trialidx_forward[idx])
    spml_forward = SmoothedMap(spm_forward;method=:laplace, α=0.1, niter=50)
    spm_reverse = SpatialMapNew(jm, m_floor;trialidx=mdt.trialidx_reverse[idx])
    spml_reverse = SmoothedMap(spm_reverse;method=:laplace, α=0.1, niter=50)
    cr0 = extrema(filter(isfinite, rf_spatial.λ))
    λ_forward = get_rate_map(spml_forward)
    cr_f = extrema(filter(isfinite, λ_forward))
    λ_reverse = get_rate_map(spml_reverse)
    cr_r = extrema(filter(isfinite, λ_reverse))
    cr = (minimum([cr0[1],cr_f[1], cr_r[1]]), maximum([cr0[2], cr_f[2], cr_r[2]]))
    
    colormap = get(kwargs, :colormap, :rain)
    ccolors = get_colors(colormap)
    lg1 = GridLayout(lg[1,1])
    Label(lg[1,1,TopLeft()], label[1])
    ax = plot_response_fields!(lg1, rf_spatial;_plot_theme=_plot_theme,colormap=colormap, show_colorbar=false, colorrange=cr, show_points=false, show_boundaries=true)
    lg2 = GridLayout(lg[1,2])
    ax2 = plot_response_fields!(lg2, rf_spatial,λ_forward, colormap=colormap, show_points=false, show_colorbar=false, colorrange=cr, show_boundaries=true)
    arrows2d!(ax2, cm, 5.0*Vec2(v[:,idx]), color=:white)
    lg3 = GridLayout(lg[1,3])
    ax3 = plot_response_fields!(lg3, rf_spatial,λ_reverse, colormap=colormap, show_points=false, show_colorbar=false, colorrange=cr, show_boundaries=true)
    if show_titles
        ax.title = "All trials"
        ax2.title = "Forward"
        ax3.title = "Reverse"
    end
    arrows2d!(ax3, cm, -5.0*Vec2(v[:,idx]), color=:black)
    Colorbar(lg[1,4], colormap=colormap, colorrange=cr, label="Firing rate [Hz]")
    lg4 = GridLayout(lg[1,5])
    Label(lg[1,5,TopLeft()], label[2])
    ax4 = Axis(lg4[1,1])
    if use_boxplot
        boxplot!(ax4, fill(1.0, length(q1)), q1-q2,color=:gray, show_outliers=false, show_notch=true)
    else
        violin!(ax4, fill(1.0, length(q1)), q1-q2,color=:gray, show_median=true)
    end
    Δλ = mean(λf) - mean(λr) 
    scatter!(ax4, [1.0], [Δλ], color=ccolors[idx])
    pv = searchsortedfirst(sort(q1-q2), Δλ)/length(q1)
    @show pv
    if pv < 0.01 || pv > 0.99
        mm = "**"
        if Δλ > 0
            va = :bottom
        else
            va = :top
        end
        text!(1.0, Δλ, text=mm, align=(:center, va))
        # adjust ylims
        ax4.yautolimitmargin = (0.1f0,0.1f0)
    end
    ax4.bottomspinevisible = false
    ax4.xticklabelsvisible = false
    ax4.xticksvisible = false
    ax4.yaxisposition = :right
    ax4.leftspinevisible = false
    ax4.rightspinevisible = true
    if show_distr_ylabel
        ax4.ylabel = "Forward - reverse"
    end
    colsize!(lg, 5, 50)
end

function plot_field_direction_tuning(args...;_plot_theme=plot_theme, figsize=(700,250), kwargs...)
    with_theme(_plot_theme) do
        fig = Figure(size=figsize)
        lg = GridLayout(fig[1,1])
        plot_field_direction_tuning!(lg, args...; kwargs...)
        fig
    end
end

function plot_field_direction_summary!(lg, ::Type{MajorAxisDirectionTuning}, celldirs::Vector{String};colorbar_below=true)
    v = Vector{Matrix{Float64}}(undef, length(celldirs))
    cm = Vector{Matrix{Float64}}(undef, length(celldirs))
    ms = Vector{Vector{Float64}}(undef, length(celldirs))
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=3))
    for (ii,celldir) in enumerate(celldirs)
        mdt,rf = cd(celldir) do
            mdt = MajorAxisDirectionTuning(;only_full_traversal=true, nrefinements=(p=3,g=2), min_speed=1.0, trial_start=2, smooth=true, smoothing_method=:laplace, α=0.1, niter=50, min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02, pv_threshold=0.001, redo=fname->false)
            rf = get_response_fields(Hippocampus.SpatialResponseFields, 1000;nrefinements=(p=3,g=2),smooth=true, smoothing_method=:laplace, α=0.1, niter=50, redo=fname->false, min_speed=1.0, min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02,trial_start=2, pv_threshold=0.001)
            mdt, rf
        end
        v[ii], cm[ii], ms[ii]= (mdt.v, mdt.μ, mdt.ms)
    end
    v, cm, ms

    ax = Axis(lg[1,1], aspect=1)
    plot_pillars!(ax)
    viz!(ax, m_floor;color=:lightgray)
    pp = Point2f.(eachcol(reduce(hcat, cm)))
    vv = Point2f.(eachcol(reduce(hcat, v)))
    mms = reduce(vcat, ms)
    arrows2d!(ax, pp, vv, color=mms)
    if colorbar_below
        Colorbar(lg[2,1],colorrange=extrema(mms),label="Field size",vertical=false, flipaxis=false) 
    else
        cb = Colorbar(lg[1,2],colorrange=extrema(mms),label="Field size")
        cb.alignmode = Mixed(right=0)
    end
    hidedecorations!(ax)
    hidespines!(ax)
end

function plot_field_direction_summary(::Type{MajorAxisDirectionTuning}, celldirs::Vector{String};_plot_theme=plot_theme)
    with_theme(_plot_theme()) do
        fig = Figure()
        lg = GridLayout(fig[1,1])
        plot_field_direction_summary!(lg, MajorAxisDirectionTuning, celldirs)
        fig
    end
end

"""
Illustrate 
"""
function plot_directional_view!(lg, mdt::MajorAxisDirectionTuning, rf_spatial::SpatialResponseFieldsAll, rf_gaze::GazeResponseFieldsAll, jm::JointMap,idx::Union{Int64, Nothing}=nothing;do_unfold_maze=false, kwargs...)
    # We need two view maps; one for each direction
    # TODO: Make this more flexible
    nrefinements = rf_gaze.args[:nrefinements]
    mm = get_maze_mesh(;nrefinements=nrefinements.g);
    m_floor = repair_mesh(Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p)))
    bb = find_boundary(m_floor)
    if do_unfold_maze
        use_maze = unfold_maze(mm)
    else
        use_maze = mm
    end
    hd_bins = range(0.0, stop=2π, length=24) 
    res = issignificant(mdt)
    if idx === nothing
        idx = findfirst(res)
    end
    if mdt.spatial_clusters === nothing
        spatial_clusters = getfields(rf_spatial;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
    else
        spatial_clusters = mdt.spatial_clusters
    end
    λ_forward = mean(filter(isfinite, mdt.spike_count_forward[idx]./mdt.occupancy_forward[idx]))
    λ_reverse = mean(filter(isfinite, mdt.spike_count_reverse[idx]./mdt.occupancy_reverse[idx]))
    if λ_forward > λ_reverse
        arrow_color = [:orange, :black]
    else
        arrow_color = [:black, :orange]
    end
    length(res) == length(spatial_clusters) || error("We have $(length(spatial_clusters)) spatial clusters and $(length(res)) significance results.")
    # get the distribution of head direction for the relevant trials
    spatial_cluster = spatial_clusters[idx]
    bb_spatial = find_boundary(m_floor, spatial_cluster)
    if isempty(rf_gaze.clusters)
        viewclusters = getfields(rf_gaze;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
    else
        viewclusters = rf_gaze.clusters
    end

    # get distribution over 
    colormap = get(kwargs, :colormap, :viridis)
    ccolor = get_colors(colormap)
    lscenes = Any[]
    for (ii,(trialidx, acolor)) in enumerate(zip([mdt.trialidx_forward[idx], mdt.trialidx_reverse[idx]], arrow_color))
        # get all time points
        qidx = filter(k->(k[2] in spatial_cluster)&&(k[4] in trialidx), jm.index) 
        # create a view map 
        vm = ViewMapNew(jm, mm;trialidx=trialidx, placebins=spatial_cluster)
        vml = SmoothedMap(vm;method=:laplace, α=0.1, niter=50)
        # smooth?
        lgv = GridLayout(lg[1,ii], alignmode=Inside())
        #plot_response_fields!(lgv, rf_gaze, get_rate_map(vm);floor_offset=0, hide_ceiling=true, indicate_north=true, show_points=true, colormap=:rain, ceiling_offset=0)
        lscene = LScene(lgv[1,1], show_axis=false, alignmode=Outside())
        push!(lscenes,lscene)
        λ = get_rate_map(vml)
        plotmesh!(lscene,use_maze;color=:lightgray,hide_ceiling=true, showsegments=false,indicate_north=false)
        if any(isfinite.(λ))
            pl = plotmesh!(lscene,use_maze;color=λ,hide_ceiling=true, showsegments=true, colormap=colormap)
            Colorbar(lgv[1,2], colorrange=extrema(filter(isfinite, λ)), colormap=colormap, label="Firing rate [Hz]")
        end
        #indicate north
        arrows2d!(lscene, Point3f(0.0, 12.5, 1.0), Vec3f(0.0, 2.5, 0.0), color=:blue,overdraw=true)
        viz!(lscene, bb;color=:black, segmentsize=3.0)
        plot_pillars!(lscene)
        # show the fields
        # do this a bit more cleverly
        #
        for (pq,cq) in zip(viewclusters,ccolor)
            plotpoints!(lscene,pq,use_maze;pointsize=10, color=cq,overdraw=true)
        end
        if ii == 2 # reverse
            v = -5*mdt.v[:,idx]
        else
            v = 5*mdt.v[:,idx]
        end
        arrows2d!(Point3f(mdt.μ[:,idx]..., 0.5), Vec3f(v...,0.0);color=acolor, overdraw=true)
        viz!(lscene, bb_spatial, segmentsize=3, color=:black)
        ax = PolarAxis(lg[1,ii], width=Relative(0.5),height=Relative(0.4),
                                 halign=0.8, valign=0.95, clipcolor=:gray75,clip=false)
        # polar always has aspect of 1, so reverse engineering what the width and height should be
        ax.rticksvisible = false 
        ax.rticklabelsvisible = false
        ax.thetaticksvisible = false 
        ax.rgridvisible = true
        ax.thetagridvisible = true
        ax.thetaticklabelsvisible = false
        #ax.title = "Head dir"
        #ax.titlegap = -5
        text!(lscene, 0.8, 0.925, text="Head dir", space=:relative, align=(:center, :bottom), overdraw=true)
        # the the head direction
        cc = countmap(getindex.(qidx, 3))
        if sum(values(cc)) > 0
            kk = sort(collect(keys(cc)))
            barplot!(ax, hd_bins[kk], [cc[k] for k in kk])
        end
    end
    link_cameras_lscene(lscenes)
    #Label(lg[1,2,Top()], "Head direction")
    #colsize!(lg, 2, Aspect(1,1))
end

function plot_directional_view!(lg, celldir::String,idx;niter_spatial=50, niter_gaze=niter_spatial, kwargs...)
    mdt, rf_spatial, rf_gaze, jm = cd(celldir) do
        mdt = MajorAxisDirectionTuning(;niter=niter_spatial, only_full_traversal=get(kwargs, :only_full_traversal, true), kwargs...)
        rf_spatial = get_response_fields(SpatialResponseFields, get(kwargs, :nshuffles, 10_000);niter=niter_spatial,kwargs...) 
        rf_gaze = get_response_fields(GazeResponseFields, get(kwargs, :nshuffles, 10_000);niter=niter_gaze, kwargs...) 
        jm = JointMap(;kwargs...)
        mdt, rf_spatial, rf_gaze, jm
    end
    plot_directional_view!(lg, mdt, rf_spatial, rf_gaze, jm, idx;kwargs...)
end

function plot_directional_view(args...;plot_theme=theme_minimal(), kwargs...)
    with_theme(plot_theme) do
        fig = Figure(size=(574,275))
        lg = GridLayout(fig[1,1])
        plot_directional_view!(lg, args...;kwargs...)
        link_cameras_lscene(fig)
        fig
    end
end

function plot_direction_view_summary(;plot_theme=theme_minimal())
    place_cells_width_directed_fields = readlines(open(joinpath(@__DIR__, "..", "data","place_cells_with_oriented_fields.txt")))
    view_cells = readlines(open(joinpath(@__DIR__, "..", "data","view_cells.txt")))
    directional_view_cells = intersect(view_cells, place_cells_width_directed_fields)
    fname = joinpath(@__DIR__, "data", "direction_view_summary_data.jld2")
    if isfile(fname)
        vv, poster_overlaps = JLD2.load(fname, "vv","poster_overlaps")
    else
        occlusion_data = map(directional_view_cells) do celldir 
        try
            Hippocampus.compute_place_direction_view(celldir;only_full_reversal=true, nrefinements=(p=3,g=2),smooth=true, smoothing_method=:laplace, α=0.1, niter_spatial=50, niter_gaze=25, redo=fname->false, min_speed=1.0, min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02,trial_start=2, pv_threshold=0.001, nshuffles=1000)
        catch ee
                @show celldir
                return zeros(0,0), Symbol[]
            end
        end
        qq_poster_view = map(directional_view_cells) do celldir
            qq = cd(celldir) do
                Hippocampus.find_poster_view_intersection(nshuffles=1000,nrefinements=(p=3,g=2),smooth=true, smoothing_method=:laplace, α=0.1, niter=25, redo=fname->false, min_speed=1.0, min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02,trial_start=2, pv_threshold=0.001)
            end
            qq
        end
        vv,poster_overlaps = summarize_occlusion_data(occlusion_data, qq_poster_view)
        JLD2.save(fname, Dict("vv"=>vv, "poster_overlaps"=>poster_overlaps))
    end
    cidx = findall(vv.>0) 

    mx = maximum(poster_overlaps)+1
    Z = zeros(mx,mx)
    for (i1,i2) in eachcol(poster_overlaps)
        Z[i2+1,i1+1] += 1
    end
    Z[1,1] = NaN # exclude (0,0)
    with_theme(plot_theme) do
        fig = Figure(size=(590,280))
        lg1 = GridLayout(fig[1,1])
        plot_directional_view!(lg1, directional_view_cells[cidx[1]],1;nrefinements=(p=3,g=2),smooth=true, smoothing_method=:laplace, α=0.1, niter_spatial=50, niter_gaze=25, redo=fname->false, min_speed=1.0, min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02,trial_start=2, pv_threshold=0.001, nshuffles=1000, do_unfold_maze=true,colormap=:rain)
        Label(lg1[1,1, TopLeft()], "A")
        Label(lg1[1,2,TopLeft()], "B")
        lg2 = GridLayout(fig[1,2], alignmode=Inside())
        Label(lg2[1,1,TopLeft()], "C")
        ax = Axis(lg2[3,1])
        cc = countmap(poster_overlaps[2,:])
        barplot!(ax, collect(keys(cc)), collect(values(cc)), color=:gray)
        ax.xlabel = "Num non-occluded"
        ax.ylabel = "Count"
        ax2 = Axis(lg2[2,1])
        hh = heatmap!(ax2, Z;colormap=:dense)
        Colorbar(lg2[1,1],hh, label="Count", vertical=false, ticklabelpad=1.5)
        ax2.xticks = (1:mx, string.([0:mx-1;]))
        ax2.xticklabelsvisible = false
        ax2.yticks = (1:mx, string.([0:mx-1;]))
        ax2.ylabel = "Poster\noverlapping"
        rowsize!(lg2, 2, Aspect(1, 1))
        rowgap!(lg2, 5)
        colsize!(fig.layout, 2, 70)
        fig
    end
end