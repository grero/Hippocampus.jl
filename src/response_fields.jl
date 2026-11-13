using Meshes
using BetaKDE
using Makie.Observables
abstract type AbstractResponseFields end

struct SpatialResponseFields <: AbstractResponseFields
    λ::Vector{Float64}
    binidx::Vector{Int64}
    gamma_params::Matrix{Float64} # gaamma parameter fit for the null distribution; two parameters per bin
    clusters::Union{Vector{Vector{Int64}}, Nothing}
    args::Dict{Symbol,Any}
end

abstract type AbstractResponseFieldsSimple <: AbstractResponseFields end

struct SpatialResponseFieldsSimple <: AbstractResponseFieldsSimple
    λ::Vector{Float64}
    fieldindices::Vector{Vector{Int64}}
    baseline_percentile_threshold::Float64
    peak_percentile_threshold::Float64
    peak_threshold::Float64 
    args::Dict{Symbol,Any}
end

SpatialResponseFieldsAll = Union{SpatialResponseFields, SpatialResponseFieldsSimple}

get_axis_type(::Type{<:SpatialResponseFieldsAll}) = (Axis, (aspect=1,xticksvisible=false, yticksvisible=false,
                                                            xticklabelsvisible=false,
                                                            yticklabelsvisible=false,
                                                            leftspinevisible=false,
                                                            bottomspinevisible=false))

get_axis_type(::Type{Observable{T}}) where T<:SpatialResponseFieldsAll = get_axis_type(T)

DPHT.filename(::Type{SpatialResponseFieldsSimple}) = "spatial_response_fields_simple.jld2"

struct GazeResponseFieldsSimple <: AbstractResponseFieldsSimple
    λ::Vector{Float64}
    fieldindices::Vector{Vector{Int64}}
    baseline_percentile_threshold::Float64
    peak_percentile_threshold::Float64
    peak_threshold::Float64 
    args::Dict{Symbol,Any}
end

DPHT.filename(::Type{GazeResponseFieldsSimple}) = "gaze_response_fields_simple.jld2"

function process_kwargs(::Type{<:AbstractResponseFieldsSimple},h::UInt32=zero(UInt32);baseline_percentile_threshold=10, peak_percentile_threshold=95, peak_threshold=0.5, kwargs...)
    h = process_kwargs(JointMap,h;kwargs...)
    h = CRC32c.crc32c(string(:baseline_percentile_threshold=>baseline_percentile_threshold),h)
    h = CRC32c.crc32c(string(:peak_percentile_threshold=>peak_percentile_threshold), h)
    h = CRC32c.crc32c(string(:peak_threshold=>peak_percentile_threshold),h)
    h
end

getfields(x::AbstractResponseFieldsSimple;kwargs...) = x.fieldindices

get_mesh(::Type{SpatialResponseFieldsSimple},nrefinements::NamedTuple) = Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
maptype(::Type{SpatialResponseFieldsSimple}) = SpatialMapNew

get_mesh(::Type{GazeResponseFieldsSimple},nrefinements::NamedTuple) = get_maze_mesh(;nrefinements=nrefinements.g)
maptype(::Type{GazeResponseFieldsSimple}) = ViewMapNew


function get_colors(colormap::Symbol)
    if in([:rain , :navia])(colormap)
        ccolors = [:red, :gold, :orangered, :orange, :salmon, :coral3, :goldenrod1, :firebrick, :tan1, :sienna]
    elseif in([:jet])(colormap)
        ccolors = [:darkorchid4, :sandybrown, :navajowhite4, :wheat, :lightsalmon]
    elseif in([:viridis])(colormap)
        ccolors = [:red, :sandybrown, :sienna, :salmon, :goldenrod1, :firebrick, :tan1, :sienna]
    else
        ccolors = Makie.wong_colors()
    end 
    return ccolors
end

DPHT.filename(::Type{SpatialResponseFields}) = "spatial_response_fields.jld2"
get_mesh(::Type{SpatialResponseFields},nrefinements::NamedTuple) = Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
get_mesh(::Type{SpatialResponseFields},nrefinements::Integer) = Shadow("xy")(floor_topology3(;nrefinements=nrefinements))
maptype(::Type{SpatialResponseFields}) = SpatialMapNew
get_sic_type(::Type{SpatialResponseFields}) = SpatialInformationContent

struct GazeResponseFields <: AbstractResponseFields
    λ::Vector{Float64}
    binidx::Vector{Int64}
    gamma_params::Matrix{Float64} # gaamma parameter fit for the null distribution; two parameters per bin
    clusters::Union{Vector{Vector{Int64}}, Nothing}
    args::Dict{Symbol,Any}
end

function JLD2.rconvert(::Type{T}, nt::NamedTuple)  where T <: Union{SpatialResponseFields, GazeResponseFields}
    if length(nt) == 5
        return T(nt.λ, nt.binidx, nt.gamma_params, nt.clusters, nt.args)
    else
        return T(nt.λ, nt.binidx, nt.gamma_params, nothing, nt.args)
    end
end

GazeResponseFieldsAll = Union{GazeResponseFields, GazeResponseFieldsSimple}

get_axis_type(::Type{<:GazeResponseFieldsAll}) = (LScene, (show_axis=false,))
get_axis_type(::Type{<:Observable{<:GazeResponseFieldsAll}}) = (LScene, (show_axis=false,))

DPHT.filename(::Type{GazeResponseFields}) = "gaze_response_fields.jld2"
get_mesh(::Type{GazeResponseFields},nrefinements::NamedTuple) = get_maze_mesh(;nrefinements=nrefinements.g)
maptype(::Type{GazeResponseFields}) = ViewMapNew
get_sic_type(::Type{GazeResponseFields}) = GazeInformationContent

function process_kwargs(::Type{<:AbstractResponseFields},h::UInt32=zero(UInt32);nshuffles=10_000, nrefinements=(p=3,g=2),trial_start=2,smooth=false, smoothing_method=:gaussian, σ=3, α=1000.0^2,pv_threshold=0.05, use_trials=:all, kwargs...)
    h = process_kwargs(JointMap,h;kwargs...)
    if nshuffles != 10_000
        h = CRC32c.crc32c(string(:nshuffles=>nshuffles),h)
    end
    if nrefinements != (p=3,g=2)
        h = CRC32c.crc32c(string(:nrefinements=>nrefinements),h)
    end
    if trial_start != 2
        h = CRC32c.crc32c(string(:trial_start=>trial_start),h)
    end
    if pv_threshold != 0.05
        h = CRC32c.crc32c(string(:pv_threshold=>pv_threshold),h)
    end
    if smooth
        h = CRC32c.crc32c(string(:smoothing_method=>smoothing_method),h)
        if smoothing_method==:gaussian
            h = CRC32c.crc32c(string(:σ=>σ),h)
        elseif smoothing_method==:laplace
            α = get(kwargs, :α, 0.1)
            niter = get(kwargs, :niter, 100)
            h = CRC32c.crc32c(string(:α=>α),h)
            h = CRC32c.crc32c(string(:niter=>niter),h)
        elseif smoothing_method == :adaptive
            h = CRC32c.crc32c(string(:α=>α),h)
        else
            error("Unkown smoothing method $(smoothing_method)")
        end
    end
    if use_trials != :all
         h = CRC32c.crc32c(string(:use_trials=>use_trials),h)
    end
    h
end

function getfields(rf::Union{SpatialResponseFields,GazeResponseFields};cluster_threshold=0.001)
    clusters = get_num_fields(rf,cluster_threshold)
    [rf.binidx[c] for c in clusters]
end

function get_binindex(rf::AbstractResponseFields)
    rf.binidx
end

function get_binindex(rf::AbstractResponseFields, pv_threshold)
    λ = rf.λ
    exceeds = fill(false, size(λ,1))
    gamma_params = rf.gamma_params
    for (i,_λ) in enumerate(λ)
        _params = gamma_params[:,i]
        if all(isfinite.(_params))
            G = Gamma(_params...)
            threshold = percentile(G,100*(1-pv_threshold))
            exceeds[i] = _λ > threshold
        end
    end
    binidx = findall(exceeds) 
    binidx
end

function get_response_fields(::Type{T}, nshuffles::Integer;nrefinements=(p=3,g=2), trial_start=2, redo=fname->false, do_save=true, smooth=false, prog_offset=0, load_only=false, pv_threshold=0.05, use_fitted=false, kwargs...) where T <: Union{GazeResponseFields, SpatialResponseFields}
    h = process_kwargs(T;nshuffles=nshuffles, nrefinements=nrefinements,trial_start=trial_start,smooth=smooth,pv_threshold=pv_threshold, kwargs...)
    args = Dict(:nshuffles=>nshuffles, :nrefinements=>nrefinements, :trial_start=>trial_start, :smooth=>smooth,:pv_threshold=>pv_threshold,:use_trials=>get(kwargs, :use_trials, :all))
    @assert typeof(args) == fieldtype(T, :args)
    args[:dir] = pwd()
    if smooth
        args[:smoothing_method] = get(kwargs, :smoothing_method, :gaussian)
        smoothing_method = get(kwargs, :smoothing_method, :gaussian)
        if smoothing_method == :gaussian
            args[:σ] = get(kwargs, :σ, 3.0)
        elseif smoothing_method == :laplace
            args[:α] = get(kwargs, :α, 0.1)
            args[:niter] = get(kwargs, :niter, 100)
        elseif smoothing_method == :adaptive
            args[:α]= get(kwargs, :α, 1000.0^2)
        end
    end
    fname = DPHT.filename(T)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    do_compute = true 
    obj = nothing
    if !redo(fname) && isfile(fname)
        obj = load_jld2(T, fname;typemap=Dict("Hippocampus.SpatialResponseFields"=>JLD2.Upgrade(SpatialResponseFields),
                                              "Hippocampus.GazeResponseFields"=>JLD2.Upgrade(GazeResponseFields)))
        if isa(obj, JLD2.ReconstructedMutable)
            do_compute = true
        elseif isnothing(obj.clusters)
            # TODO: This doesn't work, obj.clusters can actually be empty
            _clusters = getfields(obj;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
            obj2 = T(obj.λ,obj.binidx, obj.gamma_params, _clusters, obj.args)
            obj = obj2
            do_save = true
            do_compute = false
        else
            do_compute = false
            do_save = false
        end
    elseif use_fitted
        # load an object where the only difference is the pv_threshold and check whether
        # this object has a gamma fit for the surrogate distribution
        _fname = DPHT.filename(T)
        files = glob(replace(_fname, ".jld2"=>"*.jld2"))
        if !isempty(files)
            for f in files
                _obj = load_jld2(T,f)
            end

        end
        obj = nothing
        do_compute = false
    elseif load_only
        obj = nothing
        do_compute = false
    end
    if do_compute
        # TODO: Here we can actually check if we an object already computed and surrogates fitted
        sp = Spiketrain()

        rp = cd(DPHT.process_level(level(RippleData))) do
            RippleData()
        end
        sp_r = RandomlyShiftedSpiketrains(;nshifts=nshuffles, use_trials = args[:use_trials], trial_start=args[:trial_start])

        unity_gaze_data = cd(DPHT.process_level("session")) do
            UnityRaytraceData(raytrace_fname="unityfile_eyelink_new.csv";redo=fname->false)
        end
        jocc = cd(DPHT.process_level(level(JointOccupancy))) do
            JointOccupancy(;redo=fname->false, nrefinements=nrefinements,trial_start=trial_start,kwargs...)
        end
        jocc_filtered = JointFilteredOccupancy(jocc, unity_gaze_data;kwargs...)
        sic = zeros(nshuffles)
        mm = get_mesh(T,nrefinements)
        vpvrpb = ViewAndPlaceRepresentationNew(sp,rp,unity_gaze_data;kwargs...)
        use_trials = get(kwargs, :use_trials, :all)
        jmb = JointMap(vpvrpb, jocc, jocc_filtered;use_trials=use_trials)
        spmb = maptype(T)(jmb,mm)
        if smooth
            if args[:smoothing_method] == :gaussian
                dmatrix = distancematrix(mm)
                smg = SmoothedMap(spmb;method=:gaussian, σ=args[:σ])
            elseif args[:smoothing_method] == :laplace
                Ls = get_normalize_laplacian(mm)
                @show "Laplace smooth"
                smg = SmoothedMap(spmb;method=:laplace, Ls=Ls, α=args[:α], niter=args[:niter])
            elseif args[:smoothing_method] == :adaptive
                smg = SmoothedMap(spmb;method=:adaptive, α=args[:α])
            else
                error("Unknown smoothing method $(args[:smoothing_method])")
            end
            λ = smg.weight./smg.occupancy
            λ[smg.unvisited] .= NaN
        else
            # get the rate per bin
            λ = spmb.weight./spmb.occupancy
        end
        λ_shuffled = zeros(size(λ,1), nshuffles)
        @showprogress "Computing shuffled firing rates..." offset=prog_offset for (i,sptrain) in enumerate(eachcol(sp_r.timestamps))
            vpvrp = ViewAndPlaceRepresentationNew(sptrain/1000.0,rp,unity_gaze_data;kwargs...)
            jm = JointMap(vpvrp, jocc, jocc_filtered;use_trials=use_trials)
            spm = maptype(T)(jm,mm)
            if smooth
                if args[:smoothing_method] == :gaussian
                    smg = SmoothedMap(spm;dmatrix=dmatrix, method=:gaussian, σ=args[:σ])
                elseif args[:smoothing_method] == :laplace
                    smg = SmoothedMap(spm;Ls=Ls, method=:laplace, α=args[:α], niter=args[:niter])
                elseif args[:smoothing_method] == :adaptive
                    smg = SmoothedMap(spmb;method=:adaptive, α=args[:α])
                end 
                λ_shuffled[:,i] .= smg.weight./smg.occupancy
                λ_shuffled[smg.unvisited,i] .= NaN
            else
                λ_shuffled[:,i] .= spm.weight./spm.occupancy
            end
        end
        exceeds = fill(false, size(λ,1))
        gamma_params = fill(NaN, 2,length(λ))
        for (i,_λ) in enumerate(λ)
            fidx = findall(isfinite, λ_shuffled[i,:])
            if ~isempty(fidx)
                G = fit(Gamma, λ_shuffled[i,fidx])
                gamma_params[:,i] .= params(G)
                threshold = percentile(λ_shuffled[i,fidx],100*(1-pv_threshold))
                exceeds[i] = _λ > threshold
            end
        end
        binidx = findall(exceeds)
        obj = T(λ,binidx, gamma_params, Vector{Int64}[], args)
        _clusters = getfields(obj;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
        resize!(obj.clusters, length(_clusters))
        obj.clusters .= _clusters
    end
    if do_save
        @show "Saving..."
        save_jld2(obj, fname)
    end
    obj
end


function overlap(qq1::Quadrangle, qq2::Quadrangle)
    s1 = segments(boundary(qq1))
    s2 = segments(boundary(qq2))
    res = false
    for _s1 in s1
        for _s2 in s2
            iq = intersection(_s1,_s2)
            if type(iq) != NotIntersecting
                res = true
                break
            end
        end
        if res
            break
        end
    end
    res
end

function consolidate(qq::Vector{<:Quadrangle})
    n = length(qq)
    can_merge = fill(false, n, n)
    #can_merge[diagind(can_merge)] .= true
    for i in 1:n-1
        for j in i+1:n
            #can_merge[j,i] = overlap(qq[i], qq[j])
            iq = intersection(qq[i], qq[j])
            if type(iq) != NotIntersecting
                can_merge[j,i] = true
            end
        end
    end
    can_merge
end


function consolidate_sym(qq::Vector{<:Quadrangle})
    n = length(qq)
    can_merge = fill(false, n, n)
    #can_merge[diagind(can_merge)] .= true
    for i in 1:n
        for j in 1:n 
            if Meshes.intersects(qq[i], qq[j])
                can_merge[j,i] = true
            end
        end
    end
    can_merge
end

function consolidate(can_merge::Matrix{Bool})
    to_process = [1:size(can_merge,2);]
    clusters = Vector{Int64}[]
    while !isempty(to_process)
        vidx = consolidate(can_merge, first(to_process))
        push!(clusters, unique(vidx))
        to_process = setdiff(to_process, vidx)
    end
    clusters
end

function consolidate(can_merge::Matrix{Bool},idx::Int64,visited::Set{Int64}=Set{Int64}())
    idx in visited && return Int64[]
    push!(visited, idx)
    vidx = findall(can_merge[:,idx])
    for _idx in vidx
        qidx = consolidate(can_merge, _idx, visited)
        append!(vidx, qidx)
    end
    push!(vidx, idx)
    return vidx 
end

function set_refinements(::Type{SpatialResponseFields},nr)
    (p=nr,g=2)
end

function set_refinements(::Type{GazeResponseFields},nr)
    (p=3,g=nr)
end

sic_type(::Type{GazeResponseFields}) = GazeInformationContent
sic_type(::Type{SpatialResponseFields}) = SpatialInformationContent

"""
    find_number_of_response_fields(celldir::String;kwargs...)

Estimate the number of distinct response fields by looking across spatial scales.
The size of a response field is defined by the scale at which that response field disappears.
"""
function find_number_of_response_fields(::Type{T}, celldir::String;nrefinements=[0,1,2,3], nshuffles=10_000, kwargs...) where T <: AbstractResponseFields
    #look for intersecting boundary
    qq = Any[]
    cd(celldir) do
        for nr in sort(nrefinements,rev=true)
            _nrefinements = set_refinements(T, nr)
            mm = get_mesh(T,_nrefinements)
            rf = get_response_fields(T,nshuffles;nrefinements=_nrefinements,kwargs...) 
            sic = compute_skaggs_sic(sic_type(T), nshuffles;nrefinements=_nrefinements,kwargs...)
            #only include this level if it is significant overall
            if issignificant(sic)
                append!(qq, mm[rf.binidx])
            end
        end
    end
    qq = convert(Vector{typeof(qq[1])}, qq)
    qqa = merge_fields(qq) 
end

function merge_fields(qqf::Vector{<:Quadrangle})
    can_merge = consolidate_sym(qqf)
    #clusters = Hippocampus.consolidate(can_merge)
    g = SimpleGraph(can_merge)
    clusters = connected_components(g)
    aa = Any[]
    for cluster in clusters
        if length(cluster) == 1
            push!(aa, boundary(qqf[cluster[1]]))
        else
            _aa = boundary(qqf[cluster[1]])
            for k in cluster[2:end]
                _aa = merge(_aa,boundary(qqf[k]))
            end
            push!(aa, _aa)
        end
    end
    aa
end

function merge_fields(rf::T) where T <: AbstractResponseFields
    mm = get_mesh(T, rf.args[:nrefinements])
    merge_fields(mm, rf.binidx)
end

function merge_fields(rf::T) where T <: SpatialResponseFields
    mm = Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=rf.args[:nrefinements].p))
    merge_fields(mm, rf.binidx)
end

function get_major_axis(rf::SpatialResponseFields;cluster_threshold=0.001)
    mm = Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=rf.args[:nrefinements].p))
    if isempty(rf.clusters)
        spatial_clusters = getfields(rf;cluster_threshold)
    else
        spatial_clusters = rf.clusters
    end
    v = Matrix{Float64}(undef, 2, length(spatial_clusters))
    μ = Matrix{Float64}(undef, 2, length(spatial_clusters))
    ms = zeros(size(v,2)) # field size
    for (i,c) in enumerate(spatial_clusters)
        mq = centroid.(mm[c])
        points = Tuple.(mq)
        XX = cat([[x,y] for (x,y) in points]...,dims=2)
        ss = svd(XX .- mean(XX, dims=2))
        # or just use the direction of maximum deviation?
        # major axis
        v[:,i] = ss.U[:,1]
        μ[:,i] = mean(Point2f.(Tuple.(mq)))
        ms[i] = ustrip(sum(measure.(mm[c])))
    end
    v,μ,ms, spatial_clusters
end

"""
    get_num_fields(rf::T) where T <: AbstractResponseFields

Get the null distribution for the number of random fields with size at least 
as big as those in the actual `rf`.
"""
function get_num_fields(rf::T) where T <: AbstractResponseFields
    mm = get_mesh(T, rf.args[:nrefinements])
    nm = nelements(mm)
    clusters = merge_fields(rf)
    nc = length.(clusters)
    n_sig = sum(nc)
    # cluster analysis
    nclusters = fill(0, length(clusters), 10_000)
    for i in 1:10_000
        bidx = sort(shuffle(1:nm)[1:n_sig])
        fclusters = merge_fields(mm, bidx)
        for j in 1:length(clusters)
            nclusters[j,i] = sum(length.(fclusters) .>= nc[j])
        end
    end
    nclusters
end

function get_num_fields(rf::T,α::Real) where T <: AbstractResponseFields
    nclusters = get_num_fields(rf)
    clusters = merge_fields(rf)
    clusters[dropdims(mean(nclusters,dims=2),dims=2) .< α]
end

function merge_fields(mm::SimpleMesh, idx::Vector{<:Integer})
    # merge fields that are within diagonal distance
    # euclidean distance between centroids
    cm = centroid.(mm[idx])
    D = ustrip.(norm.(cm .- permutedims(cm)))
    ss = ustrip.(sqrt.(measure.(mm[idx])))
    # compare to the element size
    Sq = sqrt.(2*(0.5*ss .+ 0.5*permutedims(ss)).^2)
    # those elements that are within diagonal distance are connected
    Aq = D .<= Sq
    G = SimpleGraph(Aq)
    connected_components(G)
end

function merge_fields(xbins::AbstractVector{<:Real}, ybins::AbstractVector{<:Real}, idx::Vector{<:Integer})
    xy = [xbins ybins]
    D = pairwise(Euclidean(), permutedims(xy))
    ss = mean(sqrt.(diff(xbins).^2 + diff(ybins).^2))
    Aq = D .<= ss 
    G = SimpleGraph(Aq)
    connected_components(G)
end

function merge_fields(A::AbstractMatrix{<:Number}, idx::Vector{<:Integer})
    Aq = A[idx,idx]
    G = SimpleGraph(Aq)
    connected_components(G)
end

function run_cluster_analysis()
end

function find_boundaries(rf::T) where T <: AbstractResponseFields
    mm = get_mesh(T, rf.args[:nrefinements])
    cidx = getfields(rf)
    find_boundaries(mm, cidx)
end

function find_boundaries(mm::Domain, cidx::Vector{<:Vector{<:Integer}})
    boundaries = map(cidx) do _cidx
       find_boundary(mm, _cidx)
    end
    boundaries
end

"""
    find_fields(spm::T; peak_threshold=0.5, baseline_percentile_threshold=10, peak_percentile_threshold=95) where T <: AbstractMap

Identify contiguous peaks where the rate exceeds `peak_percentile_threshold` of the overall rate, and extend these
peaks until the activity reaches `peak_threshold*(λ - b0) + b0` where b0 is `baseline_percentile_threshold` of the overall
firing rate.
"""
function find_fields(spm::T; peak_threshold=0.5, baseline_percentile_threshold=10, peak_percentile_threshold=95,kwargs...) where T <: AbstractMap
    mm = spm.mm
    A = adjacencymatrix(mm)
    # TODO: Make this a bit more data dependent
    # Hm, maybe compute SIC after removing peaks and see when the SIC is no longer significant?
    # what does significance mean? Maybe not feasible to shuffle after every peak?
    # Maybe just use the stats we computed from the full analysis?
    # find the larget peak
    λ = get_rate_map(spm)
    fidx = findall(isfinite, λ)
    b0 = percentile(λ[fidx], baseline_percentile_threshold)
    b1 = percentile(λ[fidx], peak_percentile_threshold)
    fields = Vector{Int64}[]
    while true
        mx,midx = findmax(λ[fidx])
        if mx < b1
            break
        end
        use_threshold = peak_threshold*(λ[fidx[midx]]-b0)
        if use_threshold <= 0
            break
        end
        use_threshold += b0
        g = grow_region(midx, λ[fidx], A[fidx,fidx], use_threshold)  
        push!(fields, fidx[g])
        fidx = setdiff(fidx, fields[end])
        if isempty(fidx)
            break
        end
    end
    fields
end

function get_response_fields(::Type{T},args...;redo=fname->false, do_save=true, kwargs...) where T <: AbstractResponseFieldsSimple
    fname = DPHT.filename(T)
    h = process_kwargs(T;kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    do_compute = false
    if !isfile(fname) || redo(fname)
        do_compute=true
    else
        obj = load_jld2(T, fname)
        do_save = false
        if isa(typeof(obj), JLD2.ReconstructedMutable)
            args = Any[]
            for k in fieldnames(T)
                if k == :clusters && !(k in keys(obj))
                    push!(args, Int64[][])
                else
                    push!(args, obj[k])
                end
            end
            obj = T(args...)
            if isempty(obj.clusters)
                obj.clusters .= getfields(obj;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
            end
            do_save = true
        end
    end
    if do_compute
        nrefinements = get(kwargs, :nrefinements, (p=3,g=2))
        mm = get_mesh(T, nrefinements)
        jm = JointMap(;kwargs...)
        spm = maptype(T)(jm,mm)
        method = get(kwargs, :smoothing_method, :laplace)
        spml = SmoothedMap(spm;method=method, kwargs...) 
        ff = find_fields(spml;kwargs...)
        dd = Dict{Symbol,Any}(kwargs)
        baseline_percentile_threshold = pop!(dd, :baseline_percentile_threshold, 10)
        peak_percentile_threshold = pop!(dd, :peak_percentile_threshold, 95)
        peak_threshold = pop!(dd, :peak_threshold, 0.5)
        dd[:dir] = pwd()
        obj = T(get_rate_map(spml), ff, baseline_percentile_threshold, peak_percentile_threshold, peak_threshold,dd)
        if T <: SpatialResponseFields
            obj.clusters .= getfields(obj;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
        end
    end
    if do_save
        save_jld2(obj, fname)
    end
    obj
end

function find_view_field_intersections(;kwargs...)
    qq = Dict{Symbol,Any}()
    find_view_field_intersections!(qq;kwargs...)
    qq
end

function find_view_field_intersections!(qq::Dict{Symbol,Any};kwargs...)
    nshuffles = get(kwargs, :nshuffles, 10_000)
    rf_gaze = get_response_fields(GazeResponseFields, nshuffles;kwargs...)
    find_view_field_intersections!(qq, rf_gaze;kwargs...)
end

function find_poster_view_intersection(vidx::AbstractVector{<:Integer},mm::SimpleMesh)
    grouped_bins = group_bins(mm)
    poster_pillar_walls = [1, 3, 6,9, 11, 16]
    qq = fill(false, length(poster_pillar_walls))
    fv = in(vidx)
    for (jj,ii) in enumerate(poster_pillar_walls)
        qq[jj] = any(fv.(grouped_bins.pillar_idx[ii]))
    end
    qq
end

function find_poster_view_intersection(;kwargs...)
    nrefinements = get(kwargs, :nrefinements, (p=3,g=2))
    rf_gaze = get_response_fields(GazeResponseFields, get(kwargs, :nshuffles, 1000);kwargs...)
    mm = get_maze_mesh(;nrefinements=nrefinements.g)
    if isempty(rf_gaze.clusters)
        viewclusters = getfields(rf_gaze;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
    else
        viewclusters = rf_gaze.clusters
    end
    qq = fill(false, 6, length(viewclusters))
    if isempty(viewclusters)
        return qq
    end
    for (ii,vidx) in enumerate(viewclusters)
        qq[:,ii] = find_poster_view_intersection(vidx, mm)
    end
    qq
end

function find_poster_place_intersection(pidx::AbstractVector{<:Integer},m_floor::SimpleMesh;_poster_pos=poster_pos,k=2,kwargs...)
    kn = KNearestSearch(m_floor,k);
    qq = fill(false, 6)
    min_dist = fill(Inf,6)
    centroids = Tuple.(centroid.(m_floor[pidx]))
    ms = Meshes.ustrip.(sqrt.(measure.(m_floor[pidx])))
    for (jj,k) in enumerate(poster_names)
        pos = _poster_pos[k]
        # find the neighbors
        nidx, dd = searchdists(Meshes.Point(pos...), kn)
        qq[jj] = !isempty(intersect(nidx, pidx))
        min_dist[jj] = minimum(Meshes.ustrip.(dd))
        #for (p,m) in zip(centroids, ms)
        #    d = norm(pos .- p)
        #    if d < min_dist[jj]
        #         min_dist[jj] = d
        #    end
        #    qq[jj] = qq[jj] || d <= m
        #qq[jj] = any([norm(pos .- p) <= m for (p,m) in zip(centroids,ms)])
        #end
    end
    qq, min_dist
end

function find_poster_place_intersection(celldir::String;kwargs...)
    nrefinements = get(kwargs, :nrefinements, (p=3,g=2))
    m_floor = Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=nrefinements.p))
    rf_spatial = cd(celldir) do
        get_response_fields(SpatialResponseFields, get(kwargs, :nshuffles, 1000);kwargs...)
    end
    spatial_clusters = getfields(rf_spatial;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
    q = fill(false, 6,length(spatial_clusters))
    min_dist = fill(Inf, 6, length(spatial_clusters))
    if isempty(spatial_clusters)
        return q,min_dist
    end
    sessiondir = DPHT.get_level_path("session", celldir)
    udata = cd(sessiondir) do
        UnityData()
    end
    poster_pos =  Dict(k=>v[[1,3]] for (k,v) in udata.header["PosterLocations"])
    for (ii,pidx) in enumerate(spatial_clusters)
        q[:,ii],min_dist[:,ii] = find_poster_place_intersection(pidx, m_floor;_poster_pos=poster_pos,kwargs...)
    end
    q, min_dist
end

function find_view_field_intersections!(qq::Dict{Symbol,Any}, rf_gaze::GazeResponseFieldsAll;kwargs...)
    # TODO: This is hardcoded and should be made to dependend on the particular session We
    #       are looking at
    poster_pillar_walls = [1, 3, 6,9, 11, 16]
    nrefinments = get(kwargs, :nrefinements, (p=3,g=2))
    mm = get_maze_mesh(;nrefinements=nrefinments.g)
    grouped_bins = group_bins(mm)
    viewclusters = getfields(rf_gaze;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
    if isempty(viewclusters)
        return qq
    end

    vidx = reduce(vcat, viewclusters)
    qq_pillars = fill(false, 4)
    fv = in(vidx)
    if !(:pillars in keys(qq))
        qq[:pillars] = fill(0, 4)
    end
    for i in 1:4
        idx0 = (i-1)*4+1
        idx1 = i*4
        qq[:pillars][i] += any(fv.(reduce(vcat, grouped_bins.pillar_idx[idx0:idx1])))
    end
    for (jj,ii) in enumerate(poster_pillar_walls)
        kk = Symbol("poster$jj")
        if !(kk in keys(qq))
            qq[kk] = 0
        end
        qq[kk] += any(fv.(grouped_bins.pillar_idx[ii]))
    end
    for (k1,k2) in zip([:west_wall_idx, :east_wall_idx, :north_wall_idx, :south_wall_idx, :ceiling_idx, :floor_idx],[:west_wall, :east_wall, :north_wall, :south_wall, :ceiling, :floor])
        if !(k2 in keys(qq))
            qq[k2] = 0
        end
        qq[k2] += any(fv.(get(grouped_bins, k1, 0)))
    end
    qq
end

function find_view_field_intersections(celldirs::Vector{String};kwargs...)
    qq = Dict{Symbol,Any}()
    for celldir in celldirs
        cd(celldir) do
            find_view_field_intersections!(qq;kwargs...)
        end
    end
    qq
end


"""
    compute_view_field_distribution(::Type{T}, cells1::Vector{String}, cells2::Vector{String};redo=false, load_only=false, kwargs...) where T <: AbstractResponseFields

Compare the distribution of view fields between cells groups `cells1` and  `cells2`.

The function accepts the same keyword arguments as `get_response_fields`. It uses the KL-divergence
between the two maps as a measure of how different they are, and uses a random
permutation procedure to establish whether that difference is significant. 
"""
function compute_view_field_distribution(::Type{T}, cells1::Vector{String}, cells2::Vector{String};redo=false, load_only=false, kwargs...) where T <: AbstractResponseFields
    h = process_kwargs(T;kwargs...)
    h = CRC32c.crc32c(string(:cells1=>cells1),h)
    h = CRC32c.crc32c(string(:cells2=>cells2),h)
    hs = string(h, base=16)
    fname = "$(last(split(string(T), '.')))_view_field_comparison_($hs).jld2"
    fname = joinpath(@__DIR__, "..", "data", fname)
    if isfile(fname) && !redo
        return JLD2.load(fname)
    else
        celldirs = union(cells1, cells2)
        (n1,n2) = length.((cells1, cells2))
        rfs = process_dirs(celldirs) do
            get_response_fields(T, get(kwargs, :nshuffles, 1000);load_only=load_only, kwargs...)
        end
        # compute clusters separately
        view_clusters = Dict{String, Vector{Vector{Int64}}}()
        for (k,v) in rfs
            if v !== nothing
                clusters = getfields(v;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
                view_clusters[k] = clusters
            else
                view_clusters[k] = Vector{Int64}[]
            end
        end
        # smoothing parameters to smooth the distributions
        α = 0.1
        niter = 25
        kk = filter(k->k[2]!==nothing, rfs)
        mm = get_mesh(T,rfs[first(keys(kk))].args[:nrefinements])
        # histogram of field sizes
        Z = zeros(nelements(mm), 2)
        bb = Any[]
        for (k,v) in view_clusters 
            if k in cells1
                jj = 1
            else
                jj = 2
            end
            if !isempty(v)
                for cluster in v
                    Z[cluster,jj] .+= 1.0
                end
            end
        end
        #smooth and normalize to get a probability distribution
        Z_smooth = permutedims(laplace_smoothing(permutedims(Z), mm, 0.1;niter=25))
        Zp = Z_smooth./sum(Z_smooth,dims=1)
        kl = kldivergence(Zp[:,1], Zp[:,2])


        # create a null distribution for this kl divergence via a permutation test
        kls = fill(0.0, 1000)
        cellidx = [fill(1, length(cells1));fill(2, length(cells2))]
        @showprogress for i in 1:1000
            fill!(Z, 0.0)
            for (k,v) in view_clusters 
                # randomly assign this cell
                shuffle!(cellidx)
                jj = first(cellidx)
                if !isempty(v)
                    for cluster in v
                        Z[cluster,jj] .+= 1.0
                    end
                end
            end
            Z_smooth = permutedims(laplace_smoothing(permutedims(Z), mm, 0.1;niter=25))
            Zp = Z_smooth./sum(Z_smooth,dims=1)
            kls[i] = kldivergence(Zp[:,1], Zp[:,2])
        end
        qdata = Dict("cells1"=>cells1, "cells2"=>cells2, "Z"=>Z, "view_clusters"=>view_clusters, "kl-divergence"=>kl, "kl-divergence_null" => kls, "args"=>Dict(kwargs))
        JLD2.save(fname,  qdata) 
        return qdata
      end
end

## plots

function plot_n_fields(::Type{T}, celldirs::Vector{String};figsize=(900,500), kwargs...) where T <: AbstractResponseFields
    with_theme(plot_theme) do
        fig = Figure(size=figsize)
        lg = GridLayout(fig[1,1])
        plot_n_fields!(lg, T, celldirs;kwargs...)
        fig
    end
end

function get_n_fields(::Type{T}, celldirs::Vector{String}; redo=false, load_only=true, kwargs...) where T <: AbstractResponseFields
    h = process_kwargs(T;kwargs...)
    h = CRC32c.crc32c(string(celldirs),h)
    cluster_threshold = get(kwargs, :cluster_threshold, 0.001)
    if cluster_threshold != 0.01
        h = CRC32c.crc32c(string(:cluster_threshold => cluster_threshold),h)
    end
    t_name = last(split(string(T), ','))
    hs = string(h, base=16)
    fname = joinpath(@__DIR__, "..","data","$(t_name)_stats_$(hs).jld2")
    @show fname
    if !redo && isfile(fname)
        qdata = JLD2.load(fname)
    else
        rfs = process_dirs(celldirs) do
            get_response_fields(T, get(kwargs, :nshuffles, 1000);load_only=load_only, kwargs...)
        end
        kk = filter(k->k[2]!==nothing, rfs)
        mm = get_mesh(T,rfs[first(keys(kk))].args[:nrefinements])
        nfields = Dict()
        field_size = Dict()
        # histogram of field sizes
        Z = zeros(nelements(mm))
        bb = Any[]
        peak_firing_rate = Dict()
        for (k,v) in rfs
            if v !== nothing
                peak_firing_rate[k] = maximum(filter(isfinite, v.λ))
                if v.clusters === nothing
                    clusters = getfields(v;cluster_threshold=get(kwargs, :cluster_threshold, 0.001))
                else
                    clusters = v.clusters
                end
                if length(clusters) > 0
                    nclusters = length(clusters)
                    nfields[k] = nclusters
                    field_size[k] = fill(0.0, nclusters)
                    for (jj,cluster) in enumerate(clusters)
                        push!(bb, find_boundary(mm, cluster))
                        field_size[k][jj] = ustrip(sum(measure.(mm[cluster])))
                        Z[cluster] .+= 1.0
                    end
                else
                    nfields[k] = 0
                end
            end
        end
        Z[Z.==0.0] .= NaN
        args = rfs[first(keys(kk))].args 
        qdata = Dict("Z"=>Z, "nfields"=>nfields, "field_size"=>field_size, "args"=>args, "field_boundaries"=>bb,"peak_firing_rate"=>peak_firing_rate)
        JLD2.save(fname, qdata)
    end
    qdata
end

function plot_n_fields!(lg, ::Type{T}, celldirs::Vector{String};labels=["A","B","C","D"], redo=false, kwargs...) where T <: AbstractResponseFields
    h = process_kwargs(T;kwargs...)
    h = CRC32c.crc32c(string(celldirs),h)
    cluster_threshold = get(kwargs, :cluster_threshold, 0.001)
    if cluster_threshold != 0.01
        h = CRC32c.crc32c(string(:cluster_threshold => cluster_threshold),h)
    end
    hs = string(h, base=16)
    fname = joinpath(@__DIR__, "..","data","field_stats_$(hs).jld2")
    @show fname
    if !redo && isfile(fname)
        Z,nfields,field_size, field_boundaries, peak_firing_rate, args = JLD2.load(fname, "Z", "nfields","field_size", "field_boundaries","peak_firing_rate", "args")
    else
        rfs = process_dirs(celldirs) do
            get_response_fields(T, 1000;load_only=true, kwargs...)
        end
        kk = filter(k->k[2]!==nothing, rfs)
        mm = get_mesh(T,rfs[first(keys(kk))].args[:nrefinements])
        nfields = Dict()
        field_size = Dict()
        # histogram of field sizes
        Z = zeros(nelements(mm))
        bb = Any[]
        peak_firing_rate = Dict()
        for (k,v) in rfs
            if v !== nothing
                peak_firing_rate[k] = maximum(filter(isfinite, v.λ))
                if v.clusters === nothing
                    clusters = merge_fields(v)
                else
                    clusters = v.clusters
                end
                if length(clusters) > 0
                    nfields[k] = length(clusters)
                    field_size[k] = fill(0.0, length(clusters))
                    for (jj,ii) in enumerate(clusters)
                        cluster = clusters[jj]
                        push!(bb, find_boundary(mm, cluster))
                        field_size[k][jj] = ustrip(sum(measure.(mm[cluster])))
                        Z[cluster] .+= 1.0
                    end
                else
                    nfields[k] = 0
                end
            end
        end
        Z[Z.==0.0] .= NaN
        args = rfs[first(keys(kk))].args 
        JLD2.save(fname, Dict("Z"=>Z, "nfields"=>nfields, "field_size"=>field_size, "args"=>args, "field_boundaries"=>bb,"peak_firing_rate"=>peak_firing_rate))
    end
    qdata = get_n_fields(T, celldirs; redo=redo, kwargs...)
    Z,nfields,field_size, field_boundaries, peak_firing_rate, args = [qdata[k] for k in  ["Z", "nfields","field_size", "field_boundaries","peak_firing_rate", "args"]]
    # normalize to density
    #Z ./= sum(filter(isfinite, Z))
    mm = get_mesh(T,args[:nrefinements])
    cc = countmap(values(nfields))
    non_place_cells = collect(keys(filter(k->k[2]==0, nfields)))
    place_cells = collect(keys(filter(k->k[2]>0, nfields)))

    kk = sort(collect(keys(cc)))
    field_sizes = Float64[]
    for (k,v) in field_size
        append!(field_sizes, v)
    end
    colormap = get(kwargs, :colormap, :rain)
    with_theme(plot_theme) do
        lg1 = GridLayout(lg[1,1])
        ax = Axis(lg1[1,1])
        Label(lg1[1,1,TopLeft()], labels[1], padding=(0, 0, 10, 0))
        bcolors = fill(parse(Colorant, :gray), length(kk))
        bcolors[findall(k->k==0, kk)] .= parse(Colorant, :black)
        barplot!(ax, kk, [cc[k] for k in kk],color=bcolors)
        ax.xlabel = "No of fields"
        ax.ylabel = "Count"
        # field size
        ax2 = Axis(lg1[2,1],xticks=WilkinsonTicks(3))
        Label(lg1[2,1, TopLeft()], labels[2], padding=(0,0,10,0))
        hist!(ax2, log.(field_sizes),color=:gray)
        ax2.xlabel = "log(Field size)"
        lg3 = GridLayout(lg[1,2])
        axf = Axis(lg3[1,1])
        Label(lg[1,2, TopLeft()], labels[3])
        yy_pp = [Float64(peak_firing_rate[k]) for k in place_cells]
        kde_pp = betakde(yy_pp;lower=0.0, upper=maximum(yy_pp))
        yy_np = [Float64(peak_firing_rate[k]) for k in non_place_cells]
        kde_np = betakde(yy_np;lower=0.0, upper=maximum(yy_np))
        xx_pp = range(minimum(yy_pp), stop=1.1*maximum(yy_pp), length=20)
        Δx = mean(diff(xx_pp))
        xx_np = range(minimum(yy_np), stop=1.1*maximum(yy_np),step=Δx) 

        @show KruskalWallisTest(yy_pp, yy_np)
        @show median(yy_pp), median(yy_np)
        hh_pp = normalize(fit(Histogram, yy_pp, xx_pp),mode=:pdf)
        hh_np = normalize(fit(Histogram, yy_np, xx_pp);mode=:pdf)
        
        #TODO: Instead of scatter, use bars, with the gray bars thicker than the black
        #      Alter draw order to avoid bars blocking
        hist_bins = [hh_pp.edges[1][1:end-1];hh_np.edges[1][1:end-1]]
        hist_weight = [hh_pp.weights;hh_np.weights]
        hist_color = [fill(:gray, length(hh_pp.weights));fill(:black, length(hh_np.weights))]
        hist_dodge = [fill(1, length(hh_pp.weights));fill(2, length(hh_np.weights))]
        barplot!(axf, hist_bins, hist_weight, dodge=hist_dodge, color=hist_color, direction=:x)

        axf.ylabel = "Peak firing rate [Hz]"
        axf.xticklabelsvisible = false
        axf.xticksvisible = true 
        axf.bottomspinevisible = true 
        axf.xlabel = "Density"
        lg2 = GridLayout(lg[1,3])
        floor_offset = get(kwargs, :floor_offset, -20)
        if embeddim(mm) == 2
            ax3 = Axis(lg2[1,1],aspect=1)
            hidedecorations!(ax3)
            hidespines!(ax3)
            viz!(ax3, mm;color=:lightgray)
            viz!(ax3, mm;color=Z, showsegments=false, colormap=colormap)
        else
            if get(kwargs, :do_unfold_maze, false)
                mmf = unfold_maze(mm)
                floor_offset = 0.0
            else
                mmf = mm
            end
            ax3 = LScene(lg2[1,1], show_axis=false)
            hide_ceiling = get(kwargs, :hide_ceiling, true)
            plotmesh!(ax3, mmf;color=Z, showsegments=true, indicate_north=false, segmentcolor=get(kwargs, :segmentcolor, :lightgray), segmentsize=get(kwargs, :segmentsize, 1.0), floor_offset=floor_offset, ceiling_offset=10, colormap=colormap, hide_ceiling=hide_ceiling)
        end
        # indicate where the pillars are
        plot_pillars!(ax3;floor_offset=floor_offset)
        Label(lg2[1,1,TopLeft()], labels[4])
        cb = Colorbar(lg2[1,2],colorrange=extrema(filter(isfinite, Z)), ticksvisible=true, ticklabelsvisible=true, label="Number of fields", colormap=colormap)
        cb.alignmode = Mixed(right = 0)

        #rowsize!(lg, 1, Relative(0.4))
        colsize!(lg, 1, Relative(0.25))
        colsize!(lg, 2, Relative(0.3))
        [ax,ax2, ax3]
    end
end

function plot_response_fields(rf::GazeResponseFields,args...;_plot_theme=plot_theme, kwargs...)
    with_theme(_plot_theme) do
        fig = Figure(size=(579,639))
        lg = GridLayout(fig[1,1])
        lscene = plot_response_fields!(lg, rf, args...;kwargs...)
        fig
    end
end

function plot_response_fields(rf::SpatialResponseFields,args...;_plot_theme=plot_theme, kwargs...)
    with_theme(_plot_theme) do
        fig = Figure(size=(600,500))
        lg = GridLayout(fig[1,1])
        lscene = plot_response_fields!(lg, rf, args...;kwargs...)
        fig
    end
end


function plot_response_fields(args...;_plot_theme=plot_theme, kwargs...)
    with_theme(_plot_theme) do
        fig = Figure(size=(600,500))
        lg = GridLayout(fig[1,1])
        lscene = plot_response_fields!(lg, args...;kwargs...)
        fig
    end
end

function plot_response_fields!(lg::GridLayout, rf::T, λ=rf.λ;filter_spurious=true, show_colorbar=true, show_points=true, label="Firing rate [Hz]",colorbar_below=false,  show_boundaries=false, segmentsize=2.0,showsegments=true, do_unfold_maze=false, do_unfold_pillars=false, show_maze_boundaries=false, kwargs...) where T <: GazeResponseFieldsAll
    mm = get_mesh(T, get(rf.args,:nrefinements, (p=3,g=2)))
    m_floor, m_ceiling, m_middle = get_floor_and_ceiling(mm)
    lscene = LScene(lg[1,1],show_axis=false)
    floor_offset = get(kwargs, :floor_offset,-10)
    ceiling_offset = get(kwargs, :ceiling_offset, 10)
    colormap = get(kwargs, :colormap, :binary)
    mazecolor = get(kwargs, :mazecolor, :lightgray)
    colorrange = get(kwargs, :colorrange, extrema(filter(isfinite, λ)))
    pointsize = get(kwargs, :pointsize, 10)
    if do_unfold_maze
        mmf = unfold_maze(mm;unfold_pillars=do_unfold_pillars)
        if !do_unfold_pillars
            floor_offset = 0.0
        end
        ceiling_offset = 0.0
    else
        mmf = mm
    end
    if mazecolor !== nothing
        plotmesh!(lscene, mmf;color=mazecolor, showsegments=false, ceiling_offset=ceiling_offset, floor_offset=floor_offset, colormap=colormap,colorrange=colorrange, show_boundaries=show_maze_boundaries, kwargs...)
    end
    plotmesh!(lscene, mmf;color=λ, showsegments=showsegments, ceiling_offset=ceiling_offset, floor_offset=floor_offset, colormap=colormap,colorrange=colorrange, show_boundaries=show_maze_boundaries, kwargs...)
    plot_pillars!(lscene;floor_offset=floor_offset)
    if isa(mmf, UnfoldedMazeAndPillars)
        # plot another copy of the pillar colors
        plot_pillars!(lscene;floor_offset=0.7*3.11)

    end
    clusters = rf.clusters

    ccolors = get_colors(colormap)
    ss = 0.5*Meshes.ustrip(mean(sqrt.(measure.(mm))))
    if show_points || show_boundaries
        for (cc,cluster) in zip(ccolors[1:length(clusters)],clusters)
            pidx = cluster
            if do_unfold_maze && show_points
                plotpoints!(lscene, pidx, mmf;color=cc, overdraw=true, floor_offset=floor_offset)
                continue
            end
            cpoints = centroid.(mm[pidx])
            floor_points = filter(Meshes.intersects(m_floor), cpoints)
            ceil_points = filter(Meshes.intersects(m_ceiling), cpoints)
            mid_points = setdiff(cpoints, union(floor_points, ceil_points))
            if !isempty(floor_points)
                if show_points
                    #_floor_points = Point3f.(Tuple.(Translate(0.0, 0.0, floor_offset)(floor_points)))
                    #viz!(lscene, ,color=cc, pointsize=pointsize)
                    mq = Meshes.Ngon.(Meshes.vertices.(mm[pidx]))
                    mqs = _scale.(mq, Ref(0.5));
                    viz!(lscene, mqs, color=cc, overdraw=true)
                    #scatter!(lscene, _points, color=cc, markersize=ss, markerspace=:data, overdraw=true, marker=:rect)
                else
                    midx = findall(Meshes.intersects(m_floor), cpoints)
                    bb = find_boundary(mm[pidx[midx]])
                    viz!(lscene, Translate(0.0, 0.0, floor_offset)(bb),color=cc, pointsize=pointsize, segmentsize=segmentsize)
                end
            end
            if !isempty(ceil_points) && !get(kwargs, :hide_ceiling, false)
                if show_points
                    viz!(lscene, Translate(0.0, 0.0, ceiling_offset)(ceil_points),color=cc, pointsize=pointsize)
                else
                    midx = findall(Meshes.intersects(m_ceil), cpoints)
                    bb = find_boundary(mm[pidx[midx]])
                    viz!(lscene, Translate(0.0, 0.0, ceiling_offset)(bb),color=cc, pointsize=pointsize, segmentsize=segmentsize)
                end
            end
            if !isempty(mid_points)
                if show_points
                    _mid_points = Point3f.(Tuple.(mid_points))
                    scatter!(lscene, _mid_points, color=cc, markersize=ss, markerspace=:data, marker=:rect)
                else
                    midx = findall(Meshes.intersects(m_middle), cpoints)
                    bb = find_boundary(mm[pidx[midx]])
                    viz!(lscene, bb, color=cc, segmentsize=segmentsize)
                end
            end
        end
    end
    if show_colorbar
        ticks = WilkinsonTicks(3)
        if colorbar_below
            Colorbar(lg[2,1], colorrange=colorrange, colormap=get(kwargs, :colormap, :binary), label=label, vertical=false, flipaxis=false, ticksvisible=true,ticks=ticks)
        else
            Colorbar(lg[1,2], colorrange=colorrange, colormap=get(kwargs, :colormap, :binary), label=label)
        end
    end
    lscene
end

function plot_response_fields!(lscene::LScene, rf::GazeResponseFields,idx::Union{Nothing,Integer}=nothing, λ=rf.λ ;ceiling_offset=10, floor_offset=-20)
    mm = get_mesh(GazeResponseFields, rf.args[:nrefinements])
    m_floor, m_ceiling, m_middle = get_floor_and_ceiling(mm)
    clusters = merge_fields(rf)

    ccolors = Makie.wong_colors()
    for (jj,(cc,cluster)) in enumerate(zip(ccolors,clusters))
        if idx === nothing || jj == idx
            pidx = rf.binidx[cluster]
            cpoints = centroid.(mm[pidx])
            floor_points = filter(Meshes.intersects(m_floor), cpoints)
            ceil_points = filter(Meshes.intersects(m_ceiling), cpoints)
            mid_points = setdiff(cpoints, union(floor_points, ceil_points))
            if !isempty(floor_points)
                viz!(lscene, Translate(0.0, 0.0, floor_offset)(floor_points),color=cc)
            end
            if !isempty(ceil_points)
                viz!(lscene, Translate(0.0, 0.0, ceiling_offset)(ceil_points),color=cc)
            end
            if !isempty(mid_points)
                viz!(lscene, mid_points,color=cc)
            end
        end
    end
end

function plot_response_fields!(lg::GridLayout, rf::T, λ::AbstractVector{<:Real}=rf.λ;filter_spurious=true, show_points=true, show_boundaries=false, colorbar_below=false, show_colorbar=true, label="Firing rate [Hz]", kwargs...) where T <: SpatialResponseFieldsAll
    mm = Shadow("xy")(floor_topology3(;nrefinements=get(rf.args,:nrefinements, (p=3,g=2)).p))
    ax = Axis(lg[1,1],aspect=1)
    hidedecorations!(ax)
    ax.bottomspinevisible = false
    ax.leftspinevisible = false
    colormap = get(kwargs, :colormap, :binary)
    mazecolor = get(kwargs, :mazecolor, :lightgray)
    colorrange = get(kwargs, :colorrange, extrema(filter(isfinite, λ)))
    viz!(ax, mm;color=mazecolor)
    viz!(ax, mm;color=λ,colormap=colormap, colorrange=colorrange, showsegments=get(kwargs, :showsegments, false),segmentcolor=get(kwargs, :segmentcolor, :black))
    plot_pillars!(ax)
    clusters = getfields(rf;cluster_threshold=0.001)
    ccolors = get_colors(colormap)
    if show_points
        for (cc,cluster) in zip(ccolors[1:length(clusters)],clusters)
            pidx = cluster
            cpoints = centroid.(mm[pidx])
            viz!(ax, cpoints, color=cc)
        end
    elseif show_boundaries
        bb = find_boundaries(rf)
        for (cc,_bb) in zip(ccolors, bb)
            viz!(ax, _bb, color=cc)
        end
    end
    if show_colorbar
        ticks = WilkinsonTicks(3)
        if colorbar_below
            Colorbar(lg[2,1], colorrange=colorrange, colormap=colormap, label=label, vertical=false, flipaxis=false, ticksvisible=true,ticks=ticks)
        else
            Colorbar(lg[1,2], colorrange=colorrange, colormap=colormap, label=label,ticks=ticks)
        end
    end
    ax
end

function plot_response_fields!(lscene::LScene, rf::SpatialResponseFields,idx::Union{Nothing,Integer}=nothing,;offset=0.0)
    mm = Translate(0.0, 0.0, offset)(floor_topology3(;nrefinements=rf.args[:nrefinements].p))
    clusters = merge_fields(rf)

    ccolors = Makie.wong_colors()
    for (jj,(cc,cluster)) in enumerate(zip(ccolors,clusters))
        if idx === nothing || (jj == idx)
            pidx = rf.binidx[cluster]
            cpoints = centroid.(mm[pidx])
            viz!(lscene, cpoints, color=cc)
        end
    end
end

function plot_response_fields!(lg, rf_place::SpatialResponseFields, rf_gaze::GazeResponseFields;kwargs...)
    lgs = GridLayout(lg[1,1])
    plot_response_fields!(lgs, rf_place;kwargs...)
    lgg = GridLayout(lg[1,2])
    plot_response_fields!(lgg, rf_gaze;kwargs...)
end

function plot_response_fields!(lg::GridLayout, rf_spatial::SpatialResponseFields, rf_gaze::GazeResponseFields;clusteridx::Union{Vector{CartesianIndex{2}},Nothing}=nothing, show_colorbar=false, show_activity=true, kwargs...)
    colormap = get(kwargs, :colormap, :rain)
    lscene = LScene(lg[1,1], show_axis=false)

    # plot an unfolded layout. The view fields are shown as fields while the center
    # of the place field is represented by a a stick
    nrefinements = rf_spatial.args[:nrefinements]
    mm = unfold_maze(get_maze_mesh(;nrefinements=nrefinements.g))
    m_floor = Hippocampus.floor_topology3(;nrefinements=nrefinements.p)
    if show_activity
        plotmesh!(lscene, mm, color=:lightgray, segmentcolor=:gray50, segmentsize=1.0, showsegments=true, hide_ceiling=true, colormap=colormap)
        plotmesh!(lscene, mm, color=rf_gaze.λ, hide_ceiling=true, colormap=colormap)
    else
        plotmesh!(lscene, mm, segmentcolor=:gray50, segmentsize=1.0, showsegments=true, hide_ceiling=true, colormap=colormap, use_base_colors=true)
    end
    plot_pillars!(lscene)
    ccolors = get_colors(colormap)
    if clusteridx === nothing
        clusteridx = [CartesianIndex(p,v) for p in 1:length(rf_spatial.clusters) for v in 1:length(rf_gaze.clusters)]
    end
    for (cc, cidx) in zip(ccolors, clusteridx)
        #view field
        vidx = rf_gaze.clusters[getindex(cidx[2])]
        plotpoints!(lscene, vidx, mm;color=cc,overdraw=true)
        pidx = rf_spatial.clusters[getindex(cidx[1])]

        #place field
        μ = mean(Point3f.(Tuple.(centroid.(m_floor[pidx]))))
        μ2 = μ + Vec3f(0.0, 0.0, 5.0)
        linesegments!(lscene, [μ=>μ2], color=cc)
        scatter!(lscene, μ2,color=cc, markersize=10)
    end
    if show_colorbar && show_activity
        Colorbar(lg[1,2], colorrange=extrema(filter(isfinite, rf_gaze.λ)), colormap=colormap)
    end
    lscene
end

function plot_response_field_density_comparison!(lg, ::Type{T}, cells1::Vector{String}, cells2::Vector{String};label::Union{Vector{String}, Nothing}=nothing, do_unfold_maze=true, kwargs...) where T <: AbstractResponseFields
    nrefinements = get(kwargs, :nrefinements, (p=3,g=2))
    zdata = compute_view_field_distribution(T, cells1, cells2;kwargs...)
    mm = get_mesh(T,nrefinements)
    if do_unfold_maze && T <: GazeResponseFieldsAll
        mm2 = unfold_maze(mm)
    else
        mm2 = mm
    end
    Zn = zdata["Z"]./sum(zdata["Z"],dims=1)
    cr = extrema(filter(isfinite, Zn))
    axtype,axargs = get_axis_type(T)
    @show axtype, axargs
    colormap = get(kwargs, :colormap, :viridis)
    for i in 1:2
        lscene = axtype(lg[1,i];axargs...) 
        if T <: SpatialResponseFieldsAll
            viz!(lscene, mm2;color=Zn[:,i], colorrange=cr, colormap=colormap)
        else
            plotmesh!(lscene, mm2;color=Zn[:,i],hide_ceiling=true, colorrange=cr, colormap=colormap, showsegments=true)
        end
        plot_pillars!(lscene)
        if label !== nothing
            Label(lg[1,i,Top()], label[i])
        end
    end

  
    Colorbar(lg[1,3], colorrange=cr, label="Fields density",ticksvisible=false, ticklabelsvisible=false,colormap=colormap)
    ax = Axis(lg[1,4])
    violin!(ax, fill(1.0, length(zdata["kl-divergence_null"])), zdata["kl-divergence_null"], color=:lightgray, show_median=true)
    scatter!(ax, [1.0], [zdata["kl-divergence"]])
    ax.xticksvisible = false
    ax.xticklabelsvisible = false
    ax.bottomspinevisible = false
    ax.yaxisposition = :right
    ax.leftspinevisible = false
    ax.rightspinevisible = true

    ax.ylabel = "KL-divergence"
    colsize!(lg, 4, 75)
    #  if T <: SpatialResponseFieldsAll
    #    colsize!(lg,1, Aspect(1,1))
    #    colsize!(lg, 2, Aspect(1,1))
    #end
end

function plot_response_field_density_comparison(::Type{T}, args...;kwargs...) where T <: AbstractResponseFields
    with_theme(plot_theme) do
        fig = Figure(size=(898, 348))
        lg = GridLayout(fig[1,1])
        plot_response_field_density_comparison!(lg, T, args...;kwargs...)
        link_cameras_lscene(fig)
        fig
    end
end

function plot_response_field_density_comparison(place_cells::Vector{String}, view_cells::Vector{String};group_labels::Union{Nothing, Vector{String}}=nothing, niter_place=50, niter_view=25, kwargs...)
    with_theme(plot_theme) do
        fig = Figure(size=(894, 590))
        lg1 = GridLayout(fig[1,1])
        plot_response_field_density_comparison!(lg1, SpatialResponseFields, setdiff(place_cells, view_cells),intersect(place_cells, view_cells);niter=niter_place, kwargs...)
        lg2 = GridLayout(fig[2,1])
        plot_response_field_density_comparison!(lg2, GazeResponseFields, setdiff(view_cells, place_cells),intersect(place_cells, view_cells);niter=niter_view, kwargs...)
        link_cameras_lscene(fig)

        Label(lg1[1,1, Top()], "Only place")
        Label(lg1[1,2, Top()], "Both")
        Label(lg2[1,1, Top()], "Only view")
        Label(lg2[1,2, Top()], "Both")
        #rowsize!(fig.layout, 1, Relative(0.25))
        fig
    end
end

function plot_response_field_density_comparison_conj(place_and_view_cells::Vector{String}, place_and_view_conjunctive::Vector{String};group_labels::Union{Nothing, Vector{String}}=nothing, niter_place=50, niter_view=25, kwargs...)
    place_and_view_non_conjuctive = setdiff(place_and_view_cells, place_and_view_conjunctive)
    with_theme(plot_theme) do
        fig = Figure(size=(894, 590))
        lg1 = GridLayout(fig[1,1])
        plot_response_field_density_comparison!(lg1, SpatialResponseFields, place_and_view_non_conjuctive, place_and_view_conjunctive;niter=niter_place, kwargs...)
        lg2 = GridLayout(fig[2,1])
        plot_response_field_density_comparison!(lg2, GazeResponseFields, place_and_view_non_conjuctive,place_and_view_conjunctive;niter=niter_view, kwargs...)
        link_cameras_lscene(fig)

        Label(lg1[1,1, Top()], "Place-view-non-conjunctive")
        Label(lg1[1,2, Top()], "Place-view-conjunctive")
        rowsize!(fig.layout, 1, Relative(0.35))
        fig
    end
end

function plotmap!(ax::Union{Axis, Axis3, LScene}, spm::Observable{T};show_pillars=true, show_boundaries=false, show_points=false, mazecolor::Union{Nothing, Colorant, Symbol}=nothing, kwargs...) where T <:AbstractResponseFields
    color = lift(spm) do _spm
        _spm.λ
    end
    if show_pillars
        plot_pillars!(ax)
    end
    mm = lift(spm) do _spm
        nrefinements = _spm.args[:nrefinements]
        get_mesh(T, nrefinements)
    end
    pl = if T <: SpatialResponseFieldsAll
        if !isnothing(mazecolor)
            viz!(ax, spm[].mm;color=mazecolor,kwargs...)
        end
        viz!(ax, mm;color=color,kwargs...)
    else
        if !isnothing(mazecolor)
            plotmesh!(ax, mm[];color=mazecolor,kwargs...)
        end
        plotmesh!(ax, mm[];color=color, kwargs...)
    end
    ccolors = get_colors(pl.colormap[])
    if show_boundaries || show_points
        dd = embeddim(mm[])
        # to get this work nicely with observables, convert to a series of linesegments
        ls = Observable(Tuple{Point{dd,Float32}, Point{dd,Float32}}[])
        cc = Observable(Colorant[])
        pq = Observable(Point{dd, Float32}[])
        pc = Observable(Colorant[])
        pa = Observable(Point{dd, Float32}[])
        on(spm) do rf
            bb = find_boundaries(mm[], rf.clusters)
            #Observables.clear(ls)
            #Observables.clear(cc)
            ls.val = Tuple{Point2f, Point2f}[]
            cc.val = Colorant[]
            pq.val = Point{dd,Float32}[]
            pc.val = Colorant[]
            for (j,_bb) in enumerate(bb)
                _color = ccolors[mod(j, length((ccolors)))]
                for (p1,p2) in Meshes.vertices.(_bb)
                    push!(cc[], to_color(_color))
                    push!(ls[], (Point{dd,Float32}(Tuple(p1)...), Point{dd,Float32}(Tuple(p2)...)))
                end
            end
            for (cc,cluster) in zip(ccolors, rf.clusters)
                append!(pq[], Point{dd,Float32}.(Tuple.(centroid.(mm[][cluster]))))
                append!(pc[], [to_color(cc) for _ in 1:length(cluster)])
            end
            pa[] = Point{dd,Float32}.(Tuple.(centroid.(mm[][rf.binidx])))
            notify(ls)
            notify(cc)
            notify(pq)
            notify(pc)
        end
        linesegments!(ax, ls, color=cc, visible=show_boundaries)
        scatter!(ax, pa, color=:gray25, visible=show_points)
        scatter!(ax, pq, color=pc, visible=show_points)
    end
    pl
end

function plot_response_field_with_sic(celldir::String,args...;kwargs...)
    with_theme(plot_theme()) do
        fig = Figure(size=(600,600))
        lg = GridLayout(fig[1,1])
        plot_response_field_with_sic!(lg, celldir,args...;kwargs...)
        fig
    end
end

function plot_response_field_with_sic!(lg, celldir::String, ::Type{T}) where T <: Hippocampus.AbstractResponseFields
    kwargs = (min_speed=1.0, trial_start=2, min_place_obs=5, min_place_duration=0.05, min_view_obs=5, min_view_duration=0.02, pv_threshold=0.001)
    mm = Hippocampus.get_mesh(T,(p=3,g=2))
    colormap = get(kwargs, :colormap, :rain)
    sic,rfs = cd(celldir) do
        sic = Hippocampus.compute_skaggs_sic(Hippocampus.get_sic_type(T), 10_000;load_only=true, smooth=true, smoothing_method=:laplace, α=0.1, niter=50,kwargs...)
        rfs = Hippocampus.get_response_fields(T, 10_000;smooth=true, smoothing_method=:laplace, α=0.1, niter=50,pv_threshold=0.001,kwargs...) 
        sic,rfs
    end
    if isempty(rfs.binidx) || sic === nothing
        @show jj
    end
    lg12 = GridLayout(lg[1,1])
    Z = rfs.λ
    if embeddim(mm) == 2
        ax = Axis(lg12[1,1],aspect=1)
        hidedecorations!(ax)
        ax.leftspinevisible = false
        ax.bottomspinevisible = false
        # show the outline of the maze
        viz!(ax, mm;color=:lightgray, colormap=colormap)
        viz!(ax,mm;color=Z)
    else
        ax = LScene(lg12[1,1],show_axis=false)
        #TODO: only hide the ceiling if this cell has no field on the ceiling
        Hippocampus.plotmesh!(ax, mm;color=Z,indicate_north=true,hide_ceiling=true, colormap=colormap)
    end

    clusters - rfs.clusters
    for cluster in clusters
        bb = Hippocampus.find_boundary(mm, cluster)
        viz!(ax, bb;color=:black)
    end
    Colorbar(lg12[2,1], colorrange=extrema(filter(isfinite, Z)), label="Firing rate [Hz]",vertical=false,tellwidth=false, colormap=colormap)
    #colsize!(lg1, 1, Relative(0.6))

    # show SIC distribution
    #lg2 = GridLayout(fig[1,2])
    ax2 = Axis(lg12[3,1])

    boxplot!(ax2, fill(1.0, length(sic.sic)), sic.sic,color=:gray,show_notch=true,orientation=:horizontal,show_outliers=false)
    vlines!(ax2, sic.sic0, linestyle=:dot, color=:black)
    ax2.yticklabelsvisible = false
    ax2.yticksvisible = false
    ax2.bottomspinevisible = true 
    ax2.leftspinevisible = false
    ax2.rightspinevisible = false 
    ax2.xlabel = "SIC"
    rowsize!(lg12, 1, Relative(0.8))
end

function plot_field_summary(::Type{T}, celldirs::Vector{String},example_idx::Vector{Int64};figsize=(900, 800), _plot_theme=theme_minimal, ncols=3, plot_kwargs...) where T<:Hippocampus.AbstractResponseFields
    kwargs = (min_speed=1.0, trial_start=2, min_place_obs=5, min_place_duration=0.05, min_view_obs=5, min_view_duration=0.02, pv_threshold=0.001)
    mm = Hippocampus.get_mesh(T,(p=3,g=2))
    #m_floor = Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=3))
    if T <: Hippocampus.GazeResponseFieldsAll
        niter = 25
    else
        niter = 50
    end
    with_theme(_plot_theme()) do
        # something weird is going on with GLMakie here; it seems like it will limit the size based on what can actually be displayed
        if T <: Hippocampus.GazeResponseFieldsAll
            hmax = 857
            width = (figsize[1]/figsize[2])*hmax
            fig = Figure(size=(width, hmax))
        else
            w = 900
            h = 1400
            fig = Figure(size=(w,h))
        end
        # Example of a cell with place activity
        lgm = GridLayout(fig[1,1])
        nrows = round(Int64, floor((length(example_idx)-1)/ncols)) + 1
        lscenes = Any[]
        l1range =  collect(range('A', step=2, length=nrows))
        l2range =  collect(range('B', step=2, length=nrows))
        for (ii,jj) in enumerate(example_idx)
            rr = round(Int64, floor((ii-1)/ncols)) + 1
            cc = ii - (rr-1)*ncols
            lg1 = GridLayout(lgm[rr,cc])
            l1 = l1range[rr]
            l2 = l2range[rr] 
            if cc == 1 # first column
                Label(lg1[1,1,TopLeft()],string(l1))
            end
            sic,rfs = cd(celldirs[jj]) do
                sic = Hippocampus.compute_skaggs_sic(Hippocampus.get_sic_type(T), 10_000;load_only=true, smooth=true, smoothing_method=:laplace, α=0.1, niter=25,kwargs...)
                rfs = Hippocampus.get_response_fields(T, 1_000;smooth=true, smoothing_method=:laplace, α=0.1, niter=niter,pv_threshold=0.001,kwargs...) 
                sic,rfs
            end
            if isempty(rfs.binidx) || sic === nothing
                @show jj
            end
            lg12 = GridLayout(lg1[1,1])
            show_points = T <: Hippocampus.GazeResponseFields
            show_boundaries = !show_points
            show_cluster_size_ylabel = (cc == 1)
            label_pillars_and_walls = (rr==1)
            lscene = plot_response_fields!(lg12, rfs;filter_spurious=true, colorbar_below=true, colormap=:jet, show_points=show_points, show_boundaries=show_boundaries, show_cluster_size_ylabel=show_cluster_size_ylabel, label_pillars_and_walls=label_pillars_and_walls, plot_kwargs...)
            push!(lscenes, lscene)
            # show SIC distribution
            #lg2 = GridLayout(fig[1,2])
            if get(plot_kwargs, :redo_clusters, false)
                if get(plot_kwargs, :colorbar_below, true)
                    ax2 = Axis(lg12[4,1])
                    labelrow = 4
                else
                    ax2 = Axis(lg12[3,1:2])
                    labelrow = 3
                end
            else
                if get(plot_kwargs, :colorbar_below, true)
                    ax2 = Axis(lg12[3,1])
                    labelrow=3
                else
                    ax2 = Axis(lg12[2,1:2])
                    labelrow=2
                end
            end
            if cc == 1
                Label(lg12[labelrow,1, TopLeft()],string(l2);tellheight=false)
            end
            boxplot!(ax2, fill(1.0, length(sic.sic)), sic.sic,color=:gray,show_notch=true,orientation=:horizontal,show_outliers=false)
            vlines!(ax2, sic.sic0, linestyle=:dot, color=:black)
            ax2.xticks = WilkinsonTicks(3)
            ax2.yticklabelsvisible = false
            ax2.yticksvisible = false
            ax2.bottomspinevisible = true 
            ax2.leftspinevisible = false
            ax2.rightspinevisible = false 
            ax2.xlabel = "SIC"
            #rowsize!(lg12, 1, Relative(0.5))
            if get(plot_kwargs, :colorbar_below, false)
                rowsize!(lg12, 3, 25)
                rowsize!(lg12, 4, 25)
            else
                rowsize!(lg12, 2, 25)
                rowsize!(lg12, 3, 25)
            end
        end
        # link cameras, mainly to keep the zoom factor the same
        if T <: Hippocampus.GazeResponseFieldsAll
            if !get(plot_kwargs, :do_unfold_pillars, false)
                Hippocampus.link_cameras_lscene(lscenes)
            end
        end
        # summary showing total number of fields and coverage
        lg3 = GridLayout(fig[2,1]) 
        lrange = string.(collect(range(last(l2range)+1, step=1, length=4)))
        Hippocampus.plot_n_fields!(lg3, T,celldirs;labels=lrange, pv_threshold=0.001, smooth=true, smoothing_method=:laplace, α=0.1,niter=niter,colormap=:jet,floor_offset=-20, plot_kwargs...)
        rowsize!(fig.layout, 1, Relative(nrows/(nrows+0.6)))
        fig
    end
end