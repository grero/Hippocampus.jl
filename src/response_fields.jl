using Meshes
abstract type AbstractResponseFields end


struct SpatialResponseFields <: AbstractResponseFields
    λ::Vector{Float64}
    binidx::Vector{Int64}
    gamma_params::Matrix{Float64} # gaamma parameter fit for the null distribution; two parameters per bin
    args::Dict{Symbol,Any}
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
    args::Dict{Symbol,Any}
end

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

function get_response_fields(::Type{T}, nshuffles::Integer;nrefinements=(p=3,g=2), trial_start=2, redo=fname->false, do_save=true, smooth=false, prog_offset=0, load_only=false, pv_threshold=0.05, use_fitted=false, kwargs...) where T <: AbstractResponseFields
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
        obj = load_jld2(T, fname)
        if isa(obj, JLD2.ReconstructedMutable)
            do_compute = true
        else
            do_compute = false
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
        obj = T(λ,binidx, gamma_params, args)
        if do_save
            save_jld2(obj, fname)
        end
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

function get_major_axis(rf::SpatialResponseFields)
    mm = Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=rf.args[:nrefinements].p))
    clusters = merge_fields(rf)
    nclusters = get_num_fields(rf)
    cidx = findall(dropdims(mean(nclusters,dims=2),dims=2) .< 0.001)
    v = Matrix{Float64}(undef, 2, length(cidx))
    for (i,c) in enumerate(cidx)
        points = Tuple.(centroid.(mm[rf.binidx[clusters[c]]]))
        XX = cat([[x,y] for (x,y) in points]...,dims=2)
        ss = svd(XX .- mean(XX, dims=2))
        # or just use the direction of maximum deviation?
        # major axis
        v[:,i] = ss.U[:,1]
    end
    v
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

function run_cluster_analysis()
end

function find_boundaries(rf::T) where T <: AbstractResponseFields
    mm = get_mesh(T, rf.args[:nrefinements])
     clusters = merge_fields(rf)
     nclusters = get_num_fields(rf)
     cidx = findall(dropdims(mean(nclusters,dims=2),dims=2) .< 0.001)
     boundaries = map(cidx) do _cidx
        find_boundary(mm, rf.binidx[clusters[_cidx]])
     end
     boundaries
end

function plot_n_fields(::Type{T}, celldirs::Vector{String};kwargs...) where T <: AbstractResponseFields
    with_theme(plot_theme) do
        fig = Figure(size=(900,500))
        lg = GridLayout(fig[1,1])
        plot_n_fields!(lg, T, celldirs;kwargs...)
        fig
    end
end

function plot_n_fields!(lg, ::Type{T}, celldirs::Vector{String};labels=["A","B","C","D"], redo=false, kwargs...) where T <: AbstractResponseFields
    h = process_kwargs(T;kwargs...)
    h = CRC32c.crc32c(string(celldirs),h)
    hs = string(h, base=16)
    fname = "field_stats_$(hs).jld2"
    if !redo && isfile(fname)
        Z,nfields,field_size, field_boundaries, peak_firing_rate, args = JLD2.load(fname, "Z", "nfields","field_size", "field_boundaries","peak_firing_rate", "args")
    else
        rfs = process_dirs(celldirs) do
            get_response_fields(T, 10_000;load_only=true, kwargs...)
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
                clusters = merge_fields(v)
                if length(clusters) > 0
                    nclusters = get_num_fields(v)
                    threshold = dropdims(sum(nclusters.>0,dims=2),dims=2)
                    cluster_idx = findall(threshold .<= 0.01)
                    nfields[k] = length(cluster_idx)
                    field_size[k] = fill(0.0, length(cluster_idx))
                    for (jj,ii) in enumerate(cluster_idx)
                        cluster = clusters[ii]
                        push!(bb, find_boundary(mm, v.binidx[cluster]))
                        field_size[k][jj] = ustrip(sum(measure.(mm[cluster])))
                        Z[v.binidx[cluster]] .+= 1.0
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
    mm = get_mesh(T,args[:nrefinements])
    cc = countmap(values(nfields))
    kk = sort(collect(keys(cc)))
    field_sizes = Float64[]
    for (k,v) in field_size
        append!(field_sizes, v)
    end
    with_theme(plot_theme) do
        lg1 = GridLayout(lg[1,1])
        ax = Axis(lg1[1,1])
        Label(lg1[1,1,TopLeft()], labels[1], padding=(0, 0, 10, 0))
        barplot!(ax, kk, [cc[k] for k in kk],color=:gray)
        ax.xlabel = "No of fields"
        ax.ylabel = "Count"
        ax2 = Axis(lg1[2,1])
        Label(lg1[2,1, TopLeft()], labels[2], padding=(0,0,10,0))
        hist!(ax2, field_sizes,color=:gray)
        ax2.xlabel = "Field size [unit^2]"
        lg3 = GridLayout(lg[1,2])
        axf = Axis(lg3[1,1])
        Label(lg[1,2, TopLeft()], labels[3])
        yy = Float64.(collect(values(peak_firing_rate)))
        x = range(minimum(yy), stop=1.1*maximum(yy), length=30)
        hist!(axf, yy, bins=x, normalization=:pdf, color=:gray, direction=:x)
        if estimate_fr_density
            yf = log_kde(yy,x)
            lines!(axf, yf, x, color=:black)
        end
        axf.ylabel = "Peak firing rate [Hz]"
        axf.xticklabelsvisible = false
        axf.xticksvisible = false
        axf.bottomspinevisible = false
        lg2 = GridLayout(lg[1,3])
        if embeddim(mm) == 2
            ax3 = Axis(lg2[1,1],aspect=1)
            hidedecorations!(ax3)
            ax3.topspinevisible = true
            ax3.rightspinevisible = true
            viz!(ax3, mm;color=:lightgray)
            viz!(ax3, mm;color=Z, showsegments=true, segmentcolor=:lightgray)
        else
            ax3 = LScene(lg2[1,1], show_axis=false)
            plotmesh!(ax3, mm;color=Z, showsegments=true, segmentcolor=:lightgray, floor_offset=-20, ceiling_offset=10)
        end
        Label(lg2[1,1,TopLeft()], labels[4])
        Colorbar(lg2[1,2],colorrange=extrema(filter(isfinite, Z)), ticksvisible=true, label="Count")
        #rowsize!(lg, 1, Relative(0.4))
        colsize!(lg, 1, Relative(0.25))
        colsize!(lg, 2, Relative(0.25))
        [ax,ax2, ax3]
    end
end

function plot_response_fields(rf::GazeResponseFields,args...;_plot_theme=plot_theme, kwargs...)
    with_theme(_plot_theme) do
        fig = Figure(size=(579,639))
        lg = GridLayout(fig[1,1])
        lscene = plot_response_fields!(lg, rf, args...;kwargs...)
        display(fig)
        fig, lscene
    end
end

function plot_response_fields(rf::SpatialResponseFields,args...;_plot_theme=plot_theme, kwargs...)
    with_theme(_plot_theme) do
        fig = Figure(size=(600,500))
        lg = GridLayout(fig[1,1])
        lscene = plot_response_fields!(lg, rf, args...;kwargs...)
        display(fig)
        fig, lscene
    end
end

function plot_response_fields!(lg::GridLayout, rf::GazeResponseFields, λ=rf.λ;filter_spurious=true, show_colorbar=true, show_points=true, label="Firing rate [Hz]",colorbar_below=false,  show_boundaries=false, kwargs...)
    mm = get_mesh(GazeResponseFields, rf.args[:nrefinements])
    m_floor, m_ceiling, m_middle = get_floor_and_ceiling(mm)
    lscene = LScene(lg[1,1],show_axis=false)
    floor_offset = get(kwargs, :floor_offset,-10)
    ceiling_offset = get(kwargs, :ceiling_offset, 10)
    colormap = get(kwargs, :colormap, :binary)
    mazecolor = get(kwargs, :mazecolor, :lightgray)
    colorrange = get(kwargs, :colorrange, extrema(filter(isfinite, λ)))
    pointsize = get(kwargs, :pointsize, 10)
    if mazecolor !== nothing
        plotmesh!(lscene, mm;color=mazecolor, showsegments=false, ceiling_offset=ceiling_offset, floor_offset=floor_offset, colormap=colormap,colorrange=colorrange, kwargs...)
    end
    plotmesh!(lscene, mm;color=λ, showsegments=true, ceiling_offset=ceiling_offset, floor_offset=floor_offset, colormap=colormap,colorrange=colorrange, kwargs...)
    clusters = merge_fields(rf)
    if filter_spurious
        nclusters = Hippocampus.get_num_fields(rf)
        cidx = findall(dropdims(mean(nclusters,dims=2),dims=2).<0.001)
    else
        cidx = 1:length(clusters)
    end

    if in([:rain , :navia])(colormap)
        ccolors = [:red, :yellow, :orangered2, :orange, :salmon, :coral3, :goldenrod1, :firebrick, :tan1, :sienna]
    else
        ccolors = Makie.wong_colors()
    end
    if show_points
        for (cc,cluster) in zip(ccolors[cidx],clusters[cidx])
            pidx = rf.binidx[cluster]
            cpoints = centroid.(mm[pidx])
            floor_points = filter(Meshes.intersects(m_floor), cpoints)
            ceil_points = filter(Meshes.intersects(m_ceiling), cpoints)
            mid_points = setdiff(cpoints, union(floor_points, ceil_points))
            if !isempty(floor_points)
                viz!(lscene, Translate(0.0, 0.0, floor_offset)(floor_points),color=cc, pointsize=pointsize)
            end
            if !isempty(ceil_points)
                viz!(lscene, Translate(0.0, 0.0, ceiling_offset)(ceil_points),color=cc, pointsize=pointsize)
            end
            if !isempty(mid_points)
                viz!(lscene, mid_points,color=cc, pointsize=pointsize)
            end
        end
    end
    if show_colorbar
        Colorbar(lg[1,2], colorrange=colorrange, colormap=get(kwargs, :colormap, :binary), label=label)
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

function plot_response_fields!(lg::GridLayout, rf::SpatialResponseFields, λ::AbstractVector{<:Real}=rf.λ;filter_spurious=true, show_points=true, show_boundaries=false, colorbar_below=false, show_colorbar=true, label="Firing rate [Hz]", kwargs...)
    mm = Shadow("xy")(floor_topology3(;nrefinements=rf.args[:nrefinements].p))
    ax = Axis(lg[1,1],aspect=1)
    hidedecorations!(ax)
    ax.bottomspinevisible = false
    ax.leftspinevisible = false
    colormap = get(kwargs, :colormap, :binary)
    mazecolor = get(kwargs, :mazecolor, :lightgray)
    colorrange = get(kwargs, :colorrange, extrema(filter(isfinite, λ)))
    viz!(ax, mm;color=mazecolor)
    viz!(ax, mm;color=λ,colormap=colormap, colorrange=colorrange, showsegments=get(kwargs, :showsegments, false),segmentcolor=get(kwargs, :segmentcolor, :black))
    clusters = merge_fields(rf)
    if filter_spurious
        nclusters = Hippocampus.get_num_fields(rf)
        cidx = findall(dropdims(mean(nclusters,dims=2),dims=2).<0.001)
    else
        cidx = 1:length(clusters)
    end
    if colormap == :rain
        ccolors = [:red, :orange, :yellow, :salmon, :goldenrod1, :firebrick]
    else
        ccolors = Makie.wong_colors()
    end
    if show_points
        for (cc,cluster) in zip(ccolors[1:length(cidx)],clusters[cidx])
            pidx = rf.binidx[cluster]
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

"""
    compare_spatial_maps(;kwargts...)

Compare spatial maps for combined_session cells
"""
function compare_spatial_maps(;_plot_theme=plot_theme, kwargs...)
    nrefinements = get(kwargs, :nrefinements, (p=3,g=2))
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p)); 
    sp, rp, jocc, qdata,udata = gather_objects(Spiketrain, RippleData, JointOccupancy, UnityRaytraceData,UnityData;kwargs...)
    jm = map(zip(sp, rp, jocc, qdata)) do (sp,rp,jocc,qdata)
        JointMap(sp, rp, jocc, qdata;kwargs...)
    end
    spm0 = map(zip(sp, rp, udata)) do (sp, rp, udata)
        spr = SpatialRepresentation(sp, rp, udata;kwargs...)
        spoc = SpatialOccupancyNew(udata, m_floor;kwargs...)
        SpatialMapNew(spr, spoc;kwargs...)
    end
    # joint map
    jms = reduce(merge, jm)
    spm0_merged = reduce(merge, spm0)
    spm = SpatialMapNew.(jm, Ref(m_floor))
    spm_smooth = SmoothedMap.(spm;method=:laplace, α=0.1, niter=50)
    spm0_smooth = SmoothedMap.(spm0;method=:laplace, α=0.1, niter=50)
    spms = SpatialMapNew(jms, m_floor)
    spms_smooth = SmoothedMap(spms;method=:laplace, α=0.1, niter=50)
    spm0_merged_smooth = SmoothedMap(spm0_merged;method=:laplace, α=0.1, niter=50)
    nt = numtrials.(rp)
    with_theme(_plot_theme) do
        fig = Figure(size=(230*length(spm), 770))
        axes = [Axis(fig[1,i], aspect=1) for i in 1:length(jm)]
        axes0 = [Axis(fig[2,i], aspect=1) for i in 1:length(jm)]
        axes_smoothed = [Axis(fig[3,i], aspect=1) for i in 1:length(jm)]
        axes0_smoothed = [Axis(fig[4,i], aspect=1) for i in 1:length(jm)]
        for (ii, (ax,ax0, axs, ax0s, spm,spms,spm0, spm0s)) in enumerate(zip(axes, axes0, axes_smoothed, axes0_smoothed, spm, spm_smooth, spm0, spm0_smooth))
            for _ax in (ax, ax0, axs, ax0s)
                hidespines!(_ax)
                hidedecorations!(_ax)
                hidedecorations!(_ax)
            end
            viz!(ax, m_floor;color=:lightgray)
            viz!(ax, m_floor;color=get_rate_map(spm))

            viz!(ax0, m_floor;color=:lightgray)
            viz!(ax0, m_floor;color=get_rate_map(spm0))

            viz!(ax0s, m_floor;color=:lightgray)
            viz!(ax0s, m_floor;color=get_rate_map(spm0s))

            ll =  Label(fig[1,ii,Top()], "ntrials = $(nt[ii])")
            ll.alignmode = Mixed(top=0)
            viz!(axs, m_floor;color=:lightgray)
            viz!(axs, m_floor;color=get_rate_map(spms))

        end
        ax = Axis(fig[1,length(jm)+1], aspect=1)
        ax0m = Axis(fig[2,length(jm)+1], aspect=1)
        axs = Axis(fig[3,length(jm)+1], aspect=1)
        ax0ms = Axis(fig[4,length(jm)+1], aspect=1)

        for _ax in (ax,axs, ax0m, ax0ms)
            hidespines!(_ax)
            hidedecorations!(_ax)
        end
        viz!(ax, m_floor;color=:lightgray)
        viz!(ax, m_floor;color=get_rate_map(spms))

        viz!(ax0m, m_floor;color=:lightgray)
        viz!(ax0m, m_floor;color=get_rate_map(spm0_merged))

        ll = Label(fig[1,length(jm)+1,Top()], "Combined")
        ll.alignmode = Mixed(top=0)
        viz!(axs, m_floor;color=:lightgray)
        viz!(axs, m_floor;color=get_rate_map(spms_smooth))

        viz!(ax0ms, m_floor;color=:lightgray)
        viz!(ax0ms, m_floor;color=get_rate_map(spm0_merged_smooth))

        Label(fig[1,1,Left()], "Raw (p+v)", rotation=π/2, tellheight=false)
        Label(fig[2,1,Left()], "Raw (p)", rotation=π/2, tellheight=false)
        Label(fig[3,1,Left()], "Smoothed (p+v)", rotation=π/2, tellheight=false)
        Label(fig[4,1,Left()], "Smoothed (p)", rotation=π/2, tellheight=false)
        fig
    end
end