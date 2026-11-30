module SfN2026
using Hippocampus
using JLD2
using StatsBase
using CairoMakie
using GLMakie
using Meshes
using Makie.Colors
using LinearAlgebra
using ProgressMeter

function get_sessions()
    allcelldirs = open("/Volumes/Hippocampus/Data/picasso-misc/AnalysisHM/Current Analysis/cell_list.txt") do fid
        readlines(fid)
    end
    sessiondirs = unique(Hippocampus.DPHT.get_level_path.("session", allcelldirs))
end

function plot_theme()
	Theme(Axis=(xlabelsize=24, ylabelsize=24,
                           xticklabelsize=24, yticklabelsize=24,
                           topspinevisible=false, rightspinevisible=false,
                           xgridvisible=false, ygridvisible=false,ylabelvisible=true,
                           xticklabelsvisible=true, xlabelvisible=true,
                           titlesize=24),
                     Colorbar=(labelsize=24, ticklabelsize=24),
                     Scatter=(markersize=10,),
                     Lines=(linewidth=3,),
                     fontsize=24)
end


"""
Plot the performance of the animal
"""
function plot_performance!(lg, ;use_boxplot=true, arrangement=:horizontal, markersize=50)
    
    perf,timeouts,perf_paths = Hippocampus.get_performance();
    
    @show mean(perf) std(perf) percentile(perf[:], [25, 50, 75])
    @show mean(timeouts) std(timeouts) percentile(timeouts[:], [10,50,95]) extrema(timeouts[:])
    imgs = [load(Hippocampus.poster_img[nn]) for nn in Hippocampus.poster_names]
    figsize = (300,200)
    if arrangement == :vertical
        figsize = (200,300)
    end

    ax = Axis(lg[1,1])
    ii = collect(CartesianIndices(size(perf)))
    if arrangement == :horizontal
        orientation = :vertical
    else
        orientation = :horizontal
    end

    if use_boxplot
        boxplot!(ax, getindex.(ii, 1)[:], perf[:];show_outliers=false, orientation=orientation)
    else
        violin!(ax, getindex.(ii,1)[:], perf[:], show_median=true, orientation=orientation)
    end
    if arrangement == :horizontal
        ax.xticksvisible = false
        ax.xticklabelsvisible = false
        ax.bottomspinevisible = false
        # TODO: Use the posters as axis tick labels
        scatter!(ax, [1:6;], fill(0.55, 6), marker=imgs, markersize=markersize)
        ylims!(ax, 0.5, 1.0)
        ax.yticks = [0.6, 0.7, 0.8, 0.9, 1.0]
        ax.ytrimspine = true
        ax.ylabel = "Performance"
    else
        ax.yticksvisible = false
        ax.yticklabelsvisible = false
        ax.leftspinevisible = false
        scatter!(ax, fill(0.55, 6), [1:6;], marker=imgs, markersize=markersize)
        xlims!(ax, 0.5, 1.0)
        ax.xticks = [0.6, 0.8, 1.0]
        ax.xtrimspine = true
        ax.xlabel = "Performance"
    end
end

function plot_performance(;arrangement=:horizontal, kwargs...)
    figsize = (300,200)
    if arrangement == :vertical
        figsize = (200,300)
    end

    with_theme(plot_theme()) do
        fig = Figure(size=figsize)
        lg = GridLayout(fig[1,1])
        plot_performance!(lg;arrangement=arrangement, kwargs...)
        fig
    end
end

function plot_performance_per_pair!(lg;markersize=50, kwargs...)
    perf,timeouts, perf_paths = Hippocampus.get_performance()
    pp = dropdims(mean(perf_paths,dims=3) ,dims=3)
    ax = Axis(lg[1,1])
    h = heatmap!(ax, 1:6, 1:6, pp)
    cb = Colorbar(lg[1,2],h, label="Performance")
    cb.alignmode = Mixed(right=0)
    imgs = [load(Hippocampus.poster_img[nn]) for nn in Hippocampus.poster_names]
    # create dummy axes for the labels
    axl = Axis(lg[1,0], halign=:right)
    axl.alignmode = Mixed(bottom=0)
    scatter!(axl, fill(0.0, 6), [1:6;], marker=imgs, markersize=markersize)
    axb = Axis(lg[2,1])
    axb.alignmode = Mixed(left=0)
    scatter!(axb, [1:6;], fill(0.0, 6), marker=imgs, markersize=markersize)
    colsize!(lg, 0, 2*markersize-20)
    rowsize!(lg, 2, 2*markersize-20)
    linkxaxes!(axb, ax)
    linkyaxes!(axl, ax)
    hidedecorations!(axb)
    hidespines!(axb)
    hidedecorations!(axl)
    hidespines!(axl)
    ax.xticklabelsvisible = false
    ax.yticklabelsvisible = false
    ax.xticks = [1:6;]
    ax.yticks = [1:6;]
    axl.xlabel = "To"
    axl.xaxisposition = :top
    axl.xlabelvisible = true
    axb.ylabel = "From"
    axb.yaxisposition = :right
    axb.ylabelvisible = true
    colgap!(lg, 0, 0)
    colgap!(lg, 1, 0)
    rowgap!(lg, 1, 1)
end

function plot_performance_per_pair(;kwargs...)
    with_theme(plot_theme()) do
        fig = Figure()
        h = plot_performance_per_pair!(GridLayout(fig[1,1]))
        fig
    end
end

function figure1()
    # TODO: Maybe add a view map here as well? Where does the monkey look?
    udata = cd("/Volumes/Hippocampus/Data/picasso-misc/20181102/session01") do
        Hippocampus.UnityData()
    end
    poster_pos =  Dict(k=>v[[1,3]] for (k,v) in udata.header["PosterLocations"]) 
    sessions = get_sessions()
    with_theme(plot_theme()) do
        fig = Figure(size=(1200,1600))
        lg_top = GridLayout(fig[1,1])
        axg = Axis(lg_top[1,1],aspect=DataAspect())
        Label(lg_top[1,1,TopLeft()], "A")
        hidedecorations!(axg)
        hidespines!(axg)
        img = load(joinpath(@__DIR__, "..","artefacts","monkey_in_chair.png"))
        image!(axg, rotr90(img))
        # load chamber rendering
        img_chamber = load(joinpath(@__DIR__, "..","figures","picasso_chamber_rendering.png"))
        axc = Axis(lg_top[1,2], aspect=DataAspect())
        Label(lg_top[1,2,TopLeft()],"B")
        hidedecorations!(axc)
        hidespines!(axc)
        image!(axc, rotr90(img_chamber))

        lg1 = GridLayout(fig[2,1])
        lg11 = GridLayout(lg1[1,1], alignmode=Outside())
        #rowsize!(lg11, 1, Aspect(1,1))
        Label(lg1[1,1,TopLeft()],"C")
        Hippocampus.plot_flat_maze_with_posters!(lg11;_poster_pos=poster_pos)
        lg12 = GridLayout(lg1[1,2])
        plot_performance_per_pair!(lg12;arrangement=:vertical, use_boxplot=false, markersize=40)
        Label(lg1[1,2,TopLeft()],"D")
        #colsize!(lg11, 2, Relative(0.35))
        lg13 = GridLayout(lg1[1,3])
        Label(lg1[1,3, TopLeft()], "E", padding=(20,20,0,0))
        trajectory_lengths = JLD2.load(joinpath(@__DIR__, "..", "data","optimal_path_length.jld2"), "lengths")
        Hippocampus.plot_trajectory_lengths!(lg13, trajectory_lengths, markersize=40)
        # show trajectories for a sample session
        colgap!(lg1, 0)
        colsize!(lg1, 1, Relative(0.20))
        #colsize!(lg1, 2, Relative(0.74/2))
        #colsize!(lg1, 3, Relative(0.74/2))
        lg2 = GridLayout(fig[3,1])
        Label(fig[3,1,TopLeft()], "F")
        Hippocampus.plot_trajectories!(lg2, udata) 
        #colsize!(fig.layout,1, Relative(0.35))
        rowsize!(fig.layout, 2, Relative(0.23))
        rowsize!(fig.layout, 3, Relative(0.6))
        fig
    end
end

function figure2(;colormap=:viridis, kwargs...)
    place_selective_cells = readlines(open(joinpath(@__DIR__, "..","data","place_selective_cells.txt")))
    place_cells = readlines(open(joinpath(@__DIR__, "..","data","place_cells.txt")))
    non_place_cell_idx = findall(in(setdiff(place_selective_cells, place_cells)), place_selective_cells)
    pidx = [4,65]
    append!(pidx, [17])
    #append!(pidx, [17,46, 97])
    #append!(pidx, [25, 77, 103])
    place_idx = findall(in(place_cells), place_selective_cells)[pidx]
    figure2(place_selective_cells, [non_place_cell_idx[2:2];place_idx];colormap=colormap, figsize=(800,1500), kwargs...)
end

function figure2(spatial_cells::Vector{String},example_idx::Vector{Int64};kwargs...)
    CairoMakie.activate!()
    Hippocampus.plot_field_summary(Hippocampus.SpatialResponseFields, spatial_cells, example_idx;_plot_theme=plot_theme, redo_clusters=true, colormap=:jet, colorbar_below=false, kwargs...)
end


function figure3(view_cells::Vector{String}, example_idx::Vector{<:Integer};kwargs...)
    # plot this using GLMakie
    GLMakie.activate!()
    with_theme(plot_theme()) do
        Hippocampus.plot_field_summary(Hippocampus.GazeResponseFields, view_cells, example_idx;hide_ceiling=true, colorbar_below=true, indicate_north=false,show_points=true, show_boundaries=false, show_maze_boundaries=true, do_unfold_pillars=true, pointsize=2.5, floor_offset=0.0, do_unfold_maze=true, redo_clusters=true, _plot_theme=plot_theme, kwargs...)
    end
end

function figure3(;kwargs...)
    view_cells = open("/Users/roger/Documents/programming/julia/Hippocampus/data/view_cells.txt") do fid
            readlines(fid)
    end
    view_selective_cells = readlines(open("$(homedir())/Documents/programming/julia/Hippocampus/data/view_selective_cells.txt"))

    non_view_cells = setdiff(view_selective_cells, view_cells)
    pidx = findall(in(non_view_cells), view_selective_cells)
    @show pidx
    vidx = findall(in(view_cells), view_selective_cells)[1:3]
    @show vidx
    pidx = pidx[2:2]
    append!(pidx, vidx)
    figure3(view_selective_cells, pidx;figsize=(800, 1500), segmentsize=3.0, showsegments=false, ncols=2, kwargs...)
end

function plot_remote_view_conjunctions!(lg::GridLayout;kwargs...)
    place_cells = readlines(open("$(homedir())/Documents/programming/julia/Hippocampus/data/place_cells.txt"))
    view_cells = open("/Users/roger/Documents/programming/julia/Hippocampus/data/view_cells.txt") do fid
       readlines(fid)
       end
    place_and_view_conjunctive_cells = Hippocampus.get_conjunctive_cells(place_cells, view_cells;redo=false,pv_threshold=0.001, min_non_covered_ratio=2.0)
    cellidx = [2, 53,62]
    clusteridx = [[CartesianIndex{2}(1,1)], [CartesianIndex{2}(3,1)], [CartesianIndex{2}(3,2)]]

    pvc1 = cd(place_and_view_conjunctive_cells[cellidx[1]]) do
        pvc = Hippocampus.PlaceViewConjunction(;nshuffles=1000,nrefinements=(p=3,g=2),redo=fname->false, smooth=true, smoothing_method=:laplace, α=0.1, niter_place=50, niter_view=25, min_view_obs=5, min_view_duration=0.02, min_place_obs=5, min_place_duration=0.05, min_speed=1.0, pv_threshold=0.001)
    end
    pvc2 = cd(place_and_view_conjunctive_cells[cellidx[2]]) do
        pvc = Hippocampus.PlaceViewConjunction(;nshuffles=1000,nrefinements=(p=3,g=2),redo=fname->false, smooth=true, smoothing_method=:laplace, α=0.1, niter_place=50, niter_view=25, min_view_obs=5, min_view_duration=0.02, min_place_obs=5, min_place_duration=0.05, min_speed=1.0, pv_threshold=0.001)
    end
    vpc3 = cd(place_and_view_conjunctive_cells[cellidx[3]]) do
        vpc = Hippocampus.ViewPlaceConjunction(Hippocampus.GazeResponseFields, Hippocampus.SpatialResponseFields;nshuffles=1000,nrefinements=(p=3,g=2),redo=fname->false, smooth=true, smoothing_method=:laplace, α=0.1, niter_place=50, niter_view=25, min_view_obs=5, min_view_duration=0.02, min_place_obs=5, min_place_duration=0.05, min_speed=1.0, pv_threshold=0.001)
    end
    lscenes = Any[] 
    for (ii,(cidx,clidx, pvc)) in enumerate(zip(cellidx, clusteridx, (pvc1, pvc2, vpc3)))
        lgi = GridLayout(lg[ii,1])
        _lscene = Hippocampus.plot_response_fields!(lgi, pvc, clidx;show_colorbar=true, connect_fields=true, kwargs...)
        push!(lscenes, _lscene)
    end
    #Hippocampus.link_cameras_lscene(lscenes)
end

function plot_conjunctions_new(celldir::String,args...;kwargs...)
    #kwargs = (nrefinements=(p=3,g=2),min_speed=1.0, min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02, trial_start=2, fixations_only=true)
    plot_conjunctions_new(Hippocampus.SpatialResponseFields, Hippocampus.GazeResponseFields, celldir, args...;_plot_theme=plot_theme, kwargs...)
end

function plot_conjunctions_new(::Type{T1}, ::Type{T2}, celldir::String,spatial_field_idx::Union{Integer,Nothing}, view_field_idx::Union{Integer,Nothing};kwargs...) where T1 <: Hippocampus.SpatialResponseFieldsAll where T2 <: Hippocampus.GazeResponseFieldsAll
    jm,vpc, pvc = cd(celldir) do
        jm = Hippocampus.JointMap(;nrefinements=(p=3,g=2),min_speed=1.0, min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02, trial_start=2)
        vpc = Hippocampus.ViewPlaceConjunction(T2,T1;nshuffles=1000, nrefinements=(p=3,g=2), smooth=true, smoothing_method=:laplace, α=0.1, niter_place=50, niter_view=25, min_view_obs=5, min_place_obs=5, min_view_duration=0.02, min_place_duration=0.05, min_speed=1.0, pv_threshold=0.001)
        pvc = Hippocampus.PlaceViewConjunction(T1,T2;nshuffles=1000, nrefinements=(p=3, g=2), smooth=true, smoothing_method=:laplace, α=0.1, niter_place=50,  niter_view=25, min_view_obs=5, min_place_obs=5, min_view_duration=0.02,  min_place_duration=0.05, min_speed=1.0, pv_threshold=0.001)
        jm, vpc, pvc
     end
     plot_conjunctions_new(jm, vpc, pvc, spatial_field_idx, view_field_idx;kwargs...)
end

function plot_conjunctions_new(jm::Hippocampus.JointMap, vpc::Hippocampus.ViewPlaceConjunction, pvc::Hippocampus.PlaceViewConjunction,spatial_field_idx::Union{Integer,Nothing}, view_field_idx::Union{Integer,Nothing};_plot_theme=plot_theme, distr_plot=:boxplot, figsize=(1214, 774), do_unfold_maze=false, do_unfold_pillars=false, show_maze_boundaries=true, floor_offset=0, show_blue_distr=false, hide_pillars=false, hide_floor=false, kwargs...)
    mm = Hippocampus.get_maze_mesh(;nrefinements=2)
    m_floor = Hippocampus.repair_mesh(Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=3)))
    if (spatial_field_idx === nothing) && (view_field_idx === nothing)
        hh = Hippocampus.issignificant(vpc;pv_threshold=0.001)
        ii = findfirst(hh)
        spatial_field_idx = getindex(ii,1)
        view_field_idx = getindex(ii,2)
    end

    pidx = vpc.spatial_fields.clusters[spatial_field_idx]
    vidx = vpc.view_fields.clusters[view_field_idx]
    vm = Hippocampus.get_view_rate_map(jm, pidx, size(vpc.λ_infield,1))
    λ_infield_view = vec(Hippocampus.laplace_smoothing(vm, mm, 0.1;niter=50))
    λ_infield_view[vm.occupancy.==0] .= NaN
    λ_infield_place = vec(Hippocampus.laplace_smoothing(Hippocampus.get_spatial_rate_map(jm, vidx, size(pvc.λ_infield,1)),m_floor,0.1;niter=50))
    X_place_nc, μ_place, μ_place_view = Hippocampus.sample_map(pvc, view_field_idx, spatial_field_idx)
    X_view_nc, μ_view, μ_view_place = Hippocampus.sample_map(vpc, view_field_idx,spatial_field_idx)
    colormap = get(kwargs, :colormap, :rain)
    ccolors = Hippocampus.get_colors(colormap)
    showsegments = get(kwargs, :showsegments, true)
    mazecolor = get(kwargs, :mazecolor, :lightgray)
    segmentcolor = get(kwargs, :segmentcolor, :gray55)
    with_theme(_plot_theme()) do
        #fig = Figure(size=(1000,550))
        fig = Figure(size=figsize)
        # show both place and view maps
        lg1 = GridLayout(fig[1,1:2])
        Label(lg1[1,1,TopLeft()], "A")
        lg1_1 = GridLayout(lg1[1,1])
        # view field
        Hippocampus.plot_response_fields!(lg1_1, pvc.view_fields;colormap=colormap, hide_ceiling=true, indicate_north=false, floor_offset=floor_offset, showsegments=showsegments, segmentcolor=segmentcolor, show_colorbar=true, do_unfold_maze=do_unfold_maze, do_unfold_pillars=do_unfold_pillars, show_maze_boundaries=show_maze_boundaries, show_points=true, show_boundaries=true, label_pillars_and_walls=true)
        λmin, λmax =  extrema(filter(isfinite, pvc.view_fields.λ))
        #Label(lg1[1,1,Top()], "peak: $(round(λmax, digits=1)) Hz")
        # place field
        lg1_2 = GridLayout(lg1[1,2])
        #Label(lg1[2,1,TopLeft()],"B")
        Hippocampus.plot_response_fields!(lg1_2, pvc.spatial_fields;colormap=colormap, show_colorbar=true, show_points=true, show_boundaries=true)
        λmin,λmax =  extrema(filter(isfinite, pvc.spatial_fields.λ))
        #Label(lg1[1,2,Top()], "peak: $(round(λmax, digits=1)) Hz", rotation=0)
        #rowsize!(lg1, 2, Aspect(1,1))
        #rowsize!(lg1, 2, Relative(0.4))
        colsize!(lg1, 2, Relative(0.4))

        # view conditioned on place
        lg2 = GridLayout(fig[2,1])
        Label(lg2[1,1,TopLeft()], "B")
        Label(lg2[1,1:2, Top()], "View | place")
        if do_unfold_maze && do_unfold_pillars
            axes1 = [Axis(lg2[2,i], aspect=1) for i in 1:2]
            hidedecorations!.(axes1)
            hidespines!.(axes1)
            offset = 2
        else
            axes1 = LScene(lg2[2,1], show_axis=false)
            offset = 1
        end

        Hippocampus.plot_pillars!(axes1;floor_offset=floor_offset)
        #if do_unfold_pillars
       #     Hippocampus.plot_pillars!(lscene1;floor_offset=0.7*3.11)
       # end

        α_view = fill(0.0, length(λ_infield_view))
        α_view[isfinite.(λ_infield_view)] .= 1.0
        if do_unfold_maze
            mmf = Hippocampus.unfold_maze(mm;unfold_pillars=do_unfold_pillars)
        else
            mmf = mm
        end
        Hippocampus.plotmesh!(axes1, mmf;color=:lightgray,indicate_north=false, hide_ceiling=true, showsegments=false,floor_offset=floor_offset,segmentcolor=segmentcolor, show_boundaries=false)
        Hippocampus.plotmesh!(axes1, mmf;color=λ_infield_view,alpha=α_view, colormap=colormap, indicate_north=false, hide_ceiling=true, showsegments=showsegments,floor_offset=floor_offset,segmentcolor=segmentcolor, show_boundaries=show_maze_boundaries)

        # get the boundaries of the field
        if isa(mmf, Hippocampus.UnfoldedMazeAndPillars)
            bb,bparts = Hippocampus.find_boundary(mmf, pvc.view_fields.clusters[view_field_idx])
            for (_bb,bp) in zip(bb, bparts)
                if occursin("pillar",string(bp))
                    ax = axes1[1]
                else
                    ax = axes1[2]
                end
                viz!(ax, _bb, color=:black, segmentsize=2.0)
            end 
        else
            bb = Hippocampus.find_boundary(mmf, pvc.view_fields.clusters[view_field_idx])
            viz!(axes1, bb, color=:black, segmentsize=2.0)
        end
        λmin,λmax =  extrema(filter(isfinite, λ_infield_view))
        cb = Colorbar(lg2[2,offset+1], colorrange=(λmin, λmax), colormap=colormap, label = "Firing rate [Hz]",
                            ticklabelsvisible=true, ticksvisible=true)
        cb.alignmode = Mixed(right=0)
        #Label(fig[2,1,Top()], "peak: $(round(λmax, digits=1)) Hz")
        lg5 = GridLayout(lg2[1,1:2])
        rowsize!(lg2, 2, Relative(0.6))
        ax1 = Axis(lg5[1,1], aspect=1)
        hidedecorations!(ax1)
        hidespines!(ax1)
        Hippocampus.plot_pillars!(ax1)
        Z_floor = fill(parse(Colorant, :lightgray), nelements(m_floor))
        alpha = fill(0.0, nelements(m_floor))
        Z_floor[pidx] .= parse(Colorant, ccolors[spatial_field_idx])
        alpha[pidx] .= 1.0
        non_covered_idx = filter(k->k>0, vpc.non_covered_idx[spatial_field_idx, view_field_idx])
        Z_floor[non_covered_idx] .= parse(Colorant, :gray25)
        alpha[non_covered_idx] .= 1.0
        alpha = fill(1.0, size(Z_floor)...)
        viz!(ax1, m_floor; color=Z_floor,alpha=alpha)
        # show outlien
        bb = Hippocampus.find_boundary(m_floor, vpc.spatial_fields.clusters[spatial_field_idx])
        viz!(ax1, bb, color=:black, segmentsize=2)
        #highlight place field again

        # distribution of conditional and joint firing rate
        #rowsize!(lg2,2,Relative(0.4))
        lg_stats = GridLayout(fig[3,1:2])
        ax2 = Axis(lg_stats[1,1])

        Label(lg_stats[1,1,TopLeft()], "C", padding=(0.0, 0.0, 10.0, 0.0))
        yy = [X_view_nc;vpc.λ_sub[spatial_field_idx,view_field_idx,:]]
        ss_vpc = vpc.λ_covered[spatial_field_idx, view_field_idx] > percentile(vpc.λ_sub[spatial_field_idx, view_field_idx,:], 97.5)
        ss_vp = μ_view_place > percentile(X_view_nc, 97.5)
        if show_blue_distr
            xx = [fill(1.0, length(X_view_nc));fill(2.0, length(vpc.λ_sub[spatial_field_idx,view_field_idx,:]))]
            yy = [X_view_nc;vpc.λ_sub[spatial_field_idx,view_field_idx,:]]
            cc = [fill(1, length(X_view_nc));fill(2, length(vpc.λ_sub[spatial_field_idx,view_field_idx,:]))]
        else
            xx = fill(2.0, length(vpc.λ_sub[spatial_field_idx,view_field_idx,:]))
            yy = vpc.λ_sub[spatial_field_idx,view_field_idx,:]
            cc = fill(2, length(vpc.λ_sub[spatial_field_idx,view_field_idx,:]))
        end


        if distr_plot == :boxplot
            boxplot!(ax2, xx,yy, show_outliers=false,orientation=:horizontal, color=cc, colormap=[:royalblue, :gray25],show_notch=true)
        else
            violin!(ax2, xx,yy, orientation=:horizontal, show_median=true, color=[:royalblue, :gray25][cc])
        end
        if ss_vpc
            marker_vpc = :star6
        else
            marker_vpc = :circle
        end
        if ss_vp
            marker_vp = :diamond
        else
            marker_vp = :circle
        end
        if show_blue_distr
            scatter!(ax2, [μ_view_place],[1.0], color=ccolors[view_field_idx], marker=marker_vp, label="Inside VF")
            scatter!(ax2, [μ_view],[1.0], color=:seagreen, label="Original VF")
        end
        scatter!(ax2, [vpc.λ_covered[spatial_field_idx,view_field_idx]], [2.0], color=:blue, marker=marker_vpc, label="VF & PF")
        if ss_vpc
        end
        #rowsize!(lg2_1, 3, 50)
        #rowsize!(lg2_1,1, Relative(0.6))
        ax2.yticklabelsvisible = false
        ax2.yticksvisible = false
        ax2.xlabel = "Firing rate [Hz]"

        # place conditioned on view
        lg3 = GridLayout(fig[2,2])
        Label(lg3[1,1,TopLeft()], "D")
        Label(lg3[1,1:2,Top()], "Place | view", halign=:center, tellwidth=false)
        if do_unfold_maze && do_unfold_pillars
            if hide_pillars
                axes2 = [(Axis(lg3[1,1:2], aspect=1))]
            else
                axes2 = [Axis(lg3[1,i], aspect=1) for i in 1:2]
            end
            hidedecorations!.(axes2)
            hidespines!.(axes2)
            offset = 5 
        else
            axes2 = LScene(lg3[1,1], show_axis=false)
        end
        Hippocampus.plot_pillars!(axes2;floor_offset=floor_offset)
        #if do_unfold_pillars
        #    Hippocampus.plot_pillars!(lscene2;floor_offset=0.7*3.11)
        #end
        Z_maze = fill(parse(Colorant, :lightgray), nelements(mm))
        alpha = fill(0.0, nelements(mm))
        Z_maze[vidx] .= parse(Colorant, ccolors[view_field_idx])
        alpha[vidx] .= 1.0
        Z_maze[pvc.non_covered_idx[spatial_field_idx, view_field_idx]] .= parse(Colorant, :gray25)
        alpha[pvc.non_covered_idx[spatial_field_idx, view_field_idx]] .= 1.0
        if showsegments == false
            Hippocampus.plotmesh!(axes2, mmf, color=mazecolor,indicate_north=false,hide_ceiling=true, showsegments=false,floor_offset=floor_offset-1, hide_pillars=hide_pillars)
        end
        Hippocampus.plotmesh!(axes2, mmf, color=Z_maze, alpha=alpha, indicate_north=false,hide_ceiling=true, showsegments=showsegments, segmentcolor=segmentcolor, floor_offset=floor_offset, show_boundaries=show_maze_boundaries, hide_pillars=hide_pillars)
        if isa(mmf, Hippocampus.UnfoldedMazeAndPillars)
            bb,bp = Hippocampus.find_boundary(mmf, vpc.view_fields.clusters[view_field_idx])
            for (_bb, _bp) in zip(bb, bp)
                if occursin("pillar", string(_bp))
                    if hide_pillars
                        continue
                    end
                    ax = axes2[1]
                else
                    if hide_pillars
                        ax = axes2[1]
                    else
                        ax = axes2[2]
                    end
                end
                viz!(ax, _bb, color=:black, segmentsize=2)
            end
        end

        lg4 = GridLayout(lg3[2,1:2])
        rowsize!(lg3, 2, Relative(0.6))
        ax3 = Axis(lg4[1,1], aspect=1)
        viz!(ax3, m_floor;color=:lightgray)
        hidedecorations!(ax3)
        hidespines!(ax3)
        mcolor = vec(λ_infield_place)
        malpha = zeros(length(mcolor))
        malpha[isfinite.(mcolor)] .= 1.0
        mcolor[isnan.(mcolor)] .= 0.0
        viz!(ax3, m_floor, color=mcolor,alpha=malpha,colormap=colormap)
        bb = Hippocampus.find_boundary(m_floor, vpc.spatial_fields.clusters[spatial_field_idx])
        viz!(ax3, bb, segmentsize=3.0, color=:black)
        λmin,λmax =  extrema(filter(isfinite, mcolor))
        cb2 = Colorbar(lg4[1,2], colorrange=(λmin, λmax), colormap=colormap, label="Firing rate [Hz]",
                            ticksvisible = true, ticklabelsvisible=true)
        cb2.alignmode = Mixed(right=0)
        #Label(fig[3,2,Left()], "peak: $(round(λmax, digits=1)) Hz", rotation=π/2)
        Hippocampus.plot_pillars!(ax3;floor_offset=floor_offset)
        if do_unfold_pillars
            Hippocampus.plot_pillars!(ax3;floor_offset=0.7*3.11)
        end

        ax4 = Axis(lg_stats[1,2])
        Label(lg_stats[1,2, TopLeft()], "E", padding=(0.0, 0, 10.0, 0.0))
        if show_blue_distr
            xx = [fill(1.0, length(X_place_nc));fill(2.0, length(pvc.λ_sub[spatial_field_idx,view_field_idx,:]))]
            yy = [X_place_nc;pvc.λ_sub[spatial_field_idx,view_field_idx,:]]
            cc = [fill(1, length(X_place_nc));fill(2, length(pvc.λ_sub[spatial_field_idx,view_field_idx,:]))]
        else
            xx = fill(2.0, length(pvc.λ_sub[spatial_field_idx,view_field_idx,:]))
            yy = pvc.λ_sub[spatial_field_idx,view_field_idx,:]
            cc = fill(2, length(pvc.λ_sub[spatial_field_idx,view_field_idx,:]))
        end
        ss_pvc =  pvc.λ_covered[spatial_field_idx, view_field_idx] > percentile(pvc.λ_sub[spatial_field_idx, view_field_idx,:], 97.5)
        ss_pv =  μ_place_view > percentile(X_place_nc, 97.5)
        if ss_pvc
            marker_pvc = :star6
        else
            marker_pvc = :circle
        end
        if ss_pv
            marker_pv = :diamond
        else
            marker_pv = :circle
        end
        if distr_plot == :boxplot
            boxplot!(ax4, xx,yy, show_outliers=false,orientation=:horizontal, color=cc, colormap=[:royalblue, :gray25],show_notch=true)
        else
            violin!(ax4, xx,yy, orientation=:horizontal, show_median=true, color=[:royalblue, :gray25][cc])
        end
        if show_blue_distr
            scatter!(ax4, [μ_place_view], [1.0], color=ccolors[spatial_field_idx], marker=marker_pv, label="Inside VF")
            scatter!(ax4, [μ_place],[1.0], color=:seagreen, label="Original VF")
        end
        scatter!(ax4, [pvc.λ_covered[spatial_field_idx,view_field_idx]], [2.0], color=:blue, marker=marker_pvc,label="VF & PF")
        #rowsize!(lg3, 3, 50)
        #rowsize!(lg3,1, Relative(0.6))
        #colsize!(fig.layout, 1, Relative(0.4))
        #rowsize!(fig.layout, 2, 80)
        rowsize!(fig.layout, 3, 30)
        ax4.yticklabelsvisible = false
        ax4.yticksvisible = false
        ax4.xlabel = "Firing rate [Hz]"
        #cb =Colorbar(fig[2,1], colormap=:rain, colorrange=(0,1), label="Firing rate",
        #                    ticks=([0,1], ["min", "max"]), tellwidth=false, width=10)
        #cb.flipaxis = false
        #cb.alignmode = Outside()
        #colgap!(fig.layout, 0)

        #Hippocampus.link_cameras_lscene([lscene1, lscene2])
        lg_samples = GridLayout(fig[1:3,3])
        colsize!(fig.layout, 1, Relative(0.5))
        colsize!(fig.layout, 2, Relative(0.3))
        colsize!(fig.layout, 3, Relative(0.2))
        rowsize!(fig.layout, 2, Aspect(2,1))
        Label(lg_samples[1,1,TopLeft()], "F")
        kwargs = filter(k->k[1]!=:colormap, kwargs)
        plot_remote_view_conjunctions!(lg_samples;show_activity=false, colormap=:rain, kwargs...)
        fig
    end
end

function plot_view_occupancy()
    kargs = (nrefinements=(p=3,g=2),min_speed=1.0, min_place_obs=5, min_view_obs=5, min_place_duration=0.05, min_view_duration=0.02, trial_start=2, fixations_only=true)
    fname = joinpath(@__DIR__, "..","data","allsession_view_occupancy.jld2")
    h = Hippocampus.process_kwargs(Hippocampus.JointOccupancy;kargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    if isfile(fname)
        X = load(fname, "Occupancy")
    else
        sessions = get_sessions()
        X = Hippocampus.get_view_occupancy(sessions;kargs...)
        save(fname, Dict("Occupancy"=>X, "sessions"=>sessions, "args"=>kargs))
    end
    # normalize to create density
    X ./= sum(X)
    # smooth
    mm = Hippocampus.repair_mesh(Hippocampus.get_maze_mesh(;nrefinements=2))
    Xs = Hippocampus.laplace_smoothing(X, mm, 0.1;niter=25)
    # re-normalize to again get density
    Xs ./= sum(Xs)
    mmf = Hippocampus.unfold_maze(mm)
    with_theme(plot_theme()) do
        fig = Figure()
        lscene = LScene(fig[1,1], show_axis=false)
        Hippocampus.plotmesh!(lscene, mmf, color=Xs[:], colormap=:matter, ceiling_offset=15, indicate_north=false,showsegments=false, segmentcolor=:gray75)
        # highlight the floor
        for (pp,vv) in mmf.parts
            if pp == :ceiling
                continue
            end
            bb = Hippocampus.find_boundary(vv)
            viz!(lscene, bb;color=:black, segmentsize=1.0)
        end
        Hippocampus.plot_pillars!(lscene) 
        cb = Colorbar(fig[1,2], colorrange=extrema(Xs), colormap=:matter, label="Gaze point density",
                                                        ticklabelsvisible=false, ticksvisible=false)
        cb.alignmode = Mixed(right=0)
        fig
    end

end

function plot_place_view_combinations()
    # get all conjuntive cells
    place_cells = readlines(open("$(homedir())/Documents/programming/julia/Hippocampus/data/place_cells.txt"))
    view_cells = open("/Users/roger/Documents/programming/julia/Hippocampus/data/view_cells.txt") do fid
       readlines(fid)
    end
    place_and_view_conjunctive_cells = Hippocampus.get_conjunctive_cells(place_cells, view_cells;redo=false,pv_threshold=0.001, min_non_covered_ratio=2.0)
    mm = Hippocampus.repair_mesh(Hippocampus.get_maze_mesh(;nrefinements=2));
    m_floor = Hippocampus.repair_mesh(Hippocampus.floor_topology3(;nrefinements=3));
    # get all the place and view combinations
    μpv = Tuple{Makie.Point{3,Float64}, Makie.Point{3,Float64}}[]
    ikj = Tuple{Int64, Int64}[]
    @showprogress foreach(place_and_view_conjunctive_cells) do celldir
        pvc = cd(celldir) do
            pvc = Hippocampus.PlaceViewConjunction(;nshuffles=1000,nrefinements=(p=3,g=2),redo=fname->false, smooth=true, smoothing_method=:laplace, α=0.1, niter_place=50, niter_view=25, min_view_obs=5, min_view_duration=0.02, min_place_obs=5, min_place_duration=0.05, min_speed=1.0, pv_threshold=0.001)
        end
        vpc = cd(celldir) do
            pvc = Hippocampus.ViewPlaceConjunction(;nshuffles=1000,nrefinements=(p=3,g=2),redo=fname->false, smooth=true, smoothing_method=:laplace, α=0.1, niter_place=50, niter_view=25, min_view_obs=5, min_view_duration=0.02, min_place_obs=5, min_place_duration=0.05, min_speed=1.0, pv_threshold=0.001)
        end
        idx_pvc = Hippocampus.issignificant(pvc;pv_threshold=0.001,min_non_covered_ratio=2.0)
        idx_vpc = Hippocampus.issignificant(vpc;pv_threshold=0.001,min_non_covered_ratio=2.0)
        idx = findall(idx_pvc .| idx_vpc)
        # grab the means
        for ii in idx
            # find the shortest euclidean distance between pairs of points
            pv = Makie.Point{3,Float64}(NaN)
            iv = 0
            pp = Makie.Point{3,Float64}(NaN)
            jp = 0
            dmin = Inf
            for _iv in vpc.view_fields.clusters[ii.I[2]]
                _pv = centroid.(mm[_iv])
            #for _pv in centroid.(mm[vpc.view_fields.clusters[ii.I[2]]])
                for _jp in vpc.spatial_fields.clusters[ii.I[1]]
                    _pp = centroid.(m_floor[_jp])
                #for _pp in centroid.(m_floor[vpc.spatial_fields.clusters[ii.I[1]]])
                    d = Meshes.ustrip(norm(_pv - _pp))
                    # TODO: Instead of minimum, find the points closest to the mean distance
                    if d < dmin
                        pv = Makie.Point{3,Float64}(Tuple(_pv))
                        pp = Makie.Point{3,Float64}(Tuple(_pp))
                        iv = _iv
                        jp = _jp
                        dmin = d
                    end
                end
            end
            push!(μpv, (pp, pv))
            push!(ikj, (jp, iv))
        end
    end
    μpv,ikj

    ls = [pp[1]=>pp[2] for pp in μpv]
    mmf = Hippocampus.unfold_maze(mm;unfold_walls=false, unfold_pillars=false)
    # Here I think we need to show the unfolded maze, so create two views of the same plot
    with_theme(plot_theme()) do
        fig = Figure()
        lscene1 = LScene(fig[1,1], show_axis=false)
        lscene2 = LScene(fig[1,2], show_axis=false)
        for lscene in [lscene1, lscene2]
            Hippocampus.plotmesh!(lscene, mmf;indicate_north=false, show_boundaries=false, hide_ceiling=true, showsegments=true, use_base_colors=true)
            Hippocampus.plotpoints!(lscene, first.(ikj), m_floor, color=:blue, overdraw=false, offset=0.15)
            Hippocampus.plotpoints!(lscene, last.(ikj), mm, color=:red, overdraw=false, offset=0.1)
            linesegments!(lscene, ls;color=:black, linewidth=2.0)
        end
    fig
    end
end

function plot_joint_vs_sum_of_sic(;redo=false)
    fname = joinpath(@__DIR__, "..", "data","sic_joint_vs_ind.jld2")
    if isfile(fname) && !redo
        pvalue, sic_joint, sic_ind = JLD2.load(fname, "pvalue","sic_joint", "sic_ind")
    else
        place_selective_cells = readlines(open(joinpath(@__DIR__, "..","data","place_selective_cells.txt")))
        view_selective_cells = readlines(open("$(homedir())/Documents/programming/julia/Hippocampus/data/view_selective_cells.txt"))
        place_and_view_selective = intersect(place_selective_cells, view_selective_cells)

        pvalue = zeros(length(place_and_view_selective))
        sic_joint = zeros(length(place_and_view_selective))
        sic_ind = zeros(length(place_and_view_selective))
        @showprogress foreach(enumerate(place_and_view_selective)) do (ii,celldir)
            cd(celldir) do
                x,xs,_sic_joint, _sic_spatial, _sic_gaze = Hippocampus.get_joint_vs_independent_information(;smooth=false, nrefinements=(p=0,g=0),
                                                                        min_place_obs=5, min_view_obs=5,min_place_duration=0.05,
                                                                        min_view_duration=0.02, trial_start=2, min_speed=1.0, 
                                                                        pv_threshold=0.001, prog_offset=1)
                pvalue[ii] =  max(0.0, min(1.0, 1.0 - (1.0*searchsortedfirst(sort(xs), x))/length(xs)))
                # return debiases versions
                sic_j = _sic_joint.sic0 - mean(_sic_joint.sic)
                sic_sp = _sic_spatial.sic0 - mean(_sic_spatial.sic)
                sic_g = _sic_gaze.sic0 - mean(_sic_gaze.sic)
                sic_joint[ii] = sic_j
                sic_ind[ii] = sic_sp + sic_g
            end
        end
        JLD2.save(fname, Dict("pvalue"=>pvalue, "sic_joint"=>sic_joint, "sic_ind"=>sic_ind,"celldirs"=>place_and_view_selective))
    end

    with_theme(plot_theme()) do
        fig = Figure(size=(600, 600))
        ax1 = Axis(fig[1,1])
        scolor = fill(:gray, length(sic_joint))
        scolor[pvalue .< 0.001] .= :red
        scolor[pvalue .> 0.999] .= :blue
        scatter!(ax1, sic_ind, sic_joint, color=scolor)
        ax1.xlabel = "SIC ind"
        ax1.ylabel = "SIC joint"
        ablines!(ax1, 0.0, 1.0, color=:black, linestyle=:dot)
        # show bar plot of numbers
        ax2 = Axis(fig[2,1])
        nn = [sum(0.001 .< pvalue .< 0.999), sum(pvalue .< 0.001), sum(pvalue .> 0.999)]
        barplot!(ax2, 1:3, nn, color=[:gray, :red, :blue], direction=:x)
        ax2.yticks = (1:3, ["Non-sig","Syn","Red"])
        ax2.yticklabelrotation = -π/6
        ax2.xlabel = "Number of cells"
        rowsize!(fig.layout, 1, Relative(0.8))
        fig
    end
end

end # module
