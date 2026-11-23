using Makie
using Colors
using Meshes
using LinearAlgebra
using DelimitedFiles
using FileIO
using StatsBase
using ImageFiltering

struct Posters{T<:RGB,T2<:Integer,T3<:Point3, T4<:Vec2,T5<:Vec3}
    sprite::Vector{Sprite{T, T2, T3, T4, T5}}
end

# TODO: Unclear if these are the latest values. Perhaps update?
xBound = [-12.5, 12.5, 12.5, -12.5, -12.5]
zBound = [12.5, 12.5, -12.5, -12.5, 12.5]

x1Bound = [-7.5, -2.5, -2.5, -7.5, -7.5]  # yellow pillar
z1Bound = [7.5, 7.5, 2.5, 2.5, 7.5]

x2Bound = [2.5, 7.5, 7.5, 2.5, 2.5]  # red pillar
z2Bound = [7.5, 7.5, 2.5, 2.5, 7.5]

x3Bound = [-7.5, -2.5, -2.5, -7.5, -7.5]  # blue pillar
z3Bound = [-2.5, -2.5, -7.5, -7.5, -2.5]

x4Bound = [2.5, 7.5, 7.5, 2.5, 2.5]  # green pillar
z4Bound = [-2.5, -2.5, -7.5, -7.5, -2.5]

pillar_positions = Dict()
pillar_positions[:blue] = Dict(:lower_left => (-7.5, -7.5),
                                :upper_right => (-2.5, -2.5))
pillar_positions[:yellow] = Dict(:lower_left => (-7.5, 2.5),
                                 :upper_right => (-2.5, 7.5))
pillar_positions[:green] = Dict(:lower_left => (2.5, -7.5),
                                :upper_right => (7.5, -2.5))
pillar_positions[:red] = Dict(:lower_left => (2.5, 2.5),
                              :upper_right => (7.5, 7.5))
poster_pos = Dict{Symbol,NTuple{2,Float64}}()
poster_pos[:camel] = (-7.567, 5.0)
poster_pos[:cat] = (-5.0, -7.6)
poster_pos[:pig] = (-5.0, -2.44)
poster_pos[:donkey] = (5.168, 7.561)
poster_pos[:croc] = (5.0, 2.433)
poster_pos[:rabbit] = (7.561, -5.0)

# hard coded new poster locations
poster_pos_new = Dict{Symbol,NTuple{3,Float64}}()
poster_pos_new[:camel] = (-5.0, -7.6, 1.4)
poster_pos_new[:cat] = (7.6, -5.0, 1.4)
poster_pos_new[:pig] = (2.4, -5.0, 1.4)
poster_pos_new[:donkey] = (-7.6, 5.0, 1.4)
poster_pos_new[:croc] = (-2.4, 5.0, 1.4)
poster_pos_new[:rabbit] = (5.0, 7.6, 1.4)

poster_color = Dict{Symbol, Symbol}()
poster_color[:camel] = :navajowhite2
poster_color[:cat] = :orange
poster_color[:pig] = :salmon
poster_color[:donkey] = :gray55
poster_color[:croc] = :seagreen
poster_color[:rabbit] = :whitesmoke
poster_names = [:cat, :camel, :rabbit, :donkey, :croc, :pig]

maze_colors = Dict(:yellow => RGB(165/255,140/255,24/255), #yellow
                :blue => RGB(31/255,70/255,129/255), #blue 
                :green => RGB(59/255,130/255,37/255), # green
                :red => RGB(125/255,60/255,55/255), # red
                :floor => RGB(109/255,109/255,100/255),
                :wall => RGB(163/255,159/255,142/255),
                :ceiling => RGB(122/255,112/255,83/255)
                )

#poster_pos = [[-5, -7.55], [-7.55, 5], [7.55, -5], [5, 7.55], [-5, 2.45], [5, -2.45]]
# for some reason x and y appear to be flipped
#poster_pos = reverse.(poster_pos)
poster_img = Dict(zip([:camel,:cat,:croc, :donkey,:pig,:rabbit], joinpath.(@__DIR__, "..","artefacts",  ["camel 1.png","cat 1.png","crocodile.png","donkey 1.png","pig 1.png","rabbit 1.png"])))

# hard coded outer maze and pillar boundaries
maze_boundary = Ring(Meshes.Point(-12.5, -12.5,0.0), Meshes.Point(12.5, -12.5, 0.0), Meshes.Point(12.5, 12.5,0.0),
                     Meshes.Point(-12.5, 12.5,0.0))
pillar1_boundary = Ring(Meshes.Point(-7.5, -7.5,0.0), Meshes.Point(-2.5, -7.5,0.0), Meshes.Point(-2.5, -2.5,0.0), Meshes.Point(-7.5, -2.5, 0.0))
pillar2_boundary = Ring(Meshes.Point(2.5, -7.5,0.0), Meshes.Point(7.5, -7.5,0.0), Meshes.Point(7.5, -2.5,0.0), Meshes.Point(2.5, -2.5, 0.0))
pillar3_boundary = Ring(Meshes.Point(2.5, 2.5, 0.0), Meshes.Point(7.5, 2.5, 0.0), Meshes.Point(7.5, 7.5, 0.0), Meshes.Point(2.5, 7.5, 0.0))
pillar4_boundary = Ring(Meshes.Point(-7.5, 2.5, 0.0), Meshes.Point(-2.5, 2.5, 0.0), Meshes.Point(-2.5, 7.5, 0.0), Meshes.Point(-7.5, 7.5, 0.0))
#pillar_boundaries = [pillar1_boundary, pillar2_boundary, pillar3_boundary, pillar4_boundary]

pillar_boundaries = Dict(:blue => pillar1_boundary,
                         :yellow => pillar4_boundary,
                         :green => pillar2_boundary,
                         :red => pillar3_boundary)

struct Pillars
end

function plot_pillars!(ax::Axis;kwargs...)
    for k in [:red, :yellow, :blue, :green]
        viz!(ax, Meshes.PolyArea(Meshes.Shadow("xy")(pillar_boundaries[k])), color=maze_colors[k])
    end
end

function plot_pillars!(ax::Union{Axis3,LScene};floor_offset=0)
    for k in [:red, :yellow, :blue, :green]
        viz!(ax, Meshes.PolyArea(Translate(0.0, 0.0, floor_offset)(pillar_boundaries[k])), color=maze_colors[k])
    end
end

function Makie.convert_arguments(::Type{<:AbstractPlot}, x::Pillars) 
    kk = [:red, :yellow, :blue, :green]
    PlotSpec(Scatter, Point2f.([pillar_positions[k][:center] for k in kk]), 
                      marker=Rect, markersize=5, markerspace=:data, color=[maze_colors[k] for k in kk])
end

# TODO: Use actual values here
camera_height = 2.5
ceiling_height = 4.93
pillar_height = 3.11

struct UnityData
    time::Vector{Float64}
    position::Matrix{Float64}
    head_direction::Vector{Float64}
    triggers::Matrix{Int64}
    timestamps::Matrix{Float64}
    poster_pos::Dict{Symbol, NTuple{3,Float64}}
    header::Dict
end

DPHT.level(::Type{UnityData}) = "session"

function UnityData(;_poster_names=poster_names)
    # attempt to find data file
    # assume we are at the sesison level
    _datadir = glob("RawData[_-]T*")
    if !isempty(_datadir)
        datadir = first(_datadir)
        if isdir(datadir)
            ff = glob("session_*.txt", datadir)
            if !isempty(ff)
                return UnityData(first(ff);_poster_names=_poster_names)
            end
        end
    end
    error("No unity data found")
end

function UnityData(fname::String;_poster_names=poster_names)
    data, header, column_names = read_unity_file(fname;_poster_names=_poster_names)
    UnityData(data, header)
end

function UnityData(data, header)
    _time = cumsum(data[:,2])

    # organize triggers into a trial structure
    # triggers 1x indicate trial start, where x indicates the poster number
    trial_start_idx = findall(10.0 .< data[:,1] .< 20.0)

    # an additional marker indicates when cue for the monkey to start navigating
    trial_start_nav = findall(20 .<= data[:,1] .< 30)
    # trial end is either 3x, or 4x, where 3 indicates success and 4 indicates time out
    trial_end_idx = findall(30.0 .< data[:,1] .< 50.0)
    length(trial_start_idx) == length(trial_start_nav) == length(trial_end_idx) || error("Inconsitent number of triggers")
    @debug length.([trial_start_idx, trial_start_nav, trial_end_idx])
    nt = length(trial_start_idx)
    triggers = [data[trial_start_idx,1] data[trial_start_nav,1] data[trial_end_idx,1]]
    timestamps = [_time[trial_start_idx] _time[trial_start_nav] _time[trial_end_idx]]
    # the unity coordinate system swaps x and y

    UnityData(_time, data[:,[3,4]], data[:,5], triggers, timestamps, header["PosterLocations"], header)
end


"""
    parse_poster_location(loc::String)

Parse poster location from a string like "P1(-5,1.5,-7.55)"
"""
function parse_poster_location(loc::AbstractString)
    rr = r"P([\d+.])\(([-\d\.]+),([-\d.]+),([-\d\.]+)\)"
    m = match(rr, loc)
    if m !== nothing
        # first is the poster number
        j = parse(Int64, m.captures[1])
        poster_loc = tuple(parse.(Float64, m.captures[2:end])...)
        return j,poster_loc
    end
    return 0, (NaN,NaN)
end

function Base.parse(::Type{NTuple{3,Float64}},s::AbstractString)
    rr = r"\(([-\d\.]+),[ ]*([-\d\.]+),[ ]*([-\d\.]+)\)"
    m = match(rr,s)
    if m !== nothing
        tt = tuple(parse.(Float64, m.captures)...)
        return tt
    end
    throw(ArgumentError("Unable for parse NTuple{3,Float64} for $s"))
end

numtrials(x::UnityData) = size(x.triggers,1)

function get_trial(data::UnityData, i;trial_start=1)
    idx0 = searchsortedfirst(data.time, data.timestamps[i,trial_start])
    idx1 = searchsortedfirst(data.time, data.timestamps[i,3])
    data.time[idx0:idx1] .- data.timestamps[i,trial_start], data.position[idx0:idx1, 1], data.position[idx0:idx1, 2], data.head_direction[idx0:idx1]
end

function get_velocity(data::UnityData, i;kwargs...)
    tp,posx,posy,_ = get_trial(data, i;kwargs...)
    vv = [posx[2:end]-posx[1:end-1] posy[2:end]-posy[1:end-1]]./diff(tp)
end

"""
Read the file `fname`, assuming each column is separated by a single space, and
the first 14 rows contain header information
"""
function read_unity_file(fname::String;_poster_names=poster_names)
    # TODO: Return the config as well
    column_names = ["marker","Δt","xpos","ypos","direction"]
    # check if first column should be skipped
    header = Dict()
    header_rows = 0
    lines = open(fname) do fid
        _lines = String[]
        while true
            _line = readline(fid)
            if isempty(_line)
                continue
            end
            if isdigit(first(strip(_line)))
                break
            end
            push!(_lines, _line)
            header_rows += 1
        end
        _lines
    end
    _header = header
    poster_idx = 0
    for (i,_line) in enumerate(lines) 
        if occursin(':', _line)
            k,v = split(_line, ':')
            if k == "PosterLocations"
                # check the next line
                if startswith(lines[i+1],"name: Poster")
                    # different format: start 
                    header["PosterLocations"] = Dict()
                    _header = header["PosterLocations"]
                else
                    # older format
                    header["PosterLocations"] = Dict()
                    loc_strings = split(v)
                    _keys = _poster_names
                    header["PosterLocations"] = Dict(_keys[ll[1]]=>ll[2] for ll in parse_poster_location.(loc_strings))
                end
            elseif k == "name" || k == "posterPosition"
                if k == "name" 
                    # grab the next line which shoud be the position
                    k2,v2 = split(lines[i+1], ':')
                    # reoarrange to put z last
                    _header[poster_idx] = parse(NTuple{3,Float64},v2)[[1,3,2]]
                elseif k == "posterPosition"
                    # do nothing since we've already processed this line above
                end
            else
                if k == "MazeName"
                    poster_idx = get_poster_index(v)
                end
                _header = header
                _header[k] = v
            end
        end
    end
    # post processing
    if "MazeName" in keys(header)
        # figure out the poster index
        poster_idx = get_poster_index(header["MazeName"])
    end
    data = readdlm(fname, ' ', skipstart=header_rows) 
    if size(data,2) == 6 # should only be 5 columns
        data = data[:,2:end]
    end
    data = convert(Matrix{Float64}, data)
    # hack
    header_new = Dict{Symbol, NTuple{3,Float64}}()
    for (k,v) in header["PosterLocations"]
        header_new[Symbol(k)] = v
    end
    header["PosterLocations"] = header_new
    data, header, column_names
end

function get_poster_index(mazename::AbstractString)
    pp = split(mazename)
    poster_idx = findfirst(k->occursin(lowercase(pp[end]),k),poster_img) 
end

function Makie.convert_arguments(::Type{T}, x::UnityData)  where T <: AbstractPlot

    [convert_arguments(T, Pillars()),PlotSpec(Lines, Point2f.(eachrow(x.position)))]
end

function Makie.convert_arguments(::Type{T}, x::UnityData, trial::Trial) where T <: AbstractPlot
    t,posx,posy = get_trial(x, trial.i)
    [convert_arguments(T, Pillars()), PlotSpec(Lines, posx, posy),
    PlotSpec(Scatter, Point2f.([(posx[1], posy[1]),(posx[end], posy[end])]), color=[:green, :red])]
end

function Makie.convert_arguments(::Type{T}, x::UnityData, trial::Observable{Trial}) where T <: AbstractPlot
    start_end = Observable([Point2f(NaN), Point2f(NaN)])
    points = lift(trial) do trial
        t,posx,posy = get_trial(x, trial.i)
        start_end[] = [Point2f(posx[1], posy[1]), Point2f(posx[end], posy[end])]
        Point2f.(zip(posx, posy))
    end
    [convert_arguments(T, Pillars()), PlotSpec(Lines, points),
    PlotSpec(Scatter, start_end, color=[:green, :red])]
end

function angle2arrow(a::Float64)
    θ = π*a/180
    sin(θ), cos(θ)
end

function visualize!(lscene, udata::UnityData;trial::Observable{Trial}=Observable(Trial(1)), current_time::Observable{Float64}=Observable(0.0), show_maze=false,show_north=false, kwargs...)
    _ntrials = numtrials(udata)
    udata_trial = lift(trial) do _trial
        if 0 < _trial.i <= _ntrials
            tp,posx,posy,dir = get_trial(udata, _trial.i)
            position = [Point3f(px,py, 0.1) for (px,py) in zip(posx,posy)]
            return tp .- tp[1], position, dir
        else
            return Float64[], fill(0.0, 3, 0), Float64
        end
    end

    position = lift(udata_trial) do _udt
        _udt[2]
    end

    head_direction = lift(udata_trial) do _udt
        _udt[3]
    end

    current_pos = Observable(position[][1:1])
    current_head_direction = Observable([Point3f(angle2arrow(head_direction[][1])...,0.0)])

    north_direction = Observable([Point3f(0.0, 1.0,0.0)])
    # trigger curent_pos both on trial and time change
    onany(position, current_time) do _position, _ct
        # figure out which position to use
        tp = udata_trial[][1]
        j = searchsortedfirst(tp, _ct)
        if 0 < j <= length(tp)
            current_pos[] = _position[j:j]
            aa = angle2arrow(head_direction[][j])
            current_head_direction[] = [Point3f(aa...,0.0)]
        end
    end
    if show_maze
        mm = MazeModel()
        visualize!(lscene,mm;kwargs...)
    end
    lines!(lscene, position, color=:black)
    scatter!(lscene, current_pos, color=:blue)
    arrows!(lscene, current_pos, current_head_direction, color=:blue)
    if show_north
        arrows!(lscene, current_pos, north_direction, color=:red)
    end
end

"""
    soft_range(start::T, stop::T,step::T) where T <: Real

Range where the step is adjusted to match the start and stop
"""
function soft_range(start::T, stop::T,step::T) where T <: Real
    nn = round(Int64,floor((start-stop)/step))
    Δ = (start-stop)/nn
    range(start,stop=stop,step=Δ)
end

"""
Check whether the point `pos` intersects with any of the pillars, or the walls
of the arena.
"""
function impacts(pos)
    x,y,z = pos
    b1 = -7.5 <= x <= -2.5 && 2.5 <= y <= 7.5 && z < pillar_height
    b2 = -7.5 <= x <= -2.5 && -7.5 <= y <= -2.5 && z < pillar_height
    b3 = 2.5 <= x <= 7.5 && -7.5 <= y <= -2.5 && z < pillar_height
    b4 = 2.5 <= x <= 7.5 && 2.5 <= y <= 7.5 && z < pillar_height
    b5 = x < -12.5 || x > 12.5
    b6 = y < -12.5 || y > 12.5
    b7 = z > ceiling_height || z < 0.0
    b1 || b2 || b3 || b4 || b5 || b6 || b7
end

"""
A mesh with an attached normal
"""
struct OrientedMesh{T<:AbstractVector{<: Real}}
    bins::NTuple{3,T}
    normal::Vec3f
end

OrientedMesh(bins, normal::AbstractVector{T}) where T <: Real = OrientedMesh(bins, Vec3f(normal))

Base.length(om::OrientedMesh) = 1

function impacts(pos,mm::OrientedMesh)
    a = true 
    for (i,b) in enumerate(mm.bins)
        if !(first(b) <= pos[i] <= last(b))
            a = false
            break
        end
    end
    return a
end

"""
Get a rectangle encompassing the inner face of the mesh
"""
function get_rect(om::OrientedMesh{T2};invert=false) where T2 <: AbstractVector{T} where T <: Real
    n = om.normal
    bins = om.bins
    idx = NTuple{3, Int64}[]
    for d in 1:length(n)
        if n[d] == 0
            continue
        end
        if (n[d] < 0) && (!invert)
            _idx = ntuple(dim->dim==d ? 1 : 1, 3)
            push!(idx, _idx)
            _idx = ntuple(dim->dim==d ? 1 : length(bins[dim]), 3)
            push!(idx, _idx)
        else
            push!(idx, ntuple(dim->dim==d ? length(bins[d]) : 1, 3))
            push!(idx, ntuple(dim->dim==d ? length(bins[d]) : length(bins[dim]), 3))
        end
    end
    oo = Point{3,T}([bins[i][idx[1][i]] for i in 1:3]...)
    pp = Point{3,T}([bins[i][idx[2][i]] for i in 1:3]...)
    Rect(oo, pp-oo)
end

function get_surface_bins(om::OrientedMesh{T2};invert=false) where T2 <: AbstractVector{T} where T <: Real
    n = om.normal
    bins = om.bins
    idx = NTuple{3, Int64}[]
    for d in 1:length(n)
        if n[d] == 0
            continue
        end
        if (n[d] < 0) && (!invert)
            idx = ntuple(dim->dim==d ? (1,) : axes(bins[dim]), 3)
        else
            idx = ntuple(dim->dim==d ? (length(bins[d]),) : axes(bins[dim]), 3)
        end
    end
    [bin[idx[i]...] for (i,bin) in enumerate(bins)]
end

function get_surface_points(om::OrientedMesh{T2};invert=false) where T2 <: AbstractVector{T} where T <: Real
    bins = get_surface_bins(om;invert=invert)
    ll = tuple(length.(bins)...)
    [Point{3,T}(b1,b2,b3) for b1 in bins[1], b2 in bins[2], b3 in bins[3]], ll
end


struct MazeModel{T<:AbstractVector{<: Real}}
    walls::Vector{OrientedMesh{T}}
    pillars::Vector{Vector{OrientedMesh{T}}}
    floor::Vector{OrientedMesh{T}}
    ceiling::OrientedMesh{T}
end

struct MazeModelNew{T<:AbstractMesh{<:Any, <:Any}}
    walls::Vector{T}
    pillars::Vector{Vector{T}}
    floor::T
    ceiling::T
end

function MazeModelNew()
    fname = joinpath(@__DIR__, "..","artefacts","DTLarge.obj")
    MazeModelNew(fname)
end

function MazeModelNew(fname::String)
    mm = load(fname)
    mm_b = GeometryBasics.Mesh(mm)
    #pillars 
    pillars = [[findfirst([occursin("m_wall_$(j)_$(i)_", g) for g in mm.meta[:groups]]) for i in 1:4] for j in 1:4]
    pillar_mesh = [split_mesh(mm_b, mm.views[pillar]) for pillar in pillars]

    walls = findall([occursin(r"wall_[0-9]{2,2}", g) for g in mm.meta[:groups]])
    wall_mesh = split_mesh(mm_b, mm.views[walls]) 

    ceiling = findall([occursin("Ceiling", g) for g in mm.meta[:groups]])
    ceiling_mesh = split_mesh(mm_b, mm.views[ceiling])

    ground = findall([occursin("Ground", g) for g in mm.meta[:groups]])
    ground_mesh = split_mesh(mm_b, mm.views[ground])

    MazeModelNew(wall_mesh, pillar_mesh, first(ground_mesh), first(ceiling_mesh))
end

function get_pillar_colors(mm::MazeModelNew)
     # the pillars are number counter-clockwise.
    pillar_colors = HSV.(parse.(Colorant,circshift([:green, :blue, :yellow, :red],-1)))
    #change saturation
    pillar_colors = [HSV(hsv.h, 0.6*hsv.s, hsv.v) for hsv in pillar_colors]
    pillar_colors
end

function Makie.convert_arguments(::Type{<:AbstractPlot}, mm::MazeModelNew)
    # TODO: Add textures
    hsv = HSV(RGB(0.498, 0.263,0.025))
    x = range(-12.5f0, stop=12.5f0, length=200)
    dd = x .- permutedims(x)
    Q = exp.(-dd.^2/0.75f0)
    Qs = sqrt(Q)
    X = Qs'*randn(Float32, 200,200)*Qs
    X .= 0.2f0 .+ 0.8f0*(X .- minimum(X))./(maximum(X) - minimum(X))
    _color = HSV.(hsv.h, hsv.s, X)
    plots = [S.Mesh(mm.floor, color=_color,shininess=16, specular=0.1)]
    #push!(plots, S.Mesh(mm.ceiling, color=:gray))
    for mw in mm.walls
        rr = Rect(mw)
        w = sort(rr.widths)
        _color,_uv = generate_tile(RGB(0.3, 0.3, 0.3), w[1],w[2];nn=60,period=10, buffer=3)
        push!(plots, S.Mesh(mw, color=_color,specular=0.1, shininess=16))
    end

    # TODO: Match this
    #pillar_colors = fill(parse(Colorant, :red), 4)
    #for (ii,pillar) in enumerate(mm.pillars)
    #    μ = zeros(Float32, 3)
    #    for mp in pillar
    #        μ .+= mean(mp.position)
    #    end
    #    μ ./= 4
    #    if μ[1] > 0 && μ[2] < 0
    #        pillar_colors[ii] = parse(Colorant, :blue)
    #    elseif μ[1] > 0 && μ[2] > 0
    #        pillar_colors[ii] = parse(Colorant,:yellow)
    #    elseif μ[1] < 0 && μ[2] < 0
    #        pillar_colors[ii] = parse(Colorant, :green)
    #    else
    #        pillar_colors[ii] = parse(Colorant,:red)
    #    end
    #end
    pillar_colors = get_pillar_colors(mm)

    for (pillar,color) in zip(mm.pillars, pillar_colors)
        nn = get_normal(pillar)
        for (ii,mp) in enumerate(pillar)
            μ = mean(mp.position)
            # this is hackish
            rr = Rect(mp)
            w = sort(rr.widths)
            _color,_uv = generate_tile(color, w[1],w[2];nn=60,period=20, buffer=3)
            push!(plots, S.Mesh(mp,color=_color))
            #push!(plots, S.Arrows3D(μ, nn[ii],color=:black))
        end
    end
    plots
end

function Makie.convert_arguments(::Type{<:Wireframe}, mm::MazeModelNew, hide_ceiling=false)
    plots = [S.Wireframe(mm.floor, color=(:black, 0.2),transparency=true)]
    if !hide_ceiling
        push!(plots, S.Wireframe(mm.ceiling, color=(:black, 0.2), transparency=true))
    end
    for mw in mm.walls
        push!(plots, S.Wireframe(mw,color=(:black, 0.2), transparency=true))
    end

    pillar_colors = get_pillar_colors(mm)
    for (pillar,_color) in zip(mm.pillars,pillar_colors)
        for (ii,mp) in enumerate(pillar)
            push!(plots, S.Wireframe(mp, color=(_color, 0.2),transparency=true))
        end
    end
    plots
end

function Makie.convert_arguments(T::Type{<:AbstractPlot}, mm::MazeModelNew, posters::Posters)
    plots = convert_arguments(T, mm)
    append!(plots, convert_arguments(T, posters))
    plots
end

function impacts(pos, mm::MazeModelNew)
    a = false
    for wall in mm.walls
        r = Rect(wall)
        if in(r)(pos)
            a = true
            break
        end
    end
    if !a
        a = a || (in(Rect(mm.ceiling))(pos) || in(Rect(mm.floor))(pos))
    end
    if !a 
        for pillar in mm.pillars
            for mp in pillar 
                a = a || in(Rect(mp))(pos)
                if a
                    break
                end
            end
            if a
                break
            end
        end
    end
    return a
end

function impacts(pos, mm::MazeModel)
    a = false
    for w in mm.walls
        a = impacts(pos, w) 
        if a
            return a
        end
    end

    for pillar in mm.pillars
        for pw in pillar
            a = impacts(pos,pw)
            if a
                return a
            end
        end
    end

    for f in mm.floor
        a = impacts(pos, f)
        if a
            return a
        end
    end
    a = impacts(pos,mm.ceiling)
    return a
end


"""
Return the 3D bounding box of each of the maze's pillars
"""
function get_pillar_rects(mm::MazeModel)
    footprints = Vector{Rect3f}()
    for pillar in mm.pillars
        footprint = reduce(union,get_rect.(pillar))
        push!(footprints, footprint)
    end
    footprints
end

function filter_pillars(mm::MazeModel, X::Matrix{T},xbins=1:size(X,1), ybins=1:size(X,2)) where T <: Real
    Z = fill!(similar(X), zero(T))
    Z .= X
    rects = get_pillar_rects(mm)
    for r in rects 
        idx1 = searchsortedfirst(xbins, r.origin[1]):searchsortedlast(xbins, r.origin[1]+r.widths[1])
        idx2 = searchsortedfirst(ybins, r.origin[2]):searchsortedlast(ybins, r.origin[2]+r.widths[2])
        Z[idx1,idx2] .= NaN
    end
    Z
end

function get_surface_points(mm::MazeModel{T2};exclude_element::Vector{Symbol}=Symbol[]) where T2 <: AbstractVector{T} where T <: Real
    points = Point{3,T}[]
    elements = setdiff([:ceiling, :floor, :walls, :pillars], exclude_element)
    idx = Tuple{Symbol, Int64,Int64,Int64}[]
    ll = Tuple{Int64, Int64, Int64}[]
    for obj in elements
        if obj == :pillars
            for (jj,pillar) in enumerate(getfield(mm, :pillars))
                for (kk,pwall) in enumerate(pillar)
                    _points,_ll = get_surface_points(pwall)
                    append!(points, _points)
                    append!(idx, [(:pillars, jj,kk,ll) for ll in 1:length(_points)])
                    push!(ll, _ll)
                end
            end
        elseif (obj == :walls) || (obj == :floor)
            for (jj, mq) in enumerate(getfield(mm, obj))
                _points,_ll = get_surface_points(mq)
                append!(points, _points)
                append!(idx, [(obj, 1,jj,ll) for ll in 1:length(_points)])
                push!(ll, _ll)
            end
        else
            _points,_ll = get_surface_points(getfield(mm, obj))
            append!(points, _points)
            append!(idx, [(obj, 1,1,ll) for ll in 1:length(_points)])
            push!(ll, _ll)
        end
    end
    points, idx, ll
end

function compute_distance_matrix(mm::MazeModel{T2}) where T2 <: AbstractVector{T} where T <: Real 
    pm = ParametrizedManifold(mm;include_pillars=true)
    points,pidx,ll = get_surface_points(mm)
    npoints = length(points)
    D = zeros(T, npoints, npoints)
    for i in 1:npoints-1
        for j in i+1:npoints
            d,_ = distance(points[i], points[j],pm)
            D[j,i] = norm(d)
            D[i,j] = D[j,i]
        end
    end
    D, points, pidx,ll
end


function ParametrizedManifold(mm::MazeModel{T};include_pillars=true) where T <: AbstractVector{T2} where T2 <: Real
    # floor + ceiling + walls + pillars
    n = length(mm.ceiling) + length(mm.floor) + length(mm.walls)
    elements = [:ceiling, :floor, :walls]
    if include_pillars
        n += 16
        push!(elements, :pillars)
    end
    normals = Vector{Vec{3,T2}}(undef, n)
    bb = Vector{Matrix{T2}}(undef, n)
    μ = Vector{Vec{3,T2}}(undef, n)
    points = Vector{Point{3,T2}}(undef, 0)
    ff = Vector{QuadFace{Int64}}(undef, n)
    label = Vector{Tuple{Symbol, Int64, Int64}}(undef, n)

    offset = 0
    point_idx_offset = 0
    # ceiling and floor
    for (jj,vv) in enumerate(elements)
        vk = getfield(mm,vv)
        idx = [1]
        # kind of hackish
        if vv  == :ceiling 
            idx = [(1,1)]
            vk = [vk]
        elseif vv == :pillars
            idx = [(i,j) for i in 1:4 for j in 1:4]
            vk = [mm.pillars[i][j] for i in 1:4 for j in 1:4]
        else
            idx = [(1,i) for i in 1:length(vk)]
        end
        for (ii,(_idx,_vk)) in enumerate(zip(idx,vk[:]))
            kk = offset + ii
            rr = get_rect(_vk)
            pp = decompose(Point{3,T2}, rr)
            upp = unique(pp)
            append!(points,upp)
            pidx = [findfirst(pp.==p) for p in upp]
            ff_ = faces(rr)
            fidx = findfirst(_ff->isempty(setdiff(_ff, pidx)), ff_)
            uidx = [findfirst(p.==sort(pidx)) for p in ff_[fidx]] .+ point_idx_offset
            ff[kk] = QuadFace{Int64}(uidx...)
            point_idx_offset += length(upp)
            μ[kk] = mean(upp)
            nn = _vk.normal
            normals[kk] = nn
            bb[kk] = abs.(nullspace(permutedims(nn)))
            label[kk] = (vv, _idx[1], _idx[2])
        end
        offset += length(vk)
    end

    ParametrizedManifold(normals, ff, μ, bb, points,label)
end

function smooth(counts::Dict{Symbol, Vector{T}},mm::MazeModel{T3};kwargs...) where T <: Array{T2,3} where T3 <: AbstractVector{T2} where T2 <: Real
    D, points, pidx,ll = compute_distance_matrix(mm)
    Z = smooth(counts,D, pidx;kwargs...) 
    Z, D, points, pidx, ll
end

"""
Return the total number of surface bins in `mm`
"""
function num_bins(mm::MazeModel)
    nbins = 0
    for wall in mm.walls
        nb = 1
        for l in length.(wall.bins)
            if l > 2
                nb *= l
            end
        end
        nbins += nb
    end
    nbins += prod(length.(mm.ceiling.bins[1:2]))
    for fl in mm.floor
        nbins += prod(length.(fl.bins[1:2])) 
    end
    for pillar in mm.pillars
        for pwall in pillar
            nb = 1
            for l in length.(pwall.bins)
                if l > 2
                    nb *= l
                end
            end
            nbins += nb
        end
    end
    nbins
end

function get_maze_colors(mm::MazeModel)
    colors = Dict{Symbol, Any}()
    colors[:walls] = fill(RGB(0.3f0, 0.21470589f0, 0.21470589f0), 4)
    colors[:floor] = to_color(:gray)
    colors[:ceiling] = to_color(:gray)
    _colors = [RGB(255/255,195/255,0.0), # yellow
               RGB(255/255,111/255,120/255),# red
               RGB(0.0, 118/255,1.0), # blue
               RGB(5/255,223/255,0.0) # green
            ]
    colors[:pillars] = [[to_color(c) for _ in  1:length(mm.pillars[i])] for (i,c) in enumerate(_colors)]
    colors
end

"""
Convert the histogram counts on each surface of `mm` to a color
"""
function get_maze_colors(mm::MazeModel, counts::Dict{Symbol, Vector{Array{T,3}}};kernel=nothing, invert_ceiling=false,kwargs...) where T <: Real
    # TODO: This can probably be done more efficiently and robustly
    base_colors = get_maze_colors(mm)
    colors = Dict{Symbol,Union{Vector{Vector{T}}, Vector{Vector{Vector{T}}}}}()
    normals = get_normals(mm)
    for k in keys(normals)
        colors[k] = Vector{Vector{T}}(undef, length(normals[k]))
        if k == :ceiling
            invert = invert_ceiling
        else
            invert = false
        end
        for (i,n) in enumerate(normals[k])
            # we want to color only the inside
            c = counts[k][i]
            _color = fill!(similar(c), 0.0)
            for d in 1:length(n)
                if n[d] == 0
                    continue
                end
                if (n[d] < 0) && (!invert)
                    idx = ntuple(dim->dim==d ? 1 : axes(c,dim), 3)
                else
                    idx = ntuple(dim->dim==d ? size(c,d) : axes(c,dim), 3)
                end
                cq = dropdims(sum(_c->isfinite(_c) ? _c : zero(_c),c,dims=d),dims=d)
                if kernel !== nothing
                    cq = imfilter(cq, kernel)
                end
                _color[idx...] .= cq
            end
            colors[k][i] = _color[:]
        end
        if k == :pillars
            # reshape
            npillars = length(mm.pillars)
            n_pillar_walls = length.(mm.pillars)
            nn = length(colors[k])
            _colors = colors[k]
            colors[k] = Vector{Vector{Vector{T}}}(undef, npillars)
            offset = 0
            for (i,j) in enumerate(n_pillar_walls)
                colors[k][i] = _colors[offset+1:offset+j]
                offset += j
            end
        end
    end
    colors
end

function MazeModel(bins::Dict{Symbol,T}, normals) where T
    walls = [OrientedMesh(m,n) for (m,n) in zip(bins[:walls], normals[:walls])]
    pillars = [[OrientedMesh(m,n) for (m,n) in zip(bins[k],normals[k])] for k in [:pillar_1, :pillar_2, :pillar_3, :pillar_4]]
    _floor = [OrientedMesh(m,n) for (m,n) in zip(bins[:floor], normals[:floor])]
    _ceiling = OrientedMesh(first(bins[:ceiling]), first(normals[:ceiling]))
    MazeModel(walls, pillars, _floor, _ceiling)
end

function MazeModel(;kvs...)
    bins,normals = create_maze(;kvs...)
    MazeModel(bins,normals)
end

function random_path(mm::MazeModel)
end

"""
Return a dictionary containg the 3D bins for each element of the maze `mm`.
"""
function get_bins(mm::MazeModel{T}) where T <: AbstractVector{T2} where T2 <: Real
    bins = Dict{Symbol, Vector{NTuple{3,T}}}()
    bins[:walls] = [w.bins for w in mm.walls]
    bins[:pillars] = cat([[p.bins for p in pp] for pp in mm.pillars]...,dims=1)
    bins[:ceiling] = [mm.ceiling.bins]
    bins[:floor] = [w.bins for w in mm.floor]
    bins
end

"""
Return a dictionary containg the normal vector for each element of the maze `mm`.
"""
function get_normals(mm::MazeModel{T}) where T <: AbstractVector{T2} where T2 <: Real
    normals = Dict{Symbol, Vector{Vector{Float64}}}()
    normals[:walls]  = [w.normal for w in mm.walls]
    normals[:pillars] = cat([[p.normal for p in pp] for pp in mm.pillars]...,dims=1)
    normals[:ceiling] = [mm.ceiling.normal]
    normals[:floor] = [ff.normal for ff in mm.floor]
    normals
end

function get_physical_size(mm::MazeModel)
   # ceiling size 
   (xmin,xmax),(ymin,ymax),_ = extrema.(mm.ceiling.bins)
   _,_,(zmin,zmax) = extrema.(mm.walls[1].bins)
   Δx = xmax-xmin
   Δy = ymax-ymin
   Δz = zmax-zmin
   Δx,Δy,Δz
end

function Base.show(io::IO, mm::MazeModel)
    npillars = length(mm.pillars)
    Δx,Δy,Δz = get_physical_size(mm)
    print(io, "$(Δx) by $(Δy) by $(Δz) maze with $npillars pillars")
end

function visualize!(lscene, mm::MazeModel;color::Dict{Symbol,<:Any}=get_maze_colors(mm), offsets::Union{Nothing, Dict{Symbol, Vector{Vector{Float64}}}}=nothing, show_ceiling=false, show_floor=true, show_walls=true, show_pillars=true, show_normals=false, flip_ceiling=false, colormap=:Blues, kwargs...)
    if show_floor
        #floor
        for ff in mm.floor
            bin =ff.bins
            m = CartesianGrid(first.(bin), last.(bin);dims=length.(bin))
            #hackish
            # only do this if color[:floor] is a vector of something
            if typeof(color[:floor]) <: AbstractVector
                _color = color[:floor][1][:]
            else
                _color = color[:floor]
            end
            viz!(lscene, m, color=_color,colormap=colormap)
        end
    end

    if show_ceiling
        if typeof(color[:ceiling]) <: AbstractVector
            _color = color[:ceiling][1][:]
        else
            _color = color[:ceiling]
        end
        bin = mm.ceiling.bins
        m = CartesianGrid(first.(bin), last.(bin);dims=length.(bin))
        if flip_ceiling
            pp = Meshes.Vec(mean.(bin))
            m = Translate(-pp...)(m)
            m = Rotate(RotX(π))(m)
            m = Translate(pp...)(m)
        end
        if offsets !== nothing && :ceiling in keys(offsets)
            m = Translate(offsets[:ceiling][1]...)(m)
        end
        viz!(lscene, m, color=_color,colormap=colormap)
    end

    #pillars
    if show_pillars
        for (oms,ccs) in zip(mm.pillars,color[:pillars])
            for (om,cc) in zip(oms,ccs)
                bin = om.bins
                m = CartesianGrid(first.(bin), last.(bin);dims=length.(bin))
                viz!(lscene, m, color=cc,colormap=colormap)
                if show_normals
                    arrows3d!(lscene, [Point3f(mean.(om.bins))], [Point3f(om.normal)])
                end
            end
        end
    end
    if show_walls
        #walls
        for (ii,om) in enumerate(mm.walls)
            bin = om.bins
            m = CartesianGrid(first.(bin), last.(bin);dims=length.(bin))
            viz!(lscene, m, color=color[:walls][ii],colormap=colormap)
        end
    end
end

function Posters(mm::MazeModel,udata::UnityData;kvs...)
    Posters(mm, udata.header["PosterLocations"];kvs...)
end

function Posters(mm::MazeModelNew,udata::UnityData;kvs...)
    Posters(mm, udata.header["PosterLocations"];kvs...)
end

function Posters(mm::MazeModel, _poster_pos::Dict{Symbol, NTuple{3, Float64}};kvs...)
    _poster_pos = Dict(k=>(p[1],p[3]) for (k,p) in _poster_pos)
    Posters(mm, _poster_pos;kvs...)
end

function Posters(mm::MazeModel,_poster_pos=poster_pos;z=2.5)
    wall_pillar_idx = assign_posters(mm,_poster_pos)
    wall_idx = wall_pillar_idx.pillar_wall_idx
    pillar_idx = wall_pillar_idx.pillar_idx
    rot = LinearMap(RotX(3π/2))
    images = Dict(k=>load(v) for (k,v) in poster_img)
    # hack just to figure out the type
    sp = sprite(first(images)[2], Rect2(-1.25, -2.5/1.2/2, 2.5, 2.5/1.2))
    sprites = Vector{typeof(sp)}(undef, length(_poster_pos))
    for (ii,pk) in enumerate(keys(_poster_pos))
        pp = _poster_pos[pk]
        img = images[pk]
        sp = sprite(img, Rect2(-1.25, -2.5/1.2/2, 2.5, 2.5/1.2))
        sp2 = rot(sp)
        μ = mean(sp2.points) 
        # trans is relative
        trans = LinearMap(Translation(pp[1]-μ[1],pp[2]-μ[2], z))
        nn = mm.pillars[pillar_idx[pk]][wall_idx[pk]].normal
        θ = acos(sp2.normals[1]'*nn)
        rot2 = LinearMap(RotZ(θ))
        sp3 = trans(rot2(sp2))
        sprites[ii] = sp3
    end
    Posters(sprites)
end

function Posters(mm::MazeModelNew,_poster_pos=poster_pos_new;z=1.5)
    __poster_pos = Dict(k=>(p[1],p[2],z) for (k,p) in _poster_pos)
    wall_pillar_idx = assign_posters(mm,__poster_pos)
    wall_idx = wall_pillar_idx.pillar_wall_idx
    pillar_idx = wall_pillar_idx.pillar_idx
    rot = LinearMap(RotX(3π/2))
    images = Dict(k=>load(v) for (k,v) in poster_img)
    # hack just to figure out the type
    sp = sprite(first(images)[2], Rect2(-1.25, -2.5/1.2/2, 2.5, 2.5/1.2))
    sprites = Vector{typeof(sp)}(undef, length(_poster_pos))
    nn = Dict(k=>get_normal(mm.pillars[pillar_idx[k]]) for k in keys(pillar_idx))
    for (ii,pk) in enumerate(keys(__poster_pos))
        pp = _poster_pos[pk]
        img = images[pk]
        sp = sprite(img, Rect2(-1.25, -2.5/1.2/2, 2.5, 2.5/1.2))
        sp2 = rot(sp)
        μ = mean(sp2.points) 
        # trans is relative
        trans = LinearMap(Translation(pp[1]-μ[1],pp[2]-μ[2], z))
        #nn = get_normal(mm.pillars[pillar_idx[pk]][wall_idx[pk]])
        _nn = nn[pk][wall_idx[pk]]
        θ = acos(sp2.normals[1]'*_nn)
        rot2 = LinearMap(RotZ(θ))
        sp3 = trans(rot2(sp2))
        sprites[ii] = sp3
    end
    Posters(sprites)
end

function Posters(mm::SimpleMesh,_poster_pos=poster_pos_new;z=1.5,rotate_flat=false)
    __poster_pos = Dict(k=>(p[1],p[2],z) for (k,p) in _poster_pos)
    rot = LinearMap(RotX(3π/2))
    images = Dict(k=>load(v) for (k,v) in poster_img)
    # hack just to figure out the type
    w = 2.23
    h = 1.4
    sp = sprite(first(images)[2], Rect2(-w/2, -h/2, w, h))
    sprites = Vector{typeof(sp)}(undef, length(_poster_pos))
    kn = KNearestSearch(mm, 1)
    for (ii,pk) in enumerate(keys(__poster_pos))
        pp = _poster_pos[pk]
        img = images[pk]
        sp = sprite(img, Rect2(-w/2, -h/2, w, h))
        sp2 = rot(sp)
        μ = mean(sp2.points) 
        # trans is relative
        trans = LinearMap(Translation(pp[1]-μ[1],pp[2]-μ[2], z))
        # find the normal vector
        # first find the closest element
        mp = Meshes.Point(pp[1],pp[2],z)
        _idx, dd = searchdists(mp,kn)
        _mm = mm[first(_idx)]
        v = mp - centroid(_mm)
        v = v./norm(v)
        v1 = _mm.vertices[1] - _mm.vertices[2]
        v1 = v1./norm(v1)
        v2 = _mm.vertices[1] - _mm.vertices[4]
        v2 = v2./norm(v2)
        # normal to the surface
        vn = cross(v1,v2) 
        if vn'*v < 0
            vn = -1.0*vn
        end

        θ = acos(sp2.normals[1]'*vn)
        rot2 = LinearMap(RotZ(θ))
        sp3 = trans(rot2(sp2))
        if rotate_flat
            # rotate so that the poster can been seen from above
            # we want to rotate around whichever of v1 or v2 is orthogonal to the z-axis 
            
            if v1[3] == 0
                _vv = v1 
                _vu = v2
            else
                _vv = v2
                _vu = v1
            end
            # make sure to normalize
            # TODO: rotate so that up is up
            #true up is now along y, i.e. (0.0, 1.0, 0.0)
            _vv = _vv./norm(_vv)
            _vu = _vu./norm(_vu)
            vq = π/2*(_vv)
            _rot = RotationVec(vq...)
            _vu = LinearMap(_rot)(_vu)
            if _vu[2] < 0 
                ϕ = π
            elseif _vu[2] == 0
                if _vu[1] < 0
                    ϕ = π/2
                else
                    ϕ = -π/2
                end
            else
                ϕ = 0.0
            end

            vϕ = ϕ*([0.0, 0.0, 1.0])
            _rotϕ = LinearMap(RotationVec(vϕ...))
            _trans = LinearMap(Translation(0.0, 0.0, -z))
            sp3 =_rotϕ(_trans(LinearMap(_rot)(sp3)))
        end
        sprites[ii] = sp3
    end
    Posters(sprites)
end

function get_normal(m::Vector{T}) where T <: OrientedMesh
    [_m.normal for _m in m]
end

function get_normal(pillar::Vector{T}) where T <: GeometryBasics.AbstractMesh
    # we need to figure out which normal points outwards
    # maybe just find the normal that points away from the center
    pos = Point3f[]
    for p in pillar
        append!(pos, p.position)
    end
    μ = mean(pos)
    nn = Vector{Vec3f}(undef, length(pillar))
    for (j,p) in enumerate(pillar)
        μp = mean(p.position)
        v = μp - μ
        v = normalize(v)
        q = 0.0f0
        jj = 0
        for n in p.normals.data
            _d = v'*n
            if _d > q
                nn[j] = n
                q = _d
            end
        end 
    end
    nn
end



function visualize!(lscene, posters::Posters;kwargs...)
    for sp3 in posters.sprite
        plot!(lscene, sp3)
    end
end

function Makie.convert_arguments(T::Type{<: AbstractPlot}, posters::Posters)
    plots = [convert_arguments(T, posters.sprite[1])]
    for sp in posters.sprite[2:end]
        push!(plots, convert_arguments(T, sp))
    end
    plots
end


"""
    create_mesh(lower_left::T, upper_right::T,Δb::Float64) where T <: NTuple{2,Float64}

Create a mesh representing an object (pillar,wall) with the specified corners, using the specified bin width
"""
function create_mesh(lower_left::T, upper_right::T,Δb::Float64, Δv::Float64=Δb, height::Float64=5.0, Δ::Float64=0.1;bottom=0.0, flip_normals=false) where T <: NTuple{2,Float64}
    bins = Vector{NTuple{3,Vector{Float64}}}(undef, 4)
    normals = Vector{Vector{Float64}}(undef, 4)

    zbins = soft_range(bottom, height, Δv)

    xbins = soft_range(lower_left[1], upper_right[1], Δb)
    y0 = lower_left[2] 
    ybins = range(y0-Δ, stop=y0+Δ,length=2)
    bins[1] = (xbins,ybins,zbins)
    normals[1] = [0.0, -1.0,0.0]

    y0 = upper_right[2] 
    ybins = range(y0-Δ, stop=y0+Δ,length=2)
    bins[2] = (xbins,ybins,zbins)
    normals[2] = [0.0, 1.0, 0.0]

    ybins = soft_range(lower_left[2], upper_right[2],Δb)
    x0 = lower_left[1] 
    xbins = range(x0-Δ, stop=x0+Δ,length=2)
    bins[3] = (xbins,ybins,zbins)
    normals[3] = [-1.0, 0.0, 0.0]
    x0 = upper_right[1] 
    xbins = range(x0-Δ, stop=x0+Δ,length=2)
    bins[4] = (xbins,ybins,zbins)
    normals[4] = [1.0, 0.0, 0.0]
    if flip_normals
        normals .*= -1.0
    end
    bins, normals
end

"""
Return the meshes representing the maze
"""
function create_maze(;xmin=-12.72, xmax=12.28, ymin=-12.37,ymax=12.63, Δ=0.05, height=ceiling_height, pillar_height=pillar_height,n_vertical_pillar_bins::Union{Int64, Nothing}=5,
                                                                    n_horizontal_pillar_bins::Union{Nothing, Int64}=8, 
                                                                    n_vertical_wall_bins::Union{Nothing, Int64}=8, pillar_bottom=0.05, kvs...)
    # unity uses 40x40 bins on the floor
    floor_bins = range(xmin, stop=xmax, length=40)
    Δb = step(floor_bins)

    bins = Dict{Symbol,Vector{NTuple{3,Vector{Float64}}}}()
    normals = Dict{Symbol,Vector{Vector{Float64}}}()

    zbins = soft_range(0.0, height, Δb)

    # pillar 1; yellow pillar
    #lower_left = (-7.5, 2.5)
    #upper_right = (-2.5, 7.5)
    if n_horizontal_pillar_bins !== nothing
        Δh = 5.0/(n_horizontal_pillar_bins-1)
    else
        Δh = Δb
    end
    if n_vertical_pillar_bins !== nothing
        Δv = pillar_height/(n_vertical_pillar_bins-1)
    else
        Δv = Δb
    end
    pos = pillar_positions[:yellow]
    bins[:pillar_1], normals[:pillar_1] = create_mesh(pos[:lower_left], pos[:upper_right],Δh,Δv, pillar_height, Δ;bottom=pillar_bottom)

    # pillar 2;red 
    lower_left = (2.5, 2.5)
    upper_right = (7.5, 7.5)
    pos = pillar_positions[:red]
    bins[:pillar_2], normals[:pillar_2] = create_mesh(pos[:lower_left], pos[:upper_right],Δb,Δv, pillar_height,Δ;bottom=pillar_bottom)

    # pillar 3; blue
    lower_left = (-7.5, -7.5)
    upper_right = (-2.5, -2.5)
    pos = pillar_positions[:blue]
    bins[:pillar_3], normals[:pillar_3] = create_mesh(pos[:lower_left], pos[:upper_right],Δb,Δv, pillar_height,Δ;bottom=pillar_bottom)

    # pillar 4
    lower_left = (2.5, -7.5)
    upper_right = (7.5, -2.5)
    pos = pillar_positions[:green]
    bins[:pillar_4], normals[:pillar_4] = create_mesh(pos[:lower_left], pos[:upper_right],Δb,Δv, pillar_height, Δ;bottom=pillar_bottom)


    # walls
    if n_vertical_wall_bins !== nothing
        Δv = height/(n_vertical_wall_bins-1)
    else
        Δv = Δb
    end
    zbins = soft_range(0.0, height, Δv)
    bins[:walls] = Vector{Vector{Float64}}(undef, 4)
    normals[:walls] = Vector{Vector{Float64}}(undef, 4)
    xbins = soft_range(xmin, xmax, Δb)
    y0 = ymin
    ybins = range(y0-Δ, stop=y0+Δ,length=2)
    bins[:walls][1] = (xbins,ybins,zbins)
    normals[:walls][1] = [0.0, 1.0,0.0]
    y0 = ymax 
    ybins = range(y0-Δ, stop=y0+Δ,length=2)
    bins[:walls][2] = (xbins,ybins,zbins)
    normals[:walls][2] = [0.0, -1.0, 0.0]

    ybins = soft_range(ymin, ymax, Δb)
    x0 = xmin
    xbins = range(x0-Δ, stop=x0+Δ,length=2)
    bins[:walls][3] = (xbins, ybins, zbins)
    normals[:walls][3] = [1.0, 0.0, 0.0]
    x0 = xmax 
    xbins = range(x0-Δ, stop=x0+Δ,length=2)
    bins[:walls][4] = (xbins, ybins, zbins)
    normals[:walls][4] = [-1.0, 0.0, 0.0]

    # floor
    # TODO: Break up the floor into tiles accommodate the pillars
    # slab covering the entire y-range, and the x-range up to the poster
    xbins1 = soft_range(xmin, -7.55, Δb)
    ybins1 = soft_range(ymin, ymax, Δb)

    # central slap
    xbins2 = soft_range(-2.45, 2.55, Δb)
    ybins2 = soft_range(ymin,ymax,Δb)
    
    # slab covering the entire y-range, and the x-range from the poster to the wall
    xbins3 = soft_range(7.55, xmax, Δb)
    ybins3 = soft_range(ymin, ymax, Δb)

    # slabs inbetwen the pillar on the left
    xbins4 = soft_range(-7.55, -2.45, Δb)
    ybins4 = soft_range(ymin, -7.55, Δb)

    xbins5 = soft_range(-7.55, -2.45, Δb)
    ybins5 = soft_range(-2.45, 2.45, Δb)

    xbins6 = soft_range(-7.55,-2.45, Δb)
    ybins6 = soft_range(7.55, ymax, Δb)

    #slabs inbetween the pillars on the right
    xbins7 = soft_range(2.45, 7.55, Δb)
    ybins7 = soft_range(ymin, -7.55, Δb)

    xbins8 = soft_range(2.45, 7.55, Δb)
    ybins8 = soft_range(-2.45, 2.45,Δb)

    xbins9 = soft_range(2.45, 7.55, Δb)
    ybins9 = soft_range(7.55, ymax, Δb)
    xbins = floor_bins
    ybins = floor_bins
    z0 = 0.0
    zbins = range(z0-Δ, stop=z0+Δ, length=2)
    bins[:floor] = [(xbins1, ybins1, zbins),
                    (xbins2, ybins2, zbins),
                    (xbins3, ybins3, zbins),
                    (xbins4, ybins4, zbins),
                    (xbins5, ybins5, zbins),
                    (xbins6, ybins6, zbins),
                    (xbins7, ybins7, zbins),
                    (xbins8, ybins8, zbins),
                    (xbins9, ybins9, zbins)
                    ]
    normals[:floor] = [[0.0, 0.0, 1.0] for _ in 1:9]

    # ceiling
    xbins = range(xmin, stop=xmax, step=Δb)
    ybins = range(ymin, stop=ymax, step=Δb)
    z0 = height 
    zbins = range(z0-Δ, stop=z0+Δ, length=2)
    bins[:ceiling] = [(xbins, ybins, zbins)]
    normals[:ceiling]=[[0.0, 0.0, -1.0]]

    bins, normals
end

function assign_posters_old(bins, normals)
    wall_idx = Vector{Tuple{Symbol,Int64}}(undef, length(poster_pos))
    for (i,pp) in enumerate(poster_pos)
        d = Inf
        for pillar in [:pillar_1, :pillar_2, :pillar_3, :pillar_4]
            for (j,pq) in enumerate(bins[pillar])
                _d = (pp[1] - mean(pq[1]))^2 + (pp[2] - mean(pq[2]))^2
                if _d < d
                    d = _d
                    wall_idx[i] = (pillar,j)
                end
            end
        end
    end
    wall_idx
end

function assign_posters(mm::MazeModel, _poster_pos::Dict{Symbol,NTuple{3,Float64}})
    # ignore the second coordinate
    assign_posters(mm, Dict(k=>(p[1],p[3]) for (k,p) in _poster_pos))
end

function assign_posters(mm::MazeModel, _poster_pos::Dict{Symbol,NTuple{2,Float64}}=poster_pos)
    pillar_idx = Dict{Symbol,Int64}()
    wall_idx = Dict{Symbol,Int64}()
    for (kp,pp) in _poster_pos
        d = Inf
        for (k,pillar) in enumerate(mm.pillars)
            for (j,_wall) in enumerate(pillar)
                pq = _wall.bins
                _d = (pp[1] - mean(pq[1]))^2 + (pp[2] - mean(pq[2]))^2
                if _d < d
                    d = _d
                    pillar_idx[kp] = k
                    wall_idx[kp] = j
                end
            end
        end
    end
    (pillar_idx=pillar_idx, pillar_wall_idx=wall_idx)
end

function assign_posters(mm::MazeModelNew, _poster_pos::Dict{Symbol,NTuple{3,Float64}}=poster_pos)
    pillar_idx = Dict{Symbol,Int64}()
    wall_idx = Dict{Symbol,Int64}()
    for (kp,ppl) in _poster_pos
        pp = Point3f(ppl)
        d = Inf
        for (k,pillar) in enumerate(mm.pillars)
            for (j,_wall) in enumerate(pillar)
                pq = mean(_wall.position)
                _d = (pp[1] - pq[1])^2 + (pp[2] - pq[2])^2
                if _d < d
                    d = _d
                    pillar_idx[kp] = k
                    wall_idx[kp] = j
                end
            end
        end
    end
    (pillar_idx=pillar_idx, pillar_wall_idx=wall_idx)
end

# TODO: The Unity raytracer uses 40x40 bins on the floor as the baseline
"""
Compute a histogram of `pos` projected onto the plane at `z0`
"""
function compute_histogram(pos::Matrix{Float64}, xbins,ybins,z0=0.0;Δz=0.1)
    counts = fill(0.0, length(xbins), length(ybins))
    bidx = fill((0,0),size(pos,2))
    nn = 0.0
    for (ii,(x,y,z)) in enumerate(eachcol(pos))
        idx_x = searchsortedlast(xbins, x)
        idx_y = searchsortedlast(ybins, y)
        if idx_x > 0 && idx_y > 0
            if z0 - Δz <= z <= z0 + Δz
                counts[idx_x, idx_y] += 1.0
                nn += 1.0
                bidx[ii] = (idx_x,idx_y)
            end
        end
    end
    counts, bidx
end


function compute_histogram(pos::Matrix{Float64},bins)
    counts = [fill(0.0, length.(bin)) for bin in bins]
    compute_histogram!(counts, pos,bins)
end
 
function compute_histogram(pos::Vector{Matrix{Float64}}, bins::Dict{Symbol, Vector{NTuple{3, Vector{Float64}}}}, weight::Union{Nothing, Vector{Vector{Float64}}}=nothing)
    counts = Dict{Symbol,Vector{Array{Float64,3}}}()
    idx = Vector{Vector{Tuple{Int64,Int64,Int64,Symbol}}}(undef, length(pos))
     # initialize
     for ii in 1:length(idx)
        idx[ii] = fill((0,0,0,:unknown), size(pos[ii],2))
    end
    for k in keys(bins)
        @show k
        counts[k] = compute_histogram!(idx, pos,bins[k],weight,k)
    end
    counts, idx
end

function compute_histogram(pos::Vector{Matrix{Float64}},bins::Vector{NTuple{3, Vector{Float64}}},weight::Union{Nothing,Vector{Vector{Float64}}}=nothing,k::Symbol=:unknown)
    idx = Vector{Vector{Tuple{Int64,Int64,Int64,Symbol}}}(undef, length(pos))
    compute_histogram!(idx, pos, bins,weight,k)
    counts, idx
end

function compute_histogram!(idx::Vector{Vector{Tuple{Int64,Int64,Int64,Symbol}}}, pos::Vector{Matrix{Float64}},bins,weight::Union{Nothing,Vector{Vector{Float64}}}=nothing, k::Symbol=:unkown)
    counts = [fill(0.0, length.(bin)) for bin in bins]
    if weight === nothing
        weight = [fill(1.0, size(_pos,2)) for _pos in pos]
    end

    @show "k2" k length(pos)
    for (ii,_pos) in enumerate(pos)
        if isempty(_pos)
            @show ii
            continue
        end
        compute_histogram!(counts,idx[ii], _pos, bins;weight=weight[ii],kname=k)
    end
    counts
end

fstep(aa::Vector{T}) where T <: Real = mean(diff(aa))
fstep(aa::StepRangeLen) = step(aa)

function compute_histogram!(counts, idx::Vector{Tuple{Int64, Int64, Int64, Symbol}}, pos::Matrix{Float64},bins;weight=fill(1.0, size(pos,2)),kname::Symbol=:unknown)
    w = aweights(weight)
    for (bin,count) in zip(bins,counts)
        # hackish; add one bin to the end
        Δs = [fstep(b) for b in bin]
        h = Histogram(([[b;b[end]+Δ] for (b,Δ) in zip(bin,Δs)]...,), Float64)
        #h = fit(Histogram, qpos, w, ([[b;b[end]+Δ] for (b,Δ) in zip(bin,Δs)]...,))
        #count .+= h.weights
        for (ii,(w,_pos)) in enumerate(zip(weight,eachcol(pos)))
            _idx = StatsBase.binindex(h, (_pos...,))
            #if all((0,0,0) .< _idx .< nb)
            if checkbounds(Bool, h.weights, _idx...)
                @inbounds idx[ii] = (_idx...,kname)
                @inbounds h.weights[_idx...] += w
            end
        end
        count .+= h.weights
    end
    idx
end

function compute_histogram(pos::Matrix{Float64}, bins::NTuple{N, T}) where T <: AbstractVector{T2} where T2 <: Real where N
    counts = fill(0.0, length.(bins))
    compute_histogram!(counts, pos, bins)
    counts
end

function compute_histogram!(counts::Array{Float64,3}, pos::Matrix{Float64}, bins::NTuple{N, T}) where T <: AbstractVector{T2} where T2 <: Real where N
    @show size(pos)
    qpos = eachrow(pos)
    Δs = [step(b) for b in bins]
    h = fit(Histogram, qpos, ([[b;b[end]+Δ] for (b,Δ) in zip(bin,Δs)]...,))
    count .+= h.weights
    idx = [StatsBase.binindex(h, p) for p in qpos]
end

"""
Bin the trajectory using `mm`
"""
function bin_trajectory(pos::Matrix{<:Real},mm::SimpleMesh)
    d,n = size(pos)
    dp = size(pos,1)
    d = min(d,dp)
    kn = KNearestSearch(mm,1)
    bidx = fill(0, n)
    for (i,_pos) in enumerate(eachcol(pos))
        j = search(Meshes.Point(_pos[1:d]...,), kn)
        bidx[i] = first(j)
    end
    bidx
end

function bin_trajectory(udata::UnityData, mm::SimpleMesh; trial_start=2,do_compress=false)
    nt = numtrials(udata)
    bidx = Vector{Vector{Int64}}(undef, nt)
    for i in 1:nt
        tu, posx, posy, _ = get_trial(udata, i;trial_start=trial_start)
        pos = permutedims([posx posy])
        bidx[i] = bin_trajectory(pos, mm)
    end
    if do_compress
        for (ii,_bidx) in enumerate(bidx)
            bidx[ii],_ = compress_trajectory(_bidx)
        end
    end
    bidx
end

"""
    compress_trajectory(trajectory::Vector{T};ignore_values::Union{Vector{T},Nothing}=nothing) where T

Compress a trajectory by removing contiguos duplicates
"""
function compress_trajectory(trajectory::Vector{T};ignore_values::Union{Vector{T},Nothing}=nothing) where T
    nn = length(trajectory)
    unique_bins = unique(trajectory)
    sort!(unique_bins)
    function func(x)
        if isnothing(ignore_values)
            return false
        end
        in(ignore_values)(x)
    end
    k = 1
    while k <= nn && func(trajectory[k])
        k += 1
    end
    if k > nn
        return Int64[], Vector{Int64}[]
    end
    traj = trajectory[k:k]
    idx = [[k]]

    for i in k+1:length(trajectory)
        traj_i = trajectory[i]
        if func(traj_i)
            continue
        end
        if traj_i != traj[end]
            push!(traj, traj_i)
            push!(idx, [i])
        else
            push!(idx[end], i)
        end
    end
    traj, idx
end

function analyse_trajectories(celldirs::Vector{String}, m_floor::SimpleMesh)
    allsessiondirs = DPHT.get_level_path.("session", celldirs)
    sessiondirs = unique(allsessiondirs)
    num_obs = Dict{Vector{Int64},Int64}()
    num_cells = Dict{Vector{Int64},Int64}()
    for sessiondir in sessiondirs
        ncells = sum(allsessiondirs.==sessiondir)
        udata = cd(sessiondir) do
            Hippocampus.UnityData()
        end
        binned_trajectory = Hippocampus.bin_trajectory(udata, m_floor)
        bts = compress_trajectory.(binned_trajectory)
        for bt in bts
            if !(bt in keys(num_obs))
                num_obs[bt] = 1
                num_cells[bt] = 0
            else
                ek = num_obs[bt]
                num_obs[bt] = ek + 1
            end

        end
        for bt in unique(bts)
            ek = num_cells[bt]
            num_cells[bt] = ek+ncells
        end
    end
    num_obs, num_cells
end

function get_poster_combinations(udata::UnityData)
    get_poster_combinations(udata.triggers)
end

function get_poster_combinations(triggers::Matrix{<:Integer})
    nt = size(triggers,1)
    combos = Vector{Tuple{Int64, Int64}}(undef, nt)
    correct = fill(false, nt)
    previous_poster = 0
    for i in 1:nt
        current_poster = triggers[i,1]
        current_poster -= 10
        combos[i] = (previous_poster, current_poster)
        correct[i] = (triggers[i,3] - current_poster) == 30
        if correct[i]
            # only update previous poster if the trial is correct
            previous_poster = current_poster
        end
    end
    combos, correct 
end

function get_poster_position(pos::NTuple{N,T}, mm::SimpleMesh) where T <: Real where N
    kn = KNearestSearch(mm, 1)
    midx = search(Meshes.Point(pos...), kn)
    first(midx)
end

"""
    get_confusion_map(udata::UnityData)

Return a spatial map of where the monkey ended up at the end of each trial.
"""
function get_confusion_map(udata::UnityData)
    nt = numtrials(udata)
    starting_poster = zeros(Int64, nt)
    goal_poster = zeros(Int64, nt)
    start_pos = Vector{Point2f}(undef, nt)
    end_pos = Vector{Point2f}(undef, nt)
    trial_outcome = Vector{Symbol}(undef, nt)
    for i in 1:nt
        if i > 1
            if udata.triggers[i-1,3] < 40
                starting_poster[i] = udata.triggers[i-1,1] - 10
            end
        end
        goal_poster[i] = udata.triggers[i,1] - 10
        tu, posx, posy,hd = get_trial(udata, i;trial_start=2)
        start_pos[i] = Point2f(posx[1], posy[1])
        end_pos[i] = Point2f(posx[end], posy[end])

        if udata.triggers[i,3] < 40
            trial_outcome[i] = :correct
        else
            trial_outcome[i] = :timeout
        end
    end
    starting_poster, goal_poster, start_pos, end_pos, trial_outcome
end

"""
    get_timeout_trajectories(udata::UnityData)

Extract trajectories and (start,goal) poster pair for each timeout trial 
in `udata`.
"""
function get_timeout_trajectories(udata::UnityData)
    nt = numtrials(udata)
    traj = Vector{Point2f}[]
    poster_pair = Tuple{Int64, Int64}[]
    for i in 1:nt
        if udata.triggers[i,3] > 40
            if i > 1
                start_poster = udata.triggers[i-1,1] - 10
            else
                start_poster = 0
            end
            goal_poster = udata.triggers[i,1] - 10
            push!(poster_pair, (start_poster, goal_poster))
            tu,posx,posy,hd = get_trial(udata,i;trial_start=2)
            push!(traj, Point2f.(zip(posx, posy)))
        end
    end
    traj, poster_pair
end

function get_timeout_trajectories(sessions::Vector{String})
    traj = Vector{Point2f}[]
    poster_pair = Tuple{Int64, Int64}[]
    for session in sessions
        udata = cd(session) do
            UnityData()
        end
        _traj, _poster_pair = get_timeout_trajectories(udata)
        append!(traj, _traj)
        append!(poster_pair, _poster_pair)
    end
    traj, poster_pair
end

function get_performance(session::String)
     udata = cd(session) do
        Hippocampus.UnityData()
    end
    perf = zeros(6)
    perf_path = zeros(6,6)
    nn_path = zeros(6,6)
    timeouts = zeros(6)
    for k in 1:6
        cidx = findall(udata.triggers[:,3].==30+k)
        # exclude repeat trials
        # that is trials preceded by an incorrect trial with the same poster
        cidx = filter(c->c==1 ? true : ((udata.triggers[c-1,3] .< 40)&&(udata.triggers[c-1,1]!=udata.triggers[c,1])), cidx)
        perf[k] = length(cidx)/sum(udata.triggers[:,1].==10+k)
        for cc in cidx
            if cc > 1
                kf = udata.triggers[cc-1,1] - 10
                perf_path[kf, k] += 1
            end
        end
        # TODO Separate into start end end poster
        timeouts[k] = sum(udata.triggers[:,3].==40+k)/sum(udata.triggers[:,1].==10+k)
    end
    #find total number of all transitions
    for ii in 2:Hippocampus.numtrials(udata)
        kf = udata.triggers[ii-1,1] - 10
        k = udata.triggers[ii,1] - 10
        nn_path[kf,k] += 1
    end
    perf_path ./= nn_path
    perf, timeouts, perf_path
end

function get_performance(;redo=false)
    fname = joinpath(@__DIR__,"..", "data","performance.jld2")
    if !redo && isfile(fname)
        perf,timeouts,perf_paths = JLD2.load(fname, "performance","timeouts","performance_per_path")
    else
        # for each session, get he performance
        # TODO: Filter repeat trials, i.e. trials in which the monkey failed and then repeated the same trial
        sessions = get_sessions()
        perf = zeros(6, length(sessions))
        perf_paths = zeros(6,6,length(sessions))
        timeouts = zeros(6, length(sessions))
        for (ii,session) in enumerate(sessions)
            perf[:,ii], timeouts[:,ii],perf_paths[:,:,ii] = get_performance(session)
        end
        JLD2.save(fname, Dict("performance"=>perf, "performance_per_path"=>perf_paths, "timeouts"=>timeouts, "sessions"=>sessions))
    end
    perf, timeouts, perf_paths
end

## plots
function plot_flat_maze_with_posters(;figsize=(350,350),kwargs...)
    with_theme(poster_theme) do
        fig = Figure(size=figsize)
        lg = GridLayout(fig[1,1])
        plot_flat_maze_with_posters!(lg;kwargs...)
        fig
    end
end

function plot_flat_maze_with_posters!(lg;start_point::Union{Nothing, Point2f}=nothing, end_point::Union{Nothing, Point2f}=nothing, indicate_north=true,_poster_pos=poster_pos, _poster_names=poster_names)
    images = Dict(k=>load(v) for (k,v) in poster_img)
    colors = [maze_colors[:yellow], #yellow
              maze_colors[:blue], #blue
              maze_colors[:red], #red
              maze_colors[:green] #geen
            ] 

    with_theme(poster_theme) do
        ax = Axis(lg[1,1],backgroundcolor=maze_colors[:floor],aspect=1.0)
        ax.xticksvisible = false
        ax.xticklabelsvisible = false
        ax.yticksvisible = false
        ax.yticklabelsvisible = false
        ax.topspinevisible = true
        ax.rightspinevisible = true

        limits!(ax, -12.5, 12.5, -12.5, 12.5)
        scatter!(ax, [Point2f(-5,5), Point2f(-5,-5), Point2f(5,5), Point2f(5,-5)], marker=Rect, markerspace=:data,color=colors, markersize=5)
        scatter!([Point2f(_poster_pos[k][1:2]...) for k in _poster_names],  marker=[images[k] for k in _poster_names], markersize=4, markerspace=:data)
        if start_point !== nothing
            scatter!(ax, start_point, marker=teardrop_shape(), markersize=20px, color=:red)
        end
        if end_point !== nothing
            scatter!(ax, end_point, marker=teardrop_shape(), markersize=20px, color=:orange)
        end
        if indicate_north
            arrows2d!(ax, Point2f(0.0, 10.0), Vec2f(0.0, 1.0), color=:black,lengthscale=2.0)
        end
        ax
    end
end

function permutation_test(func::Function, x1::AbstractVector{T}, x2::AbstractVector{T};rng=Random.default_rng(), nruns=1000) where T <: Real
    # seems kind of hackish; figure of the type returned by func
    rT = typeof(func(x1))
    if isempty(x1) || isempty(x2)
        return rT[], rT[]
    end
    idx1 = [1:length(x1);]
    idx2 = [1:length(x2);]
    x1s = similar(x1)
    x2s = similar(x2)
    q1 = zeros(rT,nruns)
    q2 = zeros(rT,nruns)
    for r in 1:nruns
        shuffle!(rng, idx2)
        for j in 1:length(x1)
            q = rand()
            if q < 0.5
                x1s[j] = x1[j]
            else
                k = mod(j-1, length(x2))+1
                x1s[j] = x2[idx2[k]]
            end
        end
        q1[r] = func(x1s)
        shuffle!(rng, idx1)
        for j in 1:length(x2)
            q = rand()
            if q < 0.5
                x2s[j] = x2[j]
            else
                k = mod(j-1, length(x1))+1
                x2s[j] = x1[idx1[k]]
            end
        end
        q2[r] = func(x2s)
    end
    q1, q2
end

function get_trajectories(udata)
    nt = numtrials(udata)
    trajectories = Dict{Tuple{Int64, Int64}, Vector{Vector{Tuple{Float64,Float64}}}}()
    prev_posterid = udata.triggers[1,1]  - 10
    # head direction at the start of the trial
    hd_init = Dict{Tuple{Int64, Int64}, Vector{Float64}}()
    # skip the first trial because we starting from a random waypoint (typically)
    for i in 2:nt
        # make sure both the current and the previous trial trial was correct
        if !(30 < udata.triggers[i,3] < 40) || !(30 < udata.triggers[i-1,3] < 40)
            prev_posterid = udata.triggers[i,1] - 10
            continue # skip these
        else
            posterid = udata.triggers[i,1] - 10
            kk = (prev_posterid, posterid)
            if !(kk in keys(trajectories))
                trajectories[kk] = Vector{Tuple{Float64, Float64}}[]
                hd_init[kk] = Float64[]
            end
            _,posx,posy,_ = get_trial(udata, i;trial_start=2)
            push!(trajectories[kk], [(px,py) for (px,py) in zip(posx,posy)])
            _,_,_,hd = get_trial(udata, i;trial_start=1)
            push!(hd_init[kk], first(hd)) 
        end
        prev_posterid = posterid
    end
    pairidx = filter(ij->ij[1]!=ij[2], [(i,j) for i in 1:6, j in 1:6])
    trajectories, pairidx, hd_init
end

function compare_optimal_trajectories(udata;nrefinements=0, kwargs...)
    lengths = Dict{Tuple{Int64, Int64},Vector{Float64}}()
    hd_init = Dict{Tuple{Int64, Int64},Vector{Float64}}()
    compare_optimal_trajectories!(lengths, hd_init, udata;nrefinements=nrefinements, kwargs...)
    lengths,hd_init 
end

function compare_optimal_trajectories!(lengths, hd_init, udata;nrefinements=0, kwargs...)
    traj,_,hd = get_trajectories(udata)
    # map to floor with resolution given by nrefinements
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=nrefinements))
    for (k,v) in traj
        if !(k in keys(lengths))
            lengths[k] = Float64[] 
            hd_init[k] = Float64[]
        end
        for (jj,tt) in enumerate(v)
            traj_idx,_ = compress_trajectory(mapto(m_floor, tt))
            traj_idx_opt,_ = trajectory(m_floor, traj_idx[1], traj_idx[end])
            length_true = sum(norm.(diff(centroid.(m_floor[traj_idx]))))
            length_opt = sum(norm.(diff(centroid.(m_floor[traj_idx_opt]))))
            push!(lengths[k], length_true/length_opt)
        end
        append!(hd_init[k], hd[k])
    end
    lengths, hd_init
end

function compare_optimal_trajectories(sessiondirs::Vector{String};kwargs...)
    lengths = Dict{Tuple{Int64, Int64},Vector{Float64}}()
    hd_init = Dict{Tuple{Int64, Int64},Vector{Float64}}()
    for sessiondir in sessiondirs
        udata = cd(sessiondir) do
            UnityData()
        end
        compare_optimal_trajectories!(lengths, hd_init, udata;kwargs...)
    end
    lengths, hd_init
end

function analyze_trajectory_length_vs_head_direction(trajectory_length::AbstractVector{<:Number}, head_direction::AbstractVector{<:Number})
    # find the head direction associated with the shortest (mean) trajectory length
    # 10 degrees bins
    hd_bins = range(0.0, stop=2π, step=2π/24)
    z = fill(NaN, length(hd_bins))
    θ = 0.0
    Δθ = 2π/24
    for i in 1:24
        jj = (θ .<= head_direction .< θ+Δθ)
        z[i] = sum(trajectory_length[jj])/sum(jj)
        θ += Δθ
    end
    z, hd_bins
end

## plots

function poster_image_axes!(lg, ax;kwargs...)
     markersize = get(kwargs, :markersize, 45)
    imgs = [load(Hippocampus.poster_img[nn]) for nn in Hippocampus.poster_names]
    # create dummy axes for the labels
    axl = Axis(lg[1,0])
    scatter!(axl, fill(0.0, 6), [1:6;], marker=imgs, markersize=markersize)
    axb = Axis(lg[2,1])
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
    axl.xlabelvisible = true
    axb.ylabel = "From"
    axb.ylabelvisible = true
    colgap!(lg, 1, 1)
    rowgap!(lg, 1, 1)
end

function plot_trajectory_lengths!(lg, udata::UnityData;kwargs...)
    lengths = compare_optimal_trajectories(udata;kwargs...)
    plot_trajectory_lengths!(lg, lengths;kwargs...)
end

function plot_trajectory_lengths!(lg, lengths::Dict{Tuple{Int64, Int64}, Vector{Float64}};kwargs...)
    markersize = get(kwargs, :markersize, 45)
    nl = length(lengths)
    Z = fill(NaN, 6,6)
    for (k,v) in lengths
        if (0 in k) || (k[1]==k[2])
            continue
        end
        # k[1] = from, k[2] = to
        Z[k[1], k[2]] = median(v)
    end
    ax = Axis(lg[1,1])
    ax.xlabelpadding = 0
    ax.ylabelpadding = 0
    h = heatmap!(ax,Z)
    cb = Colorbar(lg[1,2],h,label="Relative traj length")

    cb.alignmode = Mixed(right=0)
    imgs = [load(Hippocampus.poster_img[nn]) for nn in Hippocampus.poster_names]
    # create dummy axes for the labels
    axl = Axis(lg[1,0], halign=:right)
    scatter!(axl, fill(0.0, 6), [1:6;], marker=imgs, markersize=markersize)
    axb = Axis(lg[2,1])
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
    axl.xlabelvisible = true
    axb.ylabel = "From"
    axb.ylabelvisible = true
    colgap!(lg, 0, 0)
    colgap!(lg, 1, 0)
    rowgap!(lg, 1, 1)
end

function plot_trajectory_lengths(args...;kwargs...)
    with_theme(plot_theme) do
        fig = Figure()
        lg = GridLayout(fig[1,1]) 
        plot_trajectory_lengths!(lg, args...;kwargs...)
        fig
    end
end

function plot_trajectories!(lg, udata::UnityData;markersize=40)
    nt = numtrials(udata)
    trajectories = Dict{Tuple{Int64, Int64}, Vector{Vector{Tuple{Float64,Float64}}}}()
    prev_posterid = 0
    for i in 1:nt
        # make sure the trial was correct
        if !(30 < udata.triggers[i,3] < 40)
            posterid = 0
        else
            posterid = udata.triggers[i,1] - 10
            kk = (prev_posterid, posterid)
            if !(kk in keys(trajectories))
                trajectories[kk] = Vector{Tuple{Float64, Float64}}[]
            end
            tg,posx,posy,hd = get_trial(udata, i;trial_start=2)
            push!(trajectories[kk], [(px,py) for (px,py) in zip(posx,posy)])
        end
        prev_posterid = posterid
    end
    paridx = filter(ij->ij[1]!=ij[2], [(i,j) for i in 1:6, j in 1:6])
    # hard code 5 rows 6 columns
    _keys = collect(keys(trajectories))
    m_floor = floor_topology3() 
    #axes = [Axis(lg[i,j],aspect=1) for i in 1:5 for j in 1:6]
    #axes = [Axis(lg[i,j],aspect=1) for i in 1:6 for j in 1:6]
    #hidedecorations!.(axes)
    #hidespines!.(axes)
    sort!(_keys)
    for k in _keys
        if (0 in k) || (k[1]==k[2])
            continue
        end
        #ax = axes[findfirst(ij->ij==k, paridx)]
        ax = Axis(lg[6-k[1]+1, k[2]], aspect=1)
        hidedecorations!(ax)
        hidespines!(ax)
        viz!(ax, m_floor, color=:lightgray)
        for v in trajectories[k]
            lines!(ax, Point2f.(v),color=:black)
        end
        plot_pillars!(ax)
        scatter!(ax, Point2f.(first(trajectories[k])[[1,end]]), color=[:green,:red])
    end
    for i in 1:4
        rowgap!(lg, i, 5)
    end
    for i in 1:5
        colgap!(lg, i, 5)
    end
    imgs = [load(poster_img[nn]) for nn in Hippocampus.poster_names]
    for (ii, img) in enumerate(imgs)
        axb = Axis(lg[7,ii])
        axb.alignmode = Mixed(bottom=0)
        scatter!(axb, [1], [0.0], marker=img, markersize=markersize)
        hidedecorations!(axb)
        hidespines!(axb)
        axl = Axis(lg[6-ii+1, 0])
        axl.alignmode = Mixed(left=0)
        hidedecorations!(axl)
        hidespines!(axl)
        scatter!(axl, [1], [0.0], marker=img, markersize=markersize)
    end
    rowsize!(lg, 7, 1.3*markersize)
    colsize!(lg, 0, 1.3*markersize)
    colgap!(lg, 0, 0)
    rowgap!(lg, 6, 0)
end

function plot_trajectories(udata::UnityData)
    with_theme(plot_theme) do 
        fig = Figure()
        lg = GridLayout(fig[1,1])
        plot_trajectories!(lg, udata)
        fig
    end
end

function plot_trajectory_length_vs_head_direction(args...)
    with_theme(plot_theme) do
        fig = Figure()
        lg = GridLayout(fig[1,1])
        plot_trajectory_length_vs_head_direction!(lg, args...)
        fig
    end
end

function plot_trajectory_length_vs_head_direction!(lg, trajectory_length::Dict, head_direction::Dict)
    Z = fill(NaN, 6,6)  # assumes 6 posters
    pv_pos = Point2f[]
    for (k,v) in trajectory_length
        # convert from unity left-handed coordinate system to right-handed
        θ = mod.(-(head_direction[k].*π/180 .- π/2), 2π);
        aa = LinearRegressionUtils.llsq_stats([cos.(θ) sin.(θ)], v)
        Z[k[1],k[2]] = aa.r²
        if aa.pv < 0.01
            push!(pv_pos, Point2f(k[1], k[2]))
        end
    end
    fidx = findall(isfinite.(Z))
    @show length(pv_pos)  findmax(Z[fidx])
    ax = Axis(lg[1,1])
    h = heatmap!(ax, 1:6, 1:6, Z)
    Colorbar(lg[1,2], h, label="r²")
    text!(ax,pv_pos;text=fill("*", length(pv_pos)), color=:red, align=(:center, :center))
    poster_image_axes!(lg,ax)
end

function plot_trajectory_length_vs_head_direction!(lg, sessions::Vector{String};kwargs...)
    nrefinements = get(kwargs, :nrefinements, 2)
    lengths,hd_init = Hippocampus.compare_optimal_trajectories(sessions;nrefinements=nrefinements);
    plot_trajectory_length_vs_head_direction!(lg, lengths, hd_init)
end