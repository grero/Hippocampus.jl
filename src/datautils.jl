using Dates
using TimeZones
using Printf

mutable struct RunCounter
    level::Int64
end

function (lc::RunCounter)(fname::String)
    lm = lc.level > 0
    lc.level -= 1
    return lm > 0
end

struct LevelCounter
    origin::String
    idx::Int64
    depth::Int64
end

function LevelCounter(origin::String, d)
    idx = findfirst(DPHT.levels.==origin)
    LevelCounter(origin, idx, d)
end

function (lc::LevelCounter)(fname::String,cwd=pwd())
    ll = DPHT.level(cwd)
    idx = findfirst(DPHT.levels.==ll)
    d = lc.idx-idx
    return d <= lc.depth 
end

"""
    group_cells(celldirs::Vector{String})

Group cells by day and channel.
"""
function group_cells(celldirs::Vector{String})
    groups = Dict()
    for celldir in celldirs
        day = DPHT.get_level_name("day", celldir)
        channel = DPHT.get_level_name("channel", celldir)
        cell = DPHT.get_level_name("cell", celldir)
        pth = joinpath(day, channel, cell)
        if !(pth in keys(groups))
            groups[pth] = String[]
        end
        push!(groups[pth], celldir)
    end
    groups
end

function process_multi_session_cell(celldir::String)
    if occursin("session", celldir)
        return celldir # this is not a multi-session
    end
    daydir = DPHT.get_level_path("day", celldir)
    unity_eyelinkfile = joinpath(daydir,"session01","unityfile_eyelink_new.csv")
    target_link = joinpath(daydir,"unityfile_eyelink_new.csv")
    if isfile(unity_eyelinkfile) && !islink(target_link)
        symlink(unity_eyelinkfile, target_link)
    end
    # This is a bit weird
    dayname = DPHT.get_level_name("session", celldir)
    celldirs = glob(replace(celldir, dayname=>joinpath(dayname, "session??")))
    combined_dir = joinpath(daydir, "session_combined")
    if !isdir(combined_dir)
        mkdir(combined_dir)
    end
    for _celldir in celldirs
        sn = DPHT.get_level_name("session", _celldir)
        targetlink = replace(_celldir, sn=>"session_combined")
        if !isdir(targetlink)
            mkpath(targetlink)
        end
    end
    new_celldir = replace(celldir, dayname=>joinpath(dayname, "session_combined"))
    @assert isdir(new_celldir)
    new_celldir
end

"""
    parse_session(fname::String)

Parse full session name from behaviour unity files with format `session_x_DMYYYHHMM.txt`
"""
function parse_session(fname::String)
    parts = split(first(splitext(fname)), '_')
    ss = stat(fname)
    # everything in UTC
    ct = ZonedDateTime(unix2datetime(ss.ctime), tz"UTC")
    ct = astimezone(ct, localzone())
    y,m,d = yearmonthday(ct)
    ymd_str = "$d$m$y"
    if !occursin(ymd_str, fname)
        # assume that the year and the month is correct.
        # the day is whatever is before that
        my_str = "$m$y"
        if !occursin(my_str, fname)
            error("Inconsistent date $ymd_str for $fname")
        else
            idx = findfirst(my_str, parts[end])
            d = parse(Int64, parts[end][1:first(idx)-1])
        end
    end
    session_nr = parse(Int64, parts[2])
    daystr = @sprintf "%d%02d%02d" y m d
    sessionstr = @sprintf "session%02d" session_nr
    joinpath(daystr, sessionstr)
end

function create_session(fname::String;do_move=false)
    sessionpath = parse_session(fname)
    mkpath(sessionpath)
    if !do_move 
        cp(fname, joinpath(sessionpath, fname))
    else
        mv(fname, joinpath(sessionpath, fname))
    end
end

"""
    channel_map()

Map channel number to electrode row/column on the grid

Row 1 is anterior, column 1 is medial
"""
function channel_map()
    Dict{Int64,Tuple{Int64,Int64}}(2=>(1,2),
                                  3=>(1,3),
                                  6=>(1,6),
                                  8=>(2,2),
                                  9=>(2,3),
                                  10=>(2,4),
                                  11=>(2,5),
                                  12=>(2,6),
                                  15=>(3,1),
                                  16=>(3,2),
                                  17=>(3,3),
                                  18=>(3,4),
                                  19=>(3,5),
                                  20=>(3,6),
                                  21=>(3,7),
                                  22=>(3,8),
                                  23=>(4,1),
                                  24=>(4,2),
                                  25=>(4,3),
                                  26=>(4,4),
                                  27=>(4,5),
                                  28=>(4,6),
                                  29=>(4,7),
                                  30=>(4,8),
                                  31=>(5,1),
                                  32=>(5,2),
                                  33=>(5,3),
                                  34=>(5,4),
                                  35=>(5,5),
                                  36=>(5,6),
                                  37=>(5,7),
                                  38=>(5,8),
                                  39=>(6,1),
                                  40=>(6,2),
                                  41=>(6,3),
                                  42=>(6,4),
                                  43=>(6,5),
                                  44=>(6,6),
                                  45=>(6,7),
                                  46=>(6,8),
                                  47=>(7,1),
                                  48=>(7,2),
                                  49=>(7,3),
                                  51=>(7,5),
                                  53=>(7,7),
                                  54=>(7,8),
                                  55=>(8,1),
                                  56=>(8,2),
                                  57=>(8,3),
                                  58=>(8,4),
                                  59=>(8,5),
                                  60=>(8,6),
                                  61=>(8,7),
                                  62=>(8,8),
                                  63=>(9,1),
                                  64=>(9,2),
                                  65=>(9,3),
                                  67=>(9,5),
                                  69=>(9,7),
                                  70=>(9,8),
                                  71=>(10,1),
                                  72=>(10,2),
                                  73=>(10,3),
                                  74=>(10,4),
                                  75=>(10,5),
                                  76=>(10,6),
                                  77=>(10,7),
                                  78=>(10,8),
                                  79=>(11,1),
                                  80=>(11,2),
                                  82=>(11,4),
                                  84=>(11,6),
                                  85=>(11,7),
                                  86=>(11,8),
                                  87=>(12,1),
                                  88=>(12,2),
                                  89=>(12,3),
                                  90=>(12,4),
                                  91=>(12,5),
                                  92=>(12,6),
                                  93=>(12,7),
                                  94=>(12,8),
                                  95=>(13,1),
                                  96=>(13,2),
                                  97=>(13,3),
                                  98=>(13,4),
                                  99=>(13,5),
                                  100=>(13,6),
                                  101=>(13,7),
                                  102=>(13,8),
                                  103=>(14,1),
                                  104=>(14,2),
                                  105=>(14,3),
                                  106=>(14,4),
                                  107=>(14,5),
                                  108=>(14,6),
                                  109=>(14,7),
                                  110=>(14,8),
                                  112=>(15,2),
                                  113=>(15,3),
                                  114=>(15,4),
                                  115=>(15,5),
                                  116=>(15,6),
                                  117=>(15,7),
                                  118=>(15,8),
                                  119=>(16,2),
                                  120=>(16,3),
                                  121=>(16,4),
                                  122=>(16,5),
                                  123=>(16,6),
                                  )
end


# plots
function plot_electrode_grid!(lg;plot_theme=theme_minimal, channel_color::Union{Nothing, Dict{Int64,<:Real}}=nothing, show_xlabel=true, show_ylabel=true,  label="", kwargs...)
    g = channel_map()
    colormap = get(kwargs, :colormap, :viridis)
    if channel_color !== nothing
        color = [get(channel_color, g, 0.0) for g in keys(g)]
        #color[1 .<= color .< 5] .= 1.0
        #color[5 .<= color .< 10] .= 2.0
        #color[10 .<= color .< 15] .= 3.0
        #color[15 .<= color .< 20] .= 4.0
        #color[20 .<= color .< 25] .= 5.0
        #color[25 .<= color .< 30] .= 6.0
        #color[color .>= 30] .= 7.0
        alpha = fill(1.0, length(color))
        alpha[color.==0.0] .= 0.0
    else
        color = Cycled(1)
        alpha = 1
    end
    ax = Axis(lg[1,1], aspect=DataAspect())
    scatter!(ax, Ref(Point2f(0.0, 16.0)) .- Point2f.(reverse.(collect(values(g)))), color=color, colormap=colormap)
    if channel_color !== nothing
        Colorbar(lg[1,2], colorrange=extrema(color), label=label, ticksvisible=true, colormap=colormap)
    end
    if show_ylabel
        Label(lg[1,1,Left()], "← Posterior Anterior →", rotation=π/2, tellheight=false)
    end
    if show_xlabel
        Label(lg[1,1,Top()], "← Lateral Medial →", tellheight=false)
    end
    ax.xticklabelsvisible = false
    ax.xticksvisible = false
    ax.yticklabelsvisible = false
    ax.yticksvisible = false
    ax.bottomspinevisible = false
    ax.leftspinevisible = false
end

function plot_electrode_grid(;plot_theme=theme_minimal, channel_color::Union{Nothing, Dict{Int64,<:Real}}=nothing, kwargs...)
    with_theme(plot_theme()) do
        fig = Figure(size=(380,450))
        lg = GridLayout(fig[1,1])
        plot_electrode_grid!(lg; channel_color=channel_color, kwargs...)
        fig
    end
end