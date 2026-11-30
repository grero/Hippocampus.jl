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
        @show my_str
        if !occursin(my_str, fname)
            error("Inconsistent date $ymd_str for $fname")
        else
            idx = findfirst(my_str, parts[end])
            d = parse(Int64, parts[end][1:first(idx)-1])
            @show idx d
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