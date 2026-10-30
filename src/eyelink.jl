using Eyelink
using CSV
using Makie

function zerounless(::Type{Eyelink.Event};kwargs...)
    args = Any[]
    for k in fieldnames(Eyelink.Event)
        if k in keys(kwargs)
            push!(args, kwargs[k])
        else
            tt = fieldtype(Eyelink.Event, k)
            if tt <: Real
                push!(args, zero(tt))
            else
                if tt <: Symbol
                    push!(args, :none)
                elseif tt <: String
                    push!(args, "")
                else
                    push!(args, nothing)
                end
            end
        end
    end
    Eyelink.Event(args...)
end

struct EyelinkData
    triggers::Matrix{Union{Missing, Int64}}
    session_start::Vector{UInt64}
    timestamps::Matrix{Union{UInt64, Missing}}
    analogtime::Vector{UInt64}
    gazex::Matrix{Float32}
    gazey::Matrix{Float32}
    fixation_start::Vector{UInt64}
    fixation_end::Vector{UInt64}
    saccade_start_time::Vector{UInt64}
    saccade_end_time::Vector{UInt64}
    saccade_start_pos::Matrix{Float32}
    saccade_end_pos::Matrix{Float32}
    header::Dict
end

numtrials(x::EyelinkData) = size(x.triggers,1)

function Base.show(io::IO, x::EyelinkData)
    n = length(x.analogtime)
    m = length(x.saccade_start_time)
    nt = size(x.triggers,1)
    print(io, "Eyelink data with $n samples and $m saccade events over $(nt) trials")
end

DPHT.filename(::Type{EyelinkData}) = "eyelink.mat"
DPHT.level(::Type{EyelinkData}) = "day"

function DPHT.load(::Type{EyelinkData}, fname::String)
    qdata = MAT.matread(fname)
    if "metadata" in keys(qdata)
        meta = qdata["metadata"]
    end
    EyelinkData(qdata)
end

function DPHT.save(edata::EyelinkData)
    fname = DPHT.filename(EyelinkData)
    qdata = convert(Dict{String,Any}, edata)
    MAT.matwrite(fname, qdata)
end

function EyelinkData(qdata::Dict)
    args = Any[]
    midx = Int64[]
    for k in fieldnames(EyelinkData)
        tt = fieldtype(EyelinkData, k)
        qv = qdata[string(k)]
        if k == :session_start
            qv = get(qdata,string(k),UInt64[])
        else
            qv = qdata[string(k)]
        end
        if typeof(qv) == eltype(tt)
            qt = [qv]
        else
            qt = tt(qv)
        end
        push!(args, qt)
    end
    ee = EyelinkData(args...)
    if "missing_idx" in keys(qdata)
        midx = qdata["missing_idx"]
        ee.triggers[midx[:,1], midx[:,2]] .= missing
        ee.timestamps[midx[:,1], midx[:,2]] .= missing
    end
    ee
end

function EyelinkData(;do_save=true,redo=false,kwargs...)
    outfile = DPHT.filename(EyelinkData)
   
    if !redo && isfile("eyelink_patched.jld2")
        return load_jld2(EyelinkData, "eyelink_patched.jld2")
    end
    # TODO: Check whether we are in a session direction
    if DPHT.level() == "session"
        #figure out which session we are in
        sn = DPHT.get_level_name("session")
        sidx = parse(Int64,filter(isdigit, sn))
        edata = cd("..") do
            EyelinkData(;kwargs...)
        end
        edata = get_session(edata, sidx;kwargs...)
    else
         if !redo
            if  isfile(outfile)
                return DPHT.load(EyelinkData, outfile)
            end
        end

        # create the object
        edffiles = glob("*.edf")
        if isempty(edffiles)
            error("No EDF files found")
        end
        edata = EyelinkData(first(edffiles);kwargs...)
        if do_save
            DPHT.save(edata)
        end
    end
    edata
end

"""
    patch_eyelink_data(edata::EyelinkData, rp::RippleData)

Use the supplied Ripple file to patch up the eyelink data 
"""
function patch_eyelink_data(edata::EyelinkData, rp::RippleData)
    nt_edata = numtrials(edata)
    nt_rp = numtrials(rp)
    new_triggers = Matrix{Union{Missing, Int64}}(undef, size(rp.triggers)...)
    new_timestamps = Matrix{Union{Missing, UInt64}}(undef, size(rp.triggers)...)
    j = 1
    for i in 1:nt_rp
        rtriggers = rp.triggers[i,:]
        etriggers = edata.triggers[j,:]
        midx = ismissing.(etriggers)
        if any(midx)
            gidx = findall((!).(midx))
            _midx = first(findall(midx))
            # make sure the non-missing trigers are the same
            if etriggers[gidx] == rtriggers[gidx]
                if _midx > 1
                    Δt = rp.timestamps[i,_midx] - rp.timestamps[i,_midx-1]
                    new_trigger = edata.timestamps[j,_midx-1] + round(UInt64, Δt*1000)
                else
                    Δt = rp.timestamps[i,_midx+1] - rp.timestamps[i,_midx]
                    new_trigger = edata.timestamps[j,_midx+1] - round(UInt64, Δt*1000)
                end
                new_timestamps[i,:] .= edata.timestamps[j,:]
                new_triggers[i,:] .= edata.triggers[j,:]
                new_timestamps[i,_midx] = new_trigger
                new_triggers[i,_midx] = rtriggers[_midx]
            else
                @show etriggers rtriggers i j
                error("Mismatched triggers. Unable to repairt")
            end
            j += 1
        else
                #if (edata.triggers[j-1] == rp.triggers[i-1,:])&&(etriggers != rtriggers)
            if (etriggers == rtriggers)
                # a trial is missing; fill in with missing values
                # alread missing; just continue
                # just copy over
                new_timestamps[i,:] .= edata.timestamps[j,:]
                new_triggers[i,:] .= edata.triggers[j,:]
                j += 1
            end
        end
    end
    EyelinkData(new_triggers, edata.session_start, new_timestamps, edata.analogtime, 
                edata.gazex, edata.gazey, edata.fixation_start, edata.fixation_end,
                edata.saccade_start_time, edata.saccade_end_time, edata.saccade_start_pos,
                edata.saccade_end_pos, edata.header)
end

"""
    get_markers(messages::Vector{Eyelink.Event})

Extract trial markers from Eyelink message events.
"""
function get_markers(messages::Vector{Eyelink.Event};extras=nothing)
    triggers = Int64[]
    timestamps = UInt64[]
    session_start = UInt64[]
    for msg in messages
        if startswith(msg.message, "Start Trial") ||
        startswith(msg.message, "End Trial") ||
        startswith(msg.message, "Cue Offset") ||
        startswith(msg.message, "Timeout")
                trigger = parse(Int64, split(msg.message)[end])
                push!(triggers, trigger)
                push!(timestamps, msg.sttime)
        elseif startswith(msg.message, "Trigger")
            push!(session_start, msg.sttime)
        end
    end
    if extras !== nothing
        # try and slot in the markers here
        _timestamps = extras.Timestamps
        _messages = extras.Messages
        for (_t,_msg) in zip(_timestamps, _messages)
            trigger = parse(Int64, split(_msg)[end])    
            push!(triggers, trigger)
            push!(timestamps, _t)
        end
    end
    sidx = sortperm(timestamps)
    triggers[sidx], timestamps[sidx], session_start
end

function EyelinkData(fname::String;do_save=true, redo=false, process_extras=false, kvs...)
    eyelinkdata = Eyelink.load(fname)
    missing_data_file = "missingData_$(fname).csv"
    if process_extras && isfile(missing_data_file)
        ff = CSV.File(missing_data_file)
        @show ff
    else
        ff = nothing
    end
    header = Dict()
    #get gaze coordinates
    for ee in eyelinkdata.events
        if ee.eventtype == :messageevent
            if startswith(ee.message, "GAZE_COORDS")
                qs = split(ee.message)
                gaze_coords = parse.(Float64, qs[2:end])
                header["gaze_coords"] = gaze_coords
                break
            end
        end
    end
    # figure out which eye we are recording from
    min_gaze_value = minimum(eyelinkdata.samples.gx,dims=2)
    eye_recorded = fill(true,2)
    for k in [1,2]
        if all(min_gaze_value[k] == typemin(Int16))
            eye_recorded[k] = false
        end
    end
    header["eye_recorded"] = findall(eye_recorded)
    screen_height = header["gaze_coords"][4]
    # process fixation events
    fixations = filter(ee->ee.eventtype==:endfix, eyelinkdata.events)
    nfix = length(fixations)
    fixation_start = Vector{UInt64}(undef, nfix)
    fixation_end = Vector{UInt64}(undef, nfix)
    for (i,fixation) in enumerate(fixations)
        fixation_start[i] = fixation.sttime
        fixation_end[i] = fixation.entime
    end
    #process saccade events
    saccades = filter(ee->ee.eventtype==:endsacc, eyelinkdata.events)
    nsacc = length(saccades)
    saccade_start_time = Vector{UInt64}(undef, nsacc)
    saccade_end_time = Vector{UInt64}(undef, nsacc)
    saccade_start_pos = Matrix{Float32}(undef, 2, nsacc)
    saccade_end_pos = Matrix{Float32}(undef, 2, nsacc)

    for (i,saccade) in enumerate(saccades)
        saccade_start_time[i] = saccade.sttime
        saccade_end_time[i] = saccade.entime
        saccade_start_pos[:,i] = [saccade.gstx, screen_height-saccade.gsty]
        saccade_end_pos[:,i] = [saccade.genx, screen_height-saccade.geny]
    end

    # get the messages
    messages = filter(ee->ee.eventtype==:messageevent, eyelinkdata.events)

    triggers, timestamps,session_start = get_markers(messages;extras=ff)
    if length(session_start) > 1
        # multi-session; extract each sesssion to a different file
    end
    trial_markers, trial_timestamps = reshape_triggers(triggers, timestamps;kvs...)
    qdata = Dict{String,Any}()
    merge!(qdata, Dict("triggers"=>trial_markers, "session_start"=>session_start, "timestamps"=>trial_timestamps, "analogtime"=>eyelinkdata.samples.time,
            "gazex"=>eyelinkdata.samples.gx,"gazey"=>screen_height .- eyelinkdata.samples.gy, "fixation_start"=>fixation_start,
            "fixation_end"=>fixation_end, "saccade_start_time"=>saccade_start_time,
            "saccade_end_time"=>saccade_end_time, "saccade_start_pos"=>saccade_start_pos, "saccade_end_pos"=>saccade_end_pos))
    qdata["header"] = header
    EyelinkData(qdata)
end

"""
    get_session_data(edata::EyelinkData, idx::Integer)

Extract single session data
"""
function get_session(edata::EyelinkData, idx::Integer;kwargs...)
    session_start = edata.session_start[idx]
    if idx < length(edata.session_start)
        session_end = edata.session_start[idx+1]
    else
        session_end = typemax(UInt64)
    end
    analogidx = session_start .<= edata.analogtime .< session_end
    analogtime = edata.analogtime[analogidx]
    gazex = edata.gazex[:,analogidx]
    gazey = edata.gazey[:,analogidx]
    trialidx = session_start .<= edata.timestamps[:,1] .< session_end
    timestamps = edata.timestamps[trialidx,:]
    triggers = edata.triggers[trialidx,:]
    saccade_idx = session_start .<= edata.saccade_start_time .< session_end
    saccade_start_time = edata.saccade_start_time[saccade_idx]
    saccade_end_time = edata.saccade_end_time[saccade_idx]
    saccade_start_pos = edata.saccade_start_pos[:,saccade_idx]
    saccade_end_pos = edata.saccade_end_pos[:,saccade_idx]
    fixation_idx = session_start .<= edata.fixation_start .< session_end
    fixation_start = edata.fixation_start[fixation_idx]
    fixation_end = edata.fixation_end[fixation_idx]
    EyelinkData(triggers, [session_start], timestamps, analogtime, gazex, gazey,fixation_start, fixation_end,
                saccade_start_time, saccade_end_time, saccade_start_pos, saccade_end_pos, edata.header)
end

function Base.convert(::Type{Dict{String, Any}}, edata::EyelinkData)
    qdata = Dict{String,Any}()
    # take care of the missing values
    midx = (!ismissing).(edata.triggers)
    triggers = zeros(Int64, size(edata.triggers)...)
    triggers[midx] = edata.triggers[midx]
    timestamps = zeros(UInt64, size(edata.timestamps)...)
    timestamps[midx] = edata.timestamps[midx]
    qdata["triggers"] = triggers
    qdata["session_start"] = edata.session_start
    qdata["timestamps"] = timestamps
    _midx = findall((!).(midx))
    qdata["missing_idx"] = [[_ii.I[1] for _ii in _midx] [_ii.I[2] for _ii in _midx]]
    @show qdata["missing_idx"]
    qdata["analogtime"] = edata.analogtime
    qdata["gazex"] = edata.gazex
    qdata["gazey"] = edata.gazey
    qdata["fixation_start"] = edata.fixation_start
    qdata["fixation_end"] = edata.fixation_end
    qdata["saccade_start_time"] = edata.saccade_start_time
    qdata["saccade_end_time"] = edata.saccade_end_time
    qdata["saccade_start_pos"] = edata.saccade_start_pos
    qdata["saccade_end_pos"] = edata.saccade_end_pos
    qdata["header"] = edata.header
    meta = Dict{String,Any}()
    tag!(meta;storepatch=true)
    qdata["metadata"] = meta
    qdata
end

function get_trial(edata::EyelinkData, i;trial_start=1,flip_y=false)
    if ismissing(edata.timestamps[i,trial_start]) || ismissing(edata.timestamps[i,3])
        error("Trial $i contains missing data")
    end
    idx0 = searchsortedfirst(edata.analogtime, edata.timestamps[i,trial_start])
    idx1 = searchsortedfirst(edata.analogtime, edata.timestamps[i,3])
    trial_time = edata.analogtime[idx0:idx1]
    er = edata.header["eye_recorded"]

    fixation_mask = fill(false, idx1-idx0+1)
    for i in 1:length(edata.fixation_start)
        fix_start = edata.fixation_start[i]
        fix_end = edata.fixation_end[i]
        fidx0 = searchsortedfirst(trial_time, fix_start)
        fidx1 = searchsortedfirst(trial_time, fix_end)
        fidx1 = min(fidx1, length(trial_time))
        fixation_mask[fidx0:fidx1] .= true
        if fidx1 >= length(trial_time)
            break
        end
    end
    gx = edata.gazex[er,idx0:idx1]
    gx[gx.==1.0f8] .= NaN32
    gy = edata.gazey[er,idx0:idx1]
    gy[gy.==1.0f8] .= NaN32
    if flip_y
        gy = edata.header["gaze_coords"][end] .- gy
    end
    (trial_time .- edata.timestamps[i,trial_start])/1000.0, gx, gy,fixation_mask
end

function Makie.convert_arguments(::Type{<:AbstractPlot}, x::EyelinkData)
    gx = x.gazex[1,:]
    gy = x.gazey[1,:]
    idx = findall((abs.(gx) .>= 32768).|(abs.(gy) .>= 32768))
    gx[idx] .= NaN
    gy[idx] .= NaN
    [PlotSpec(Lines, x.analogtime, gx),
    PlotSpec(Lines, x.analogtime, gy)]
end

function Makie.convert_arguments(::Type{<:AbstractPlot}, x::EyelinkData, trial::Trial)
    t,gx,gy = get_trial(x, trial.i)
    idx = findall((abs.(gx[1,:]) .>= 32768).|(abs.(gy[1,:]) .>= 32768))
    gx[1,idx] .= NaN
    gy[1,idx] .= NaN
    PlotSpec(Lines, gx[1,:], gy[1,:])
end

function visualize!(lscene, edata::EyelinkData;trial::Observable{Trial}=Observable(Trial(1)),current_time::Observable{Float64}=Observable(0.0),kwargs...)

    edata_trial = lift(trial) do _trial
        te, gx, gy,fixmask = get_trial(edata, _trial.i)
    end
    cam = Makie.camera(lscene.scene)
    # set the limits
    x0,y0,x1,y1 = edata.header["gaze_coords"]
    Δx = x1-x0+1
    Δy = y1-y0+1
    #xlims!(ax, x0,x1)
    #ylims!(ax, y0,y1)
    #ax.xgridvisible = false
    #ax.ygridvisible = false
    gaze_pos = Observable([Point3f(NaN)])
    current_j = 1
    onany(edata_trial, current_time, cam.projectionview) do _edt, ct, proj
        te = _edt[1]
        tef = (te .- te[1])/1000.0
        j = searchsortedfirst(tef, ct)
        if 0 < j <= length(tef)
            inv_pv = inv(proj)
            j0 = min(j,current_j)
            j1 = max(j, current_j)
            # project to the cameras near clip, i.e. z=0.0
            gaze = permutedims([_edt[2][:]./Δx _edt[3][:]./Δy fill(0.0, length(_edt[2]))])
            gaze_pos[] = map(eachcol(gaze[:,j0:j1])) do gg
                p = inv_pv*to_ndim(Point4f, Point3f(gg), 1.0)
                Point3f(p[Makie.Vec(1,2,3)]/p[4])
            end
            current_j = j
        end
    end
    scatter!(lscene, gaze_pos;color=:red)
end
