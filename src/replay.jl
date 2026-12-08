using MAT
using CSV
using DataFrames
using Makie
using ProgressMeter
using Meshes
using CRC32c

abstract type AbstractViewMap <: AbstractMap end
struct DummyCam
    pos::Point3f
    dir::Vec3f
    fov::Float32
    z_near::Float32
    frustrum_ratio::Float32
end

function DummyCam(pos::Point3f, θ::Float32, ϕ::Float32, fov::Float32, z_near::Float32, frustrum_ratio::Float32)
    v = Vec3(cos(ϕ)*sin(θ), sin(ϕ)*sin(θ), cos(θ))
    DummyCam(pos, v,fov, z_near, frustrum_ratio)
end


function raytrace(xbins::AbstractArray{T}, ybins::AbstractArray{T}, idx, cam ,mm) where T <: Real
    Z = zeros(T, 3, length(idx))
    for (j,ii) in enumerate(idx)
        Z[:,j] .= raytrace(xbins[ii.I[1]], ybins[ii.I[2]], cam, mm)
    end
    Z
end

function raytrace(X::Matrix{T}, cam, mm) where T <: Real
    Z = zeros(T, 3, size(X,2))
    raytrace!(Z, X, cam, mm)
end

function raytrace!(Z::Array{T,3}, X::Matrix{T}, cam, mm) where T <: Real
    for i in axes(X,2)
        Z[:,i] .= raytrace(X[1,i], X[2,i], cam, mm)
    end
    Z
end

"""
Trace a ray from position `x,y` through the camera with focal length `focal_length` until it
impacts something in the arena
"""
function raytrace(x::T, y::T, cam::DummyCam,mm::MazeModel) where T <: Real
    # TODO: It looks like the raytracing function in Unity just uses the viewport. In other words,
    # what the camera 'sees' is a normalized coordinate system (not the physical sensor.)
    # find the angle of the point
    # height of frustrum at near clip
    # Unity is also using the far instead of the near plane, setting the far plane at 25 units
    fovr = cam.fov
    fwidth = tan(fovr/2)*cam.z_near
    fheight = fwidth/cam.frustrum_ratio
    # is the normalized plane from -1 to 1?
    xc = x*fwidth
    yc = y*fheight
    # flip x since x-values left-of-center should be associated with a positive angle
    θ = atan(xc, cam.z_near)
    θc = atan(cam.dir[2],cam.dir[1])
    ϕc = atan(cam.dir[3], sqrt(cam.dir[2]^2 + cam.dir[1]^2))
    θ += θc
    # TODO: Assumes no camera elevation angle
    ϕ = atan(yc,cam.z_near) 
    ϕ += ϕc
    v = [cos(θ)*cos(ϕ), sin(θ)*cos(ϕ), sin(ϕ)]
    # alternatively
    #b = [cam.dir nullspace(permutedims(cam.dir))]
    #v = xc*b[:,2] + yc*b[:,3]
    #v = v + cam.dir
    # re-normalize
    #v = v./norm(v)
    
    dl = 0.001
    (xp,yp,zp) = cam.pos
    while true
        dx,dy,dz = dl*v 
        xp += dx
        yp += dy 
        zp += dz 
        if impacts([xp,yp,zp], mm)
            xp -= dx
            yp -= dy
            zp -= dz
            break
        end
    end
    xp,yp,zp
end

function projecto(cam::DummyCam, pos::AbstractVector{T}) where T <: Real
    fwidth = tan(cam.fov/2)*cam.z_near
    fheight = fwidth/cam.frustrum_ratio
    # project along camera axis
    # TODO: Not clear which is which of these axes
    b = [cam.dir nullspace(permutedims(cam.dir))]
    pos_p = b'*(pos-cam.pos)
    xh = (pos_p[2]*cam.z_near/pos_p[1])/fwidth
    yh = (pos_p[3]*cam.z_near/(sqrt(pos_p[1]^2+pos_p[2]^2)))/fheight
    xh,yh
end

struct GazeOnMaze
    time::Vector{Vector{Float64}}
    gaze::Vector{Matrix{Float64}}
    fixation::Vector{Vector{Bool}}
    triggers::Matrix{Int64}
    timestamps::Matrix{Float64}
    header::Dict
end

numtrials(gdata::GazeOnMaze) = length(gdata.gaze)

DPHT.filename(::Type{GazeOnMaze}) = "maze_raytrace.mat"
DPHT.level(::Type{GazeOnMaze}) = "session"

function get_trial(gdata::GazeOnMaze, i;trial_start=1)
    tg = gdata.time[i]
    gg = gdata.gaze[i]
    fm = gdata.fixation[i]
    tg,gg,fm
end

# TODO: Make sure that this actually works
function GazeOnMaze(;do_save=true, redo=false)
    fname = DPHT.filename(GazeOnMaze)
    if !redo && isfile(fname)
        qdata = MAT.matread(fname)
        args = Any[]
        for k in fieldnames(GazeOnMaze)
            push!(args, qdata[string(k)])
        end
        gdata = GazeOnMaze(args...)
    else
        edata = cd(DPHT.process_level(EyelinkData)) do
            EyelinkData()
        end
        udata = cd(DPHT.process_level(UnityData)) do
            UnityData()
        end
        gdata = GazeOnMaze(edata, udata)
        if do_save
            DPHT.save(gdata)
        end
    end
    gdata
end

function DPHT.save(gdata::T;append_tag=true) where T
    fname = DPHT.filename(T)
    qdata = Dict{String,Any}()
    metadata = Dict{String,Any}() 
    if append_tag
        tag!(metadata, storepatch=true)
    end
    for k in fieldnames(T)
        v = getfield(gdata, k)
        qdata[string(k)] = v
    end
    qdata["meta"] = metadata
    MAT.matwrite(fname, qdata)
end

function save_jld2(gdata::T,fname=DPHT.filename(T), ;append_tag=true, kwargs...) where T
    if SimpleMesh in fieldtypes(T)
        # this is a bit hacky, needed because SimpleMesh does not save cleanly
        qdata = Dict()
        for k in fieldnames(T)
            if fieldtype(T, k) <: SimpleMesh
                continue
            end
            v = getfield(gdata, k)
            qdata[k] = v
        end
    else
        qdata = gdata
    end
    fname = replace(fname, ".mat"=>".jld2")
    metadata = Dict{String,Any}() 
    if append_tag
        tag!(metadata, storepatch=true)
    end
    JLD2.save(fname, Dict("data"=>qdata, "meta"=>metadata, "args"=>Dict(kwargs)))
end

function load_jld2(::Type{T},fname=DPHT.filename(T)) where T
    fname = replace(fname, ".mat"=>".jld2")
    meta,data = JLD2.load(fname, "meta","data")
    ft = fieldtypes(T)
    if SimpleMesh in ft 
        midx = findfirst(ft.==SimpleMesh)
        args = Any[]
        for k in fieldnames(T)
            if fieldtype(T, k) <: SimpleMesh
                continue
            end
            v = data[k]
            push!(args, v)
        end
        #hackis
        if T <: SpatialMapNew
            mm = Shadow("xy")(floor_topology3())
        else
            mm = get_maze_mesh()
        end
        insert!(args, midx, mm)
        mdata = T(args...)
    else
        mdata = data
    end
    mdata
end

function DPHT.load(::Type{T}) where T
    fname = DPHT.filename(T)
    fname_jld2 = replace(fname ,".mat"=>".jld2")
    if isfile(fname_jld2)
        return load_jld2(T)
    end
    qdata = MAT.matread(fname)
    metadata = qdata["meta"]
    args = Any[]
    for k in fieldnames(T)
        push!(args, qdata[string(k)])
    end
    T(args...)
end

"""
Convert `x` from pixel coordinates to sensor coordinates
"""
function scale_to_camera(x, sensor_width, screen_width)
    x = sensor_width*(x -0.5*screen_width)/screen_width
end

"""
Trace a ray from position `x,y` through the camera with focal length `focal_length` until it
impacts something in the arena
"""
function raytrace(x, y, pos,direction, fov, near_clip=0.3;camera_height=1.85,frustrum_ratio=1.78)
    # TODO: It looks like the raytracing function in Unity just uses the viewport. In other words,
    # what the camera 'sees' is a normalized coordinate system (not the physical sensor.)
    # find the angle of the point
    # height of frustrum at near clip
    # Unity is also using the far instead of the near plane, setting the far plane at 25 units
    fovr = π*fov/180
    fheight = 2*tan(fovr/2)*near_clip
    fwidth = fheight*frustrum_ratio
    # is the normalized plane from -1 to 1?
    xc = x*fwidth
    yc = y*fheight
    # flip x since x-values left-of-center should be associated with a positive angle
    θ = atan(xc, near_clip)
    ϕ = atan(yc,near_clip) 
    θ += direction
    # now cast along the line (θ,ϕ)

    dl = 0.01
    xp,yp,zp = (pos[1], pos[2],camera_height)
    sθ = sin(θ)
    cθ = cos(θ)
    sϕ = sin(ϕ)
    while true
        dx,dy,dz = (dl*sθ, dl*cθ,dl*sϕ)
        xp += dx
        yp += dy 
        zp += dz 
        if impacts([xp,yp,zp])
            xp -= dx
            yp -= dy
            zp -= dz
            break
        end
    end
    xp,yp,zp
end


# TODO: Map a view field onto the scene. Basically, a view field would just be a 2D field on the field
# of vision. To map this back onto real space, you need to know where you are. This is the basics

"""
Construct GazeMaze from eyelinkata and raytrace data from Unity
"""
function GazeOnMaze(edata::EyelinkData, raytracedata::DataFrame)
    # get the trial triggers in raytrace time
    triggers = edata.triggers
    time_raytrace = raytracedata.Column2[:]
    gaze_pos = [raytracedata.Column10 raytracedata.Column12 raytracedata.Column11]
    gaze_pos[ismissing.(gaze_pos)] .= NaN
    gaze_pos = something.(gaze_pos)
    Δt = Float64(time_raytrace[1]) - edata.timestamps[1,1]
    new_timestamps = edata.timestamps .+ Δt
    nt = size(edata.triggers,1)
    gaze = Vector{Matrix{Float64}}(undef, nt)
    gtime = Vector{Vector{Float64}}(undef,nt) 
    fixation = Vector{Vector{Bool}}(undef, nt)
    for i in 1:nt
        idx0 = searchsortedfirst(time_raytrace, new_timestamps[i,1])
        idx1 = searchsortedlast(time_raytrace, new_timestamps[i,3])
        gaze[i] = permutedims(gaze_pos[idx0:idx1,:])
        # convert back to eyelink time
        gtime[i] = time_raytrace[idx0:idx1] .- time_raytrace[idx0] .+ edata.timestamps[1,1]
        gtime[i] = (gtime[i] .- gtime[i][1])/1000.0 # convert to seconds
        # TODO: Actually set this
        fixation[i] = fill(false, idx1-idx0+1)
    end
    GazeOnMaze(gtime,gaze,fixation,triggers,edata.timestamps,Dict())
end

"""
Return the 3D eye position on objects in the maze
"""
function GazeOnMaze(edata::EyelinkData, udata::UnityData)
    # we an only align edata and udata using events, so we need to operate on trials
    # the most compact representation
    # TODO: This probably only works for the first session
    nt = size(udata.triggers,1)
    gaze = Vector{Matrix{Float64}}(undef, nt)
    gtime = Vector{Vector{Float64}}(undef,nt)
    fixation = Vector{Vector{Bool}}(undef, nt)
    screen_width = edata.header["gaze_coords"][3] - edata.header["gaze_coords"][1]
    screen_height = edata.header["gaze_coords"][4] - edata.header["gaze_coords"][2]
    gx0, gy0, gxm, gym = edata.header["gaze_coords"]
    # find center of screen
    gx0 = (gxm-gx0)/2
    gy0 = (gym-gy0)/2
    prog = Progress(nt,desc="Raytracing...")
    for i in 1:nt
        # get the time index of the eyelink data triggers
        _t_e,gx,gy,fixation[i] = get_trial(edata, i)

        # Unity camera sensor size: (36,24)
        t_u,posx,posy,dir = get_trial(udata,i)

        # use the same reference
        # convert eyelink time to seconds
        t_e = (_t_e .- _t_e[1])/1000.0
        t_u .= t_u .- t_u[1]

        _gaze = fill(0.0, 3,length(t_e))
        gtime[i] = t_e
        for (j,t) in enumerate(t_e)
            tidx = searchsortedlast(t_u,t)
            outofbounds = false
            if gx[j] < 0.0 || gx[j] > screen_width
               _gaze[1,j] = NaN
               outofbounds = true
            end
            if gy[j] < 0.0 || gy[j] > screen_width
               _gaze[2,j] = NaN
               outofbounds=true
            end
            if !outofbounds
                #x = scale_to_camera(gx[j]-gx0, 36.0, screen_width)
                #y = scale_to_camera(gy[j]-gy0, 24.0, screen_height)
                # scale to viewport coordinates
                x = (gx[j] - gx0)/screen_width
                y = (gy[j] - gy0)/screen_height
                _gaze[:,j] .= raytrace(x,y,[posx[tidx],posy[tidx]],π*dir[tidx]/180,60.0, 0.3)
            end
        end
        gaze[i] = _gaze
        next!(prog)
    end
    GazeOnMaze(gtime,gaze,fixation, edata.triggers, edata.timestamps, Dict("focal_length"=>50.0,"camera_height"=>2.5))
end

function Makie.convert_arguments(::Type{<:AbstractPlot}, gdata::GazeOnMaze)
    # 3D scatter plot of all positions
    nn = sum([size(g,2) for g in gdata.gaze])
    gaze = Vector{Point3f}(undef, nn)
    offset = 0
    for (ii,gaze) in enumerate(gdata.gaze)
        n = size(gaze,2)
        gaze[offset+1:offset+n] = Point3f.(eachcol(gaze))
        offset += n
    end
    ax3 = S.Axis3(plots=[S.Scatter(gaze)])
    # TODO: Use the "exploded view here", that is indicate the pillars, as well as the floor
    # and ceiling
    S.GridLayout(ax3)
end

function visualize!(lscene, gdata::GazeOnMaze;trial::Observable{Trial}=Observable(Trial(1)), current_time::Observable{Float64}=Observable(0.0),fixation_only=true, kwargs...)
    nt = numtrials(gdata)
    current_gaze = Observable([Point3f(NaN)])
    gdata_trial = lift(trial) do _trial
        if 0 < _trial.i <= nt
            tg = gdata.time[_trial.i]
            return tg, gdata.gaze[_trial.i],gdata.fixation[_trial.i]
        else
            return Float64[], fill(0.0, 3, 0), Bool[]
        end
    end

    current_j = 1
    onany(gdata_trial, current_time) do _gdt, _ct
        tg = _gdt[1] 
        gaze = _gdt[2]
        if fixation_only
            fixmask = _gdt[3]
        else
            fixmask = fill(true, length(tg))
        end
        j = searchsortedfirst(tg, _ct) 
        if 0 < j <= length(fixmask)
            _current_j = current_j
            current_j = j
            j0 = min(_current_j, j)
            j1 = max(_current_j, j)
            _fixmask = fixmask[j0:j1]
            current_gaze[] = Point3f.(eachcol(gaze[:,j0:j1][:,_fixmask]))
        else
            current_gaze[] = [Point3f(NaN)]
        end
    end

    scatter!(lscene, current_gaze, color=RGB(0.8, 0.8, 0.8))
end

struct UnityRaytraceData
    analogtime::Vector{UInt64}
    positions::Matrix{Float32}
    directions::Vector{Float32}
    triggers::Matrix{Union{UInt64,Missing}}
    rawgaze::Vector{Matrix{Float64}}
    gaze::Vector{Matrix{Float64}}
    position::Vector{Matrix{Float64}}
    head_direction::Vector{Vector{Float64}}
    timestamps::Vector{Vector{Float64}}
    fixated_object::Vector{Vector{String}}
    fixating::Vector{Vector{Bool}}
    unityfile::String
end

function Base.show(io::IO, qdata::UnityRaytraceData)
    nt = numtrials(qdata)
    write(io, "UnityRaytraceData with $nt trials")
end
 
function UnityRaytraceData(analogtime, positions, direction, gaze::Vector{Vector{Matrix{Float64}}}, position, head_direction, timestamps,fixated_object,fixating)
    nt = length(gaze)
    triggers = fill(typemax(UInt64), nt, 3)
    UnityRaytraceData(analogtime, positions, direction, triggers, gaze, position, head_direction, timestamps, fixated_object, fixating, "unityfile_eyelink.csv")
end
"""
    get_gaze(X::UnityRaytraceData)

Return a matrix of all gaze positons concatenated
"""
function get_gaze(X::UnityRaytraceData;only_fixations=true)
    nn = div.(length.(X.gaze),3)
    nt = sum(nn)
    Y = zeros(Float64, 3, nt)
    w = zeros(Float64, nt)
    offset = 0
    for (_fix,_gaze,tt) in zip(X.fixating, X.gaze, X.timestamps)
        if only_fixations
            fidx = _fix
        else
            fidx = fill(true, size(_gaze,2))
        end
        Δt = diff(tt)
        push!(Δt, mean(Δt))
        nf = sum(fidx)
        Y[:,offset+1:offset+nf] .= _gaze[:,fidx]
        w[offset+1:offset+nf] .= Δt[fidx]
        offset += nf
    end
    Y[:,1:offset], w[1:offset]
end


"""
    match_trajectories(gaze1::Matrix{<:Real}, gaze2::Matrix{<:Real})

Find the starting point of the trajectories represented by `gaze1` in the larger trajectory `gaze2`

"""
function match_trajectories(gaze1::Matrix{<:Real}, gaze2::Matrix{<:Real})
    n1 = size(gaze1,2)
    n2 = size(gaze2,2)
    if n1 > n2
        return match_trajectories(gaze2, gaze1)
    end
    d = Inf
    idx = 0
    for k in 1:(n2-n1+1)
        _d = mean(sqrt.(sum(abs2, gaze1 .- gaze2[:,k:k+n1-1],dims=1)))
        if _d < d
            d = _d
            idx = k
        end
    end
    return d, idx
end

function match_trajectories(gaze1::Matrix{<:Real}, gaze2::Matrix{<:Real},m::Integer,dmin=sqrt(eps(Float32)))
    n1 = size(gaze1,2)
    d = Inf
    idx = 0
    k0 = 0
    for k in 1:m:(n1-m+1)
        _d,_idx = match_trajectories(gaze1[:,k:k+m-1], gaze2)
        if _d <= dmin 
            d = _d
            idx = _idx
            k0 = k
            break
        end
    end
    d,idx,k0
end

function process_kwargs(::Type{UnityRaytraceData},h=zero(UInt32);raytrace_fname="unityfile_eyelink_new.csv", kwargs...)
    if raytrace_fname != "unityfile_eyelink_new.csv"
        h = circ32c(string(:raytrace_fname=>raytrace_fname),h)
    end
    h
end

"""
    UnityRaytraceData(;do_save=true, redo=fname->false,append_tag=true, raytrace_fname="unityfile_eyelink_new.csv", extradir::String="",fix_eyelink=false, apply_fix=false, kwargs...)

Process the ray cast data in `raytrace_fname`and use an eyelink .edf file discovered in the same directory
to break the positions and estimated gaze locations into trials.
"""
function UnityRaytraceData(;do_save=true, redo=fname->false,append_tag=true, raytrace_fname="unityfile_eyelink_new.csv", extradir::String="",fix_eyelink=false, apply_fix=false, kwargs...)
    fname = DPHT.filename(UnityRaytraceData)
    do_compute = true 
    if !redo(fname) && isfile(fname)
        t1 = time()
        qdata = DPHT.load(UnityRaytraceData)
        if typeof(qdata) <: JLD2.ReconstructedMutable
            do_compute = true
        else
            t2 = time()-t1
            @debug "Time" t2
            if !isfile(replace(fname, ".mat"=>".jld2"))
                save_jld2(ut)
            end
            do_compute = false
            return qdata
        end
    end
    if do_compute
        do_compute = false
        if DPHT.level() == "session" && !isfile(raytrace_fname)
            println("In session")
            sidx = parse(Int64, filter(isdigit, DPHT.get_level_name("session")))
            # we need the unity data to figure out how which session we are in, based on the number of trials
            udata = UnityData()
            qdata,edata = cd("..") do 
                edata = EyelinkData(;kwargs...)
                qdata = UnityRaytraceData(;do_save=do_save, redo=redo, raytrace_fname=raytrace_fname)
                qdata, edata
            end
            @assert numtrials(qdata) == numtrials(edata)
            sidx = 1
            done = false
            while !done
                qdata_session = get_session(qdata, edata, sidx)
                if numtrials(qdata_session) == numtrials(udata)
                    qdata = qdata_session
                    done = true
                end
                sidx += 1
            end
            if do_save
                save_jld2(qdata;append_tag=append_tag)
            end
        else
            if !redo(fname) && isfile(fname)
                t1 = time()
                qdata = DPHT.load(UnityRaytraceData)
                 if typeof(qdata) <: JLD2.ReconstructedMutable
                    do_compute = true
                 else
                    t2 = time()-t1
                    @debug "Time" t2
                    if !isfile(replace(fname, ".mat"=>".jld2"))
                        save_jld2(ut)
                    end
                    do_compute = false
                    return qdata
                end
            else
                do_compute = true
            end
            if do_compute
                #@show get(kwargs, :perform_fix, false)
                edata = cd(DPHT.process_level("session")) do
                    EyelinkData(;kwargs...)
                end
                println("Number of eyelink trials: $(numtrials(edata))")
                if !isempty(extradir)
                    raytrace_fname = joinpath(extradir, raytrace_fname)
                end
                if !ispath(raytrace_fname) && !islink(raytrace_fname)
                    raytrace_fname = joinpath("backup-day-level-dependencies", raytrace_fname)
                end
                if !ispath(raytrace_fname) && !islink(raytrace_fname)
                    error("$(raytrace_fname) not found in $(pwd())")
                end
                unity_eyelinkfile = CSV.File(raytrace_fname, header=0)
                n = length(unity_eyelinkfile)
                fixated_points = fill(NaN, 3, n)
                raw_gaze = fill(NaN, 2, n)
                position = fill(NaN32, 3, n)
                direction = fill(NaN32, n)
                timestamps = zeros(UInt64,n)
                fixated_object = fill("unknown", n)
                i = 1
                jj = 1
                nmissing = 0
                for (jj,row) in enumerate(unity_eyelinkfile)
                    # TODO: Grab more data here
                    timestamps[jj] = row[2]
                    px,py,pz,a = (row[6],row[7],row[8],row[9])
                    position[:,jj] .= (px,pz,py)
                    θ = π*a/180.0
                    direction[jj] = θ
                    rgx,rgy = (row[4],row[5])
                    # FIXME: This does not appear to be the actual eyelink timestamp!
                    gx,gy,gz = (row[10],row[11],row[12])
                    if (gx !== missing) && (gy !== missing) && (gz !== missing)
                        # gx,gy,gz is relative to player ?
                        # swap z and y
                        fixated_object[jj] = row[3]
                        raw_gaze[:,jj] .= (rgx, rgy)

                        fixated_points[:,jj] .= (gx,gz,gy) # unity has the z-axis into the scene
                        i += 1
                    else
                        nmissing += 1
                    end
                    if nmissing > 100
                        #error("More than 100 gaze points missing as of line $jj")
                    end
                end

                timestamps .-= first(timestamps)

                # break up into trials using edata
                nt = numtrials(edata)
                trial_rawfixations = Vector{Matrix{Float64}}(undef, nt)
                trial_fixations = Vector{Matrix{Float64}}(undef,nt)
                trial_position = Vector{Matrix{Float64}}(undef, nt)
                trial_head_direction = Vector{Vector{Float64}}(undef, nt)
                trial_times = Vector{Vector{Float64}}(undef,nt)
                trial_fixated_object = Vector{Vector{String}}(undef, nt)
                fixating = Vector{Vector{Bool}}(undef, nt)
                #t0 = edata.analogtime[1]
                triggers = edata.timestamps .- first(edata.analogtime)
                println("Edata trigger duration: $(maximum(something.(filter(!ismissing, triggers))))")
                println("Raycast timestamp duration: $(maximum(timestamps))")
                for i in 1:nt
                    if any(ismissing.(edata.triggers[i,:]))
                        trial_rawfixations[i] = zeros(2,0)
                        trial_fixations[i] = zeros(3,0)
                        trial_position[i] = zeros(3,0) 
                        trial_head_direction[i] = zeros(0)
                        trial_times[i] = zeros(0)
                        trial_fixated_object[i] = String[]
                        fixating[i] = Bool[]
                        println("Missing data for trial $i")
                        continue
                    end
                    # unit raytraced data use time relative to start of recording
                    #te .-= t0
                    idx0 = searchsortedfirst(timestamps, triggers[i,1])
                    idx1 = searchsortedlast(timestamps,triggers[i,end])
                    # for some reason, some trials are missing the first part of the trace
                    # we could have missing values at start, gaps, or small inaccuracies
                    # how small would the inaccuracies be?
                    # since we have a separate trigger field, we only need to store the
                    # time relative to trial start
                    te,gx,gy,fm = get_trial(edata, i;trial_start=1,flip_y=true)
                    if apply_fix
                        gxy = permutedims([gx gy])
                        if norm(raw_gaze[:,idx0] - gxy[:,1]) > 2.0 
                            # attempt to match a subset of the trajectory
                            d,qidx,kk = match_trajectories(raw_gaze[:,idx0:idx1], gxy,10,2.0)
                            if d < 2.0
                                # offset the time
                                Δt = (te[qidx] - triggers[i,1])/1000.0
                                # skip the part that we couldn't match
                                idx0 += kk-1
                            else
                                error("Mismatch found between raycast and eyelink data in trial $i")
                            end
                        end
                    end
                    # note: gaps in timestamps care caused by missing eye data, i.e. blinks or gaze outside the screen
                    trial_times[i] = (timestamps[idx0:idx1] .- triggers[i,1])/1000.0 # convert to seconds
                    #trial_times[i] .+= Δt

                    trial_rawfixations[i] = raw_gaze[:,idx0:idx1]
                    trial_fixations[i] = fixated_points[:,idx0:idx1]
                    trial_position[i] = position[:,idx0:idx1]
                    trial_head_direction[i] = direction[idx0:idx1]
                    trial_fixated_object[i] = fixated_object[idx0:idx1]
                    # we need to match fixations to the actual time points
                    _fm = fill(false, idx1-idx0+1)
                    for j in 1:length(_fm)
                        # note: convert from ms to seconds, since te is in seconds
                        _idx = searchsortedlast(te, (timestamps[idx0+j-1]-timestamps[idx0])/1000.0)
                        if 0 < _idx < length(te) 
                            _fm[j] = fm[_idx]
                        end
                    end
                    fixating[i] = _fm
                end
                qdata = UnityRaytraceData(timestamps, position, direction,triggers, trial_rawfixations, trial_fixations, trial_position, trial_head_direction, trial_times, trial_fixated_object, fixating, raytrace_fname)
                if do_save
                    save_jld2(qdata;append_tag=append_tag)
                    #DPHT.save(ut;append_tag=append_tag)
                end
                return qdata
            end
        end
    end
    return qdata 
end


"""
    get_session(qdata::UnityRaytraceData, edata::EyelinkData, idx::Integer)

Since UnityData does not record session start data, we need an eyelink objet as well
"""
function get_session(qdata::UnityRaytraceData, edata::EyelinkData, idx::Integer)
    # figure out the trial indices    
    session_start = edata.session_start[idx]
    if idx < length(edata.session_start)
        session_end = edata.session_start[idx+1]
    else
        session_end = typemax(UInt64)
    end
    # get trials
    tidx = session_start .<= edata.timestamps[:,1] .< session_end
    # any missing indices?
    qidx = findall(ismissing, tidx)
    if !isempty(qidx)
        # TODO: Check whether missing occur at the boundaries
        tidx[qidx] .= true
        tidx = something.(tidx)
    end
    fixating = qdata.fixating[tidx]  
    position = qdata.position[tidx]
    triggers = qdata.triggers[tidx,:]
    #We do not need to to this because the timestamps are already aligned to trial start
    #timestamps = [qdata.timestamps[_tidx] .- triggers[1,1] for _tidx in findall(tidx)]
    timestamps = qdata.timestamps[tidx]
    # reset to zero
    rawgaze = qdata.rawgaze[tidx]
    gaze = qdata.gaze[tidx]
    fixated_object = qdata.fixated_object[tidx]
    head_direction = qdata.head_direction[tidx]
    # find the continuos indices as well
    # the qdata time begins at the start of the trial trial
    # since the analog time is always relative to the first trial
    # what do we do if the last index is missing?
    tend = maximum(something.(filter(!ismissing, triggers)))
    aidx = triggers[1,1] .<= qdata.analogtime .< tend
    for ii in eachindex(triggers)
        if !ismissing(triggers[ii])
            triggers[ii] -= triggers[1,1]
        end
    end
    #triggers[nmidx] .-= triggers[1,1]
    analogtime = qdata.analogtime[aidx]
    directions = qdata.directions[aidx]
    positions = qdata.positions[:,aidx]
    UnityRaytraceData(analogtime, positions, directions, triggers, rawgaze, gaze, position, head_direction,
                       timestamps, fixated_object, fixating, qdata.unityfile)

end

function StatsBase.fit(::Type{Histogram}, raytrace_unit::UnityRaytraceData;kwargs...)
    xbins = range(-12.5, stop=12.5, length=40)
    Δ = step(xbins)
    ybins = xbins
    zbins = range(-Δ, stop=5.0+Δ, step=Δ)
    bins = (xbins, ybins, zbins)
    fit(Histogram, raytrace_unit, bins)
end

function StatsBase.fit(::Type{Histogram}, raytrace_unit::UnityRaytraceData, bins::NTuple{3,T};not_on=["CueImage"], fixation_only=false, only_on=String[]) where T <: AbstractVector{T2} where T2 <: Real
    idx = (!in(not_on)).(raytrace_unit.fixated_object[1])
    if fixation_only
        idx .= idx .& raytrace_unit.fixating[1]
    end
    if !isempty(only_on)
        idx .= idx .& in(only_on).(raytrace_unit.fixated_object[1])
    end
    hh = fit(Histogram, (raytrace_unit.gaze[1][1,idx], raytrace_unit.gaze[1][2,idx], raytrace_unit.gaze[1][3,idx]), bins)
    for i in 2:length(raytrace_unit.gaze)
        idx = (!in(not_on)).(raytrace_unit.fixated_object[i])
        if fixation_only
            idx .= idx .& raytrace_unit.fixating[i]
        end
        if !isempty(only_on)
            idx .= idx .& in(only_on).(raytrace_unit.fixated_object[i])
        end
       _hh=fit(Histogram, (raytrace_unit.gaze[i][1,idx], raytrace_unit.gaze[i][2,idx], raytrace_unit.gaze[i][3,idx]), bins)
       merge!(hh, _hh)
    end
    hh
end


function Makie.convert_arguments(::Type{<:AbstractPlot}, x::UnityRaytraceData)
    hh = fit(Histogram, x)
    xbins, ybins, zbins = hh.edges  
    vidx = findall(hh.weights .> 0.0)
    points = [Point3f(xbins[ii.I[1]], ybins[ii.I[2]], zbins[ii.I[3]]) for ii in vidx]
    PlotSpec(Scatter, points, color=hh.weights[vidx], colormap=:viridis)
end

function Makie.convert_arguments(::Type{<:Hist}, obj::UnityRaytraceData,args::NamedTuple=(;))
    xbins = range(-12.5f0, stop=12.5f0, length=40) 
    Δ = step(xbins)
    ybins = xbins
    zbins = range(0.0f0, stop=5.2f0, step=Δ)
    hh = fit(Histogram,obj, (xbins, ybins, zbins);fixation_only=true,not_on=["Robot","CueImage","HintImage"])
    fidx = findall(hh.weights .> 0.0)
    points = [Point3f(x,y,z) for x in xbins, y in ybins, z in zbins]
    # offset floor and ceiling
    points[:,:,1] .-= Point3f(0.0, 0.0, 10.0)
    points[:,:,end-1:end] .+= Point3f(0.0, 0.0, 10.0)

    # use a cube corresponding to the bin size in each direction as the marker
    cc = Rect3f(-Δ/2, -Δ/2, -Δ/2, Δ, Δ, Δ)
    Z = 1.0f0*hh.weights
    mscatter = S.MeshScatter(points[fidx], color=Z[fidx], marker=cc, markersize=1, colormap=:turbo)
    cb = S.Colorbar(mscatter)
    axspec = S.LScene(plots=[mscatter])
    S.GridLayout([axspec cb])
end


"""
Generate a simple tiled texture with the specified base color and period `period`.
"""
function generate_tile_test(base_color, width, height;nn=20, buffer=4, period=nn)
    hsv = HSV(parse(Colorant, base_color))
    b = buffer
    points = [Point3f(x,y,0.0) for x in range(0.0, stop=width, length=nn), y in range(0.0, stop=height, length=nn)]
    ni,nj= size(points)
    _faces = decompose(Makie.QuadFace{Makie.GLIndex}, Makie.Tessellation(Rect(0, 0, 1, 1), size(points)))
    uv = [Vec2f(x/width,y/height) for x in range(0.0, stop=width, length=nn), y in range(0.0, stop=height, length=nn)]
    # random normals
    # try someting a bit more systematic. Simulate a bowl
    color = Matrix{HSV}(undef, size(points)...)
    for j in axes(points,2)
        jp = round(Int64, floor(j/period))
        jl = j - jp*period 
        for i in axes(points,1)
            #p = points[i,j]
            #q = exp(-(p[1]-2.5)^2/5.0 - (p[2]-2.5)^2/5)
            # bevel
            ip = round(Int64, floor(i/period))
            il = i - ip*period
            if il <= b 
                qi = (il-1)/b
            elseif ip*period-b+1 <= il <= period 
                qi = 1.0 - (il-(period-b))/b
            else
                qi = 1.0
            end
            if jl <= b 
                qj = (jl-1)/b
            elseif jp*period-b+1 <= jl <= period 
                qj = 1.0 - (jl-(period-b))/b
            else
                qj = 1.0
            end
            q = 0.3f0 .+ 0.7f0*min(qi,qj)
            color[i,j] = HSV(hsv.h, hsv.s, Float32(q))
        end
    end
    N = [Vec3f(0.0, 0.0, 1.0) .+ 0.5f0*randn(Float32,3) for _ in points]
    N = normalize.(N)
    gb_mesh = GeometryBasics.Mesh(points[:], _faces;uv=uv[:], normals=N[:])


    #plot
    fig = Figure()
    lscene = LScene(fig[1,1])
    #set_lights!(lscene, [])
    #push_light!(lscene, PointLight(RGBf(1,1,1), Point3f(2.5, 2.5, 2.0)))
    mesh!(lscene, gb_mesh, color=color)
    #arrows!(lscene, points[:], N[:])
    fig
end

numtrials(gdata::UnityRaytraceData) = length(gdata.gaze)

DPHT.filename(::Type{UnityRaytraceData}) = "unity_raytrace.jld2"
DPHT.level(::Type{UnityRaytraceData}) = "day"

function visualize!(lscene, unitygaze::UnityRaytraceData;trial::Observable{Trial}=Observable(Trial(1)), current_time::Observable{Float64}=Observable(0.0),indicate_object=false,kwargs...)
    ugdata_trial = lift(trial) do _trial
        #Point3f.(eachcol(unitygaze.gaze[_trial.i]))
        gaze = unitygaze.gaze[_trial.i]
        pos = unitygaze.position[_trial.i]
        dir = unitygaze.head_direction[_trial.i]
        tu = unitygaze.timestamps[_trial.i]
        tu .-= tu[1]
        tg = [Point3f(gaze[[1,2,3],i]) for i in 1:size(gaze,2)]
        tp = [Point3f(pos[[1,2,3],i]) for i in 1:size(gaze,2)]
        td = dir
        tu,tg,tp,td, unitygaze.fixated_object[_trial.i] 
    end

    current_pos = Observable(ugdata_trial[][3][1:1])
    current_arrow_pos = Observable(ugdata_trial[][3][1:1])
    current_gaze = Observable(ugdata_trial[][2])
    current_path = Observable(ugdata_trial[][3])
    current_dir = Observable(ugdata_trial[][4][1:1])
    fixated_object = Observable(ugdata_trial[][5][1])
    current_arrow = lift(current_dir) do θ
        [mean([Point3f(sin(_θ), cos(_θ), 0.0) for _θ in θ])]
    end
    current_j = 1

    onany(ugdata_trial, current_time) do _ugt, _ct
        _tu, gpoints,ppoints,_td = (_ugt[1], _ugt[2], _ugt[3],_ugt[4])
        j = searchsortedfirst(_tu, _ct) 
        if j <= length(_tu)
            j0 = min(j,current_j)
            j1 = max(j, current_j)
            current_pos[] = ppoints[j0:j1]
            current_dir[] = _td[j0:j1]
            current_arrow_pos[] = [mean(ppoints[j0:j1])]
            current_gaze[] = gpoints[j0:j1]
            current_path[] = ppoints
            fixated_object[] = mode(_ugt[5][j0:j1])
            current_j = j
        end
    end
    lines!(lscene, current_path)
    scatter!(lscene,current_pos, color=:black)
    arrows!(lscene, current_arrow_pos, current_arrow, color=:black)
    scatter!(lscene, current_gaze, color=:red)
    if indicate_object
        text!(lscene, 0.5, 0.85;text=fixated_object,space=:relative)
    end
end

"""
Wrapper type to visualize the raytracing
"""
abstract type AbstractRaytraceViewer end;

struct RaytraceViewer <: AbstractRaytraceViewer
    udata::UnityData
    gazemaze::GazeOnMaze
end

function get_trial(raytrace::RaytraceViewer)
    tu,px,py,hh = get_trial(raytrace.udata, _trial.i)
    tg, ga = get_trial(raytrace.gazemaze, _trial.i)
    tg,ga,tu,px,py,hh
end

struct UnityRaytraceViewer <: AbstractRaytraceViewer
    raytrace_data::UnityRaytraceData
end

function get_trial(raytrace::UnityRaytraceViewer,i::Integer;trial_start=1)
    tt = raytrace.timestamps[i]
    tg = raytrace.gaze[i]
    fixmask = fill(true, size(tg,2))
    tt,tg,fixmask
end

function get_trial(raytrace::UnityRaytraceData,i::Integer;trial_start=1,not_on=["HintImage","CueImage","Robot"])
    triggers = raytrace.triggers[i,:]
    # get the offset
    t0 = (triggers[trial_start] - triggers[1])/1000.0
    idx = searchsortedfirst(raytrace.timestamps[i], t0)
    #tt = raytrace.timestamps[i][idx:end] .-t0
    # trial start is always 1
    tt = raytrace.timestamps[i][idx:end] .-t0
    tg = raytrace.gaze[i][:,idx:end]
    tp = raytrace.position[i][:,idx:end]
    hd = raytrace.head_direction[i][idx:end]
    fixmask = raytrace.fixating[i][idx:end]
    fo = raytrace.fixated_object[i][idx:end]
    # filter out objects that we don't want to include, amending fixmask accordingly
    fixmask .&= (!in(not_on)).(raytrace.fixated_object[i][idx:end])
    tt,tg,tp,fixmask,fo,hd
end

function visualize!(lscene, raytrace::RaytraceViewer;trial::Observable{Trial}=Observable(Trial(1)), current_time::Observable{Float64}=Observable(0.0),kwargs...)
    data_trial = lift(trial) do _trial
        tu,px,py,hh = get_trial(raytrace.udata, _trial.i)
        tg, ga = get_trial(raytrace.gazemaze, _trial.i)
        tg,ga,tu,px,py,hh
    end
    current_ray = Observable([Point3f(NaN)=>Point3f(NaN)])
    ray_color = Observable(parse(Colorant, :green))
    current_jg = 1
    onany(data_trial, current_time) do _ugt, _ct
        tg,ga,tu,px,py,hh = _ugt
        tu .-= tu[1]
        tg .-= tg[1]
        ju = searchsortedfirst(tu, _ct) 
        if 0 < ju <= length(tu)
            jg = searchsortedfirst(tg, _ct)
            j0 = max(min(current_jg, jg),0)
            j1 = min(max(current_jg, jg),length(tg))
            current_jg = jg
            current_ray[] = [Point3f(px[ju],py[ju],1.85)=>Point3f(ga[:,j]) for j in j0:j1]
            # whether the gaze vector is within the field of view
            xx = ga[1,j0:j1] .- px[ju]
            yy = ga[2,j0:j1] .- py[ju]
            zz = ga[3,j0:j1] .- 1.85
            θ = atan.(yy,xx)
            ϕ = atan.(zz,xx./sin.(θ))
            if any((ϕ .< -π/6 .|| ϕ .> ϕ./6) .&& (cos.(θ .- hh[ju]) .> cos(π/6)))
                ray_color[] = parse(Colorant, :red)
            else
                ray_color[] = parse(Colorant, :green)
            end
        end
    end
    linesegments!(lscene, current_ray, color=ray_color)
end

function compute_histogram(gdata::GazeOnMaze,mm::MazeModel;fixations_only=true)
    bins = get_bins(mm)
    if fixations_only 
        gaze = Vector{Matrix{Float64}}(undef, length(gdata.gaze))
        weight = Vector{Vector{Float64}}(undef, length(gdata.gaze))
        for i in eachindex(gaze)
            Δt = diff(gdata.time[i])
            fix = gdata.fixation[i]
            fix[end] = false
            weight[i] = Δt[fix[1:end-1]]
            gaze[i] = gdata.gaze[i][:,fix]
        end
    else
        gaze = Vector{Matrix{Float64}}(undef, length(gdata.gaze))
        weight = Vector{Vector{Floaft64}}(undef, length(gdata.gaze))
        for i in eachindex(gaze)
            Δt = diff(gdata.time[i])
            weight[i] = Δt
            gaze[i] = gdata.gaze[i][:,1:end-1]
        end
    end
    counts = Dict{Symbol,Vector{Array{Float64,3}}}()
    for k in keys(bins)
        counts[k] = compute_histogram(gaze,bins[k],weight)
    end
    counts,bins
end

function compute_histogram(gdata::UnityRaytraceData,mm::MazeModel)
    bins = get_bins(mm)
    gaze = Vector{Matrix{Float64}}(undef, length(gdata.gaze))
    weight = Vector{Vector{Float64}}(undef, length(gdata.gaze))
    for i in eachindex(gaze)
        Δt = diff(gdata.timestamps[i])
        weight[i] = Δt
        gaze[i] = gdata.gaze[i][:,1:end-1] # Skip the last point
    end

    counts, idx = compute_histogram(gaze,bins,weight)
    # replace the object place holder with the actual fixated object as reported
    # by unity
    for ii in 1:length(idx)
        fo = gdata.fixated_object[ii]
        _idx = idx[ii]
        for jj in 1:length(idx[ii])
            _idx[jj] = (_idx[jj][1:3]..., Symbol(fo[jj]))
        end
    end
    counts,bins,idx
end

"""
Type to indicate that we want to replay the maze as the subject experienced it.
"""
struct MazeReplayer
    mm::MazeModel
    udata::UnityData
    camera_aspect::Float32
end

MazeReplayer(mm::MazeModel, udata::UnityData) = MazeReplayer(mm,udata,1.0f0)

function visualize!(lscene::LScene, mp::MazeReplayer;current_time::Observable{Float64}=Observable(0.0), trial::Observable{Trial}=Observable(Trial(1)), kwargs...)

    visualize!(lscene,mp.mm;show_ceiling=true)
    aspect = mp.camera_aspect 
    cam = Makie.camera(lscene.scene)
    cam.projection[] = Makie.perspectiveprojection(60.0f0, aspect, 0.3f0, 1000.0f0)
    cc = cameracontrols(lscene.scene)
    #cc.settings.clipping_mode[] = :adaptive # :static
    udata = mp.udata
    nt = numtrials(udata)
    udata_trial = lift(trial) do _trial
        if 0 < _trial.i <= nt
            return tp,posx,posy,dir = get_trial(udata,_trial.i)
        else
            return Float64[], Float64[], Float64[], Float[]
        end
    end

    onany(udata_trial, current_time) do _udt, _ct
        tp = _udt[1]
        tp .-= tp[1]
        j = searchsortedfirst(tp, _ct)
        px,py,dir = _udt[2:end]
        if 0 < j <= length(tp)
            pos = Point3f(px[j],py[j], 1.85)
            θ = π*dir[j]/180.0 # convert to radians
            cc.lookat[] = Point3f(0.3*sin(θ), 0.3*cos(θ), 0.0) + pos
            cc.eyeposition[] = pos
            update_cam!(lscene.scene, cc)
        end
    end
end

#TODO: Add "follow" mode
function show_maze(args...;show_axis=false, kwargs...)
    fig = Figure()
    lscene = LScene(fig[1,1], show_axis=show_axis)
    show_maze!(lscene, args...;kwargs...)
    fig
end

function show_maze!(lscene, bins,counts::Union{Dict{Symbol,Vector{Array{T,3}}},Nothing}=nothing,normals::Union{Dict{Symbol,Vector{Vector{Float64}}},Nothing}=nothing;explore=false, replay=false, interactive=false, gdata::Union{Nothing, GazeOnMaze}=nothing, udata::Union{Nothing, UnityData}=nothing, trial::Observable{Int64}=Observable(1),trialtime::Observable{Float64} = Observable(0.0), offsets::Union{Nothing, Dict{Symbol, Vector{Vector{Float64}}}}=nothing,show_ceiling=true,posters=nothing) where T <: Real
    #ax = Axis3(fig[1,1],aspect=:data)
    for k in keys(bins)
        for (i,bin) in enumerate(bins[k])
            if k == :ceiling && show_ceiling == false
                continue
            end
            m = CartesianGrid(first.(bin), last.(bin);dims=length.(bin))
            if offsets !== nothing && k in keys(offsets)
                m = Translate(offsets[k][i]...)(m)
            end
            if counts !== nothing
                n = normals[k][i]
                # we want to color only the inside
                c = counts[k][i]
                _color = fill!(similar(c), 0.0)
                for d in 1:length(n)
                    if n[d] < 0
                        idx = ntuple(dim->dim==d ? 1 : axes(c,dim), 3)
                        _color[idx...] .= dropdims(sum(c,dims=d),dims=d)
                    elseif n[d] > 0
                        idx = ntuple(dim->dim==d ? size(c,d) : axes(c,dim), 3)
                        _color[idx...] .= dropdims(sum(c,dims=d),dims=d)
                    end
                end
                _color = _color[:]
            else
                if k in keys(pillar_color)
                    _color = pillar_color[k]
                else
                    _color = RGB(0.8, 0.8, 0.8) 
                end
            end
            viz!(lscene, m, color=_color,colormap=:Blues)
        end
    end
    if posters !== nothing
        # use the positions from the udata header
        if udata !== nothing
            _poster_pos = udata.poster_pos
        else
            _poster_pos = poster_pos 
        end
        wall_idx = assign_posters(bins, normals)
        rot = LinearMap(RotX(3π/2))   
        for (ii,(pp,img)) in enumerate(zip(_poster_pos,posters))
            sp = sprite(img, Rect2(-1.25, -2.5/1.2/2, 2.5, 2.5/1.2))
            sp2 = rot(sp)
            trans = LinearMap(Translation(pp[1],pp[2], 2.5))
            θ = acos(sp2.normals[1]'*normals[wall_idx[ii][1]][wall_idx[ii][2]])
            rot2 = LinearMap(RotZ(θ))
            sp3 = trans(rot2(sp2))
            plot!(lscene, sp3)
        end
    end

    udata_trial = lift(trial) do _trial
        if udata !== nothing
            tp,posx,posy,dir = get_trial(udata,_trial)
            return tp .- tp[1], permutedims([posx posy]),dir
        else
            return Float64[], fill(0.0, 3, 0), Float64[]
        end
    end

    gdata_trial = lift(trial) do _trial
        if gdata !== nothing
            return gdata.time[_trial], gdata.gaze[_trial],gdata.fixation[_trial]
        else
            return Float64[], fill(0.0, 3, 0), Bool[]
        end
    end
    
    position = lift(udata_trial) do _udata
        [Point3f(pos[1], pos[2], 0.5) for pos in eachcol(_udata[2])]
    end

    ii = Observable(1)

    gaze_pos = Observable([Point3f(NaN)])
    current_j = 1

    current_gaze = lift(ii) do i
        tp = udata_trial[][1]
        tg = gdata_trial[][1] 
        gaze = gdata_trial[][2]
        fixmask = gdata_trial[][3]
        j = searchsortedfirst(tg, tp[i]) 
        _fixmask = fixmask[current_j:j]
        _current_j = current_j
        current_j = j
        Point3f.(eachcol(gaze[:,_current_j:j][:,_fixmask]))
    end

    
    lookat = Point3f(1.0, 0.0, 2.5)
    on(events(lscene.scene).scroll, priority=20) do (dx,dy)
        i_new = round(Int64,ii[] + 5*dx)
        if 0 < i_new <= length(position[])
            ii[] = i_new
        end
    end

    if replay
        # replay experiment with the supplied position
        #cc = Makie.Camera3D(lscene.scene, projectiontype = Makie.Perspective, rotation_center=:eyeposition, center=false)
        cc = cameracontrols(lscene.scene)
        cc.fov[] = 60.0 
        if gdata !== nothing
            tg,gaze,fixmask = (gdata.time[trial[]], gdata.gaze[trial[]],gdata.fixation[trial[]])
            tg .-= tg[1]
        end

        #tp,posx,posy,head_direction = get_trial(udata,trial[])
        #tp .-= tp[1]
        #position = permutedims([posx posy])
        

        on(ii) do i
            # grab the points 
            tp, position, head_direction = udata_trial[]
            _tp = tp[i]
            pos = Point3f(position[1,i], position[2,i], 2.5)
            θ = π*head_direction[i]/180

            # only use fixation points
            #gaze_pos[] = [Point3f(dropdims(mean(gaze[:,current_j+1:j][:,_fixmask],dims=2),dims=2))]
            if gdata !== nothing
                _fixmask = fixmask[current_j:j]
                j = searchsortedfirst(tg, _tp)
                gaze_pos[] = Point3f.(eachcol(gaze[:,current_j:j][:,_fixmask]))
                current_j = j
            end
            cc.lookat[] = Point3f(cos(θ), sin(θ), 0.0) + pos
            cc.eyeposition[] = pos
            update_cam!(lscene.scene, cc)
        end
        scatter!(lscene, gaze_pos, color=:red)

        if !interactive
            @async for j in 1:length(udata_trial[][1])
                ii[] = j
                yield()
                sleep(0.03)
            end
        else
            ii[] = 1 
        end
    elseif explore
        # set up camera inside of the maze
        cc = Makie.Camera3D(lscene.scene, projectiontype = Makie.Perspective, rotation_center=:eyeposition, center=false)
        #cc.eyeposition[] = Point3f(0.0, 0.0, 2.5)
        eyepos = Point3f(0.0, 0.0, 2.5)
        v = lookat - eyepos 
        v = v./norm(v)
        #translate_cam!(lscene.scene, cc, Point3f(0.0, 0.0,2.5))
        update_cam!(lscene.scene, eyepos, lookat)
        on(events(lscene.scene).keyboardbutton, priority=20) do event
            if ispressed(lscene.scene, Keyboard.up)
                pos = cc.eyeposition[]
                dx = 0.1*v
                npos = pos + dx
                translate_cam!(lscene.scene, cc, Point3f(0.0, 0.0, -0.1))
                if impacts(cc.eyeposition[])
                    # move back
                    # TODO: This doesn't quite work, but maybe we don't care
                    translate_cam!(lscene.scene, cc, Point3f(0.0, 0.0, 0.1))
                    # last coordinate if foward movement (for some inexplicable reason))
                end
            end
            if ispressed(lscene.scene, Keyboard.right)
                rotate_cam!(lscene.scene, cc, Point3f(0.0, -0.1, 0.0))
                return Consume()
            end
            if ispressed(lscene.scene, Keyboard.left)
                rotate_cam!(lscene.scene,cc, Point3f(0.0, 0.1, 0.0))
                return Consume()
            end
        end
    else
        #if gdata !== nothing
        #   tg,gaze,fixmask = (gdata.time[trial[]], gdata.gaze[trial[]],gdata.fixation[trial[]])
        #   scatter!(lscene, gaze[1,fixmask], gaze[2,fixmask], gaze[3,fixmask],color=:red)
        #end
        
        # show current position
        current_pos = lift(ii) do i
            if udata !== nothing
                pos = position[][i]
            else
                pos = Point3f(NaN)
            end
            [pos]
        end

        current_dir = lift(ii) do i
            head_direction = udata_trial[][3]
            if udata !== nothing
                θ = π*head_direction[i]/180
                return [Point3f(cos(θ), sin(θ), 0.0)]
            end
            return [Poin3f(NaN)]
        end
       
        lines!(lscene, position,color=:black)
        scatter!(lscene, current_pos, color=:blue)
        scatter!(lscene, current_gaze, color=:black)
        arrows!(lscene, current_pos, current_dir,color=:blue)
    end
end

function explore_maze(mm::MazeModelNew;points::Vector{Point3f}=Point3f[], paths::Vector{Vector{Point2f}}=Vector{Point2f}[],head_direction::Vector{Vector{Float32}}=Vector{Float32}[])
    with_theme(plot_theme) do
        fig = Figure()
        lscene = LScene(fig[1,1])
        plot!(lscene, mm)
        # add lights
        set_lights!(lscene, [])
        push_light!(lscene, PointLight(RGBf(1,1,1), Point3f(-9.1, 5.0, 1.5)))
        push_light!(lscene, PointLight(RGBf(1,1,1), Point3f(-4.8, -9.0, 1.5)))
        push_light!(lscene, PointLight(RGBf(1,1,1), Point3f(5.0, 9.0, 1.5)))
        push_light!(lscene, PointLight(RGBf(1,1,1), Point3f(9.0, -5.0, 1.5)))
        push_light!(lscene, PointLight(RGBf(1,1,1), Point3f(5.0, 1.1, 1.5)))
        if !isempty(points)
            scatter!(lscene, points)
        end

        #set up camera
        lookat = Point3f(1.0, 0.0, 0.7)
        cc = Makie.Camera3D(lscene.scene, projectiontype = Makie.Perspective, rotation_center=:eyeposition, center=false)
        eyepos = Point3f(0.0, 0.0, 0.7)
        v = lookat - eyepos 
        v = v./norm(v)
        #translate_cam!(lscene.scene, cc, Point3f(0.0, 0.0,2.5))
        update_cam!(lscene.scene, eyepos, lookat)
        on(events(lscene.scene).keyboardbutton, priority=20) do event

            if ispressed(lscene.scene, Keyboard.up) || ispressed(lscene.scene, Keyboard.down)
                if ispressed(lscene.scene, Keyboard.up)
                    dx = Point3f(0.0, 0.0, -0.1)
                else
                    dx = Point3f(0.0, 0.0, 0.1)
                end
                translate_cam!(lscene.scene, cc, dx)
                if impacts(cc.eyeposition[], mm)
                    # move back
                    # TODO: This doesn't quite work, but maybe we don't care
                    translate_cam!(lscene.scene, cc, -dx)
                    # last coordinate if foward movement (for some inexplicable reason))
                end
            end
            if ispressed(lscene.scene, Keyboard.right)
                rotate_cam!(lscene.scene, cc, Point3f(0.0, -0.1, 0.0))
                return Consume()
            end
            if ispressed(lscene.scene, Keyboard.left)
                rotate_cam!(lscene.scene,cc, Point3f(0.0, 0.1, 0.0))
                return Consume()
            end
        end
        if !isempty(paths) && !isempty(head_direction)
            # replay
            display(fig)
            for (path,hd) in zip(paths, head_direction)
                for (p,θ) in zip(path,hd)
                    θ = Float32(π/180)*θ
                    pos = Point3f(p[1], p[2], 1.5)
                    cc.lookat[] = Point3f(sin(θ), cos(θ), 0.0) + pos
                    cc.eyeposition[] = pos 
                    update_cam!(lscene.scene, cc)
                    sleep(0.01)
            end
            end
        end
        fig
    end
end

# these are the types we can visualize
Visualizables = Union{MazeModel, UnityData}

# TODO: It would be more elegant to make use of Makie recipe here

# I feel like this is duplicating functionality that must be in Makie somwhere...
function create_axis(::Type{T},fig;kwargs...) where T <: Makie.AbstractAxis
    if T <: LScene
        aspect = get(kwargs, :aspect, 1.0)
        width = Relative(1.0)
        height = Relative(1/aspect)
        if aspect != 1.0
            colsize!(fig, 1, Aspect(1, aspect))
        end
        axis_args = (show_axis=get(kwargs, :show_axis,false),width=width,height=height)
    else
        axis_args = (backgroundcolor=get(kwargs, :backgroundcolor, :white),)
    end
    lscene = T(fig[1,1];axis_args...)
end


function create_axis(obj::EyelinkData, fig;kwargs...)
    axtype = get_axis_type(EyelinkData)
    ax = create_axis(axtype, fig;kwargs...)
    ax
end

function create_axis(obj::UnityData, fig;kwargs...)
    axtype = get_axis_type(UnityData)
    ax = create_axis(axtype, fig;kwargs...)
    ax
end

function create_axis(obj::MazeReplayer, fig;kwargs...)
    axtype = get_axis_type(MazeReplayer)
    ax = create_axis(axtype, fig;aspect=obj.camera_aspect,kwargs...)
end

function create_axis(obj::MazeModel, fig;kwargs...)
    axtype = get_axis_type(MazeModel)
    ax = create_axis(axtype, fig;kwargs...)
end

function create_axis(obj::Posters, fig;kwargs...)
    axtype = get_axis_type(Posters)
    ax = create_axis(axtype,fig;kwargs...)
end

 get_axis_type(::Type{T}) where T <: Any = LScene

function visualize(objects;outfile::Union{Nothing,String}=nothing, timestamps::Union{Nothing,Vector{Vector{T}}}=nothing, kwargs...) where T <: Real
    fig = Figure()
    
    # attach events
    current_time = Observable(0.0)
    on(events(fig.scene).scroll, priority=20) do (dx,dy)
        current_time[] = current_time[] + dx
    end
    current_trial = Observable(Trial(1))
    on(events(fig.scene).keyboardbutton, priority=20) do event
        has_changed = false
        nc = current_trial[].i
        if ispressed(fig.scene, Keyboard.up)
            nc += 1
            # TODO: Is there a meaninful way to check whether we have reached the end here?
            has_changed = true
        elseif ispressed(fig.scene, Keyboard.down)
            nc  = current_trial[].i
            if nc-1 > 0
                has_changed = true
                nc -= 1
            end
        end
        if has_changed
            current_time[] = 0.0
            current_trial[] = Trial(nc)
        end
    end
    lg = GridLayout(fig[1,1])
    # show title with current trial and current time
    stitle = lift(current_trial, current_time) do ctrial,ctime
        "Trial: $(ctrial.i) time: $ctime"
    end
    Label(lg[1,1],stitle, tellheight=true, tellwidth=false)
    visualize(lg[2,1], objects;current_time=current_time, trial=current_trial, kwargs...)
    if outfile !== nothing
        # rotate through all the trials
    elseif timestamps !== nothing
        display(fig)
        for (i,tt) in enumerate(timestamps)
            current_time[] = 0.0
            current_trial[] = Trial(i)
            for _tt in tt
                current_time[] = _tt
                sleep(0.05)
                yield()
            end
        end
    else
        current_trial[] = Trial(1)
        current_time[] = 0.0
    end
    fig
end

VectorOrMatrix{T} = Union{Vector{T}, Matrix{T}}

function visualize(fig::Union{Figure,GridLayout,GridPosition}, objects::VectorOrMatrix{T};kvs...) where T <: Union{T2, NTuple{N,T2},Vector{T2}} where T2 where N
    # tuple indicates overlay, i.e. plot in the same axis
    # vector means stack, i.e. axis occupying the same grid locaiton
    scenes = Any[]
    lg = GridLayout(fig[1,1])
    fobjects = Any[]
    scene_offset = 0
    for jj in axes(objects,2)
        for ii in axes(objects,1)
            obj = objects[ii,jj]
            if isa(obj,Vector)
                for (kk,_obj) in obj
                    axtype = get_axis_type(typeof(_obj))
                    push!(scenes, create_axis(axtype, lg[ii,jj];kvs...))
                    # check aspect so that we can set it at the grid level
                    aspect = get(kws, :aspect, 1.0)
                    if aspect != 1.0
                        colsize!(lg, jj, Aspect(jj, aspect))
                    end
                    push!(fobjects, _obj)
                end
                scene_offset += length(obj)
            else
                if isa(obj, Tuple)
                    axtypes = Any[]
                    _obj = first(obj)
                    axtype = get_axis_type(typeof(_obj))
                    _scene = create_axis(_obj, lg[ii,jj];kvs...)
                    push!(axtypes, axtype)
                    push!(fobjects, _obj)
                    push!(scenes,_scene)
                    for _obj in obj[2:end]
                        axtype = get_axis_type(typeof(_obj))
                        kk = findfirst(axtypes.==axtype)
                        if kk !== nothing
                            #FIXME: This is wrong, scenes contains all the scenes, not just for this cell
                            _scene = scenes[scene_offset+kk]
                            push!(scenes, _scene)
                        else
                            _scene = create_axis(_obj, lg[ii,jj];kvs...)
                            push!(axtypes, axtype)
                            push!(scenes, _scene)
                        end
                        push!(fobjects, _obj)
                    end
                    scene_offset += length(obj)
                else
                    axtype = get_axis_type(typeof(obj))
                    push!(scenes, create_axis(obj, lg[ii,jj];kvs...))
                    scene_offset += 1
                    push!(fobjects, obj)
                end
            end
        end
    end
    visualize!(scenes, fobjects;kvs...)
end

function visualize(fig::Figure, objects::Tuple{Any, Vararg{Any}};AxisType=LScene, kwargs...)
    if isa(AxisType, AbstractVector)
        scenes = Any[]
        for _AxisType in AxisType
            lscene = create_axis(_AxisType, fig;kwargs...)
            push!(scenes, lscene)
        end
    else
        lscene = create_axis(AxisType, fig;kwargs...)
        scenes = [lscene for _ in 1:length(objects)]
    end
    visualize!(scenes, objects;kwargs...)
end

function visualize!(scenes::AbstractVector, objects;kwargs...)
    for (lscene,obj) in zip(scenes,objects)
        visualize!(lscene, obj;kwargs...)
    end
end

struct ViewRepresentation <: AbstractRepresentation{Float32, Float64}
    gaze::Vector{Vector{Point3f}}
    position::Vector{Vector{Point2f}}
    timestamp::Vector{Vector{Float64}}
    time_window::Vector{Vector{Float64}}
    event::Vector{Vector{Float64}}
end

DPHT.filename(::Type{ViewRepresentation}) = "view_representation.jld2"
DPHT.filename(X::ViewRepresentation) = "view_representation.jld2"

function ViewRepresentation(gaze::Vector{Vector{Point3f}}, timestamp::Vector{Vector{Float64}}, time_window, event)
    position = [[Point2f(NaN) for _ in length(gaze[i])] for i in 1:length(gaze)]
    ViewRepresentation(gaze, position, timestamp, time_window, event)
end

get_rep(vp::ViewRepresentation) = zip(vp.gaze, vp.position)

function ViewRepresentation(spikes::Spiketrain, rp::RippleData, gdata::Union{GazeOnMaze,UnityRaytraceData};fixations_only=true, kwargs...)
    nt = numtrials(gdata)
    gaze = Vector{Vector{Point3f}}(undef, nt)
    pos = Vector{Vector{Point2f}}(undef, nt)
    events = Vector{Vector{Float64}}(undef, nt)
    timestamp = Vector{Vector{Float64}}(undef, nt)
    time_window = Vector{Vector{Float64}}(undef, nt)

    sp = spikes.timestamps/1000.0 #convert to seconds
    for i in 1:nt
        tg,_gaze,_pos,fixmask,fo = get_trial(gdata,i)
        if length(tg) == 0
            gaze[i] = Point3f[]
            pos[i] = Point2f[]
            events[i] = Float64[]
            timestamp[i] = Float64[]
            time_window[i] = Float64[]
            continue
        end
        tg .= tg .- tg[1]
        timestamps = rp.timestamps[i,:]
        idx0 = searchsortedfirst(sp, timestamps[1])
        idx1 = searchsortedlast(sp, timestamps[3])
        # align to trial start
        sp_trial = sp[idx0:idx1] .- timestamps[1]
        nspikes = idx1-idx0+1
        pos[i] = Vector{Point2f}(undef, nspikes)
        gaze[i] = Vector{Point3f}(undef, nspikes)
        events[i] = Vector{Float64}(undef, nspikes)
        timestamp[i] = Vector{Float64}(undef, nspikes)
        time_window[i] = Vector{Float64}(undef, nspikes)
        js = 1
        for j in 1:nspikes
            k = searchsortedlast(tg,sp_trial[j])
            if 0 < k < size(_gaze,2) && (fixmask[k] || !fixations_only)
                if fo[k] in ["HintImage","CueImage"] 
                    continue
                end
                gaze[i][js] = Point3f(_gaze[:,k])
                pos[i][js] = Point2f(_pos[:,k])
                events[i][js] = sp_trial[j]
                timestamp[i][js] = tg[k]
                time_window[i][js] = tg[k+1]-tg[k]
                js += 1
            end
        end
        pos[i] = pos[i][1:js-1]
        gaze[i] = gaze[i][1:js-1]
        events[i] = events[i][1:js-1]
        timestamp[i] = timestamp[i][1:js-1]
        time_window[i] = time_window[i][1:js-1]
    end
    ViewRepresentation(gaze, pos, timestamp, time_window, events)
end

function get_gaze(vrp::ViewRepresentation)
    nn = length.(vrp.gaze)
    gaze = zeros(Float32, 3, sum(nn))
    offset = 0
    for i in 1:numtrials(vrp)
        gaze[:,offset+1:offset+nn[i]] = cat(vrp.gaze[i]...,dims=2)
        offset += nn[i]
    end
    gaze
end

function ViewRepresentation(gaze_type::Type{T};redo=false, do_save=true, kwargs...) where T <: Union{GazeOnMaze, UnityRaytraceData}
    fname = DPHT.filename(ViewRepresentation)
    if !redo && isfile(fname)
        vrp = load_jld2(ViewRepresentation)
    else
        gdata = cd(DPHT.process_level(T)) do
            T(;kwargs...)
        end
        rp = cd(DPHT.process_level(RippleData)) do
            RippleData()
        end
        sp = Spiketrain()
        vrp = ViewRepresentation(sp,rp,gdata;kwargs...)
        if do_save
            save_jld2(vrp)
        end
    end
    vrp
end

numtrials(vrp::ViewRepresentation) = length(vrp.position)

function Makie.convert_arguments(::Type{<:AbstractPlot}, vr::ViewRepresentation)
    gazepos = Point3f[]
    for pp in vr.position
        for pq in pp
            push!(gazepos, pq)
        end
    end
    #ax3 = S.Axis3(plots=[S.Scatter(gazepos)])
    #S.GridLayout(ax3)
    S.Scatter(gazepos)
end

function create_axis(obj::ViewRepresentation, fig;kwargs...)
    axtype = get_axis_type(ViewRepresentation)
    ax = create_axis(axtype,fig;kwargs...)
end

function visualize!(lscene, vrp::ViewRepresentation;trial::Observable{Trial}=Observable(Trial(1)),kwargs...)
    nt = numtrials(vrp)
    gaze_pos = lift(trial) do _trial
        if 0 < _trial.i <= nt
            return vrp.position[_trial.i]
        else
            return [Point3f(NaN)]
        end
    end
    scatter!(lscene, gaze_pos, color=:green)
end

struct JointRepresentation <: AbstractRepresentation{Float32, Float64}
    events::Vector{Vector{Float64}}
    data::Vector{Matrix{Float32}}
end

get_rep(jp::JointRepresentation) = jp.data

function JointRepresentation(spikes::Spiketrain, rp::RippleData, gdata::Union{GazeOnMaze,UnityRaytraceData}, udata::UnityData;fixation_only=false)
    # TODO: Make sure that time works here, since I can't seem to decode neither place nor view separately
    sp = spikes.timestamps/1000.0 
    nt = numtrials(gdata)
    nt == numtrials(udata) || error("`gdata` and `udata` should have the same number of trials")
    events = Vector{Vector{Float64}}(undef, nt)
    data = Vector{Matrix{Float32}}(undef, nt)
    for i in 1:nt
        tg,gaze,pos, fixmask,fo = get_trial(gdata,i)
        if isempty(tg)
            events[i] = Float64[]
            data[i] = Matrix{Float32}(undef, 0,0)
            continue
        end
        tg .-= tg[1]
        tu,posx,posy,hd = get_trial(udata,i)
        tu .-= tu[1]

        timestamps = rp.timestamps[i,:]
        
        # find the index of of each spike in this trial
        idx0 = searchsortedfirst(sp, timestamps[1])
        idx1 = searchsortedlast(sp, timestamps[3])

        sp_trial = sp[idx0:idx1] .- timestamps[1]
        nspikes = idx1-idx0+1
        trialdata = zeros(Float32, 5, nspikes)
        trialevents = zeros(Float64, nspikes)
        js = 1
        for j in 1:nspikes
            kg = searchsortedfirst(tg,sp_trial[j])
            ku = searchsortedfirst(tu,sp_trial[j])

            if (0 < kg <= size(gaze,2) && (fixmask[kg] || !fixation_only)) && (0 < ku <= length(posx))
                trialdata[1:3, js] .= gaze[:,kg]
                trialdata[4, js] = posx[ku]
                trialdata[5, js] = posy[ku]
                trialevents[js] = sp_trial[j]
                js += 1
            end
        end
        data[i] = trialdata[:,1:js-1]
        events[i] = trialevents[1:js-1]
    end
    JointRepresentation(events, data)
end

function JointRepresentation(::Type{T};kwargs...) where T <: Union{GazeOnMaze, UnityRaytraceData}
    gdata = cd(DPHT.process_level(T)) do
        T(;kwargs...)
    end
    rp = cd(DPHT.process_level(RippleData)) do
        RippleData()
    end
    udata = cd(DPHT.process_level(UnityData)) do
        UnityData()
    end
    sp = Spiketrain()
    JointRepresentation(sp,rp,gdata,udata)
end


abstract type AbstractViewOccupancy end
struct ViewOccupancy <: AbstractViewOccupancy
    counts::Dict
    bins::Dict
    binidx::Vector{Vector{Tuple{Int64,Int64,Int64,Symbol}}}
    mm::MazeModel
end

struct ViewOccupancyNew{T<:Real} <: AbstractViewOccupancy
    weight::Vector{T}
    mm::SimpleMesh
end

struct ViewAndPlaceOccupancy{T<:Real}
    weight_place::Matrix{T}
    placebin_idx::Vector{Vector{Int64}}
    weight_view::Array{T,3}
    viewbin_idx::Vector{Vector{Int64}}
    mm::SimpleMesh
end

DPHT.level(::Type{<:AbstractViewOccupancy}) = "session"
DPHT.filename(::Type{ViewOccupancy}) = "view_occupancy.mat"
DPHT.filename(::Type{ViewOccupancyNew{T}}) where T <: Real = "view_occupancy_new.jld2"
DPHT.filename(::Type{ViewOccupancyNew}) = "view_occupancy_new.jld2"
DPHT.filename(::Type{ViewAndPlaceOccupancy}) = "view_and_occupancy.jld2"
DPHT.filename(::Type{ViewAndPlaceOccupancy{T}})  where T <: Real = "view_and_occupancy.jld2"
DPHT.level(::Type{ViewAndPlaceOccupancy}) = "session"
DPHT.level(::Type{ViewAndPlaceOccupancy{T}})  where T <: Real = "session"

struct JointOccupancy{T<:Real}
    weight::Dict{CartesianIndex{4},T}
    index::Vector{Vector{CartesianIndex{3}}} # view × place × hd
    binsize::Vector{Vector{Float64}}
end

DPHT.filename(::Type{JointOccupancy}) = "joint_occupancy.jld2"
DPHT.filename(::Type{JointOccupancy{T}})  where T <: Real = "joint_occupancy.jld2"
DPHT.level(::Type{JointOccupancy}) = "session"
DPHT.level(::Type{JointOccupancy{T}})  where T <: Real = "session"


function get_binned_data(qdata::UnityRaytraceData,binsize::Real, jocc::JointOccupancy;fixations_only=true,trial_start=2,kwargs...)
    jocc_filtered = JointFilteredOccupancy(jocc,qdata;kwargs...)
    valid_pidx = sort(unique(getindex.(jocc_filtered.index,2)))
    valid_vidx = sort(unique(getindex.(jocc_filtered.index,1)))
    nt = numtrials(qdata)  
    mgaze = Vector{Matrix{Float64}}(undef, nt)
    vidx = Vector{Vector{Int64}}(undef, nt)
    pidx = Vector{Vector{Int64}}(undef, nt)
    mpos = Vector{Matrix{Float64}}(undef, nt)
    bins = Vector{Vector{Float64}}(undef, nt)
    bidx = Vector{Vector{Int64}}(undef, nt)
    for i in 1:nt
        tg,gaze,pos, fixmask,fo = Hippocampus.get_trial(qdata,i;trial_start=trial_start)
        if isempty(tg)
            mgaze[i] = zeros(3,0)
            mpos[i] = zeros(3,0)
            bins[i] = tg
            continue
        end
        pvindex = jocc.index[i]
        _bidx = get_bin_idx(tg, binsize)
        bmax = maximum(_bidx)
        nn = zeros(1,bmax)
        bins[i] = tg[[findfirst(_bidx.==b) for b in unique(_bidx)]]
        _mgaze = zeros(3, length(bins[i]))
        _mpos = zeros(3, length(bins[i]))
        _vidx = fill(0, length(bins[i]))
        _pidx = fill(0, length(bins[i]))
        for jj in 1:length(tg)

            bjj = _bidx[jj]
            # TODO: This does not really work unless the mesh on which gaze and pos are defined on
            #       are flat and continuous, i.e. without any holes
            #       for instance, if we are near the corner of a pillar, we could end up with
            #       an average position inside the pillar
            #       this is probably not an issue with short bins, though, since there is limited movement
            #       within, say, a 20ms window. However, there could be substantial eye movement variation within this window.
            #       We could limit to fixations here. What if we have multiple fixations within a bin, or more likely, one fixation ends
            #       and another one begins within the same bin. 
            #       a better way is to choose spatial/view bin that is best represented
            _mgaze[:,bjj] .+= gaze[:,jj]
            _mpos[:,bjj] .+= pos[:,jj]
            nn[bjj] += 1
        end
        for jj in 1:bmax
            bjj =(_bidx.==jj)
            if fixations_only
                bjj .= bjj.&fixmask
            end
            bjidx = filter(kk->kk<length(bjj), findall(bjj)) # necessary because jocc.index is filtered based on speed, i.e. time differences
            if !isempty(bjidx)
                __vidx = getindex.(pvindex[bjidx],1)
                _vidx[jj] = mode(__vidx)
                __pidx = getindex.(pvindex[bjidx],2)
                _pidx[jj] = mode(__pidx)
            end
        end
        # filter out invalid
        _pidx[(!in(valid_pidx)).(_pidx)] .= 0
        _vidx[(!in(valid_vidx)).(_vidx)] .= 0
        _mgaze ./= nn
        _mpos ./= nn
        mgaze[i] = _mgaze
        mpos[i] = _mpos
        bidx[i] = _bidx
        vidx[i] = _vidx
        pidx[i] = _pidx
    end
    mgaze, mpos, bins, bidx, vidx, pidx
end

struct JointFilteredOccupancy{T<:Real}
    index::Vector{CartesianIndex{4}}
    weight::Vector{T}
    min_place_duration::T
    min_gaze_duration::T
    min_place_obs::Integer
    min_gaze_obs::Integer
    min_speed::T
end

function JointFilteredOccupancy(jocc::JointOccupancy,unity_gaze_data::UnityRaytraceData;min_place_duration=-1.0, min_place_obs=-1,min_speed=1.0, min_view_duration=-1.0, min_view_obs=-1,kwargs...)
    nt = numtrials(unity_gaze_data)
    if nt == 0
        return JointFilteredOccupancy{Float64}(CartesianIndex{4}[], Float64[], min_place_duration,min_view_duration, min_place_obs, min_view_obs, min_speed)
    end
    qidx_temp = collect(keys(jocc.weight))
    np = maximum(getindex.(qidx_temp,2))
    ng = maximum(getindex.(qidx_temp,1))
    nh = maximum(getindex.(qidx_temp,3))
    place_weight = zeros(np,nt)
    gaze_weight = zeros(ng,nt)

     for (k,v) in jocc.weight
        vidx,pidx,hidx,tidx = Tuple(k)
        place_weight[pidx,tidx] += v
        gaze_weight[vidx,tidx] += v
    end

    goodbinidx = findall(dropdims(sum(place_weight .> min_place_duration,dims=2),dims=2).> min_place_obs)
    goodbinidx_g = findall(dropdims(sum(gaze_weight .> min_view_duration,dims=2),dims=2).> min_view_obs)
    ff = in(goodbinidx)
    ff_g = in(goodbinidx_g)

    qidx = CartesianIndex{4}[]
    ww = Float64[]
    for (k,v) in jocc.weight
        vidx = k.I[1]
        pidx = k.I[2]
        tidx = k.I[4]
        if ff(pidx) && ff_g(vidx)
            push!(qidx,k)
            push!(ww, v)
        end
    end
    fidx = ww .> 0
    JointFilteredOccupancy(qidx[fidx], ww[fidx], min_place_duration, min_view_duration, min_place_obs, min_view_obs, min_speed)
end


function load_jld2(::Type{ViewOccupancyNew})
    fname = DPHT.filename(ViewOccupancyNew)
    fname = replace(fname, ".mat"=>".jld2")
    meta,data = JLD2.load(fname, "meta","data")
    mm = get_maze_mesh()
    if "counts" in keys(data)
        weight = data["counts"]
    else
        weight = data["weight"]
    end
    ViewOccupancyNew(weight,mm)
end

function save_jld2(voc::ViewOccupancyNew{T};append_tag=true) where T <: Real
    fname = DPHT.filename(ViewOccupancyNew{T})
    fname = replace(fname, ".mat"=>".jld2")
    metadata = Dict{String,Any}() 
    if append_tag
        tag!(metadata, storepatch=true)
    end
    JLD2.save(fname, Dict("data"=>Dict("weight"=>voc.weight), "meta"=>metadata))
end

function save_jld2(vpp::ViewAndPlaceOccupancy{T};append_tag=true) where T <: Real
    fname = DPHT.filename(ViewAndPlaceOccupancy)
    # convert to dictionary
    weight_view_size = size(vpp.weight_view)
    nzidx = findall(vpp.weight_view .!= 0)
    data = Dict("weight_place"=>vpp.weight_place,
                "placebin_idx"=>vpp.placebin_idx,
                "weight_view"=>(idx=nzidx, val=vpp.weight_view[nzidx],vsize=weight_view_size),
                "viewbin_idx"=>vpp.viewbin_idx)
    metadata = Dict{String,Any}() 
    if append_tag
        tag!(metadata, storepatch=true)
    end
    JLD2.save(fname, Dict("data"=>data, "meta"=>metadata))
end

function load_jld2(::Type{ViewAndPlaceOccupancy})
    fname = DPHT.filename(ViewAndPlaceOccupancy)
    meta,data = JLD2.load(fname, "meta", "data")
    weight_view_size = data["weight_view"].vsize
    weight_view_values = data["weight_view"].val
    weight_view_idx = data["weight_view"].idx
    weight_view = zeros(eltype(weight_view_values), weight_view_size...)
    weight_view[weight_view_idx] .= weight_view_values
    mm = get_maze_mesh()
    T = eltype(data["weight_place"])
    ViewAndPlaceOccupancy{T}(data["weight_place"],data["placebin_idx"], weight_view,
                             data["viewbin_idx"], mm)
end

function ViewOccupancy(gdata::Union{GazeOnMaze,UnityRaytraceData}, mm::MazeModel)
    counts,bins,idx = compute_histogram(gdata,mm)
    ViewOccupancy(counts,bins,idx, mm)
end

function ViewOccupancyNew(gdata::Union{GazeOnMaze,UnityRaytraceData}, mm::SimpleMesh;fixations_only=false)
    ng = sum(length.(gdata.gaze) .-1 )
    gaze = zeros(3, ng)
    weight = zeros(ng)
    offset = 0
    for (_gaze, _timestamps,_fix, _fo) in zip(gdata.gaze, gdata.timestamps,gdata.fixating, gdata.fixated_object)
        _fidx = (!).(in(["HintImage","CueImage"]).(_fo[1:end-1]))
        Δt = diff(_timestamps)
        nb = length(Δt)
        if fixations_only
            weight[offset+1:offset+nb] = Δt.*_fix[1:end-1].*_fidx
            gaze[:,offset+1:offset+nb] = _gaze[:,1:end-1] # Skip the last point
        else
            weight[offset+1:offset+nb] = Δt.*_fidx
            gaze[:,offset+1:offset+nb] = _gaze[:,1:end-1] # Skip the last point
        end
        offset += nb
    end
    counts = count_on_manifold(mm, gaze, weight)
    ViewOccupancyNew(counts,mm)
end

function ViewAndPlaceOccupancy(gdata::Union{GazeOnMaze,UnityRaytraceData}, udata::UnityData, mm::SimpleMesh,m_floor::SimpleMesh;fixations_only=false, check_dist=false, )
    nt = numtrials(gdata)
    nt == numtrials(udata) || error("View and gaze data should have the same number of trials")
    #ss = Slice(x=(-12.5, 12.5), y=(-12.5, 12.5), z=(0.0, 0.0))
    #m_floor = 
    kn = KNearestSearch(mm,1)
    kn_floor = KNearestSearch(m_floor,1)
    weight_place = zeros(nelements(m_floor),nt)
    placebin_idx = Vector{Vector{Int64}}(undef, nt)
    viewbin_idx = Vector{Vector{Int64}}(undef, nt)
    weight_view = zeros(nelements(mm), size(weight_place,1),nt)
    duration_on_hint = 0.0
    for i in 1:nt
        tg, gaze,_,fixmask,fo = get_trial(gdata,i;trial_start=1)
        if isempty(tg)
            placebin_idx[i] = Int64[]
            viewbin_idx[i] = Int64[]
            continue
        end
        fixated_object = fo 
        tg .-= tg[1]
        tu,posx,posy,hd = get_trial(udata, i;trial_start=1)
        tu .-= tu[1]
        Δtu = diff(tu)
        speed = sqrt.((diff(posx).^2 .+ diff(posy).^2)./Δtu.^2)
        push!(Δtu, maximum(Δtu))
        _placebin_idx = zeros(Int64, length(tu))
        _viewbin_idx = zeros(Int64, length(tg))
        for (j,(px,py,_tu)) in enumerate(zip(posx, posy, tu))
            idx,dd = searchdists(Meshes.Point(px,py,0.0), kn_floor)
            _idx = first(idx)
            _mm = m_floor[_idx]
            Δ=mean(norm.(_mm.vertices .- centroid(_mm)))
            if (dd[1] <= Δ) || (check_dist == false)
                weight_place[_idx,i] += Δtu[j] 
                _placebin_idx[j] = _idx
            else
                continue
            end
            # find all gaze coords within this place bin 
            idx0 = searchsortedfirst(tg, _tu)
            idx1 = searchsortedlast(tg, _tu+Δtu[j])
            if _idx == 831
                @debug "trialidx" idx0:idx1
            end
            for k in idx0:idx1-1
                # do not include the hint image
                Δtt = tg[k+1]-tg[k]
                if fixated_object[k] == "HintImage"
                    duration_on_hint +=  Δtt
                    continue
                end
                pg = gaze[:,k]
                idxv,dd = searchdists(Meshes.Point(pg...),kn)
                _idxv = first(idxv)
                _mm = mm[_idxv]
                Δ=mean(norm.(_mm.vertices .- centroid(_mm)))
                if (dd[1] <= Δ) || (check_dist == false)
                    #debug
                    if _idxv == 3336 && _idx == 831
                        @debug "indices" tg[k+1]-tg[k]
                    end
                    weight_view[_idxv, _idx,i] += Δtt 
                    _viewbin_idx[k] = _idxv
                else
                    @debug "indices" _idx _idxv dd[1] Δ pg
                end
            end
        end
        placebin_idx[i] = _placebin_idx
        viewbin_idx[i] = _viewbin_idx
    end
    ViewAndPlaceOccupancy(weight_place, placebin_idx, weight_view, viewbin_idx, mm)
end

function ViewAndPlaceOccupancy(gdata::UnityRaytraceData, mm::SimpleMesh;fixations_only=false, trial_start=1,kwargs...)
    nt = numtrials(gdata)
    hd_bins = range(0.0, stop=2π, length=24)
    m_floor = Shadow("xy")(floor_topology3())
    kn = KNearestSearch(mm,1)
    kn_floor = KNearestSearch(m_floor,1)
    weight_place = zeros(Float64,nelements(m_floor),nt)
    placebin_idx = Vector{Vector{Int64}}(undef, nt)
    viewbin_idx = Vector{Vector{Int64}}(undef, nt)
    weight_view = zeros(Float64, nelements(mm), size(weight_place,1),length(hd_bins), nt)
    for i in 1:nt
        tt, gaze,pos,fixmask,fo,hd = get_trial(gdata,i;trial_start=trial_start)
        if isempty(tt)
            placebin_idx[i] = Int64[]
            viewbin_idx[i] = Int64[]
            continue
        end
        Δt = diff(tt)
        push!(Δt, maximum(Δt))
        _placebin_idx = zeros(Int64, length(tt))
        _viewbin_idx = zeros(Int64, length(tt))
        _hdbin_idx = zeros(Int64, length(tt))
        for (j,(_pos, _gaze, _fo, _hd)) in enumerate(zip(eachcol(pos), eachcol(gaze), fo,hd))
            if _fo in ["HintImage","CueImage"]
                continue
            end
            # do head direction first
            hidx = argmax(cos.(_hd .- hd_bins))
            _idx, _idxv = (0,0)
            px,py = _pos[1:2] # don't use the z-coordinate here
            # place bin
            idx,dd = searchdists(Meshes.Point(px,py), kn_floor)
            _idx = first(idx)
            _mm = m_floor[_idx]
            Δ = mean(norm.(_mm.vertices .- centroid(_mm)))
            if dd[1] <= Δ
                weight_place[_idx,i] += Δt[j] 
                _placebin_idx[j] = _idx
            else
                _idx = 0
                continue
            end

            idxv,dd = searchdists(Meshes.Point(_gaze...), kn)
            _idxv = first(idxv)
            _mm = mm[_idxv]
            Δ = mean(norm.(_mm.vertices .- centroid(_mm)))
            if dd[1] <= Δ
                weight_view[_idxv,_idx,i] += Δt[j] 
                _viewbin_idx[j] = _idxv
            else
                continue
            end
            _hdbin_idx[j] = hidx
        end
        placebin_idx[i] = _placebin_idx
        viewbin_idx[i] = _viewbin_idx
        hdbin_idx[i] = _hdbin_idx
    end
    ViewAndPlaceOccupancy(weight_place, placebin_idx, weight_view, viewbin_idx, mm)
end

function process_kwargs(::Type{JointOccupancy},h::UInt32=zero(UInt32);trial_start=1, nrefinements=(p=3, g=3),min_speed=-1, kwargs...)
    if trial_start != 1
        h = crc32c(string((:trial_start=>trial_start)),h)
    end
    if nrefinements.p != 3
        h = crc32c(string((:nrefinements_p=>nrefinements.p)),h)
    end
    if nrefinements.g != 3
        h = crc32c(string((:nrefinements_g=>nrefinements.g)),h)
    end
    if min_speed != -1
        h = crc32c(string((:min_speed=>min_speed)),h)
    end

    h
end

function get_spatial_map(jocc::JointOccupancy, nrefinements)
    m_floor =  Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
    X = zeros(nelements(m_floor))
    for (k,v) in jocc.weight 
        pidx = getindex(k, 2)
        X[pidx] += v
    end
    X
end

function get_view_map(jocc::JointOccupancy, nrefinements)
    mm = get_maze_mesh(;nrefinements=nrefinements.g)
    X = zeros(nelements(mm))
    for (k,v) in jocc.weight 
        vidx = getindex(k, 1)
        X[vidx] += v
    end
    X
end


function JointOccupancy(gdata::UnityRaytraceData, udata::UnityData;trial_start=1,nrefinements=(p=3, g=2),min_speed=-1, kwargs...)
    nt = min(numtrials(gdata), numtrials(udata))
    hd_bins = range(0.0, stop=2π, length=24)
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=nrefinements.p))
    kn_floor = KNearestSearch(m_floor,1)
    mm = get_maze_mesh(;nrefinements=nrefinements.g)
    kn = KNearestSearch(mm,1)
    weight = Dict{CartesianIndex{4},Float64}()
    aindex = Vector{Vector{CartesianIndex{3}}}(undef, nt)
    binsize = Vector{Vector{Float64}}(undef, nt)
    for i in 1:nt
        tt, gaze,pos,fixmask,fo,hd = get_trial(gdata,i;trial_start=trial_start)
        if isempty(tt)
            aindex[i] = CartesianIndex{3}[]
            binsize[i] = Float64[]
            continue
        end
        # identify anmolous time steps; these would be where the tracker couldn't track the eye, for instance
        dt = diff(tt)
        μ = mean(dt)
        σ = std(dt)
        dt = dt[dt .<= μ+3*σ]
        μ = mean(dt)
        σ = std(dt)
        tu, posx, posy, _ = Hippocampus.get_trial(udata, i;trial_start=trial_start);
        # compute speed from tu
        v = sqrt.(diff(posx).^2 + diff(posy).^2)./diff(tu)
        aindex[i] = [CartesianIndex(0,0,0) for _ in 1:length(tt)-1]
        binsize[i] = fill(NaN, length(tt)-1)
        for j in 2:size(pos,2)
            # FIXME: We sometimes have big gaps here; we need to deal with those
            Δt = tt[j] - tt[j-1]
            # heuristic
            if Δt > 0.002 # two frames lost
                continue
            end
            # figure out which tu frame we are in
            idx0 = searchsortedlast(tu, tt[j-1])
            # skip this whole frame if the speed is less than the treshold?
            if idx0 > length(v) || v[idx0] <= min_speed
                continue
            end

        #for (j,(_pos, _gaze, _fo, _hd)) in enumerate(zip(eachcol(pos), eachcol(gaze), fo,hd))
            #idea: unity uses longer time scale; perhaps the prudent thing to do is there to also include
            # udata and essentially do exactly the same as for the purely spatial occpancy
            # TODO: This is what we do for purely spatial occupancy;
            #       If this is a stationay point, do not include it.
            #       I don't know if it really makes sense to do this,
            #       but I'm adding it here to have the ability to match
            #       the purely spatial case more closely.
            _pos = pos[:,j-1]
            _gaze = gaze[:,j-1]
            _fo = fo[j-1]
            _hd = hd[j-1]
            if _fo in ["HintImage","CueImage"]
                continue
            end
            # do head direction first
            hidx = argmax(cos.(_hd .- hd_bins))
            _idx, _idxv = (0,0)
            px,py = _pos[1:2] # don't use the z-coordinate here
            if isnan(px) || isnan(py)
                continue
            end
            # place bin
            idx,dd = searchdists(Meshes.Point(px,py), kn_floor)
            _pidx = first(idx)
            _mm = m_floor[_pidx]
            Δ = mean(norm.(_mm.vertices .- centroid(_mm)))
            if dd[1] > Δ
                continue
            end

            idxv,dd = searchdists(Meshes.Point(_gaze...), kn)
            _idxv = first(idxv)
            _mm = mm[_idxv]
            Δ = mean(norm.(_mm.vertices .- centroid(_mm)))
            if dd[1] > Δ
                continue
            end
            qq = CartesianIndex(_idxv, _pidx, hidx, i)
            weight[qq] = get(weight, qq, 0.0) + Δt
            aindex[i][j-1] = CartesianIndex(_idxv, _pidx, hidx)
            binsize[i][j-1] = Δt
        end
    end
    JointOccupancy(weight,aindex, binsize)
end

function JointOccupancy(;redo=fname->false, do_save=true,kwargs...)
    fname = DPHT.filename(JointOccupancy)
    h = process_kwargs(JointOccupancy;kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    do_compute = true | redo(fname)
    if isfile(fname) && !redo(fname)
        jocc = load_jld2(JointOccupancy, fname)
        if isa(jocc, JLD2.ReconstructedMutable)
            do_compute = true
        else
            do_compute=false
            return jocc
        end
    end
    if do_compute
        udata = UnityData()
        qdata = UnityRaytraceData(;kwargs...)
        jocc = Hippocampus.JointOccupancy(qdata,udata;kwargs...)
        if do_save
            save_jld2(jocc,fname)
        end
        return jocc
    end
    # how would we reach here?
    nothing
end

function ViewAndPlaceOccupancy(;do_save=true, redo=false,kwargs...)
    fname = DPHT.filename(ViewAndPlaceOccupancy)
    if isfile(fname) && !redo
        vpp = load_jld2(ViewAndPlaceOccupancy)
    else
        mm = get_maze_mesh()
        unity_gaze_data = UnityRaytraceData()
        vpp = ViewAndPlaceOccupancy(unity_gaze_data,  mm;kwargs...)
        if do_save
            save_jld2(vpp)
        end
    end
    vpp
end

struct ViewAndPlaceRepresentation <: AbstractRepresentation{Float32,Float64}
    voc::ViewAndPlaceOccupancy{Float64}
    events::Vector{Vector{Float64}}
    placeidx::Vector{Vector{Int64}}
    viewidx::Vector{Vector{Int64}}
end

DPHT.level(::Type{ViewAndPlaceRepresentation}) = "cell"
DPHT.level(::ViewAndPlaceRepresentation) = "cell"

function ViewAndPlaceRepresentation(spikes::Spiketrain, rp::RippleData, udata::UnityData, gdata::UnityRaytraceData, voc::ViewAndPlaceOccupancy{T};fixation_only=false) where T <: Real
    sp = spikes.timestamps/1000.0 
    nt = numtrials(gdata)
    nt == numtrials(udata) || error("`gdata` and `udata` should have the same number of trials")
    events = Vector{Vector{Float64}}(undef, nt)
    viewidx = Vector{Vector{Int64}}(undef, nt)
    placeidx = Vector{Vector{Int64}}(undef, nt)
    for i in 1:nt
        tg,gaze,pos, fixmask,fo = get_trial(gdata,i)
        if isempty(tg)
            events[i] = Float64[]
            viewidx[i] = Int64[]
            placeidx[i] = Int64[]
            continue
        end
        tg .-= tg[1]
        tu,posx,posy,hd = get_trial(udata,i)
        tu .-= tu[1]

        timestamps = rp.timestamps[i,:]
        
        # find the index of of each spike in this trial
        idx0 = searchsortedfirst(sp, timestamps[1])
        idx1 = searchsortedlast(sp, timestamps[3])

        sp_trial = sp[idx0:idx1] .- timestamps[1]
        nspikes = idx1-idx0+1
        trialevents = zeros(Float64, nspikes)
        _viewidx = zeros(Int64, nspikes)
        _placeidx = zeros(Int64, nspikes)
        js = 1
        for j in 1:nspikes
            kg = searchsortedlast(tg,sp_trial[j])
            ku = searchsortedlast(tu,sp_trial[j])
            # check view and place bins
            if (0 < kg <= size(gaze,2) && (fixmask[kg] || !fixation_only)) && (0 < ku <= length(posx))
                #if (voc.placebin_idx[i][ku] != 0) && (voc.viewbin_idx[i][kg] != 0)
                trialevents[js] = sp_trial[j]
                _viewidx[js] = voc.viewbin_idx[i][kg]
                _placeidx[js] = voc.placebin_idx[i][ku]
                js += 1
                #end
            end
        end
        events[i] = trialevents[1:js-1]
        viewidx[i] = _viewidx[1:js-1]
        placeidx[i] = _placeidx[1:js-1]
    end
    ViewAndPlaceRepresentation(voc, events, placeidx, viewidx)
end


struct ViewAndPlaceRepresentationNew <: AbstractRepresentation{Float32,Float64}
    events::Vector{Vector{Float64}}
    placeviewidx::Vector{Vector{Int64}}
end

function Base.merge(vpv1::T, vpv2::T) where T <: ViewAndPlaceRepresentationNew
    (nt1,nt2) = length.((vpv1.events,vpv2.events))
    nt = nt1+nt2
    events = Vector{Vector{Float64}}(undef, nt)
    placeviewidx = Vector{Vector{Int64}}(undef, nt)
    events[1:nt1] .= vpv1.events
    events[nt1+1:nt] .= vpv2.events
    placeviewidx[1:nt1] .= vpv1.placeviewidx
    placeviewidx[nt1+1:nt] .= vpv2.placeviewidx
    T(events, placeviewidx)
end

numtrials(x::ViewAndPlaceRepresentationNew) = length(x.events)

DPHT.level(::Type{ViewAndPlaceRepresentationNew}) = "cell"
DPHT.level(::ViewAndPlaceRepresentationNew) = "cell"
DPHT.filename(::Type{ViewAndPlaceRepresentationNew}) = "view_and_place_representation.jld2"

function process_kwargs(::Type{ViewAndPlaceRepresentationNew},h::UInt32=zero(UInt32);trial_start=2,kwargs...)
    if trial_start != 2
        h = crc32c(string((:trial_start=>trial_start)),h)
    end
    return h
end

function get_binned_data(binidx::Vector{Vector{Int64}}, vpvrp::ViewAndPlaceRepresentationNew)
    nt = length(vpvrp.placeviewidx)
    spikecounts = Vector{Vector{Float64}}(undef, nt)
    for i in 1:nt
        if !isassigned(binidx, i)
            continue
        end
        bidx = binidx[i]
        _spikecounts = zeros(maximum(bidx))
        placeviewidx = vpvrp.placeviewidx[i]
        for pvi in placeviewidx
            _spikecounts[bidx[pvi]] += 1.0
        end
        spikecounts[i] = _spikecounts
    end
    spikecounts
end

function ViewAndPlaceRepresentationNew(spikes::Spiketrain, rp::RippleData, gdata::UnityRaytraceData,edata;kwargs...)
    sp = spikes.timestamps/1000.0 
    ViewAndPlaceRepresentationNew(sp, rp,gdata,edata;kwargs...)
end

function matchtrials(rpdata::RippleData, edata::EyelinkData)
    ntp = numtrials(rpdata)
    nte = numtrials(edata)
    idx = fill(0, nte)
    for i in 1:nte 
        j = i
        if any(ismissing.(edata.triggers[i,:]))
            continue
        end
        while (j < ntp) && (edata.triggers[i,:] != rpdata.triggers[j,:])
            j += 1
        end
        idx[i] = j
    end
    idx
end

function ViewAndPlaceRepresentationNew(sp::AbstractVector{T}, rp::RippleData, gdata::UnityRaytraceData,edata::Union{EyelinkData,Nothing}=nothing;fixation_only=false,trial_start=2,kwargs...) where T <: Real
    # TODO: Implement Spiketrain shuffling
    nt = numtrials(gdata)
    if nt < size(rp.timestamps,1) 
        if edata !== nothing
            tidx = matchtrials(rp, edata)
        else
            @show pwd()
            error("Number of trials in `rp` and `qdata` does not match. `rp` has $(numtrials(rp)) trials while `qdata` has $(nt) trials.")
        end
    else
        tidx = 1:nt
    end
    events = Vector{Vector{Float64}}(undef, nt)
    placeviewidx = Vector{Vector{Int64}}(undef, nt)
    for i in 1:nt
        tg,gaze,pos, fixmask,fo = get_trial(gdata,i;trial_start=trial_start)
        if isempty(tg)
            events[i] = Float64[]
            placeviewidx[i] = Int64[]
            continue
        end
        tg .-= tg[1]
        timestamps = rp.timestamps[tidx[i],:]
        
        # find the index of of each spike in this trial
        idx0 = searchsortedfirst(sp, timestamps[trial_start])
        idx1 = searchsortedlast(sp, timestamps[3])

        sp_trial = sp[idx0:idx1] .- timestamps[trial_start]
        nspikes = idx1-idx0+1
        trialevents = zeros(Float64, nspikes)
        _placeviewidx = zeros(Int64, nspikes)
        js = 1
        kg = 1
        for spj in sp_trial 
            _tg = @view tg[kg:end]
            _kg = searchsortedlast(_tg,spj)
            kg += _kg-1 
            if (0 < kg < size(gaze,2) && (fixmask[kg] || !fixation_only))
                #if (voc.placebin_idx[i][ku] != 0) && (voc.viewbin_idx[i][kg] != 0)
                trialevents[js] = spj
                _placeviewidx[js] = kg
                js += 1
                #end
            end
        end
        events[i] = trialevents[1:js-1]
        placeviewidx[i] = _placeviewidx[1:js-1]
    end
    ViewAndPlaceRepresentationNew(events, placeviewidx)
end

function ViewAndPlaceRepresentationNew(;redo::Function=fname->false, do_save=true, kwargs...)
    fname = DPHT.filename(ViewAndPlaceRepresentationNew)
    h = process_kwargs(ViewAndPlaceRepresentationNew;kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    if !redo(fname) && isfile(fname) 
        vprp = load_jld2(ViewAndPlaceRepresentationNew, fname)
    else
        sp = Spiketrain()
        rp = cd(DPHT.process_level(RippleData)) do
            RippleData()
        end
        unity_gaze_data,edata = cd(DPHT.process_level("session")) do
            gdata = UnityRaytraceData(;kwargs...)
            edata = EyelinkData()
            gdata, edata
        end
        vprp = ViewAndPlaceRepresentationNew(sp, rp, unity_gaze_data,edata;kwargs...)
        if do_save
            save_jld2(vprp, fname)
        end
    end
    vprp
end

function Makie.convert_arguments(::Type{<:Scatter}, vpvrp::ViewAndPlaceRepresentationNew, unity_data::UnityRaytraceData)
    points = Point2f[]
    for i in 1:length(vpvrp.placeviewidx)
        append!(points, Point2f.(eachcol(unity_data.position[i][:,vpvrp.placeviewidx[i]])))
    end
    S.Scatter(points)
end

function Makie.convert_arguments(::Type{<:Scatter}, vpvrp::ViewAndPlaceRepresentationNew, unity_data::UnityRaytraceData, jocc::JointOccupancy)
    goodbinidx = get_goodbins(jocc)
    func = in(goodbinidx)
    points = Point2f[]
    for i in 1:length(vpvrp.placeviewidx)
        pvidx = vpvrp.placeviewidx[i]
        fidx = findall(ii->func(getindex(ii,2)), jocc.index[i][pvidx])
        append!(points, Point2f.(eachcol(unity_data.position[i][:,pvidx[fidx]])))
    end
    S.Scatter(points)
end

function get_spike_counts(vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy,nbins::Union{Integer, Nothing}=nothing)
    goodbinidx = get_goodbins(jocc)
    func = in(goodbinidx)
    if nbins === nothing
        nbins = maximum(getindex.(collect(keys(jocc.weight)),2))
    end
    Z = zeros(nbins)
    for i in 1:length(vpvrp.placeviewidx)
        pvidx = vpvrp.placeviewidx[i]
        pidx = getindex.(jocc.index[i][pvidx],2)
        fidx = findall(func, pidx)
        Z[pidx[fidx]] .+= 1.0
    end
    Z
end


# TODO: Verify that this actually works.
function compute_speed_old(pos::Matrix{T}, timestamp::Array{T}, binidx::Vector{Int64},bmax=maximum(binidx)) where T <: Real
    if isempty(binidx)
        return fill(NaN, bmax) 
    end
    ds = zero(T)
    dt = zero(T) 
    t0 = timestamp[1] 
    p0 = pos[:,1]
    vv = zeros(bmax)
    current_b = binidx[1] 
    for (p,t,b) in zip(eachcol(pos)[2:end], timestamp[2:end], binidx[2:end])
        if b == 0
            continue
        end
        if b == current_b
            ds += norm(p-p0)
            dt += t-t0
        else
            if current_b > 0
                vv[current_b] += ds/dt
            end
            ds = zero(T)
            dt = zero(T)
            current_b = b
        end
        t0 = t
        p0 .= p
    end
    vv
end

function compute_speed(pos::Matrix{T}, timestamp::Array{T}, binidx::Vector{Int64},bmax=maximum(binidx)) where T <: Real
    if isempty(binidx)
        return fill(NaN, bmax) 
    end
    ds = zero(T)
    dt = zero(T) 
    t0 = timestamp[1] 
    p0 = pos[:,1]
    vv = zeros(bmax)
    vmin = zeros(bmax)
    vmax = zeros(bmax)
    nn = fill(0, bmax)
    for (p,t,b) in zip(eachcol(pos)[2:end], timestamp[2:end], binidx[1:end-1])
        if b > 0
            ds = norm(p-p0)
            dt = t-t0
            v = ds/dt
            vv[b] += v
            nn[b] += 1
            vmin[b] = min(vmin[b],v)
            vmax[b] = max(vmax[b],v)
        end
        t0 = t
        p0 .= p
    end
    vv./nn
end

function compute_speed(pos::Vector{Matrix{T}}, timestamp::Vector{Vector{T}}, binidx::Vector{Vector{Int64}},bmax=maximum(maximum.(binidx))) where T <: Real
    vv = zeros(bmax, length(timestamp))
    for i in 1:size(vv,2)
        if isempty(timestamp[i])
            continue
        end
        vv[:,i] = compute_speed(pos[i], timestamp[i], binidx[i], bmax)
    end
    vv
end

function compute_speed(pos::Matrix{T}, timestamp::Vector{T}, window::Integer=1) where T <: Real
    nb = size(pos,2)
    nb == length(timestamp) || error("Inconsistent sizes. `size(pos)=$(size(pos))` but `length(timestamp)=$(length(timestamp))")
    # sliding window
    m = nb - window+1
    vv = zeros(T, m)
    for i in 1:m
        a = sum(diff(pos[:,i:i+window-1],dims=2),dims=2)
        b = sum(diff(timestamp[i:i+window-1]))
        vv[i] = norm(a./b)
    end
    vv
end

function ViewAndPlaceRepresentation(;redo=false,do_save=true)
    sp = Spiketrain()
    rp = cd(DPHT.process_level(RippleData)) do
        RippleData()
    end
    udata = cd(DPHT.process_level(UnityData))  do
        UnityData()
    end
    vpp = cd(DPHT.process_level(ViewAndPlaceOccupancy)) do
        ViewAndPlaceOccupancy()
    end
    unity_gaze_data = cd(DPHT.process_level(UnityRaytraceData)) do
        UnityRaytraceData()
    end
    vprp = ViewAndPlaceRepresentation(sp, rp,udata, unity_gaze_data, vpp)
end

function create_path(posx2::AbstractVector{T}, posy::AbstractVector{T}) where T <: Real
    p = [(posx[1], posy[1])]
    for j in 2:length(posx)
        pn = (posx[j], posy[j])
        if pn !== p[end]
            push!(p, pn)
        end
    end
    p 
end

function explore(vvp::ViewAndPlaceOccupancy{<:Real},idxpath::Union{Vector{Int64},Nothing}=nothing;floor_offset=-10.0)
    mm = vvp.mm
    ss = Slice(x=(-12.5, 12.5), y=(-12.5, 12.5), z=(0.0, 0.0))
    m_floor = ss(mm) 
    # this is kind of hacking; find the minimum distance between elements of the floor
    Δ = minimum(norm.(diff(centroid.(m_floor))))
    kn_floor = KNearestSearch(m_floor,1) 
    fig = Figure()
    lscene = LScene(fig[1,1])

    cc1 = cameracontrols(lscene.scene)
    lookat0 = cc1.lookat[]
    eyepos0 = cc1.eyeposition[]
    upvector0 = cc1.upvector[]
    #cc0 = Makie.Camera3D(lscene.scene, projectiontype = Makie.Perspective, rotation_center=:eyeposition, center=false)
    ii = Observable(1)

    _tcolor = fill(NaN, size(vvp.weight_view,1))
    _tcolor .= vvp.weight_view[:,1]
    _alpha = fill(1.0, length(_tcolor))
    _alpha[_tcolor.==0] .= 0.0
    tcolor = Observable(_tcolor)
    alpha = Observable(_alpha)
    pp = coords(centroid(m_floor[ii[]]))

    point = Observable(Point3f(pp.x.val, pp.y.val, pp.z.val))
    fpoint = Observable(Point3f(pp.x.val, pp.y.val, pp.z.val))
    fp = false
    on(ii) do _ii
        if 0 < _ii <= size(vvp.weight_view,2)
            _tcolor  .= vvp.weight_view[:,_ii]
            fill!(_alpha, 1.0)
            _alpha[_tcolor.==0] .= 0.0
            tcolor[] = _tcolor
            alpha[] = _alpha
            pp = coords(centroid(m_floor[ii[]]))
            point[] = Point3f(pp.x.val, pp.y.val, 1.0)
            fpoint[] = Point3f(pp.x.val, pp.y.val, floor_offset)
            if fp
                # also update the camera
                cc1.eyeposition[] = point[]
                cc1.lookat[] = point[] + Makie.Vec(1.0, 0.0, 0.0)
                cc1.upvector[] = Makie.Vec(0.0, 0.0, 1.0)
                update_cam!(lscene.scene, cc1)
            end
        end
    end
    ii[] = 1
    viz!(lscene, vvp.mm;showsegments=true,color=tcolor,alpha=alpha)
    if idxpath !== nothing
        # also plot the path
        pth = centroid.(mm[idxpath])
        pth_points = [Point3f(p.coords.x.val, p.coords.y.val, p.coords.z.val) for p in pth]
        scatter!(lscene, pth_points, color=:black)
    end
    #m_floor2 = Meshes.Translate(0.0, 0.0, floor_offset)(Shadow("xy")(m_floor))

    #viz!(lscene, m_floor2;showsegments=true, alpha=0.0)
    scatter!(lscene, point, color=:red)
    scatter!(lscene,fpoint,color=:red)
    j = 1
    on(events(lscene.scene).keyboardbutton, priority=20) do event
            if ispressed(lscene.scene, Keyboard.c)
                fp = ~fp
                if fp
                    cc1.eyeposition[] = point[]
                    cc1.lookat[] = point[] + Makie.Vec(1.0, 0.0, 0.0)
                    cc1.upvector[] = Makie.Vec(0.0, 0.0, 1.0)
                else
                    cc1.eyeposition[] = eyepos0 
                    cc1.lookat[] = lookat0
                    cc1.upvector[] = upvector0
                end
                update_cam!(lscene.scene, cc1)
            end
            if idxpath === nothing
                μ = centroid(mm[ii[]])
                v = (0.0, 0.0, 0.0).*Unitful.m
                if ispressed(lscene.scene, Keyboard.up)
                    v = (0.0*Unitful.m, Δ, 0.0*Unitful.m)
                elseif ispressed(lscene.scene, Keyboard.down)
                    v = (0.0*Unitful.m, -Δ, 0.0*Unitful.m)
                elseif ispressed(lscene.scene, Keyboard.left)
                    v = (-Δ, 0.0*Unitful.m, 0.0*Unitful.m)
                elseif ispressed(lscene.scene, Keyboard.right)
                    v = (Δ, 0.0*Unitful.m, 0.0*Unitful.m)
                end
                μ1 = Meshes.Translate(v...)(μ)
                _idx,dd = searchdists(μ1, kn_floor)
                if dd[1] <= Δ
                    ii[] = first(_idx)
                end
            else
                if ispressed(lscene.scene, Keyboard.up)
                    j = min(j+1, length(idxpath))
                elseif ispressed(lscene.scene, Keyboard.down)
                    j = max(j-1, 1)
                end
                ii[] = idxpath[j]
            end

        end
    fig
end

function ViewOccupancy(;do_save=true, redo=false)
    fname = DPHT.filename(ViewOccupancy)
    if !redo && isfile(fname)
        vo = DPHT.load(ViewOccupancy)
    else
        mm = MazeModel()
        gdata = UnityRaytraceData()
        vo = ViewOccupancy(gdata,mm)
        if do_save
            DPHT.save(vo)
        end
    end
    vo
end

function ViewOccupancyNew(;do_save=true, redo=false,kwargs...)
    fname = DPHT.filename(ViewOccupancyNew)
    if !redo && isfile(fname)
        vo = DPHT.load(ViewOccupancyNew)
    else
        points,cnx = maze_topology3()
        mm = SimpleMesh(points, connect.(cnx))
        mm2 = refine(refine(refine(mm, QuadRefinement()), QuadRefinement()),QuadRefinement())
        mm2 = SimpleMesh(mm2.vertices, convert(HalfEdgeTopology, mm2.topology))
        gdata = UnityRaytraceData()
        vo = ViewOccupancyNew(gdata,mm2;kwargs...)
        if do_save
            save_jld2(vo)
        end
    end
    vo
end

function Makie.convert_arguments(voc::ViewOccupancy, mm::MazeModel)
    
end

function create_axis(obj::ViewOccupancy, fig;kwargs...)
    axtype = get_axis_type(ViewOccupancy)
    ax = create_axis(axtype,fig;kwargs...)
end

function visualize!(lscene, voc::ViewOccupancy;kwargs...)
    colors = get_maze_colors(voc.mm,voc.counts;kwargs...)
    visualize!(lscene, voc.mm;color=colors,kwargs...)
end


struct ViewMapOld
    counts::Dict
    bins::Dict
    occupancy::Dict
    mm::MazeModel
end

struct ViewMap{T<:Real}
    xbins::AbstractVector{T}
    ybins::AbstractVector{T}
    zbins::AbstractVector{T}
    weight::Array{T,3}
    occupancy::Array{T,3}
end

struct ViewMapNew{T<:Real} <: AbstractMap
    mm::SimpleMesh
    weight::Vector{T}
    occupancy::Vector{T}
end

DPHT.filename(::Type{ViewMapNew}) = "view_map.jld2"
DPHT.filename(::Type{ViewMapNew{T}}) where T <: Real = "view_map.jld2"
DPHT.level(::Type{ViewMapNew}) = "cell"
DPHT.level(::Type{ViewMapNew{T}}) where T <: Real = "cell"

function compute_skaggs_sic(sm::ViewMapNew)
    weight = sm.weight
    λ = weight./sm.occupancy
    compute_skaggs_sic(λ, sm.occupancy)
end

"""
Joint map 
"""
struct JointMap{T<:Real} <: AbstractMap
    weight::Vector{T}
    occupancy::Vector{T}
    index::Vector{CartesianIndex{4}}
    dims::Vector{Int64}
end

function Base.merge(jm1::JointMap{T}, jm2::JointMap{T}) where T <: Real
    @assert jm1.dims == jm2.dims
    # the last element of each `index` is the trial index
    nt = maximum(getindex.(jm1.index, 4))
    # add this number to the last index of `jm2`
    index2 = [CartesianIndex(i,j,k,nt+l) for (i,j,k,l) in Tuple.(jm2.index)]
    index = [jm1.index;index2]
    weight = [jm1.weight;jm2.weight]
    occupancy = [jm1.occupancy;jm2.occupancy]
    JointMap{T}(weight, occupancy, index, jm1.dims)
end

function JointMap(weight::Vector{T}, occupancy::Vector{T}, index) where T <: Real
    ng = maximum(getindex.(index,1))
    np = maximum(getindex.(index,2))
    nh = maximum(getindex.(index,3))
    JointMap{T}(weight, occupancy, index, [ng,np,nh])
end

# TODO: Make a version of this that does not accumulate within spatial location across a trial,
#       and across trials, but rather combines contiguos visitations to the same bin
function get_num_spikes(vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy,qidx::Vector{CartesianIndex{4}};shuffle_place=false, shuffle_view=false)
    nt = length(vpvrp.events)
    cc = Dict{CartesianIndex{4}, Int16}()
    for i in 1:nt
        if isempty(jocc.index[i])
            continue
        end
        if shuffle_view || shuffle_place
            #kw = filter(q->q!=CartesianIndex(0,0,0), jocc.index[i])
            kw = filter(qi->qi[4]==i,qidx)
            view_idx = getindex.(kw,1)
            place_idx = getindex.(kw,2)
            hd_idx = getindex.(kw,3)
        end
        for _idx in  vpvrp.placeviewidx[i]
            aidx = jocc.index[i][_idx]
            vidx,pidx,hidx = Tuple(aidx) 
            if (vidx == 0 || pidx ==0) || (hidx==0)
                continue
            end
            if shuffle_place
                # grab a random place index that occurs with the given vidx and hidx
                pidx = rand(place_idx[(view_idx.==vidx).&(hd_idx.==hidx)])
            end
            if shuffle_view
                #grab a random view index that occurs with the given pidx and hidx
                vidx = rand(view_idx[(place_idx.==pidx).&(hd_idx.==hidx)])
            end
            qq = CartesianIndex(vidx,pidx,hidx,i)
            cc[qq] = get(cc, qq, zero(Int16)) + one(Int16)
        end
    end
    cc
end

struct SpikeCountPerSpatialBin
    spikecounts::Vector{Vector{Float64}}
    bins::Vector{Vector{Int64}}
    trialidx::Vector{Int64}
end

function process_kwargs(::Type{SpikeCountPerSpatialBin},h::UInt32=zero(UInt32);correct_only=true, correct_after_correct_only=false, binsize::Union{Float64, Nothing}=nothing, kwargs...)
    h = process_kwargs(JointMap,h;kwargs...)
    if correct_only
        h = crc32c(string(:correct_only=>correct_only),h)
    end
    if correct_after_correct_only
        h = crc32c(string(:correct_after_correct_only=>correct_after_correct_only),h)
    end
    if binsize !== nothing
        h = crc32c(string(:binsize=>binsize),h)
    end
    h
end

function DPHT.filename(::Type{SpikeCountPerSpatialBin};kwargs...)
    fname = "spike_count_per_spatial_bin.jld2"
    h = process_kwargs(SpikeCountPerSpatialBin;kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    fname
end

struct SpikeCountPerGazeBin
    spikecounts::Vector{Vector{Float64}}
    bins::Vector{Vector{Int64}}
end

function process_kwargs(::Type{SpikeCountPerGazeBin},h::UInt32=zero(UInt32);recategorize_bins=false, correct_only=false, correct_after_correct_only=false, do_compress_trajectories=true, kwargs...)
    if recategorize_bins
        h = crc32c(string(:recategorize_bins=>recategorize_bins),h)
    end
    if correct_only
        h = crc32c(string(:correct_only=>correct_only),h)
    end
    h = crc32c(string(:correct_after_correct_only=>correct_after_correct_only),h)
    h = crc32c(string(:do_compress_trajectories=>do_compress_trajectories),h)
    h = process_kwargs(JointMap,h;kwargs...)
end

function DPHT.filename(::Type{SpikeCountPerGazeBin};kwargs...)
    fname = "spike_count_per_gaze_bin.jld2"
    h = process_kwargs(SpikeCountPerGazeBin;kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    fname
end

Base.getindex(qidx::CartesianIndex{N}, ::Type{SpikeCountPerSpatialBin}) where N = getindex(qidx,2)
Base.getindex(qidx::CartesianIndex{N}, ::Type{SpikeCountPerGazeBin}) where N = getindex(qidx,1)
get_mesh(::Type{SpikeCountPerSpatialBin}, nrefinements) = get_mesh(SpatialResponseFields, nrefinements)
get_mesh(::Type{SpikeCountPerGazeBin}, nrefinements) = get_mesh(GazeResponseFields, nrefinements)

function get_num_spikes_per_spatial_bin(vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy,qidx::Vector{CartesianIndex{4}};kwargs...)
    get_num_spikes_per_bin(SpikeCountPerSpatialBin, vpvrp, jocc, qidx;kwargs...)
end

function get_num_spikes_per_gaze_bin(vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy,qidx::Vector{CartesianIndex{4}};kwargs...)
    get_num_spikes_per_bin(SpikeCountPerGazeBin, vpvrp, jocc, qidx;kwargs...)
end

function aggregate_bins(bins::AbstractVector{T}, binsize::T) where T <: Real
    idx = Vector{Int64}[]
    push!(idx, Int64[])
    bs_acc = 0.0
    for (ii, bs) = enumerate(bins)
        if !isfinite(bs)
            continue
        end
        if bs_acc > binsize
            bs_acc = 0.0
            push!(idx, [ii])
        else
            bs_acc += bs
            push!(idx[end], ii)
        end
    end
    idx
end

function get_num_spikes_per_bin(::Type{T}, vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy,qidx::Vector{CartesianIndex{4}};binsize::Union{Nothing,Float64}=nothing, do_compress_trajectories=true, shuffle_place=false, shuffle_view=false, recategorize_bins=false,correct_only=false, kwargs...) where T <: Union{SpikeCountPerGazeBin, SpikeCountPerSpatialBin}
    nt = length(vpvrp.events)
    trajectories = Vector{Vector{Int64}}(undef,nt)
    spike_counts = Vector{Vector{Int64}}(undef, nt)
    ffq = in(qidx)
    _getindex(q) = getindex(q, T)
    mm = get_mesh(T, get(kwargs, :nrefinements, (p=0,g=0))) 
    categorize_bins(bidx) = categorize(bidx,mm)
    for i in 1:nt
        if isempty(jocc.index[i])
            trajectories[i] = Int64[]
            spike_counts[i] = Int64[]
            continue
        end
        # TODO: This is no good
        jidx = findall(_idx->!ffq(CartesianIndex(_idx[1], _idx[2], _idx[3], i)), jocc.index[i])
        _pidx = _getindex.(jocc.index[i])
        if recategorize_bins
            pidx = categorize_bins(_pidx)
        else
            pidx = _pidx
        end
        pidx[jidx] .= 0
        ff = in(vpvrp.placeviewidx[i])
        if do_compress_trajectories
            trajectories[i],idx = compress_trajectory(pidx;ignore_values=[0])
        else
            # compress based on binsize
            if binsize !== nothing
                idx = aggregate_bins(jocc.binsize[i], binsize)
                trajectories[i] = [isempty(_idx) ? 0 : mode(pidx[_idx]) for _idx in idx]
            else
                trajectories[i] = pidx
                idx = 1:length(pidx)
            end
        end
        _spike_counts = zeros(length(idx))
        for (jj,_idx) in enumerate(idx)
            _spike_counts[jj] += sum(ff.(_idx))
        end
        spike_counts[i] = _spike_counts
    end
    spike_counts, trajectories
end

function get_num_spikes_per_bin(::Type{T};redo=fname->false, do_save=true, kwargs...) where T <: Union{SpikeCountPerSpatialBin, SpikeCountPerGazeBin}
    fname = DPHT.filename(T;kwargs...)
    if !redo(fname) && isfile(fname)
        obj = load_jld2(T, fname)
    else
        jocc,qdata = cd(DPHT.process_level("session")) do
            jocc = JointOccupancy(;kwargs...)
            qdata = UnityRaytraceData(raytrace_fname="unityfile_eyelink_new.csv";redo=fname->false)
            jocc, qdata
        end
        jocc_filtered= JointFilteredOccupancy(jocc,qdata;kwargs...)
        vpvrp = ViewAndPlaceRepresentationNew(;redo=fname->false,do_save=true,kwargs...)
        spikecounts,trajectories = get_num_spikes_per_bin(T, vpvrp, jocc, jocc_filtered.index;kwargs...)
        # TODO: Use correct after correct here
        if get(kwargs, :correct_only, false) || get(kwargs, :correct_after_correct_only, false)
            udata = cd(DPHT.process_level("session")) do
                UnityData()
            end
            cidx = round.(Int64, floor.(udata.triggers[:,3]./10)) .== 3
            if get(kwargs, :correct_after_correct_only, false)
                cidx = findall(cidx[2:end].&cidx[1:end-1]) .+ 1
            end
        else
            cidx = 1:length(spikecounts)
        end  
        obj = T(spikecounts[cidx], trajectories[cidx], cidx)
        if do_save
            save_jld2(obj,fname;kwargs...)
        end
    end
    obj
end

function process_kwargs(::Type{JointMap},h::UInt32=zero(UInt32);min_place_duration=0.05, min_place_obs=5, min_view_duration=0.02, min_view_obs=5, trial_start=2, min_speed=1, nrefinements=(p=3,g=2),use_trials=:all, kwargs...)
    if min_place_duration != 0.05
        h = CRC32c.crc32c(string(min_place_duration=>min_place_duration),h)
    end
    if min_place_obs != 5
        h = CRC32c.crc32c(string(min_place_obs=>min_place_obs),h)
    end
    if min_view_duration != 0.02
        h = CRC32c.crc32c(string(min_view_duration=>min_view_duration),h)
    end
    if min_view_obs != 5
        h = CRC32c.crc32c(string(min_view_obs=>min_view_obs),h)
    end
    if min_speed != 1
        h = CRC32c.crc32c(string(min_speed=>min_speed),h)
    end
    if trial_start != 2
        h = CRC32c.crc32c(string(trial_start=>trial_start),h)
    end
    h = CRC32c.crc32c(string(nrefinements=>nrefinements),h)
    if use_trials != :all
        h = CRC32c.crc32c(string(:use_trials=>use_trials),h)
    end
    h
end

function dependencies(::Type{JointMap})
    [ViewAndPlaceRepresentationNew, JointOccupancy, UnityRaytraceData]
end

function JointMap(sptrain::Spiketrain, rp::RippleData, jocc::JointOccupancy,unity_gaze_data::UnityRaytraceData;kwargs...)
    jocc_filtered = JointFilteredOccupancy(jocc,unity_gaze_data;kwargs...)
    vpvrp = ViewAndPlaceRepresentationNew(sptrain/1000.0,rp,unity_gaze_data;kwargs...)
    JointMap(vpvrp, jocc, jocc_filtered;use_trials=use_trials)
end

"""
Map the spikes represented by `vpvrp` onto the place, gaze and hd spaces
"""
function JointMap(vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy,unity_gaze_data::UnityRaytraceData;kwargs...)
    joccf = JointFilteredOccupancy(jocc,unity_gaze_data;kwargs...)
    JointMap(vpvrp, jocc, joccf)
end

function JointMap(spiketimes::AbstractVector{<:Number}, rpdata::RippleData, jocc::JointOccupancy,unity_gaze_data::UnityRaytraceData;kwargs...)
    joccf = JointFilteredOccupancy(jocc,unity_gaze_data;kwargs...)
    vpvrp = ViewAndPlaceRepresentationNew(spiketimes, rpdata, unity_gaze_data;kwargs...)
    JointMap(vpvrp, jocc, joccf)
end

function JointMap(vpvrp::ViewAndPlaceRepresentationNew, jocc::JointOccupancy,jocc_filtered::JointFilteredOccupancy;shuffle_place=false, shuffle_view=false, use_trials=:all, kwargs...)
    qidx = jocc_filtered.index
    cc = get_num_spikes(vpvrp, jocc,qidx;shuffle_place=shuffle_place, shuffle_view=shuffle_view)
    # which trials should we use?
    nt = length(jocc.index)
    if use_trials == :firstHalf
        trialidx = 1:div(nt,2)
    elseif use_trials == :secondHalf
        trialidx = (div(nt,2)+1):nt
    elseif isa(use_trials, AbstractVector{Int64})
        trialidx = use_trials
    else
        trialidx = 1:nt
    end
    f = in(trialidx)
    fidx = findall(q->f(q[4]),qidx)
    qidx = qidx[fidx]
    nspikes = zeros(Int16, length(qidx))
    nincluded = 0
    for (ii,k) in enumerate(qidx)
        if k in keys(cc)
            nspikes[ii] = cc[k]
            nincluded += cc[k]
        end
    end
    @debug nincluded sum(values(nspikes))
    nrefinements = get(kwargs, :nrefinements, (p=3, g=2))
    ng = nrefinements.g
    np = nrefinements.p
    nh = 1 
    JointMap(Float64.(nspikes), jocc_filtered.weight[fidx], qidx,[ng,np,nh])
end

function DPHT.filename(::Type{JointMap};kwargs...)
    fname = "joint_map.jld2"
    h = process_kwargs(JointMap;kwargs...)
    if h > 0
        hs = string(h,base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2") 
    end
    fname
end

function compute_obj(::Type{T};kwargs...) where T
    fname = DPHT.filename(T;kwargs...)
    do_compute = false 
    redo = get(kwargs, :redo, fname->false)
    do_save = get(kwargs, :do_save,true)
    if !redo(fname) && isfile(fname)
        obj = load_jld2(T, fname)
        if typeof(obj) <: JLD2.ReconstructedMutable 
            do_compute = true
        else
            do_compute = false
            return obj
        end
    else
        do_compute = true
    end
    if do_compute
        cwd = pwd()
        session_path = DPHT.get_level_path("session")
        # we cheat a bit here
        parts = splitpath(session_path)
        is_multisession = false
        if occursin("combined", parts[end])
            is_multisession = true
            sessiondirs = cd(session_path) do
                # go into each session and load objects
                sessiondirs = process_combined_session()
            end
            nsessions = length(sessiondirs)
            objs = Vector{T}(undef, nsessions)
            for (ii,sd) in enumerate(sessiondirs)
                _sd = last(splitpath(sd))
                dir_new = replace(cwd, parts[end]=>_sd)
                # patch in 
                objs[ii] = cd(dir_new) do
                   T(;kwargs...) 
                end
            end
            obj = reduce(merge, objs)
            if do_save
                save_jld2(obj, fname)
            end
        else
            obj = T(;kwargs...)
        end
        return obj
    end
end

function JointMap(;redo::Function=fname->false, do_save=true, skip_error=false, kwargs...)
    fname = DPHT.filename(JointMap;kwargs...)
    if !redo(fname) && isfile(fname)
        jm = load_jld2(JointMap, fname)
        if !isa(jm, JointMap)
            jm = JointMap(jm.weight, jm.occupancy, jm.index)
        end
    else
        # TODO: Detect whether we are in a merged session
        session_path = DPHT.get_level_path("session")
        # we cheat a bit here
        parts = splitpath(session_path)
        if occursin("combined", parts[end])
            is_multisession = true
            sessiondirs = cd(session_path) do
                # go into each session and load objects
                sessiondirs = process_combined_session()
            end
            nsessions = length(sessiondirs)
            # compute/get all dependencies
            jms = Vector{JointMap}(undef, nsessions)
            qdata_objs = Vector{UnityRaytraceData}(undef, nsessions)
            rp_objs = Vector{RippleData}(undef, nsessions)
            jocc_objs = Vector{JointOccupancy}(undef, nsessions)
            jocc_filtered_objs = Vector{JointFilteredOccupancy}(undef, nsessions)
            fidx = trues(nsessions)
            for (ii,sd) in enumerate(sessiondirs)
                _sd = last(splitpath(sd))
                celldir_new = replace(pwd(), parts[end]=>_sd)
                # patch in 
                sessiondir = replace(session_path, "session_combined"=>_sd)
                rp_objs[ii],qdata_objs[ii],jocc_objs[ii], jocc_filtered_objs[ii] = cd(sessiondir) do
                    rp = RippleData()
                    qd = UnityRaytraceData(;kwargs...)
                    jocc = JointOccupancy(;redo=fname->false, kwargs...)
                    jocc_filtered = JointFilteredOccupancy(jocc,qd;kwargs...)
                    rp,qd,jocc, jocc_filtered
                end
                sp = cd(celldir_new) do
                    sp = Spiketrain()
                end
                try
                    jms[ii] = JointMap(sp.timestamps/1000.0, rp_objs[ii], jocc_objs[ii], qdata_objs[ii];kwargs...)
                catch ee
                    fidx[ii] = false
                    @show sd
                    if !skip_error
                        rethrow(ee)
                    end
                end
            end
            jm = reduce(merge, jms[fidx])
        else
            vpvrp = ViewAndPlaceRepresentationNew(;redo=redo, do_save=do_save, kwargs...)
            jocc,jocc_filtered= cd(DPHT.process_level("session")) do
                jocc = JointOccupancy(;kwargs...)
                unity_gaze_data = UnityRaytraceData(;kwargs...)
                jocc_filtered = JointFilteredOccupancy(jocc,unity_gaze_data;kwargs...)
                jocc, jocc_filtered
            end
            jm = JointMap(vpvrp,jocc,jocc_filtered;kwargs...)
        end
        if do_save
            save_jld2(jm, fname)
        end
    end
    jm
end

function get_maps(jm::JointMap;)
    #TODO: Make this more general;optionally include head direction as well
   m_floor = Shadow("xy")(floor_topology3(;nrefinements=jm.dims[2]))
    np = nelements(m_floor)
    mm = get_maze_mesh(;nrefinements=jm.dims[1])
    ng = nelements(mm)
    nh = 24
    X = zeros(ng,np)
    Y = zeros(ng,np)
    for (idx,w,o) in zip(jm.index, jm.weight, jm.occupancy)
        gidx = getindex(idx,1)
        pidx = getindex(idx,2)
        hidx = getindex(idx, 3)
        X[gidx,pidx] += w
        Y[gidx,pidx] += o
    end
    X,Y
end

function get_weight(jm::JointMap)
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=jm.dims[2]))
    np = nelements(m_floor)
    mm = get_maze_mesh(;nrefinements=jm.dims[1])
    ng = nelements(mm)
    nh = 24
    X = zeros(ng,np,nh)
    for (idx,w) in zip(jm.index, jm.weight)
        gidx = getindex(idx,1)
        pidx = getindex(idx,2)
        hidx = getindex(idx,3)
        X[gidx,pidx,hidx] += w
    end
    X
end

function get_occupancy(jm::JointMap)
     m_floor = Shadow("xy")(floor_topology3(;nrefinements=jm.dims[2]))
    np = nelements(m_floor)
    mm = get_maze_mesh(;nrefinements=jm.dims[1])
    ng = nelements(mm)
    nh = 24
    X = zeros(ng,np,nh)
    for (idx,o) in zip(jm.index, jm.occupancy)
        gidx = getindex(idx,1)
        pidx = getindex(idx,2)
        hidx = getindex(idx,3)
        X[gidx,pidx,hidx] += o
    end
    X
end

struct JointSmoothedMap{T<:Real,N<:Any} <: AbstractMap
    dims::Vector{Int64}
    weight::Array{T,N}
    occupancy::Array{T,N}
    unvisited::Vector{CartesianIndex{N}}
    smooth_params::NamedTuple
end

function get_rate_map(jsm::JointSmoothedMap;invalidate_unvisited=true)
    Z = jsm.weight./jsm.occupancy
    if invalidate_unvisited
        Z[jsm.unvisited] .= NaN 
    end
    Z
end

function process_kwargs(::Type{JointSmoothedMap};method=:adaptive, α=10000,rmax=10, nrefinements::NTuple{N,Int64},niter=1000, kwargs...) where N
    h = zero(UInt32)
    h = crc32c(string(method=>method),h)
    h = crc32c(string(alpha=>alpha),h)
    h = crc32c(string(rmax=>rmax),h)
    h = crc32c(string(nrefinements=>nrefinements),h)
    h = crc32c(string(niter=>niter),h)
    h
end

DPHT.filename(sm::JointSmoothedMap{T,N}) where T <: Real where N = "joint_smoothed_map.jld2"
DPHT.filename(::Type{JointSmoothedMap}) = "joint_smoothed_map.jld2"

function JointSmoothedMap(jm::JointMap;method=:gaussian, σ=5, m=4, edge_correct=false, rmax=10, kwargs...)
    #weight = get_weight(jm)
    #occupancy = get_occupancy(jm)
    weight, occupancy = get_maps(jm)
    m_floor = Shadow("xy")(floor_topology3(;nrefinements=jm.dims[2]))
    Lf = get_normalize_laplacian(m_floor)
    mm = get_maze_mesh(;nrefinements=jm.dims[1])
    Lm = get_normalize_laplacian(mm)
    if method == :gaussian
        Zg, Xg, Yg = gaussian_smoothing(weight, ccupancy, spm.mm, σ;m=m,kwargs...)
        smooth_params = (method=method, σ=σ, m=m, edge_correct=edge_correct)
    elseif method == :adaptive
        α = get(kwargs, :α, 1000.0^2)
        Zg, Xg, Yg = adaptive_smoothing(weight, occupancy, spm.mm, α;rmax=rmax)
        smooth_params = (method=method,α=α,rmax=rmax) 
    elseif method == :laplace
        α = get(kwargs, :α, 0.01)
        niter = get(kwargs, :niter, 1000)
        @debug α niter
        # first place
        t0 = time()
        Xg = laplace_smoothing(weight, Lf,α;niter=niter)
        Yg = laplace_smoothing(occupancy, Lf,α;niter=niter)
        t1 = time() - t0
        @debug t1
        #then view
        t0 = time()
        Xg = permutedims(laplace_smoothing(permutedims(Xg, [2,1]), Lm,α;niter=niter))
        Yg = permutedims(laplace_smoothing(permutedims(Yg, [2,1]), Lm,α;niter=niter))
        t2 = time() - t0
        @debug t2

        smooth_params = (method=method, α=α, niter=niter)
    else
        error("Unkonwn smoothing method $method")
    end
    unvisited = findall(occupancy .== 0)
    JointSmoothedMap(jm.dims, Xg, Yg, unvisited, smooth_params)
end

function get_mean_firing_rate(jm::AbstractMap)
    weight = get_weight(jm)
    occupancy = get_occupancy(jm)
    mean(weight./occupancy)
end

function compute_skaggs_sic(jml::JointSmoothedMap)
    λ = jml.weight./jml.occupancy
    compute_skaggs_sic(λ[:], jml.occupancy[:])
end

function compute_skaggs_sic(jm::JointMap)
    weight,occupancy = get_maps(jm)
    λ = weight./occupancy
    compute_skaggs_sic(λ[:], occupancy[:])
end

function SpatialMapNew(jm::JointMap,mm::SimpleMesh;viewbins::Union{Nothing, Vector{Int64}}=nothing, trialidx::Union{Nothing,Vector{Int64}}=nothing)
    np = nelements(mm)
    weight = zeros(np) 
    occupancy = zeros(np)
    func(vidx) = (viewbins === nothing || vidx in viewbins)
    func2(tidx) = (trialidx == nothing || tidx in trialidx)
    for (w,oc,qidx) in zip(jm.weight, jm.occupancy, jm.index)
        if func(qidx[1]) && func2(qidx[4])
            pidx = getindex(qidx,2) # second index is spatial
            weight[pidx] += w
            occupancy[pidx] += oc
        end
    end
    SpatialMapNew(mm, weight, occupancy)
end

function ViewMapNew(jm::JointMap,mm::SimpleMesh;placebins::Union{Nothing, Vector{Int64}}=nothing)
    np = nelements(mm)
    weight = zeros(np) 
    occupancy = zeros(np)
    func(pidx) = (placebins === nothing || pidx in placebins)
    for (w,oc,qidx) in zip(jm.weight, jm.occupancy, jm.index)
        if func(qidx[2])
            pidx = getindex(qidx,1) # first sndex is gaze
            weight[pidx] += w
            occupancy[pidx] += oc
        end
    end
    ViewMapNew(mm, weight, occupancy)
end

function get_mesh(::Type{ViewMapNew};nrefinements=(p=3,g=2),kwargs...)
    get_maze_mesh(;nrefinements=nrefinements.g)
end

struct SmoothedViewMap{T<:Real}
    mm::SimpleMesh
    weight::Vector{T}
    occupancy::Vector{T}
    unoccupied::Vector{Int64}
    α::T
end

function ViewMapNew(vrp::ViewRepresentation, voc::ViewOccupancyNew{T}) where T <: Real
    gaze = get_gaze(vrp)
    Z = count_on_manifold(voc.mm, gaze)
    ViewMapNew{T}(voc.mm, Z, voc.weight)
end

function process_kwargs(::Type{<:AbstractMap},h::UInt32=zero(UInt32);min_place_duration=0.05, min_view_duration=0.01, min_view_obs=5, min_place_obs=5,kwargs...)
    # only store these if they are different from the default
    if min_place_duration != 0.05
        h = crc32c(string(:min_place_duration=>min_place_duration),h)
    end
    if min_view_duration != 0.01
        h = crc32c(string(:min_view_duration=>min_view_duration),h)
    end
    if min_view_obs != 5
        h = crc32c(string(:min_view_obs=>min_view_obs),h)
    end
    if min_place_obs != 5
        h = crc32c(string(:min_place_obs=>min_place_obs),h)
    end
    h
end

function ViewMapNew(vrp::ViewRepresentation, vpoc::ViewAndPlaceOccupancy{T};min_place_duration=0.05, min_view_duration=0.01, min_place_obs=5, min_view_obs=5) where T <: Real
    h = process_kwargs(ViewMapNew;min_place_duration=min_place_duration, min_place_obs=min_place_obs, min_view_obs=min_view_obs)
    gaze = get_gaze(vrp)
    good_place_bins = findall(dropdims(sum(dropdims(sum(vpoc.weight_view,dims=1),dims=1) .>= min_place_duration,dims=2),dims=2) .>= min_place_obs)
    good_view_bins = findall(dropdims(sum(dropdims(sum(vpoc.weight_view,dims=2),dims=2) .>= min_view_duration,dims=2),dims=2) .>= min_view_obs)
    Z = count_on_manifold(vpoc.mm, gaze)
    # sum over place to get view occupancy
    Zo = dropdims(sum(vpoc.weight_view[:,good_place_bins,:],dims=(2,3)),dims=(2,3))
    occupancy = zero(Zo)
    occupancy[good_view_bins] .= Zo[good_view_bins]
    Zg = zero(Z)
    Zg[good_view_bins] .= Z[good_view_bins]
    ViewMapNew{T}(vpoc.mm, Zg, occupancy),h
end

function adaptive_smoothing(vm::ViewMapNew{T}, α=T(10000.0)^2;filter_unoccupied=true) where T <: Real
    unoccupied = findall(vm.voc.counts.==0)
    Z,X,Y = adaptive_smoothing(vm.weight, vm.voc.counts, vm.voc.mm, α)
    SmoothedViewMap(vm.voc.mm, X, Y, unoccupied,α)
end

ViewMap(xbins,ybins, zbins, weights) = ViewMap(xbins, ybins, zbins, weights, ones(eltype(weights), size(weights)...))


struct ViewAndPlaceMap{T<:Real} <: AbstractMap
    mm::SimpleMesh
    weight::Matrix{T}
    occupancy::Matrix{T}
end

DPHT.filename(::Type{ViewAndPlaceMap}) = "view_and_place_map.jld2"
DPHT.filename(::ViewAndPlaceMap{T}) where T <: Real = "view_and_place_map.jld2"

DPHT.level(::Type{ViewAndPlaceMap}) = "cell"
DPHT.level(::ViewAndPlaceMap{T}) where T <: Real = "cell"


function ViewAndPlaceMap(vprp::ViewAndPlaceRepresentation, vpp::ViewAndPlaceOccupancy{T};smoothing_params::NamedTuple=(method=:gaussian, σ=5)) where T <: Real
    P = zeros(size(vpp.weight_view)...)
    for i in 1:length(vprp.events)
        for j in 1:length(vprp.events[i])
            vidx = vprp.viewidx[i][j]
            pidx = vprp.placeidx[i][j]
            if (pidx > 0) && (vidx > 0)
                P[vprp.viewidx[i][j], vprp.placeidx[i][j]] += 1.0
            end
        end
    end
    occupancy = zeros(T, size(vpoc.weight_view)[1:2]...)
    occupancy[good_view_bins, good_place_bins] .= dropdims(sum(vpoc.weight_view[good_view_bins, good_place_bins,:],dims=3),dims=3)
    ViewAndPlaceMap{T}(vpoc.mm, P, occpancy)
end


function ViewAndPlaceMap(vrp::ViewRepresentation, vpoc::ViewAndPlaceOccupancy{T};min_view_duration=0.01, min_place_duration=0.05, min_view_obs=5, min_place_obs=5) where T <: Real
    good_place_bins = findall(dropdims(sum(dropdims(sum(vpoc.weight_view,dims=1),dims=1) .> min_place_duration,dims=2),dims=2) .> min_place_obs)
    good_view_bins = findall(dropdims(sum(dropdims(sum(vpoc.weight_view[:,good_place_bins,:],dims=2),dims=2) .> min_view_duration,dims=2),dims=2) .> min_view_obs)
    mm = vpoc.mm
    m_floor = Shadow("xy")(floor_topology3())
    #project onto 2D
    m_floor = Shadow("xy")(m_floor)
    pos = get_positions(vrp)
    gaze = get_gaze(vrp)
    kidx_p = mapto(m_floor, Tuple.(eachcol(pos)))
    kidx_g = mapto(mm, Tuple.(eachcol(gaze)))
    P = zeros(T, nelements(mm), nelements(m_floor))
    P2 = zeros(T, nelements(mm), nelements(m_floor))
    for (kg,kp) in zip(kidx_g, kidx_p)
        if !isempty(kg) && !isempty(kp)
            P[kg,kp] .+= one(T)
        end
    end
    P2[good_view_bins, good_place_bins] .= P[good_view_bins, good_place_bins]
    occupancy = zeros(T, size(vpoc.weight_view)[1:2]...)
    occupancy[good_view_bins, good_place_bins] .= dropdims(sum(vpoc.weight_view[good_view_bins, good_place_bins,:],dims=3),dims=3)
    ViewAndPlaceMap{T}(vpoc.mm, P, occupancy)
end

function ViewAndPlaceMap(;redo=false, do_save=true,kwargs...)
    fname = DPHT.filename(ViewAndPlaceMap)
    h = process_kwargs(ViewAndPlaceMap;kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2","_$(hs).jld2")
    end
    if isfile(fname) && !redo
        vmpv = load_jld2(ViewAndPlaceMap,fname)
    else
        vrp = cd(DPHT.process_level(ViewAndPlaceRepresentation)) do
            ViewRepresentation(UnityRaytraceData;kwargs...)
        end
        vpoc = cd(DPHT.process_level(ViewAndPlaceOccupancy)) do
            ViewAndPlaceOccupancy(;kwargs...)
        end
        vmpv = ViewAndPlaceMap(vrp, vpoc;kwargs...)
        if do_save
            save_jld2(vmpv,fname)
        end
    end
    vmpv
end

"""
Place conditioned view map
"""
struct ViewPlaceMap <: AbstractViewMap
    weight
end

function explore(vmvp::ViewAndPlaceMap{T},ii) where T <: Real
    fig = Figure()
    lg = GridLayout(fig[1,1])
    explore!(lg, vmvp,ii)
    fig
end

function explore!(lg, vmvp::ViewAndPlaceMap{T},ii::Integer) where T <: Real
    tcolor = vmvp.weight_smooth[:,ii]
    tcolor[(!isfinite).(tcolor)] .= 0.0
    alpha = get_alpha(tcolor)
    explore!(lg, vmvp.voc.mm;color=tcolor,alpha=alpha, showsegments=true, floor_offset=-10, ceiling_offset=10, colormap=:jet, label="Firing rate")
end

function save_jld2(vmpv::ViewAndPlaceMap{T};append_tag=true) where T <: Real
    fname = DPHT.filename(ViewAndPlaceMap)
    data = Dict("weight"=>vmpv.weight, "weight_smooth"=>vmpv.weight_smooth, "smoothing_params"=>vmpv.smoothing_params)
    metadata = Dict{String,Any}() 
    if append_tag
        tag!(metadata, storepatch=true)
    end
    JLD2.save(fname, Dict("data"=>data, "meta"=>metadata))
end

function load_jld2(::Type{ViewAndPlaceMap})
    fname = DPHT.filename(ViewAndPlaceMap)
    meta,data = JLD2.load(fname, "meta","data")
    vpp = cd(DPHT.process_level(ViewAndPlaceOccupancy)) do
        ViewAndPlaceOccupancy()
    end
    ViewAndPlaceMap(vpp, data["weight"], data["weight_smooth"], data["smoothing_params"])
end

function ViewMap(vrp::ViewRepresentation, xbins::AbstractVector{T}, ybins::AbstractVector{T}, zbins::AbstractVector{T}) where T <: Real
    pos = vrp.position[1]
    hh = fit(Histogram,([p[1] for p in pos],[p[2] for p in pos], [p[3] for p in pos]), (xbins, ybins, zbins))

    nt = numtrials(vrp)
    for i in 1:nt
        pos = vrp.position[i]
        _hh = fit(Histogram,([p[1] for p in pos],[p[2] for p in pos], [p[3] for p in pos]), (xbins, ybins, zbins))
        merge!(hh, _hh)
    end
    ViewMap(xbins,ybins, zbins, one(T)*hh.weights)
end

function ViewMap(vrp::ViewRepresentation, voc::ViewOccupancy)
    mm = voc.mm
    bins = get_bins(mm)
    # convert to matrix
    gaze_pos = Vector{Matrix{Float64}}(undef, length(vrp.position))
    for (ii,pos) in enumerate(vrp.position)
        gaze_pos[ii] = fill(0.0, 3, length(pos))
        for (jj,p) in enumerate(pos)
            gaze_pos[ii][:,jj] .= p
        end
    end
    counts, idx = compute_histogram(gaze_pos,bins)
    # normalize using the occupancy map
    for (k,v) in voc.counts
        for (ii,vv) in enumerate(v)
            counts[k][ii] ./= vv
        end
    end

    ViewMap(counts, bins, voc.counts, mm), idx
end

function ViewMap(;kwargs...)
    mm = MazeModel()
    voc = cd(DPHT.process_level(ViewOccupancy)) do
        ViewOccupancy()
    end
    vrp = ViewRepresentation()
    ViewMap(vrp, mm,voc)
end

function ViewMapNew(gaze_type::Type{T};redo=false, do_save=true, kwargs...) where T <: Union{GazeOnMaze, UnityRaytraceData}
    fname = DPHT.filename(ViewMapNew)
    h = process_kwargs(ViewMapNew;kwargs...)
    if h > 0
        hs = string(h, base=16)
        fname = replace(fname, ".jld2"=>"_$(hs).jld2")
    end
    if !redo && isfile(fname)
        vm = load_jld2(ViewMapNew)
    else
        vpoc = cd(DPHT.process_level(ViewAndPlaceOccupancy)) do
            ViewAndPlaceOccupancy(;kwargs...)
        end
        vrp = ViewRepresentation(gaze_type;kwargs...)
        # TODO: Save this
        vm, h = ViewMapNew(vrp, vpoc)
        if do_save
            save_jld2(vm, fname)
        end
    end
    vm
end

function smooth(vm::ViewMap;kwargs...)
    D, points, pidx,ll = compute_distance_matrix(vm.mm)
    Z = smooth(vm, D, pidx)
    Z, D, points, pidx, ll
end

function smooth(vm::ViewMap,D,pidx;kwargs...)
    smooth(vm.counts,D, pidx;kwargs...) 
end

## plots
function create_axis(obj::ViewMap, fig;kwargs...)
    axtype = get_axis_type(ViewMap) 
     ax = create_axis(axtype,fig;kwargs...)
 end

 function Makie.convert_arguments(::Type{<:AbstractPlot}, obj::ViewMap,args::NamedTuple=(;))
    fidx = findall(obj.weight .> 0.0)
    points = [Point3f(x,y,z) for x in obj.xbins, y in obj.ybins, z in obj.zbins]
    # offset floor and ceiling
    points[:,:,1] .-= Point3f(0.0, 0.0, 10.0)
    points[:,:,end-1:end] .+= Point3f(0.0, 0.0, 10.0)
    Δ = mean(diff(obj.xbins))
    cc = Rect3f(-Δ/2, -Δ/2, -Δ/2, Δ, Δ, Δ)
    mscatter = S.MeshScatter(points[fidx], color=obj.weight[fidx], marker=cc, markersize=1, colormap=:turbo)
    cb = S.Colorbar(mscatter)
    axspec = S.LScene(plots=[mscatter])
    S.GridLayout([axspec cb])
end


 function Makie.convert_arguments(::Type{<:AbstractPlot}, obj::ViewMapNew{T},args::NamedTuple=(;)) where T <: Real
    fidx = findall(obj.weight .> 0.0)
    points = [Point3f(x,y,z) for x in obj.xbins, y in obj.ybins, z in obj.zbins]
    # offset floor and ceiling
    points[:,:,1] .-= Point3f(0.0, 0.0, 10.0)
    points[:,:,end-1:end] .+= Point3f(0.0, 0.0, 10.0)
    Δ = mean(diff(obj.xbins))
    cc = Rect3f(-Δ/2, -Δ/2, -Δ/2, Δ, Δ, Δ)
    mscatter = S.MeshScatter(points[fidx], color=obj.weight[fidx], marker=cc, markersize=1, colormap=:turbo)
    cb = S.Colorbar(mscatter)
    axspec = S.LScene(plots=[mscatter])
    S.GridLayout([axspec cb])
end

function explore(obj::ViewMapNew{T};fr_max=Inf, kwargs...) where T <: Real
    tcolor = obj.weight./obj.voc.counts
    tcolor[tcolor .> fr_max] .= NaN
    alpha = fill(1.0, size(tcolor))
    alpha[tcolor.==0.0] .= 0.0
    explore(obj.voc.mm;showsegments=true,color=tcolor, alpha=alpha, kwargs...)
end

function explore(obj::SmoothedViewMap{T};kwargs...) where T <: Real
    tcolor = obj.weight./obj.occupancy
    alpha = fill(1.0, size(tcolor)...)
    alpha[tcolor.==0] .= 0.0
    explore(obj.mm;showsegments=true,color=tcolor, alpha=alpha,kwargs...)
end

function explore(view_map::SmoothedMap, place_map::SmoothedMap;kwargs...)
    mm = Hippocampus.get_maze_mesh()
    tcolor = view_map.weight./view_map.occupancy
    tcolor[isnan.(tcolor)] .= 0.0
    alpha = fill(1.0, length(tcolor))
    alpha[tcolor.==0] .= 0.0

    m_floor = Hippocampus.floor_topology3();
    tcolor_floor = place_map.weight./place_map.occupancy
    tcolor_floor[isnan.(tcolor_floor)] .= 0.0
    alpha_floor = fill(1.0, length(tcolor))
    alpha_floor[tcolor_floor.==0] .= 0.0

    with_theme(plot_theme) do
        fig = Figure()
        lscene=explore!(fig,mm;color=tcolor, alpha=alpha, ceiling_ofset=10, floor_offset=-20, show_axis=false, useshading=false, kwargs...)
        m_floor_2 = Translate(0.0, 0.0, -30)(m_floor)
        viz!(lscene, m_floor_2;tcolor=tcolor_floor, alpha=alpha_floor,kwargs...)
    end
    fig
end

function explore(mm::SimpleMesh, mm_color::AbstractVector{T}, m_floor::SimpleMesh, floor_color::AbstractVector{T};_plot_theme=plot_theme, kwargs...) where T <: Real
    alpha = ones(T, length(mm_color))
    alpha[mm_color.==0.0] .= 0.0
    alpha_floor = ones(T, length(floor_color))
    alpha_floor[floor_color.==0.0] .= 0.0
    cr_min = min(minimum(mm_color), minimum(floor_color))
    cr_max = max(maximum(mm_color), maximum(floor_color))
    cr = (cr_min, cr_max)
    cr1 = extrema(mm_color)
    cr2 = extrema(floor_color)
    _colormap = get(Dict(kwargs), :colormap, :jet)
    with_theme(_plot_theme) do
        fig = Figure()
        lscene=explore!(fig,mm;color=mm_color, alpha=alpha, ceiling_offset=10, floor_offset=-15, show_axis=false, useshading=false, show_colorbar=false, kwargs...)
        m_floor_2 = Translate(0.0, 0.0, -40)(m_floor)
        viz!(lscene, m_floor_2;color=floor_color, alpha=alpha_floor, useshading=false)
        lg = GridLayout(fig[1,2])
        Colorbar(lg[1,1], colorrange=cr1,colormap=_colormap, label="Firing rate [Hz]")
        Colorbar(lg[2,1], colorrange=cr2, label="Firing rate [Hz]")
        fig
    end
end


function visualize!(lscene, vm::ViewMap;kernel=nothing, normalize=true, kwargs...)
    # normalize each component in vm.counts
    if normalize
        ncounts = typeof(vm.counts)()
        for k in keys(vm.counts)
            cc = vm.counts[k]
            ncounts[k] = Vector{Array{Float64,3}}(undef, length(cc))
            for ii in 1:length(cc)
                ncounts[k][ii] = cc[ii]./vm.occupancy[k][ii]
            end
        end
    else
        ncounts = vm.counts
    end
    colors = get_maze_colors(vm.mm,ncounts;kernel=kernel,kwargs...)
    visualize!(lscene, vm.mm;color=colors,kwargs...)
end

function plot_test()
    with_theme(plot_theme) do
        fig = Figure()
        ax = LScene(fig[1,1])
        scene = ax.scene
        cam = Makie.camera(scene)
        w, h = size(scene)
        aspect = Float32(w/h)
        X = randn(3,100)
        X3p = Point3f.(eachcol(X))
        Xp = X[1:2,:] .- minimum(X[1:2,:],dims=2)
        Xp ./= maximum(X[1:2,:],dims=2) .- minimum(X[1:2,:], dims=2)
        X2p = Point2f.(eachcol(Xp))
        #scatter!(ax, X3p)
        cam.projection[] = Makie.perspectiveprojection(60.0f0, aspect, 0.3f0, 1000.0f0)
        p = [[rand(2)..., 0.0] for _ in 1:5]
        inv_pv = inv(cam.projectionview[])
        # generate a point in clip space
        # project into data space
        pp = [inv_pv*[_p..., 1.0] for _p in p]
        l = [_pp[4] for _pp in pp]
        #@show l pp
        pp = Point3f.([_pp[1:3]/_pp[4] for _pp in pp])
        scatter!(ax, pp)

        p2 = lift(cam.projection) do proj
            ps = map(zip(pp,l)) do (_pp,_l)
                pq = proj*to_ndim(Point4f, _pp, 1.0)
                pn = pq[Makie.Vec(1,2,3)]
                #@show pn
                return Point2f(pn[1:2])
            end
        end
        @show p2
        # these need to be updated
        camrel = Makie.camrelative(ax.scene)
        @show camrel
        scatter!(camrel, p2, color=:red)
        lines!(camrel, Rect(0,0, 1, 1))
        fig
    end
end

function view_by_place(udata::UnityData, raytrace_unit::UnityRaytraceData, xbins::AbstractVector{T}, ybins::AbstractVector{T};trial_start=1) where T <: Real
    nt = numtrials(udata)
    numtrials(raytrace_unit) == nt || error("Unity and Raytrace data should have the same number of trials")
    gidx = Vector{Vector{Bool}}(undef, nt)
    for i in 1:nt
        tp,posx,posy,_ = get_trial(udata, i;trial_start=trial_start)
        # start from zero
        tp .-= tp[1]
        _gidx = fill(false, length(tp))
        # assign each view point to a place bin
        ts,gaze,fm = get_trial(raytrace_unit,i)
        ts .-= ts[1]
        for (_fm,_ts) in zip(fm,ts)
            if _fm
                # find position associated with gaze
                idx = searchsortedlast(tp, _ts)
                # find place bin associated with this position
                if 0 < idx <= length(tp)
                    _gidx[idx] = true
                end
            end
        end
        gidx[i] = _gidx
    end
    gidx
end

"""
This is just a silly demonstration of how the nearest neighbour search algorithm
works on the 2-manifold represented by the SimpleMesh `mm`. A random walk is perhaps by, at each step randomly 
choosing between the 4 nearest neighbouring elements.
"""
function random_walk(mm::SimpleMesh)
    fig = Figure()
    lscene = LScene(fig[1,1])
    viz!(lscene, mm;showsegments=true, color=:gray, alpha=0.0)

    # choose a random element in which to start
    sidx = rand(1:nelements(mm))
    cpos = centroid(mm[sidx])
    point = Observable(Point3f(cpos.coords.x.val, cpos.coords.y.val, cpos.coords.z.val))
    kn = KNearestSearch(mm, 4)
    @async for i in 1:1000
        # get the neighbours
        idx = search(cpos, kn)
        # choose a random neighbour
        cpos = centroid(mm[rand(idx)])
        ccpos = coords(cpos)
        point[] = Point3f(ccpos.x.val, ccpos.y.val, ccpos.z.val)
        sleep(0.1)
        yield()
    end
    scatter!(lscene, point,color=:red)
    display(fig)
    fig
end
