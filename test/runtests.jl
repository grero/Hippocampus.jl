using Test
using Hippocampus
using Hippocampus.Meshes
using Hippocampus.Makie
using Hippocampus.LinearAlgebra
using Hippocampus.Clustering
using GeometryBasics
using StatsBase
using StableRNGs
using Dates
using Printf

@testset "DataUtils" begin
    cc = now()
    y = Year(cc)
    m = Month(cc)
    d = Day(cc)
    h = Hour(cc)
    mm = Minute(cc)
    s = Second(cc)
    dmy_str = "$(d.value)$(m.value)$(y.value)"
    dmy_str2 = "$(d.value+1)$(m.value)$(y.value)"
    ymd_str = "$(y.value)$(m.value)$(d.value)"
    ymd_strp = @sprintf "%04d%02d%02d" y.value m.value d.value
    ymd_str2 = "$(y.value)$(m.value)$(d.value+1)"
    ymd_str2p = @sprintf "%04d%02d%02d" y.value m.value (d.value+1)
    fname = "session_1_$(dmy_str)$(h.value)$(mm.value)$(s.value).txt"
    fname_wrong = "session_1_$(dmy_str2)$(h.value)$(mm.value)$(s.value).txt"

    cd(mktempdir())  do
        for (fname,ymd_str, ymd_strp) in zip([fname, fname_wrong], [ymd_str, ymd_str2], [ymd_strp, ymd_str2p])
            open(fname,"w") do fid
                write(fid, "test\n")
            end
            session_name = Hippocampus.parse_session(fname)
            @test session_name == joinpath(ymd_strp,"session01")
            Hippocampus.create_session(fname)
            @test isdir(joinpath(ymd_strp,"session01"))
            @test isfile(joinpath(ymd_strp,"session01",fname))
            @test isfile(fname)
            # cleanup
            rm(joinpath(ymd_strp,"session01",fname))
            rm(joinpath(ymd_strp,"session01"))

            Hippocampus.create_session(fname;do_move=true)
            @test isdir(joinpath(ymd_strp,"session01"))
            @test isfile(joinpath(ymd_strp,"session01",fname))
            @test !isfile(fname)

            rm(joinpath(ymd_strp,"session01",fname))
            rm(joinpath(ymd_strp,"session01"))
        end
    end

    # multi-session cells
    cd(mktempdir()) do
        celldirs =  ["20180416/session01/array03/channel092/cell01", "20180416/session02/array03/channel092/cell01"]
        mkpath.(celldirs)
        new_celldirs = Hippocampus.group_cells(celldirs)
        @test new_celldirs["20180416/channel092/cell01"] == celldirs
        rm.(celldirs)
    end
end

@testset "Statistics" begin
    rng = StableRNG(1234)
    x1 = randn(rng, 10)
    x2 = randn(rng, 12)
    q1, q2 = Hippocampus.permutation_test(mean, x1, x2)
    @show size.((q1,q2))
end

@testset "Topology" begin
    A = Hippocampus.get_circular_adjancency(5)
    @test A == [1.0 1.0 0.0 0.0 1.0;
                1.0 1.0 1.0 0.0 0.0;
                0.0 1.0 1.0 1.0 0.0;
                0.0 0.0 1.0 1.0 1.0;
                1.0 0.0 0.0 1.0 1.0]
    
    #matrix
    A = adjacencymatrix(2,3)
    @test size(A) == (6,6)
    @test A == Bool[1 1 1 0 0 0;
                    1 1 0 1 0 0;
                    1 0 1 1 1 0;
                    0 1 1 1 0 1;
                    0 0 1 0 1 1;
                    0 0 0 1 1 1]
    #each of the corners has 3 neighbours
    mm = Hippocampus.get_maze_mesh(;nrefinements=2)
    @test nelements(mm) == 1312

    # normals
    nn = Hippocampus.get_normal(mm[1])
    @test length(nn) == 3
    @test nn ≈ [0.0, 0.0, 1.0]

    # floor
    m_floor = Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=3))
    @test nelements(m_floor) == 1344
    # check that the area is that of a 25 × 25 floor minus the 4 pillars
    @test Meshes.ustrip(measure(m_floor)) == 25*25 - 4*5*5

    # unfolding
    unfolded_maze = Hippocampus.unfold_maze(mm)
    @test collect(keys(unfolded_maze.parts)) == [:east, :ceiling, :south, :west, :rest, :north]
    @test nelements(unfolded_maze.parts[:east]) == 80
    @test nelements(unfolded_maze.parts[:west]) == 80
    @test nelements(unfolded_maze.parts[:north]) == 80
    @test nelements(unfolded_maze.parts[:south]) == 80
    @test nelements(unfolded_maze.parts[:ceiling]) == 400
    @test nelements(unfolded_maze.parts[:ceiling]) == 400
    @test nelements(unfolded_maze.parts[:rest]) == 592
    @test sum([nelements(v) for v in values(unfolded_maze.parts)]) == nelements(mm)
    ## test we are actually unfolding; each of the walls should have z equal 0
    qt = true
    for k in [:east, :west, :north, :south]
        p1,p2 = extrema(unfolded_maze.parts[k])
        # z-coordinate should be constant 
        qt = qt && (p1.coords.z ≈ p2.coords.z)
    end
    @test qt 
end

@testset "Utils" begin
    markers = [84, 11, 21, 31, 12, 22, 42, 13, 23, 33]
    timestamps = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]
    trial_markers, trial_timestamps = Hippocampus.reshape_triggers(markers, timestamps)
    @test size(trial_markers) == (3,3)
    @test trial_markers == [11 21 31;12 22 42;13 23 33]
    @test trial_timestamps ≈ [1.0 2.0 3.0;4.0 5.0 6.0;7.0 8.0 9.0]

    # test that we can catch errors
    # wrong poster number on the second trigger of the first trial
    markers = [84, 11, 22, 31, 12, 22, 42, 13, 23, 33]
    @test_throws "Inconsistent cue markers" Hippocampus.reshape_triggers(markers, timestamps)

    # wrong index trigger on the first trigger on the last trial
    markers = [84, 11, 21, 31, 12, 22, 42, 23, 23, 33]
    @test_throws "Inconsistent main markers" Hippocampus.reshape_triggers(markers, timestamps)

    # test fix markers
    fmarkers = Hippocampus.fix_markers([1,2,3,1,2,1,2,3])
    @test length(fmarkers) == 9
    @test ismissing(fmarkers[6])

    # with larger gaps
    fmarkers =  Hippocampus.fix_markers([1,2,3,1,2,1,1,3])
    @test length(fmarkers) == 12
    @test findall(ismissing.(fmarkers)) == [6, 8,9,11]

    # test repairing markers
    markers = [11, 21, 31, 12, 22, 42, 23, 33]
    timestamps = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]
    trial_markers, trial_timestamps = Hippocampus.reshape_triggers(markers, timestamps;perform_fix=true)
    @test size(trial_markers) == size(trial_timestamps) == (3,3)
    @test ismissing(trial_markers[3,1])
    @test ismissing(trial_timestamps[3,1])


    # test disk
    f = Hippocampus.disk(1)
    @test f ==  [0.0 0.2 0.0; 0.2 0.2 0.2; 0.0 0.2 0.0]

    # test alternative disk
    d2idx = Hippocampus.disc(CartesianIndex(3,3), 2, 5, 5)
    @test d2idx == CartesianIndex{2}[CartesianIndex(1, 3), CartesianIndex(2, 2), CartesianIndex(2, 3), CartesianIndex(2, 4), CartesianIndex(3, 1), CartesianIndex(3, 2), CartesianIndex(3, 3), CartesianIndex(3, 4), CartesianIndex(3, 5), CartesianIndex(4, 2), CartesianIndex(4, 3), CartesianIndex(4, 4), CartesianIndex(5, 3)]

    # test segmentation
    μ1 = [5,5]
    μ2 = [-5,-5]
    xbins = range(-12.5f0, stop=12.5f0, length=40);
    ybins = range(-12.5f0, stop=12.5f0, length=40);
    D1 = [(x-μ1[1])^2 + (y-μ1[2])^2 for x in xbins, y in ybins]
    D2 = [(x-μ2[1])^2 + (y-μ2[2])^2 for x in xbins, y in ybins]
    F = exp.(-D1./(2*2.5^2)) .+ exp.(-D2./(2*3.5^2))
    patches = Hippocampus.grow_region(F, 0.5*(maximum(F) - minimum(F)))
    @test length(patches) == 2
    length.(patches) == [81,41]
end

@testset "Spiketrain" begin
    # make sure that basic shifting works properly
    spr2 = Hippocampus.shift_spiketimes([0.1, 0.31, 0.5], 0.2;tmin=0.0) 
    @test spr2 ≈ [0.01, 0.19999999999999996, 0.30000000000000004]
    # the first point is shifted 0.2, which makes it 0.3, the second point is shifted to 0.51, which makes it 0.1, and the last point is shifted to 0.7, which because 0.2

    # another shift, setting tmin to 0.05
    spr2 = Hippocampus.shift_spiketimes([0.1, 0.31, 0.5], 0.2;tmin=0.05) 
    @test spr2 ≈ [0.06, 0.25, 0.3]


end

@testset "Paths" begin
    results = Hippocampus.find_path(6, 1,2;path_length=22, max_npaths=1)
    @test length(results) == 1
    @test results[1][1] == 1
    @test results[1][end] == 2
    @test length(results[1]) == 23
    edges = [(i,j) for (i,j) in zip(results[1][1:end-1], results[1][2:end])]
    edge_count = countmap(edges)
    @test unique(values(edge_count)) == [1]

    # test default parameters
    results = Hippocampus.find_path(6,1,2)
    @test length(results) == 1
    @test length(results[1]) == 29 
end

@testset "Plot functions" begin
end

@testset "Unity" begin
    # test tuple parsing
    pos = parse(NTuple{3,Float64}, "(1.0, 1.2, 3.0)")
    @test pos == (1.0, 1.2, 3.0)
    # test position parsing
    j,pos = Hippocampus.parse_poster_location("P1(-5,1.5,-7.55)")
    @test j == 1
    @test pos == (-5.0,1.5,-7.55)

    # test poster index
    pidx = Hippocampus.get_poster_index(" DTL Donk")
    @test pidx == :donkey 

    udata = cd(@__DIR__) do 
        Hippocampus.UnityData("unity_data.csv")
    end
    @test size(udata.triggers) == size(udata.timestamps) == (1,3)
    @test udata.triggers == [16 26 36]
    @test udata.timestamps ≈ [0.04301112 1.04500456 8.226267400000001]
    @test Hippocampus.numtrials(udata) == 1

    tt,pp1,pp2, hh = Hippocampus.get_trial(udata, 1)
    ll = length(tt)
    @test ll == 207
    @test tt[[1,ll]] ≈ [0.0, 8.183256280000002]
    @test pp2[[1,ll]] ≈ [-10.0, -1.5189]
    @test pp1[[1,ll]] ≈ [0.0, -6.0951]
    @test hh[[1,ll]] ≈ [0.0, 171.2082]

    # test soft_range
    rr = Hippocampus.soft_range(0.0, 3.1, 1.1)
    @test step(rr) ≈ 1.0333333333333334

    # maze building tests
    bins,normals = Hippocampus.create_mesh((-7.5, 2.5), (-2.5, 7.5), 0.1)
    @test normals ≈ [[0.0, -1.0, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]
    @test bins[1][1][[1,51]]  ≈ [-7.5, -2.5]
    @test bins[1][2] ≈ [2.4,2.6]
    @test length(bins[1][3]) == 51
    @test bins[1][3][[1,51]] ≈ [0.0,5.0]

    @test bins[2][1][[1,51]] ≈ [-7.5,-2.5]
    @test bins[2][2] ≈ [7.4,7.6]
    @test length(bins[1][3]) == 51
    @test bins[2][3][[1,51]] ≈ [0.0,5.0]

    @test bins[3][1] ≈ [-7.6,-7.4]
    @test bins[3][2][[1,51]] ≈ [2.5,7.5]
    @test length(bins[3][3]) == 51
    @test bins[3][3][[1,51]] ≈ [0.0, 5.0]

    @test bins[4][1] ≈ [-2.6,-2.4]
    @test bins[4][2][[1,51]] ≈ [2.5,7.5]
    @test length(bins[3][3]) == 51
    @test bins[3][3][[1,51]] ≈ [0.0, 5.0]

    #poster assignment
    _poster_pos = Dict(:camel => (-5.0, 1.5, -7.55), :cat => (-7.55, 1.5, 5.0), :rabbit => (-5.0, 1.5, -2.45), :donkey => (5.0, 1.5, 7.55), :croc => (7.55, 1.5, -5.0), :pig => (5.0, 1.5, 2.45))
    mm = Hippocampus.MazeModel()
    Δx, Δy, Δz = Hippocampus.get_physical_size(mm)
    @test Δx ≈ 25.0
    @test Δy ≈ 25.0
    @test Δz ≈ 4.93

    posters = Hippocampus.Posters(mm,_poster_pos)
    _pos = mean(posters.sprite[1].points)
    @test _pos[1] ≈ -5.0
    @test _pos[2] ≈ -7.55
    @test _pos[3] ≈ 2.4999998

    #visualizing the maze
    fig = Hippocampus.visualize([(mm,posters)];show_normals=true)
    # make sure we are getting a label on top and a single scene below that
    @test length(fig.content) == 2
    @test typeof(fig.content[1]) <: Hippocampus.Makie.Label
    @test typeof(fig.content[2]) <: Hippocampus.Makie.LScene
    @test length(fig.content[2].scene.plots) == 51 

    # trajectory
    traj,idx = Hippocampus.compress_trajectory([0,1,1,1,2,2,3,4,5,5,6];ignore_values=[0])
    @test traj == [1,2,3,4,5,6]
    @test idx == [[2,3,4],[5,6],[7],[8],[9,10],[11]]
    traj,idx = Hippocampus.compress_trajectory([0];ignore_values=[0])
    @test traj == Int64[]
    @test idx == Vector{Int64}[]
end

@testset "Ripple markers" begin
    markers = UInt16.([84,12,22,32])
    timestamps = [7.0486, 9.1376, 10.1465, 16.457833333333333]
    rpdata = Hippocampus.RippleData(markers,timestamps)
    @test size(rpdata.triggers) == size(rpdata.timestamps)  == (1,3)
    @test rpdata.triggers == permutedims(markers[2:end]) 
    @test rpdata.timestamps ≈ permutedims(timestamps[2:end])
end

@testset "Eyelink" begin
    ee0 = Hippocampus.zerounless(Hippocampus.Eyelink.Event,message="Start Trial 11",sttime=zero(UInt32))
    @test ee0.message == "Start Trial 11"
    @test ee0.sttime == zero(UInt32)
    ee1 = Hippocampus.zerounless(Hippocampus.Eyelink.Event,message="Cue Offset 21",sttime=UInt32(1000))
    ee2 = Hippocampus.zerounless(Hippocampus.Eyelink.Event,message="End Trial 31",sttime=UInt32(50000))
    messages = [ee0,ee1,ee2]
    trial_markers, trial_timestamps = Hippocampus.get_markers(messages)
end

@testset "Spatial" begin
    rpdata = cd(@__DIR__) do
        Hippocampus.RippleData()
    end
    udata = cd(@__DIR__) do
        Hippocampus.UnityData()
    end
    # spatial occupancy
    xbins = range(-12.5, stop=12.5, length=40);
    ybins = xbins
    spoc = Hippocampus.SpatialOccupancy(udata, xbins, ybins)
    @test size(spoc.weight) == (39,39,63)
    ee = Hippocampus.compute_entropy(spoc)
    @test ee ≈ 11.201900211945677

    # test consistency
    @test Hippocampus.numtrials(rpdata) == Hippocampus.numtrials(udata) == 63
    @test rpdata.triggers == udata.triggers

    # create a spike train
    rng = StableRNG(1234)
    spikes = Hippocampus.model_place_field(udata, rpdata;rng=rng)
    @test length(spikes) == 216

    # create a spatial representation
    sptrain = Hippocampus.Spiketrain(1000.0*spikes, "",0)
    spr = Hippocampus.SpatialRepresentation(sptrain, rpdata, udata)
    # test some random position
    @test spr.position[5][1] ≈ [2.0666, -0.7494]

    # create a spatial map
    spm = Hippocampus.SpatialMap(spr, spoc)
    ee = Hippocampus.compute_entropy(spm)
    @test ee ≈ 5.613018263715509 
    sic = Hippocampus.compute_sic(spm)
    # TODO: Is this value actually accurate?
    @test sic ≈ 1.969705092156228 
end

@testset "JointMap" begin
    fname = Hippocampus.DPHT.filename(Hippocampus.JointMap)
    @test fname == "joint_map_4944c465.jld2"
    fname = Hippocampus.DPHT.filename(Hippocampus.JointMap;min_place_obs=6)
    @test fname == "joint_map_70397042.jld2"

    weight = Float64.(rand(0:5, 20))
    occupancy = exp.(randn(20))
    index = [CartesianIndex(rand(1:1312), rand(1:1344), rand(1:24), i) for i in 1:20]
    dims = [2,3,1]
    jm1 = Hippocampus.JointMap(weight, occupancy, index, dims)
    weight2 = Float64.(rand(0:5, 20))
    jm2= Hippocampus.JointMap(weight2, occupancy, index, dims)
    
    pjm = Hippocampus.PopulationJointMap(jm1, jm2)
    @test Hippocampus.numcells(pjm) == 2
    jm1_test = Hippocampus.JointMap(pjm, 1)
    @test jm1_test.weight ≈ jm1.weight
    @test jm1_test.occupancy ≈ jm1.occupancy
    @test jm1_test.index == jm1.index

    jm2_test = Hippocampus.JointMap(pjm,2)
    @test jm2_test.weight ≈ jm2.weight
    @test jm2_test.occupancy ≈ jm2.occupancy
    @test jm2_test.index == jm2.index

    pjm2 = Hippocampus.PopulationJointMap(pjm, jm2)
    @test Hippocampus.numcells(pjm2) == 3
end

@testset "Raytrace" begin
    gx = 950.4f0
    gy = 1069.1f0
    # center and normalize
    gx -= 1919.0/2
    gx /= 1919.0
    gy -= 1079/2
    gy /= 1079.0

    # position in the maze
    px = 0.0
    py = -10.0

    gmx,gmy,gmz = Hippocampus.raytrace(gx,gy,[px,py],0.0,60.0, 0.3)

    @test gmx ≈ -0.060816102664816116 
    @test gmy ≈ -3.760296369084596
    @test gmz ≈ 4.926764210409394 
end

@testset "Gaze histogram" begin
    # create a random gaze path on the inner surfaces of the maze
    # and check that we can recover that path when computing histograms
    points = fill(0.0, 3, 10)
    points[:,1] .= [2.5, 7.51, 1.5] # point on the red pillar near the donkey poster
    points[:,2] .= [7.51, -2.5, 1.5] # point on the green pillar near the rabiit poster
    points[:,3] .= [-2.5, -7.51, 1.5] # point on the blue pillar near the cat poster
    points[:,4] .= [-7.51, 2.5, 1.5] # point  on the yellow pillar near the camel poster
    points[:,5] .= [-2.5, -2.49, 1.5] # point on the blue pillar near the pig poster
    points[:,6] .= [2.5, 2.49, 1.5] # point on the red pillar near the crocodile poster
    points[:,7] .= [0.0, 0.0, 4.93] # point in the middle of the ceiling
    points[:,8] .= [-2.72, 12.63, 1.5] # point on one of the peripheral walls
    points[:,9] .= [-2.72, -12.37, 1.5] # point on another peripheral wall
    points[:,10] .=[0.0, 0.0, 0.0] # point on the middle of the floor

    # create the maze
    mm = Hippocampus.MazeModel(;xmin=-12.72, xmax=12.28,ymin=-12.37, ymax=12.63,Δ=0.05,n_vertical_wall_bins=8, n_vertical_pillar_bins=5,
                                n_horizontal_pillar_bins=8)
    nbins = Hippocampus.num_bins(mm)
    @test nbins == 5186
    bins = Hippocampus.get_bins(mm)
    counts,_idx = Hippocampus.compute_histogram([points], bins) 
    # unpack the trial again
    idx = _idx[1]
    # test that the labels are correct
    @test idx[1][4] == :pillars
    @test idx[2][4] == :pillars
    @test idx[3][4] == :pillars
    @test idx[4][4] == :pillars
    @test idx[4][4] == :pillars
    @test idx[6][4] == :pillars
    @test idx[7][4] == :ceiling
    @test idx[8][4] == :walls
    @test idx[9][4] == :walls
    @test idx[10][4] == :floor

end

@testset "Path on cube" begin
    r1 = Rect3f(0.0, 0.0, 0.0,1.0, 1.0, 1.0)
    d = Hippocampus.distance(Point3f(0.5, 0.0, 0.5), Point3f(0.5, 1.0, 0.5), r1)
    @test d ≈ 2.0f0
end

@testset "Path on maze" begin
    mm = Hippocampus.MazeModel()
    pm = Hippocampus.ParametrizedManifold(mm;include_pillars=true)

    pillar_points_1,ll1 = Hippocampus.get_surface_points(mm.pillars[1][1])
    @test ll1 == (8,1,5)
    pillar_points_2,ll2 = Hippocampus.get_surface_points(mm.pillars[1][2])
    @test ll2 == (8,1,5)

    point1 = pillar_points_1[25]
    @test point1 == Makie.Point{3,Float64}(-7.5, 2.45, 2.345)
    sidx1 = Hippocampus.assign_to_surface(point1, pm.normals, pm.μ)
    # first wall of the first pillar
    @test sidx1 == 15

    point2 = pillar_points_2[10]
    @test point2 == Makie.Point{3,Float64}(-6.785714285714286, 7.55, 0.815)
    sidx2 = Hippocampus.assign_to_surface(point2, pm.normals, pm.μ)
    # second wall of the first pillar
    @test sidx2 == 16

    d,pth = Hippocampus.distance(point1, point2, pm)
    @test d ≈ [5.764285714285714, 1.5300000000000002]
    
    @test pth ≈ Makie.Point{3, Float64}[[-7.5, 2.45, 2.345], [-7.5, 2.45, 2.345], [-7.55, 7.45, 2.345], [-7.55, 7.449999999999999, 2.345], [-6.785714285714286, 7.55, 0.815]]
end

@testset "Clustering" begin
    let
        rng = StableRNG(1234)
        n1 = 7 
        n2 = 19 
        nt = 103
        assignments = [zeros(Int64, nt) for _ in 1:2]
        centers = [randn(rng, 3, n1), randn(rng, 2, n2)]
        X = zeros(11,nt)
        Y = zeros(5,nt)
        q,r = qr(randn(rng, 11,11))
        w = q[:,1:5]
        for i in 1:nt
            c1 = rand(rng, 1:n1)
            c2 = rand(rng, 1:n2)
            assignments[1][i] = c1
            assignments[2][i] = c2
            Y[1:3,i] = centers[1][:,c1]
            Y[4:5,i] = centers[2][:,c2]
            X[:,i]  = w*Y[:,i]
        end
        km_result1 = Clustering.KmeansResult(centers[1], assignments[1], rand(rng, n1), rand(rng, 1:10, n1), rand(rng, 1:10,n1), 0.0, 100, true)
        km_result2 = Clustering.KmeansResult(centers[2], assignments[2], rand(rng, n2), rand(rng, 1:10,n2), rand(rng, 1:10, n2), 0.0, 100, true)
        X2,Y2 = Hippocampus.merge_responses(X, [km_result1, km_result2])
        @test size(X2,1) == 11 
        @test size(Y2,1) == 5
        # can we recover the original matrix?
        Wp = X2'\Y2'
        @test norm(Wp - w) < 1.1e-15
    end

end

@testset "Response fields" begin
    m_floor = Shadow("xy")(Hippocampus.floor_topology3(;nrefinements=3));
    binidx = [97, 98, 99, 100, 101, 104, 107, 108, 109, 110, 111, 112, 115, 116, 117, 118, 119, 120, 123, 124, 125, 126, 423, 425, 427, 428, 929, 930, 931, 933, 934, 935, 936, 937, 938, 940, 942, 944, 949, 1027, 1028, 1032, 1037, 1038, 1039, 1040, 1073, 1074, 1091, 1092, 1101, 1102, 1103, 1104]
    clusters = Hippocampus.merge_fields(m_floor, binidx)
    @test length(clusters) == 3
    @test length.(clusters) == [22,10,22]
end

@testset "Conjunections" begin
    # simple test
    rng = StableRNG(1234)
    spatial_field = [1,2,3,4]
    view_field = [1,2,3,4,5]
    idx = [CartesianIndex{4}(rand(rng, 1:10),rand(rng, 1:10),1,1) for _ in 1:100]
    weight = zeros(100)
    occupancy = fill(1.0, 100)
    fidx = findall(k->in(view_field)(k[1])&&in(spatial_field)(k[2]),idx)
    weight[fidx] .= 5.0
    jm_test = Hippocampus.JointMap(weight, occupancy, idx, [3,2,1])
    # test we get the same result whether we look space conditioned on view
    λ_covered,λ_sub =Hippocampus.conjunctions2(jm_test, view_field, spatial_field, 1)
    @test λ_covered ≈ 5.0
    @test maximum(λ_sub) ≈ 0.0
    # ... or view conditioned on space
    λ_covered,λ_sub =Hippocampus.conjunctions2(jm_test, view_field, spatial_field, 2)
    @test λ_covered ≈ 5.0
    @test maximum(λ_sub) ≈ 0.0

    # .. some residual spatial preference
    fidx2 = findall(k->in(spatial_field)(k[2]),idx)
    weight[fidx2] = max.(weight[fidx2], 2.5)
    jm_test = Hippocampus.JointMap(weight, occupancy, idx, [3,2,1])
    λ_covered,λ_sub =Hippocampus.conjunctions2(jm_test, view_field, spatial_field, 1)
    # in this case, λ_sub should all contain of 2.5, since we are matching spatial locations
    # from the spatial field, but view locations outside the view field
    @test extrema(λ_sub) == (2.5, 2.5)
end

@testset "Poster selectivity" begin
    # create some synthetic data
    rng = StableRNG(1234)
    # simulate a "cell" that prefers poster 1 and 3
    nt = 400
    nspikes = zeros(Int64, nt)
    posterid = zeros(Int64, nt)
    λ = fill(0.5, 6)
    λ[1] = 5.0
    λ[3] = 4.0
    for i in 1:nt
        pidx = rand(rng, 1:6)
        posterid[i] = pidx
        if pidx == 1 
            nspikes[i] = rand(rng, 4:7)
        elseif pidx == 3
            nspikes[i] = rand(rng, 3:5)
        else
            nspikes[i] = rand(rng, 0:2)
        end
    end
    vv0, vv, model = Hippocampus.compute_poster_selectivity(nspikes, posterid)
    @test vv0  < percentile(vv, 0.01)
    _, _,_, poster_pref = Hippocampus.find_preferred_poster(nspikes,posterid)
    @test poster_pref == [1,3]
end

@testset "Stability" begin
    # simple square map
    m1 = zeros(7,7)
    m2 = zeros(7,7)
    m1[1,3] = 1.0
    m2[1,3] = 1.0
    A = adjacencymatrix(7,7)
    D = Hippocampus.distancematrix(A)
    cc = Hippocampus.heat_kernel_cross_correlation(vec(m1), vec(m2), D;σ=1)
    @test cc ≈ 0.958702627737268
    # slight shift
    m2 = zeros(7,7)
    m2[3,3] = 1.0
    cc = Hippocampus.heat_kernel_cross_correlation(vec(m1), vec(m2), D;σ=1)
    @test cc ≈ -0.0316209238775601
    m2 = zeros(7,7)
    m2[4,4] = 1.0
    cc = Hippocampus.heat_kernel_cross_correlation(vec(m1), vec(m2), D;σ=1)
    @test cc ≈ -0.04994149195925211
    m1 = zeros(7,7)
    m2 = zeros(7,7)
    m1[1,1] = 1.0
    m2[7,7] = 1.0
    cc = Hippocampus.heat_kernel_cross_correlation(vec(m1), vec(m2), D;σ=1)
    @test cc ≈ -0.024776647216171628 
end