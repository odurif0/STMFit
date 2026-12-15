# Molecule lengths of an application run, on synthetic run tables.
#   julia --project=. test/test_application_lengths.jl
using Test
include(joinpath(@__DIR__, "..", "scripts", "data", "list_application_lengths.jl"))

@testset "molecule lengths and repeat status" begin
    @test strict_mode([6, 6, 7]) == 6 && strict_mode([6, 7]) === nothing
    @test count_status([6, 7]) == "few_scans" && count_status([6, 7, 6]) == "repeated" && count_status([6, 8, 7]) == "spread"
    @test contour_length([(0.0, 0.0), (3.0, 4.0), (3.0, 5.0)]) ≈ 6.0 && contour_length([(1.0, 1.0)]) == 0.0
    @test scan_session("250706_021.sxm") == "250706" && scan_session("240311_Cu100061.sxm") == "240311"
    @test scan_session("20241114_LHe_Cu100_241114_015.sxm") == "241114" && scan_session("a.sxm") === nothing
    mktempdir() do tmp
        run = mkpath(joinpath(tmp, "run")); day = "250101"
        # tracks 2 and 3 are one molecule (centres 1 nm apart, 3 scans in all); track 1 is 50 nm away;
        # track 4 has the position of track 1 in another session
        write(joinpath(run, "chain_report.tsv"), join(["file\tN_scan\tN_selected\ttrack", "$(day)_001.sxm\t2\t2\t2", "$(day)_002.sxm\t3\t2\t2",
            "$(day)_003.sxm\t2\t2\t3", "$(day)_004.sxm\t3\t3\t1", "250102_001.sxm\t2\t2\t4"], "\n") * "\n")
        lobe(f, k, x, y, X) = "$f.sxm\t$k\t$x\t$y\t$(X + x)\t$y"
        write(joinpath(run, "positions.tsv"), join(["file\tlobe\tx_nm\ty_nm\tabs_x_nm\tabs_y_nm",
            lobe("$(day)_001", 2, 0.6, 0.0, 0), lobe("$(day)_001", 1, 0.0, 0.0, 0), lobe("$(day)_002", 1, 0.0, 0.0, 0), lobe("$(day)_002", 2, 0.0, 0.7, 0),
            lobe("$(day)_003", 1, 1.0, 0.0, 0), lobe("$(day)_003", 2, 1.8, 0.0, 0),
            lobe("$(day)_004", 3, 1.2, 0.0, 50), lobe("$(day)_004", 1, 0.0, 0.0, 50), lobe("$(day)_004", 2, 0.6, 0.0, 50),
            lobe("250102_001", 1, 0.0, 0.0, 50), lobe("250102_001", 2, 0.5, 0.0, 50)], "\n") * "\n")
        out = joinpath(tmp, "out")
        redirect_stdout(() -> lengths_main(["--run", run, "--outdir", out]), devnull)
        l = readlines(joinpath(out, "lengths.tsv"))
        @test l[2] == "1\t1\t250101_004.sxm\t1\t3\t3\t3\tfew_scans\t1.20\tNA\t0.60"     # lobes are put in chain order
        @test l[3] == "2\t2+3\t250101_001.sxm\t3\t2\t2\t3\trepeated\t0.70\t0.10\t0.70"
        @test l[4] == "3\t4\t250102_001.sxm\t1\t2\t2\t2\tfew_scans\t0.50\tNA\t0.50"
        @test length(l) == 4 && occursin("| repeated | 1 | 2.0 | 2–2 | 0.70 | 0.10 |", read(joinpath(out, "report.md"), String))
        @test_throws ErrorException lengths_main(["--run", run, "--outdir", out])     # output exists
    end
end
