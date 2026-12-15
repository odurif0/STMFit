# Molecule lengths of an application run, on synthetic run tables.
#   julia --project=. test/test_application_lengths.jl
using Test
include(joinpath(@__DIR__, "..", "scripts", "data", "list_application_lengths.jl"))

@testset "molecule lengths and repeat status" begin
    @test strict_mode([6, 6, 7]) == 6 && strict_mode([6, 7]) === nothing
    @test count_status([6, 7]) == "few_scans" && count_status([6, 7, 6]) == "repeated" && count_status([6, 8, 7]) == "spread"
    @test contour_length([(0.0, 0.0), (3.0, 4.0), (3.0, 5.0)]) ≈ 6.0 && contour_length([(1.0, 1.0)]) == 0.0
    mktempdir() do tmp
        run = mkpath(joinpath(tmp, "run"))
        # track 2 comes first in the table; scan b is counted 3 and corrected to 2; track 1 has one scan
        write(joinpath(run, "chain_report.tsv"), join(["file\tN_scan\tN_selected\ttrack", "a.sxm\t2\t2\t2", "b.sxm\t3\t2\t2",
            "c.sxm\t2\t2\t2", "d.sxm\t3\t3\t1"], "\n") * "\n")
        write(joinpath(run, "positions.tsv"), join(["file\tlobe\tx_nm\ty_nm", "a.sxm\t2\t0.6\t0.0", "a.sxm\t1\t0.0\t0.0",
            "b.sxm\t1\t0.0\t0.0", "b.sxm\t2\t0.0\t0.7", "c.sxm\t1\t1.0\t0.0", "c.sxm\t2\t1.8\t0.0",
            "d.sxm\t3\t1.2\t0.0", "d.sxm\t1\t0.0\t0.0", "d.sxm\t2\t0.6\t0.0"], "\n") * "\n")
        out = joinpath(tmp, "out")
        redirect_stdout(() -> lengths_main(["--run", run, "--outdir", out]), devnull)
        l = readlines(joinpath(out, "lengths.tsv"))
        @test l[2] == "1\td.sxm\t1\t3\t3\t3\tfew_scans\t1.20\tNA\t0.60"     # lobes are put in chain order
        @test l[3] == "2\ta.sxm\t3\t2\t2\t3\trepeated\t0.70\t0.10\t0.70"
        @test length(l) == 3 && occursin("| repeated | 1 | 2.0 | 2–2 | 0.70 | 0.10 |", read(joinpath(out, "report.md"), String))
        @test_throws ErrorException lengths_main(["--run", run, "--outdir", out])     # output exists
    end
end
