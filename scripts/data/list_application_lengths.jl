#!/usr/bin/env julia
# Length of every molecule of an application run (10–20mer), with its spread over
# the repeated scans. Label-free: reads chain_report.tsv and positions.tsv of a
# run_molecule_consensus_chitosan.jl output; no label, reading or expected count.
#
# Usage:
#   julia --project=. scripts/data/list_application_lengths.jl --run RUN_DIR --outdir NEW_DIR
#
# A molecule is a consensus track. For each one:
#   N_low, N_high   range of the per-scan counts before the consensus (N_scan);
#   N               most frequent final count, NA when two counts tie;
#   status          repeated   at least 3 scans and per-scan counts within 1;
#                   spread     at least 3 scans, per-scan counts further apart;
#                   few_scans  1 or 2 scans: the count has no useful repeat;
#   length_nm       contour length from the first to the last lobe centre, median
#                   over the scans, and its SD over them (NA for one scan);
#   spacing_nm      median over the scans of contour length / (final count - 1).
# The status describes how well a count repeats. It does not show that the count
# is right: an error shared by all scans of a molecule repeats too.
# Output: lengths.tsv (one row per molecule) and report.md.
using STMFit.ReconstructedUnitAssignment
using Printf, Statistics

const MIN_REPEATS = 3

function lengths_options(args)
    ("--help" in args || "-h" in args || isempty(args)) && return nothing
    o = Dict{String,String}(); i = 1
    while i <= length(args)
        args[i] in ("--run", "--outdir") && i < length(args) || error("Unknown option or missing value: $(args[i])")
        o[args[i]] = args[i+1]; i += 2
    end
    for k in ("--run", "--outdir")
        haskey(o, k) || error("Required: $k")
    end
    (ispath(o["--outdir"]) || islink(o["--outdir"])) && error("Output exists: $(o["--outdir"])")
    return o
end

"Most frequent value, or nothing when two values tie."
function strict_mode(v)
    n = Dict(x => count(==(x), v) for x in unique(v)); top = maximum(values(n))
    best = [x for (x, c) in n if c == top]
    return length(best) == 1 ? only(best) : nothing
end

count_status(counts) = length(counts) < MIN_REPEATS ? "few_scans" :
                       maximum(counts) - minimum(counts) <= 1 ? "repeated" : "spread"

"Length of the polyline through the lobe centres, in chain order."
contour_length(P) = sum(hypot(P[k+1][1] - P[k][1], P[k+1][2] - P[k][2]) for k in 1:length(P)-1; init=0.0)

"One row per molecule: `chains` from chain_report.tsv, `lobes` from positions.tsv."
function molecule_lengths(chains, lobes)
    xy = Dict{String,Vector{Tuple{Int,Float64,Float64}}}()
    for r in lobes
        push!(get!(xy, r["file"], Tuple{Int,Float64,Float64}[]), (parse(Int, r["lobe"]), parse(Float64, r["x_nm"]), parse(Float64, r["y_nm"])))
    end
    tracks = Dict{Int,Vector{Dict{String,String}}}()
    for r in chains
        push!(get!(tracks, parse(Int, r["track"]), Dict{String,String}[]), r)
    end
    out = NamedTuple[]
    for t in sort(collect(keys(tracks)))
        R = sort(tracks[t]; by=r -> r["file"])
        counts = [parse(Int, r["N_scan"]) for r in R]; final = [parse(Int, r["N_selected"]) for r in R]
        L = [contour_length([(p[2], p[3]) for p in sort(xy[r["file"]])]) for r in R]
        push!(out, (track=t, first_scan=R[1]["file"], scans=length(R), N=strict_mode(final), N_low=minimum(counts), N_high=maximum(counts),
            status=count_status(counts), length_nm=median(L), length_sd_nm=length(L) > 1 ? std(L) : NaN,
            spacing_nm=median([n > 1 ? l / (n - 1) : NaN for (l, n) in zip(L, final)])))
    end
    return out
end

show_nm(x) = isnan(x) ? "NA" : @sprintf("%.2f", x)

function lengths_main(args=ARGS)
    o = lengths_options(args)
    o === nothing && return println("list_application_lengths.jl --run RUN_DIR --outdir NEW_DIR")
    M = molecule_lengths(read_table(joinpath(o["--run"], "chain_report.tsv"))[2], read_table(joinpath(o["--run"], "positions.tsv"))[2])
    mkpath(o["--outdir"])
    cells(m) = [m.track, m.first_scan, m.scans, m.N === nothing ? "NA" : m.N, m.N_low, m.N_high, m.status, show_nm(m.length_nm), show_nm(m.length_sd_nm), show_nm(m.spacing_nm)]
    head = ["track", "first_scan", "scans", "N", "N_low", "N_high", "status", "length_nm", "length_sd_nm", "spacing_nm"]
    open(joinpath(o["--outdir"], "lengths.tsv"), "w") do io
        println(io, join(head, '\t'))
        foreach(m -> println(io, join(cells(m), '\t')), M)
    end
    md = IOBuffer()
    println(md, "# Molecule lengths: $(basename(rstrip(o["--run"], '/')))\n")
    println(md, "A molecule is a consensus track. `repeated`: at least $MIN_REPEATS scans with per-scan counts within 1; `spread`: at least $MIN_REPEATS scans, counts further apart; `few_scans`: 1 or 2 scans. A count that repeats is not proved right: an error shared by all scans repeats too. Lengths run from the first to the last unit centre.\n")
    println(md, "| status | molecules | median N | N range | median length (nm) | median length SD (nm) |\n|---|---:|---:|---|---:|---:|")
    for s in ("repeated", "spread", "few_scans")
        S = [m for m in M if m.status == s]; isempty(S) && continue
        N = [m.N for m in S if m.N !== nothing]; sd = [m.length_sd_nm for m in S if !isnan(m.length_sd_nm)]
        println(md, "| $s | $(length(S)) | $(isempty(N) ? "NA" : median(N)) | $(isempty(N) ? "NA" : "$(minimum(N))–$(maximum(N))") | $(show_nm(median([m.length_nm for m in S]))) | $(isempty(sd) ? "NA" : show_nm(median(sd))) |")
    end
    println(md, "\n| ", join(head, " | "), " |\n|", repeat("---|", length(head)))
    foreach(m -> println(md, "| ", join(cells(m), " | "), " |"), M)
    write(joinpath(o["--outdir"], "report.md"), take!(md))
    println("$(length(M)) molecules -> $(o["--outdir"])")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && lengths_main()
