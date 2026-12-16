#!/usr/bin/env julia

# ──────────────────────────────────────────────────────────────────────────────
# extract_lobe_features.jl — Run the 2D chain Gaussian fit and extract per-lobe
# features for unit assignment diagnostics.
#
# This script re-runs the same fit as batch_full.jl (circular sweep →
# circ→ell refinement → GCV selection) for each SXM file and extracts the
# per-lobe Gaussian parameters of the selected model. It also saves the
# chain axis direction for downstream aligned feature and patch diagnostics.
#
# The output TSV has one row per lobe with columns:
#   file, N, lobe, amplitude, x_nm, y_nm, t_nm, u_nm,
#   sigma_parallel_nm, sigma_perp_nm, spacing_prev_nm, amp_rel,
#   axis_x, axis_y, origin_x_nm, origin_y_nm, gcv, source
#
# Usage:
#   STMFIT_DATA_DIR=/path/to/data julia -t 4 --project=. \
#       scripts/pipeline/extract_lobe_features.jl \
#       --config config/chitosan.toml \
#       --out results/unit_separability/lobe_features.tsv
#
#   # Specific files only
#   STMFIT_DATA_DIR=/path/to/data julia --project=. \
#       scripts/pipeline/extract_lobe_features.jl \
#       --config config/chitosan.toml \
#       --files 240817_002.sxm,240817_003.sxm \
#       --out results/unit_separability/lobe_features.tsv
#
#   # Chunk for HPC
#   STMFIT_DATA_DIR=/path/to/data julia --project=. \
#       scripts/pipeline/extract_lobe_features.jl --config config/chitosan.toml \
#       --chunk 1/4 --out results/unit_separability/lobe_features_chunk01.tsv
# ──────────────────────────────────────────────────────────────────────────────

using GaussianFit2D
using GaussianFit2D: ChainSweepConfig, ChainModelResult
using Printf
using TOML
using Dates
using STMSXMIO: SXMImage, SXMChannel

const DEFAULT_DATA_DIR = get(ENV, "STMFIT_DATA_DIR", "")
const DEFAULT_CONFIG = "config/chitosan.toml"
const DEFAULT_OUT = "results/unit_separability/lobe_features.tsv"

function _parse_cli(args)
    config_file = DEFAULT_CONFIG
    data_dir = DEFAULT_DATA_DIR
    out_tsv = DEFAULT_OUT
    files::Union{Nothing,Vector{String}} = nothing
    chunk_idx = 1
    chunk_total = 1
    exclude_file = ""
    selected_summary = ""
    manifest_file = ""
    primary_only = false

    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--config"
            config_file = args[i+1]; i += 2
        elseif startswith(arg, "--config=")
            config_file = split(arg, "=", limit=2)[2]; i += 1
        elseif arg == "--data-dir"
            data_dir = args[i+1]; i += 2
        elseif startswith(arg, "--data-dir=")
            data_dir = split(arg, "=", limit=2)[2]; i += 1
        elseif arg == "--out"
            out_tsv = args[i+1]; i += 2
        elseif startswith(arg, "--out=")
            out_tsv = split(arg, "=", limit=2)[2]; i += 1
        elseif arg == "--files"
            files = split(args[i+1], ","); i += 2
        elseif startswith(arg, "--files=")
            files = split(split(arg, "=", limit=2)[2], ","); i += 1
        elseif arg == "--chunk"
            parts = split(args[i+1], "/")
            chunk_idx = parse(Int, parts[1]); chunk_total = parse(Int, parts[2]); i += 2
        elseif startswith(arg, "--chunk=")
            parts = split(split(arg, "=", limit=2)[2], "/")
            chunk_idx = parse(Int, parts[1]); chunk_total = parse(Int, parts[2]); i += 1
        elseif arg == "--exclude-from"
            exclude_file = args[i+1]; i += 2
        elseif startswith(arg, "--exclude-from=")
            exclude_file = split(arg, "=", limit=2)[2]; i += 1
        elseif arg == "--selected-summary"
            selected_summary = args[i+1]; i += 2
        elseif startswith(arg, "--selected-summary=")
            selected_summary = split(arg, "=", limit=2)[2]; i += 1
        elseif arg == "--manifest"
            manifest_file = args[i+1]; i += 2
        elseif startswith(arg, "--manifest=")
            manifest_file = split(arg, "=", limit=2)[2]; i += 1
        elseif arg == "--primary-only"
            primary_only = true; i += 1
        elseif arg in ("-h", "--help")
            println("""
            Usage: STMFIT_DATA_DIR=/data julia -t 4 --project=. scripts/pipeline/extract_lobe_features.jl [options]

            Options:
              --config PATH      Calibration TOML [$(DEFAULT_CONFIG)]
              --data-dir PATH    SXM data directory [\$STMFIT_DATA_DIR]
              --out PATH         Output TSV [$(DEFAULT_OUT)]
              --files LIST       Comma-separated SXM filenames (default: all in data dir)
              --chunk I/N        Process chunk I of N (for HPC parallelism)
              --exclude-from F   Exclude files listed in F (one per line, # comments)
              --selected-summary S  Optional batch summary TSV. If provided,
                                    features are extracted at N_selected from
                                    the summary instead of raw best GCV.
                                    Adaptive runs also require refined_policy to
                                    replay the selected support (base and split).
                                    An optional support_threshold_rule column
                                    replaces the config's rule per scan.
              --manifest M      Optional benchmark manifest for quality filtering
              --primary-only    With --manifest, keep only clean/clean_target files
            """)
            exit(0)
        else
            error("Unknown argument: $arg")
        end
    end

    isempty(data_dir) && error("No data directory: set STMFIT_DATA_DIR or pass --data-dir")
    isdir(data_dir) || error("Data directory not found: $data_dir")
    isfile(config_file) || error("Config not found: $config_file")

    return config_file, data_dir, out_tsv, files, chunk_idx, chunk_total,
           exclude_file, selected_summary, manifest_file, primary_only
end

function _read_exclude_set(path::String)
    isempty(path) && return Set{String}()
    isfile(path) || return Set{String}()
    s = Set{String}()
    for line in readlines(path)
        strip(line) == "" && continue
        startswith(strip(line), '#') && continue
        push!(s, basename(strip(line)))
    end
    return s
end

# Replay the selected support; do not rerun selection or infer it from N.
# The robust guard may overwrite selection_source after an accepted rescue,
# but batch_full.jl preserves the active support in refined_policy.
function _selected_uses_rescue(row, selection_policy)
    refined = get(row, "refined_policy", "")
    policy = refined
    for suffix in ("_robust_guard_audit_only", "_robust_guard")
        if endswith(policy, suffix)
            policy = chop(policy; tail=length(suffix))
            break
        end
    end
    policy == "adaptive_support_rescue" && return true
    policy in ("adaptive_support_rescue_keep", "adaptive_support_rescue_failed",
               "adaptive_support_rescue_reject_no_improvement",
               "adaptive_support_rescue_reject_circ_ell_incoherent",
               "adaptive_support_rescue_reject_infeasible") && return false

    policies = (selection_policy, refined, get(row, "selection_policy", ""),
                get(row, "selection_source", ""), get(row, "refined_source", ""))
    if any(p -> startswith(p, "adaptive_support"), policies)
        error("Missing or unrecognized adaptive-support refined_policy $(repr(refined)) " *
              "for $(row["filepath"]); supply the original counting summary, not N alone")
    end
    return false # Legacy nonadaptive filepath/N_selected summaries.
end

# Optional registered support for repeated-scan consensus refits: the image is
# cropped to an image-coordinate box (nm) around the molecule located by
# absolute-frame registration; the unchanged fixed-N fitter then runs on it.
function _selected_roi(row::AbstractDict, file::AbstractString)
    mode = get(row, "refit_support", "scan")
    mode in ("", "scan") && return nothing
    mode == "registered_roi" || error("Unknown refit_support $(repr(mode)) for $file")
    box = [tryparse(Float64, get(row, k, "")) for k in ("roi_x0_nm", "roi_y0_nm", "roi_x1_nm", "roi_y1_nm")]
    all(v -> v !== nothing && isfinite(v), box) && box[1] < box[3] && box[2] < box[4] ||
        error("Invalid registered ROI for $file")
    return (box[1], box[2], box[3], box[4])
end

function _crop_image(img, roi)
    sx = img.range_nm[1] / (img.width - 1); sy = img.range_nm[2] / (img.height - 1)
    c0 = clamp(floor(Int, roi[1] / sx) + 1, 1, img.width); c1 = clamp(ceil(Int, roi[3] / sx) + 1, 1, img.width)
    r0 = clamp(floor(Int, roi[2] / sy) + 1, 1, img.height); r1 = clamp(ceil(Int, roi[4] / sy) + 1, 1, img.height)
    c1 - c0 >= 8 && r1 - r0 >= 8 || error("Registered ROI is too small after clipping")
    chans = [SXMChannel(c.name, c.unit, c.direction, c.data[r0:r1, c0:c1]) for c in img.channels]
    cropped = SXMImage(img.filepath, img.header, c1 - c0 + 1, r1 - r0 + 1,
                       ((c1 - c0) * sx, (r1 - r0) * sy), img.offset_nm, chans)
    return cropped, (c0 - 1) * sx, (r0 - 1) * sy
end

function _read_selected_context(path::String; selection_policy::AbstractString="")
    selected = Dict{String,NamedTuple{(:n, :use_rescue, :roi),Tuple{Int,Bool,Union{Nothing,NTuple{4,Float64}}}}}()
    isempty(path) && return selected
    isfile(path) || error("Selected summary not found: $path")
    lines = readlines(path)
    isempty(lines) && error("Empty selected summary: $path")
    header = String.(strip.(split(lines[1], '\t'; keepempty=true)))
    length(unique(header)) == length(header) || error("Duplicate summary columns: $path")
    "filepath" in header || error("Summary missing filepath column: $path")
    "N_selected" in header || error("Summary missing N_selected column: $path")
    for (line_no, line) in enumerate(lines[2:end])
        isempty(strip(line)) && continue
        vals = String.(strip.(split(line, '\t'; keepempty=true)))
        length(vals) == length(header) || error("Malformed selected summary row $(line_no + 1): $path")
        row = Dict(zip(header, vals))
        file = basename(row["filepath"])
        isempty(file) && error("Empty filepath in selected summary: $path")
        haskey(selected, file) && error("Duplicate selected-summary file: $file")
        n = tryparse(Int, row["N_selected"])
        n !== nothing && n > 0 || error("Invalid N_selected for $file: $(row["N_selected"])")
        get(row, "status", "ok") == "ok" || error("Unsuccessful counting row for $file")
        selected[file] = (n=n, use_rescue=_selected_uses_rescue(row, selection_policy), roi=_selected_roi(row, file))
    end
    isempty(selected) && error("No selected counts in summary: $path")
    return selected
end

# Optional per-scan support rule (column support_threshold_rule, written by the
# molecule-consensus driver when geometry and counting use different supports).
# It replaces the config's rule for that scan's fixed-N refit; empty = config.
const SUPPORT_RULES = ("profile_quantile_noise", "half_maximum_cap")

function _read_selected_rules(path::String)
    rules = Dict{String,String}()
    isempty(path) && return rules
    header, rows = _summary_rows(path)
    "support_threshold_rule" in header || return rules
    for row in rows
        rule = row["support_threshold_rule"]
        isempty(rule) && continue
        rule in SUPPORT_RULES || error("Unknown support_threshold_rule $(repr(rule)) for $(row["filepath"])")
        rules[basename(row["filepath"])] = rule
    end
    return rules
end

function _summary_rows(path::String)
    lines = readlines(path)
    header = String.(strip.(split(lines[1], '\t'; keepempty=true)))
    rows = [Dict(zip(header, String.(strip.(split(line, '\t'; keepempty=true))))) for line in lines[2:end] if !isempty(strip(line))]
    return header, rows
end

# The replay requires the actual configured values, not new physical defaults.
function _selected_rescue_settings(model)
    for key in ("adaptive_rescue_support_noise_k", "adaptive_rescue_support_padding_nm")
        haskey(model, key) || error("Accepted adaptive support requires model.$key")
        value = model[key]
        value isa Real && !(value isa Bool) && isfinite(value) ||
            error("model.$key must be a finite number")
    end
    noise_k = Float64(model["adaptive_rescue_support_noise_k"])
    padding = Float64(model["adaptive_rescue_support_padding_nm"])
    noise_k > 0 || error("adaptive_rescue_support_noise_k must be positive")
    padding >= 0 || error("adaptive_rescue_support_padding_nm must be nonnegative")
    return noise_k, padding
end

function _read_manifest_quality(path::String)
    quality = Dict{String,String}()
    isempty(path) && return quality
    isfile(path) || error("Manifest not found: $path")
    m = TOML.parsefile(path)
    files = get(m, "files", Dict{String,Any}())
    for (file, info_any) in files
        info = info_any isa Dict ? info_any : Dict{String,Any}()
        quality[file] = String(get(info, "quality", "clean"))
    end
    return quality
end

_is_primary_quality(q::String) = !(q in ("poor_quality", "excluded"))

_score(r, criterion) = lowercase(String(criterion)) == "gcv" ? r.gcv :
                       lowercase(String(criterion)) == "aicc" ? r.aicc :
                       lowercase(String(criterion)) == "cv" ? r.cv_nll_mean : r.bic
_valid(r, criterion) = r.success && r.valid && isfinite(_score(r, criterion))

function _best_by_n(results, criterion; flagged_ok=false)
    by_n = Dict{Int,Any}()
    for r in results
        (flagged_ok ? r.success && isfinite(_score(r, criterion)) : _valid(r, criterion)) || continue
        if !haskey(by_n, r.n) || _score(r, criterion) < _score(by_n[r.n], criterion)
            by_n[r.n] = r
        end
    end
    return by_n
end

function _effective_best(by_ell, by_circ, criterion)
    best_n, best_r, best_source, best_s = 0, nothing, "NA", Inf
    for n in sort(unique(vcat(collect(keys(by_ell)), collect(keys(by_circ)))))
        r_ell = get(by_ell, n, nothing); r_circ = get(by_circ, n, nothing)
        s_ell = r_ell === nothing ? Inf : _score(r_ell, criterion)
        s_circ = r_circ === nothing ? Inf : _score(r_circ, criterion)
        if min(s_ell, s_circ) < best_s
            best_n, best_s = n, min(s_ell, s_circ)
            best_r, best_source = s_ell <= s_circ ? (r_ell, "ell") : (r_circ, "circ")
        end
    end
    return best_n, best_r, best_source
end

function _best_for_n(by_ell, by_circ, n::Int, criterion)
    r_ell = get(by_ell, n, nothing)
    r_circ = get(by_circ, n, nothing)
    r_ell === nothing && r_circ === nothing && return nothing, "NA"
    s_ell = r_ell === nothing ? Inf : _score(r_ell, criterion)
    s_circ = r_circ === nothing ? Inf : _score(r_circ, criterion)
    return s_ell <= s_circ ? (r_ell, "ell") : (r_circ, "circ")
end

# Refine circular results to elliptical (same as visual_inspect_chitosan_cases.jl)
function _refine_circ_to_ell(results_circ, img, pcfg, ccfg_ell, ctx_circ)
    refined = ChainModelResult[]
    xs, ys, zimg, mask, x, y, z, noise = GaussianFit2D._fused_roi_data(img, pcfg)
    xfit, yfit, zfit, ac_fit, _, _ = GaussianFit2D._chain_fit_data(x, y, z, ctx_circ.axisctx_full, ccfg_ell;
        background=GaussianFit2D._off_roi_background(zimg, mask))
    n_eff = max(10, length(zfit) ÷ 9)
    ccfg_refine = deepcopy(ccfg_ell)
    ccfg_refine.skip_global = true; ccfg_refine.chain_solver == "active_set" || (ccfg_refine.max_iter = 50); ccfg_refine.multistart = 1
    for r_c in results_circ
        r_c.success || continue
        n = r_c.n
        n_prefix = 1 + (ccfg_refine.chain_tilted_baseline ? 2 : 0)
        split_idx = n_prefix + n + GaussianFit2D._chain_spacing_param_count(n, ccfg_refine) + n
        n_sigma_types = GaussianFit2D._chain_sigma_param_count(n, ccfg_refine)
        sigma_block = r_c.params[(split_idx+1):(split_idx+n_sigma_types)]
        tail_start = split_idx + n_sigma_types + 1
        tail = tail_start <= length(r_c.params) ? r_c.params[tail_start:end] : Float64[]
        p_init = vcat(r_c.params[1:split_idx], sigma_block, sigma_block, tail)
        try
            r = GaussianFit2D._fit_chain_n(xs, ys, zimg, xfit, yfit, zfit, noise, n, ac_fit, ccfg_refine; starts=1, warm_start=p_init)
            if r.success
                pred = GaussianFit2D._chain_model_values(xfit, yfit, r.params, n, ac_fit, ccfg_refine; amp_min=r.amp_min, amp_range=r.amp_range)
                GaussianFit2D._finalize_chain_result!(r, zfit, pred, noise, n, n_eff, z, xs, ys, zimg, xfit, yfit, ac_fit, ccfg_refine)
                push!(refined, r)
            end
        catch err
            @warn "elliptical refinement failed" n exception=(err, catch_backtrace())
        end
    end
    return refined
end

function _configs(model, preproc, output_dir; selected_context=nothing, support_rule="")
    pcfg = PatternConfig(filepath="", channel="Z", direction="fwd",
        stride=get(preproc, "stride", 1),
        flatten=get(preproc, "flatten", "plane+rows"),
        smooth_radius_px=get(preproc, "smooth_radius_px", 1),
        fwd_bwd_align=String(get(preproc, "fwd_bwd_align", "none")),
        output_dir=output_dir, no_plot=true)
    ccfg = ChainSweepConfig(n_min=Int(get(model, "n_min", 2)), n_max=Int(get(model, "n_max", 14)),
        spacing_min_nm=model["spacing_min_nm"], spacing_max_nm=model["spacing_max_nm"],
        fit_width_nm=model["fit_width_nm"],
        support_noise_k=model["support_noise_k"],
        support_padding_nm=model["support_padding_nm"],
        support_min_length_nm=get(model, "support_min_length_nm", 1.0),
        support_baseline_quantile=get(model, "support_baseline_quantile", 0.10),
        support_threshold_rule=String(get(model, "support_threshold_rule", "profile_quantile_noise")),
        support_threshold_fraction=Float64(get(model, "support_threshold_fraction", 0.5)),
        max_overlap=model["max_overlap"],
        global_maxtime=model["global_maxtime"], global_maxiter=model["global_maxiter"],
        max_iter=get(model, "max_iter", 300), multistart=get(model, "multistart", 1),
        cv_folds=get(model, "cv_folds", 5), cv_method=get(model, "cv_method", "gcv"),
        selection_criterion=get(model, "selection_criterion", "gcv"),
        sigma_parallel_min_nm=model["sigma_parallel_min_nm"],
        sigma_parallel_max_nm=model["sigma_parallel_max_nm"],
        sigma_perp_min_nm=get(model, "sigma_perp_min_nm", model["sigma_parallel_min_nm"]),
        sigma_perp_max_nm=get(model, "sigma_perp_max_nm", model["sigma_parallel_max_nm"]),
        kappa_max=get(model, "kappa_max", 10.0),
        kappa_weight=get(model, "kappa_weight", 1.0),
        min_amplitude_fraction=get(model, "min_amplitude_fraction", 0.3),
        shared_sigma_types=get(model, "shared_sigma_types", 0),
        chain_spacing_model=get(model, "chain_spacing_model", "free"),
        chain_tilted_baseline=get(model, "chain_tilted_baseline", true),
        chain_jacobian=String(get(model, "chain_jacobian", "finite")), chain_solver=String(get(model, "chain_solver", "lsqfit")), peak_profile=Symbol(String(get(model, "peak_profile", "gaussian"))),
        skew_ratio_max=Float64(get(model, "skew_ratio_max", 2.0)),
        intelligent_sweep=true, fuse_z_bwd=true)
    isempty(support_rule) || (ccfg.support_threshold_rule = support_rule)
    if selected_context !== nothing
        selected_context.n > 0 || error("Selected N must be positive")
        # This is a fixed-N refit on the already selected support, including for
        # split-width diagnostics. Do not reselect N or retry support variants.
        ccfg.n_min = ccfg.n_max = selected_context.n
        if selected_context.use_rescue
            ccfg.support_noise_k, ccfg.support_padding_nm = _selected_rescue_settings(model)
        end
    end
    ccfg_circ = deepcopy(ccfg); ccfg_circ.chain_circular_sigmas = true
    return pcfg, ccfg, ccfg_circ
end

function main()
    config_file, data_dir, out_tsv, files_opt, chunk_idx, chunk_total,
    exclude_file, selected_summary, manifest_file, primary_only = _parse_cli(ARGS)
    exclude_set = _read_exclude_set(exclude_file)
    cfg = TOML.parsefile(config_file)
    model, preproc = cfg["model"], get(cfg, "preprocessing", Dict{String,Any}())
    criterion = get(model, "selection_criterion", "gcv")
    selected_contexts = _read_selected_context(selected_summary;
        selection_policy=String(get(model, "selection_policy", "")))
    selected_rules = _read_selected_rules(selected_summary)
    manifest_quality = _read_manifest_quality(manifest_file)

    # Determine file list
    if files_opt !== nothing
        all_files = String.(strip.(files_opt))
    elseif !isempty(selected_contexts)
        all_files = sort(collect(keys(selected_contexts)))
    else
        all_files = sort([f for f in readdir(data_dir) if endswith(lowercase(f), ".sxm")])
    end
    all_files = [f for f in all_files if !(basename(f) in exclude_set)]
    if !isempty(manifest_file)
        manifest_files = Set(keys(manifest_quality))
        all_files = [f for f in all_files if basename(f) in manifest_files]
    end
    if primary_only
        all_files = [f for f in all_files if _is_primary_quality(get(manifest_quality, basename(f), "clean"))]
    end

    # Chunk selection
    if chunk_total > 1
        chunk_files = [f for (i, f) in enumerate(all_files) if mod1(i, chunk_total) == chunk_idx]
    else
        chunk_files = all_files
    end

    println("Extracting lobe features for ", length(chunk_files), " files (chunk ", chunk_idx, "/", chunk_total, ")")

    # Fail before any SXM read/output if selected support metadata is unusable.
    if !isempty(selected_summary)
        for fn in chunk_files
            haskey(selected_contexts, fn) || error("No selected context for requested file: $fn")
        end
        any(fn -> selected_contexts[fn].use_rescue, chunk_files) && _selected_rescue_settings(model)
    end

    mkpath(dirname(out_tsv))

    open(out_tsv, "w") do io
        println(io, join([
            "file", "N", "lobe", "amplitude", "x_nm", "y_nm", "t_nm", "u_nm",
            "sigma_parallel_nm", "sigma_perp_nm", "spacing_prev_nm", "amp_rel",
            "skew_ratio",
            "axis_x", "axis_y", "origin_x_nm", "origin_y_nm",
            "baseline", "tilt_x", "tilt_y", "gcv", "source"
        ], '\t'))

        for (i_file, fn) in enumerate(chunk_files)
            fp = joinpath(data_dir, fn)
            isfile(fp) || (@warn "File not found: $fn"; continue)

            try
                img = read_sxm(fp)
                roi = haskey(selected_contexts, fn) ? selected_contexts[fn].roi : nothing
                xoff, yoff = 0.0, 0.0
                roi === nothing || ((img, xoff, yoff) = _crop_image(img, roi))
                pcfg, ccfg, ccfg_circ = _configs(model, preproc, dirname(out_tsv);
                    selected_context=get(selected_contexts, fn, nothing), support_rule=get(selected_rules, fn, ""))
                pcfg.filepath = fp

                results_circ, _, ctx = chain_gaussian_sweep(img, pcfg, ccfg_circ)
                results_ell = _refine_circ_to_ell(results_circ, img, pcfg, ccfg, ctx)

                by_ell = _best_by_n(results_ell, criterion)
                by_circ = _best_by_n(results_circ, criterion)
                if haskey(selected_contexts, fn)
                    best_n = selected_contexts[fn].n
                    best_r, best_source = _best_for_n(by_ell, by_circ, best_n, criterion)
                    if best_r === nothing
                        # Counting (batch_full.jl) may select an N whose fit carries a quality
                        # flag (it falls back to the best fit); describe that same model and
                        # mark it in the source column.
                        best_r, best_source = _best_for_n(_best_by_n(results_ell, criterion; flagged_ok=true),
                                                          _best_by_n(results_circ, criterion; flagged_ok=true), best_n, criterion)
                        if best_r !== nothing
                            @warn "Selected N=$best_n of $fn has only flagged fits ($(best_r.reason)); using the best one"
                            best_source *= "_flagged"
                        end
                    end
                else
                    best_n, best_r, best_source = _effective_best(by_ell, by_circ, criterion)
                end

                if best_r === nothing
                    @warn "No valid fit for $fn"
                    continue
                end

                ccfg_sel = startswith(best_source, "circ") ? ccfg_circ : ccfg
                b0, feats, ts, us, spars, sperps = GaussianFit2D._decode_chain(
                    best_r.params, best_r.n, ctx.axisctx, ccfg_sel;
                    amp_min=best_r.amp_min, amp_range=best_r.amp_range)
                tilt_x = ccfg_sel.chain_tilted_baseline && length(best_r.params) >= 3 ? best_r.params[2] : 0.0
                tilt_y = ccfg_sel.chain_tilted_baseline && length(best_r.params) >= 3 ? best_r.params[3] : 0.0

                amax = maximum([f.amplitude for f in feats])
                ax, ay = ctx.axisctx.axis
                ox, oy = ctx.axisctx.origin

                for k in 1:length(feats)
                    spacing_prev = k == 1 ? NaN : ts[k] - ts[k-1]
                    println(io, join([
                        fn, string(best_r.n), string(k),
                        @sprintf("%.8e", feats[k].amplitude),
                        @sprintf("%.6f", feats[k].x_nm + xoff),
                        @sprintf("%.6f", feats[k].y_nm + yoff),
                        @sprintf("%.6f", ts[k]),
                        @sprintf("%.6f", us[k]),
                        @sprintf("%.6f", spars[k]),
                        @sprintf("%.6f", sperps[k]),
                        isnan(spacing_prev) ? "NA" : @sprintf("%.6f", spacing_prev),
                        @sprintf("%.6f", feats[k].amplitude / max(amax, 1e-30)),
                        @sprintf("%.6f", feats[k].skew_ratio),
                        @sprintf("%.8f", ax), @sprintf("%.8f", ay),
                        @sprintf("%.6f", ox + xoff), @sprintf("%.6f", oy + yoff),
                        @sprintf("%.8e", b0),
                        @sprintf("%.8e", tilt_x),
                        @sprintf("%.8e", tilt_y),
                        @sprintf("%.8e", best_r.gcv),
                        best_source
                    ], '\t'))
                end

                @printf("[%d/%d] %-24s  N=%d  source=%s  GCV=%.3e  lobes=%d\n",
                        i_file, length(chunk_files), fn, best_r.n, best_source, best_r.gcv, length(feats))
                flush(stdout)
                flush(io)
            catch e
                @warn "Failed" fn reason=sprint(showerror, e)
            end
        end
    end

    println("\nWrote: ", out_tsv)
    println("Done: ", Dates.format(now(), "yyyy-mm-dd HH:MM"))
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
