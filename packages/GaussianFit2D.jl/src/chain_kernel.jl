# Vectorised chain model with an analytic Jacobian (`chain_jacobian = "exact"`).
# Same model and parameter vector as `_chain_model_values` in core.jl for Gaussian lobes,
# free spacings, a tilted baseline and per-lobe widths; other models keep the finite path.
# Parameters: b0, bx, by, amplitudes (n), t0, spacings (n-1), laterals (n), widths (n or 2n).

const _EXP_SHIFT = 6755399441055744.0   # 1.5 * 2^52: rounds to an integer held in the low bits

const _EXP_COEFFICIENTS = (1/479001600, 1/39916800, 1/3628800, 1/362880, 1/40320, 1/5040, 1/720, 1/120, 1/24, 1/6, 1/2, 1.0, 1.0)

"exp(x) for x <= 0, branch-free so that loops vectorise; relative error below 3e-16 above -700, where it saturates."
@inline function _exp_neg(x::Float64)
    x = ifelse(x < -700.0, -700.0, x)
    kd = muladd(x, 1.4426950408889634, _EXP_SHIFT); k = kd - _EXP_SHIFT
    r = muladd(k, -6.93147180369123816490e-01, x); r = muladd(k, -1.90821492927058770002e-10, r)
    q = 1/6227020800
    for c in _EXP_COEFFICIENTS   # unrolled Horner steps; `evalpoly` is not inlined at this degree
        q = muladd(q, r, c)
    end
    return q * reinterpret(Float64, Base.shl_int(reinterpret(Int64, kd) + 1023, 52))
end

"""
True when the fit uses this kernel: `chain_jacobian = "exact"` and a model it covers. Other models
(split profile, uniform or alternating spacings, shared widths, no tilt) keep the finite path, as the
asymmetry refit of the assignment stage does with the same config.
"""
function _chain_jacobian_is_exact(ccfg::ChainSweepConfig)
    mode = lowercase(ccfg.chain_jacobian)
    mode in ("finite", "exact") || error("chain_jacobian must be finite or exact, got $(ccfg.chain_jacobian)")
    return mode == "exact" && !_chain_uses_split_profile(ccfg) && lowercase(ccfg.chain_spacing_model) == "free" &&
           ccfg.chain_tilted_baseline && ccfg.shared_sigma_types == 0
end

struct ChainKernel
    n::Int
    x::Vector{Float64}; y::Vector{Float64}      # pixel positions (nm)
    t::Vector{Float64}; u::Vector{Float64}      # the same along and across the chain axis
    amp_min::Float64; amp_range::Float64
    spacing_min::Float64; spacing_max::Float64; support::Float64; tmin::Float64; tmax::Float64
    ccfg::ChainSweepConfig
    values::Vector{Float64}; jac::Matrix{Float64}; dpeak_dt::Matrix{Float64}   # work arrays
end

function ChainKernel(x, y, n::Int, axisctx, ccfg::ChainSweepConfig, amp_min::Real, amp_range::Real)
    (ox, oy), (ax, ay), (px, py) = axisctx.origin, axisctx.axis, axisctx.perp
    np = _chain_nparams(n, ccfg)
    return ChainKernel(n, collect(Float64, x), collect(Float64, y), @.((x - ox) * ax + (y - oy) * ay), @.((x - ox) * px + (y - oy) * py),
        amp_min, amp_range, _effective_spacing_min_nm(ccfg), ccfg.spacing_max_nm, _chain_support_length(axisctx), axisctx.tmin, axisctx.tmax,
        ccfg, zeros(length(x)), zeros(length(x), np), zeros(length(x), n))
end

"Lobe positions along the axis, and (with `deriv`) their derivatives with respect to t0 and the n-1 spacing parameters."
function _kernel_positions(K::ChainKernel, p; deriv::Bool)
    n = K.n; j = 3 + n; m = deriv ? n : 0
    gaps = zeros(n - 1); dgaps = zeros(n - 1, m); dused = zeros(m); used = 0.0
    for i in 1:n-1
        limit = K.support - used - (n - 1 - i) * K.spacing_min
        upper = max(min(K.spacing_max, limit), K.spacing_min); s = _rsigmoid(p[j+1+i])
        gaps[i] = K.spacing_min + (upper - K.spacing_min) * s
        if deriv
            K.spacing_min < limit < K.spacing_max && (@views dgaps[i, :] .= -s .* dused)
            dgaps[i, i+1] += (upper - K.spacing_min) * s * (1 - s); dused .+= @view dgaps[i, :]
        end
        used += gaps[i]
    end
    room = K.tmax - used - K.tmin; span = max(room, EPS); s = _rsigmoid(p[j+1])
    ts = zeros(n); dts = zeros(m, m); ts[1] = K.tmin + span * s
    if deriv
        room > EPS && (@views dts[1, :] .= -s .* dused)
        dts[1, 1] += span * s * (1 - s)
    end
    for k in 2:n
        ts[k] = ts[k-1] + gaps[k-1]
        deriv && (@views dts[k, :] .= dts[k-1, :] .+ dgaps[k-1, :])
    end
    return ts, dts
end

"Amplitude, lateral offset and widths of lobe k, each with its derivative with respect to its own parameter."
function _kernel_lobe(K::ChainKernel, p, k::Int)
    n, c = K.n, K.ccfg
    sa = clamp(_rsigmoid(p[3+k]), 1e-9, 1.0 - 1e-9); tu = tanh(p[3+2n+k]); s1 = _rsigmoid(p[3+3n+k])
    w1 = c.sigma_parallel_max_nm - c.sigma_parallel_min_nm; par = c.sigma_parallel_min_nm + w1 * s1; dpar = w1 * s1 * (1 - s1)
    if c.chain_circular_sigmas
        perp, dperp = par, dpar
    else
        s2 = _rsigmoid(p[3+4n+k]); w2 = c.sigma_perp_max_nm - c.sigma_perp_min_nm
        perp, dperp = c.sigma_perp_min_nm + w2 * s2, w2 * s2 * (1 - s2)
    end
    return (amp=K.amp_min + K.amp_range * sa, damp=K.amp_range * sa * (1 - sa),
            lat=c.lateral_max_nm * tu, dlat=c.lateral_max_nm * (1 - tu^2), par=par, dpar=dpar, perp=perp, dperp=dperp)
end

function _add_lobe!(f, t, u, A, tk, uk, a, b)
    length(f) == length(t) == length(u) || throw(DimensionMismatch("kernel arrays"))
    @inbounds @simd ivdep for i in 1:length(f)
        f[i] += A * _exp_neg(a * (t[i] - tk)^2 + b * (u[i] - uk)^2)
    end
end

function chain_kernel_values!(f, K::ChainKernel, p)
    ts, _ = _kernel_positions(K, p; deriv=false); b0, bx, by = p[1], p[2], p[3]
    @. f = b0 + bx * K.x + by * K.y
    for k in 1:K.n
        q = _kernel_lobe(K, p, k)
        _add_lobe!(f, K.t, K.u, q.amp, ts[k], q.lat, -0.5 / q.par^2, -0.5 / q.perp^2)
    end
    return f
end
chain_kernel_values(K::ChainKernel, p) = chain_kernel_values!(similar(K.values), K, p)

function chain_kernel_rss(K::ChainKernel, p, z)
    f = chain_kernel_values!(K.values, K, p); s = 0.0
    @inbounds @simd for i in 1:length(z); s += (z[i] - f[i])^2; end
    return s
end

function _lobe_jacobian!(damp, dt_, dlat, dpar, dperp, t, u, tk, uk, c, a, b)
    length(t) == length(u) == length(damp) == length(dt_) == length(dlat) == length(dpar) == length(dperp) || throw(DimensionMismatch("kernel arrays"))
    @inbounds @simd ivdep for i in 1:length(t)
        dt = t[i] - tk; du = u[i] - uk; e = _exp_neg(a * dt^2 + b * du^2)
        damp[i] = c.amp * e; dt_[i] = c.t * e * dt; dlat[i] = c.lat * e * du; dpar[i] = c.par * e * dt^2; dperp[i] = c.perp * e * du^2
    end
end

function chain_kernel_jacobian(K::ChainKernel, p)
    n = K.n; J = K.jac; ts, dts = _kernel_positions(K, p; deriv=true); circular = K.ccfg.chain_circular_sigmas
    J[:, 1] .= 1.0; J[:, 2] .= K.x; J[:, 3] .= K.y
    for k in 1:n
        q = _kernel_lobe(K, p, k); a, b = -0.5 / q.par^2, -0.5 / q.perp^2
        c = (amp=q.damp, t=q.amp / q.par^2, lat=q.amp / q.perp^2 * q.dlat, par=q.amp / q.par^3 * q.dpar, perp=q.amp / q.perp^3 * q.dperp)
        perp = circular ? K.values : @view(J[:, 3+4n+k])
        @views _lobe_jacobian!(J[:, 3+k], K.dpeak_dt[:, k], J[:, 3+2n+k], J[:, 3+3n+k], perp, K.t, K.u, ts[k], q.lat, c, a, b)
        circular && (@views J[:, 3+3n+k] .+= perp)
    end
    @views mul!(J[:, 4+n:3+2n], K.dpeak_dt, dts)
    return copy(J)
end

"""
Bounded Levenberg-Marquardt with an active set, for the exact chain kernel. LsqFit clamps every step to the
box and keeps the parameters that sit on a bound in the normal equations, so it stalls; here a parameter held
at a bound by its gradient leaves the step. Stops when `window` accepted steps gain less than `ftol` of the RSS.
Returns the parameters, their standard errors (NaN for those at a bound) and the stop reason.
"""
function chain_active_set_fit(kernel::ChainKernel, z, p0, lower, upper; max_iter::Int, ftol::Float64=1e-9, window::Int=5)
    p = clamp.(p0, lower, upper); np = length(p)
    r = chain_kernel_values(kernel, p) .- z; rss = sum(abs2, r)
    damping = 1e-3; scale = zeros(np); history = [rss]; reason = :max_iter
    J = chain_kernel_jacobian(kernel, p); free = collect(1:np)
    for _ in 1:max_iter
        g = J' * r; A = J' * J; d = diag(A)
        scale .= max.(scale ./ 2, d, 1e-6 * maximum(d))
        free = [i for i in 1:np if !((p[i] <= lower[i] && g[i] > 0) || (p[i] >= upper[i] && g[i] < 0))]
        accepted = false
        for _ in 1:25
            factor = cholesky(Symmetric(A[free, free] + damping * Diagonal(scale[free])); check=false)
            if issuccess(factor)
                q = copy(p); q[free] .-= factor \ g[free]; q .= clamp.(q, lower, upper)
                rq = chain_kernel_values(kernel, q) .- z; trial = sum(abs2, rq)
                if trial < rss
                    step = q .- p; gain = (rss - trial) / max(-(2dot(g, step) + dot(step, A * step)), 1e-300)
                    damping = gain > 0.75 ? max(damping / 5, 1e-12) : gain < 0.25 ? 2damping : damping
                    p, r, rss, accepted = q, rq, trial, true
                    break
                end
            end
            damping = 4max(damping, 1e-12)
        end
        accepted || (reason = :stationary; break)
        J = chain_kernel_jacobian(kernel, p); push!(history, rss)
        length(history) > window && history[end-window] - rss < ftol * rss && (reason = :converged; break)
    end
    perr = fill(NaN, np); inside = [i for i in 1:np if lower[i] < p[i] < upper[i]]
    if length(z) > np && !isempty(inside)
        factor = cholesky(Symmetric(J[:, inside]' * J[:, inside]); check=false)
        issuccess(factor) && (perr[inside] = sqrt.(max.(diag(inv(factor)) .* rss ./ (length(z) - np), 0.0)))
    end
    return (params=p, perr=perr, rss=rss, reason=reason, iterations=length(history) - 1)
end

function _chain_solver_is_active_set(ccfg::ChainSweepConfig)
    solver = lowercase(ccfg.chain_solver)
    solver in ("lsqfit", "active_set") || error("chain_solver must be lsqfit or active_set, got $(ccfg.chain_solver)")
    solver == "active_set" && lowercase(ccfg.chain_jacobian) != "exact" && error("chain_solver = active_set needs chain_jacobian = exact")
    return solver == "active_set" && _chain_jacobian_is_exact(ccfg)
end
