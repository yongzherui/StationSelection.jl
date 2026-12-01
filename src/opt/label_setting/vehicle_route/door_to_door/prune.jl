# Door-to-door-only bound values per rider and forgetting. See README.md.

"""
Per rider `p`, the best reward it can still be credited with from a label at `v` (arrival `T`, rewards `a`, records):
`G_p` through its records or a new pickup, `Grec_p` through its records only. Writes `G`, `Grec` unless empty;
returns `(Σ_p (G_p - a_p), Σ_p (Grec_p - a_p))`.
"""
function _door_gains!(G::Vector{Float64}, Grec::Vector{Float64}, dd::DoorToDoorData, v::Int, T::Float64,
                      a::Vector{Float64}, α1::Vector{Float64}, j1::Vector{Int}, α2::Vector{Float64})
    base = dd.base
    fill_G = !isempty(G)
    fill_R = !isempty(Grec)
    tot = 0.0
    totrec = 0.0
    @inbounds for p in eachindex(a)
        ap = a[p]
        brec = ap
        dv = dd.drop_vertex[p]
        if ap < base.max_reward[p] - 1e-12
            if isfinite(α1[p])                                     # through a record
                for at in eachindex(dv)
                    k = dv[at]
                    T + dd.reach[v, k] <= dd.drop_deadline[p][at] + _DEP_TOL || continue
                    ρ = dd.dual[p] - (k == j1[p] ? α2[p] : α1[p]) - dd.drop_cost[p][at]
                    ρ > brec && (brec = ρ)
                end
            end
        end
        best = brec
        if ap < base.max_reward[p] - 1e-12                         # through a new pickup
            for q in dd.options_of[p]
                j = base.pick_vertex[q]
                tj = T + dd.reach[v, j]
                tj <= base.pick_late[q] + _DEP_TOL || continue
                c0 = dd.dual[p] - dd.access_cost[q]
                c0 > best + 1e-12 || continue
                dj = max(tj, base.pick_early[q])
                for at in eachindex(dv)
                    k = dv[at]
                    k == j && continue
                    dj + dd.reach[j, k] <= dd.drop_deadline[p][at] + _DEP_TOL || continue
                    ρ = c0 - dd.drop_cost[p][at]
                    ρ > best && (best = ρ)
                end
            end
        end
        fill_G && (G[p] = best)
        fill_R && (Grec[p] = brec)
        tot += best - ap
        totrec += brec - ap
    end
    return tot, totrec
end

"""Exact forgetting: clear the records of riders no drop-off can still credit higher through them (`Grec_p <= a_p`)."""
function _door_forget!(α1::Vector{Float64}, j1::Vector{Int}, α2::Vector{Float64}, a::Vector{Float64},
                       Grec::Vector{Float64})::Int
    cleared = 0
    @inbounds for p in eachindex(a)
        isfinite(α1[p]) || continue
        if Grec[p] <= a[p] + 1e-12
            α1[p] = Inf
            j1[p] = 0
            α2[p] = Inf
            cleared += 1
        end
    end
    return cleared
end
