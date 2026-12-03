# Door-to-door-only records, departures and moves. See README.md.

"""Record an option of rider `p` with access cost `αq`; returns whether the record changed (`αq < α1[p]`)."""
@inline function _door_record!(α1::Vector{Float64}, p::Int, αq::Float64)
    @inbounds if αq < α1[p] - 1e-12
        α1[p] = αq
        return true
    end
    return false
end

"""
Does a record of option `q`, at a visit arriving at `T`, lower its rider's record: `T` within the option's pickup
deadline (cut to its last useful departure, (A4)) and a cheaper access cost? No other test (owner 2026-12-02): with the
cut deadline a recorded pass can always still reach a drop-off stop in time, and one that can no longer pay more than
the rider's credited reward changes no credit (it was "can still pay" until then; A/B
`studies/darpvcc_departures/record_ab.jl`).
"""
@inline function _door_record_lowers(dd::DoorToDoorData, q::Int, T::Float64, α1::Vector{Float64})::Bool
    @inbounds begin
        T <= dd.pick_late[q] + _DEP_TOL || return false
        return dd.access_cost[q] < α1[dd.base.pick_rider[q]] - 1e-12
    end
end

"""Is a move to `k`, arriving at `Tk` with rewards `a` and records `α1`, useful: a credit or a record that lowers at `k`?"""
function _door_useful_move(dd::DoorToDoorData, a::Vector{Float64}, α1::Vector{Float64}, k::Int, Tk::Float64)::Bool
    @inbounds for (p, at) in dd.drops_here[k]
        isfinite(α1[p]) || continue
        Tk <= dd.drop_deadline[p][at] + _DEP_TOL || continue
        dd.dual[p] - α1[p] - dd.drop_cost[p][at] > a[p] + 1e-12 && return true
    end
    @inbounds for q in dd.base.picks_at[k]
        _door_record_lowers(dd, q, Tk, α1) && return true
    end
    return false
end

"""The child at `k` after leaving `L.vertex` at `d` with records `α1`: `(C, T, g, travel, a)`, credits at `k` made."""
function _door_child(dd::DoorToDoorData, L::DoorLabel, d::Float64, α1::Vector{Float64}, k::Int)
    base = dd.base
    τ = base.drive[L.vertex, k]
    T = d + τ
    a = copy(L.a)
    gain = 0.0
    @inbounds for (p, at) in dd.drops_here[k]
        isfinite(α1[p]) || continue
        T <= dd.drop_deadline[p][at] + _DEP_TOL || continue
        ρ = dd.dual[p] - α1[p] - dd.drop_cost[p][at]
        ρ > a[p] + 1e-12 || continue
        gain += ρ - a[p]
        a[p] = ρ
    end
    cost = base.cost[L.vertex, k]
    return L.C + τ, T, L.g + cost - gain, L.travel + cost, a
end

"""
The children of `L`, handed to `emit(k, d, α1, parent)` (the record vector is shared by the children of one departure:
`emit` copies it if it keeps it): the departure at the arrival, then at each later walk arrival of an option at the
stop that lowers a record, per next stop.
"""
function _door_expand!(emit, dd::DoorToDoorData, L::DoorLabel, id::Int, filt::Bool, stats::DepartureSearchStats)
    base = dd.base
    v = L.vertex
    cand = [q for q in base.picks_at[v] if _door_record_lowers(dd, q, L.T, L.α1)]
    sort!(cand; by=q -> base.pick_early[q])
    α1 = copy(L.α1)
    i = 1
    n = length(cand)
    d = L.T
    while true
        changed = false
        @inbounds while i <= n && base.pick_early[cand[i]] <= d + _DEP_TOL
            q = cand[i]
            changed |= _door_record!(α1, base.pick_rider[q], dd.access_cost[q])
            i += 1
        end
        if d == L.T || changed
            stats.departures += 1
            for k in 1:base.n_vertices
                (k == v || !base.is_stop[k]) && continue
                Tk = d + base.drive[v, k]
                Tk <= dd.horizon + _DEP_TOL || continue
                if filt && !_door_useful_move(dd, L.a, α1, k, Tk)
                    stats.moves_skipped += 1
                    continue
                end
                emit(k, d, α1, id)
            end
        else
            stats.departures_skipped += 1           # nothing new boards: dominated by the earlier departure
        end
        i > n && break
        d = base.pick_early[cand[i]]                # wait for the next walker
    end
    return nothing
end
