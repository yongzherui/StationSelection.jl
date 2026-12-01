# Door-to-door-only records, departures and moves. See README.md.

"""
Record option `q` of rider `p` boarding at vertex `v` (access cost `αq`); returns whether the records changed. The
second best `α2` is read only at the drop-off stop `j1`: it is kept only while `j1` is a drop-off stop of `p` (when
`j1` moves, the old best becomes the second best, which is then exact: it is the cheapest of all other stops).
"""
@inline function _door_record!(dd::DoorToDoorData, α1::Vector{Float64}, j1::Vector{Int}, α2::Vector{Float64}, p::Int,
                               v::Int, αq::Float64)
    @inbounds begin
        v == j1[p] && return false                 # the same stop again: the same access cost
        if αq < α1[p] - 1e-12
            α2[p] = α1[p]                          # the old best, at another stop, becomes the second best
            α1[p] = αq
            j1[p] = v
            return true
        elseif dd.is_drop[p][j1[p]] && αq < α2[p] - 1e-12
            α2[p] = αq
            return true
        end
    end
    return false
end

"""
Could option `q` of rider `p`, boarding at `v` no earlier than `b`, still raise the rider's credit above `ap`: some
drop-off stop other than `v` reachable by its deadline with a higher reward?
"""
@inline function _door_option_useful(dd::DoorToDoorData, q::Int, v::Int, b::Float64, ap::Float64)::Bool
    p = dd.base.pick_rider[q]
    c0 = dd.dual[p] - dd.access_cost[q]
    c0 > ap + 1e-12 || return false
    dv = dd.drop_vertex[p]
    @inbounds for at in eachindex(dv)
        k = dv[at]
        k == v && continue
        b + dd.reach[v, k] <= dd.drop_deadline[p][at] + _DEP_TOL || continue
        c0 - dd.drop_cost[p][at] > ap + 1e-12 && return true
    end
    return false
end

"""Does a record of option `q` at `v` change rider `p`'s records and still pay (arrival `T`)?"""
@inline function _door_record_worth(dd::DoorToDoorData, q::Int, v::Int, T::Float64, a::Vector{Float64},
                                    α1::Vector{Float64}, j1::Vector{Int}, α2::Vector{Float64})::Bool
    base = dd.base
    p = base.pick_rider[q]
    @inbounds begin
        T <= base.pick_late[q] + _DEP_TOL || return false
        a[p] < base.max_reward[p] - 1e-12 || return false
        αq = dd.access_cost[q]
        (v != j1[p] && (αq < α1[p] - 1e-12 || (dd.is_drop[p][j1[p]] && αq < α2[p] - 1e-12))) || return false
        return _door_option_useful(dd, q, v, max(T, base.pick_early[q]), a[p])
    end
end

"""Is a move to `k`, arriving at `Tk` with rewards `a` and these records, useful: a credit or a useful record at `k`?"""
function _door_useful_move(dd::DoorToDoorData, a::Vector{Float64}, α1::Vector{Float64}, j1::Vector{Int},
                           α2::Vector{Float64}, k::Int, Tk::Float64)::Bool
    @inbounds for (p, at) in dd.drops_here[k]
        isfinite(α1[p]) || continue
        Tk <= dd.drop_deadline[p][at] + _DEP_TOL || continue
        dd.dual[p] - (k == j1[p] ? α2[p] : α1[p]) - dd.drop_cost[p][at] > a[p] + 1e-12 && return true
    end
    @inbounds for q in dd.base.picks_at[k]
        _door_record_worth(dd, q, k, Tk, a, α1, j1, α2) && return true
    end
    return false
end

"""The child at `k` after leaving `L.vertex` at `d` with these records: `(C, T, g, travel, a)`, credits at `k` made."""
function _door_child(dd::DoorToDoorData, L::DoorLabel, d::Float64, α1::Vector{Float64}, j1::Vector{Int},
                     α2::Vector{Float64}, k::Int)
    base = dd.base
    τ = base.drive[L.vertex, k]
    T = d + τ
    a = copy(L.a)
    gain = 0.0
    @inbounds for (p, at) in dd.drops_here[k]
        isfinite(α1[p]) || continue
        T <= dd.drop_deadline[p][at] + _DEP_TOL || continue
        ρ = dd.dual[p] - (k == j1[p] ? α2[p] : α1[p]) - dd.drop_cost[p][at]
        ρ > a[p] + 1e-12 || continue
        gain += ρ - a[p]
        a[p] = ρ
    end
    cost = base.cost[L.vertex, k]
    return L.C + τ, T, L.g + cost - gain, L.travel + cost, a
end

"""
The children of `L`, handed to `emit(k, d, α1, j1, α2, parent)` (the record vectors are shared by the children of one
departure: `emit` copies them if it keeps them): the departure at the arrival, then at each later walk arrival of an
option at the stop that changes a record, per next stop.
"""
function _door_expand!(emit, dd::DoorToDoorData, L::DoorLabel, id::Int, filt::Bool, stats::DepartureSearchStats)
    base = dd.base
    v = L.vertex
    cand = [q for q in base.picks_at[v] if _door_record_worth(dd, q, v, L.T, L.a, L.α1, L.j1, L.α2)]
    sort!(cand; by=q -> base.pick_early[q])
    α1 = copy(L.α1)
    j1 = copy(L.j1)
    α2 = copy(L.α2)
    i = 1
    n = length(cand)
    d = L.T
    while true
        changed = false
        @inbounds while i <= n && base.pick_early[cand[i]] <= d + _DEP_TOL
            q = cand[i]
            changed |= _door_record!(dd, α1, j1, α2, base.pick_rider[q], v, dd.access_cost[q])
            i += 1
        end
        if d == L.T || changed
            stats.departures += 1
            for k in 1:base.n_vertices
                (k == v || !base.is_stop[k]) && continue
                Tk = d + base.drive[v, k]
                Tk <= dd.horizon + _DEP_TOL || continue
                if filt && !_door_useful_move(dd, L.a, α1, j1, α2, k, Tk)
                    stats.moves_skipped += 1
                    continue
                end
                emit(k, d, α1, j1, α2, id)
            end
        else
            stats.departures_skipped += 1           # nothing new boards: dominated by the earlier departure
        end
        i > n && break
        d = base.pick_early[cand[i]]                # wait for the next walker
    end
    return nothing
end
