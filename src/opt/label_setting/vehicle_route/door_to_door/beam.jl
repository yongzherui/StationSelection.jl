# The beam search's cells on the door-to-door-only label (owner 2026-11-30: a heuristic on this label). See README.md.

"""
Per stop and per `bucket_s` seconds of arrival time (a cell), at most `width` labels are expanded; a label entering a
full cell does so only in place of the cell's worst label not yet expanded, ranked by lower bound. `width = 0`: no beam
(the search then never calls the functions below).
"""
struct DoorBeam
    width::Int
    bucket_s::Float64
    cells::Int                                     # cells per stop
    pending::Matrix{Vector{Tuple{Float64, Int}}}   # per (stop, cell): (lower bound, id) of its labels not yet expanded
    expanded::Matrix{Int}                          # per (stop, cell): its labels expanded
end

"""The beam of `config` (`beam_width`, `beam_bucket_s`) for `n` vertices and the last drop-off deadline `horizon`."""
function _door_beam(config, n::Int, horizon::Float64)::DoorBeam
    on = config.beam_width > 0
    Δb = config.beam_bucket_s
    cells = !on ? 0 : isfinite(horizon) ? min(floor(Int, max(horizon, 0.0) / Δb) + 2, 10_000) : 1
    return DoorBeam(config.beam_width, Δb, cells, [Tuple{Float64, Int}[] for _ in 1:(on ? n : 0), _ in 1:cells],
                    zeros(Int, on ? n : 0, cells))
end

_door_beam_on(b::DoorBeam) = b.width > 0

_door_beam_cell(b::DoorBeam, arrival::Float64) = clamp(floor(Int, max(arrival, 0.0) / b.bucket_s) + 1, 1, b.cells)

_door_beam_pending(b::DoorBeam, v::Int, arrival::Float64) = b.pending[v, _door_beam_cell(b, arrival)]

"""The position of the pending label with the largest lower bound."""
function _door_beam_worst(pend::Vector{Tuple{Float64, Int}})::Int
    w = 1
    @inbounds for i in 2:length(pend)
        pend[i][1] > pend[w][1] && (w = i)
    end
    return w
end

"""Is the cell of a label at `v`, `arrival`, full, and the label (lower bound `lb`) no better than its worst pending one?"""
function _door_beam_rejects(b::DoorBeam, v::Int, arrival::Float64, lb::Float64)::Bool
    c = _door_beam_cell(b, arrival)
    pend = b.pending[v, c]
    return b.expanded[v, c] + length(pend) >= b.width && (isempty(pend) || lb >= pend[_door_beam_worst(pend)][1] - 1e-12)
end

"""
Label `id` (at `v`, `arrival`, lower bound `lb`), kept by the search, takes a slot in its cell; a full cell evicts its
worst pending label (worse than `id`: `_door_beam_rejects` said so, and slots were only freed since). Returns the
evicted id, 0 if none.
"""
function _door_beam_take!(b::DoorBeam, v::Int, arrival::Float64, lb::Float64, id::Int)::Int
    c = _door_beam_cell(b, arrival)
    pend = b.pending[v, c]
    evicted = 0
    if b.expanded[v, c] + length(pend) >= b.width && !isempty(pend)
        w = _door_beam_worst(pend)
        evicted = pend[w][2]
        deleteat!(pend, w)
    end
    push!(pend, (lb, id))
    return evicted
end

"""Label `id` (at `v`, `arrival`) leaves its cell's pending list (dominated or pruned): its slot is free again."""
function _door_beam_drop!(b::DoorBeam, v::Int, arrival::Float64, id::Int)
    pend = _door_beam_pending(b, v, arrival)
    i = findfirst(x -> x[2] == id, pend)
    i === nothing || deleteat!(pend, i)
    return
end

"""Label `id` (at `v`, `arrival`) is expanded: it leaves the pending list and its slot counts as expanded."""
function _door_beam_expanded!(b::DoorBeam, v::Int, arrival::Float64, id::Int)
    _door_beam_drop!(b, v, arrival, id)
    b.expanded[v, _door_beam_cell(b, arrival)] += 1
    return
end
