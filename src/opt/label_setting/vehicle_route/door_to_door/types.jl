# The door-to-door-only label. See README.md.

struct DoorLabel
    vertex::Int
    C::Float64              # cumulative drive (the route's no-wait clock, read only by re-timing)
    T::Float64              # arrival time at `vertex`
    g::Float64              # travel - Σ a
    travel::Float64
    a::Vector{Float64}      # per rider: best credited reward
    α1::Vector{Float64}     # per rider: cheapest access cost among the stops it could board at (Inf: none)
    j1::Vector{Int}         # its stop (0: none)
    α2::Vector{Float64}     # cheapest access cost at another stop (Inf: none)
    G::Vector{Float64}      # per rider: the most it can still pay (empty for pruned labels)
    Grec::Vector{Float64}   # per rider: the most it can still pay through the label's records
    lb::Float64             # the label's bound
    parent::Int
end

const _DOOR_NO_I = Int[]
