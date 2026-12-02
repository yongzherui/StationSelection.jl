# Door-to-door-only dominance. See README.md.

"""Does `A`'s record of rider `p` give it every credit `B`'s gives `B` (no more access cost; true when `B` has none)?"""
@inline _door_matched(A::DoorLabel, B::DoorLabel, p::Int)::Bool = @inbounds A.α1[p] <= B.α1[p] + 1e-12

"""`A` dominates `B` (same stop): see the file docstring."""
function _door_dominates(dd::DoorToDoorData, A::DoorLabel, B::DoorLabel)::Bool
    A.T <= B.T + _DEP_TOL || return false
    slack = B.g - A.g + _DEP_TOL
    slack >= 0 || return false
    @inbounds for p in eachindex(B.a)
        aB = B.a[p]
        GB = B.G[p]
        GB > aB + 1e-12 || continue                    # B gains nothing more from p
        t = min(GB, A.a[p])
        gr = B.Grec[p]
        gr > t && gr > aB + 1e-12 && !_door_matched(A, B, p) && (t = gr)
        t -= aB
        if t > 0
            slack -= t
            slack < 0 && return false
        end
    end
    return true
end
