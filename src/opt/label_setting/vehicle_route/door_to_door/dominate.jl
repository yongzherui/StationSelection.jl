# Door-to-door-only dominance. See README.md.

"""Do `A`'s records of rider `p` give it every credit `B`'s give `B` (no more access cost at any drop-off stop)?"""
@inline function _door_matched(dd::DoorToDoorData, A::DoorLabel, B::DoorLabel, p::Int)::Bool
    @inbounds begin
        b1 = B.α1[p]
        isfinite(b1) || return true
        A.α1[p] <= b1 + 1e-12 || return false
        A.j1[p] == B.j1[p] && return !dd.is_drop[p][A.j1[p]] || A.α2[p] <= B.α2[p] + 1e-12
        # at stop j1 of A, A pays its second best and B its best; elsewhere A pays α1^A <= α1^B <= what B pays
        return !dd.is_drop[p][A.j1[p]] || A.α2[p] <= b1 + 1e-12
    end
end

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
        gr > t && gr > aB + 1e-12 && !_door_matched(dd, A, B, p) && (t = gr)
        t -= aB
        if t > 0
            slack -= t
            slack < 0 && return false
        end
    end
    return true
end
