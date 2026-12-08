# StationSelection.jl (superseded)

Superseded by **DARPFacilityLocation.jl** (`packages/DARPFacilityLocation.jl` of microtransit-lab), which holds
every model of this package (its problem type `facility_location`, same struct names) together with the offline DARP.
Read DFL's `CLAUDE.md`.

This package stays only because lab studies still load it (env `selection`: `darp_selection`, `exact_capacitated`,
`smoke`) until they are ported to DFL. Don't develop here: new code and fixes go into DFL.
